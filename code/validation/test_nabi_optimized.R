source("R/tractable_csdr.R")
source("R/tractable_nuisance.R")
source("R/nabi_general.R")
source("R/nabi_optimized.R")
source("R/nabi_published.R")
near <- function(x, y, tol = 1e-9) stopifnot(length(x) == length(y), max(abs(x-y)) < tol)
distance <- function(B, A) norm(tcrossprod(B) - tcrossprod(A), "F")

# Verify Gaussian conditional feature means with an independent conditioning
# construction (fix the index in draws using the Gaussian regression gain).
set.seed(2921)
S <- toeplitz(0.45^(0:3))
ref <- nabi_gaussian_reference(c(-1, 0.5, 0.8, 0), S)
B <- qr.Q(qr(matrix(rnorm(8), 4)))
z <- matrix(c(0.4, -0.3), 1)
x <- ref$sample(30000)
conditional <- x + (matrix(z, nrow(x), 2, byrow = TRUE) - x %*% B) %*%
  solve(crossprod(B, S %*% B), crossprod(B, S))
for (features in c("linear", "quadratic")) {
  known <- nabi_gaussian_nu(B, z, list(reference = ref, features = features))
  sampled <- nabi_features(conditional, features)
  err <- abs(colMeans(sampled) - drop(known))
  stopifnot(all(err <= 6 * apply(sampled, 2, sd) / sqrt(nrow(sampled)) + 1e-12))
  cat(sprintf("Gaussian %s conditional feature max error %.5f\n", features, max(err)))
}

s <- simulate_tractable_csdr(180, 4, noise_sd = 0.35, gamma = 0.4, seed = 721)
ref <- nabi_gaussian_reference(numeric(4), diag(4))
prep <- nabi_prepare(s$Y, s$X, s$C, ref, m = 192, seed = 43)
compact <- nabi_prepare(s$Y, s$X, s$C, ref, nuisance = prep$nuisance, draws = prep$draws,
                        training_draws = prep$training_draws, keep_grid = FALSE)
near(compact$draw_mean, rowMeans(prep$grid))
near(compact$train_mean, prep$train_mean)
stopifnot(is.null(compact$grid))
Q <- matrix(c(1, 1, -1, 1), 2) / sqrt(2)
for (basis in list(s$beta_true, B, B %*% Q)) {
  for (analytic in c(FALSE, TRUE)) {
    nu <- if (analytic) nabi_gaussian_nu else NULL
    score <- nabi_score_general(basis, prep, 0.4, nu = nu)
    fast <- nabi_score_optimized(basis, compact, 0.4, nu = if (analytic) nu else "kernel")
    near(score, fast, 1e-11)
    near(fast, nabi_score_optimized(basis %*% Q, compact, 0.4, nu = if (analytic) nu else "kernel"))
  }
}
# A non-Gaussian reference and user-defined features exercise the kernel fallback.
logistic <- list(sample = function(n) matrix(rlogis(n*4), n, 4),
                 log_density = function(x) rowSums(dlogis(x, log = TRUE)))
custom <- function(x) cbind(x[, 1] * x[, 3], sin(x[, 2]), x[, 4])
alt <- nabi_prepare(s$Y, s$X, s$C, logistic, prep$nuisance, features = custom, m = 64, seed = 8)
near(nabi_score_general(B, alt, 0.5), nabi_score_optimized(B, alt, 0.5), 1e-11)

# The same finite-sample conditional models give the same objective and fitted plane.
g <- fit_nabi_general(d = 2, prepared = prep, bandwidth = 0.4, nu = nabi_gaussian_nu)
f <- fit_nabi_optimized(d = 2, prepared = compact, bandwidth = 0.4, check_jacobian = TRUE)
stopifnot(f$diagnostics$local_moments$numerical_rank == 4,
          f$diagnostics$local_moments$gradient_norm < 1e-4)
near(f$objective, g$objective, 1e-8)
near(distance(f$subspace, g$subspace), 0, 2e-4)
grass <- fit_nabi_optimized(d = 2, prepared = compact, bandwidth = 0.4, optimizer = "grassmann",
                            control = list(grad_tol = 2e-5))
stopifnot(grass$converged, grass$objective <= grass$diagnostics$initial_objective,
          distance(grass$subspace, s$beta_true) < 0.55)
cat(sprintf("chart vs Grassmann objectives %.7f / %.7f, projector errors %.4f / %.4f\n",
            f$objective, grass$objective, distance(f$subspace, s$beta_true),
            distance(grass$subspace, s$beta_true)))
limited <- fit_nabi_optimized(d = 2, prepared = compact, start = B, bandwidth = 0.4,
                              optimizer = "grassmann", control = list(maxit = 1L, grad_tol = 1e-14))
stopifnot(!limited$converged, limited$iterations == 1, length(limited$warnings) > 0)

# Count calls through the actual public entry point to catch accidental refits.
calls <- 0L
trained <- function(Y, X, C) {
  calls <<- calls + 1L
  nabi_practical_nuisance(Y, X, C)
}
s1 <- simulate_tractable_csdr(120, 4, "linear", "sparse", noise_sd = 0.3, seed = 414)
f1 <- fit_nabi_optimized(s1$Y, s1$X, s1$C, 1L, nuisance_fitter = trained, m = 128, seed = 11)
stopifnot(calls == 1L, distance(f1$subspace, s1$beta_true) < 0.6)
for (response in c("linear", "quadratic")) for (loading in c("dense", "sparse")) {
  dataset <- simulate_tractable_csdr(200, 4, response, loading, seed = 721)
  result <- fit_nabi_optimized(dataset$Y, dataset$X, dataset$C, dataset$d, m = 192, seed = 43)
  err <- distance(result$subspace, dataset$beta_true)
  stopifnot(is.finite(err), err < 0.75)
  cat(sprintf("default-noise optimized %s %s distance %.4f\n", response, loading, err))
}
time_score <- function(fun) unname(system.time(for (i in 1:20) fun())[3])
slow <- time_score(function() nabi_score_general(B, prep, 0.4, nu = nabi_gaussian_nu))
fast <- time_score(function() nabi_score_optimized(B, compact, 0.4))
cat(sprintf("20 matched analytic-nu scores, literal %.3fs / cached %.3fs\n", slow, fast))

case2 <- nabi_case2(72, seed = 17)
set.seed(82)
poly <- nabi_published_prepare(case2$Y, case2$X, case2$C)
for (method in c("Reg", "IPW", "AIPW")) {
  exact <- fit_nabi_polynomial_fast(prepared = poly, method = method)
  near(nabi_published_score(exact$coefficients, poly, method), exact$score, 1e-11)
  stopifnot(exact$objective < 1e-18, exact$diagnostics$rank == 12)
}
cat("Optimized comparator tests passed\n")
