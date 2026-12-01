# Base-R validation. Run from the repository root.
source("R/tractable_csdr.R")
source("R/tractable_nuisance.R")
source("R/nabi_general.R")
near <- function(x, y, tol = 1e-9) stopifnot(length(x) == length(y), max(abs(x-y)) < tol)
distance <- function(B, A) norm(tcrossprod(B) - tcrossprod(A), "F")
normal <- nabi_gaussian_reference(numeric(4), diag(4))
# Equal-weight Gaussian cubature exact through degree five in each coordinate.
nodes <- c(-sqrt(3), 0, 0, 0, 0, sqrt(3))
cubature <- as.matrix(expand.grid(rep(list(nodes), 4)))
pairs <- which(upper.tri(diag(4), diag = TRUE), arr.ind = TRUE)
gaussian_nu <- function(B, z, prep) {
  mean <- z %*% t(B)
  if (identical(prep$features, "linear")) return(mean)
  quad <- nabi_features(mean)[, -(1:4), drop = FALSE]
  cbind(mean, sweep(quad, 2, (diag(4) - tcrossprod(B))[pairs], "+"))
}
population <- function(response, loading) {
  sim <- simulate_tractable_csdr(16, 4, response, loading, noise_sd = 0, seed = 25)
  X <- rbind(sim$X, -sim$X)
  C <- rbind(sim$C, -sim$C)
  law <- sim$truth
  Y <- law$outcome(X, C)
  b <- law$directions[, 1]
  b2 <- law$directions[, 2]
  v <- law$directions[, 3]
  H <- if (response == "linear") matrix(0, 4, 4) else tcrossprod(b2)
  if (response == "linear") b <- b + b2
  ell <- function(B, z, prep) {
    m <- z %*% t(B)
    drop(m %*% b) + rowSums((m %*% H) * m) + sum(diag((diag(4) - tcrossprod(B)) %*% H))
  }
  prep <- nabi_prepare(Y, X, C, normal, nabi_oracle_nuisance(law), draws = cubature,
                       training_draws = cubature[seq(1, 1296, by = 7), ])
  beta <- sim$beta_true
  tilt <- beta
  tilt[, 1] <- (beta[, 1] + v) / sqrt(2)
  for (B in list(beta, tilt)) {
    P <- tcrossprod(B)
    exact <- c((diag(4) - P) %*% b, 2 * (H - P %*% H %*% P)[pairs])
    near(nabi_score_general(B, prep, 0.5, ell, gaussian_nu), exact)
  }
  objective <- function(B) nabi_objective(nabi_score_general(B, prep, 0.5, ell, gaussian_nu))
  stopifnot(objective(beta) < 1e-20, objective(tilt) > 0.1)
  if (response == "quadratic") {
    angle <- 0.47
    rotation <- matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2)
    near(objective(tilt), objective(tilt %*% rotation))
    # Linear moments cannot distinguish changing the purely quadratic direction.
    linear <- prep
    linear$features <- "linear"
    linear$alpha <- X
    linear$alpha_draws <- cubature
    wrong <- cbind(beta[, 1], v)
    near(nabi_score_general(wrong, linear, 0.5, ell, gaussian_nu), numeric(4))
    stopifnot(objective(wrong) > 0.1)
    jac <- function(pr) nabi_moment_diagnostics(beta, function(A)
      nabi_score_general(A, pr, 0.5, ell, gaussian_nu))
    stopifnot(jac(prep)$numerical_rank == 4, jac(linear)$numerical_rank == 2)
  }
  cat(sprintf("population %s %s objective true %.2g, tilted %.4f\n",
              response, loading, objective(beta), objective(tilt)))
}
for (response in c("linear", "quadratic")) for (loading in c("dense", "sparse"))
  population(response, loading)

# With a spherical reference, sin(x1)+sin(x2) has only one linear moment
# direction and all its quadratic cross-moments vanish by odd symmetry.
sinus <- simulate_tractable_csdr(12, 4, "sinusoidal", "sparse", noise_sd = 0, seed = 120)
C <- rbind(sinus$C, -sinus$C)
X <- rbind(sinus$X, -sinus$X)
sin_prep <- nabi_prepare(sinus$truth$outcome(X, C), X, C, normal, nabi_oracle_nuisance(sinus$truth),
                         draws = cubature, training_draws = cubature[1:12, ])
sin_link <- function(B, z, pr) {
  m <- z %*% t(B)
  rowSums(sweep(sin(m[, 1:2]), 2, exp(-diag(diag(4) - tcrossprod(B))[1:2] / 2), "*"))
}
miss <- cbind(c(1,1,0,0)/sqrt(2), c(0,0,1,0))
near(nabi_score_general(miss, sin_prep, 0.5, sin_link, gaussian_nu), numeric(14))
stopifnot(distance(miss, sinus$beta_true) > 1,
          abs(diff(sinus$truth$ers(rbind(c(.5,.5,0,0), c(1.5,-.5,0,0))))) > 0.1)

# Isolate the weighted residual and augmentation with a wrong outcome nuisance.
# Here X2|C ~ N(0.8*C,1), C is +/-1. Under the reference E[X2^2]=1.
set.seed(652)
n <- 8192
C <- matrix(sample(c(-1, 1), n, replace = TRUE), ncol = 1)
X <- cbind(rnorm(n), rnorm(n) + 0.8 * C[, 1])
Y <- X[, 1] + C[, 1]
q <- nabi_gaussian_reference(numeric(2), diag(2))
wrong_m <- function(x, c) x[, 1] + c[, 1] + x[, 2]
pi_log <- function(x, c) dnorm(x[, 1], log = TRUE) + dnorm(x[, 2], 0.8*c[, 1], log = TRUE)
points <- as.matrix(expand.grid(nodes, nodes))
aug <- nabi_prepare(Y, X, C, q, list(outcome = wrong_m, log_gps = pi_log), features = "linear",
                    draws = points, training_draws = points)
aug_score <- function(pr) nabi_score_general(matrix(c(1, 0), 2), pr, 1,
  ell = function(B, z, pr) drop(z %*% t(B)[, 1, drop = FALSE]),
  nu = function(B, z, pr) z %*% t(B))
correct_pi <- aug_score(aug)
weighted <- aug$weights * X[, 2]^2
near(correct_pi, c(0, 1 - mean(weighted)))
stopifnot(abs(correct_pi[2]) < 6 * sd(weighted) / sqrt(n))
aug$weights <- rep(1, n)
both_wrong <- aug_score(aug)
near(both_wrong, c(0, 1 - mean(X[, 2]^2)))
stopifnot(abs(both_wrong[2] + 0.8^2) < 6 * sd(X[, 2]^2)/sqrt(n))
cat(sprintf("Misspecified outcome, score with correct / wrong GPS: %.4f / %.4f (targets 0 / -0.64)\n",
            correct_pi[2], both_wrong[2]))

# Test estimation with a practical outcome and GPS estimated only on observed data.
for (response in c("linear", "quadratic")) for (loading in c("dense", "sparse")) {
  sim <- simulate_tractable_csdr(160, 4, response, loading, noise_sd = 0.35, gamma = 0.4, seed = 721)
  prep <- nabi_prepare(sim$Y, sim$X, sim$C, reference = normal, m = 144, seed = 43)
  fit <- fit_nabi_general(d = sim$d, prepared = prep, bandwidth = 0.35,
                          control = list(iter.max = 60))
  err <- distance(fit$subspace, sim$beta_true)
  cat(sprintf("practical %s %s distance %.4f objective %.5g ESS %.1f iterations %d\n",
              response, loading, err, fit$objective, fit$diagnostics$weight_ess, fit$iterations))
  stopifnot(err < 0.65, fit$objective <= fit$diagnostics$initial_objective + 1e-8,
            identical(fit$d, sim$d), is.na(fit$estimated_dimension))
  near(crossprod(fit$subspace), diag(sim$d))
  repeated <- nabi_score_general(fit$subspace, prep, 0.35)
  near(fit$score, repeated)
  if (sim$d == 2) {
    rotated <- fit$subspace %*% matrix(c(1, 1, -1, 1), 2) / sqrt(2)
    near(nabi_score_general(rotated, prep, 0.35), repeated)
  }
}
# One-factor sensitivity on the last (sparse quadratic) data set. Nested
# draws isolate integration size from the independent link-training sample.
configs <- c("baseline", "start", "draws", "bandwidth", "features", "tolerance")
for (setting in configs) {
  use_draws <- if (setting == "draws") prep$draws[1:72, ] else prep$draws
  map <- if (setting == "features") "linear" else "quadratic"
  common <- nabi_prepare(sim$Y, sim$X, sim$C, normal, prep$nuisance, features = map,
                         draws = use_draws, training_draws = prep$training_draws)
  set.seed(927)
  init <- if (setting == "start") matrix(rnorm(8), 4, 2) else NULL
  bw <- if (setting == "bandwidth") 0.7 else 0.35
  tol <- if (setting == "tolerance") 1e-5 else 1e-10
  f <- fit_nabi_general(d = 2, prepared = common, start = init, bandwidth = bw,
                        control = list(iter.max = 60, rel.tol = tol))
  err <- distance(f$subspace, sim$beta_true)
  stopifnot(is.finite(err), f$objective <= f$diagnostics$initial_objective + 1e-8)
  cat(sprintf("sensitivity %-9s distance %.4f objective %.5g iterations %d converged %s\n",
              setting, err, f$objective, f$iterations, f$converged))
}
cat("General comparator tests passed\n")
