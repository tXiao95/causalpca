# From repository root: Rscript code/validation/test_tractable_csdr.R [--integration]
source("R/tractable_csdr.R")
source("R/nabi_polynomial_benchmark.R")
source("R/tractable_nuisance.R")
source("R/misc.R")
source("R/pCCA.R")

near <- function(x, y, tol = 1e-10) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            max(abs(x - y)) <= tol)
}
mc_check <- function(draws, target) {
  error <- abs(mean(draws) - target)
  stopifnot(is.finite(error), error <= 6 * sd(draws) / sqrt(length(draws)) + 1e-10)
  error
}
repeat_row <- function(x, n) matrix(x, n, length(x), byrow = TRUE)
responses <- c("linear", "quadratic", "interaction", "sinusoidal")
g <- function(z, response) switch(response, linear = rowSums(z),
  quadratic = z[, 1] + z[, 2]^2, interaction = z[, 1] * z[, 2],
  sinusoidal = rowSums(sin(z)))

cat("Dimensions, reproducibility and loadings\n")
for (p in c(4, 12, 40)) for (loading in c("sparse", "dense")) for (response in responses) {
  s <- simulate_tractable_csdr(17, p, response, loading, gamma = 0.7, noise_sd = 0, seed = 9)
  again <- simulate_tractable_csdr(17, p, response, loading, gamma = 0.7, noise_sd = 0, seed = 9)
  stopifnot(identical(s$X, again$X), identical(s$C, again$C), identical(s$Y, again$Y),
            all(dim(s$X) == c(17, p)), all(dim(s$C) == c(17, 4)), length(s$Y) == 17,
            s$d == if (response == "linear") 1L else 2L, all(dim(s$Z) == c(17, s$d)))
  Q <- s$truth$directions
  expected <- if (loading == "sparse") diag(p)[, 1:3] else
    cbind(rep(1, p), rep(c(1, -1), p / 2), rep(c(1, 1, -1, -1), p / 4)) / sqrt(p)
  near(Q, expected)
  near(crossprod(Q), diag(3))
  near(crossprod(s$beta_true), diag(s$d))
  near(s$P_beta, Pi(s$beta_true))
  z <- s$X %*% Q[, 1:2]
  near(s$mu_X, g(z, response))
  near(s$mu_X, do.call(s$h_Z_fun, unname(as.list(as.data.frame(s$Z)))))
  near(s$Y, s$mu_X + s$C[, 1] + s$C[, 2] + 2 * s$C[, 3] + 0.7 * s$C[, 4] * z[, 1])
}
stopifnot(nrow(simulate_tractable_csdr(1)$X) == 1L)
set.seed(10)
s1 <- simulate_tractable_csdr(10)
set.seed(10)
stopifnot(identical(s1$Y, simulate_tractable_csdr(10)$Y))
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(fails(simulate_tractable_csdr(10, 6)), fails(simulate_tractable_csdr(0)),
          fails(simulate_tractable_csdr(2, noise_sd = -1)),
          fails(s1$truth$reduce(matrix(1, 8, 2))), fails(s1$truth$reduce(diag(4))),
          fails(s1$truth$outcome(s1$X[1, ], s1$C)))

# A small fold exercises the dual ridge solve, constant columns and weights.
small <- data.frame(s1$X, constant = 1)
weighted <- csdr_quadratic_fitter(s1$Y, small, obsWeights = c(2, rep(1, 9)))
idx <- c(1, 1:10)
duplicated_fit <- csdr_quadratic_fitter(s1$Y[idx], small[idx, ])
near(predict(weighted, small[1:2, rev(names(small))]), predict(duplicated_fit, small[1:2, ]))

cat("Conditional and marginal covariance\n")
s <- simulate_tractable_csdr(8000, 8, gamma = 0.7, seed = 723)
law <- s$truth
Q <- law$directions
D <- cbind(0.5 * Q[, 1], 0.5 * Q[, 2], 0.6 * Q[, 3], 0)
U <- s$X - tcrossprod(s$C, D)
S <- diag(8) + tcrossprod(D)
near(law$conditional_mean(s$C), tcrossprod(s$C, D))
near(law$marginal_mean, numeric(8))
near(law$marginal_cov, S)
near(law$conditional_cov, diag(8))
# Entrywise Wishart standard errors for Gaussian sample covariance.
check_cov <- function(x, sigma) {
  err <- abs(cov(x) - sigma)
  se <- sqrt((outer(diag(sigma), diag(sigma)) + sigma^2) / (nrow(x) - 1))
  stopifnot(all(err < 6 * se))
  max(err)
}
cat(sprintf("max absolute covariance error: X|C %.5f, X %.5f\n",
            check_cov(U, diag(8)), check_cov(s$X, S)))
invisible(check_cov(cbind(s$C, U), diag(12)))
invisible(mc_check((s$Y - law$outcome(s$X, s$C))^2, 1))

cat("Gaussian conditional means, reduced ERS and GPS\n")
set.seed(843)
N <- 4096
C <- matrix(rnorm(N * 4), N, 4)
U <- matrix(rnorm(N * 8), N, 8)
x <- rnorm(8)
fixed_x <- repeat_row(x, N)
c0 <- c(0.2, -0.4, 0.8, 0.9)
fixed_c <- repeat_row(c0, N)
post_cov <- solve(diag(4) + crossprod(D))
post_mean <- drop(post_cov %*% crossprod(D, x))
post_c <- sweep(C %*% chol(post_cov), 2, post_mean, "+")
rot <- qr.Q(qr(matrix(rnorm(64), 8)))
errors <- c(causal = 0, observational = 0, reduced = 0, reduced_ers = 0, density = 0)
for (response in responses) {
  law <- tractable_csdr_truth(response = response, gamma = 0.7)
  direct <- function(X, C) {
    z <- X %*% Q[, 1:2]
    g(z, response) + C[, 1] + C[, 2] + 2 * C[, 3] + 0.7 * C[, 4] * z[, 1]
  }
  errors["causal"] <- max(errors["causal"], mc_check(direct(fixed_x, C), law$ers(x)))
  errors["observational"] <- max(errors["observational"],
                                  mc_check(direct(fixed_x, post_c), law$observational_mean(x)))
  mc_check(direct(U + tcrossprod(fixed_c, D), fixed_c), law$mean_y_c(c0))
  for (A in list(rot[, 1, drop = FALSE], rot[, 1:3], rot, Q[, 1:2])) {
    red <- law$reduce(A)
    t0 <- drop(x %*% A)
    fixed_t <- repeat_row(t0, N)
    # Replace the component along A in independent conditional Gaussian draws.
    condition_x <- function(C) {
      raw <- tcrossprod(C, D) + U
      raw + tcrossprod(fixed_t - raw %*% A, A)
    }
    errors["reduced"] <- max(errors["reduced"],
      mc_check(direct(condition_x(fixed_c), fixed_c), red$outcome(t0, c0)))
    errors["reduced_ers"] <- max(errors["reduced_ers"],
      mc_check(direct(condition_x(C), C), red$ers(t0)))
    errors["density"] <- max(errors["density"],
      mc_check(red$gps(fixed_t, C), red$marginal_density(t0)))
    near(red$conditional_mean(c0), drop(c0 %*% t(D) %*% A))
    near(red$conditional_cov, diag(ncol(A)))
    near(red$gps(t0, c0, log = TRUE), sum(dnorm(t0, c0 %*% t(D) %*% A, 1, log = TRUE)))
    St <- crossprod(A, S %*% A)
    near(red$marginal_cov, St)
    near(red$marginal_density(t0, log = TRUE),
         -0.5 * (length(t0) * log(2 * pi) + log(det(St)) + sum(t0 * solve(St, t0))))
    if (ncol(A) == 8) near(red$outcome(t0, c0), direct(matrix(x, 1), matrix(c0, 1)))
  }
}
print(signif(errors, 4))

cat("Observational subspaces and quadratic projection errors\n")
for (tau in c(0, 2, -1)) for (response in responses) {
  law <- tractable_csdr_truth(response = response, tau = tau, gamma = 1.1)
  # Numerical gradients of an independent mean from the Gaussian posterior.
  mean_ref <- function(X) {
    z <- X %*% Q[, 1:2]
    g(z, response) + drop(X %*% D %*% post_cov %*% c(1, 1, tau, 0))
  }
  probe <- U[1:24, ]
  gradient <- sapply(seq_len(8), function(j) {
    step <- repeat_row(diag(8)[, j] * 1e-4, nrow(probe))
    (mean_ref(probe + step) - mean_ref(probe - step)) / 2e-4
  })
  sv <- svd(gradient)
  grad_basis <- sv$v[, sv$d > 1e-7, drop = FALSE]
  near(law$observational_mean(probe), mean_ref(probe))
  near(Delta(grad_basis, law$observational_basis), 0, 1e-8)
  if (response == "quadratic") {
    near(law$projection_errors["MAVE"], Delta(grad_basis, Q[, 1:2]), 1e-8)
    near(law$projection_errors["pCCA_rank1"], Delta(law$pcca_basis, Q[, 1:2]))
  }
}
# Antithetic rows annihilate cubic moments. The even part of the
# residualized outcome has zero covariance with residualized X.
s <- simulate_tractable_csdr(80, gamma = 0.9, noise_sd = 0, seed = 531)
X <- rbind(s$X, -s$X)
C <- rbind(s$C, -s$C)
pcca <- pCCA(s$truth$outcome(X, C), X, C)[, 1, drop = FALSE]
near(Delta(pcca, s$truth$pcca_basis), 0)
cat(sprintf("MAVE %.6f, rank-one pCCA %.6f\n",
            s$truth$projection_errors["MAVE"], Delta(pcca, s$beta_true)))

cat("Signal magnitude across exposure dimensions\n")
v_z <- 1 + 0.5^2
variances <- c(linear = 2 * v_z, quadratic = v_z + 2 * v_z^2,
               interaction = v_z^2, sinusoidal = 1 - exp(-2 * v_z))
for (p in c(4, 16, 64)) {
  s <- simulate_tractable_csdr(4000, p, seed = 628 + p)
  for (response in responses) {
    law <- tractable_csdr_truth(p, response)
    z <- law$directions[, 1:2]
    near(crossprod(z, law$marginal_cov %*% z), v_z * diag(2))
    mu <- law$ers(s$X)
    mc_check((mu - if (response == "quadratic") v_z else 0)^2, variances[response])
  }
  cat(sprintf("p=%d quadratic signal variance %.4f (population %.4f)\n",
              p, var(s$mu_X), variances["quadratic"]))
}

cat("Nabi coordinatewise polynomial benchmark\n")
for (p in c(6, 12)) {
  s <- simulate_nabi_polynomial(128, p, noise_sd = 0, seed = 42)
  b <- s$true_beta
  stopifnot(s$d == 6, all(dim(b) == c(p, 2)), all(names(s$dat) == c(colnames(s$C), colnames(s$A), "Y")))
  near(s$mu_X, s$A %*% b[, 1] + (s$A^2) %*% b[, 2])
  design <- cbind(s$A, s$A^2, s$C)
  near(lm.fit(design, s$Y)$coefficients, c(b, 1, 1, 2, 0))
  near(s$truth$reduce(s$beta_true)$ers(s$Z), s$mu_X)
  stopifnot(qr(diag(2 * b[, 2]))$rank == s$d)
}

# Optional, offline test against a local copy of the authors' Sim1 score.
nabi_file <- Sys.getenv("NABI_SIM1_DERIVATIVES")
if (nzchar(nabi_file)) {
  original <- new.env()
  sys.source(nabi_file, envir = original)
  s <- simulate_nabi_polynomial(16, noise_sd = 0, seed = 762)
  A <- rbind(s$A, -s$A)
  C <- rbind(s$C, -s$C)
  law <- s$truth
  Y <- law$outcome(A, C)
  sample_A <- A[1:8, , drop = FALSE]
  red <- law$reduce(diag(ncol(A)))
  log_weight <- red$marginal_density(A, log = TRUE) - red$gps(A, C, log = TRUE)
  score <- function(b) original$get_r_beta(
    beta = b, A_sample = sample_A, p = ncol(A), d = 2, A = A, C = C, Y = Y,
    y_ac = Y, Yrep = rep(law$ers(sample_A), nrow(C)) + rep(C %*% c(1, 1, 2, 0), each = nrow(sample_A)),
    Sigma = law$marginal_cov, alpha = lapply(seq_len(nrow(A)), function(i) cbind(A[i, ], A[i, ]^2)),
    fA_fAC = exp(log_weight), weight = TRUE, augment = TRUE)
  # Centered confounders cancel the augmentation at the correct polynomial.
  at_truth <- max(abs(score(s$true_beta)))
  perturbed <- s$true_beta
  perturbed[1, 1] <- perturbed[1, 1] + 0.25
  stopifnot(at_truth < 1e-12, max(abs(score(perturbed))) > 1e-3)
  cat(sprintf("Original Nabi augmented score at truth: %.3g\n", at_truth))
}

if ("--integration" %in% commandArgs(trailingOnly = TRUE)) {
  cat("Existing S3, ERS, csMAVE and Super Learner interfaces\n")
  for (pkg in c("data.table", "MAVE", "mvtnorm", "SuperLearner"))
    stopifnot(requireNamespace(pkg, quietly = TRUE))
  # This source file also eagerly initializes torch. Load the actual S3
  # definitions under test without initializing a neural network runtime.
  for (expr in parse("R/nuisance_outcome_regression.R")) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        as.character(expr[[2]]) %in% c("outcome_model", "predict.outcome_model")) eval(expr)
  }
  for (file in c("nuisance_gps", "nuisance_outcome_C", "estimate_ERS", "crossfit_ERS",
                 "estimate_residualized_pair", "estimate_pseudo_outcomes",
                 "compute_new_response_and_exposure", "csMAVE")) source(paste0("R/", file, ".R"))
  s <- simulate_tractable_csdr(96, p = 4, gamma = 0.7, seed = 155)
  rotation <- qr.Q(qr(matrix(rnorm(8), 4)))
  train <- 1:64
  test <- 65:96
  for (A in list(rotation[, 1, drop = FALSE], rotation, diag(4))) {
    T <- s$X %*% A
    colnames(T) <- paste0("index_", seq_len(ncol(T)))
    o <- csdr_oracle_fitters(s$truth, A)
    red <- s$truth$reduce(A)
    C <- s$C
    df <- data.frame(T, C)[test, rev(seq_len(ncol(T) + 4))]
    om <- outcome_model(s$Y[train], T[train, , drop = FALSE], C[train, ], o$outcome_fitter)
    gm <- gps_model(T[train, , drop = FALSE], C[train, ], o$gps_fitter)
    near(predict(om, df), red$outcome(T[test, , drop = FALSE], C[test, ]))
    near(predict(gm, df), red$gps(T[test, , drop = FALSE], C[test, ]))
    near(predict(gm, df, log = TRUE), red$gps(T[test, , drop = FALSE], C[test, ], log = TRUE))
    cm <- train_nuisance_models(s$Y[train], T[train, , drop = FALSE], C[train, ], o$C_fitter)
    rp <- estimate_residualized_pair(s$Y, T, C, cm)
    near(rp$Ytilde, s$Y - s$truth$mean_y_c(C))
    near(rp$Xtilde, T - red$conditional_mean(C))
    grid <- T[1:3, , drop = FALSE]
    target <- vapply(1:3, function(i) mean(red$outcome(repeat_row(grid[i, ], nrow(C)), C)), numeric(1))
    ra <- suppressWarnings(estimate_ERS(s$Y, T, C, grid, estimator = "RA", out_model = om))
    near(ra, target)
    cf <- crossfit_ERS(s$Y, T, C, grid, estimator = "DR", L = 2, h = 1,
                       outcome_fitter = o$outcome_fitter, gps_fitter = o$gps_fitter)
    stopifnot(nrow(cf$results) == 3, all(is.finite(cf$results$estimate)))
    practical_gps <- gps_model(T[train, , drop = FALSE], C[train, ], csdr_gaussian_gps_fitter)
    linear_fit <- lm.fit(cbind(1, C[train, ]), T[train, , drop = FALSE])
    resid_test <- T[test, , drop = FALSE] - cbind(1, C[test, ]) %*% linear_fit$coefficients
    fitted_cov <- cov(as.matrix(linear_fit$residuals)) + diag(1e-8, ncol(T))
    near(predict(practical_gps, df), pmax(1e-16, mvtnorm::dmvnorm(resid_test, sigma = fitted_cov)))
  }
  o <- csdr_oracle_fitters(s$truth)
  pseudo <- suppressWarnings(compute_new_response_and_exposure(
    s$Y, s$X, s$C, method = c("RA", "DR", "PO", "RP"), L = 2,
    outcome_fitter = o$outcome_fitter, gps_fitter = o$gps_fitter, C_fitter = o$C_fitter))
  stopifnot(all(vapply(pseudo$new_Y, function(y) length(y) == 96 && all(is.finite(y)), logical(1))))
  near(pseudo$new_X$RP, s$X - s$truth$conditional_mean(s$C))
  near(pseudo$new_Y$RP, s$Y - s$truth$mean_y_c(s$C))
  practical_rp <- train_nuisance_models(s$Y, s$X, s$C, csdr_linear_fitter)
  near(predict(practical_rp$Y_model, data.frame(s$C)), lm.fit(cbind(1, s$C), s$Y)$fitted.values)
  mave <- suppressWarnings(csMAVE(s$Y, s$X, s$C, method = "RA",
    args_compute_new_response = list(L = 2, outcome_fitter = o$outcome_fitter)))
  stopifnot(identical(dim(mave$mave_fit$dir[[2]]), c(4L, 2L)),
            all(is.finite(mave$mave_fit$dir[[2]])))

  # Held-out, noiseless quadratic regression checks actual learner predictions.
  s <- simulate_tractable_csdr(180, p = 4, gamma = 0.7, noise_sd = 0, seed = 273)
  train <- 1:140
  test <- 141:180
  for (fitter in list(csdr_quadratic_fitter, csdr_sl_fitter)) {
    args <- if (identical(fitter, csdr_sl_fitter)) list(quadratic = TRUE) else list()
    model <- do.call(outcome_model, c(list(Y = s$Y[train], X = s$X[train, ],
                    C = s$C[train, ], mu_fitter = fitter), args))
    yhat <- predict(model, data.frame(s$X[test, ], s$C[test, ]))
    stopifnot(sqrt(mean((yhat - s$Y[test])^2)) < 0.05)
    if (identical(fitter, csdr_sl_fitter)) {
      stopifnot(all(!model$inner_fit$errorsInLibrary), all(!model$inner_fit$errorsInCVLibrary))
      cat(sprintf("held-out polynomial Super Learner RMSE %.5f\n", sqrt(mean((yhat - s$Y[test])^2))))
    }
  }
}
cat("All requested checks passed for this test mode.\n")
