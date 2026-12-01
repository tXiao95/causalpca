# Run from repository root. Set NABI_SIM1_DIR to a pinned upstream Sim1 checkout
# to additionally compare two independent implementations on identical inputs.
source("R/nabi_published.R")
close_to <- function(x, y, tol = 1e-8) stopifnot(max(abs(x - y)) < tol)
upstream <- Sys.getenv("NABI_SIM1_DIR")
if (nzchar(upstream)) {
  orig <- new.env()
  orig$mvrnorm <- MASS::mvrnorm
  orig$dmvnorm <- mvtnorm::dmvnorm
  orig$coredata <- zoo::coredata
  orig$hist <- function(...) invisible(NULL)
  for (f in c("data", "propensity", "regression", "derivatives", "analysis"))
    sys.source(file.path(upstream, paste0(f, "_sim1.R")), orig)
}
for (p in c(6L, 12L)) {
  n <- 72L
  s <- nabi_case2(n, p, seed = 17)
  set.seed(82)
  prep <- nabi_published_prepare(s$Y, s$X, s$C)
  b <- s$true_beta
  alpha <- cbind(s$X, s$X^2)
  ar <- cbind(prep$draws, prep$draws^2)
  score_direct <- drop(crossprod(alpha, prep$weights * (drop(s$Y) - prep$observed)) / n +
                       crossprod(ar, rowMeans(prep$grid) - ar %*% as.vector(b)) / nrow(ar))
  close_to(nabi_published_score(b, prep), score_direct)
  # Independent root of the affine AIPW score provides a small deterministic fit check.
  root <- solve(crossprod(ar) / nrow(ar), score_direct) + as.vector(b)
  close_to(nabi_published_score(root, prep), numeric(2*p))
  if (p == 6L) {
    fit <- fit_nabi_published(prepared = prep, maxit = 20)
    stopifnot(fit$converged, fit$objective < 0.01, fit$iterations > 0)
    cat(sprintf("Case 2 p=6 n=%d draws=100 iterations=%d objective=%.9g coefficient error=%.4f\n",
                n, fit$iterations, fit$objective, sqrt(sum((fit$coefficients - b)^2))))
  }
  if (!nzchar(upstream)) next
  set.seed(17)
  raw <- orig$generate_data(n, p, 2)
  close_to(raw$Y, s$Y)
  close_to(raw$A, s$X)
  close_to(raw$C, s$C)
  set.seed(82)
  invisible(capture.output(ps <- orig$get_fA_fAC(n, p, 2, raw$C, raw$A, raw$Y, raw$dat, "dmvnorm", 100)))
  or <- orig$get_regression(n, p, raw$C, raw$A, raw$Y, raw$dat, "GLM", 100, ps$A_sample)
  close_to(prep$weights, ps$fA_fAC)
  close_to(prep$draws, ps$A_sample)
  close_to(prep$observed, or$y_ac)
  close_to(as.vector(prep$grid), as.vector(or$Yrep))
  # Feed exactly the same nuisance arrays to both score implementations.
  prep$observed <- drop(or$y_ac)
  prep$grid <- matrix(or$Yrep, 100, n)
  prep$weights <- ps$fA_fAC
  prep$draws <- ps$A_sample
  inputs <- list(A_sample = ps$A_sample, A = raw$A, C = raw$C, Y = raw$Y,
                 y_ac = or$y_ac, Yrep = or$Yrep, Sigma = cov(raw$dat),
                 alpha = lapply(seq_len(n), function(i) cbind(raw$A[i, ], raw$A[i, ]^2)),
                 fA_fAC = ps$fA_fAC)
  for (method in c("AIPW", "IPW", "Reg")) {
    args <- c(inputs, list(weight = method != "Reg", augment = method == "AIPW"))
    for (beta in list(b, b + 0.3)) {
      score <- do.call(orig$get_r_beta, c(list(beta = beta, p = p, d = 2), args))
      close_to(nabi_published_score(beta, prep, method), score, 1e-11)
    }
    if (p == 6L) {
      adapted <- if (method == "AIPW") fit else fit_nabi_published(prepared = prep, method = method, maxit = 100)
      stopifnot(adapted$converged)
      run_args <- c(args, list(beta = cbind(rep(1, p), rep(-1, p)),
                               threshold = 0.1, delta = 0.001, mu = 0.01, lambda = 1))
      trace <- capture.output(verified <- do.call(orig$run_analysis, run_args))
      error <- max(abs(verified$est_beta - adapted$coefficients))
      close_to(verified$est_beta, adapted$coefficients, 5e-6)
      stopifnot(sum(grepl("repeat #", trace, fixed = TRUE)) == adapted$iterations)
      cat(sprintf("Upstream complete %s optimizer max coefficient difference %.3g\n", method, error))
    }
  }
}
# One data set at the sample size and uninterrupted RNG stream in main_sim1.R.
s <- nabi_case2(n = 200, p = 6, seed = 0)
fit <- fit_nabi_published(s$Y, s$X, s$C, maxit = 30)
stopifnot(fit$converged, all(is.finite(fit$score)))
cat(sprintf("Case 2 p=6 n=200 draws=100 iterations=%d objective=%.9g coefficient error=%.4f\n",
            fit$iterations, fit$objective, sqrt(sum((fit$coefficients - s$true_beta)^2))))
cat("Published comparator tests passed\n")
