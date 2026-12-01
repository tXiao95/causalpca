# Adapted from Razieh Nabi's Simulations/Sim1, revision 608fc35.
# Copyright (c) 2022 Razieh Nabi. MIT license in LICENSE-Nabi.txt.
nabi_case2 <- function(n = 200L, p = 6L, seed = NULL) {
  stopifnot(n >= 2, p %in% c(6L, 12L))
  if (!is.null(seed)) set.seed(seed)
  C <- MASS::mvrnorm(n, numeric(4), diag(4))
  colnames(C) <- paste0("C", 1:4)
  X <- MASS::mvrnorm(n, numeric(p), toeplitz(0.5^(0:(p - 1))))
  # Match the order of additions in the authors' generator.
  signs <- rbind(c(1,1,1,1), c(-1,1,-1,1), c(1,-1,-1,1),
                 c(-1,1,1,-1), c(1,1,-1,1), c(-1,1,1,1))
  for (j in 1:6) for (k in 1:4) X[, j] <- X[, j] + signs[j, k] * C[, k]
  if (p == 12) {
    X[, 7:9] <- X[, 7:9] + C[, 1:3]
    X[, 10:12] <- X[, 10:12] - C[, 1:3]
  }
  colnames(X) <- paste0("A", seq_len(p))
  b <- matrix(0, p, 2)
  b[1:6, ] <- cbind(rep(1, 6), rep(c(1, -1), 3)) / sqrt(6)
  Y <- X %*% b[, 1] + X^2 %*% b[, 2] + rowSums(C) + rowSums(X) * rowSums(C) + rnorm(n)
  list(X = X, A = X, C = C, Y = Y, true_beta = b, dat = data.frame(C, X, Y))
}

nabi_published_prepare <- function(Y, X, C, m = 100L, draws = NULL) {
  X <- as.matrix(X)
  C <- as.matrix(C)
  n <- nrow(X)
  p <- ncol(X)
  stopifnot(length(Y) == n, nrow(C) == n, ncol(C) == 4, p %in% c(6, 12))
  covariance <- cov(cbind(C, X, Y))
  ix <- 4 + seq_len(p)
  sxx <- covariance[ix, ix]
  gain <- covariance[ix, 1:4] %*% solve(covariance[1:4, 1:4])
  conditional_cov <- sxx - gain %*% covariance[1:4, ix]
  conditional_mean <- C %*% t(gain)
  if (is.null(draws)) draws <- MASS::mvrnorm(m, numeric(p), sxx)
  draws <- as.matrix(draws)
  stopifnot(ncol(draws) == p, nrow(draws) >= 2)
  density <- vapply(seq_len(n), function(i)
    mvtnorm::dmvnorm(X[i, ], conditional_mean[i, ], conditional_cov), numeric(1))
  raw <- mvtnorm::dmvnorm(X, numeric(p), sxx) / density
  outliers <- boxplot.stats(raw)$out
  upper <- if (length(outliers)) min(outliers) else max(raw)
  weights <- pmin(pmax(raw, 0.0001), upper)
  design <- cbind(X, X^2, C, X * rowSums(C))
  warnings <- character()
  fit <- withCallingHandlers(glm.fit(design, as.numeric(Y), family = gaussian(), intercept = FALSE),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  b <- fit$coefficients
  if (anyNA(b)) {
    warnings <- c(warnings, "Applied the upstream GLM aliased-coefficient rule")
    b[5:6] <- b[5:6] / 2
    b[p + 5:6] <- b[5:6]
  }
  predict_mean <- function(x, c) {
    x %*% b[seq_len(p)] + x^2 %*% b[p + seq_len(p)] +
      c %*% b[2*p + 1:4] + x %*% b[2*p + 4 + seq_len(p)] * rowSums(c)
  }
  m <- nrow(draws)
  grid <- predict_mean(draws[rep(seq_len(m), n), , drop = FALSE],
                       C[rep(seq_len(n), each = m), , drop = FALSE])
  list(Y = as.numeric(Y), X = X, C = C, draws = draws, weights = weights,
       raw_weights = raw, upper = upper, observed = drop(predict_mean(X, C)),
       grid = matrix(grid, m, n), regression = fit, outcome_coefficients = b,
       gain = gain, conditional_cov = conditional_cov, reference_cov = sxx, warnings = warnings)
}

nabi_published_score <- function(beta, prepared, method = c("AIPW", "IPW", "Reg")) {
  method <- match.arg(method)
  x <- prepared$X
  if (length(beta) != 2L*ncol(x) || (!is.null(dim(beta)) && !identical(dim(beta), c(ncol(x), 2L))))
    stop("Expected two p-dimensional polynomial coefficient blocks")
  b <- matrix(beta, nrow = ncol(x), ncol = 2)
  observed_msm <- x %*% b[, 1] + x^2 %*% b[, 2]
  a <- prepared$draws
  draw_msm <- a %*% b[, 1] + a^2 %*% b[, 2]
  features <- cbind(a, a^2)
  total <- matrix(0, ncol(x), 2)
  for (i in seq_len(nrow(x))) {
    alpha <- cbind(x[i, ], x[i, ]^2)
    u <- (prepared$Y[i] - observed_msm[i]) * alpha
    term <- switch(method, Reg = u, IPW = prepared$weights[i] * u, AIPW = {
      conditional <- (prepared$observed[i] - observed_msm[i]) * alpha
      integral <- t(t(prepared$grid[, i] - draw_msm) %*% features) / nrow(a)
      prepared$weights[i] * (u - conditional) + matrix(integral, ncol(x), 2)
    })
    total <- total + term
  }
  as.vector(total / nrow(x))
}

fit_nabi_published <- function(Y = NULL, X = NULL, C = NULL, prepared = NULL,
                               method = c("AIPW", "IPW", "Reg"), m = 100L, draws = NULL,
                               start = NULL, threshold = 0.1, delta = 0.001,
                               mu = 0.01, lambda = 1, maxit = Inf) {
  method <- match.arg(method)
  clock <- function() unname(proc.time()[3])
  begin <- clock()
  if (is.null(prepared)) prepared <- nabi_published_prepare(Y, X, C, m, draws)
  p <- ncol(prepared$X)
  if (is.null(start)) start <- cbind(rep(1, p), rep(-1, p))
  stopifnot(identical(dim(start), c(p, 2L)), threshold >= 0, delta > 0, maxit >= 1)
  b <- as.vector(start)
  objective <- function(b) sum(nabi_published_score(b, prepared, method)^2)
  steps <- diag(delta, length(b))
  gradient <- function(b) vapply(seq_along(b), function(j)
    (objective(b + steps[, j]) - objective(b - steps[, j])) / (2 * delta), numeric(1))
  setup_done <- clock()
  history <- list()
  warnings <- prepared$warnings
  converged <- FALSE
  it <- 0L
  repeat {
    it <- it + 1L
    grad <- gradient(b)
    hess <- t(vapply(seq_along(b), function(j)
      (gradient(b + steps[, j]) - gradient(b - steps[, j])) / (2 * delta), numeric(length(b))))
    step <- tryCatch((lambda / it) * solve(hess + diag(mu, length(b))) %*% grad,
                     error = function(e) {warnings <<- c(warnings, conditionMessage(e)); NULL})
    if (is.null(step) || any(!is.finite(step))) break
    new_b <- b - as.vector(step)
    change <- sqrt(sum((new_b - b)^2))
    b <- new_b
    grad_norm <- round(sqrt(sum(gradient(b)^2)), 3)
    history[[it]] <- c(step = change, gradient_rounded = grad_norm, objective = objective(b))
    converged <- grad_norm <= threshold && change <= threshold
    if (converged || it >= maxit) break
  }
  if (!converged) warnings <- c(warnings, "Newton updates stopped before both criteria were met")
  b <- matrix(b, p, 2)
  embedded <- rbind(cbind(b[, 1], numeric(p)), cbind(numeric(p), b[, 2]))
  embedding <- qr(embedded)
  list(coefficients = b, subspace = qr.Q(embedding)[, seq_len(embedding$rank), drop = FALSE],
       target = "Two polynomial indices in (X, X^2) feature coordinates", d = 2L,
       estimated_dimension = NA_integer_, objective = objective(b), score = nabi_published_score(b, prepared, method),
       converged = converged, iterations = it, history = do.call(rbind, history),
       nuisance = prepared, method = method, warnings = warnings,
       runtime = c(preparation = setup_done - begin, optimization = clock() - setup_done))
}
