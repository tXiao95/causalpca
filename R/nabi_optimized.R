# Source nabi_general.R before using the linear-index estimator.
nabi_gaussian_nu <- function(B, z, prepared) {
  ref <- prepared$reference
  if (!isTRUE(ref$gaussian) || !is.character(prepared$features) ||
      !prepared$features %in% c("linear", "quadratic"))
    stop("Analytic nu requires a Gaussian reference and a built-in feature map")
  SB <- ref$covariance %*% B
  gain <- solve(crossprod(B, SB), t(SB))
  mean <- sweep(sweep(z, 2, drop(ref$mean %*% B)) %*% gain, 2, ref$mean, "+")
  if (prepared$features == "linear") return(mean)
  conditional_cov <- ref$covariance - SB %*% gain
  offset <- c(numeric(nrow(B)),
              conditional_cov[upper.tri(conditional_cov, diag = TRUE)])
  sweep(nabi_features(mean, "quadratic"), 2, offset, "+")
}

# Chunk the kernel matrix and share it across all response/feature columns.
nabi_fast_kernel <- function(train, at, responses, bandwidth) {
  stopifnot(is.finite(bandwidth), bandwidth > 0)
  responses <- as.matrix(responses)
  out <- matrix(NA_real_, nrow(at), ncol(responses))
  train_norm <- rowSums(train^2)
  block <- max(1, floor(250000 / nrow(train)))
  for (i in seq(1, nrow(at), by = block)) {
    ix <- i:min(nrow(at), i + block - 1)
    # The query norm cancels when normalizing each row.
    dist <- sweep(-2 * tcrossprod(at[ix, , drop = FALSE], train), 2, train_norm, "+")
    nearest <- dist[cbind(seq_along(ix), max.col(-dist, ties.method = "first"))]
    w <- exp(-(dist - nearest) / (2 * bandwidth^2))
    out[ix, ] <- (w %*% responses) / rowSums(w)
  }
  out
}

nabi_score_optimized <- function(B, prepared, bandwidth, ell = NULL, nu = NULL) {
  B <- nabi_basis(B, ncol(prepared$X))
  train <- prepared$training_draws %*% B
  obs <- seq_along(prepared$Y)
  z <- rbind(prepared$X %*% B, prepared$draws %*% B)
  zr <- z[-obs, , drop = FALSE]
  if (is.null(nu) && isTRUE(prepared$reference$gaussian) && is.character(prepared$features))
    nu <- nabi_gaussian_nu
  kernel_nu <- is.null(nu) || identical(nu, "kernel")
  if (kernel_nu && is.null(ell)) {
    fitted <- nabi_fast_kernel(train, z, cbind(prepared$train_mean, prepared$alpha_train), bandwidth)
    l <- fitted[-obs, 1]
    v <- fitted[, -1, drop = FALSE]
  } else {
    l <- if (is.null(ell)) nabi_fast_kernel(train, zr, prepared$train_mean, bandwidth) else
      ell(B, zr, prepared)
    v <- if (kernel_nu) nabi_fast_kernel(train, z, prepared$alpha_train, bandwidth) else
      nu(B, z, prepared)
  }
  v <- as.matrix(v)
  l <- as.numeric(l)
  stopifnot(length(l) == nrow(zr), nrow(v) == nrow(z), ncol(v) == ncol(prepared$alpha),
            all(is.finite(l)), all(is.finite(v)))
  observed <- crossprod(prepared$weighted_residual, prepared$alpha - v[obs, , drop = FALSE])
  integral <- crossprod(prepared$draw_mean - l, prepared$alpha_draws - v[-obs, , drop = FALSE])
  drop(observed / length(obs) + integral / length(l))
}

# Riemannian steepest descent. Finite differences are taken in an orthonormal
# Grassmann tangent frame. Each accepted step retracts to a new QR frame.
nabi_grassmann_optimizer <- function(start, objective, control) {
  options <- list(maxit = 100L, grad_tol = 1e-5, fd = 1e-4, step_min = 1e-10)
  if (length(setdiff(names(control), names(options)))) stop("Unknown Grassmann control")
  options <- modifyList(options, control)
  stopifnot(options$maxit >= 1, options$fd > 0, options$grad_tol > 0,
            options$step_min > 0, options$step_min < 1)
  B <- start
  p <- nrow(B)
  d <- ncol(B)
  value <- objective(B)
  converged <- FALSE
  status <- "Grassmann iteration limit reached"
  steps <- 0L
  for (iter in seq_len(options$maxit)) {
    N <- qr.Q(qr(B), complete = TRUE)[, (d+1):p, drop = FALSE]
    G <- matrix(0, p-d, d)
    for (j in seq_len(d)) for (i in seq_len(p-d)) {
      plus <- minus <- B
      plus[, j] <- B[, j] + options$fd * N[, i]
      minus[, j] <- B[, j] - options$fd * N[, i]
      G[i, j] <- (objective(qr.Q(qr(plus))) - objective(qr.Q(qr(minus)))) / (2 * options$fd)
    }
    squared_norm <- sum(G^2)
    if (sqrt(squared_norm) <= options$grad_tol) {
      converged <- TRUE
      status <- "Grassmann tangent gradient tolerance met"
      break
    }
    direction <- N %*% G
    step <- 1
    repeat {
      next_B <- qr.Q(qr(B - step * direction))
      next_value <- objective(next_B)
      if (next_value <= value - 1e-4 * step * squared_norm || step < options$step_min) break
      step <- step / 2
    }
    if (step < options$step_min) {
      status <- "Grassmann line search stopped before gradient tolerance"
      break
    }
    B <- next_B
    value <- next_value
    steps <- steps + 1L
  }
  list(B = B, iterations = steps, converged = converged, message = status,
       optimizer = "Grassmann QR retraction with Armijo search")
}

fit_nabi_optimized <- function(Y = NULL, X = NULL, C = NULL, d, prepared = NULL, start = NULL,
                               bandwidth = NULL, ell = NULL, nu = NULL, control = list(),
                               optimizer = c("chart", "grassmann"), check_jacobian = FALSE, ...) {
  optimizer <- match.arg(optimizer)
  if (is.null(prepared)) prepared <- nabi_prepare(Y, X, C, keep_grid = FALSE, ...)
  solver <- switch(optimizer, chart = nabi_chart_optimizer, grassmann = nabi_grassmann_optimizer)
  nabi_fit_index(prepared, d, start, bandwidth, ell, nu, control,
                 nabi_score_optimized, solver, check_jacobian)
}

# The published score is affine in its polynomial coefficients. Direct least
# squares minimizes the same squared score, with a separate numerical solver.
fit_nabi_polynomial_fast <- function(Y = NULL, X = NULL, C = NULL, prepared = NULL,
                                     method = c("AIPW", "IPW", "Reg"), m = 100L, draws = NULL) {
  method <- match.arg(method)
  begin <- nabi_clock()
  if (is.null(prepared)) prepared <- nabi_published_prepare(Y, X, C, m, draws)
  fit_done <- nabi_clock()
  F <- cbind(prepared$X, prepared$X^2)
  p <- ncol(prepared$X)
  n <- nrow(F)
  if (method == "AIPW") {
    Fr <- cbind(prepared$draws, prepared$draws^2)
    rhs <- crossprod(F, prepared$weights * (prepared$Y - prepared$observed)) / n +
      crossprod(Fr, rowMeans(prepared$grid)) / nrow(Fr)
    moment <- crossprod(Fr) / nrow(Fr)
  } else {
    w <- if (method == "IPW") prepared$weights else rep(1, n)
    rhs <- crossprod(F, w * prepared$Y) / n
    moment <- crossprod(F, w * F) / n
  }
  decomp <- svd(moment)
  active <- decomp$d > length(decomp$d) * .Machine$double.eps * max(decomp$d)
  coef <- decomp$v[, active, drop = FALSE] %*%
    (crossprod(decomp$u[, active, drop = FALSE], rhs) / decomp$d[active])
  b <- matrix(coef, p, 2)
  score <- drop(rhs - moment %*% coef)
  space <- qr(rbind(cbind(b[, 1], numeric(p)), cbind(numeric(p), b[, 2])))
  list(coefficients = b, subspace = qr.Q(space)[, seq_len(space$rank), drop = FALSE],
       target = "Two polynomial indices in (X, X^2) feature coordinates", d = 2L,
       estimated_dimension = NA_integer_, objective = sum(score^2), score = score,
       converged = TRUE, iterations = 0L, diagnostics = list(rank = sum(active),
       singular_values = decomp$d, solver = "direct minimum-norm least squares"),
       nuisance = prepared, method = method, runtime = c(preparation = fit_done - begin,
       solve = nabi_clock() - fit_done), warnings = c(prepared$warnings, if (!all(active))
         "The empirical score does not uniquely identify the polynomial coefficients"))
}
