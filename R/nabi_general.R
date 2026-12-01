# Equation (8) of Nabi, McNutt & Shpitser (2022), for a linear index.
# Source R/tractable_nuisance.R for the default practical outcome learner.
nabi_clock <- function() unname(proc.time()[3])

nabi_log_normal <- function(centered, chol_cov) {
  z <- backsolve(chol_cov, t(centered), transpose = TRUE)
  -0.5 * (ncol(centered) * log(2*pi) + colSums(z^2)) - sum(log(diag(chol_cov)))
}

nabi_gaussian_reference <- function(mean, covariance) {
  covariance <- as.matrix(covariance)
  p <- length(mean)
  stopifnot(all(dim(covariance) == c(p, p)), isSymmetric(unname(covariance)), all(is.finite(mean)))
  R <- chol(covariance)
  list(mean = mean, covariance = covariance, gaussian = TRUE,
       sample = function(n) sweep(matrix(rnorm(n*p), n, p) %*% R, 2, mean, "+"),
       log_density = function(x) nabi_log_normal(sweep(x, 2, mean), R))
}

nabi_features <- function(X, features = "quadratic") {
  X <- as.matrix(X)
  if (is.function(features)) {
    out <- as.matrix(features(X))
    if (!is.numeric(out) || nrow(out) != nrow(X) || !ncol(out) || any(!is.finite(out)))
      stop("A feature function must return finite rows aligned with its input")
    return(out)
  }
  features <- match.arg(features, c("linear", "quadratic"))
  if (features == "linear") return(X)
  products <- lapply(seq_len(ncol(X)), function(j) X[, j] * X[, seq_len(j), drop = FALSE])
  do.call(cbind, c(list(X), products))
}

nabi_oracle_nuisance <- function(truth) {
  full <- truth$reduce(diag(nrow(truth$D)))
  list(outcome = truth$outcome, log_gps = function(x, c) full$gps(x, c, log = TRUE))
}

nabi_practical_nuisance <- function(Y, X, C, outcome_fitter = csdr_quadratic_fitter,
                                    outcome_args = list(), covariance_ridge = 1e-8) {
  stopifnot(is.finite(covariance_ridge), covariance_ridge >= 0)
  joint <- function(x, c) {
    df <- as.data.frame(cbind(x, c))
    names(df) <- paste0("V", seq_len(ncol(df)))
    df
  }
  fit <- do.call(outcome_fitter, c(list(as.numeric(Y), joint(X, C)), outcome_args))
  gps <- lm.fit(cbind(1, C), X)
  if (anyNA(gps$coefficients)) stop("Confounder design is rank deficient")
  covariance <- cov(as.matrix(gps$residuals)) + diag(covariance_ridge, ncol(X))
  R <- chol(covariance)
  list(outcome_fit = fit, gps_coefficients = gps$coefficients, gps_covariance = covariance,
       outcome = function(x, c) {
         y <- predict(fit, newdata = joint(x, c))
         if (is.list(y)) y <- y$pred
         as.numeric(y)
       },
       log_gps = function(x, c) nabi_log_normal(x - cbind(1, c) %*% gps$coefficients, R))
}

# Standardize over the empirical confounder distribution at each reference exposure.
nabi_outcome_grid <- function(draws, C, outcome) {
  m <- nrow(draws)
  grid <- vapply(seq_len(nrow(C)), function(i)
    as.numeric(outcome(draws, C[rep(i, m), , drop = FALSE])), numeric(m))
  if (any(!is.finite(grid))) stop("Nonfinite outcome predictions on reference draws")
  grid
}

# Stream the empirical C average in blocks, without retaining all n*m predictions.
nabi_standardize <- function(draws, C, outcome) {
  m <- nrow(draws)
  block <- max(1L, floor(8192 / m))
  total <- numeric(m)
  for (j in seq(1L, nrow(C), by = block)) {
    rows <- j:min(nrow(C), j + block - 1L)
    pred <- outcome(draws[rep(seq_len(m), length(rows)), , drop = FALSE],
                    C[rep(rows, each = m), , drop = FALSE])
    stopifnot(length(pred) == m * length(rows), all(is.finite(pred)))
    total <- total + rowSums(matrix(pred, m, length(rows)))
  }
  total / nrow(C)
}

nabi_prepare <- function(Y, X, C, reference = NULL, nuisance = NULL,
                         nuisance_fitter = nabi_practical_nuisance, nuisance_args = list(),
                         features = "quadratic", m = 256L, draws = NULL, training_draws = NULL,
                         seed = NULL, keep_grid = TRUE) {
  begin <- nabi_clock()
  X <- as.matrix(X)
  C <- as.matrix(C)
  Y <- as.numeric(Y)
  if (!is.function(features)) features <- match.arg(features, c("linear", "quadratic"))
  stopifnot(length(Y) == nrow(X), nrow(C) == nrow(X), nrow(X) >= 2L,
            all(is.finite(X)), all(is.finite(C)), all(is.finite(Y)), m >= 2L, m == floor(m))
  if (!is.null(seed)) set.seed(seed)
  if (is.null(reference)) reference <- nabi_gaussian_reference(colMeans(X), cov(X))
  if (is.null(draws)) draws <- reference$sample(m)
  if (is.null(training_draws)) training_draws <- reference$sample(nrow(draws))
  draws <- as.matrix(draws)
  training_draws <- as.matrix(training_draws)
  stopifnot(ncol(draws) == ncol(X), ncol(training_draws) == ncol(X),
            nrow(draws) >= 2L, nrow(training_draws) >= 2L,
            all(is.finite(draws)), all(is.finite(training_draws)))
  ref_done <- nabi_clock()
  warnings <- character()
  if (is.null(nuisance)) {
    nuisance <- withCallingHandlers(do.call(nuisance_fitter, c(list(Y, X, C), nuisance_args)),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
  }
  log_reference <- as.numeric(reference$log_density(X))
  log_gps <- as.numeric(nuisance$log_gps(X, C))
  if (length(log_reference) != nrow(X) || length(log_gps) != nrow(X))
    stop("Both density functions must return one log density per observed exposure")
  weights <- exp(log_reference - log_gps)
  if (any(!is.finite(weights)) || max(weights) == 0)
    stop("Invalid intervention/GPS ratios. Check density support and overlap")
  observed <- as.numeric(nuisance$outcome(X, C))
  stopifnot(length(weights) == nrow(X), all(is.finite(weights)), sum(weights) > 0,
            length(observed) == nrow(X), all(is.finite(observed)))
  fit_done <- nabi_clock()
  grid <- if (keep_grid) nabi_outcome_grid(draws, C, nuisance$outcome) else NULL
  draw_mean <- if (keep_grid) rowMeans(grid) else nabi_standardize(draws, C, nuisance$outcome)
  train_mean <- nabi_standardize(training_draws, C, nuisance$outcome)
  list(Y = Y, X = X, C = C, observed = observed, weights = weights, grid = grid,
       draw_mean = draw_mean, weighted_residual = weights * (Y - observed),
       draws = draws, training_draws = training_draws, train_mean = train_mean,
       features = features, alpha = nabi_features(X, features),
       alpha_draws = nabi_features(draws, features), alpha_train = nabi_features(training_draws, features),
       nuisance = nuisance, reference = reference, warnings = unique(warnings),
       runtime = c(reference = ref_done - begin, nuisance = fit_done - ref_done,
                   standardization = nabi_clock() - fit_done))
}

nabi_basis <- function(B, p) {
  B <- as.matrix(B)
  if (nrow(B) != p || ncol(B) < 1L || ncol(B) >= p || any(!is.finite(B)) ||
      qr(B)$rank != ncol(B)) stop("Expected a finite full-rank p by d basis with 1 <= d < p")
  qr.Q(qr(B))
}

# Isotropic Gaussian Nadaraya-Watson regression in orthonormal index coordinates.
nabi_kernel_predict <- function(train, at, values, bandwidth) {
  stopifnot(length(bandwidth) == 1L, is.finite(bandwidth), bandwidth > 0)
  distance <- outer(rowSums(at^2), rowSums(train^2), "+") - 2 * tcrossprod(at, train)
  distance <- distance - apply(distance, 1, min)
  w <- exp(-distance / (2 * bandwidth^2))
  (w %*% values) / rowSums(w)
}

# Optional ell and nu callbacks take (orthonormal B, index rows, prepared).
# Both regressions are under p*(X)p(C), including when p* differs from p(X).
nabi_index_regressions <- function(prepared, B, bandwidth, ell = NULL, nu = NULL) {
  z <- rbind(prepared$X, prepared$draws) %*% B
  train <- prepared$training_draws %*% B
  kernel <- function(y) nabi_kernel_predict(train, z, y, bandwidth)
  l <- if (is.null(ell)) kernel(prepared$train_mean) else ell(B, z, prepared)
  v <- if (is.null(nu)) kernel(prepared$alpha_train) else nu(B, z, prepared)
  l <- as.numeric(l)
  v <- as.matrix(v)
  stopifnot(length(l) == nrow(z), nrow(v) == nrow(z), ncol(v) == ncol(prepared$alpha),
            all(is.finite(l)), all(is.finite(v)))
  list(ell = l, nu = v)
}

nabi_score_general <- function(B, prepared, bandwidth, ell = NULL, nu = NULL) {
  if (is.null(prepared$grid)) stop("The literal score requires nabi_prepare(..., keep_grid = TRUE)")
  B <- nabi_basis(B, ncol(prepared$X))
  pred <- nabi_index_regressions(prepared, B, bandwidth, ell, nu)
  obs <- seq_along(prepared$Y)
  f <- prepared$alpha - pred$nu[obs, , drop = FALSE]
  fr <- prepared$alpha_draws - pred$nu[-obs, , drop = FALSE]
  U <- (prepared$Y - pred$ell[obs]) * f
  U_cond <- (prepared$observed - pred$ell[obs]) * f
  contributions <- prepared$weights * (U - U_cond)
  for (i in obs) {
    contributions[i, ] <- contributions[i, ] +
      colMeans((prepared$grid[, i] - pred$ell[-obs]) * fr)
  }
  colMeans(contributions)
}

nabi_objective <- function(score) sum(score^2)

# Estimate an initial gradient span from a generic degree-two approximation
# to the standardized outcome on the independent reference training draws.
nabi_initial_basis <- function(prepared, d) {
  x <- prepared$training_draws
  p <- ncol(x)
  design <- cbind(1, nabi_features(x))
  # A thin SVD also handles more polynomial terms than reference draws.
  s <- svd(design)
  keep <- s$d > max(s$d) * 1e-10
  b <- drop(s$v[, keep, drop = FALSE] %*% (crossprod(s$u[, keep, drop = FALSE],
                                                      prepared$train_mean) / s$d[keep]))
  H <- matrix(0, p, p)
  H[upper.tri(H, diag = TRUE)] <- tail(b, p*(p+1)/2)
  gradient <- sweep(x %*% (H + t(H)), 2, b[1 + seq_len(p)], "+")
  eigen(crossprod(gradient), symmetric = TRUE)$vectors[, seq_len(d), drop = FALSE]
}

nabi_chart_optimizer <- function(start, objective, control) {
  p <- nrow(start)
  d <- ncol(start)
  complement <- qr.Q(qr(start), complete = TRUE)[, (d+1):p, drop = FALSE]
  basis <- function(theta) qr.Q(qr(start + complement %*% matrix(theta, p-d, d)))
  opt <- nlminb(numeric((p-d)*d), function(theta) objective(basis(theta)), control = control)
  list(B = basis(opt$par), converged = opt$convergence == 0L, iterations = opt$iterations,
       message = opt$message, optimizer = "nlminb local graph chart")
}

# Local sensitivity of the estimating equations in d(p-d) tangent coordinates.
nabi_moment_diagnostics <- function(B, evaluate, fd = 1e-4) {
  p <- nrow(B)
  d <- ncol(B)
  N <- qr.Q(qr(B), complete = TRUE)[, (d+1):p, drop = FALSE]
  moment <- evaluate(B)
  J <- matrix(0, length(moment), (p-d)*d)
  for (j in seq_len(d)) for (i in seq_len(p-d)) {
    plus <- minus <- B
    plus[, j] <- B[, j] + fd * N[, i]
    minus[, j] <- B[, j] - fd * N[, i]
    J[, (j-1)*(p-d)+i] <- (evaluate(plus) - evaluate(minus)) / (2*fd)
  }
  singular <- svd(J, nu = 0, nv = 0)$d
  list(tangent_parameters = ncol(J), jacobian_singular_values = singular,
       numerical_rank = sum(singular > max(singular) * sqrt(.Machine$double.eps)),
       gradient_norm = sqrt(sum((2 * crossprod(J, moment))^2)))
}

nabi_fit_index <- function(prepared, d, start, bandwidth, ell, nu, control, score, optimizer,
                           check_jacobian = FALSE) {
  begin <- nabi_clock()
  p <- ncol(prepared$X)
  stopifnot(length(d) == 1L, d == floor(d), d >= 1L, d < p)
  if (is.null(start)) start <- nabi_initial_basis(prepared, d)
  start <- nabi_basis(start, p)
  stopifnot(ncol(start) == d)
  if (is.null(bandwidth)) bandwidth <- sqrt(mean(apply(prepared$training_draws, 2, var))) *
    nrow(prepared$training_draws)^(-1/(d+4))
  stopifnot(is.finite(bandwidth), bandwidth > 0)
  evaluate <- function(B) score(B, prepared, bandwidth, ell, nu)
  calls <- 0L
  objective <- function(B) {
    calls <<- calls + 1L
    nabi_objective(evaluate(B))
  }
  initial <- objective(start)
  init_done <- nabi_clock()
  warnings <- prepared$warnings
  opt <- withCallingHandlers(optimizer(start, objective, control), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  final_score <- evaluate(opt$B)
  opt_done <- nabi_clock()
  local <- if (check_jacobian) nabi_moment_diagnostics(opt$B, evaluate) else NULL
  if (!is.null(local) && local$numerical_rank < local$tangent_parameters)
    warnings <- c(warnings, "The sample moment Jacobian is rank deficient in tangent coordinates")
  if (!opt$converged) warnings <- c(warnings, opt$message)
  ess <- sum(prepared$weights / max(prepared$weights))^2 / sum((prepared$weights / max(prepared$weights))^2)
  if (ess < 0.1 * length(prepared$Y)) warnings <- c(warnings, "Weight effective sample size below 10% of n")
  list(subspace = opt$B, d = d, estimated_dimension = NA_integer_,
       target = "Linear causal central mean subspace at supplied dimension",
       objective = nabi_objective(final_score), score = final_score, converged = opt$converged,
       iterations = opt$iterations, nuisance = prepared$nuisance, prepared = prepared,
       runtime = c(prepared$runtime, initialization = init_done - begin, optimization = opt_done - init_done,
                   diagnostics = nabi_clock() - opt_done),
       diagnostics = list(start = start, initial_objective = initial, bandwidth = bandwidth,
                          weight_ess = ess, max_weight = max(prepared$weights),
                          evaluations = calls, optimizer = opt$optimizer, message = opt$message,
                          local_moments = local),
       warnings = unique(warnings))
}

fit_nabi_general <- function(Y = NULL, X = NULL, C = NULL, d, prepared = NULL, start = NULL,
                             bandwidth = NULL, ell = NULL, nu = NULL, control = list(),
                             check_jacobian = FALSE, ...) {
  if (is.null(prepared)) prepared <- nabi_prepare(Y, X, C, ...)
  nabi_fit_index(prepared, d, start, bandwidth, ell, nu, control,
                 nabi_score_general, nabi_chart_optimizer, check_jacobian)
}
