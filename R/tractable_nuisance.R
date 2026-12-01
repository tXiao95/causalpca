# Bind a fixed candidate at construction time. The wrappers supply column
# names at fit time, so held-out rows and renamed projected exposures work.
csdr_oracle_fitters <- function(truth, A = diag(nrow(truth$D))) {
  reduced <- truth$reduce(A)
  r <- reduced$r
  model <- function(fun, x_names, c_names) {
    if (length(x_names) != r || length(c_names) != 4L)
      stop("Training columns must match the fixed candidate and four confounders")
    structure(list(fun = fun, x_names = x_names, c_names = c_names), class = "csdr_oracle")
  }
  fit_C <- function(target, C_df, target_index, ...) {
    if (ncol(C_df) != 4L || length(target_index) != 1L || !target_index %in% 0:r)
      stop("Expected four confounders and target_index between 0 and the candidate rank")
    fun <- if (target_index == 0L) truth$mean_y_c else
      function(C) reduced$conditional_mean(C)[, target_index]
    structure(list(fun = fun, c_names = names(C_df)), class = "csdr_oracle")
  }
  list(
    outcome_fitter = function(Y, XC_df, ...) {
      nm <- names(XC_df)
      model(reduced$outcome, nm[seq_len(r)], nm[-seq_len(r)])
    },
    gps_fitter = function(X, C, ...) model(reduced$gps, names(X), names(C)),
    C_fitter = structure(fit_C, uses_target_index = TRUE)
  )
}

predict.csdr_oracle <- function(object, newdata, ...) {
  df <- as.data.frame(newdata)
  C <- df[, object$c_names, drop = FALSE]
  if (is.null(object$x_names)) return(object$fun(C))
  object$fun(df[, object$x_names, drop = FALSE], C, ...)
}

# Both outcome_model and nuisance_C_model pass the response and data positionally.
csdr_linear_fitter <- function(Y, XC_df, ...) {
  stats::lm(Y ~ ., data = data.frame(Y = Y, XC_df, check.names = FALSE))
}

csdr_gaussian_gps_fitter <- function(X, C, ridge = 1e-8, ...) {
  if (length(ridge) != 1L || !is.finite(ridge) || ridge < 0) stop("Invalid covariance ridge")
  fit <- mvn_fitter(X, C, method_gps = "linear", ...)
  diag(fit$sigma_hat) <- diag(fit$sigma_hat) + ridge
  fit
}

# All main effects, coordinate squares and unordered pairs, in training order.
csdr_quadratic_features <- function(x) {
  x <- as.matrix(x)
  if (!is.numeric(x) || any(!is.finite(x))) stop("Expected finite numeric predictors")
  products <- lapply(seq_len(ncol(x)), function(j) x[, j] * x[, seq_len(j), drop = FALSE])
  do.call(cbind, c(list(x), products))
}

csdr_quadratic_fitter <- function(Y, XC_df, lambda = 1e-3, obsWeights = rep(1, length(Y)), ...) {
  if (length(lambda) != 1L || !is.finite(lambda) || lambda <= 0) stop("lambda must be positive")
  F <- csdr_quadratic_features(XC_df)
  if (length(Y) != nrow(F) || length(obsWeights) != nrow(F) || any(!is.finite(Y)) ||
      any(!is.finite(obsWeights)) || any(obsWeights < 0) || sum(obsWeights) <= 0)
    stop("Expected one finite response and nonnegative weight per row, with positive total weight")
  w <- obsWeights / sum(obsWeights)
  center <- drop(crossprod(w, F))
  F <- sweep(F, 2, center)
  scale <- sqrt(drop(crossprod(w, F^2)))
  scale[scale == 0] <- 1
  F <- sqrt(w) * sweep(F, 2, scale, "/")
  intercept <- sum(w * Y)
  y <- sqrt(w) * (Y - intercept)
  # Solve the smaller ridge system, including when a fold has fewer rows than features.
  coef <- if (ncol(F) <= nrow(F)) {
    solve(crossprod(F) + diag(lambda, ncol(F)), crossprod(F, y))
  } else {
    crossprod(F, solve(tcrossprod(F) + diag(lambda, nrow(F)), y))
  }
  structure(list(coef = drop(coef) / scale, center = center, intercept = intercept,
                 columns = colnames(XC_df)), class = "csdr_quadratic")
}

predict.csdr_quadratic <- function(object, newdata, ...) {
  F <- csdr_quadratic_features(as.data.frame(newdata)[, object$columns, drop = FALSE])
  object$intercept + drop(sweep(F, 2, object$center) %*% object$coef)
}

SL.csdr_quadratic <- function(Y, X, newX, family, obsWeights, ...) {
  if (family$family != "gaussian") stop("SL.csdr_quadratic expects a Gaussian outcome")
  fit <- csdr_quadratic_fitter(Y, X, obsWeights = obsWeights, ...)
  list(pred = predict(fit, newX), fit = fit)
}

csdr_sl_fitter <- function(Y, XC_df, quadratic = FALSE, V = 3L, ...) {
  learners <- c("SL.mean", "SL.glm")
  if (quadratic) learners <- c(learners, "SL.csdr_quadratic")
  # SuperLearner resolves named screeners and learners in the supplied environment.
  library_env <- new.env(parent = asNamespace("SuperLearner"))
  library_env$SL.csdr_quadratic <- SL.csdr_quadratic
  SuperLearner::SuperLearner(Y = Y, X = as.data.frame(XC_df), family = gaussian(),
                             SL.library = learners, env = library_env, cvControl = list(V = V), ...)
}
