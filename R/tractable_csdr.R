# A fixed Gaussian law, independent of any particular training or test sample.
csdr_rows <- function(x, k) {
  if (is.null(dim(x))) {
    if (k > 1L && length(x) != k) stop("Supply one row or a matrix with ", k, " columns")
    x <- matrix(x, ncol = k)
  }
  x <- as.matrix(x)
  if (!is.numeric(x) || ncol(x) != k || any(!is.finite(x)))
    stop("Expected finite numeric data with ", k, " columns")
  x
}

csdr_count <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 || x != floor(x))
    stop(name, " must be a positive integer")
}

# D is p x 4 with a zero fourth column. B contains orthonormal response indices.
# moment(m, V) integrates the response over a Gaussian with row means m and
# common covariance V (also valid for singular or zero V).
csdr_gaussian_truth <- function(D, B, moment, conf_coef, gamma = 0) {
  p <- nrow(D)
  k <- ncol(B)
  zero <- matrix(0, k, k)
  mean_x <- function(C) tcrossprod(csdr_rows(C, 4), D)
  confounding <- function(C, m) drop(C %*% conf_coef) + gamma * C[, 4] * m[, 1]

  ers <- function(X) moment(csdr_rows(X, p) %*% B, zero)
  outcome <- function(X, C) {
    m <- csdr_rows(X, p) %*% B
    C <- csdr_rows(C, 4)
    if (nrow(m) != nrow(C)) stop("X and C must have the same number of rows")
    moment(m, zero) + confounding(C, m)
  }
  mean_y_c <- function(C) {
    C <- csdr_rows(C, 4)
    m <- C %*% crossprod(D, B)
    moment(m, diag(k)) + confounding(C, m)
  }
  # Woodbury form of (I + DD')^{-1} D b. C4 is independent of X.
  bias <- drop(D %*% solve(diag(4) + crossprod(D), conf_coef))
  observational_mean <- function(X) ers(X) + drop(csdr_rows(X, p) %*% bias)

  reduce <- function(A) {
    if (is.null(dim(A))) A <- matrix(A, ncol = 1L)
    A <- as.matrix(A)
    r <- ncol(A)
    if (!is.numeric(A) || nrow(A) != p || r < 1L || r > p || any(!is.finite(A)) ||
        max(abs(crossprod(A) - diag(r))) > 1e-10)
      stop("A must have p rows and orthonormal columns")
    DA <- crossprod(D, A)
    AB <- crossprod(A, B)
    remainder <- crossprod(D, B) - DA %*% AB
    V <- diag(k) - crossprod(AB)
    V_marg <- V + crossprod(remainder)
    cov_t <- diag(r) + crossprod(DA)
    R <- chol(cov_t)
    log_const <- -0.5 * r * log(2 * pi)
    paired_rows <- function(T, C) {
      T <- csdr_rows(T, r)
      C <- csdr_rows(C, 4)
      if (nrow(T) != nrow(C)) stop("T and C must have the same number of rows")
      list(T = T, C = C)
    }
    list(
      r = r, conditional_cov = diag(r), marginal_cov = cov_t,
      conditional_mean = function(C) csdr_rows(C, 4) %*% DA,
      marginal_mean = numeric(r),
      outcome = function(T, C) {
        rows <- paired_rows(T, C)
        m <- rows$T %*% AB + rows$C %*% remainder
        moment(m, V) + confounding(rows$C, m)
      },
      ers = function(T) moment(csdr_rows(T, r) %*% AB, V_marg),
      gps = function(T, C, log = FALSE) {
        rows <- paired_rows(T, C)
        e <- rows$T - rows$C %*% DA
        ld <- log_const - 0.5 * rowSums(e^2)
        if (log) ld else exp(ld)
      },
      marginal_density = function(T, log = FALSE) {
        e <- backsolve(R, t(csdr_rows(T, r)), transpose = TRUE)
        ld <- log_const - sum(log(diag(R))) - 0.5 * colSums(e^2)
        if (log) ld else exp(ld)
      }
    )
  }
  list(D = D, ers = ers, outcome = outcome, observational_mean = observational_mean,
       observational_bias = bias, mean_y_c = mean_y_c, reduce = reduce,
       conditional_mean = mean_x, conditional_cov = diag(p),
       marginal_mean = numeric(p), marginal_cov = diag(p) + tcrossprod(D))
}

# Assemble the same observed-data fields used by the existing simulations.
csdr_sample <- function(n, truth, noise_sd, seed) {
  csdr_count(n, "n")
  if (!is.numeric(noise_sd) || length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0)
    stop("noise_sd must be nonnegative and finite")
  if (!is.null(seed)) set.seed(seed)
  p <- nrow(truth$D)
  C <- matrix(rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("C", 1:4)))
  X <- truth$conditional_mean(C) + matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("X", seq_len(p))
  Y <- truth$outcome(X, C) + rnorm(n, sd = noise_sd)
  beta <- truth$beta_true
  list(Y = Y, X = X, C = C, Z = X %*% beta, mu_X = truth$ers(X),
       beta_true = beta, P_beta = tcrossprod(beta), d = ncol(beta), truth = truth,
       noise_sd = noise_sd)
}

tractable_csdr_truth <- function(p = 8, response = c("quadratic", "linear", "interaction", "sinusoidal"),
                                 loadings = c("dense", "sparse"), a = 0.5, kappa = 0.6,
                                 tau = 2, gamma = 0) {
  csdr_count(p, "p")
  if (p %% 4 != 0) stop("p must be divisible by four")
  response <- match.arg(response)
  loadings <- match.arg(loadings)
  finite_scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!all(vapply(list(a, kappa, tau, gamma), finite_scalar, logical(1))))
    stop("a, kappa, tau and gamma must be finite scalars")
  directions <- if (loadings == "dense") {
    cbind(rep(1, p), rep(c(1, -1), p / 2), rep(c(1, 1, -1, -1), p / 4)) / sqrt(p)
  } else {
    diag(p)[, 1:3, drop = FALSE]
  }
  colnames(directions) <- c("beta1", "beta2", "v")
  B <- directions[, 1:2, drop = FALSE]
  D <- cbind(sweep(directions, 2, c(a, a, kappa), "*"), 0)
  moment <- switch(response,
    linear = function(m, V) m[, 1] + m[, 2],
    quadratic = function(m, V) m[, 1] + m[, 2]^2 + V[2, 2],
    interaction = function(m, V) m[, 1] * m[, 2] + V[1, 2],
    sinusoidal = function(m, V) exp(-V[1, 1] / 2) * sin(m[, 1]) +
                                exp(-V[2, 2] / 2) * sin(m[, 2])
  )
  truth <- csdr_gaussian_truth(D, B, moment, c(1, 1, tau, 0), gamma)
  truth$directions <- directions
  truth$beta_true <- if (response == "linear") matrix(rowSums(B) / sqrt(2)) else B
  truth$response <- response
  truth$loadings <- loadings
  truth$parameters <- c(a = a, kappa = kappa, tau = tau, gamma = gamma)

  # Constant linear gradient plus the span of the varying gradients.
  t_coef <- tau * kappa / (1 + kappa^2)
  tilted <- (1 + a / (1 + a^2)) * B[, 1] + t_coef * directions[, 3]
  obs <- switch(response,
    linear = matrix(rowSums(B) + truth$observational_bias),
    quadratic = cbind(tilted, B[, 2]),
    if (t_coef == 0) B else directions
  )
  truth$observational_basis <- qr.Q(qr(obs))
  if (response == "quadratic") {
    truth$pcca_basis <- B[, 1, drop = FALSE]
    truth$projection_errors <- c(MAVE = sqrt(2) * abs(t_coef) / sqrt(sum(tilted^2)),
                                 pCCA_rank1 = 1)
  }
  truth$h_Z_fun <- if (response == "linear") function(Z1) sqrt(2) * Z1 else
    function(Z1, Z2) moment(cbind(Z1, Z2), matrix(0, 2, 2))
  truth
}

simulate_tractable_csdr <- function(n, p = 8, response = "quadratic", loadings = "dense",
                                    a = 0.5, kappa = 0.6, tau = 2, gamma = 0,
                                    noise_sd = 1, seed = NULL) {
  truth <- tractable_csdr_truth(p, response, loadings, a, kappa, tau, gamma)
  sim <- csdr_sample(n, truth, noise_sd, seed)
  sim$h_Z_fun <- truth$h_Z_fun
  sim
}
