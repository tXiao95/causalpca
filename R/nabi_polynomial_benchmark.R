# The original Sim1 score fits A %*% b1 + (A^2) %*% b2. Six active
# coordinates keep the linear central mean dimension constant as p increases.
nabi_polynomial_truth <- function(p = 6) {
  csdr_count(p, "p")
  if (p < 6) stop("The Nabi benchmark uses six active coordinates")
  B <- diag(p)[, 1:6, drop = FALSE]
  b1 <- rep(1, 6) / sqrt(6)
  b2 <- rep(c(1, -1), 3) / sqrt(6)
  moment <- function(m, V) drop(m %*% b1 + (m^2) %*% b2) + sum(diag(V) * b2)
  D <- cbind(0.5 * B[, 1], 0.5 * B[, 2], 0.6 * B[, 3], 0)
  truth <- csdr_gaussian_truth(D, B, moment, c(1, 1, 2, 0))
  truth$beta_true <- B
  truth$observational_basis <- B
  truth$msm_coef <- B %*% cbind(linear = b1, square = b2)
  truth
}

simulate_nabi_polynomial <- function(n, p = 6, noise_sd = 1, seed = NULL) {
  sim <- csdr_sample(n, nabi_polynomial_truth(p), noise_sd, seed)
  # Names consumed by the original generate_data() callers.
  sim$A <- sim$X
  colnames(sim$A) <- paste0("A", seq_len(p))
  sim$true_beta <- sim$truth$msm_coef
  sim$dat <- data.frame(sim$C, sim$A, Y = sim$Y)
  sim
}
