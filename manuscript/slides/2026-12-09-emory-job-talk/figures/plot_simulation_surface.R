# True causal dose-response and exact fixed test sample used by the simulation.
source('../../../../R/simulate_data.R')
set.seed(99999)
evaluation <- simulate_causal_sdr_simple(
  n = 100, p = 10, q = 5, noise_sd = 0.5, rho_X = 0.8,
  interaction_coef = 5, weak_dim_signal = FALSE, sparse = TRUE
)
stopifnot(nrow(evaluation$Z) == 100)
z1 <- seq(min(-2.5, evaluation$Z[, 1]) - 0.15,
          max(2.5, evaluation$Z[, 1]) + 0.15, length.out = 201)
z2 <- seq(min(-2.5, evaluation$Z[, 2]) - 0.15,
          max(2.5, evaluation$Z[, 2]) + 0.15, length.out = 201)
mu <- outer(z1, z2, function(a, b) 4 * sin(a) + 2 * b^2 + a * b)
pdf('simulation_dose_response.pdf', width = 10, height = 5.8, family = 'Helvetica')
par(fg = '#20242B', col.axis = '#20242B')
filled.contour(z1, z2, mu, nlevels = 35,
  color.palette = function(n) hcl.colors(n, 'Viridis'),
  xlab = 'Z1', ylab = 'Z2',
  plot.axes = {
    axis(1); axis(2)
    contour(z1, z2, mu, add = TRUE, nlevels = 10,
            col = '#FFFFFF70', labcex = 0.7, lwd = 0.6)
    points(evaluation$Z[, 1], evaluation$Z[, 2],
           pch = 21, bg = '#E64B35', col = 'white', cex = 1.05, lwd = 0.9)
  })
dev.off()
