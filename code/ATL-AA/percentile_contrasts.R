# Run from the repository root with Rscript code/ATL-AA/percentile_contrasts.R.
# Compare joint PFAS shifts across reductions using the ATL-AA dose-response specification.
library(data.table)
library(SuperLearner)
for (pkg in c("glmnet", "earth", "xgboost", "ranger", "MAVE", "mvtnorm", "readxl"))
  loadNamespace(pkg)
source("R/nuisance_outcome_regression.R")
source("R/nuisance_gps.R")
source("R/estimate_ERS.R")
source("R/crossfit_ERS.R")
source("R/pCCA.R")

pfas <- fread("data/ATL-AA/ATL_AA_PFAS_N=532_two_visits.csv")
workbook <- "data/ATL-AA/MPTB_AA Cohort Data_N766, clean, DEidentified, data dictionary_12.5.2025.xlsx"
cohort <- as.data.table(readxl::read_excel(workbook, sheet = 1))
exposures <- c("PFOS", "PFOA", "PFNA", "PFHXS")
covars <- c("age", "bmi", "edu", "tobacco", "marijuana", "sex")
dat <- merge(pfas[Visit == 1, c("subjectid", exposures), with = FALSE],
             cohort[AllFullTerm == 1, .(Subjectid, age = age_enrollment,
               bmi = FirstPrenatalBMI, edu = factor(Education_4.level, levels = 1:4,
                 labels = c("Less than HS", "HS or GED", "Some college or tech school", "4-yr college or more")),
               tobacco = factor(TobaccoUse_MRorSR, 0:1, c("No", "Yes")),
               marijuana = factor(MarijuanaUse_MRorSR, 0:1, c("No", "Yes")),
               sex = factor(Sex), birth_weight = as.numeric(birth_weight))],
             by.x = "subjectid", by.y = "Subjectid")
dat <- dat[complete.cases(dat)]
stopifnot(!anyDuplicated(dat$subjectid), all(as.matrix(dat[, ..exposures]) > 0))
raw_X <- dat[, ..exposures]
X <- as.data.frame(lapply(raw_X, log2))
C <- dat[, ..covars]
Y <- dat$birth_weight
set.seed(123)
model <- outcome_model(Y, X, C, SL_outcome_fitter,
  SL.lib = c("SL.glmnet", "SL.glm", "SL.earth", "SL.xgboost", "SL.ranger"),
  cvControl = list(V = 10))
pseudo <- estimate_ERS(Y = Y, X = X, C = C, x_eval = X, out_model = model,
                       estimator = "RA", return_vector = TRUE)
# The CSDR reduction uses adjusted pseudo-outcomes. Ordinary MAVE selects its
# own dimension by CV on observed birthweight, using the exposures alone.
mave_basis <- function(response) {
  fit <- MAVE::mave(reformulate(exposures, "response"), data = data.frame(X, response),
                    method = "meanMAVE", max.dim = length(exposures))
  selection <- MAVE::mave.dim(fit)
  print(selection)
  if (selection$dim.min == 0L) stop("MAVE selected a constant response surface.")
  qr.Q(qr(fit$dir[[selection$dim.min]]))
}
csdr_beta <- mave_basis(pseudo)
mave_beta <- mave_basis(Y)

# Birthweight is scalar, so pCCA has one exposure direction associated with Y.
# The repository implementation adds the intercept when residualizing X and Y.
pcca_covars <- model.matrix(~ ., data = as.data.frame(C))[, -1L, drop = FALSE]
stopifnot(qr(cbind(1, pcca_covars))$rank == ncol(pcca_covars) + 1L)
pcca_weights <- pCCA(Y, X, pcca_covars)
pcca_beta <- qr.Q(qr(pcca_weights[exposures, 1L, drop = FALSE]))

# Retain the smallest number of PCs explaining at least 80% of variance.
pca <- prcomp(X, center = TRUE, scale. = TRUE)
eigenvalues <- pca$sdev^2
cumulative_variance <- cumsum(eigenvalues) / sum(eigenvalues)
pca_dim <- which(cumulative_variance >= 0.80)[1]

# Define each joint profile in concentration units, then transform it exactly
# as the observed exposures. All fits use the same participants and folds.
probs <- c(.10, .25, .75, .90)
profiles <- vapply(raw_X, quantile, numeric(4), probs = probs)
target_X <- as.data.frame(log2(profiles))
fit_dr <- function(index, targets, diagnostics = TRUE) {
  crossfit_ERS(Y, index, C, targets, estimator = "DR", L = 5,
    outcome_fitter = SL_outcome_fitter, gps_fitter = mvn_fitter, optimize_bw = TRUE,
    seed = 42, return_influence = TRUE, return_dr_diagnostics = diagnostics)
}
fit_basis <- function(beta) {
  colnames(beta) <- paste0("Z", seq_len(ncol(beta)))
  fit_dr(as.matrix(X) %*% beta, as.matrix(target_X) %*% beta)
}
fit_pca <- function(dimension, diagnostics = TRUE) {
  keep <- seq_len(dimension)
  fit_dr(pca$x[, keep, drop = FALSE], predict(pca, target_X)[, keep, drop = FALSE], diagnostics)
}
fits <- list(
  CSDR = fit_basis(csdr_beta),
  PCA = fit_pca(pca_dim),
  MAVE = fit_basis(mave_beta),
  pCCA = fit_basis(pcca_beta),
  `Full X` = fit_dr(X, target_X)
)
dimensions <- c(CSDR = ncol(csdr_beta), PCA = pca_dim, MAVE = ncol(mave_beta),
                pCCA = ncol(pcca_beta), `Full X` = ncol(X))

lo <- c(1, 2)
hi <- c(4, 3)
labels <- c("90th minus 10th", "75th minus 25th")
paired_se <- function(influence) apply(influence, 2, sd) / sqrt(nrow(dat))
summarize_contrasts <- function(fit) {
  stopifnot(isTRUE(all.equal(unname(paired_se(fit$influence)), fit$results$se)))
  delta <- fit$results$estimate[hi] - fit$results$estimate[lo]
  influence <- fit$influence[, hi] - fit$influence[, lo]
  se <- paired_se(influence)
  stopifnot(all(is.finite(delta)), all(is.finite(se)))
  list(table = data.frame(contrast = labels, n = nrow(dat), grams = delta, se = se,
                          lower95 = delta - 1.96 * se, upper95 = delta + 1.96 * se),
       influence = influence)
}
effects <- lapply(fits, summarize_contrasts)
full <- effects[["Full X"]]
# Wald intervals condition on the fitted reductions, bandwidths and profiles.
# Pair participants across endpoints and across methods for differences vs Full X.
compare_full <- function(method, dimension, effect) {
  difference <- effect$table$grams - full$table$grams
  se_diff <- paired_se(effect$influence - full$influence)
  data.frame(method, dimension = unname(dimension), effect$table,
             difference_vs_full_g = difference,
             difference_lower95 = difference - 1.96 * se_diff,
             difference_upper95 = difference + 1.96 * se_diff,
             ci_width_ratio_vs_full = effect$table$se / full$table$se)
}
comparison <- do.call(rbind, lapply(names(effects), function(method) {
  compare_full(method, dimensions[method], effects[[method]])
}))
out_dir <- "results/ATL-AA/percentile_contrasts"
print(comparison)
write.csv(comparison, file.path(out_dir, "percentile_contrasts_by_method.csv"), row.names = FALSE)

# Each target's RA estimate averages the very same held-out outcome predictions
# used by DR. Their difference isolates the weighted residual correction.
ra_dr <- do.call(rbind, lapply(names(fits), function(method) {
  fit <- fits[[method]]
  ra <- fit$dr_diagnostics$ra_estimate
  ra_g <- ra[hi] - ra[lo]
  dr_g <- effects[[method]]$table$grams
  data.frame(method, dimension = unname(dimensions[method]), contrast = labels,
             n = nrow(dat), ra_g, dr_g, dr_minus_ra_g = dr_g - ra_g)
}))
stopifnot(all(is.finite(ra_dr$ra_g)))
write.csv(ra_dr, file.path(out_dir, "percentile_contrasts_ra_vs_dr.csv"), row.names = FALSE)
print(ra_dr)
target_diagnostics <- do.call(rbind, lapply(names(fits), function(method) {
  fit <- fits[[method]]
  data.frame(method, percentile = 100 * probs, fit$dr_diagnostics,
             dr_estimate = fit$results$estimate)
}))
write.csv(target_diagnostics, file.path(out_dir, "percentile_dr_weight_diagnostics.csv"),
          row.names = FALSE)

# If the threshold skips over the 80-90% range, report the adjacent fit as well.
if (cumulative_variance[pca_dim] > 0.90 && pca_dim > 1L) {
  lower_dim <- pca_dim - 1L
  sensitivity <- rbind(subset(comparison, method == "PCA"),
                       compare_full("PCA", lower_dim, summarize_contrasts(fit_pca(lower_dim, diagnostics = FALSE))))
  sensitivity$cumulative_variance <- cumulative_variance[sensitivity$dimension]
  write.csv(sensitivity, file.path(out_dir, "pca_dimension_sensitivity.csv"), row.names = FALSE)
}
pdf(file.path(out_dir, "pca_scree.pdf"), width = 5.5, height = 3.8)
plot(seq_along(eigenvalues), eigenvalues, type = "b", pch = 19, xaxt = "n",
     ylim = c(0, max(eigenvalues) * 1.2), xlab = "Principal component",
     ylab = "Eigenvalue", main = "ATL-AA log2 PFAS concentrations")
axis(1, at = seq_along(eigenvalues))
text(seq_along(eigenvalues), eigenvalues, pos = 3,
     labels = sprintf("%.1f%%", 100 * cumulative_variance))
mtext("Labels show cumulative variance explained", side = 3, cex = 0.8)
abline(v = pca_dim + 0.5, lty = 2, col = "grey50")
dev.off()

# Preserve the CSDR-only outputs used by the original slide figures.
write.csv(effects$CSDR$table, file.path(out_dir, "percentile_contrasts.csv"), row.names = FALSE)
if (ncol(csdr_beta) == 1L) {
  fit <- fits$CSDR
  slide_sign <- sign(csdr_beta[match("PFOS", exposures), 1])
  profile_table <- data.frame(percentile = probs * 100, profiles,
                              Z_slide = slide_sign * fit$results$Z1,
                              estimated_grams = fit$results$estimate,
                              lower95_grams = fit$results$ci_lower,
                              upper95_grams = fit$results$ci_upper)
  profile_table[paste0("log2_", exposures)] <- log2(profiles)
  write.csv(profile_table, file.path(out_dir, "percentile_profiles.csv"), row.names = FALSE)
}

# Compare the methods on a common gram scale for both joint PFAS shifts.
library(ggplot2)
comparison$contrast <- factor(comparison$contrast, levels = labels,
                              labels = c("10th to 90th percentile", "25th to 75th percentile"))
method_order <- c("Full X", "CSDR", "PCA", "MAVE", "pCCA")
comparison$method <- factor(comparison$method, levels = rev(method_order))
method_labels <- with(unique(comparison[c("method", "dimension")]),
                      setNames(sprintf("%s  (d = %d)", method, dimension), method))
fig <- ggplot(comparison, aes(x = grams, y = method)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_segment(aes(x = lower95, xend = upper95, yend = method),
               colour = "#173F63", linewidth = 0.8) +
  geom_point(colour = "#173F63", size = 2.5) +
  facet_wrap(~contrast, nrow = 1) +
  scale_y_discrete(labels = method_labels) +
  labs(x = "Estimated change in birthweight (g), with 95% CI", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        strip.background = element_rect(fill = "grey95"))
ggsave(file.path(out_dir, "birthweight_contrasts_by_method.pdf"), fig, width = 8, height = 2.8)
