# From the project root: Rscript code/ATL-AA/bootstrap_ra_dose_response.R [draws] [workers]
# ATLAA_SPEC chooses the rank and whether exposure directions are refit in a draw.
# "conditional_on_beta" reproduces the original selected-rank analysis.
# Default 2,000 paired participant resamples. Completed draws can be resumed.
# For Slurm: benchmark | draw <global draw ID> | chunk <array task 1-500> | collect <draw count>.
library(data.table)
library(SuperLearner)
packages <- c("data.table", "SuperLearner", "glmnet", "earth", "xgboost", "mvtnorm", "readxl")
spec <- Sys.getenv("ATLAA_SPEC", "conditional_on_beta")
stopifnot(spec %in% c("conditional_on_beta", "rank1_fixed_beta", "selected_rank_refit_beta", "rank1_refit_beta"))
rank_one <- spec %in% c("rank1_fixed_beta", "rank1_refit_beta")
refit <- spec %in% c("selected_rank_refit_beta", "rank1_refit_beta")
if (rank_one || refit) packages <- c(packages, "MAVE")
if (refit) packages <- c(packages, "ranger")
for (pkg in packages) loadNamespace(pkg)
helpers <- paste0("R/", c("nuisance_outcome_regression", "nuisance_gps", "crossfit_ERS"), ".R")
if (refit) helpers <- c(helpers, "R/pCCA.R", "R/estimate_ERS.R")
for (path in helpers) source(path)
data.table::setDTthreads(1L)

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

# All four chemicals move to their own marginal percentile on the original scale.
percentiles <- seq(10L, 90L, by = 5L)
hi <- match(c(90, 75), percentiles)
lo <- match(c(10, 25), percentiles)
contrast_names <- c("90th minus 10th", "75th minus 25th")
methods <- c("Full X", "pCCA", "PCA", "MAVE", "CSDR")
projection_file <- "results/ATL-AA/ra_bootstrap/original_projections.rds"
projection <- readRDS(projection_file)
stopifnot(identical(names(projection$beta), methods),
          identical(names(projection$pca_center), exposures),
          identical(names(projection$pca_scale), exposures),
          all(vapply(projection$beta, function(b) identical(rownames(b), exposures), logical(1))))
out_dir <- file.path(dirname(projection_file), spec)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Take the solution fitted at the specified rank (MAVE bases need not be nested).
mave_at_rank <- function(X, response, d) {
  fit <- MAVE::mave(reformulate(exposures, "response"), data = data.frame(X, response),
                    method = "meanMAVE", max.dim = length(exposures))
  beta <- qr.Q(qr(fit$dir[[d]]))
  dimnames(beta) <- list(exposures, paste0("Z", seq_len(d)))
  beta
}
log_X <- log2(as.matrix(dat[, ..exposures]))
if (rank_one) {
  projection$beta$PCA <- projection$beta$PCA[, 1, drop = FALSE]
  projection$beta$MAVE <- mave_at_rank(as.data.frame(log_X), dat$birth_weight, 1L)
  stopifnot(ncol(projection$beta$CSDR) == 1L, ncol(projection$beta$pCCA) == 1L)
}
ranks <- vapply(projection$beta, ncol, integer(1))

refit_projection <- function(X, Y, C, id) {
  X <- as.data.frame(X)
  set.seed(123)
  global <- outcome_model(Y, X, C, SL_outcome_fitter,
    SL.lib = c("SL.glmnet", "SL.glm", "SL.earth", "SL.xgboost", "SL.ranger"),
    cvControl = list(V = 10), id = id)
  # Duplicate participants have identical targets; standardize over the full resample.
  first <- !duplicated(id)
  mean_unique <- suppressMessages(estimate_ERS(Y, X, C, x_eval = X[first, , drop = FALSE],
    out_model = global, estimator = "RA", return_vector = TRUE))
  pseudo <- mean_unique[match(id, id[first])]
  basis <- projection[c("beta", "pca_center", "pca_scale")]
  basis$beta$CSDR <- mave_at_rank(X, pseudo, ranks["CSDR"])
  basis$beta$MAVE <- mave_at_rank(X, Y, ranks["MAVE"])

  design <- model.matrix(~ ., C)
  design_qr <- qr(design)
  keep <- setdiff(design_qr$pivot[seq_len(design_qr$rank)], 1L)
  partial <- pCCA(Y, X, design[, keep, drop = FALSE])[exposures, 1L, drop = FALSE]
  basis$beta$pCCA <- qr.Q(qr(partial))
  dimnames(basis$beta$pCCA) <- dimnames(projection$beta$pCCA)
  pc <- prcomp(X, center = TRUE, scale. = TRUE)
  basis$beta$PCA <- pc$rotation[, seq_len(ranks["PCA"]), drop = FALSE]
  basis$pca_center <- pc$center
  basis$pca_scale <- pc$scale
  stopifnot(identical(vapply(basis$beta, ncol, integer(1)), ranks))
  basis
}

project <- function(log_X, method, basis) {
  if (method == "PCA") log_X <- scale(log_X, basis$pca_center, basis$pca_scale)
  as.matrix(log_X) %*% basis$beta[[method]]
}

fit_draw <- function(b) {
  benchmark <- b == 0L
  n <- nrow(dat)
  set.seed(810000L + b)
  rows <- if (benchmark) seq_len(n) else sample.int(n, n, replace = TRUE)
  sample_data <- dat[rows]
  Y <- sample_data$birth_weight
  C <- as.data.frame(sample_data[, ..covars])
  id <- if (!benchmark) rows
  X <- log_X[rows, , drop = FALSE]
  basis <- if (!benchmark && refit) refit_projection(X, Y, C, id) else projection
  # The population percentile is the target, so concentrations are re-estimated.
  profiles <- vapply(sample_data[, ..exposures], quantile, numeric(length(percentiles)),
                     probs = percentiles / 100)
  target_X <- log2(profiles)
  curve <- delta <- vector("list", length(methods))
  names(curve) <- names(delta) <- methods
  for (method in methods) {
    index <- project(X, method, basis)
    d <- ncol(index)
    targets <- project(target_X, method, basis)
    fit <- suppressMessages(crossfit_ERS(Y, index, C, targets,
      estimator = if (benchmark) "DR" else "RA", L = 5, seed = 42,
      outcome_fitter = SL_outcome_fitter, gps_fitter = mvn_fitter, optimize_bw = benchmark,
      return_influence = benchmark, return_dr_diagnostics = benchmark, subject_id = id))
    # The benchmark returns the RA component from identical out-of-fold predictions.
    estimates <- if (benchmark) fit$dr_diagnostics$ra_estimate else fit$results$estimate
    stopifnot(all(is.finite(estimates)))
    curve[[method]] <- data.table(method, dimension = d, percentile = percentiles, ra_g = estimates)
    delta[[method]] <- data.table(method, dimension = d, contrast = contrast_names,
                                  ra_g = estimates[hi] - estimates[lo])
    if (benchmark) {
      dr <- fit$results
      se <- apply(fit$influence[, hi] - fit$influence[, lo], 2, sd) / sqrt(n)
      dr_delta <- dr$estimate[hi] - dr$estimate[lo]
      curve[[method]][, `:=`(dr_g = dr$estimate, dr_se = dr$se, dr_lower95 = dr$ci_lower,
                            dr_upper95 = dr$ci_upper, dr_weight_ess = fit$dr_diagnostics$dr_weight_ess)]
      delta[[method]][, `:=`(dr_g = dr_delta, dr_se = se,
                            dr_lower95 = dr_delta - 1.96 * se, dr_upper95 = dr_delta + 1.96 * se)]
    }
  }
  list(draw = b, concentration_profiles = profiles, curve = rbindlist(curve), delta = rbindlist(delta),
       fitted_projection = if (!benchmark && refit) basis)
}

run_bootstrap <- function(args = commandArgs(trailingOnly = TRUE)) {
  mode <- if (length(args) && args[1] %in% c("benchmark", "draw", "chunk", "collect")) args[1] else "local"
  if (mode != "local") args <- args[-1]
  B <- if (length(args)) as.integer(args[1]) else 2000L
  workers <- if (length(args) > 1) as.integer(args[2]) else 1L
  stopifnot(length(args) <= 2L, is.finite(B), B >= if (mode %in% c("chunk", "draw")) 1L else 2L,
            workers >= 1L)
  # Invalidate cached fits when their inputs, estimation code, or installed learners change.
  signature <- list(specification = spec, data = unname(tools::md5sum(c("data/ATL-AA/ATL_AA_PFAS_N=532_two_visits.csv",
                                                  workbook, projection_file))),
                    code = tools::md5sum(c(helpers, "code/ATL-AA/bootstrap_ra_dose_response.R")),
                    versions = vapply(packages, function(p) as.character(packageVersion(p)), ""),
                    R = R.version.string)
  manifest <- tempfile()
  saveRDS(signature, manifest, version = 2)
  cache <- file.path("outputs/atl_aa_ra_bootstrap", spec, unname(tools::md5sum(manifest)))
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  if (mode %in% c("local", "benchmark")) saveRDS(signature, file.path(cache, "manifest.rds"))
  checkpoint <- function(b) file.path(cache, sprintf("draw_%05d.rds", b))
  run_one <- function(b) {
    path <- checkpoint(b)
    if (file.exists(path)) return(TRUE)
    warnings <- character()
    result <- withCallingHandlers(fit_draw(b), warning = function(w) {
      warnings <<- union(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    result$warnings <- warnings
    tmp <- tempfile(tmpdir = cache)
    saveRDS(result, tmp)
    stopifnot(file.rename(tmp, path))
    TRUE
  }
  if (mode %in% c("chunk", "draw")) {
    if (!file.exists(checkpoint(0L))) stop("Run the benchmark with the same inputs and libraries first.")
    if (mode == "chunk") {
      stopifnot(B <= 500L)
      draw_ids <- 4L * (B - 1L) + seq_len(4L)
    } else {
      draw_ids <- B
    }
    for (draw_id in draw_ids) {
      run_one(draw_id)
      message("Saved draw ", draw_id)
    }
    quit(save = "no")
  }
  if (mode %in% c("benchmark", "local")) run_one(0L)
  original <- readRDS(checkpoint(0L))
  if (mode != "collect") {
    fwrite(original$curve, file.path(out_dir, "observed_dose_response.csv"))
    fwrite(original$delta, file.path(out_dir, "observed_contrasts.csv"))
    beta_table <- rbindlist(lapply(methods, function(m) {
      beta <- projection$beta[[m]]
      data.table(method = m, direction = colnames(beta), as.data.frame(t(beta)))
    }))
    fwrite(beta_table, file.path(out_dir, if (refit) "original_projection_matrices.csv" else "fixed_projection_matrices.csv"))
    saveRDS(projection, file.path(out_dir, "original_projections.rds"))
    if (mode == "benchmark") quit(save = "no")
  }
  pending <- which(!file.exists(checkpoint(seq_len(B))))
  if (mode == "collect" && length(pending)) {
    stop("Missing ", length(pending), " required draws; first missing ID is ", pending[1])
  }
  message(sprintf("Bootstrap: %d draws, %d pending, %d workers; checkpoints in %s",
                  B, length(pending), workers, cache))
  for (start in seq_along(pending)[(seq_along(pending) - 1L) %% (4L * workers) == 0L]) {
    batch <- pending[start:min(length(pending), start + 4L * workers - 1L)]
    status <- parallel::mclapply(batch, run_one, mc.cores = workers, mc.set.seed = FALSE,
                                  mc.preschedule = FALSE)
    ok <- vapply(status, identical, logical(1), TRUE)
    if (!all(ok)) stop("Failed bootstrap draws: ", paste(batch[!ok], collapse = ", "),
                       ". First error: ", as.character(status[which(!ok)[1]]))
    message(sprintf("Completed %d/%d", sum(file.exists(checkpoint(seq_len(B)))), B))
  }

  draws <- lapply(checkpoint(seq_len(B)), readRDS)
  stack <- function(field) rbindlist(lapply(draws, `[[`, field), idcol = "draw")
  curve_draws <- stack("curve")
  delta_draws <- stack("delta")
  stopifnot(identical(vapply(draws, `[[`, integer(1), "draw"), seq_len(B)))
  summarize_boot <- function(values, point, keys) {
    summary <- values[, .(B = .N, boot_se = sd(ra_g), lower95 = quantile(ra_g, .025),
                          median = median(ra_g), upper95 = quantile(ra_g, .975)), by = keys]
    stopifnot(all(summary$B == B))
    summary[, conditioning := if (refit) "Fixed dimension, re-estimated projection" else "Fixed original projection"]
    merge(point[, c(keys, "dimension", "ra_g"), with = FALSE], summary, by = keys, sort = FALSE)
  }
  ra_curve <- summarize_boot(curve_draws, original$curve, c("method", "percentile"))
  ra_delta <- summarize_boot(delta_draws, original$delta, c("method", "contrast"))
  fwrite(ra_curve, file.path(out_dir, "ra_dose_response_intervals.csv"))
  fwrite(ra_delta, file.path(out_dir, "ra_contrast_intervals.csv"))
  saveRDS(list(RA_curves = curve_draws, RA_contrasts = delta_draws,
               projection = projection,
               draw_projections = if (refit) lapply(draws, `[[`, "fitted_projection"),
               signature = signature), file.path(out_dir, "bootstrap_distribution.rds"))

  library(ggplot2)
  plot <- ggplot(ra_curve, aes(percentile, ra_g)) +
    geom_ribbon(aes(ymin = lower95, ymax = upper95), fill = "#D4E5EF") +
    geom_line(colour = "#173F63", linewidth = 0.8) +
    facet_wrap(~method, nrow = 2) + theme_bw(base_size = 11) +
    labs(x = "Joint PFAS percentile", y = "Estimated mean birthweight (g)",
         caption = sprintf("Pointwise 95%% intervals, %s, %s participant resamples",
                           if (refit) "directions refitted at fixed dimensions" else "fixed original directions", B))
  ggsave(file.path(out_dir, "ra_dose_response.pdf"), plot, width = 8.5, height = 4.8)
  print(ra_delta)
}

if (sys.nframe() == 0L) run_bootstrap()
