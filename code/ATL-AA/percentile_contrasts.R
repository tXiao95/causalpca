# Run from the repository root with Rscript code/ATL-AA/percentile_contrasts.R.
# Uses the cohort and CSDR specification in code/ATL-AA/analysis.R.
library(data.table)
library(SuperLearner)
for (pkg in c("glmnet", "earth", "xgboost", "ranger", "MAVE", "mvtnorm", "readxl"))
  loadNamespace(pkg)
source("R/nuisance_outcome_regression.R")
source("R/nuisance_gps.R")
source("R/estimate_ERS.R")
source("R/crossfit_ERS.R")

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
mave <- MAVE::mave(reformulate(exposures, "pseudo"), data = data.frame(X, pseudo),
                   method = "meanMAVE", max.dim = length(exposures))
dimension <- MAVE::mave.dim(mave)$dim.min
stopifnot(dimension == 1)
beta <- qr.Q(qr(mave$dir[[dimension]]))
# Define profiles in concentration units before applying the fitted transformation.
probs <- c(.10, .25, .75, .90)
profiles <- vapply(raw_X, quantile, numeric(4), probs = probs)
targets <- data.frame(Z1 = drop(log2(profiles) %*% beta))
index <- data.frame(Z1 = drop(as.matrix(X) %*% beta))
fit <- crossfit_ERS(Y, index, C, targets, estimator = "DR", L = 5,
  outcome_fitter = SL_outcome_fitter, gps_fitter = mvn_fitter, optimize_bw = TRUE,
  seed = 42, return_influence = TRUE)
lo <- c(1, 2)
hi <- c(4, 3)
delta <- fit$results$estimate[hi] - fit$results$estimate[lo]
paired <- fit$influence[, hi] - fit$influence[, lo]
se <- apply(paired, 2, sd) / sqrt(nrow(dat))
stopifnot(all(is.finite(delta)), all(is.finite(se)),
  isTRUE(all.equal(unname(apply(fit$influence, 2, sd) / sqrt(nrow(dat))), fit$results$se)))
out <- data.frame(contrast = c("90th minus 10th", "75th minus 25th"), n = nrow(dat),
                  grams = delta, se = se, lower95 = delta - 1.96 * se, upper95 = delta + 1.96 * se)
print(setNames(drop(beta), exposures))
# Orient the reported index as on the slides (positive PFOS loading).
slide_sign <- sign(beta[match("PFOS", exposures), 1])
profile_table <- data.frame(percentile = probs * 100, profiles,
                            Z_slide = slide_sign * targets$Z1,
                            estimated_grams = fit$results$estimate,
                            lower95_grams = fit$results$ci_lower,
                            upper95_grams = fit$results$ci_upper)
profile_table[paste0("log2_", exposures)] <- log2(profiles)
print(profile_table)
write.csv(profile_table, "results/jasa-initial-submission/ATL-AA/percentile_profiles.csv", row.names = FALSE)
print(out)
write.csv(out, "results/jasa-initial-submission/ATL-AA/percentile_contrasts.csv", row.names = FALSE)
