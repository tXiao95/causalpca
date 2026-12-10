# Run from the repository root. Supply an output directory for the CSV and RDS.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript code/ATL-AA/export_refitted_csdr_beta.R OUTPUT_DIR")
projection <- readRDS("results/ATL-AA/ra_bootstrap/original_projections.rds")
beta <- projection$beta$CSDR
stopifnot(is.matrix(beta), ncol(beta) == 1L,
          identical(rownames(beta), c("PFOS", "PFOA", "PFNA", "PFHXS")))
dir.create(args[1], recursive = TRUE, showWarnings = FALSE)
# Figure 3 plots -Z1. Negate the saved fitted direction to express that score.
coefficients <- data.frame(exposure = rownames(beta), fitted_beta = drop(beta),
                           beta_in_figure_3_orientation = -drop(beta))
write.csv(coefficients, file.path(args[1], "csdr_beta.csv"), row.names = FALSE)
saveRDS(beta, file.path(args[1], "csdr_beta.rds"))
