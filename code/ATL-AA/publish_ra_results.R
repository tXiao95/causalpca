# From the repository root: Rscript code/ATL-AA/publish_ra_results.R <specification> <collected directory>
# Verify the collector's files, then produce self-identifying local results and a reader's guide.
library(data.table)
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- "results/ATL-AA/ra_bootstrap"
index <- fread(file.path(root, "analysis_index.csv"))
info <- index[specification == args[1]]
stopifnot(nrow(info) == 1L)
src <- normalizePath(args[2])
dest <- info$relative_output_directory
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
curve <- fread(file.path(src, "ra_dose_response_intervals.csv"))
delta <- fread(file.path(src, "ra_contrast_intervals.csv"))
observed_curve <- fread(file.path(src, "observed_dose_response.csv"))
observed_delta <- fread(file.path(src, "observed_contrasts.csv"))
boot <- readRDS(file.path(src, "bootstrap_distribution.rds"))
methods <- c("Full X", "pCCA", "PCA", "MAVE", "CSDR")
ranks <- c(info$full_x_d, info$pcca_d, info$pca_d, info$mave_d, info$csdr_d)
names(ranks) <- methods
B <- info$bootstrap_draws
refitted <- startsWith(info$beta_policy, "Refit")
p <- boot$projection
expected_ids <- seq_len(B)
stopifnot(identical(vapply(p$beta, ncol, integer(1)), ranks))
if (refitted) {
  stopifnot(length(boot$draw_projections) == B,
            all(vapply(boot$draw_projections, function(z) identical(vapply(z$beta, ncol, integer(1)), ranks), logical(1))),
            !identical(boot$draw_projections[[1]]$beta$CSDR, boot$draw_projections[[2]]$beta$CSDR))
}
for (endpoint in c("curve","delta")) {
  is_curve <- endpoint == "curve"
  values <- if (is_curve) boot$RA_curves else boot$RA_contrasts
  reported <- if (is_curve) curve else delta
  observed <- if (is_curve) observed_curve else observed_delta
  key <- c("method", if (is_curve) "percentile" else "contrast")
  stopifnot(setequal(values$draw, expected_ids), !anyDuplicated(values, by = c("draw",key)),
            all(is.finite(values$ra_g)), all(values$dimension == ranks[values$method]))
  checks <- values[, .(n = .N, low = quantile(ra_g,.025), high = quantile(ra_g,.975)), by = key]
  v <- merge(merge(reported, checks, by = key), observed[, c(key,"ra_g"), with = FALSE],
             by = key, suffixes = c("", "_original"))
  stopifnot(nrow(v) == if (is_curve) 85L else 10L, all(v$n == B), all(v$B == B),
            max(abs(v$ra_g - v$ra_g_original), abs(v$low - v$lower95), abs(v$high - v$upper95)) < 1e-6)
}
endpoint <- dcast(boot$RA_curves[percentile %in% c(10,25,75,90)], draw + method ~ percentile, value.var="ra_g")
from_curve <- rbind(endpoint[,.(draw,method,contrast="90th minus 10th",diff=`90`-`10`)],
                    endpoint[,.(draw,method,contrast="75th minus 25th",diff=`75`-`25`)])
check_delta <- merge(from_curve, boot$RA_contrasts, by=c("draw","method","contrast"))
stopifnot(nrow(check_delta)==10L*B, max(abs(check_delta$diff-check_delta$ra_g)) < 1e-6)

write_table <- function(t, name) {
  x <- copy(as.data.table(t))
  x[, `:=`(spec_no=info$spec_no, specification=info$specification, array_job=info$array_job)]
  setcolorder(x,c("spec_no","specification","array_job"))
  fwrite(x,file.path(dest,name))
}
write_table(curve, "ra_dose_response_intervals.csv")
write_table(delta, "ra_contrast_intervals.csv")
write_table(observed_curve, "observed_dose_response.csv")
write_table(observed_delta, "observed_contrasts.csv")
beta <- rbindlist(lapply(methods, function(m) {
  b <- p$beta[[m]]
  data.table(method=m, direction=colnames(b), input=if(m=="PCA") "standardized log2" else "log2",
             as.data.frame(t(b)))
}))
beta_file <- if (refitted) "original_projection_matrices.csv" else "fixed_projection_matrices.csv"
write_table(beta,beta_file)
write_table(data.table(exposure=names(p$pca_center), center=p$pca_center, scale=p$pca_scale),"pca_scaling.csv")
write_table(data.table(percentile=sort(unique(curve$percentile)),as.data.frame(p$concentration_profiles)),
            "original_concentration_profiles.csv")
saveRDS(p,file.path(dest,"original_projections.rds"))
if (normalizePath(dest) != src)
  stopifnot(file.copy(file.path(src,"bootstrap_distribution.rds"), dest, overwrite=TRUE))

# Pair each reduced estimate with Full X in the same draw. Width comparisons
# are descriptive; the paired interval quantifies the estimated difference.
full <- boot$RA_contrasts[method=="Full X",.(draw,contrast,full=ra_g)]
paired <- merge(boot$RA_contrasts,full,by=c("draw","contrast"))
paired <- paired[,.(paired_lower95=quantile(ra_g-full,.025),paired_upper95=quantile(ra_g-full,.975)),
                 by=.(method,contrast)]
delta[,width_g := upper95-lower95]
full_point <- delta[method=="Full X",.(contrast,full_g=ra_g,full_width=width_g)]
relative <- merge(merge(delta,full_point,by="contrast"),paired,by=c("method","contrast"))
relative[, `:=`(difference_vs_full_g=ra_g-full_g, width_ratio_vs_full=width_g/full_width)]
write_table(relative, "ra_contrasts_vs_full.csv")

title <- sprintf("Analysis %d | %s",info$spec_no,if (info$pca_d == 1L) "One direction per reduction" else "Original selected dimensions")
sub <- sprintf("%s, %s participant resamples",info$beta_policy, format(B,big.mark=","))
curve[,method := factor(method,levels=methods)]
fig <- ggplot(curve,aes(percentile,ra_g)) +
  geom_ribbon(aes(ymin=lower95,ymax=upper95),fill="#C7DFE8") +
  geom_line(colour="#174F69",linewidth=.85) + facet_wrap(~ method, nrow=2) +
  theme_bw(base_size=11) + labs(title=title,subtitle=sub,x="Joint PFAS percentile",
                                y="Mean birthweight (g)",caption="Shading indicates pointwise 95% bootstrap intervals.")
ggsave(file.path(dest,"ra_dose_response.pdf"),fig,width=8.8,height=5.4)
ggsave(file.path(dest,"ra_dose_response.png"),fig,width=8.8,height=5.4,dpi=160,bg="white")
delta[,method := factor(method,levels=rev(methods))]
delta[,shift := factor(contrast,levels=c("90th minus 10th","75th minus 25th"),
                       labels=c("10th to 90th percentile","25th to 75th percentile"))]
fig <- ggplot(delta,aes(ra_g,method)) +
  geom_vline(xintercept=0,colour="grey55",linetype="dashed") +
  geom_segment(aes(x=lower95,xend=upper95,yend=method),colour="#174F69",linewidth=.9) +
  geom_point(colour="#174F69",size=2.6) + facet_wrap(~shift) + theme_bw(base_size=11) +
  labs(title=title,subtitle=sub,x="Change in birthweight (g), with 95% bootstrap interval",y=NULL)
ggsave(file.path(dest,"ra_contrasts.pdf"),fig,width=8.6,height=3.6)
ggsave(file.path(dest,"ra_contrasts.png"),fig,width=8.6,height=3.6,dpi=160,bg="white")

fmt <- function(g,l,u) sprintf("%.1f (%.1f, %.1f)",g,l,u)
tbl <- vapply(methods,function(m) {
  a <- delta[method==m & contrast=="90th minus 10th"]
  b <- delta[method==m & contrast=="75th minus 25th"]
  sprintf("| %s | %d | %s | %s |",m,ranks[m],fmt(a$ra_g,a$lower95,a$upper95),fmt(b$ra_g,b$lower95,b$upper95))
}, "")
writeLines(c(sprintf("# ATL-AA birthweight results for analysis %d", info$spec_no),"",
  sprintf("**%s. %s.** These are the final results from %s participant bootstrap resamples of the 305 complete-case, full-term participants.",
          info$rank_policy, info$beta_policy,format(B,big.mark=",")),"",
  "All four PFAS move together between their respective marginal concentration percentiles. Each draw re-estimates the concentration percentiles and refits the five-fold regression-adjustment (RA) outcome model. The outcome is birthweight in grams.",
  "", "| Exposure representation | Dimensions | 10th to 90th, g (95% CI) | 25th to 75th, g (95% CI) |",
  "|---|---:|---:|---:|",tbl,"",
  "## Final estimates","",
  "- [Dose-response curves](ra_dose_response.pdf) and [curve values](ra_dose_response_intervals.csv) give the estimated mean birthweight at 17 profiles. Curve intervals are pointwise.",
  if (file.exists(file.path(dest,"ra_dose_response_by_z.pdf")))
    "- [Dose-response by fitted score Z](ra_dose_response_by_z.pdf) and [score-grid values](ra_dose_response_by_z.csv) show original RA point estimates. Each score varies over its central 80% with the other components held at their medians.",
  "- [Contrast figure](ra_contrasts.pdf) and [contrast estimates](ra_contrast_intervals.csv) give the higher-minus-lower profile change. Each interval uses the 2.5th and 97.5th percentiles of the within-draw difference.",
  "- [Paired comparisons with Full X](ra_contrasts_vs_full.csv) give differences in grams, their paired intervals, and interval-width ratios. The full-exposure estimate serves as an observational reference.",
  "- [Original-sample DR benchmark and RA curves](observed_dose_response.csv) and [benchmark contrasts](observed_contrasts.csv) keep the DR estimates and their influence-based intervals separate from the official RA percentile intervals.",
  "", "## Exposure transformations and draws","",
  sprintf("- [Original beta matrices](%s), [PCA centering and scaling](pca_scaling.csv), and [concentration profiles](original_concentration_profiles.csv) define how the PFAS profiles map to the method-specific scores.",beta_file),
  "- [Full-precision original projections](original_projections.rds) and [bootstrap distributions](bootstrap_distribution.rds) are R objects. The latter stores draws for all 85 profile means and all ten contrasts.",
  if (refitted) "- The distribution object also stores each draw’s beta matrices and PCA transformation. Dimensions were fixed before resampling." else "- These intervals condition on the original fitted directions, their dimensions, and the original PCA centering and scaling.",
  "", "## Provenance","",
  sprintf("Specification `%s`. Benchmark job `%s`, array `%s`, collector `%s`. Each of the 500 Slurm tasks runs four draws. The [run metadata](run_info.csv) records the cluster directory and log pattern.",info$specification,info$benchmark_job,info$array_job,info$collector_job),
  "", "[All specifications and job IDs](../analysis_index.csv) · [Analysis guide](../../../../code/ATL-AA/bootstrap_analyses.md)"),
  file.path(dest,"README.md"))
cat("Verified and published",info$specification,"\n")
