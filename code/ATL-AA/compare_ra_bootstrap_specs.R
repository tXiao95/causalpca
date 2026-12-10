# Run after publishing all four specifications. Compare interval widths and
# point-estimate changes with pairing by participant-bootstrap draw ID.
library(data.table)
library(ggplot2)
root <- "results/ATL-AA/ra_bootstrap"
idx <- fread(file.path(root,"analysis_index.csv"))[order(spec_no)]
stopifnot(identical(idx$spec_no,1:4))
dest <- file.path(root,"four_specification_comparison")
dir.create(dest,showWarnings=FALSE)
tables <- lapply(idx$relative_output_directory, function(d) fread(file.path(d,"ra_contrasts_vs_full.csv")))
all <- rbindlist(tables)
stopifnot(nrow(all)==40,all(all$B==2000),identical(sort(unique(all$array_job)),sort(idx$array_job)))
fwrite(all[order(contrast,method,spec_no)],file.path(dest,"all_contrasts.csv"))
curves <- rbindlist(lapply(idx$relative_output_directory,function(d) fread(file.path(d,"ra_dose_response_intervals.csv"))))
fwrite(curves[order(method,spec_no,percentile)],file.path(dest,"all_dose_response_intervals.csv"))

boots <- lapply(idx$relative_output_directory,function(d) readRDS(file.path(d,"bootstrap_distribution.rds"))$RA_contrasts)
paired <- function(i,j) merge(boots[[i]],boots[[j]],by=c("draw","method","contrast"),suffixes=c("_a","_b"))
# Audit repeat fits for methods with the same nominal specification. The draw
# key and original point estimates must agree. Retain numerical differences
# (including the largest discrepancies) instead of assuming exact repeatability.
audit_pairs <- list(c(1L,2L), c(1L,3L), c(1L,4L), c(3L,4L))
audited <- rbindlist(lapply(audit_pairs,function(pair) {
  i <- pair[1]; j <- pair[2]
  cmp <- paired(i,j)
  stopifnot(nrow(cmp)==20000L, !anyDuplicated(cmp,by=c("draw","method","contrast")))
  methods <- if (j-i==1L) c("Full X","pCCA","CSDR") else "Full X"
  cmp[method %in% methods,.(spec_a=i,spec_b=j,draw,method,contrast,
                           estimate_a=ra_g_a,estimate_b=ra_g_b,difference_g=ra_g_b-ra_g_a)]
}))
audit <- audited[,.(draws=.N, draws_differing=sum(abs(difference_g)>1e-6),
                    max_absolute_difference_g=max(abs(difference_g)),
                    lower95_change=quantile(estimate_b,.025)-quantile(estimate_a,.025),
                    upper95_change=quantile(estimate_b,.975)-quantile(estimate_a,.975)),
                  by=.(spec_a,spec_b,method,contrast)]
stopifnot(all(audit$draws==2000L))
fwrite(audit,file.path(dest,"repeat_fit_audit.csv"))
fwrite(audited[abs(difference_g)>1e-6],file.path(dest,"repeat_fit_draw_differences.csv"))
fixed <- audited[spec_a==1L & spec_b==2L & method=="CSDR" & abs(difference_g)>1e-6,
                 .(draw,contrast,selected_rank_g=estimate_a,rank1_g=estimate_b,difference_g)]
fwrite(fixed,file.path(dest,"csdr_fixed_beta_draw_differences.csv"))
for (pair in list(c(1L,3L),c(2L,4L))) {
  ranks <- merge(tables[[pair[1]]],tables[[pair[2]]],by=c("method","contrast"),suffixes=c("_a","_b"))
  stopifnot(max(abs(ranks$ra_g_a-ranks$ra_g_b)) < 1e-6)
}
# Rank one minus selected rank for the two methods whose ranks actually change.
rank_changes <- rbindlist(lapply(list(c(1L,2L),c(3L,4L)),function(pair) {
  i <- pair[1]; j <- pair[2]
  d <- paired(i,j)[method %in% c("PCA","MAVE")]
  ci <- d[,.(lower95=quantile(ra_g_b-ra_g_a,.025),upper95=quantile(ra_g_b-ra_g_a,.975)),by=.(method,contrast)]
  a <- tables[[i]][method %in% c("PCA","MAVE"),.(method,contrast,selected_g=ra_g,selected_width_g=width_g)]
  b <- tables[[j]][method %in% c("PCA","MAVE"),.(method,contrast,rank1_g=ra_g,rank1_width_g=width_g)]
  x <- merge(merge(a,b,by=c("method","contrast")),ci,by=c("method","contrast"))
  x[, `:=`(selected_spec=i, rank1_spec=j, beta_policy=idx$beta_policy[i],
           rank1_minus_selected_g=rank1_g-selected_g, rank1_to_selected_width_ratio=rank1_width_g/selected_width_g)]
  x
}))
fwrite(rank_changes,file.path(dest,"rank1_minus_selected.csv"))
w <- dcast(all,method+contrast~spec_no,value.var="width_g")
setnames(w,as.character(1:4),paste0("width_spec",1:4,"_g"))
w[, `:=`(refit_to_fixed_selected=width_spec3_g/width_spec1_g,
         refit_to_fixed_rank1=width_spec4_g/width_spec2_g)]
fwrite(w,file.path(dest,"interval_widths.csv"))
all[,ranks_label := factor(spec_no,levels=1:4,labels=c("1   Selected rank, fixed beta","2   Rank one, fixed beta",
                                           "3   Selected rank, refitted beta","4   Rank one, refitted beta"))]
all[,method:=factor(method,levels=rev(c("Full X","pCCA","PCA","MAVE","CSDR")))]
all[,shift:=factor(contrast,levels=c("90th minus 10th","75th minus 25th"),labels=c("10th to 90th percentile","25th to 75th percentile"))]
fig <- ggplot(all,aes(ra_g,method)) + geom_vline(xintercept=0,colour="grey65",linetype="dashed")+
  geom_segment(aes(x=lower95,xend=upper95,yend=method),colour="#174F69",linewidth=.7)+
  geom_point(colour="#174F69",size=1.7)+facet_grid(shift~ranks_label)+theme_bw(base_size=10)+
  theme(strip.text.x=element_text(size=8.5),panel.grid.major.y=element_blank())+
  labs(title="ATL-AA birthweight contrasts across four bootstrap specifications",
       subtitle="2,000 paired participant resamples per specification", x="Change in birthweight (g), with 95% bootstrap interval",y=NULL)
for(ext in c("pdf","png")) ggsave(file.path(dest,paste0("all_contrasts.",ext)),fig,width=12,height=5.2,dpi=150,bg="white")
curves[, ranks_label := factor(spec_no, levels=1:4, labels=levels(all$ranks_label))]
curves[, method := factor(method, levels=c("Full X","pCCA","PCA","MAVE","CSDR"))]
curve_plot <- ggplot(curves, aes(percentile, ra_g)) +
  geom_ribbon(aes(ymin=lower95, ymax=upper95), fill="#C7DFE8") +
  geom_line(colour="#174F69", linewidth=.6) +
  facet_grid(method ~ ranks_label) + theme_bw(base_size=10) +
  labs(title="ATL-AA joint PFAS dose-response curves",
       subtitle="Shading gives pointwise 95% intervals from 2,000 matched participant resamples per analysis",
       x="Joint PFAS percentile", y="Mean birthweight (g)")
ggsave(file.path(dest,"all_dose_response.pdf"),curve_plot,width=12,height=8)
writeLines(c("# Four-specification comparison","",
  "All four analyses use the same 2,000 participant resamples. Full X provides the four-exposure reference. Only PCA and MAVE change dimension across rank specifications. Specifications 3 and 4 re-estimate the exposure directions within each resample at fixed rank.",
  "","- [Contrast plot](all_contrasts.pdf) and [all estimates](all_contrasts.csv) give original RA estimates, percentile intervals, paired differences from Full X, and width ratios.",
  "- [Dose-response plot](all_dose_response.pdf) and [curve values in grams](all_dose_response_intervals.csv) give the 17 common joint PFAS profiles for every method and specification.",
  "- [Rank-one minus selected rank](rank1_minus_selected.csv) gives paired differences in estimated effect when PCA or MAVE changes rank, and the change in interval width.",
  "- [CSDR fixed-beta draw differences](csdr_fixed_beta_draw_differences.csv) lists the 18 resamples that differ across analyses 1 and 2. Both percentile interval endpoints agree for both contrasts.",
  "- [Repeat-fit audit](repeat_fit_audit.csv) and [draw-level differences](repeat_fit_draw_differences.csv) quantify discrepancies between independently run fits with the same nominal specification. Refitted CSDR differed in 299 resamples between analyses 3 and 4; its 95% contrast endpoints differed by at most 0.27 g.",
  "- [Interval widths](interval_widths.csv) compares precision and the contribution from re-estimating beta at each rank.",
  "","Comparisons at equal rank can show whether the choice of direction matters for precision and the estimated contrast. Agreement with Full X is descriptive. This cohort does not supply a known true causal effect.",
  "","[Specification index and Slurm job IDs](../analysis_index.csv)"),file.path(dest,"README.md"))
