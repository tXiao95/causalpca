# From the repository root: Rscript code/ATL-AA/bootstrap_csdr_sis.R
library(data.table)
library(ggplot2)

root <- "results/ATL-AA/ra_bootstrap"
index <- fread(file.path(root, "analysis_index.csv"))
dest <- file.path(root, "csdr_sis")
dir.create(dest, showWarnings = FALSE)
exposures <- c("PFOS", "PFOA", "PFNA", "PFHXS")

# Each saved CSDR fit here is rank one on log2 concentrations. Normalization
# makes squared coefficients exactly the diagonal of the orthogonal projector.
direction <- function(projection) {
  b <- projection$beta$CSDR
  stopifnot(identical(rownames(b), exposures), ncol(b) == 1L, all(is.finite(b)), sum(b^2) > 0)
  drop(b) / sqrt(sum(b^2))
}
summaries <- draws <- joint <- list()
for (i in c(3L,4L)) {
  spec <- index[spec_no == i]
  obj <- readRDS(file.path(spec$relative_output_directory, "bootstrap_distribution.rds"))
  ids <- sort(unique(obj$RA_contrasts$draw))
  # The collector loads checkpoints 1:B in numerical order before saving draw_projections.
  stopifnot(identical(ids, seq_len(spec$bootstrap_draws)), length(obj$draw_projections) == length(ids))
  original <- direction(obj$projection)
  b <- t(vapply(obj$draw_projections, direction, numeric(length(exposures))))
  score <- b^2
  stopifnot(all(abs(rowSums(score)-1) < 1e-12))
  ranks <- t(apply(score, 1, function(v) rank(-v, ties.method="average")))
  stopifnot(all(rowSums(ranks==1)==1))
  x <- data.table(spec_no=i, array_job=spec$array_job, draw=rep(ids,each=length(exposures)),
                  exposure=rep(exposures,length(ids)), sis=as.vector(t(score)), rank=as.vector(t(ranks)))
  x[,original_sis := unname(original[exposure]^2)]
  summaries[[as.character(i)]] <- x[,.(B=.N, original=first(original_sis), median=median(sis),
                                       lower025=quantile(sis,.025), upper975=quantile(sis,.975),
                                       first_count=sum(rank==1), fraction_ranked_first=mean(rank==1)),
                                    by=.(spec_no,array_job,exposure)]
  draws[[as.character(i)]] <- x
  combined <- score[,"PFOS"]+score[,"PFHXS"]
  joint[[as.character(i)]] <- data.table(spec_no=i, array_job=spec$array_job,
    original_pair_sis=sum(original[c("PFOS","PFHXS")]^2), median_pair_sis=median(combined),
    lower025=quantile(combined,.025), upper975=quantile(combined,.975),
    fraction_pair_over_half=mean(combined>.5),
    fraction_opposite_loadings=mean(b[,"PFOS"]*b[,"PFHXS"]<0))
}
s <- rbindlist(summaries)
x <- rbindlist(draws)
fwrite(x, file.path(dest,"csdr_sis_draws.csv"))
fwrite(s, file.path(dest,"csdr_sis_summary.csv"))
fwrite(rbindlist(joint), file.path(dest,"pfos_pfhxs_pair.csv"))
display <- c(PFOS="PFOS",PFOA="PFOA",PFNA="PFNA",PFHXS="PFHxS")
p <- ggplot(x[spec_no==3], aes(sis)) +
  geom_histogram(binwidth=.05,boundary=0,fill="#bad5dd",colour="white") +
  geom_vline(data=s[spec_no==3],aes(xintercept=original,colour="Original estimate"),linewidth=.8) +
  geom_vline(data=s[spec_no==3],aes(xintercept=median,colour="Bootstrap median"),linetype=2,linewidth=.8) +
  facet_wrap(~factor(exposure,levels=exposures,labels=unname(display)),ncol=2) +
  scale_colour_manual(NULL,values=c("Original estimate"="#8f451e","Bootstrap median"="#144e67")) +
  scale_x_continuous(breaks=seq(0,1,.25)) + theme_bw(base_size=11) +
  theme(legend.position="bottom") +
  labs(title="How consistently does each PFAS contribute to the CSDR direction?",
       subtitle="ATL-AA, 2,000 participant resamples with the CSDR direction refitted at rank one",
       x="Subspace importance score",y="Bootstrap draws")
ggsave(file.path(dest,"csdr_sis_distributions.pdf"),p,width=8,height=5.4)
