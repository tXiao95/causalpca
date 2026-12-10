# Rscript code/ATL-AA/plot_ra_z_curves.R [workers]
# Original-sample RA predictions on native Z axes. Confidence intervals for the
# joint-percentile path target a different intervention and are shown in the other figure.
Sys.setenv(ATLAA_SPEC="conditional_on_beta")
source("code/ATL-AA/bootstrap_ra_dose_response.R")
root <- dirname(projection_file)
args <- commandArgs(trailingOnly=TRUE)
workers <- if (length(args)) as.integer(args[1]) else 1L
stopifnot(workers >= 1L)
specs <- c("conditional_on_beta", "rank1_fixed_beta")
basis <- setNames(lapply(specs, function(key) readRDS(file.path(root,key,"original_projections.rds"))),specs)
reduced <- setdiff(methods,"Full X")
requests <- data.table(specification=c(rep(specs[1],4),rep(specs[2],2)), method=c(reduced,"PCA","MAVE"))
fit_axes <- function(i) {
  key <- requests$specification[i]
  method <- requests$method[i]
  index <- project(log_X, method, basis[[key]])
  med <- apply(index,2,median)
  curve <- rbindlist(lapply(seq_len(ncol(index)),function(k) {
    limits <- quantile(index[,k],c(.10,.90))
    z <- seq(limits[1],limits[2],length.out=41L)
    target <- matrix(rep(med,each=length(z)),nrow=length(z),dimnames=list(NULL,colnames(index)))
    target[,k] <- z
    data.table(method, dimension=ncol(index), component=colnames(index)[k],
               score=z, as.data.frame(target))
  }))
  profiles <- log2(basis[[key]]$concentration_profiles)
  profile_targets <- project(profiles,method,basis[[key]])
  targets <- rbind(as.matrix(curve[, colnames(index),with=FALSE]),profile_targets)
  response <- suppressMessages(crossfit_ERS(dat$birth_weight,index,as.data.frame(dat[,..covars]),
                    targets,estimator="RA",L=5,seed=42,outcome_fitter=SL_outcome_fitter))$results$estimate
  curve[,ra_g := head(response,.N)]
  check <- fread(file.path(root,key,"observed_dose_response.csv"))
  check <- check[check$method==requests$method[i]][order(percentile)]
  stopifnot(all(is.finite(response)),length(tail(response,nrow(profile_targets))) == nrow(check),
            max(abs(tail(response,nrow(profile_targets))-check$ra_g)) < 1e-5)
  list(key=key,method=method,data=curve)
}
fits <- parallel::mclapply(seq_len(nrow(requests)), fit_axes, mc.cores=min(workers,nrow(requests)),mc.set.seed=FALSE)
stopifnot(!any(vapply(fits,inherits,logical(1),"try-error")))
library(ggplot2)
for (s in seq_along(specs)) {
  key <- specs[s]
  relevant <- Filter(function(f) f$key == key || (s == 2L && f$method %in% c("CSDR","pCCA")), fits)
  df <- rbindlist(lapply(relevant, `[[`,"data"),fill=TRUE)
  df[, `:=`(spec_no=s,specification=key)]
  setcolorder(df,c("spec_no","specification","method","dimension","component","score","ra_g"))
  fwrite(df,file.path(root,key,"ra_dose_response_by_z.csv"))
  df[, panel := paste(method,component,sep="  /  ")]
  df[, panel := factor(panel,levels=unique(panel))]
  fig <- ggplot(df,aes(score,ra_g)) +
    geom_line(linewidth=.85,colour="#174F69") +
    facet_wrap(~panel,scales="free_x",ncol=if(s==1L) 4L else 2L) +
    theme_bw(base_size=11) +
    labs(title=sprintf("Analysis %d | Birthweight by exposure score",s),
         subtitle=if(s==1L) "Original RA fits; other score components held at their cohort medians" else "Original rank-one RA fits",
         x="Fitted exposure score (observed 10th to 90th percentile)",y="Estimated mean birthweight (g)",
         caption="Lines show point estimates. Signs and units follow the saved method-specific directions.")
  for (ext in c("pdf","png"))
    ggsave(file.path(root,key,paste0("ra_dose_response_by_z.",ext)),fig,width=if(s==1L)11 else 8,
           height=5.6,dpi=160,bg="white")
}
