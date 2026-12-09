# Summarize pointwise coverage across the 100 fixed test points.
d <- read.csv('../../results/jasa-initial-submission/main_paper_final_results_nnet/interaction/ers_table.csv')
methods <- c('Oracle-MAVE' = 'Oracle', 'RA-MAVE' = 'CSDR', 'Full_X' = 'Full X', 'MAVE' = 'MAVE')
ns <- c(5000)
lines <- c('\\begin{tabular}{lc}', '\\toprule',
           'Method & $n=5000$ \\\\', '\\midrule')
for (m in names(methods)) {
  cells <- vapply(ns, function(n) {
    x <- d[d$method == m & d$n_str == paste('n =', n), ]
    stopifnot(nrow(x) == 100, length(unique(x$eval_id)) == 100, !anyNA(x$coverage))
    q <- quantile(x$coverage, c(.25, .5, .75)) * 100
    sprintf('\\shortstack{%.1f\\\\(%.1f--%.1f)}', q[2], q[1], q[3])
  }, character(1))
  lines <- c(lines, paste0(paste(c(methods[[m]], cells), collapse = ' & '), ' \\\\[5pt]'))
}
writeLines(c(lines, '\\bottomrule', '\\end{tabular}'), 'simulation_coverage_summary.tex')
