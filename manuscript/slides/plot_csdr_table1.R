#!/usr/bin/env Rscript

# Source: Hsiao, Chang, and Nabi, CSDR preprint, Table 1 (estimated d).
# https://arxiv.org/html/2606.14840v1#S5.T1
# Use the table's parenthetical SEs directly, as specified by the author.
# Values are transcribed from the table and retain its rounding.
# Run: Rscript /path/to/plot_csdr_table1.R
# Outputs are always saved beside this script.

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install ggplot2 first: install.packages('ggplot2')")
}
library(ggplot2)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
output_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1])))
} else {
  getwd()
}

sample_sizes <- c(100, 500, 1000, 2500, 5000)
methods <- c("Oracle", "CSDR", "PCA", "pCCA", "MAVE")
results <- data.frame(
  method = factor(rep(methods, each = 5), levels = methods),
  n = rep(sample_sizes, times = 5),
  mean_error = c(
    0.216, 0.030, 0.015, 0.006, 0.003, # Oracle
    1.343, 0.447, 0.223, 0.073, 0.026, # CSDR (RA in Table 1)
    1.997, 1.997, 1.997, 1.997, 1.997, # PCA
    1.316, 1.202, 1.100, 0.925, 0.743, # pCCA
    1.558, 1.292, 1.174, 1.097, 1.069  # MAVE
  ),
  se_error = c(
    0.136, 0.010, 0.005, 0.002, 0.001,
    0.341, 0.392, 0.288, 0.157, 0.035,
    0.002, 0.001, 0.001, 0.000, 0.000,
    0.119, 0.177, 0.202, 0.219, 0.203,
    0.221, 0.165, 0.103, 0.041, 0.021
  )
)

method_colors <- c(
  Oracle = "#009E73", CSDR = "#0072B2", PCA = "#666666",
  pCCA = "#E69F00", MAVE = "#CC79A7"
)

# Small symmetric offsets in log10 space separate methods at each sample size.
# Apply the same offsets to lines, points, and bars so they stay aligned.
results$n_plot <- results$n * 10^(
  (as.integer(results$method) - (length(methods) + 1) / 2) * 0.018
)
results$line_width <- ifelse(results$method == "CSDR", 1.05, 0.55)
results$line_alpha <- ifelse(results$method == "CSDR", 1, 0.65)
results$bar_alpha <- ifelse(results$method == "CSDR", 0.85, 0.5)

p <- ggplot(results, aes(n_plot, mean_error, color = method, group = method)) +
  geom_line(aes(linewidth = line_width, alpha = line_alpha)) +
  geom_errorbar(aes(ymin = mean_error - se_error,
                    ymax = mean_error + se_error, alpha = bar_alpha),
                width = 0.012, linewidth = 0.5, orientation = "x") +
  geom_point(aes(alpha = line_alpha), size = 2.2) +
  scale_linewidth_identity() +
  scale_alpha_identity() +
  scale_color_manual(values = method_colors) +
  scale_x_log10(breaks = sample_sizes,
                     labels = c("100", "500", "1,000", "2,500", "5,000"),
                     expand = expansion(mult = c(0.025, 0.025))) +
  scale_y_continuous(breaks = seq(0, 2, by = 0.5),
                     expand = expansion(mult = c(0.025, 0.04))) +
  labs(
    x = "Sample size", y = "Mean Frobenius norm error",
    color = NULL
  ) +
  theme_bw(base_size = 17) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(color = "#20242B"),
    plot.margin = margin(12, 18, 12, 12)
  )

ggsave(file.path(output_dir, "csdr_table1_frobenius.pdf"), p,
       width = 10.5, height = 5.7, device = grDevices::cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "csdr_table1_frobenius.png"), p,
       width = 10.5, height = 5.7, dpi = 300, bg = "white")
message("Saved PDF and PNG plots to ", output_dir)

# Dimension selection: use the full saved simulation table underlying the
# abridged slide table. Its proportions are rounded to two decimal places.
dimension_source <- file.path(
  output_dir, "../../results/jasa-initial-submission",
  "main_paper_final_results_nnet/interaction/simulation_gt_tables.rds"
)
if (!file.exists(dimension_source)) {
  stop("Cannot find dimension-selection results: ", dimension_source)
}
dimension_table <- as.data.frame(readRDS(dimension_source)$dhat[["_data"]])
method_labels <- c("Oracle-MAVE" = "Oracle", "RA-MAVE" = "CSDR", "MAVE" = "MAVE")
dimension_table <- dimension_table[
  as.character(dimension_table$method) %in% names(method_labels), , drop = FALSE
]
dimension_results <- data.frame(
  n = as.numeric(sub("n = ", "", as.character(dimension_table$n_str), fixed = TRUE)),
  method = factor(unname(method_labels[as.character(dimension_table$method)]),
                  levels = c("Oracle", "CSDR", "MAVE")),
  correct_proportion = as.numeric(dimension_table[["d = 2"]])
)
stopifnot(
  nrow(dimension_results) == 15L,
  !anyNA(dimension_results),
  !anyDuplicated(dimension_results[c("n", "method")]),
  setequal(dimension_results$n, sample_sizes),
  all(dimension_results$correct_proportion >= 0 &
        dimension_results$correct_proportion <= 1)
)

# Small offsets separate Oracle and CSDR where both select d = 2 in 100% of runs.
dimension_results$n_plot <- dimension_results$n * 10^(
  (as.integer(dimension_results$method) - 2) * 0.018
)
dimension_results$line_width <- ifelse(dimension_results$method == "CSDR", 1.05, 0.55)
dimension_results$line_alpha <- ifelse(dimension_results$method == "CSDR", 1, 0.65)

p_dimension <- ggplot(
  dimension_results,
  aes(n_plot, correct_proportion, color = method, group = method)
) +
  geom_line(aes(linewidth = line_width, alpha = line_alpha)) +
  geom_point(aes(alpha = line_alpha), size = 2.6) +
  scale_linewidth_identity() +
  scale_alpha_identity() +
  scale_color_manual(values = method_colors, breaks = c("Oracle", "CSDR", "MAVE")) +
  scale_x_log10(
    breaks = sample_sizes,
    labels = c("100", "500", "1,000", "2,500", "5,000"),
    expand = expansion(mult = c(0.025, 0.025))
  ) +
  scale_y_continuous(
    limits = c(0, 1), breaks = seq(0, 1, by = 0.25),
    labels = function(x) paste0(100 * x, "%"),
    expand = expansion(mult = c(0.035, 0.04))
  ) +
  labs(x = "Sample size", y = "Correct dimension selected (d = 2)",
       color = NULL) +
  theme_bw(base_size = 17) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(color = "#20242B"),
    plot.margin = margin(12, 18, 12, 12)
  )

ggsave(file.path(output_dir, "csdr_dimension_selection.pdf"), p_dimension,
       width = 10.5, height = 5.7, device = grDevices::cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "csdr_dimension_selection.png"), p_dimension,
       width = 10.5, height = 5.7, dpi = 300, bg = "white")
message("Saved dimension-selection PDF and PNG plots to ", output_dir)

# Show where incorrect selections go, using all available dimension columns.
# Normalize the rounded table proportions within each method/sample-size bar;
# rounding can otherwise make their sums differ slightly from one.
dimension_columns <- grep("^d = [0-9]+$", names(dimension_table), value = TRUE)
selected_dimensions <- as.integer(sub("d = ", "", dimension_columns, fixed = TRUE))
selection_matrix <- vapply(dimension_table[dimension_columns], as.numeric,
                          numeric(nrow(dimension_table)))
selection_categories <- c("Underselected (d < 2)", "Correct (d = 2)",
                          "Overselected (d > 2)")
category_proportions <- cbind(
  rowSums(selection_matrix[, selected_dimensions < 2, drop = FALSE]),
  rowSums(selection_matrix[, selected_dimensions == 2, drop = FALSE]),
  rowSums(selection_matrix[, selected_dimensions > 2, drop = FALSE])
)
stopifnot(all(is.finite(category_proportions)),
          all(category_proportions >= 0), all(rowSums(category_proportions) > 0))
category_proportions <- category_proportions / rowSums(category_proportions)
selection_distribution <- data.frame(
  n = factor(rep(dimension_results$n, times = 3), levels = sample_sizes),
  method = rep(dimension_results$method, times = 3),
  selection = factor(rep(selection_categories, each = nrow(dimension_results)),
                     levels = selection_categories),
  proportion = as.vector(category_proportions)
)

p_distribution <- ggplot(selection_distribution,
                         aes(n, proportion, fill = selection)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25,
           position = position_stack(reverse = TRUE)) +
  facet_wrap(~method, nrow = 1) +
  scale_fill_manual(values = setNames(c("#E69F00", "#0072B2", "#B8B8B8"),
                                     selection_categories)) +
  scale_x_discrete(labels = c("100", "500", "1,000", "2,500", "5,000")) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25),
                     labels = function(x) paste0(100 * x, "%"),
                     expand = expansion(mult = c(0, 0.015))) +
  labs(x = "Sample size", y = "Proportion of simulations", fill = NULL) +
  theme_bw(base_size = 17) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 13),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "#F2F5F8"),
    strip.text = element_text(face = "bold"),
    axis.title = element_text(color = "#20242B"),
    plot.margin = margin(12, 18, 12, 12)
  )

ggsave(file.path(output_dir, "csdr_dimension_selection_stacked.pdf"), p_distribution,
       width = 10.5, height = 5.7, device = grDevices::cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "csdr_dimension_selection_stacked.png"), p_distribution,
       width = 10.5, height = 5.7, dpi = 300, bg = "white")
message("Saved stacked dimension-selection PDF and PNG plots to ", output_dir)

# Table 3: mean RMSE for exposure-response surface estimation.
# Read the matching local results (three decimal places) rather than manually
# transcribing the preprint's two-decimal version. Use parenthetical errors
# directly, consistent with the author's requested convention for these plots.
rmse_table <- as.data.frame(readRDS(dimension_source)$ers_int_rmse[["_data"]])
rmse_labels <- c("Oracle-MAVE" = "Oracle", "RA-MAVE" = "CSDR",
                 "Full_X" = "Full X", "pCCA" = "pCCA", "MAVE" = "MAVE")
rmse_methods <- unname(rmse_labels)
rmse_table <- rmse_table[match(names(rmse_labels), as.character(rmse_table$method)), ]
rmse_results <- do.call(rbind, lapply(sample_sizes, function(sample_n) {
  entries <- as.character(rmse_table[[paste0("n = ", sample_n)]])
  data.frame(
    n = sample_n,
    method = factor(rmse_methods, levels = rmse_methods),
    mean_rmse = as.numeric(sub(" .*", "", entries)),
    reported_error = as.numeric(sub(".*\\(([^)]+)\\).*", "\\1", entries))
  )
}))
stopifnot(nrow(rmse_results) == length(sample_sizes) * length(rmse_methods), !anyNA(rmse_results),
          all(rmse_results$reported_error >= 0))
rmse_results$n_plot <- rmse_results$n * 10^(
  (as.integer(rmse_results$method) - (length(rmse_methods) + 1) / 2) * 0.018
)
rmse_results$line_width <- ifelse(rmse_results$method == "CSDR", 1.05, 0.55)
rmse_results$line_alpha <- ifelse(rmse_results$method == "CSDR", 1, 0.65)
rmse_results$bar_alpha <- ifelse(rmse_results$method == "CSDR", 0.85, 0.5)
rmse_colors <- c(Oracle = method_colors[["Oracle"]], CSDR = method_colors[["CSDR"]],
                 "Full X" = "#666666", pCCA = method_colors[["pCCA"]],
                 MAVE = method_colors[["MAVE"]])

p_rmse <- ggplot(rmse_results, aes(n_plot, mean_rmse, color = method, group = method)) +
  geom_line(aes(linewidth = line_width, alpha = line_alpha)) +
  geom_errorbar(aes(ymin = mean_rmse - reported_error,
                    ymax = mean_rmse + reported_error, alpha = bar_alpha),
                width = 0.012, linewidth = 0.5, orientation = "x") +
  geom_point(aes(alpha = line_alpha), size = 2.2) +
  scale_linewidth_identity() +
  scale_alpha_identity() +
  scale_color_manual(values = rmse_colors, breaks = rmse_methods) +
  scale_x_log10(
    breaks = sample_sizes,
    labels = c("100", "500", "1,000", "2,500", "5,000"),
    expand = expansion(mult = c(0.025, 0.025))
  ) +
  scale_y_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0.025, 0.04))) +
  labs(x = "Sample size", y = "Mean RMSE of causal dose-response",
       color = NULL) +
  theme_bw(base_size = 17) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(color = "#20242B"),
    plot.margin = margin(12, 18, 12, 12)
  )

ggsave(file.path(output_dir, "csdr_table3_rmse_full.pdf"), p_rmse,
       width = 10.5, height = 5.7, device = grDevices::cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "csdr_table3_rmse_full.png"), p_rmse,
       width = 10.5, height = 5.7, dpi = 300, bg = "white")
message("Saved Table 3 RMSE PDF and PNG plots to ", output_dir)

# Main-talk version: n >= 500 and no pCCA; retrain both axes on this subset.
rmse_main <- droplevels(subset(rmse_results, n >= 500 & method != "pCCA"))
rmse_main$n_plot <- rmse_main$n * 10^(
  (as.integer(rmse_main$method) - (nlevels(rmse_main$method) + 1) / 2) * 0.018
)
p_rmse_main <- p_rmse
p_rmse_main$data <- rmse_main
p_rmse_main <- p_rmse_main +
  scale_color_manual(values = rmse_colors, breaks = levels(rmse_main$method)) +
  scale_x_log10(
    breaks = sample_sizes[sample_sizes >= 500],
    labels = c("500", "1,000", "2,500", "5,000"),
    expand = expansion(mult = c(0.025, 0.025))
  )
ggsave(file.path(output_dir, "csdr_table3_rmse.pdf"), p_rmse_main,
       width = 10.5, height = 5.7, device = grDevices::cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "csdr_table3_rmse.png"), p_rmse_main,
       width = 10.5, height = 5.7, dpi = 300, bg = "white")
message("Saved main-talk RMSE plots (n >= 500, without pCCA)")

# SIS: Figure 1 (sparse, n = 500) and Figure S2 (nonsparse, n = 1000).
# The original figure script contains both datasets, but overwrites the sparse
# vectors with the nonsparse vectors. Read each literal vector assignment
# separately without running that script or overwriting its original PDFs.
sis_source <- file.path(output_dir, "../../R/Figure_SIS.R")
sis_expressions <- parse(sis_source)
sis_means <- list()
sis_sds <- list()
for (expr in sis_expressions) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-"))) {
    if (identical(expr[[2]], as.name("means_vec"))) {
      sis_means[[length(sis_means) + 1L]] <- eval(expr[[3]], envir = baseenv())
    }
    if (identical(expr[[2]], as.name("sds_vec"))) {
      sis_sds[[length(sis_sds) + 1L]] <- eval(expr[[3]], envir = baseenv())
    }
  }
}
stopifnot(length(sis_means) == 2L, length(sis_sds) == 2L)

make_sis_heatmap <- function(means, sds, source_methods, truth, title, filename) {
  stopifnot(length(means) == 10L * length(source_methods),
            length(sds) == length(means), all(means >= 0 & means <= 1),
            length(truth) == 10L, abs(sum(truth) - 2) < 1e-8)
  sis <- data.frame(
    method = rep(source_methods, each = 10),
    exposure = rep(seq_len(10), times = length(source_methods)),
    mean_sis = means, sd_sis = sds
  )
  sis <- rbind(data.frame(method = "Truth", exposure = seq_len(10),
                          mean_sis = truth, sd_sis = NA_real_), sis)
  row_order <- c("Truth", "Oracle", "CSDR", "DR", "PO", "RP", "PCA", "pCCA", "MAVE")
  sis$method <- factor(sis$method, levels = rev(row_order[row_order %in% sis$method]))
  sis$exposure <- factor(sis$exposure, levels = seq_len(10))
  heatmap <- ggplot(sis, aes(exposure, method, fill = mean_sis)) +
    geom_tile(color = "white", linewidth = 0.7) +
    geom_text(aes(label = sprintf("%.2f", mean_sis), color = mean_sis > 0.55),
              size = 4, show.legend = FALSE) +
    scale_color_manual(values = c("FALSE" = "#20242B", "TRUE" = "white")) +
    scale_fill_gradient(low = "#F0F8FF", high = "#00204D", limits = c(0, 1),
                        breaks = seq(0, 1, by = 0.25)) +
    scale_x_discrete(labels = parse(text = paste0("X[", seq_len(10), "]")),
                     expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    coord_fixed() +
    labs(title = title, x = NULL, y = NULL, fill = "Mean SIS") +
    theme_bw(base_size = 16) +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_blank(),
      axis.text = element_text(color = "#20242B"),
      legend.position = "right",
      plot.title = element_text(size = 17),
      plot.margin = margin(12, 18, 12, 12)
    )
  for (extension in c("pdf", "png")) {
    ggsave(file.path(output_dir, paste0(filename, ".", extension)), heatmap,
           width = 10.5, height = 6.7, dpi = 300, bg = "white",
           device = if (extension == "pdf") grDevices::cairo_pdf else "png")
  }
  # Preserve the plotted means and source SDs for inspection and later plots.
  write.csv(sis, file.path(output_dir, paste0(filename, "_data.csv")), row.names = FALSE)
}

make_sis_heatmap(
  sis_means[[1]], sis_sds[[1]],
  c("PCA", "pCCA", "MAVE", "Oracle", "CSDR", "DR", "PO", "RP"),
  truth = c(1, 1, rep(0, 8)),
  title = "Sparse causal directions: n = 500, working d = 2",
  filename = "csdr_sis_main_heatmap"
)
make_sis_heatmap(
  sis_means[[2]], sis_sds[[2]],
  c("PCA", "pCCA", "MAVE", "Oracle", "CSDR", "DR", "PO"),
  truth = c(rep(0.25, 4), 0, 0, rep(0.25, 4)),
  title = "Nonsparse causal directions: n = 1,000, working d = 2",
  filename = "csdr_sis_figure_s2_heatmap"
)
message("Saved main-figure and Figure S2 SIS heatmaps and source-value CSVs")
