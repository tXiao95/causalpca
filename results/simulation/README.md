# Simulation results for the CSDR paper

The main simulation in Section 5 uses a sparse two-dimensional exposure subspace with exposure–confounder interaction. Start with [the main run](main_paper_final_results_nnet/interaction/) for Tables 1–3 and Figure 2. Figure 1 is saved one directory above the run. The crosswalk below uses the numbering in [arXiv:2606.14840v1](https://arxiv.org/html/2606.14840v1#S5).

## Main paper

| Paper item | Saved output | How to read it |
|---|---|---|
| Table 1 · Subspace estimation error | [Table bundle](main_paper_final_results_nnet/interaction/simulation_gt_tables.rds) | Use `frob_dhat`. The five PCA entries come from `frob_d0`; the PCA row of `frob_dhat` is empty. |
| Table 2 · Dimension selection | [Table bundle](main_paper_final_results_nnet/interaction/simulation_gt_tables.rds) | Use `dhat` for sample sizes 500 and 5,000. Combine all columns for dimensions 5 and above into the last column. |
| Figure 1 · Subspace importance at *n* = 500 | [heatmap_n500.pdf](main_paper_final_results_nnet/heatmap_n500.pdf) | Mean and SD of the exposure-specific scores at working dimension two. |
| Table 3 · Exposure-response RMSE | [Table bundle](main_paper_final_results_nnet/interaction/simulation_gt_tables.rds) | Use `ers_int_rmse`, including `Full_X`. The bundle gives three decimals and the paper gives two. |
| Figure 2 · Pointwise coverage | [Paper figure](main_paper_final_results_nnet/interaction/plot_pw_coverage_main_paper.pdf) · [Pointwise values](main_paper_final_results_nnet/interaction/ers_table.csv) | The paper shows selected methods at *n* = 500 and 5,000. The adjacent `plot_pw_coverage.pdf` shows the larger grid. |

All 152 displayed table cells agree with the main run at the reported precision, allowing for rounding of the archived three-decimal values in Table 3. Both saved figure PDFs rendered identically to the corresponding embedded figures in the preprint when compared at the same size.

To inspect a table from the repository root in R:

```r
tables <- readRDS("results/simulation/main_paper_final_results_nnet/interaction/simulation_gt_tables.rds")
tables$ers_int_rmse[["_data"]]
```

## Supplement and additional runs

| Setting | Where to look | Paper connection |
|---|---|---|
| MAVE versus estimating equations | [Main interaction bundle](main_paper_final_results_nnet/interaction/simulation_gt_tables.rds), `comp_dhat` | Appendix E.1, Table S3 |
| Additive confounding | [Neural-network additive run](main_paper_final_results_nnet/additive/) | Appendix E.2, Tables S4–S5 |
| Super Learner for the final exposure-response estimator | [SL interaction run](main_paper_final_results_SL_xgboost/interaction/) | Appendix E.3, Table S6 and [Figure S1](main_paper_final_results_SL_xgboost/interaction/plot_pw_coverage_main_paper.pdf). Table S6 also includes the Full X reference from the main neural-network run. |
| Nonsparse subspace | [Nonsparse interaction run](main_paper_final_results_nonsparse_nnet_128x64x32/interaction/) | Appendix E.4, Tables S7–S9, [Figure S2](main_paper_final_results_nonsparse_nnet_128x64x32/heatmap_n1000_nonsparse.pdf), and [Figure S3](main_paper_final_results_nonsparse_nnet_128x64x32/interaction/plot_pw_coverage_main_paper.pdf) |

The PDFs for Figures S1–S3 also matched the embedded preprint figures. The supplementary table entries above identify their run and setting; the cell-by-cell audit covered the three main tables. The two `weak_dim/` runs and the Super Learner `additive/` run are additional archived configurations without a verified numbered exhibit in this version.

## Reproduction scope

This directory contains compiled tables, plots, and available pointwise summaries. The [simulation fitting script](../../code/simulation/fit_simulation.R) generates replicate outputs, and the [compilation script](../../code/simulation/compile_results.R) aggregates them. The compiler expects raw shards under `outputs/simulation/jasa-initial-submission/<run>/<experiment>/`; these are absent from this local checkout. The checks above used the saved results. The separate [ATL-AA results](../ATL-AA/ra_bootstrap/README.md) describe the cohort bootstrap analyses.
