# ATL-AA birthweight results for analysis 3

**Original selected dimensions. Refit beta in every draw.** These are the final results from 2,000 participant bootstrap resamples of the 305 complete-case, full-term participants.

All four PFAS move together between their respective marginal concentration percentiles. Each draw re-estimates the concentration percentiles and refits the five-fold regression-adjustment (RA) outcome model. The outcome is birthweight in grams.

| Exposure representation | Dimensions | 10th to 90th, g (95% CI) | 25th to 75th, g (95% CI) |
|---|---:|---:|---:|
| Full X | 4 | -26.7 (-163.8, 66.9) | -18.8 (-98.6, 29.6) |
| pCCA | 1 | -20.5 (-162.4, 79.2) | -17.0 (-93.8, 44.9) |
| PCA | 3 | -6.1 (-167.2, 59.1) | -7.4 (-80.0, 48.8) |
| MAVE | 3 | -35.0 (-199.1, 71.6) | -35.5 (-117.6, 35.0) |
| CSDR | 1 | -42.3 (-191.3, 83.3) | -38.7 (-108.7, 44.8) |

## Final estimates

- [Dose-response curves](ra_dose_response.pdf) and [curve values](ra_dose_response_intervals.csv) give the estimated mean birthweight at 17 profiles. Curve intervals are pointwise.
- [Contrast figure](ra_contrasts.pdf) and [contrast estimates](ra_contrast_intervals.csv) give the higher-minus-lower profile change. Each interval uses the 2.5th and 97.5th percentiles of the within-draw difference.
- [Paired comparisons with Full X](ra_contrasts_vs_full.csv) give differences in grams, their paired intervals, and interval-width ratios. The full-exposure estimate serves as an observational reference.
- [Original-sample DR benchmark and RA curves](observed_dose_response.csv) and [benchmark contrasts](observed_contrasts.csv) keep the DR estimates and their influence-based intervals separate from the official RA percentile intervals.

## Exposure transformations and draws

- [Original beta matrices](original_projection_matrices.csv), [PCA centering and scaling](pca_scaling.csv), and [concentration profiles](original_concentration_profiles.csv) define how the PFAS profiles map to the method-specific scores.
- [Full-precision original projections](original_projections.rds) and [bootstrap distributions](bootstrap_distribution.rds) are R objects. The latter stores draws for all 85 profile means and all ten contrasts.
- The distribution object also stores each draw’s beta matrices and PCA transformation. Dimensions were fixed before resampling.

## Provenance

Specification `selected_rank_refit_beta`. Benchmark job `49404002`, array `49404003`, collector `49404004`. Each of the 500 Slurm tasks runs four draws. The [run metadata](run_info.csv) records the cluster directory and log pattern.

[All specifications and job IDs](../analysis_index.csv) · [Analysis guide](../../../../code/ATL-AA/bootstrap_analyses.md)

[Compare the contrasts and dose-response curves with analyses 1 and 2](comparison_with_analyses_1_and_2.pdf)
