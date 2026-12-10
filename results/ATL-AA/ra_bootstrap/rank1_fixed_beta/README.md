# ATL-AA birthweight results for analysis 2

**One direction for each reduction. Fixed original beta.** These are the final results from 2,000 participant bootstrap resamples of the 305 complete-case, full-term participants.

All four PFAS move together between their respective marginal concentration percentiles. Each draw re-estimates the concentration percentiles and refits the five-fold regression-adjustment (RA) outcome model. The outcome is birthweight in grams.

| Exposure representation | Dimensions | 10th to 90th, g (95% CI) | 25th to 75th, g (95% CI) |
|---|---:|---:|---:|
| Full X | 4 | -26.7 (-163.8, 66.9) | -18.8 (-98.6, 29.6) |
| pCCA | 1 | -20.5 (-61.9, 30.7) | -17.0 (-69.6, 9.9) |
| PCA | 1 | -59.5 (-196.9, 14.5) | -15.0 (-78.9, 38.1) |
| MAVE | 1 | -96.6 (-164.8, -5.8) | -39.7 (-99.3, 8.1) |
| CSDR | 1 | -42.3 (-122.5, -1.1) | -38.7 (-74.2, 5.7) |

## Final estimates

- [Dose-response curves](ra_dose_response.pdf) and [curve values](ra_dose_response_intervals.csv) give the estimated mean birthweight at 17 profiles. Curve intervals are pointwise.
- [Dose-response by fitted score Z](ra_dose_response_by_z.pdf) and [score-grid values](ra_dose_response_by_z.csv) show original RA point estimates. Each score varies over its central 80% with the other components held at their medians.
- [Contrast figure](ra_contrasts.pdf) and [contrast estimates](ra_contrast_intervals.csv) give the higher-minus-lower profile change. Each interval uses the 2.5th and 97.5th percentiles of the within-draw difference.
- [Paired comparisons with Full X](ra_contrasts_vs_full.csv) give differences in grams, their paired intervals, and interval-width ratios. The full-exposure estimate serves as an observational reference.
- [Original-sample DR benchmark and RA curves](observed_dose_response.csv) and [benchmark contrasts](observed_contrasts.csv) keep the DR estimates and their influence-based intervals separate from the official RA percentile intervals.

## Exposure transformations and draws

- [Original beta matrices](fixed_projection_matrices.csv), [PCA centering and scaling](pca_scaling.csv), and [concentration profiles](original_concentration_profiles.csv) define how the PFAS profiles map to the method-specific scores.
- [Full-precision original projections](original_projections.rds) and [bootstrap distributions](bootstrap_distribution.rds) are R objects. The latter stores draws for all 85 profile means and all ten contrasts.
- These intervals condition on the original fitted directions, their dimensions, and the original PCA centering and scaling.

## Provenance

Specification `rank1_fixed_beta`. Benchmark job `49403999`, array `49404000`, collector `49404001`. Each of the 500 Slurm tasks runs four draws. The [run metadata](run_info.csv) records the cluster directory and log pattern.

[All specifications and job IDs](../analysis_index.csv) · [Analysis guide](../../../../code/ATL-AA/bootstrap_analyses.md)
