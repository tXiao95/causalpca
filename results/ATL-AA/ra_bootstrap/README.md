# ATL-AA birthweight bootstrap results

The [analysis index](analysis_index.csv) maps each specification to its benchmark, Slurm array, collector, and cluster directory. Each specification has 2,000 participant resamples, two birthweight contrasts, and 17 joint PFAS profiles. The official estimates use regression adjustment (RA). Each specification also has an original-sample doubly robust (DR) benchmark.

| Analysis | Exposure dimensions | Uncertainty included | Array | Results directory |
|---|---|---|---:|---|
| 1 | Original selected dimensions | Final RA fit, directions held fixed | 49403474 | [Analysis 1](conditional_on_beta) |
| 2 | One direction per reduction | Final RA fit, directions held fixed | 49404000 | [Analysis 2](rank1_fixed_beta) |
| 3 | Original selected dimensions | Directions and final RA fit | 49404003 | [Analysis 3](selected_rank_refit_beta) |
| 4 | One direction per reduction | Directions and final RA fit | 49404006 | [Analysis 4](rank1_refit_beta) |

Open the `README.md` in a completed analysis directory for its final estimates, figures, projection matrices, PCA scaling, target PFAS concentrations, and draw-level distributions.

The original-sample native-score plots are available for [selected dimensions](conditional_on_beta/ra_dose_response_by_z.pdf) and [rank one](rank1_fixed_beta/ra_dose_response_by_z.pdf). They show RA point estimates along each fitted score.

Full X includes all four exposures throughout. pCCA and CSDR each use one dimension throughout. PCA and MAVE use three dimensions in analyses 1 and 3, and one in analyses 2 and 4. In every bootstrap draw, each chemical is set to its own resampled marginal concentration percentile, and both endpoints of each contrast are evaluated on the same participants.

[Scripts and submission guide](../../../code/ATL-AA/bootstrap_analyses.md)

[CSDR subspace importance scores across bootstrap draws](csdr_sis/README.md)

[Comparison of all four specifications](four_specification_comparison/README.md)
