# Which PFAS characterize the fitted ATL-AA CSDR direction?

The original fit selected one dimension. On the log2 concentration scale, each subspace importance score (SIS) is the squared length of the exposure axis projected onto the fitted direction. The four scores sum to one in each fit. A score describes the composition of the fitted index. Its units carry no information about grams of birthweight or about the direction of a chemical-specific effect.

| Exposure | Original SIS | Median SIS in analysis 3 | Central 95% of draws | Draws ranked first |
|---|---:|---:|---:|---:|
| PFOS | 0.602 | 0.232 | <0.001 to 0.983 | 640/2,000 |
| PFHxS | 0.310 | 0.260 | <0.001 to 0.917 | 678/2,000 |
| PFOA | 0.021 | 0.090 | <0.001 to 0.886 | 417/2,000 |
| PFNA | 0.067 | 0.044 | <0.001 to 0.833 | 265/2,000 |

PFOS and PFHxS together had a score of 0.912 in the original fit. Their combined score exceeded 0.5 in 68.25% of resamples and ranged widely (2.5th–97.5th percentile, 0.010 to nearly 1). Their fitted coefficients had opposite signs in 91.6% of resamples. Reversing the orientation of the entire fitted direction preserves this relationship. These summaries describe a recurring contrast between exposures, with substantial uncertainty in their relative weights.

Analysis 3 refitted the CSDR direction in every participant resample, holding dimension fixed. Analysis 4 used the same resamples and CSDR rank and gave nearly identical SIS summaries. Each specification is summarized separately. Analyses 1 and 2 held the direction fixed and supply only the original SIS. Ranking frequencies describe repeat fits and the marginal percentiles summarize each score separately.

[Distribution plots](csdr_sis_distributions.pdf) · [Full-precision summaries for analyses 3 and 4](csdr_sis_summary.csv) · [Individual draws](csdr_sis_draws.csv) · [PFOS–PFHxS summaries](pfos_pfhxs_pair.csv) · [Analysis script](../../../../code/ATL-AA/bootstrap_csdr_sis.R)

## Resampling and repeat-fit stability

In analysis 3, the sign-invariant angle between the refitted direction and the original direction had a median of 38.7° (25th–75th percentiles, 28.2°–52.4°). Applying both directions to the same 305 participants’ log2 PFAS values gave a median absolute Pearson correlation of 0.848 between index scores (25th–75th percentiles, 0.722–0.918). These are within-cohort comparisons.

For the same resample IDs across analyses 3 and 4, 99% of the paired fitted directions differed by less than 0.49°, and the largest SIS belonged to the same PFAS in 1,996 of 2,000 pairs. Two pairs (draws 574 and 743) differed by more than 20°. The source of these repeat-fit discrepancies has not been isolated. See the [repeat-fit contrast audit](../four_specification_comparison/repeat_fit_audit.csv).
