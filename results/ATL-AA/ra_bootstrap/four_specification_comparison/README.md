# Four-specification comparison

All four analyses use the same 2,000 participant resamples. Full X provides the four-exposure reference. Only PCA and MAVE change dimension across rank specifications. Specifications 3 and 4 re-estimate the exposure directions within each resample at fixed rank.

- [Contrast plot](all_contrasts.pdf) and [all estimates](all_contrasts.csv) give original RA estimates, percentile intervals, paired differences from Full X, and width ratios.
- [Dose-response plot](all_dose_response.pdf) and [curve values in grams](all_dose_response_intervals.csv) give the 17 common joint PFAS profiles for every method and specification.
- [Rank-one minus selected rank](rank1_minus_selected.csv) gives paired differences in estimated effect when PCA or MAVE changes rank, and the change in interval width.
- [CSDR fixed-beta draw differences](csdr_fixed_beta_draw_differences.csv) lists the 18 resamples that differ across analyses 1 and 2. Both percentile interval endpoints agree for both contrasts.
- [Repeat-fit audit](repeat_fit_audit.csv) and [draw-level differences](repeat_fit_draw_differences.csv) quantify discrepancies between independently run fits with the same nominal specification. Refitted CSDR differed in 299 resamples between analyses 3 and 4; its 95% contrast endpoints differed by at most 0.27 g.
- [Interval widths](interval_widths.csv) compares precision and the contribution from re-estimating beta at each rank.

Comparisons at equal rank can show whether the choice of direction matters for precision and the estimated contrast. Agreement with Full X is descriptive. This cohort does not supply a known true causal effect.

[Specification index and Slurm job IDs](../analysis_index.csv)
