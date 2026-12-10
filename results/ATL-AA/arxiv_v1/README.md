# ATL-AA results accompanying arXiv:2606.14840v1

Section 6 and Appendix F analyze birthweight in 305 participants. The analysis script selects visit 1 PFAS measurements and full-term births, joins the cohort records, and log2-transforms PFOS, PFOA, PFNA, and PFHxS. [Preprint](https://arxiv.org/pdf/2606.14840v1) · [Cohort and exposure preparation](../../../code/ATL-AA/analysis.R#L20)

## Figures as printed and their generating code

| Paper figure and archived PDF | Computation in `code/ATL-AA/analysis.R` | Plot and export |
|---|---|---|
| [3 · CSDR dose-response by Z](figures/ers_causal_no_title_main_paper.pdf) | [Outcome regression](../../../code/ATL-AA/analysis.R#L229) → [RA pseudo-outcomes](../../../code/ATL-AA/analysis.R#L241) → [meanMAVE and dimension selection](../../../code/ATL-AA/analysis.R#L258) → [orthonormal beta](../../../code/ATL-AA/analysis.R#L267) → [score Z = Xβ](../../../code/ATL-AA/analysis.R#L276) → [70-point grid](../../../code/ATL-AA/analysis.R#L285) → [five-fold DR estimate and confidence limits](../../../code/ATL-AA/analysis.R#L299). | [Curve, ribbon and axis label](../../../code/ATL-AA/analysis.R#L312) · [PDF export](../../../code/ATL-AA/analysis.R#L336) |
| [S4 · Quantile g-computation](figures/qgcomp.pdf) | [Cubic joint dose-response across quartiles, 500 bootstrap samples](../../../code/ATL-AA/analysis.R#L123). | [Plot](../../../code/ATL-AA/analysis.R#L134) · [PDF export](../../../code/ATL-AA/analysis.R#L136) |
| [S5 · Univariate BKMR](figures/bkmr_univariate.pdf) | [BKMR fit](../../../code/ATL-AA/analysis.R#L146) → [univariate predictor-response summaries](../../../code/ATL-AA/analysis.R#L164), varying each PFAS with the others held at their medians. | [Plot](../../../code/ATL-AA/analysis.R#L166) · [PDF export](../../../code/ATL-AA/analysis.R#L177) |
| [S6 · Joint BKMR](figures/bkmr_diff.pdf) | The same BKMR fit → [mixture effect at each common quantile relative to the median](../../../code/ATL-AA/analysis.R#L184). | [Plot](../../../code/ATL-AA/analysis.R#L196) · [PDF export](../../../code/ATL-AA/analysis.R#L214) |

All four archived PDFs match the corresponding embedded preprint figures when rendered at 72 and 144 dpi. The archived PDFs also match the files in Git commit `327d159` byte for byte. That commit contains the analysis script alongside the figures. Its Figure 3 export uses the name `causal_ers_no_title.pdf`. The archived copy uses `ers_causal_no_title_main_paper.pdf`. The current script directs reruns to `results/ATL-AA/supporting_figures/`. [Analysis at the archive commit](https://github.com/tXiao95/causalpca/blob/327d159df176a7e51f68cb9c41fbad688bb8c4bb/code/ATL-AA/analysis.R) · [Archived files at that commit](https://github.com/tXiao95/causalpca/tree/327d159df176a7e51f68cb9c41fbad688bb8c4bb/results/jasa-initial-submission/ATL-AA)

## Numerical results and their sources

| Archived result | Source and interpretation |
|---|---|
| [Published coefficients, importance scores and PIPs](published_exposure_results.csv) | Transcribed at the precision printed in Figure 3, Section 6, and Appendix F.2. The [axis label](../../../code/ATL-AA/analysis.R#L330) supplies the displayed CSDR coefficients. The [SIS calculation](../../../code/ATL-AA/heatmap_SIS_values.R#L11) takes the diagonal of the [projection matrix](../../../R/misc.R#L2) for the [CSDR basis](../../../code/ATL-AA/analysis.R#L267) and the [association-MAVE basis](../../../code/ATL-AA/analysis.R#L353). The [BKMR PIP extraction](../../../code/ATL-AA/analysis.R#L160) gives the posterior inclusion probabilities. |
| [Figure 3 estimates and 95% limits by displayed Z](figure_3_curve_by_z_from_pdf.csv) | The model produced `final_ERS$results` on a 70-point grid. The original numerical table has not been located. This CSV recovers the **64 visible vertices** of the published line and ribbon using the [PDF extraction script](../../../code/ATL-AA/extract_figure_3_curve.py). Values are approximate, rounded to 0.0001 in Z and 0.1 g. The plot maps the line and ribbon to `-Z1` and the observed rug to `+Z1`. |
| [Full-precision original-sample refit CSV](original_sample_refit/csdr_beta.csv) and [R matrix](original_sample_refit/csdr_beta.rds) | The [export script](../../../code/ATL-AA/export_refitted_csdr_beta.R) takes the CSDR matrix from the [saved bootstrap-preparation fit](../ra_bootstrap/original_projections.rds). The CSV gives both the fitted and displayed signs. The RDS preserves the fitted matrix. This later fit supplies full precision for the bootstrap comparison. Figure 3 itself supplies only its printed coefficients. The [original-sample comparison code](../../../code/ATL-AA/percentile_contrasts.R#L32) shows the pseudo-outcome and basis estimation used in this approach. |

Appendix F.1 reports −26.3 g (95% CI −78.1 to 25.4) per simultaneous one-quartile increase. The negative weights were 57.6% PFOS, 35.4% PFNA, and 7.0% PFOA. PFHxS was the sole positive contributor. These results trace to the linear `qgcomp_fit`. Figure S4 uses the separate cubic `qgcomp_curve_fit`. [Linear model and summary](../../../code/ATL-AA/analysis.R#L110) · [Figure S4 fit](../../../code/ATL-AA/analysis.R#L123)

To reproduce the derived files in a scratch directory, run from the repository root with base R and Python 3.10+ with PyMuPDF installed.

```sh
mkdir -p /tmp/atl-aa-arxiv-v1
python3 code/ATL-AA/extract_figure_3_curve.py /tmp/atl-aa-arxiv-v1/figure_3_curve_by_z_from_pdf.csv
Rscript code/ATL-AA/export_refitted_csdr_beta.R /tmp/atl-aa-arxiv-v1
```

## Companion figures

- The [association-based MAVE curve](supporting_figures/ers_assocation_MAVE.pdf) traces to the [fit on observed birthweight](../../../code/ATL-AA/analysis.R#L348), [basis extraction](../../../code/ATL-AA/analysis.R#L353), [DR estimate](../../../code/ATL-AA/analysis.R#L378) and [plot export](../../../code/ATL-AA/analysis.R#L416). The script computes MAVE's own dimension estimate, then uses the CSDR-selected dimension for this comparison. Its export filename is `assocation_ers.pdf`.
- The [titled CSDR PDF](supporting_figures/ers_causal_title_main_paper.pdf) and [ERS PNG](supporting_figures/ERS.png) are archived companion assets. Their exact export commands could not be traced. The PDF first appears in commit `327d159` and the PNG in `4c4f607`. Both archived copies match those Git originals byte for byte. [Titled PDF in Git](https://github.com/tXiao95/causalpca/blob/327d159df176a7e51f68cb9c41fbad688bb8c4bb/results/jasa-initial-submission/ATL-AA/ers_causal_title_main_paper.pdf) · [PNG in Git](https://github.com/tXiao95/causalpca/blob/4c4f607993f7f8a761bff9c70548a474a61b5ed2/results/jasa-initial-submission/ATL-AA/ERS.png)

The subsequent five-method RA and DR comparisons have their own [ATL-AA results guide](../README.md).
