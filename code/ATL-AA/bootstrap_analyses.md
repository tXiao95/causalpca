# ATL-AA RA bootstrap analyses

The four analyses use the same 305 participants, the same resampled participant IDs for a given draw number, and the same 17 joint PFAS percentiles (10 through 90 in steps of five). The official estimates use five-fold cross-fitted regression adjustment. The original-sample DR results are benchmarks.

| Specification | Directory and `ATLAA_SPEC` value | Dimensions for PCA / MAVE | Exposure directions in each draw | Benchmark | Array | Collector |
|---|---|---|---|---:|---:|---:|
| 1 | [conditional_on_beta](../../results/ATL-AA/ra_bootstrap/conditional_on_beta) | 3 / 3 | Held fixed | 49403473 | **49403474** | 49403475 |
| 2 | [rank1_fixed_beta](../../results/ATL-AA/ra_bootstrap/rank1_fixed_beta) | 1 / 1 | Held fixed | 49403999 | **49404000** | 49404001 |
| 3 | [selected_rank_refit_beta](../../results/ATL-AA/ra_bootstrap/selected_rank_refit_beta) | 3 / 3 | Re-estimated | 49404002 | **49404003** | 49404004 |
| 4 | [rank1_refit_beta](../../results/ATL-AA/ra_bootstrap/rank1_refit_beta) | 1 / 1 | Re-estimated | 49404005 | **49404006** | 49404007 |

Full X retains four exposures, and pCCA and CSDR each use one. All dimensions are set before resampling. One-dimensional MAVE uses its fitted rank-one solution. In specifications 3 and 4 the participants are resampled first, then the covariance adjustment for pCCA, PCA scaling and rotation, MAVE directions, and the CSDR outcome model, pseudo-outcomes and directions are all refitted. All four specifications refit the final RA model and recompute the concentration percentiles. Each method evaluates the same joint PFAS profile within each draw.

## Finding results

The [run index](../../results/ATL-AA/ra_bootstrap/analysis_index.csv) gives the exact local and remote paths and log pattern for each specification. Each specification directory has its own `run_info.csv`. The Emory staging directories retain the exact code submitted. Specification 1 used the original fixed-projection script. Specifications 2–4 use the generalized script with the indicated `ATLAA_SPEC` value.

| File within a specification directory | Contents |
|---|---|
| `ra_dose_response_by_z.pdf` and `ra_dose_response_by_z.csv` (analyses 1 and 2) | Original RA predictions on each native score axis. Other components are fixed at their medians. Point estimates are shared with the corresponding refitted-beta analyses. |
| `observed_contrasts.csv` and `observed_dose_response.csv` | Original-sample RA estimates and DR benchmarks |
| `ra_contrast_intervals.csv` | RA estimates, bootstrap SEs and percentile intervals for the two within-draw differences in grams |
| `ra_dose_response_intervals.csv` and `ra_dose_response.pdf` | RA curves and pointwise percentile intervals for mean birthweight |
| `bootstrap_distribution.rds` | All curves and contrasts keyed by draw ID, the original projection and run signature. Specifications 3 and 4 also store the refitted projection for every draw. |
| `fixed_projection_matrices.csv` or `original_projection_matrices.csv` | Original directions on the log2 exposure scale (standardized for PCA) |

## Continuing on another computer

The four Slurm submissions and their checkpoints belong to the Emory run directories in the index. They continue if the submitting laptop disconnects. The automatic download on the original computer is a local process. A fresh clone can collect the same results using the commands below. Reading and publishing collected results requires SSH access to Emory and local R packages `data.table` and `ggplot2`. The participant workbook is only needed to fit models again.

From the cloned repository root, check the arrays and collectors with:

```sh
ssh thsiao3@clogin01.sph.emory.edu 'squeue -u "$USER" -o "%.20i %.28j %.10T %R"'
```

Use the [collection script](collect_ra_results.sh) from the repository root. It reads the exact Emory source from `remote_output_directory` in the index, verifies all 2,000 draws and writes the results under the local `results/ATL-AA/ra_bootstrap/` folder. For example, this command waits for analysis 3 to finish and collects it.

```bash
bash code/ATL-AA/collect_ra_results.sh selected_rank_refit_beta --wait
```

Use the specification name from the table for each analysis. Omit `--wait` to collect an already finished analysis immediately. Set `ATLAA_SSH_HOST` if your other computer uses a different SSH login or host alias.

Once all four results are local, run `Rscript code/ATL-AA/compare_ra_bootstrap_specs.R` to verify the pairing across specifications and produce the comparison. Individual Slurm logs and worker checkpoints remain available in the indexed run directories.

## Reproducing a submission

Run [submit_bootstrap_ra.sh](submit_bootstrap_ra.sh) from the staged repository root on Emory. New submissions use job names with the specification number and record the job IDs under `logs/<specification>/submission_<array ID>.tsv`. The original runs listed above use the log patterns in the analysis index. The launcher submits the original-sample benchmark, a dependent 500-task array and a dependent collector. For example:

```bash
ATLAA_SPEC=rank1_refit_beta bash code/ATL-AA/submit_bootstrap_ra.sh
```

The [Slurm worker](bootstrap_ra.slurm) passes the specification explicitly to the geospatial R container. Array task (i) processes draw IDs (4i-3) through (4i) using [bootstrap_ra_dose_response.R](bootstrap_ra_dose_response.R). Each completed draw has an atomic checkpoint under `outputs/atl_aa_ra_bootstrap/<specification>/<signature>/`. The collector checks that IDs 1–2000 are present. Original matrices and PCA scaling parameters are in [original_projections.rds](../../results/ATL-AA/ra_bootstrap/original_projections.rds).

[Publish and verify a completed specification](publish_ra_results.R) · [Generate the native Z-score curves](plot_ra_z_curves.R) · [Compare all four specifications](compare_ra_bootstrap_specs.R)
