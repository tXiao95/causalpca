#!/usr/bin/env bash
# Run from the repository root to retrieve an existing Emory analysis.
set -euo pipefail
spec=${1:?Specify a bootstrap analysis directory from analysis_index.csv}
wait_option=${2:-}
if [[ $# -gt 2 || ( -n "$wait_option" && "$wait_option" != "--wait" ) ]]; then
  echo "Usage: bash code/ATL-AA/collect_ra_results.sh SPEC [--wait]" >&2
  exit 2
fi
index=results/ATL-AA/ra_bootstrap/analysis_index.csv
remote_dir=$(Rscript -e '
  args <- commandArgs(TRUE)
  index <- read.csv(args[1])
  path <- index$remote_output_directory[index$specification == args[2]]
  stopifnot(length(path) == 1L)
  cat(path)
' "$index" "$spec")
cluster=${ATLAA_SSH_HOST:-thsiao3@clogin01.sph.emory.edu}
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
files="observed_contrasts.csv observed_dose_response.csv original_projections.rds ra_contrast_intervals.csv ra_dose_response_intervals.csv ra_dose_response.pdf bootstrap_distribution.rds"
ready="test -s ra_dose_response.pdf && test -s bootstrap_distribution.rds"
if [[ "$wait_option" == "--wait" ]]; then
  ready="until $ready; do sleep 30; done"
fi
ssh -o ServerAliveInterval=30 "$cluster" "cd '$remote_dir' && { $ready; } && tar -cf - $files" |
  tar -xf - -C "$scratch"
Rscript code/ATL-AA/publish_ra_results.R "$spec" "$scratch"
