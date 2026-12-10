#!/usr/bin/env bash
# Run from the staged project root. Optionally pass a completed benchmark job ID.
set -euo pipefail
umask 077
worker=code/ATL-AA/bootstrap_ra.slurm
spec=${ATLAA_SPEC:-conditional_on_beta}
case "$spec" in
  conditional_on_beta) number=1 ;;
  rank1_fixed_beta) number=2 ;;
  selected_rank_refit_beta) number=3 ;;
  rank1_refit_beta) number=4 ;;
  *) echo "Unknown ATLAA_SPEC $spec" >&2; exit 2 ;;
esac
job_prefix=atl-ra-s$number
log_dir="$PWD/logs/$spec"
mkdir -p "$log_dir"
array_spec=1-500
if [[ -n ${ATLAA_TASKS_PER_ARRAY:-} ]]; then
  limit=$ATLAA_TASKS_PER_ARRAY
  if ! [[ $limit =~ ^[1-9][0-9]*$ ]] || (( limit > 500 )); then
    echo "ATLAA_TASKS_PER_ARRAY must be between 1 and 500" >&2
    exit 2
  fi
  array_spec+="%$limit"
fi
submit() {
  local result
  result=$(sbatch --parsable --chdir="$PWD" --output="$log_dir/%x_%A_%a.out" "$@")
  echo "${result%%;*}"
}
benchmark=${1:-}
if [[ -z $benchmark ]]; then
  deps=()
  if [[ -n ${ATLAA_AFTER_JOB:-} ]]; then
    [[ $ATLAA_AFTER_JOB =~ ^[0-9]+$ ]] || exit 2
    deps=(--dependency="afterok:$ATLAA_AFTER_JOB" --kill-on-invalid-dep=yes)
  fi
  benchmark=$(submit --job-name="$job_prefix-bench" "${deps[@]}" "$worker" benchmark "$spec")
elif ! [[ $benchmark =~ ^[0-9]+$ ]]; then
  echo "Expected a numeric benchmark job ID" >&2
  exit 2
fi
echo "Benchmark $benchmark"
array=$(submit --job-name="$job_prefix-draw" --array="$array_spec" --dependency="afterok:$benchmark" \
  --kill-on-invalid-dep=yes "$worker" chunk "$spec")
echo "500 tasks, four draws per task: $array"
collect=$(submit --job-name="$job_prefix-collect" --dependency="afterok:$array" \
  --kill-on-invalid-dep=yes "$worker" collect "$spec")
echo "Aggregation $collect"
record="$log_dir/submission_${array}.tsv"
printf 'specification\tbenchmark_job\tarray_job\tcollector_job\tworkdir\n' > "$record"
printf '%s\t%s\t%s\t%s\t%s\n' "$spec" "$benchmark" "$array" "$collect" "$PWD" >> "$record"
echo "Job IDs saved in $record"
