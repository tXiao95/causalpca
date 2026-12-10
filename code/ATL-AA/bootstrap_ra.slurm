#!/usr/bin/env bash
#SBATCH --job-name=atl-ra
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --partition=chang,day-long-cpu,short-cpu

set -eo pipefail
module load singularity
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 R_RANGER_NUM_THREADS=1
mode=${1:?expected benchmark, chunk, or collect}
export ATLAA_SPEC=${2:-${ATLAA_SPEC:-conditional_on_beta}}
export SINGULARITYENV_ATLAA_SPEC="$ATLAA_SPEC"
case "$mode" in
  benchmark) args=(benchmark) ;;
  chunk) args=(chunk "${SLURM_ARRAY_TASK_ID:?expected Slurm task ID}") ;;
  collect) args=(collect 2000) ;;
  *) echo "Unknown bootstrap mode $mode" >&2; exit 2 ;;
esac
image=${ATLAA_IMAGE:-"$HOME/singularity-images/geospatial_4.4.1.sif"}
srun singularity exec --bind /projects:/projects --bind /scratch:/scratch "$image" \
  Rscript code/ATL-AA/bootstrap_ra_dose_response.R "${args[@]}"
