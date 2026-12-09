#!/bin/bash
#SBATCH --job-name=v96_b3_chop
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=01:00:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_chop_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_chop_%j.err

set -euo pipefail
module load singularity/4.3.2

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export TMPDIR="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b3_domain_chop/_tmp_job_${SLURM_JOB_ID}"
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT

/scratch/project/k10018/gspa-v3/gspa-v9.6/tools/merizo_venv/bin/python -u \
    /scratch/project/k10018/gspa-v3/gspa-v9.6/scripts/v96_stageb_b3_domain_chop.py "$@"
