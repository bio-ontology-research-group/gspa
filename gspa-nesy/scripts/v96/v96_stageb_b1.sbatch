#!/bin/bash
#SBATCH --job-name=v96_b1_fold_ec4
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=00:15:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b1_fold_ec4_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b1_fold_ec4_%j.err

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export TMPDIR="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b1_fold_only_ec4/_tmp_env_${SLURM_JOB_ID}"
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT

/project/k10018/sw/envs/eq-biodt-revision/bin/python -u \
    /scratch/project/k10018/gspa-v3/gspa-v9.6/scripts/v96_stageb_b1_fold_only_ec4.py
