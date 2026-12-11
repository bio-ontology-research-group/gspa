#!/bin/bash
#SBATCH --job-name=ctx_s6_gc
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=02:00:00
#SBATCH --array=0-31
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s6_gc_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s6_gc_%A_%a.err
set -euo pipefail

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"

SCRIPT_DIR="${1:?Usage: sbatch ctx_s6_02_pyrodigal.sbatch <script_dir>}"
/project/k10018/sw/envs/gspa-tools/bin/python3.12 "${SCRIPT_DIR}/ctx_s6_02_pyrodigal.py" "${SLURM_ARRAY_TASK_ID}" 32
