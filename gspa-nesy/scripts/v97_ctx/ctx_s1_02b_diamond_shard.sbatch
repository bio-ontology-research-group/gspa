#!/bin/bash
#SBATCH --job-name=ctx_s1_2b
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=03:00:00
#SBATCH --array=0-15
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s1_2b_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s1_2b_%A_%a.err
set -euo pipefail

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"

SCRIPT_DIR="${1:?Usage: sbatch ctx_s1_02b_diamond_shard.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python "${SCRIPT_DIR}/ctx_s1_02b_diamond_shard.py" "${SLURM_ARRAY_TASK_ID}"
