#!/bin/bash
#SBATCH --job-name=p3_thin
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=00:45:00
#SBATCH --array=0-4
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p3_thin_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p3_thin_%A_%a.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p3_01_thinning.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p3_01_parity_and_thinning.py" "${SLURM_ARRAY_TASK_ID}"
