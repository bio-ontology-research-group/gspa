#!/bin/bash
#SBATCH --job-name=ctx_s6_04
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=01:30:00
#SBATCH --array=0-15
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s6_04_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s6_04_%A_%a.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_s6_04_swaps_and_accessory.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python "${SCRIPT_DIR}/ctx_s6_04_swaps_and_accessory.py" "${SLURM_ARRAY_TASK_ID}" 32
