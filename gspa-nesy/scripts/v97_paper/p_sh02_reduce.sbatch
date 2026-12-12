#!/bin/bash
#SBATCH --job-name=p_sh02r
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=00:45:00
#SBATCH --array=0-31
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p_sh02r_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p_sh02r_%A_%a.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p_sh02_reduce.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p_sh02_reduce_3arms.py" "${SLURM_ARRAY_TASK_ID}"
