#!/bin/bash
#SBATCH --job-name=ctx_sh02a
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=01:00:00
#SBATCH --array=0-16
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_sh02a_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_sh02a_%A_%a.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_shared_02a_gene_context_map.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python "${SCRIPT_DIR}/ctx_shared_02a_gene_context_map.py" "${SLURM_ARRAY_TASK_ID}"
