#!/bin/bash
#SBATCH --job-name=ctx_sh02b
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=00:45:00
#SBATCH --array=0-31
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_sh02b_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_sh02b_%A_%a.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_shared_02b_gene_context_reduce.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python "${SCRIPT_DIR}/ctx_shared_02b_gene_context_reduce.py" "${SLURM_ARRAY_TASK_ID}"
