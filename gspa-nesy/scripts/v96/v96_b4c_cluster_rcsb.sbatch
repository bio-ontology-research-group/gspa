#!/bin/bash
#SBATCH --job-name=v96_b4c_clu
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=00:15:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_clu_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b4c_clu_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
module load singularity/4.3.2
export WORK_TMP="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b4c_multidom/_tmp_clu_${SLURM_JOB_ID}"
mkdir -p "$WORK_TMP"
trap 'rm -rf "$WORK_TMP"' EXIT

/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/v96_b4c_cluster_rcsb.py"
