#!/bin/bash
#SBATCH --job-name=p_sh02f
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=00:30:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p_sh02f_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p_sh02f_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p_sh02_finalize.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p_sh02_finalize_3arms.py"
