#!/bin/bash
#SBATCH --job-name=p3_p2full
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=01:00:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p3_p2full_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p3_p2full_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p3_02_pass2_full.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p3_02_pass2_full_and_cal.py"
