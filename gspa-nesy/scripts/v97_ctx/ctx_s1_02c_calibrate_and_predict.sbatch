#!/bin/bash
#SBATCH --job-name=ctx_s1_2c
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=01:30:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s1_2c_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s1_2c_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_s1_02c_calibrate_and_predict.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python "${SCRIPT_DIR}/ctx_s1_02c_calibrate_and_predict.py"
