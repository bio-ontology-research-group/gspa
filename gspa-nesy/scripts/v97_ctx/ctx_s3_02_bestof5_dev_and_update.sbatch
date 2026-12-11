#!/bin/bash
#SBATCH --job-name=ctx_s3_b5
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=00:25:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s3_b5_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s3_b5_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_s3_02_bestof5_dev_and_update.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/ctx_s3_02_bestof5_dev_and_update.py"
