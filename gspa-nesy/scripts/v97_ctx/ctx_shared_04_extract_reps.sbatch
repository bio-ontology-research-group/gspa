#!/bin/bash
#SBATCH --job-name=ctx_sh04
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=01:00:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_sh04_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_sh04_%j.err
set -euo pipefail

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"

SCRIPT_DIR="${1:?Usage: sbatch ctx_shared_04_extract_reps.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python "${SCRIPT_DIR}/ctx_shared_04_extract_reps.py"
