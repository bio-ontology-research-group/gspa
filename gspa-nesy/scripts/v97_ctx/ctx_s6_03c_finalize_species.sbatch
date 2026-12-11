#!/bin/bash
#SBATCH --job-name=ctx_s6_3c
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=01:30:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s6_3c_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s6_3c_%j.err
set -euo pipefail

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"

SCRIPT_DIR="${1:?Usage: sbatch ctx_s6_03c_finalize_species.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python "${SCRIPT_DIR}/ctx_s6_03c_finalize_species.py"
