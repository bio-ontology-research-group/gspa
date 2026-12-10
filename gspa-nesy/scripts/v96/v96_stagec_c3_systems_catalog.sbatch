#!/bin/bash
#SBATCH --job-name=v96_c3_sys
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=00:45:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c3_sys_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c3_sys_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"
"$PY_PA" -u "${SCRIPT_DIR}/v96_stagec_c3_systems_catalog.py"
