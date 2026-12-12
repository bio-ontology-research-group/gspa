#!/bin/bash
#SBATCH --job-name=p_mod_aud
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:10:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p_mod_aud_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p_mod_aud_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p_audit_missing_kegg_modules.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p_audit_missing_kegg_modules.py"
