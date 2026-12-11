#!/bin/bash
#SBATCH --job-name=ctx_s4_rec
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:15:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s4_rec_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s4_rec_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_s4_03_recount_and_decoy_doc.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/ctx_s4_03_recount_and_decoy_doc.py"
