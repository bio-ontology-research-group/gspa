#!/bin/bash
#SBATCH --job-name=v96_c1_mv
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:10:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c1_mv_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c1_mv_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/v96_stagec_c1_extract_member_seqs.py" --mode move_to_project
