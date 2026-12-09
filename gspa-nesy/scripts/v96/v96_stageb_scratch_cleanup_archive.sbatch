#!/bin/bash
#SBATCH --job-name=v96_cleanup
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:30:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_cleanup_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_cleanup_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/v96_stageb_scratch_cleanup_archive.py"
