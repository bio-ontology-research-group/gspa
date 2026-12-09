#!/bin/bash
#SBATCH --job-name=v96_b3_freeze
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:15:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_freeze_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_b3_freeze_%j.err

set -euo pipefail
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u \
    /scratch/project/k10018/gspa-v3/gspa-v9.6/scripts/v96_stageb_b3_freeze.py
