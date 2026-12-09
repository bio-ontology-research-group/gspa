#!/bin/bash
#SBATCH --job-name=v96_s16_insp
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:05:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_s16_insp_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_s16_insp_%j.err
set -euo pipefail
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "$1/v96_b4e2_s16_inspect.py"
