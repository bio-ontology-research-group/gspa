#!/bin/bash
#SBATCH --job-name=w5_resolve
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=02:00:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5_resolve_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/logs/w5_resolve_%j.err
set -euo pipefail
export OMP_NUM_THREADS=32
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u /scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/code/w5_resolve.py
