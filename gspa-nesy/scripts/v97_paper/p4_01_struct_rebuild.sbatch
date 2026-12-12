#!/bin/bash
#SBATCH --job-name=p4_struct
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=00:45:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p4_struct_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p4_struct_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p4_01_struct_rebuild.sbatch <script_dir>}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p4_01_struct_rebuild_zero_leak.py"
