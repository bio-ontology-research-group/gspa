#!/bin/bash
#SBATCH --job-name=p0_dict
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:15:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p0_dict_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p0_dict_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p0_data_dict_probe.sbatch <script_dir>}"
mkdir -p /scratch/project/k10018/gspa-v3/gspa-v9.7-paper/w0_data_dict
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p0_data_dict_probe.py"
