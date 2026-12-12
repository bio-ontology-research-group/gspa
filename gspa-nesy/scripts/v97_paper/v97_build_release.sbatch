#!/bin/bash
#SBATCH --job-name=v97_w1_rel
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:45:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/v97_w1_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/v97_w1_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch v97_build_release.sbatch <script_dir> [extra_args...]}"
shift
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/v97_build_release.py" "$@"
