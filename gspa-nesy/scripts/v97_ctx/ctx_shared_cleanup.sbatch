#!/bin/bash
#SBATCH --job-name=ctx_cleanup
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_cleanup_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_cleanup_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_shared_cleanup.sbatch <script_dir> [extra args...]}"
shift
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/ctx_shared_cleanup.py" "$@"
