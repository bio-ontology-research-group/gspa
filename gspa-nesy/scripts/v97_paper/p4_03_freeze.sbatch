#!/bin/bash
#SBATCH --job-name=p4_frz
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:20:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p4_frz_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p4_frz_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p4_03_freeze.sbatch <script_dir> <git_sha> <verdict> [extra_args...]}"
GIT_SHA="${2:?Missing git_sha}"
VERDICT="${3:-paper-p4}"
shift 3 || true
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p4_03_freeze.py" --git-sha "${GIT_SHA}" --checkpoint-verdict "${VERDICT}" "$@"
