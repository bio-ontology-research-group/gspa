#!/bin/bash
#SBATCH --job-name=p3_frz
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p3_frz_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/logs/p3_frz_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch p3_03_freeze.sbatch <script_dir> <git_sha> <verdict>}"
GIT_SHA="${2:?Missing git_sha}"
VERDICT="${3:-paper-p3}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/p3_03_assemble_and_freeze.py" --freeze --git-sha "${GIT_SHA}" --checkpoint-verdict "${VERDICT}"
