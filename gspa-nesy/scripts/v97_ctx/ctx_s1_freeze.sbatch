#!/bin/bash
#SBATCH --job-name=ctx_s1_frz
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:25:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s1_frz_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s1_frz_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_s1_freeze.sbatch <script_dir> <freeze_commit> <verdict_summary>}"
FREEZE_COMMIT="${2:?Missing freeze_commit}"
VERDICT_SUMMARY="${3:?Missing verdict_summary}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/ctx_s1_freeze.py" --freeze-commit "${FREEZE_COMMIT}" --verdict-summary "${VERDICT_SUMMARY}"
