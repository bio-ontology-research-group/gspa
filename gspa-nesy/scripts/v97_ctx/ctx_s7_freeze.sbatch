#!/bin/bash
#SBATCH --job-name=ctx_s7_frz
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s7_frz_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.7-context/logs/ctx_s7_frz_%j.err
set -euo pipefail

SCRIPT_DIR="${1:?Usage: sbatch ctx_s7_freeze.sbatch <script_dir> <freeze_commit>}"
FREEZE_COMMIT="${2:?Missing freeze_commit}"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/ctx_s7_freeze.py" --script-dir "${SCRIPT_DIR}" --freeze-commit "${FREEZE_COMMIT}"
