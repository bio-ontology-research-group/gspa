#!/bin/bash
#SBATCH --job-name=v961_rel
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:20:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v961_rel_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v961_rel_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
MODE="${2:-build}"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"

if [ "$MODE" = "finalize" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v961_build_release.py" --finalize-notes "${SCRIPT_DIR}/GSPA_v961_RELEASE_NOTES.md"
else
    "$PY_PA" -u "${SCRIPT_DIR}/v961_build_release.py"
fi
