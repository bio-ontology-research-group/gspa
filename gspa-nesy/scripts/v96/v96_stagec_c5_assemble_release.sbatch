#!/bin/bash
#SBATCH --job-name=v96_c5_rel
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:20:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c5_rel_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c5_rel_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
MODE="${2:-build}"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"
if [ "$MODE" = "manifest" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v96_stagec_c5_assemble_release.py" --finalize-manifest
elif [ "$MODE" = "finalize_all" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v96_stagec_c5_assemble_release.py" --finalize-all "${SCRIPT_DIR}/GSPA_v96_RELEASE_NOTES.md"
elif [ "$MODE" = "notes" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v96_stagec_c5_assemble_release.py" --put-notes "${SCRIPT_DIR}/GSPA_v96_RELEASE_NOTES.md"
else
    "$PY_PA" -u "${SCRIPT_DIR}/v96_stagec_c5_assemble_release.py"
fi
