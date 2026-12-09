#!/bin/bash
#SBATCH --job-name=v96_4e2_freeze
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:20:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_4e2_freeze_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_4e2_freeze_%j.err

[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
set -euo pipefail

SCRIPT_DIR="$1"
EXPECTED_SHA="$2"
EXPECTED_ROWS="$3"
FROZEN_META="$4"
/project/k10018/sw/envs/eq-biodt-revision/bin/python -u "${SCRIPT_DIR}/v96_stageb_b4e2_freeze.py" \
  --expected-sha256 "${EXPECTED_SHA}" \
  --expected-rows "${EXPECTED_ROWS}" \
  --frozen-meta-json "${FROZEN_META}"
