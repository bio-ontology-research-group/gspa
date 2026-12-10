#!/bin/bash
#SBATCH --job-name=v96_c1_sp_run
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=01:00:00
#SBATCH --exclude=nid00022
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c1_sp_%x_%A_%a.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c1_sp_%x_%A_%a.err

set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"

SCRIPT_DIR="$1"
MODE="$2"
DIAMOND_MODE="${3:-default}"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"
DIAMOND_BIN="/project/k10018/sw/envs/diamond-2.1.11/bin/diamond"
SPROT_FAA="/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_c_c1_sprot/uniprot_sprot_2026_04_prok_label_free.faa.gz"

export OMP_NUM_THREADS=192
export OPENBLAS_NUM_THREADS=1

if [ "$MODE" = "prep_and_reps" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v96_c1_sprot_search.py" \
        --mode prep_and_reps \
        --diamond-bin "$DIAMOND_BIN" \
        --diamond-mode "$DIAMOND_MODE" \
        --threads 192 \
        --sprot-faa-gz "$SPROT_FAA"
elif [ "$MODE" = "shard" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v96_c1_sprot_search.py" \
        --mode shard \
        --shard-idx "${SLURM_ARRAY_TASK_ID}" \
        --diamond-bin "$DIAMOND_BIN" \
        --diamond-mode "$DIAMOND_MODE" \
        --threads 192 \
        --chunk-seqs 10000000
elif [ "$MODE" = "merge" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v96_c1_sprot_search.py" \
        --mode merge \
        --diamond-mode "$DIAMOND_MODE" \
        --threads 192 \
        --sprot-faa-gz "$SPROT_FAA"
elif [ "$MODE" = "verify_cap_eq" ]; then
    "$PY_PA" -u "${SCRIPT_DIR}/v96_c1_sprot_search.py" \
        --mode verify_cap_eq \
        --diamond-bin "$DIAMOND_BIN" \
        --diamond-mode "$DIAMOND_MODE" \
        --threads 192
else
    echo "Unknown MODE: $MODE" >&2
    exit 2
fi
