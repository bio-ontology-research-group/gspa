#!/bin/bash
#SBATCH --job-name=v96_c1_sp_frz
#SBATCH --account=k10018
#SBATCH --partition=dtn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c1_sp_frz_%j.out
#SBATCH --error=/scratch/project/k10018/gspa-v3/gspa-v9.6/logs/v96_c1_sp_frz_%j.err

set -euo pipefail
SCRIPT_DIR="$1"
GIT_COMMIT="$2"
CKPT_NAME="${3:-c_c1_sprot_hits}"
CKPT_VERDICT="${4:-GO}"
PY_PA="/project/k10018/sw/envs/eq-biodt-revision/bin/python"

"$PY_PA" -u "${SCRIPT_DIR}/v96_c1_sprot_search.py" \
    --mode freeze_and_clean \
    --sprot-faa-gz "/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_c_c1_sprot/uniprot_sprot_2026_04_prok_label_free.faa.gz" \
    --sprot-meta-json "/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_c_c1_sprot/uniprot_sprot_2026_04_prok_meta.json" \
    --git-commit "$GIT_COMMIT" \
    --checkpoint-name "$CKPT_NAME" \
    --checkpoint-verdict "$CKPT_VERDICT"
