#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=gspa-operon-ec
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
#SBATCH --output=/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v1/slurm/%x-%j.log
#
# Operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v1/PLAN.md). Nothing runs on login nodes.
#
# MODE=stage   shuffled layouts for the 40 genomes (from the exact layout files the claim sets name) and the
#              label/claim reachability table (labels, layouts, claims only; no engine output).
# MODE=tasks   run the "genome claim_set arm" lines of TASKS on this node (memory-packed), retaining per task.
# MODE=reach   reachability table again with the arm-a gap records (gap subset for the gap-restricted arm).
# MODE=evaluate  SCOPE=development (CHOOSE) or SCOPE=heldout (CHOICE file).
set -euo pipefail
REPO_ROOT=${REPO_ROOT:?REPO_ROOT (code slice) must be passed explicitly}
OUT_ROOT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v1}
ROW5=${ROW5:-/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1}
CLAIM_SETS=${CLAIM_SETS:-$ROW5/registry/claim_sets.json}
REGISTRY=${REGISTRY:-$OUT_ROOT/registry/loci.json}
OBS=${OBS:-$OUT_ROOT/inputs/observations}
REFERENCE=${REFERENCE:-/data/hohndor/gspa-v3/price-production-v1/reference}
GSREF=${GSREF:-/data/hohndor/gspa-v3/gapsmith-reference-bacteria-v1/reference}
JAR=${JAR:-$OUT_ROOT/engine/gspa-3.1.0-dev-operon.jar}
EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:-}
PRICE_COHORT_DIR=${PRICE_COHORT_DIR:-/project/k10018/gspa-v3/live-inputs/price-context-v1/price-cohort}
PRICE_DIAMOND_DIR=${PRICE_DIAMOND_DIR:-/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/claims}
PYTHON=${PYTHON:-/project/k10018/sw/envs/gspa-tools/bin/python3.12}
FSROOT=${FSROOT:-/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47}
IMAGE=${IMAGE:-/project/k10018/sw/images/debian-trixie}
WORK_ROOT=${WORK_ROOT:-/scratch/project/k10018/gspa-v3/work}
MEM_BUDGET_G=${MEM_BUDGET_G:-340}
MODE=${MODE:-tasks}
JOB=${SLURM_JOB_ID:-local$$}
logical_data=/data/hohndor/gspa-v3
jobout=$OUT_ROOT/jobs/$JOB
work=$WORK_ROOT/operon-ec-$JOB
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS PYTHONPATH PYTHONHOME
module load singularity
launcher=$(readlink -f "$(command -v singularity)")
[ -f "$FSROOT/.complete" ] || { echo "shared package tree missing: $FSROOT" >&2; exit 2; }
mkdir -p "$jobout" "$work" "$OUT_ROOT/slurm"
date --iso-8601=seconds > "$jobout/started-at.txt"; hostname > "$jobout/hostname.txt"
cp "$0" "$jobout/executed.sbatch"
if [ "$MODE" = tasks ]; then
  [ -n "$EXPECT_JAR_SHA256" ] || { echo "EXPECT_JAR_SHA256 required" >&2; exit 2; }
  echo "$EXPECT_JAR_SHA256  $JAR" | sha256sum -c - > "$jobout/jar-check.log"
fi

prefix=("$launcher" exec --no-home --no-mount tmp
  --bind /project/k10018/sw/sqsh/gspa-tools.sqsh:/project/k10018/sw/envs/gspa-tools:image-src=/
  --bind "/project/k10018/gspa-v3:$logical_data:ro"
  --bind "/project/k10018/sw/sqsh/gapsmith-reference-bacteria-v1.sqsh:$logical_data/gapsmith-reference-bacteria-v1/reference:image-src=/"
  --bind "$OUT_ROOT:$OUT_ROOT" --bind "$work:$work"
  --bind "$ROW5:$ROW5:ro"
  --bind "$PRICE_COHORT_DIR:$PRICE_COHORT_DIR:ro"
  --bind "$(dirname "$PRICE_DIAMOND_DIR"):$(dirname "$PRICE_DIAMOND_DIR"):ro"
  --bind "$REPO_ROOT:$REPO_ROOT:ro"
  --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro"
  --bind "$FSROOT/home/leechuck:/home/leechuck:ro"
  --bind /usr/bin/time:/usr/bin/time:ro
  --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin
  --env LC_ALL=C.UTF-8 --env PYTHONDONTWRITEBYTECODE=1
  --env OPENBLAS_NUM_THREADS=1 --env OMP_NUM_THREADS=1 --env MKL_NUM_THREADS=1
  --env "PYTHONPATH=$REPO_ROOT/benchmark/v3" --env "TMPDIR=$work")
PY=("${prefix[@]}" "$IMAGE" "$PYTHON")
CODE=$REPO_ROOT/benchmark/v3/operon_ec_prior

layout_args() { "${PY[@]}" "$CODE/design.py" args --claim-sets "$CLAIM_SETS" --what layouts; }
claim_args() { "${PY[@]}" "$CODE/design.py" args --claim-sets "$CLAIM_SETS" --what claims; }

case "$MODE" in
stage)
  "${PY[@]}" "$CODE/design.py" observations --claim-sets "$CLAIM_SETS" --models "$ROW5/inputs-models" --out "$OBS" | tee "$jobout/observations.log"
  # shellcheck disable=SC2046
  "${PY[@]}" "$CODE/design.py" shuffle --layout $(layout_args) --out "$OUT_ROOT/inputs/shuffled-layouts" | tee "$jobout/shuffle.log"
  shuf=$(for f in "$OUT_ROOT"/inputs/shuffled-layouts/*.layout.tsv; do b=$(basename "$f" .layout.tsv); printf '%s=%s ' "$b" "$f"; done)
  # shellcheck disable=SC2046,SC2086
  "${PY[@]}" "$CODE/design.py" reach --registry "$REGISTRY" --modules "$REFERENCE/kegg_modules.tsv" \
     --layout $(layout_args) --shuffled $shuf --claims $(claim_args) --out "$OUT_ROOT/design/reach_claims.tsv" | tee "$jobout/reach.log"
  ;;
reach)
  shuf=$(for f in "$OUT_ROOT"/inputs/shuffled-layouts/*.layout.tsv; do b=$(basename "$f" .layout.tsv); printf '%s=%s ' "$b" "$f"; done)
  gaps=$(for f in "$OUT_ROOT"/cells/*/diamond/a.gaps.jsonl; do g=$(basename "$(dirname "$(dirname "$f")")"); printf '%s=%s ' "$g" "$f"; done)
  # shellcheck disable=SC2046,SC2086
  "${PY[@]}" "$CODE/design.py" reach --registry "$REGISTRY" --modules "$REFERENCE/kegg_modules.tsv" \
     --layout $(layout_args) --shuffled $shuf --claims $(claim_args) --gaps $gaps --out "$OUT_ROOT/design/reach_claims_gaps.tsv" | tee "$jobout/reach.log"
  lik=$(for f in "$OUT_ROOT"/baseline/*/*/*.integrated.tsv; do cs=$(basename "$(dirname "$f")"); g=$(basename "$(dirname "$(dirname "$f")")"); printf '%s:%s=%s ' "$cs" "$g" "$f"; done)
  # shellcheck disable=SC2046,SC2086
  "${PY[@]}" "$CODE/design.py" reach --registry "$REGISTRY" --modules "$REFERENCE/kegg_modules.tsv" \
     --layout $(layout_args) --claims $lik --gaps $gaps --out "$OUT_ROOT/design/reach_likelihood_gaps.tsv" | tee -a "$jobout/reach.log"
  ;;
tasks)
  TASKS=${TASKS:?}
  cp "$TASKS" "$jobout/tasks.tsv"
  "${PY[@]}" "$CODE/run_cell.py" --tasks "$TASKS" --registry "$REGISTRY" --claim-sets "$CLAIM_SETS" \
     --observations "$OBS" --shuffled-dir "$OUT_ROOT/inputs/shuffled-layouts" --jar "$JAR" --reference "$REFERENCE" \
     --reaction-graph "$GSREF/seed_reactions.tsv" --reaction-aliases "$GSREF/seed_Enzyme_Class_Reactions_Aliases_unique.tsv" \
     --out "$OUT_ROOT/cells" --baseline-dir "$OUT_ROOT/baseline" --work "$work/tasks" --mem-budget-g "$MEM_BUDGET_G" \
     > "$jobout/tasks.log" 2>&1 || rc=$?
  tail -1 "$jobout/tasks.log"
  ;;
evaluate)
  SCOPE=${SCOPE:?}
  if [ "$SCOPE" = development ]; then
    "${PY[@]}" "$CODE/evaluate.py" --cells "$OUT_ROOT/cells" --registry "$REGISTRY" --scope development --choose --out "$OUT_ROOT/evaluation-development"
  else
    "${PY[@]}" "$CODE/evaluate.py" --cells "$OUT_ROOT/cells" --registry "$REGISTRY" --scope heldout \
      --choice "$OUT_ROOT/evaluation-development/parameter_choice.json" --b-arm "${B_ARM:-keep}" --out "$OUT_ROOT/evaluation-heldout"
  fi
  ;;
esac
date --iso-8601=seconds > "$jobout/finished-at.txt"
rm -rf "$work"
exit "${rc:-0}"
