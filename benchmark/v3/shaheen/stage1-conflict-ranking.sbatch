#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=gspa-s1c
#SBATCH --nodes=1
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
#SBATCH --output=/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1/slurm/%x-%j.log
#
# Full-pipeline regression of Stage 1 multi-predictor EC conflict ranking fix
# (`--stage1-conflict-ranking-fix`, off vs on, with rel M1 check against 47d1172c;
# plan benchmark/v3/results/stage1-conflict-ranking-v1/PLAN.md).
# REPO_ROOT must be passed explicitly (Slurm spools this script). Nothing runs on login nodes.
#
# MODE=protein-ids  build pooled ground-truth protein_ids.json (including fb_new, experimental negatives,
#                   and public.json locus proteins).
# MODE=ec6-plan     deterministically merge 6-predictor Price claims (clean+dpz+enzbert+graphec+mapred+topec,
#                   min_raw >= 0.05) and write ec6/plan.json.
# MODE=cells        run Price cells in CELLS (indices) with SOURCE=context|contract|ec6 and arms rel off on
#                   (or ARMS='off on' for controlled timing runs), packed by memory class
#                   (context: index <= 65 small, <= 100 medium, else large; contract: small; ec6: medium).
# MODE=cohort       (1) build 18-genome observations from row5 inputs-models; (2) derive explicit <g>.gaps.jsonl
#                   per genome with candidate JAR (--enable-priors none); (3) run 18-genome cohort batches
#                   for claim sets homology and diamond across arms rel (BASE_JAR), off (JAR), on (JAR + workflow key);
#                   (4) run stage1_conflict_ranking/cohort.py compare.
# MODE=evaluate     run stage1_conflict_ranking/evaluate.py across completed Price cells, cohort, timing, routes,
#                   and 423-locus acting-agent benchmark.
set -euo pipefail
if [ -n "${SLURM_JOB_ID:-}" ] && [ -z "${REPO_ROOT:-}" ]; then
  echo "REPO_ROOT must be passed explicitly inside Slurm" >&2; exit 2
fi
REPO_ROOT=${REPO_ROOT:?}
[ -f "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/run_cell.py" ] || { echo "REPO_ROOT has no code slice: $REPO_ROOT" >&2; exit 2; }

OUT_ROOT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1}
CTX_ROOT=${CTX_ROOT:-/scratch/project/k10018/gspa-v3/out/price-context-v1}
CONTRACT_ROOT=${CONTRACT_ROOT:-/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1}
ROW5_ROOT=${ROW5_ROOT:-/scratch/project/k10018/gspa-v3/out/row5-masked-context-v1}
ROUTES_COHORT_DIR=${ROUTES_COHORT_DIR:-/scratch/project/k10018/gspa-v3/out/routes-closure-v1/cohort18}
OPERON_CELLS_DIR=${OPERON_CELLS_DIR:-/scratch/project/k10018/gspa-v3/out/operon-regression-v1/main/cells}

SOURCE=${SOURCE:-context}
CONTEXT_PLAN=${CONTEXT_PLAN:-/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json}
CONTRACT_PLAN=${CONTRACT_PLAN:-$CONTRACT_ROOT/plan/plan.json}
EC6_PLAN=${EC6_PLAN:-$OUT_ROOT/ec6/plan_ec6.json}
EC6_OUT_DIR=${EC6_OUT_DIR:-$(dirname "$EC6_PLAN")}
PARTS_DIR=${PARTS_DIR:-/data/hohndor/gspa-v3/price-full-matrix-v2/parts}
LAYOUT=${LAYOUT:-}
REFERENCE=${REFERENCE:-/data/hohndor/gspa-v3/price-production-v1/reference}

JAR=${JAR:-$OUT_ROOT/engine/gspa-3.1.0-dev.jar}
EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 required}
BASE_JAR=${BASE_JAR:-$OUT_ROOT/engine/gspa-3.1.0-base.jar}
EXPECT_BASE_JAR_SHA256=${EXPECT_BASE_JAR_SHA256:?EXPECT_BASE_JAR_SHA256 required}

MODEL=${MODEL:-/scratch/project/k10018/gspa-v3/out/routes-learned-v1/model_logistic.json}
MODEL_GBDT=${MODEL_GBDT:-$CONTRACT_ROOT/models/model_gbdt.json}
GSREF=${GSREF:-/data/hohndor/gspa-v3/gapsmith-reference-bacteria-v1/reference}
PATHWAY_GROUPS=${PATHWAY_GROUPS:-/data/hohndor/gspa-v3/cohort-context-modes-v2-inputs/pathway-groups.tsv}
COHORT_DIR=${COHORT_DIR:-$CTX_ROOT/price-cohort}
INPUTS=${INPUTS:-$CTX_ROOT/inputs}

MANIFEST=${MANIFEST:-$REPO_ROOT/benchmark/manifests/suite6_price149_manifest.tsv}
PRICE_SWISSPROT=${PRICE_SWISSPROT:-$REPO_ROOT/benchmark/v3/offgrowth/data/swissprot_experimental_ecs_price22.tsv}
COHORT_LABELS=${COHORT_LABELS:-/data/hohndor/gspa-v3/training-cohort/labels/labels.tsv}
OPERON_REGISTRY=${OPERON_REGISTRY:-$REPO_ROOT/benchmark/v3/results/operon-ec-prior-v1/registry/loci.json}
ACTING_PUBLIC_JSON=${ACTING_PUBLIC_JSON:-$OUT_ROOT/acting-agent-v1/public.json}
ACTING_TRUTH_JSON=${ACTING_TRUTH_JSON:-$OUT_ROOT/acting-agent-v1/truth.json}
PROTEIN_IDS=${PROTEIN_IDS:-$OUT_ROOT/protein_ids.json}

COHORT_MODELS_DIR=${COHORT_MODELS_DIR:-$ROW5_ROOT/inputs-models}
COHORT_BATCH_MANIFEST=${COHORT_BATCH_MANIFEST:-/data/hohndor/gspa-v3/training-cohort/batch_manifest.tsv}
COHORT_LAYOUT_DIR=${COHORT_LAYOUT_DIR:-/data/hohndor/gspa-v3/training-cohort/layout}
COHORT_REASONER_CACHE=${COHORT_REASONER_CACHE:-/data/hohndor/gspa-v3/training-cohort/reasoner-cache}
COHORT_HOMOLOGY_CLAIMS_DIR=${COHORT_HOMOLOGY_CLAIMS_DIR:-/data/hohndor/gspa-v3/training-cohort/baseline/claims/homology}
COHORT_DIAMOND_CLAIMS_DIR=${COHORT_DIAMOND_CLAIMS_DIR:-$ROW5_ROOT/claims-diamond-cohort}
COHORT_BASE_CONFIG=${COHORT_BASE_CONFIG:-$ROUTES_COHORT_DIR/direct.json}
COHORT_HEAP=${COHORT_HEAP:-128g}
COHORT_THREADS=${COHORT_THREADS:-16}
GAP_DERIVE_HEAP=${GAP_DERIVE_HEAP:-24g}

PYTHON=${PYTHON:-/project/k10018/sw/envs/gspa-tools/bin/python3.12}
PYLIB=${PYLIB:-/data/hohndor/gspa-v3/price-production-v1/venv/lib/python3.12/site-packages}
FSROOT=${FSROOT:-/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47}
IMAGE=${IMAGE:-/project/k10018/sw/images/debian-trixie}
WORK_ROOT=${WORK_ROOT:-/scratch/project/k10018/gspa-v3/work}
MEM_BUDGET_G=${MEM_BUDGET_G:-340}
HEAP_SMALL=${HEAP_SMALL:-24g} HEAP_MEDIUM=${HEAP_MEDIUM:-96g} HEAP_LARGE=${HEAP_LARGE:-168g}
ALLOC_SMALL_G=${ALLOC_SMALL_G:-36} ALLOC_MEDIUM_G=${ALLOC_MEDIUM_G:-112} ALLOC_LARGE_G=${ALLOC_LARGE_G:-192}
TIMEOUT_SMALL=${TIMEOUT_SMALL:-7200} TIMEOUT_MEDIUM=${TIMEOUT_MEDIUM:-14400} TIMEOUT_LARGE=${TIMEOUT_LARGE:-36000}
ARMS=${ARMS:-rel off on}
RESUME=${RESUME:-0}
MODE=${MODE:-cells}
JOB=${SLURM_JOB_ID:-local$$}
logical_data=/data/hohndor/gspa-v3
jobout=$OUT_ROOT/jobs/$JOB
work=$WORK_ROOT/stage1-conflict-ranking-$JOB
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS PYTHONPATH PYTHONHOME
module load singularity
launcher=$(readlink -f "$(command -v singularity)")
[ -f "$FSROOT/.complete" ] || { echo "shared package tree missing: $FSROOT" >&2; exit 2; }
mkdir -p "$jobout" "$work/tmp" "$OUT_ROOT/slurm"
date --iso-8601=seconds > "$jobout/started-at.txt"; hostname > "$jobout/hostname.txt"
cp "$0" "$jobout/executed.sbatch"
echo "$EXPECT_JAR_SHA256  $JAR" | sha256sum -c - > "$jobout/jar-check.log"
echo "$EXPECT_BASE_JAR_SHA256  $BASE_JAR" | sha256sum -c - >> "$jobout/jar-check.log"

# Options (binds, env) before the image; every path the engine reads must be bound.
prefix=("$launcher" exec --no-home --no-mount tmp
  --bind /project/k10018/sw/envs/gspa-tools:/project/k10018/sw/envs/gspa-tools:ro
  --bind "/project/k10018/gspa-v3:$logical_data:ro"
  --bind "$OUT_ROOT:$OUT_ROOT" --bind "$work:$work"
  --bind "$CTX_ROOT:$CTX_ROOT:ro"
  --bind "$CONTRACT_ROOT:$CONTRACT_ROOT:ro"
  --bind "$(dirname "$CONTEXT_PLAN"):$(dirname "$CONTEXT_PLAN"):ro"
  --bind "$(dirname "$JAR"):$(dirname "$JAR"):ro"
  --bind "$(dirname "$MODEL"):$(dirname "$MODEL"):ro"
  --bind "$REPO_ROOT:$REPO_ROOT:ro"
  --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro"
  --bind "$FSROOT/home/leechuck:/home/leechuck:ro"
  --bind /usr/bin/time:/usr/bin/time:ro)
for extra_ro in "$(dirname "$BASE_JAR")" "$ROW5_ROOT" "$ROUTES_COHORT_DIR" "$OPERON_CELLS_DIR" "$(dirname "$ACTING_PUBLIC_JSON")" "$(dirname "$(dirname "$CONTEXT_PLAN")")"; do
  [ -d "$extra_ro" ] && prefix+=(--bind "$extra_ro:$extra_ro:ro")
done
for extra_rw in "$EC6_OUT_DIR"; do
  mkdir -p "$extra_rw"
  prefix+=(--bind "$extra_rw:$extra_rw")
done
prefix+=(
  --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin
  --env LC_ALL=C.UTF-8 --env PYTHONDONTWRITEBYTECODE=1
  --env OPENBLAS_NUM_THREADS=1 --env OMP_NUM_THREADS=1 --env MKL_NUM_THREADS=1
  --env "BASE_JAR=$BASE_JAR"
  --env "PYTHONPATH=$REPO_ROOT/benchmark/v3:$PYLIB")
printf '%s\n' "${prefix[@]}" > "$jobout/container-prefix.txt"

ensure_protein_ids() {
  if [ ! -s "$PROTEIN_IDS" ]; then
    local pid_layout
    pid_layout=$("${prefix[@]}" "$IMAGE" "$PYTHON" -c 'import json,sys; print(json.load(open(sys.argv[1]))["layout"])' "$CONTEXT_PLAN")
    local pub_flags=()
    if [ -s "$ACTING_PUBLIC_JSON" ]; then
      pub_flags+=(--public-json "$ACTING_PUBLIC_JSON" --layout "$pid_layout")
    fi
    "${prefix[@]}" --env "TMPDIR=$work/tmp" "$IMAGE" "$PYTHON" \
      "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/evaluate.py" --write-protein-ids \
      --price148-manifest "$MANIFEST" \
      --price-swissprot "$PRICE_SWISSPROT" \
      --cohort-labels "$COHORT_LABELS" \
      --operon-registry "$OPERON_REGISTRY" \
      "${pub_flags[@]}" \
      --out "$jobout/protein_ids.json" > "$jobout/protein-ids.log" 2>&1
    mv -f "$jobout/protein_ids.json" "$PROTEIN_IDS"
  fi
}

if [ "$MODE" = "protein-ids" ]; then
  ensure_protein_ids
  rm -rf "$work"; date --iso-8601=seconds > "$jobout/finished-at.txt"; exit 0
fi

if [ "$MODE" = "ec6-plan" ]; then
  mkdir -p "$EC6_OUT_DIR"
  ec6_layout=$("${prefix[@]}" "$IMAGE" "$PYTHON" -c 'import json,sys; print(json.load(open(sys.argv[1]))["layout"])' "$CONTEXT_PLAN")
  "${prefix[@]}" --env "TMPDIR=$work/tmp" "$IMAGE" "$PYTHON" \
    "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/run_cell.py" build-ec6-plan \
    --parts-root "$PARTS_DIR" \
    --layout "$ec6_layout" \
    --out "$EC6_OUT_DIR" \
    --min-raw 0.05 > "$jobout/ec6-plan.log" 2>&1
  tail -n 30 "$jobout/ec6-plan.log"
  rm -rf "$work"; date --iso-8601=seconds > "$jobout/finished-at.txt"; exit 0
fi

if [ "$MODE" = "evaluate" ]; then
  EVAL_CELLS_DIR=${EVAL_CELLS_DIR:-$OUT_ROOT/main/cells}
  [ -d "$EVAL_CELLS_DIR" ] || EVAL_CELLS_DIR="$OUT_ROOT/cells"
  EVAL_COHORT_DIR=${EVAL_COHORT_DIR:-$OUT_ROOT/main/cohort}
  [ -d "$EVAL_COHORT_DIR" ] || EVAL_COHORT_DIR="$OUT_ROOT/cohort"
  EVAL_TIMING_DIR=${EVAL_TIMING_DIR:-$OUT_ROOT/timing/cells}
  EVAL_ROUTES_FILE=${EVAL_ROUTES_FILE:-$OUT_ROOT/routes/routes.json}
  EVAL_OUT_DIR=${EVAL_OUT_DIR:-$OUT_ROOT/evaluation}
  mkdir -p "$EVAL_OUT_DIR"
  eval_extra=()
  if [ -s "$ACTING_PUBLIC_JSON" ] && [ -s "$ACTING_TRUTH_JSON" ]; then
    eval_extra+=(--acting-public-json "$ACTING_PUBLIC_JSON" --acting-truth-json "$ACTING_TRUTH_JSON")
  fi
  if [ -d "$OPERON_CELLS_DIR" ]; then
    eval_extra+=(--operon-regression-cells "$OPERON_CELLS_DIR")
  fi
  "${prefix[@]}" --env "TMPDIR=$work/tmp" "$IMAGE" "$PYTHON" \
    "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/evaluate.py" \
    --cells "$EVAL_CELLS_DIR" \
    --cohort "$EVAL_COHORT_DIR" \
    --timing "$EVAL_TIMING_DIR" \
    --routes "$EVAL_ROUTES_FILE" \
    --price148-manifest "$MANIFEST" \
    --price-swissprot "$PRICE_SWISSPROT" \
    --cohort-labels "$COHORT_LABELS" \
    --operon-registry "$OPERON_REGISTRY" \
    "${eval_extra[@]}" \
    --out "$EVAL_OUT_DIR" > "$jobout/evaluate.log" 2>&1
  tail -n 30 "$jobout/evaluate.log"
  rm -rf "$work"; date --iso-8601=seconds > "$jobout/finished-at.txt"; exit 0
fi

if [ "$MODE" = "cohort" ]; then
  ensure_protein_ids
  mkdir -p "$OUT_ROOT/cohort/observations" "$OUT_ROOT/cohort/gaps" "$OUT_ROOT/cohort/config"

  # Rewrite /project/k10018/gspa-v3 -> /data/hohndor/gspa-v3 for inside-container execution
  "${prefix[@]}" "$IMAGE" "$PYTHON" -c '
import pathlib, re, sys
for s, d in [(sys.argv[1], sys.argv[2]), (sys.argv[3], sys.argv[4])]:
    txt = re.sub(r"(?<![A-Za-z0-9_/])/project/k10018/gspa-v3", "/data/hohndor/gspa-v3", pathlib.Path(s).read_text(encoding="utf-8"))
    pathlib.Path(d).write_text(txt, encoding="utf-8")
' "$COHORT_BASE_CONFIG" "$OUT_ROOT/cohort/config/direct.container.json" \
  "$COHORT_BATCH_MANIFEST" "$OUT_ROOT/cohort/config/batch_manifest.container.tsv"

  cohort_genomes=$("${prefix[@]}" "$IMAGE" "$PYTHON" -c '
import csv, sys
with open(sys.argv[1], encoding="utf-8") as fh:
    print(" ".join(r["genome_id"].strip() for r in csv.DictReader(fh, delimiter="\t") if r.get("genome_id")))
' "$OUT_ROOT/cohort/config/batch_manifest.container.tsv")

  # (1) Observations for the 18 cohort genomes
  # shellcheck disable=SC2086
  "${prefix[@]}" --env "TMPDIR=$work/tmp" "$IMAGE" "$PYTHON" \
    "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/cohort.py" observations \
    --models-dir "$COHORT_MODELS_DIR" \
    --genomes $cohort_genomes \
    --out "$OUT_ROOT/cohort/observations" > "$jobout/cohort-observations.log" 2>&1

  # (2) Gap-manifest and per-genome single-genome batch gap-derivation run of candidate JAR
  "${prefix[@]}" --env "TMPDIR=$work/tmp" "$IMAGE" "$PYTHON" \
    "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/cohort.py" gap-manifest \
    --observations "$OUT_ROOT/cohort/observations" \
    --claims-dir "$COHORT_HOMOLOGY_CLAIMS_DIR" \
    --claims-pattern '{g}.claims.jsonl' \
    --layout-dir "$COHORT_LAYOUT_DIR" \
    --cohort-manifest "$OUT_ROOT/cohort/config/batch_manifest.container.tsv" \
    --out "$OUT_ROOT/cohort/gap_manifest.tsv" > "$jobout/cohort-gap-manifest.log" 2>&1

  while IFS=$'\t' read -r g obs claims layout taxon; do
    [ "$g" = "genome" ] && continue
    [ -n "$g" ] || continue
    gd_dir="$work/gap-derive/$g"
    mkdir -p "$gd_dir/tmp"
    printf 'genome_id\tclaims_path\tout_path\ttaxon\tessential_profile\toperons_path\tgaps_path\tmax_iter\tenforce_stage2\tenforce_mode\tenable_priors\tgenome_layout_path\torthogroups_path\tcluster_consensus_path\tfba_medium\tfba_gram\n' > "$gd_dir/manifest.tsv"
    printf '%s\t%s\t%s\t%s\tbacteria\t-\t-\t-\t-\t-\t-\t%s\t-\t-\t-\t-\n' \
      "$g" "$claims" "$gd_dir/$g.integrated.tsv" "$taxon" "$layout" >> "$gd_dir/manifest.tsv"
    "${prefix[@]}" --env "TMPDIR=$gd_dir/tmp" "$IMAGE" \
      /usr/bin/time -v -o "$jobout/gap-derive-$g.resources.txt" \
      java -Xmx"$GAP_DERIVE_HEAP" "-Djava.io.tmpdir=$gd_dir/tmp" -jar "$JAR" integrate \
      --batch-manifest "$gd_dir/manifest.tsv" --batch-threads 1 \
      --go-owl "$REFERENCE/go.owl" --ec2go "$REFERENCE/ec2go.txt" \
      --pathways "$REFERENCE/kegg_pathways.tsv" --modules "$REFERENCE/kegg_modules.tsv" \
      --reasoner-cache "$COHORT_REASONER_CACHE" \
      --pathway-observations "$obs" --enable-priors none \
      --reaction-graph "$GSREF/seed_reactions.tsv" \
      --reaction-ec-aliases "$GSREF/seed_Enzyme_Class_Reactions_Aliases_unique.tsv" \
      --batch-stats-out "$gd_dir/batch_stats.tsv" > "$jobout/gap-derive-$g.log" 2>&1
    cp "$gd_dir/$g.integrated.tsv.gaps.jsonl" "$OUT_ROOT/cohort/gaps/$g.gaps.jsonl"
    rm -rf "$gd_dir"
  done < "$OUT_ROOT/cohort/gap_manifest.tsv"

  # (3) & (4) Batch runs for claim sets homology and diamond across arms rel, off, on, then compare
  for cs in homology diamond; do
    if [ "$cs" = "homology" ]; then
      cdir="$COHORT_HOMOLOGY_CLAIMS_DIR"
    else
      cdir="$COHORT_DIAMOND_CLAIMS_DIR"
    fi
    for arm in rel off on; do
      arm_dir="$OUT_ROOT/cohort/$cs/$arm"
      arm_work="$work/cohort-${cs}-${arm}"
      mkdir -p "$arm_dir/out" "$arm_work/tmp"
      arm_jar="$JAR"
      [ "$arm" = "rel" ] && arm_jar="$BASE_JAR"

      "${prefix[@]}" --env "TMPDIR=$arm_work/tmp" "$IMAGE" "$PYTHON" \
        "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/cohort.py" batch-inputs \
        --base-config "$OUT_ROOT/cohort/config/direct.container.json" \
        --cohort-manifest "$OUT_ROOT/cohort/config/batch_manifest.container.tsv" \
        --claims-dir "$cdir" \
        --claims-pattern '{g}.claims.jsonl' \
        --gaps-dir "$OUT_ROOT/cohort/gaps" \
        --layout-dir "$COHORT_LAYOUT_DIR" \
        --arm "$arm" \
        --out "$arm_dir" > "$jobout/cohort-${cs}-${arm}-inputs.log" 2>&1

      "${prefix[@]}" --env "TMPDIR=$arm_work/tmp" "$IMAGE" \
        /usr/bin/time -v -o "$arm_dir/resources.txt" \
        java -Xmx"${COHORT_HEAP:-128g}" "-Djava.io.tmpdir=$arm_work/tmp" -jar "$arm_jar" integrate \
        --workflow-config "$arm_dir/workflow.json" \
        --batch-manifest "$arm_dir/manifest.tsv" \
        --batch-threads "${COHORT_THREADS:-16}" \
        --batch-stats-out "$arm_dir/out/batch_stats.tsv" \
        > "$arm_dir/engine.log" 2>&1
      rm -rf "$arm_work"
    done

    # shellcheck disable=SC2086
    "${prefix[@]}" --env "TMPDIR=$work/tmp" "$IMAGE" "$PYTHON" \
      "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/cohort.py" compare \
      --rel "$OUT_ROOT/cohort/$cs/rel" \
      --off "$OUT_ROOT/cohort/$cs/off" \
      --on "$OUT_ROOT/cohort/$cs/on" \
      --genomes $cohort_genomes \
      --protein-ids "$PROTEIN_IDS" \
      --out "$OUT_ROOT/cohort/$cs" > "$jobout/cohort-${cs}-compare.log" 2>&1

    if [ "${KEEP_COHORT_TABLES:-0}" != "1" ]; then
      rm -f "$OUT_ROOT/cohort/$cs"/{rel,off,on}/out/*.integrated.tsv
    fi
  done

  rm -rf "$work"; date --iso-8601=seconds > "$jobout/finished-at.txt"; exit 0
fi

# MODE=cells (SOURCE=context|contract|ec6)
if [ "$SOURCE" = "contract" ]; then
  PLAN_FILE="$CONTRACT_PLAN"
  REL_RECEIPT_ROOT="$CONTRACT_ROOT/cells"
elif [ "$SOURCE" = "ec6" ]; then
  PLAN_FILE="$EC6_PLAN"
  REL_RECEIPT_ROOT="$CTX_ROOT/cells"
else
  PLAN_FILE="$CONTEXT_PLAN"
  REL_RECEIPT_ROOT="$CTX_ROOT/cells"
fi

if [ -z "$LAYOUT" ]; then
  LAYOUT=$("${prefix[@]}" "$IMAGE" "$PYTHON" -c 'import json,sys; print(json.load(open(sys.argv[1]))["layout"])' "$PLAN_FILE")
fi
echo "source=$SOURCE layout=$LAYOUT" >> "$jobout/started-at.txt"
ensure_protein_ids

: "${CELLS:?cell indices required}"
read -r -a cells <<< "${CELLS//[,+]/ }"
class_of() {
  if [ "$SOURCE" = "contract" ]; then
    echo SMALL
  elif [ "$SOURCE" = "ec6" ]; then
    echo MEDIUM
  elif [ "$1" -le 65 ]; then
    echo SMALL
  elif [ "$1" -le 100 ]; then
    echo MEDIUM
  else
    echo LARGE
  fi
}

total=0
for i in "${cells[@]}"; do c=$(class_of "$i"); a=ALLOC_${c}_G; total=$((total + ${!a})); done
echo "job $JOB on $(hostname): source=$SOURCE cells=[${cells[*]}] alloc=${total}G budget=${MEM_BUDGET_G}G"
mkdir -p "$OUT_ROOT/cells"

run_cell() {
  local i=$1 c heap timeout cw log rc=0 extra_flags=()
  c=$(class_of "$i"); heap=HEAP_$c; timeout=TIMEOUT_$c; heap=${!heap}; timeout=${!timeout}
  cw=$work/cell-$SOURCE-$i; log=$jobout/cell-$SOURCE-$i; mkdir -p "$cw/tmp" "$log"
  # shellcheck disable=SC2206
  [ -n "$ARMS" ] && extra_flags+=(--arms $ARMS)
  [ "$RESUME" = "1" ] && extra_flags+=(--resume)
  date --iso-8601=seconds > "$log/started-at.txt"
  "${prefix[@]}" --env "TMPDIR=$cw/tmp" "$IMAGE" "$PYTHON" \
    "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/run_cell.py" \
    --source "$SOURCE" --plan "$PLAN_FILE" --index "$i" \
    --layout "$LAYOUT" --reference "$REFERENCE" --jar "$JAR" --base-jar "$BASE_JAR" \
    --inputs "$INPUTS" --orthogroups "$COHORT_DIR/cohort_orthogroups.tsv" --pathway-groups "$PATHWAY_GROUPS" \
    --reaction-graph "$GSREF/seed_reactions.tsv" --reaction-aliases "$GSREF/seed_Enzyme_Class_Reactions_Aliases_unique.tsv" \
    --model "$MODEL" --model-gbdt "$MODEL_GBDT" --layout-metadata "$COHORT_DIR/layout_metadata.json" --manifest "$MANIFEST" \
    --release-receipt "$REL_RECEIPT_ROOT/$i/receipt.json" --protein-ids "$PROTEIN_IDS" \
    --heap "$heap" --timeout "$timeout" --scratch "$cw/tmp" \
    --out "$OUT_ROOT/cells" "${extra_flags[@]}" > "$log/cell.log" 2>&1 || rc=$?
  printf '%s\n' "$rc" > "$log/exit-code.txt"; date --iso-8601=seconds > "$log/finished-at.txt"
  [ "$rc" -ne 0 ] || rm -rf "$cw"
  return 0
}

POLL=${POLL:-15}
declare -A running=(); used=0
reap() { local p; for p in "${!running[@]}"; do if ! kill -0 "$p" 2>/dev/null; then wait "$p" || true; used=$((used - running[$p])); unset "running[$p]"; fi; done; }
for i in "${cells[@]}"; do
  c=$(class_of "$i"); a=ALLOC_${c}_G; need=${!a}
  while [ "${#running[@]}" -gt 0 ] && [ $((used + need)) -gt "$MEM_BUDGET_G" ]; do sleep "$POLL"; reap; done
  run_cell "$i" & running[$!]=$need; used=$((used + need))
  echo "$(date --iso-8601=seconds) started $SOURCE cell $i (${need}G, in use ${used}G)"
done
while [ "${#running[@]}" -gt 0 ]; do sleep "$POLL"; reap; done
fails=0
for i in "${cells[@]}"; do s=$(cat "$jobout/cell-$SOURCE-$i/exit-code.txt" 2>/dev/null || echo missing); echo "$SOURCE cell $i: exit $s"; [ "$s" = 0 ] || fails=$((fails + 1)); done
date --iso-8601=seconds > "$jobout/finished-at.txt"; printf '%s\n' "$fails" > "$jobout/failures.txt"
[ "$fails" -eq 0 ] && rm -rf "$work"
echo "done, failures=$fails"; [ "$fails" -eq 0 ]
