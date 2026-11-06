#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=gspa-s1c-routes
#SBATCH --nodes=1
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
#SBATCH --output=/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1/slurm/%x-%j.log
# Route agreement with `--stage1-conflict-ranking-fix` ON (plan M6: R1 single vs 1-genome batch,
# R3 workflow keys vs CLI flags, across DIAMOND cells 0,1 and merged ec6 cell 0 when ec6 plan exists).
# Runs inside the same Singularity container as the cells.
set -euo pipefail
OUT_ROOT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1}
REPO_ROOT=${REPO_ROOT:-$OUT_ROOT/code}
FSROOT=${FSROOT:-/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47}
IMAGE=${IMAGE:-/project/k10018/sw/images/debian-trixie}
PY=${PYTHON:-/project/k10018/sw/envs/gspa-tools/bin/python3.12}
JAR=${JAR:-$OUT_ROOT/engine/gspa-3.1.0-dev.jar}
EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 required}
EC6_PLAN=${EC6_PLAN:-$OUT_ROOT/main/ec6/plan_ec6.json}
[ -f "$EC6_PLAN" ] || EC6_PLAN="$OUT_ROOT/ec6/plan_ec6.json"

echo "$EXPECT_JAR_SHA256  $JAR" | sha256sum -c -
module load singularity
mkdir -p "$OUT_ROOT/routes/tmp" "$OUT_ROOT/slurm"
ec6_args=()
[ -f "$EC6_PLAN" ] && ec6_args+=("$EC6_PLAN")
singularity exec --no-home --no-mount tmp \
  --bind /project/k10018/sw/envs/gspa-tools:/project/k10018/sw/envs/gspa-tools:ro \
  --bind /project/k10018/gspa-v3:/data/hohndor/gspa-v3:ro \
  --bind "$OUT_ROOT:$OUT_ROOT" \
  --bind "$REPO_ROOT:$REPO_ROOT:ro" \
  --bind "$(dirname "$JAR"):$(dirname "$JAR"):ro" \
  --bind /scratch/project/k10018/gspa-v3/out/price-contract-learned-v1:/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1:ro \
  --bind /scratch/project/k10018/gspa-v3/out/price-context-v1:/scratch/project/k10018/gspa-v3/out/price-context-v1:ro \
  --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro" \
  --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin \
  --env LC_ALL=C.UTF-8 \
  --env "TMPDIR=$OUT_ROOT/routes/tmp" \
  --env "PYTHONPATH=$REPO_ROOT/benchmark/v3" \
  "$IMAGE" "$PY" "$REPO_ROOT/benchmark/v3/stage1_conflict_ranking/routes_check.py" "$JAR" "$OUT_ROOT/routes" "${CELLS:-0,1}" "${ec6_args[@]}" > "$OUT_ROOT/routes/routes.log" 2>&1
tail -40 "$OUT_ROOT/routes/routes.log"
