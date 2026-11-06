#!/bin/bash
# Generate and print (default) or submit (--submit) the Shaheen III SLURM jobs for gapfix-regression.
#
# Usage:
#   gapfix-regression-submit.sh [--context-jobs N] [--contract-jobs N] [--context-plan PATH] [--contract-plan PATH] [--submit]
#
# Rules:
#   - Context cells (132 cells) packed into N jobs (default 24) balanced by claim count (largest first).
#   - Contract cells (22 cells) packed into 2 jobs balanced by claim count (largest first).
#   - Cohort in 1 job (MODE=cohort).
#   - Precheck G0 in 1 job (MODE=g0).
#   - Always passes --exclude=nid00022,nid00497,nid01033 and explicit REPO_ROOT.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
REPO_ROOT=${REPO_ROOT:-$(cd "$here/../../.." && pwd)}
OUT_ROOT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/gapfix-regression-v1}
CONTEXT_PLAN=${CONTEXT_PLAN:-/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json}
CONTRACT_PLAN=${CONTRACT_PLAN:-/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/plan/plan.json}
PYTHON_BIN=${PYTHON_BIN:-$(command -v python3)}
CONTEXT_JOBS=${CONTEXT_JOBS:-24}
CONTRACT_JOBS=${CONTRACT_JOBS:-2}
SUBMIT=0
CELL_TIME=${CELL_TIME:-12:00:00}
CONTRACT_TIME=${CONTRACT_TIME:-06:00:00}
COHORT_TIME=${COHORT_TIME:-06:00:00}
G0_TIME=${G0_TIME:-02:00:00}

while [ "$#" -gt 0 ]; do
  case "$1" in
    --context-jobs|--max-nodes|-n) CONTEXT_JOBS=$2; shift 2 ;;
    --contract-jobs) CONTRACT_JOBS=$2; shift 2 ;;
    --context-plan) CONTEXT_PLAN=$2; shift 2 ;;
    --contract-plan) CONTRACT_PLAN=$2; shift 2 ;;
    --submit) SUBMIT=1; shift ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

total_planned_jobs=$(( CONTEXT_JOBS + CONTRACT_JOBS + 2 ))
if [ "$total_planned_jobs" -gt 400 ]; then
  echo "ERROR: total planned jobs ($total_planned_jobs) exceeds the 400-job queue limit" >&2
  exit 2
fi

common_flags="--account=k10018 --partition=workq --nodes=1 --exclude=nid00022,nid00497,nid01033 --no-requeue"
pass_vars=(
  REPO_ROOT OUT_ROOT CTX_ROOT CONTRACT_ROOT ROW5_ROOT ROUTES_COHORT_DIR
  CONTEXT_PLAN CONTRACT_PLAN LAYOUT REFERENCE JAR EXPECT_JAR_SHA256
  JAR_REL EXPECT_JAR_REL_SHA256 MODEL MODEL_GBDT GSREF PATHWAY_GROUPS
  COHORT_DIR INPUTS MANIFEST PRICE_SWISSPROT COHORT_LABELS PROTEIN_IDS
  COHORT_MODELS_DIR COHORT_BATCH_MANIFEST COHORT_LAYOUT_DIR COHORT_REASONER_CACHE
  COHORT_HOMOLOGY_CLAIMS_DIR COHORT_DIAMOND_CLAIMS_DIR COHORT_BASE_CONFIG
  COHORT_HEAP COHORT_THREADS GAP_DERIVE_HEAP G0_CELLS G0_PLAN
  PYTHON PYLIB FSROOT IMAGE WORK_ROOT MEM_BUDGET_G HEAP_SMALL HEAP_MEDIUM HEAP_LARGE
  ALLOC_SMALL_G ALLOC_MEDIUM_G ALLOC_LARGE_G TIMEOUT_SMALL TIMEOUT_MEDIUM TIMEOUT_LARGE
  ARMS RESUME KEEP_COHORT_TABLES
)
envs=("REPO_ROOT=$REPO_ROOT" "OUT_ROOT=$OUT_ROOT")
for v in "${pass_vars[@]}"; do
  if [ "$v" = "REPO_ROOT" ] || [ "$v" = "OUT_ROOT" ]; then
    continue
  fi
  [ -z "${!v:-}" ] || envs+=("$v=${!v}")
done

packed_json=$("$PYTHON_BIN" - "$REPO_ROOT" "$CONTEXT_PLAN" "$CONTRACT_PLAN" "$CONTEXT_JOBS" "$CONTRACT_JOBS" <<'PY'
import heapq
import json
import sys
from pathlib import Path

repo_root = Path(sys.argv[1])
ctx_plan_arg = Path(sys.argv[2])
con_plan_arg = Path(sys.argv[3])
ctx_jobs = int(sys.argv[4])
con_jobs = int(sys.argv[5])

ctx_fallback = repo_root / "benchmark/v3/results/price-production-checkpoint-v1/collection/plan.json"
con_fallback = repo_root / "benchmark/v3/results/price-contract-learned-v1/shaheen/plan.json"


def load_cells(primary: Path, fallback: Path, default_n: int, default_claims: int):
    for p in (primary, fallback):
        if p.is_file():
            data = json.loads(p.read_text(encoding="utf-8"))
            return [
                {"index": int(c["index"]), "claims": int(c.get("claims") or default_claims)}
                for c in data.get("cells", [])
            ]
    return [{"index": i, "claims": default_claims} for i in range(default_n)]


def pack_lpt(cells: list[dict], n_bins: int) -> list[dict]:
    k = min(max(1, n_bins), max(1, len(cells)))
    heap = [(0, i) for i in range(k)]
    heapq.heapify(heap)
    bins = [[] for _ in range(k)]
    weights = [0] * k
    # Largest claim count first, deterministic tie-break by cell index
    for item in sorted(cells, key=lambda x: (-x["claims"], x["index"])):
        total_w, b_idx = heapq.heappop(heap)
        bins[b_idx].append(item["index"])
        new_w = total_w + item["claims"]
        weights[b_idx] = new_w
        heapq.heappush(heap, (new_w, b_idx))
    return [
        {"bin": i, "indices": bins[i], "total_claims": weights[i]}
        for i in range(k)
        if bins[i]
    ]


ctx_cells = load_cells(ctx_plan_arg, ctx_fallback, 132, 200000)
con_cells = load_cells(con_plan_arg, con_fallback, 22, 60000)

print(json.dumps({
    "context": pack_lpt(ctx_cells, ctx_jobs),
    "contract": pack_lpt(con_cells, con_jobs),
}))
PY
)

q() { [ "$#" -eq 0 ] || printf '%q ' "$@"; }

lines=()
emit() { lines+=("$1"); }

emit "set -euo pipefail"
emit "mkdir -p $(q "$OUT_ROOT/slurm")"

# 1. Precheck G0 (1 job)
emit "G0_JOB=\$(env $(q "${envs[@]}")MODE=g0 sbatch --parsable $common_flags --time=$G0_TIME --job-name=gspa-gapfix-g0 --output=$(q "$OUT_ROOT/slurm/g0-%j.log") $(q "$here/gapfix-regression.sbatch"))"
emit "echo \"g0 job=\$G0_JOB\""

# 2. Cohort (1 job)
emit "COHORT_JOB=\$(env $(q "${envs[@]}")MODE=cohort sbatch --parsable $common_flags --time=$COHORT_TIME --job-name=gspa-gapfix-cohort --output=$(q "$OUT_ROOT/slurm/cohort-%j.log") $(q "$here/gapfix-regression.sbatch"))"
emit "echo \"cohort job=\$COHORT_JOB\""

# 3. Context cells (default 24 jobs)
while IFS=$'\t' read -r b_idx b_claims b_cells; do
  [ -n "$b_cells" ] || continue
  emit "CTX_JOB_$b_idx=\$(env $(q "${envs[@]}")MODE=cells SOURCE=context CELLS=$(q "$b_cells") sbatch --parsable $common_flags --time=$CELL_TIME --job-name=gspa-gapfix-context-$b_idx --output=$(q "$OUT_ROOT/slurm/context-$b_idx-%j.log") $(q "$here/gapfix-regression.sbatch"))"
  emit "echo \"context bin $b_idx (claims=$b_claims) job=\$CTX_JOB_$b_idx\""
done < <("$PYTHON_BIN" -c '
import json, sys
for b in json.loads(sys.argv[1])["context"]:
    print(b["bin"], b["total_claims"], " ".join(str(x) for x in b["indices"]), sep="\t")
' "$packed_json")

# 4. Contract cells (2 jobs)
while IFS=$'\t' read -r b_idx b_claims b_cells; do
  [ -n "$b_cells" ] || continue
  emit "CON_JOB_$b_idx=\$(env $(q "${envs[@]}")MODE=cells SOURCE=contract CELLS=$(q "$b_cells") sbatch --parsable $common_flags --time=$CONTRACT_TIME --job-name=gspa-gapfix-contract-$b_idx --output=$(q "$OUT_ROOT/slurm/contract-$b_idx-%j.log") $(q "$here/gapfix-regression.sbatch"))"
  emit "echo \"contract bin $b_idx (claims=$b_claims) job=\$CON_JOB_$b_idx\""
done < <("$PYTHON_BIN" -c '
import json, sys
for b in json.loads(sys.argv[1])["contract"]:
    print(b["bin"], b["total_claims"], " ".join(str(x) for x in b["indices"]), sep="\t")
' "$packed_json")

if [ "$SUBMIT" -eq 1 ]; then
  command -v sbatch >/dev/null || { echo "sbatch not found: run on a Shaheen login node" >&2; exit 2; }
  if command -v squeue >/dev/null; then
    current_q=$(squeue -u "${USER:-$(id -un)}" -h 2>/dev/null | wc -l || echo 0)
    if [ $((current_q + total_planned_jobs)) -gt 400 ]; then
      echo "ERROR: current queued jobs ($current_q) + planned ($total_planned_jobs) > 400" >&2
      exit 2
    fi
  fi
  printf '%s\n' "${lines[@]}" | bash
else
  echo "# context_jobs=$CONTEXT_JOBS contract_jobs=$CONTRACT_JOBS cohort_jobs=1 g0_jobs=1 total_jobs=$total_planned_jobs"
  printf '%s\n' "${lines[@]}"
fi
