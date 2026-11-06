#!/bin/bash
# Submit helper for the full-pipeline Stage 1 multi-predictor EC conflict ranking regression
# (branch agent/stage1-conflict-ranking; plan benchmark/v3/results/stage1-conflict-ranking-v1/PLAN.md).
#
# Parts:
#   protein-ids  MODE=protein-ids running stage1_conflict_ranking/evaluate.py --write-protein-ids (1 job).
#   ec6-plan     MODE=ec6-plan building merged 6-predictor Price claims and ec6/plan.json (1 job).
#   ec6          all 22 merged 6-predictor Price cells (ec6-0..ec6-21), arms rel, off, on (2 jobs of 11).
#   main         all 132 Price context cells (22 genomes x CLEAN, GraphEC, DeepProZyme, MAPred, EnzBERT, TopEC),
#                arms rel, off, on; small cells (0-65) packed 11 per job (6 jobs), dense cells (66-131) 1 per job (66 jobs).
#   contract     the 22 Price DIAMOND contract cells, arms rel, off, on (2 jobs of 11).
#   cohort       18-genome cohort, homology and DIAMOND claims, arms rel, off, on (MODE=cohort, 1 job).
#   timing       the six controlled timing cells (0, 22, 44, 70, 84, 85), one cell per exclusive node, arms off then on.
#   routes       R1 (single vs 1-genome batch) and R3 (workflow keys vs CLI flags) with --stage1-conflict-ranking-fix (1 job).
#   evaluate     MODE=evaluate running stage1_conflict_ranking/evaluate.py across completed cells, cohort, timing, routes,
#                and the 423-locus acting-agent benchmark (1 job).
#   all          ec6 + main + contract + cohort + timing + routes.
#
# Usage:
#   stage1-conflict-ranking-submit.sh JAR_SHA256 BASE_JAR_SHA256 [protein-ids|ec6-plan|ec6|main|contract|cohort|timing|routes|evaluate|all]
#   (prints sbatch commands by default; set SUBMIT=1 to submit)
set -euo pipefail

SHA=${1:?candidate jar sha256}
BASE_SHA=${2:?base jar sha256}
PART=${3:-all}

OUT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1}
REPO_ROOT=${REPO_ROOT:-$OUT/code}
JAR=${JAR:-$OUT/engine/gspa-3.1.0-dev.jar}
BASE_JAR=${BASE_JAR:-$OUT/engine/gspa-3.1.0-base.jar}
SB=$REPO_ROOT/benchmark/v3/shaheen/stage1-conflict-ranking.sbatch
SB_ROUTES=$REPO_ROOT/benchmark/v3/shaheen/stage1-conflict-ranking-routes.sbatch
EXCL=nid00022,nid00497,nid01033
SSH_HOST=${SSH_HOST:-shaheen}

common="--account=k10018 --partition=workq --nodes=1 --exclusive --exclude=$EXCL --no-requeue"
base_envs="REPO_ROOT=$REPO_ROOT EXPECT_JAR_SHA256=$SHA EXPECT_BASE_JAR_SHA256=$BASE_SHA JAR=$JAR BASE_JAR=$BASE_JAR ACTING_PUBLIC_JSON=$OUT/acting-agent-v1/public.json ACTING_TRUTH_JSON=$OUT/acting-agent-v1/truth.json"
envs="$base_envs CONTEXT_PLAN=/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json ARMS='rel off on' MODE=cells SOURCE=context"
tenvs="$base_envs CONTEXT_PLAN=/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json ARMS='off on' MODE=cells SOURCE=context"

run() {
  if [ "${SUBMIT:-0}" = 1 ]; then
    if command -v sbatch >/dev/null 2>&1 && [ -z "${FORCE_SSH:-}" ]; then
      eval "$1"
    else
      ssh -o BatchMode=yes "$SSH_HOST" "$1"
    fi
  else
    echo "$1"
  fi
}

case "$PART" in
  protein-ids|ec6-plan|ec6|main|contract|cohort|timing|routes|evaluate|all) ;;
  *) echo "Unknown part: $PART" >&2; exit 2 ;;
esac

if [ "$PART" = "protein-ids" ]; then
  o=$OUT/main
  run "env $base_envs MODE=protein-ids OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json sbatch --parsable $common --time=00:30:00 --job-name=gspa-s1c-pids --output=$o/slurm/pids-%j.log $SB"
fi

if [ "$PART" = "ec6-plan" ]; then
  o=$OUT/main
  run "env $base_envs MODE=ec6-plan OUT_ROOT=$o EC6_PLAN=$o/ec6/plan_ec6.json sbatch --parsable $common --time=01:00:00 --job-name=gspa-s1c-ec6plan --output=$o/slurm/ec6plan-%j.log $SB"
fi

if [ "$PART" = ec6 ] || [ "$PART" = all ]; then
  o=$OUT/main
  ec6envs="$base_envs EC6_PLAN=$o/ec6/plan_ec6.json ARMS='rel off on' MODE=cells SOURCE=ec6"
  for s in 0 11; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $ec6envs OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=04:00:00 --job-name=gspa-s1c-ec6-$s --output=$o/slurm/ec6-$s-%j.log $SB"
  done
fi

if [ "$PART" = main ] || [ "$PART" = all ]; then
  o=$OUT/main
  # small cells (TopEC 0-21, MAPred 22-43, EnzBERT 44-65): 6 jobs of 11
  for s in 0 11 22 33 44 55; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $envs OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=04:00:00 --job-name=gspa-s1c-small-$s --output=$o/slurm/small-$s-%j.log $SB"
  done
  # dense cells (DeepProZyme, GraphEC, CLEAN: 66-131): one per job
  for i in $(seq 66 131); do
    run "env $envs OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-s1c-dense-$i --output=$o/slurm/dense-$i-%j.log $SB"
  done
fi

if [ "$PART" = contract ] || [ "$PART" = all ]; then
  o=$OUT/main
  cenvs="$base_envs CONTRACT_PLAN=/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/plan/plan.json ARMS='rel off on' MODE=cells SOURCE=contract"
  for s in 0 11; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $cenvs OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=06:00:00 --job-name=gspa-s1c-contract-$s --output=$o/slurm/contract-$s-%j.log $SB"
  done
fi

if [ "$PART" = cohort ] || [ "$PART" = all ]; then
  o=$OUT/main
  run "env $base_envs MODE=cohort OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json sbatch --parsable $common --time=08:00:00 --job-name=gspa-s1c-cohort --output=$o/slurm/cohort-%j.log $SB"
fi

if [ "$PART" = timing ] || [ "$PART" = all ]; then
  o=$OUT/timing
  for i in 0 22 44 70 84 85; do
    run "env $tenvs OUT_ROOT=$o PROTEIN_IDS=$OUT/main/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-s1c-timing-$i --output=$o/slurm/timing-$i-%j.log $SB"
  done
fi

if [ "$PART" = routes ] || [ "$PART" = all ]; then
  run "env $base_envs OUT_ROOT=$OUT EC6_PLAN=$OUT/main/ec6/plan_ec6.json sbatch --parsable $common --time=02:00:00 --job-name=gspa-s1c-routes --output=$OUT/slurm/routes-%j.log $SB_ROUTES"
fi

if [ "$PART" = evaluate ]; then
  run "env $base_envs MODE=evaluate OUT_ROOT=$OUT EVAL_CELLS_DIR=$OUT/main/cells EVAL_COHORT_DIR=$OUT/main/cohort EVAL_TIMING_DIR=$OUT/timing/cells EVAL_ROUTES_FILE=$OUT/routes/routes.json EVAL_OUT_DIR=$OUT/evaluation sbatch --parsable $common --time=01:00:00 --job-name=gspa-s1c-evaluate --output=$OUT/slurm/evaluate-%j.log $SB"
fi
