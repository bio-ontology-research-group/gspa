#!/bin/bash
# Submit helper for the full-pipeline operon EC prior regression (branch agent/operon-regression;
# plan benchmark/v3/results/operon-regression-v1/PLAN.md).
#
# Parts:
#   main         all 132 Price context cells (22 genomes x CLEAN, GraphEC, DeepProZyme, MAPred, EnzBERT, TopEC),
#                arms rel, off, on; small cells (0-65) packed 11 per job (6 jobs), dense cells (66-131) 1 per job (66 jobs).
#   contract     the 22 Price DIAMOND contract cells, arms rel, off, on (2 jobs of 11).
#   cohort       18-genome cohort, homology and DIAMOND claims, arms rel, off, on (MODE=cohort, 1 job).
#   timing       the six controlled timing cells (0, 22, 44, 70, 84, 85), one cell per exclusive node, arms off then on.
#   routes       R1 (single vs 1-genome batch) and R3 (workflow keys vs CLI flags) with operon on (1 job).
#   protein-ids      MODE=protein-ids running operon_regression/evaluate.py --write-protein-ids (1 job).
#   goboost-identity MODE=goboost-identity running operon_regression/goboost_identity.py (1 job, 30 min).
#   evaluate         MODE=evaluate running operon_regression/evaluate.py across completed cells, cohort, timing, routes (1 job).
#   all              main + contract + cohort + timing + routes.
#
# Usage:
#   operon-regression-submit.sh JAR_SHA256 BASE_JAR_SHA256 [main|contract|cohort|timing|routes|protein-ids|goboost-identity|evaluate|all]
#   (prints sbatch commands by default; set SUBMIT=1 to submit)
set -euo pipefail

SHA=${1:?candidate jar sha256}
BASE_SHA=${2:?base jar sha256}
PART=${3:-all}

OUT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/operon-regression-v1}
REPO_ROOT=${REPO_ROOT:-$OUT/code}
JAR=${JAR:-$OUT/engine/gspa-3.1.0-dev.jar}
BASE_JAR=${BASE_JAR:-$OUT/engine/gspa-3.1.0-base.jar}
SB=$REPO_ROOT/benchmark/v3/shaheen/operon-regression.sbatch
SB_ROUTES=$REPO_ROOT/benchmark/v3/shaheen/operon-regression-routes.sbatch
EXCL=nid00022,nid00497,nid01033
SSH_HOST=${SSH_HOST:-k10018@shaheen.hpc.kaust.edu.sa}

common="--account=k10018 --partition=workq --nodes=1 --exclusive --exclude=$EXCL --no-requeue"
base_envs="REPO_ROOT=$REPO_ROOT EXPECT_JAR_SHA256=$SHA EXPECT_BASE_JAR_SHA256=$BASE_SHA JAR=$JAR BASE_JAR=$BASE_JAR"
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
  main|contract|cohort|timing|routes|protein-ids|goboost-identity|evaluate|all) ;;
  *) echo "Unknown part: $PART" >&2; exit 2 ;;
esac

if [ "$PART" = "protein-ids" ]; then
  o=$OUT/main
  run "env $base_envs MODE=protein-ids OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json sbatch --parsable $common --time=00:30:00 --job-name=gspa-opreg-pids --output=$o/slurm/pids-%j.log $SB"
fi

if [ "$PART" = main ] || [ "$PART" = all ]; then
  o=$OUT/main
  # small cells (TopEC 0-21, MAPred 22-43, EnzBERT 44-65): 6 jobs of 11
  for s in 0 11 22 33 44 55; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $envs OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=04:00:00 --job-name=gspa-opreg-small-$s --output=$o/slurm/small-$s-%j.log $SB"
  done
  # dense cells (DeepProZyme, GraphEC, CLEAN: 66-131): one per job
  for i in $(seq 66 131); do
    run "env $envs OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-opreg-dense-$i --output=$o/slurm/dense-$i-%j.log $SB"
  done
fi

if [ "$PART" = contract ] || [ "$PART" = all ]; then
  o=$OUT/main
  cenvs="$base_envs CONTRACT_PLAN=/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/plan/plan.json ARMS='rel off on' MODE=cells SOURCE=contract"
  for s in 0 11; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $cenvs OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=06:00:00 --job-name=gspa-opreg-contract-$s --output=$o/slurm/contract-$s-%j.log $SB"
  done
fi

if [ "$PART" = cohort ] || [ "$PART" = all ]; then
  o=$OUT/main
  run "env $base_envs MODE=cohort OUT_ROOT=$o PROTEIN_IDS=$o/protein_ids.json sbatch --parsable $common --time=08:00:00 --job-name=gspa-opreg-cohort --output=$o/slurm/cohort-%j.log $SB"
fi

if [ "$PART" = timing ] || [ "$PART" = all ]; then
  o=$OUT/timing
  for i in 0 22 44 70 84 85; do
    run "env $tenvs OUT_ROOT=$o PROTEIN_IDS=$OUT/main/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-opreg-timing-$i --output=$o/slurm/timing-$i-%j.log $SB"
  done
fi

if [ "$PART" = routes ] || [ "$PART" = all ]; then
  run "env $base_envs OUT_ROOT=$OUT sbatch --parsable $common --time=02:00:00 --job-name=gspa-opreg-routes --output=$OUT/slurm/routes-%j.log $SB_ROUTES"
fi

if [ "$PART" = "goboost-identity" ]; then
  run "env $base_envs MODE=goboost-identity OUT_ROOT=$OUT EVAL_CELLS_DIR=$OUT/main/cells GOBOOST_OUT_DIR=$OUT/evaluation/goboost-identity sbatch --parsable $common --time=00:30:00 --job-name=gspa-opreg-goboost-id --output=$OUT/slurm/goboost-identity-%j.log $SB"
fi

if [ "$PART" = evaluate ]; then
  run "env $base_envs MODE=evaluate OUT_ROOT=$OUT EVAL_CELLS_DIR=$OUT/main/cells EVAL_COHORT_DIR=$OUT/main/cohort EVAL_TIMING_DIR=$OUT/timing/cells EVAL_ROUTES_FILE=$OUT/routes/routes.json EVAL_OUT_DIR=$OUT/evaluation sbatch --parsable $common --time=01:00:00 --job-name=gspa-opreg-evaluate --output=$OUT/slurm/evaluate-%j.log $SB"
fi
