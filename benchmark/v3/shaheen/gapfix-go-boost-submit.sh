#!/bin/bash
# Rerun for the gap-prior GO-image boost (branch agent/gapfix-go-boost; plan
# benchmark/v3/results/gapfix-go-boost-v1/PLAN.md). Parts as in gapfix-speed-submit.sh plus:
#   contract  the 22 Price DIAMOND contract cells, arms off and on (2 jobs of 11)
#   cohort    18-genome cohort, homology and DIAMOND claims, arms rel/off/on (harness MODE=cohort, 1 job)
#
# Reuses the gapfix-regression harness (code slice already staged on Shaheen at
# $V1/code: benchmark/v3/gapfix_regression/run_cell.py + benchmark/v3/shaheen/gapfix-regression.sbatch)
# with the new engine jar. Two parts:
#   main    all 132 context cells (22 genomes x CLEAN, GraphEC, DeepProZyme, MAPred, EnzBERT, TopEC),
#           arms off and on; off is checked against the release hash by run_cell.py, on against the v1 on hash
#           by gapfix_speed_compare.py afterwards. One dense cell per job, small cells packed.
#   timing  the six controlled timing cells of v1 (0, 22, 44, 70, 84, 85), one cell per exclusive node, off then on.
# Job names avoid the string "gapfix" so pollers of the finished v1 run are not kept alive.
#
# Usage: gapfix-go-boost-submit.sh JAR_SHA256 [main|timing|contract|cohort|all]   (prints sbatch commands; set SUBMIT=1 to submit)
set -euo pipefail
SHA=${1:?jar sha256}
PART=${2:-all}
V1=/scratch/project/k10018/gspa-v3/out/gapfix-regression-v1
OUT=/scratch/project/k10018/gspa-v3/out/gapfix-go-boost-v1
SB=$V1/code/benchmark/v3/shaheen/gapfix-regression.sbatch
EXCL=nid00022,nid00497,nid01033
common="--account=k10018 --partition=workq --nodes=1 --exclusive --exclude=$EXCL --no-requeue"
envs="REPO_ROOT=$V1/code CONTEXT_PLAN=/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json EXPECT_JAR_SHA256=$SHA ARMS='off on' MODE=cells SOURCE=context"
run() { if [ "${SUBMIT:-0}" = 1 ]; then eval "$1"; else echo "$1"; fi; }

if [ "$PART" = main ] || [ "$PART" = all ]; then
  o=$OUT/main
  # small cells (TopEC 0-21, MAPred 22-43, EnzBERT 44-65): 6 jobs of 11
  for s in 0 11 22 33 44 55; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $envs OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=04:00:00 --job-name=gspa-gfgo-small-$s --output=$o/slurm/small-$s-%j.log $SB"
  done
  # dense cells (DeepProZyme, GraphEC, CLEAN: 66-131): one per job
  for i in $(seq 66 131); do
    run "env $envs OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-gfgo-dense-$i --output=$o/slurm/dense-$i-%j.log $SB"
  done
fi
if [ "$PART" = timing ] || [ "$PART" = all ]; then
  o=$OUT/timing
  for i in 0 22 44 70 84 85; do
    run "env $envs OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-gfgo-timing-$i --output=$o/slurm/timing-$i-%j.log $SB"
  done
fi
if [ "$PART" = contract ] || [ "$PART" = all ]; then
  o=$OUT/main
  cenvs="REPO_ROOT=$V1/code CONTRACT_PLAN=/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/plan/plan.json EXPECT_JAR_SHA256=$SHA ARMS='off on' MODE=cells SOURCE=contract"
  for s in 0 11; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $cenvs OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=06:00:00 --job-name=gspa-gfgo-contract-$s --output=$o/slurm/contract-$s-%j.log $SB"
  done
fi
if [ "$PART" = cohort ] || [ "$PART" = all ]; then
  o=$OUT/main
  run "env REPO_ROOT=$V1/code EXPECT_JAR_SHA256=$SHA MODE=cohort OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json sbatch --parsable $common --time=08:00:00 --job-name=gspa-gfgo-cohort --output=$o/slurm/cohort-%j.log $SB"
fi
