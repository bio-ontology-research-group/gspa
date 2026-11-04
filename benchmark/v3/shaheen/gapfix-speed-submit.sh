#!/bin/bash
# Rerun of the dense Price cells for the gap-prior speed fix (branch agent/gapfix-speed).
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
# Usage: gapfix-speed-submit.sh JAR_SHA256 [main|timing|all]   (prints sbatch commands; set SUBMIT=1 to submit)
set -euo pipefail
SHA=${1:?jar sha256}
PART=${2:-all}
V1=/scratch/project/k10018/gspa-v3/out/gapfix-regression-v1
OUT=/scratch/project/k10018/gspa-v3/out/gapfix-speed-v1
SB=$V1/code/benchmark/v3/shaheen/gapfix-regression.sbatch
EXCL=nid00022,nid00497,nid01033
common="--account=k10018 --partition=workq --nodes=1 --exclusive --exclude=$EXCL --no-requeue"
envs="REPO_ROOT=$V1/code CONTEXT_PLAN=/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json EXPECT_JAR_SHA256=$SHA ARMS='off on' MODE=cells SOURCE=context"
run() { if [ "${SUBMIT:-0}" = 1 ]; then eval "$1"; else echo "$1"; fi; }

if [ "$PART" = main ] || [ "$PART" = all ]; then
  o=$OUT/main
  # small cells (TopEC 0-21, MAPred 22-43, EnzBERT 44-65): 6 jobs of 11
  for s in 0 11 22 33 44 55; do
    cells=$(seq -s, $s $((s + 10)))
    run "env $envs OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json CELLS=$cells sbatch --parsable $common --time=04:00:00 --job-name=gspa-gfs-small-$s --output=$o/slurm/small-$s-%j.log $SB"
  done
  # dense cells (DeepProZyme, GraphEC, CLEAN: 66-131): one per job
  for i in $(seq 66 131); do
    run "env $envs OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-gfs-dense-$i --output=$o/slurm/dense-$i-%j.log $SB"
  done
fi
if [ "$PART" = timing ] || [ "$PART" = all ]; then
  o=$OUT/timing
  for i in 0 22 44 70 84 85; do
    run "env $envs OUT_ROOT=$o JAR=$OUT/engine/gspa-3.1.0-dev.jar PROTEIN_IDS=$o/protein_ids.json CELLS=$i sbatch --parsable $common --time=08:00:00 --job-name=gspa-gfs-timing-$i --output=$o/slurm/timing-$i-%j.log $SB"
  done
fi
