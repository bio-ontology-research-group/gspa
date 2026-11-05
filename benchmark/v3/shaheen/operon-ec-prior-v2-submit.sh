#!/bin/bash
# Submit helper for round 2 of the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v2/PLAN.md).
# Runs on ws and contacts Shaheen via ssh/rsync. Never computes on the Shaheen login node.
#
# Subcommands:
#   stage     stage JAR, code slice (benchmark/v3/{operon_ec_prior,row5_masked_context,v3_runner.py}) and task TSVs
#   dryrun    submit 1-cell dryrun tasks job + dependent (afterok) repro job
#   submit    submit 4 arm-a jobs -> 36 p2_* jobs (afterok on all 4) -> repro job (afterok on all p2_*)
#   evaluate  submit choose job -> dependent (afterok) heldout job
set -euo pipefail

cmd=${1:-}
if [ -z "$cmd" ]; then
  echo "usage: $0 {stage|dryrun|submit|evaluate}" >&2
  exit 2
fi

HERE=$(cd "$(dirname "$0")" && pwd)
REPO_LOCAL=$(cd "$HERE/../../.." && pwd)
SHAHEEN_HOST=${SHAHEEN_HOST:-shaheen}
OUT_ROOT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v2}
REMOTE_REPO_ROOT=$OUT_ROOT/code
REMOTE_JAR=$OUT_ROOT/engine/gspa-3.1.0-dev-operon-v2.jar
REMOTE_SBATCH=$REMOTE_REPO_ROOT/benchmark/v3/shaheen/operon-ec-prior-v2.sbatch
JOBS_DIR=${JOBS_DIR:-$REPO_LOCAL/benchmark/v3/results/operon-ec-prior-v2/jobs}

remote_sbatch() {
  local mode=$1
  local tasks=$2
  local time_limit=$3
  local job_name=$4
  local dep=${5:-}
  local dep_arg=""
  if [ -n "$dep" ]; then
    dep_arg="--dependency=$dep"
  fi
  local export_str="ALL,MODE=${mode},TASKS=${tasks},REPO_ROOT=${REMOTE_REPO_ROOT},OUT_ROOT=${OUT_ROOT},EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:-}"
  # shellcheck disable=SC2029
  ssh "$SHAHEEN_HOST" "sbatch --parsable --time='${time_limit}' --job-name='${job_name}' ${dep_arg} --export='${export_str}' '${REMOTE_SBATCH}'"
}

case "$cmd" in
stage)
  JAR=${JAR:?JAR (local jar path) must be set}
  EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 must be set}
  [ -f "$JAR" ] || { echo "local JAR not found: $JAR" >&2; exit 2; }
  if ! compgen -G "$JOBS_DIR/*.tsv" > /dev/null; then
    python3 "$REPO_LOCAL/benchmark/v3/operon_ec_prior/jobs_v2.py" \
      --cells-from "$REPO_LOCAL/benchmark/v3/results/operon-ec-prior-v1/jobs" \
      --nodes 36 --out "$JOBS_DIR"
  fi
  # shellcheck disable=SC2029
  ssh "$SHAHEEN_HOST" "mkdir -p '$OUT_ROOT'/{engine,code/benchmark/v3/shaheen,jobs,slurm,tasks}"
  rsync -av "$JAR" "$SHAHEEN_HOST:$REMOTE_JAR"
  # shellcheck disable=SC2029
  ssh "$SHAHEEN_HOST" "echo '$EXPECT_JAR_SHA256  $REMOTE_JAR' | sha256sum -c -"
  rsync -av --include='*/' --include='*.py' --exclude='*' \
    "$REPO_LOCAL/benchmark/v3/operon_ec_prior" \
    "$REPO_LOCAL/benchmark/v3/row5_masked_context" \
    "$REPO_LOCAL/benchmark/v3/v3_runner.py" \
    "$SHAHEEN_HOST:$REMOTE_REPO_ROOT/benchmark/v3/"
  rsync -av "$REPO_LOCAL/benchmark/v3/shaheen/operon-ec-prior-v2.sbatch" "$SHAHEEN_HOST:$REMOTE_SBATCH"
  rsync -av "$JOBS_DIR/"*.tsv "$SHAHEEN_HOST:$OUT_ROOT/tasks/"
  ;;
dryrun)
  EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 must be set}
  dry_jid=$(remote_sbatch "tasks" "$OUT_ROOT/tasks/dryrun.tsv" "01:00:00" "gspa-operon-ec2-dryrun")
  repro_jid=$(remote_sbatch "repro" "" "00:30:00" "gspa-operon-ec2-repro" "afterok:${dry_jid}")
  echo "dryrun=${dry_jid}"
  echo "repro=${repro_jid}"
  ;;
submit)
  EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 must be set}
  mkdir -p "$JOBS_DIR"
  submitted="$JOBS_DIR/submitted.txt"
  : > "$submitted"
  a_jids=()
  for i in 0 1 2 3; do
    jid=$(remote_sbatch "tasks" "$OUT_ROOT/tasks/a_${i}.tsv" "01:00:00" "gspa-operon-ec2-a${i}")
    a_jids+=("$jid")
    echo "a_${i}=${jid}" | tee -a "$submitted"
  done
  a_dep=$(IFS=:; echo "${a_jids[*]}")
  p2_jids=()
  for f in "$JOBS_DIR"/p2_*.tsv; do
    b=$(basename "$f" .tsv)
    jid=$(remote_sbatch "tasks" "$OUT_ROOT/tasks/${b}.tsv" "03:00:00" "gspa-operon-ec2-${b}" "afterok:${a_dep}")
    p2_jids+=("$jid")
    echo "${b}=${jid}" | tee -a "$submitted"
  done
  p2_dep=$(IFS=:; echo "${p2_jids[*]}")
  repro_jid=$(remote_sbatch "repro" "" "00:30:00" "gspa-operon-ec2-repro" "afterok:${p2_dep}")
  echo "repro=${repro_jid}" | tee -a "$submitted"
  ;;
evaluate)
  choose_jid=$(remote_sbatch "choose" "" "00:30:00" "gspa-operon-ec2-choose")
  heldout_jid=$(remote_sbatch "heldout" "" "01:00:00" "gspa-operon-ec2-heldout" "afterok:${choose_jid}")
  echo "choose=${choose_jid}"
  echo "heldout=${heldout_jid}"
  ;;
*)
  echo "unknown subcommand: $cmd (expected stage|dryrun|submit|evaluate)" >&2
  exit 2
  ;;
esac
