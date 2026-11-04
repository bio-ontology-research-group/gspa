#!/bin/bash
# Submit helper for round 3 of the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v3/PLAN.md).
# Runs on ws and contacts Shaheen via ssh/rsync in BatchMode. Never computes on the Shaheen login node.
#
# Subcommands:
#   stage      stage JAR, code slice (benchmark/v3/{operon_ec_prior,row5_masked_context,v3_runner.py}) and task TSVs
#   selection  submit every sel_*.tsv with --time=01:00:00, then MODE=choose afterok on all -> jobs/submitted_selection.txt
#   test       rsync test_*.tsv task lists, submit every test_*.tsv, then MODE=repro and MODE=test afterok on all -> jobs/submitted_test.txt
set -euo pipefail

cmd=${1:-}
if [ -z "$cmd" ]; then
  echo "usage: $0 {stage|selection|test}" >&2
  exit 2
fi

HERE=$(cd "$(dirname "$0")" && pwd)
REPO_LOCAL=$(cd "$HERE/../../.." && pwd)
SHAHEEN_HOST=${SHAHEEN_HOST:-shaheen}
OUT_ROOT=${OUT_ROOT:-/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v3}
REMOTE_REPO_ROOT=$OUT_ROOT/code
REMOTE_JAR=$OUT_ROOT/engine/gspa-3.1.0-dev-operon-v2.jar
REMOTE_SBATCH=$REMOTE_REPO_ROOT/benchmark/v3/shaheen/operon-ec-prior-v3.sbatch
JOBS_DIR=${JOBS_DIR:-$REPO_LOCAL/benchmark/v3/results/operon-ec-prior-v3/jobs}
SELECTION_NODES=${SELECTION_NODES:-7}
TEST_TIME=${TEST_TIME:-02:00:00}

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
  ssh -o BatchMode=yes "$SHAHEEN_HOST" "sbatch --parsable --time='${time_limit}' --job-name='${job_name}' ${dep_arg} --export='${export_str}' '${REMOTE_SBATCH}'"
}

case "$cmd" in
stage)
  JAR=${JAR:?JAR (local jar path) must be set}
  EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 must be set}
  [ -f "$JAR" ] || { echo "local JAR not found: $JAR" >&2; exit 2; }
  if ! compgen -G "$JOBS_DIR/*.tsv" > /dev/null; then
    python3 "$REPO_LOCAL/benchmark/v3/operon_ec_prior/jobs_v3.py" selection \
      --registry "$REPO_LOCAL/benchmark/v3/results/operon-ec-prior-v1/registry/loci.json" \
      --cells-from "$REPO_LOCAL/benchmark/v3/results/operon-ec-prior-v1/jobs" \
      --nodes "$SELECTION_NODES" --out "$JOBS_DIR"
  fi
  # shellcheck disable=SC2029
  ssh -o BatchMode=yes "$SHAHEEN_HOST" "mkdir -p '$OUT_ROOT'/{engine,code/benchmark/v3/shaheen,jobs,slurm,tasks}"
  rsync -av -e 'ssh -o BatchMode=yes' "$JAR" "$SHAHEEN_HOST:$REMOTE_JAR"
  # shellcheck disable=SC2029
  ssh -o BatchMode=yes "$SHAHEEN_HOST" "echo '$EXPECT_JAR_SHA256  $REMOTE_JAR' | sha256sum -c -"
  rsync -av -e 'ssh -o BatchMode=yes' --include='*/' --include='*.py' --exclude='*' \
    "$REPO_LOCAL/benchmark/v3/operon_ec_prior" \
    "$REPO_LOCAL/benchmark/v3/row5_masked_context" \
    "$REPO_LOCAL/benchmark/v3/v3_runner.py" \
    "$SHAHEEN_HOST:$REMOTE_REPO_ROOT/benchmark/v3/"
  rsync -av -e 'ssh -o BatchMode=yes' "$REPO_LOCAL/benchmark/v3/shaheen/operon-ec-prior-v3.sbatch" "$SHAHEEN_HOST:$REMOTE_SBATCH"
  rsync -av -e 'ssh -o BatchMode=yes' "$JOBS_DIR/"*.tsv "$SHAHEEN_HOST:$OUT_ROOT/tasks/"
  ;;
selection)
  EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 must be set}
  mkdir -p "$JOBS_DIR"
  compgen -G "$JOBS_DIR/sel_*.tsv" > /dev/null || { echo "no sel_*.tsv found in $JOBS_DIR" >&2; exit 2; }
  submitted="$JOBS_DIR/submitted_selection.txt"
  : > "$submitted"
  sel_jids=()
  for f in "$JOBS_DIR"/sel_*.tsv; do
    b=$(basename "$f" .tsv)
    jid=$(remote_sbatch "tasks" "$OUT_ROOT/tasks/${b}.tsv" "01:00:00" "gspa-operon-ec3-${b}")
    sel_jids+=("$jid")
    echo "${b}=${jid}" | tee -a "$submitted"
  done
  sel_dep=$(IFS=:; echo "${sel_jids[*]}")
  choose_jid=$(remote_sbatch "choose" "" "00:30:00" "gspa-operon-ec3-choose" "afterok:${sel_dep}")
  echo "choose=${choose_jid}" | tee -a "$submitted"
  ;;
test)
  EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?EXPECT_JAR_SHA256 must be set}
  mkdir -p "$JOBS_DIR"
  compgen -G "$JOBS_DIR/test_*.tsv" > /dev/null || { echo "no test_*.tsv found in $JOBS_DIR" >&2; exit 2; }
  rsync -av -e 'ssh -o BatchMode=yes' "$JOBS_DIR"/test_*.tsv "$SHAHEEN_HOST:$OUT_ROOT/tasks/"
  submitted="$JOBS_DIR/submitted_test.txt"
  : > "$submitted"
  test_jids=()
  for f in "$JOBS_DIR"/test_*.tsv; do
    b=$(basename "$f" .tsv)
    jid=$(remote_sbatch "tasks" "$OUT_ROOT/tasks/${b}.tsv" "$TEST_TIME" "gspa-operon-ec3-${b}")
    test_jids+=("$jid")
    echo "${b}=${jid}" | tee -a "$submitted"
  done
  test_dep=$(IFS=:; echo "${test_jids[*]}")
  repro_jid=$(remote_sbatch "repro" "" "00:30:00" "gspa-operon-ec3-repro" "afterok:${test_dep}")
  echo "repro=${repro_jid}" | tee -a "$submitted"
  eval_jid=$(remote_sbatch "test" "" "00:30:00" "gspa-operon-ec3-test" "afterok:${test_dep}")
  echo "test=${eval_jid}" | tee -a "$submitted"
  ;;
*)
  echo "unknown subcommand: $cmd (expected stage|selection|test)" >&2
  exit 2
  ;;
esac
