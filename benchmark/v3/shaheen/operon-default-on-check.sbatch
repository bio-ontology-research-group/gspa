#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=gspa-opdon-check
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=03:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
#SBATCH --output=/scratch/project/k10018/gspa-v3/out/operon-default-on-v1/slurm/%x-%j.log
# Default-on check for the operon EC prior: rerun one Price cell (CELL, e.g. context-22 or contract-5) with the
# default-on jar twice, without any operon flag ("default") and with --no-operon-ec-prior ("no").
# The command is the operon-regression run's on-arm command with the jar and output paths replaced and the
# operon flag sequence removed.
# Expect: default == operon-regression on output, no == operon-regression off output (byte-identical).
#
# Usage on Shaheen (or via ssh from ws after staging the jar and mkdir -p .../operon-default-on-v1/slurm):
#   OUT=/scratch/project/k10018/gspa-v3/out/operon-default-on-v1
#   JAR=$OUT/engine/gspa-3.1.0-dev.jar
#   SHA=<expect_jar_sha256>
#   env CELL=context-22 JAR=$JAR EXPECT_JAR_SHA256=$SHA sbatch benchmark/v3/shaheen/operon-default-on-check.sbatch
#   env CELL=contract-5 JAR=$JAR EXPECT_JAR_SHA256=$SHA sbatch benchmark/v3/shaheen/operon-default-on-check.sbatch
set -euo pipefail
CELL=${CELL:?}
JAR=${JAR:?}
EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?}
HEAP=${HEAP:-96g}
OUT=${OUT:-/scratch/project/k10018/gspa-v3/out/operon-default-on-v1}
OPREG_ROOT=/scratch/project/k10018/gspa-v3/out/operon-regression-v1
SRC=$OPREG_ROOT/main/cells/$CELL
FSROOT=/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47
IMAGE=/project/k10018/sw/images/debian-trixie
CTX_ROOT=/project/k10018/gspa-v3/live-inputs/price-context-v1
CONTRACT_ROOT=/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1
echo "$EXPECT_JAR_SHA256  $JAR" | sha256sum -c -
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS
module load singularity
launcher=$(readlink -f "$(command -v singularity)")
mkdir -p "$OUT/$CELL"
printf 'cell\tvariant\toutput_sha256\texpected_arm\texpected_sha256\tmatch\twall\tmax_rss_gb\n' > "$OUT/$CELL/check.tsv"
for variant in default no; do
  run=$OUT/$CELL/$variant
  mkdir -p "$run/tmp"
  # manifest: same row as the operon-regression on arm, output path moved here
  awk -F'\t' -v OFS='\t' -v out="$run" 'NR==1{print;next}{n=split($3,p,"/"); $3=out"/"p[n]; print}' "$SRC/on/manifest.tsv" > "$run/manifest.tsv"
  args=$(python3 - "$SRC/receipt.json" "$JAR" "$run" "$variant" <<'EOF'
import json, shlex, sys
rec, jar, run, variant = sys.argv[1:5]
OPERON_SEQ = [
    '--operon-ec-prior',
    '--operon-ec-window', 'bp',
    '--operon-ec-window-bp', '5000',
    '--operon-ec-weight', '1.5',
    '--operon-ec-competition', 'exclusive',
    '--operon-ec-competition-margin', 'Infinity',
]
cmd = json.load(open(rec))['arms']['on']['command']
i = cmd.index('integrate')
args = cmd[i + 1:]
if args[-len(OPERON_SEQ):] != OPERON_SEQ:
    raise SystemExit(f'Expected trailing operon flags {OPERON_SEQ}, got {args[-len(OPERON_SEQ):]}')
args = args[:-len(OPERON_SEQ)]
old = '/'.join(cmd[cmd.index('--batch-manifest') + 1].split('/')[:-1])
args = [a.replace(old, run) for a in args]
if variant == 'no':
    args.append('--no-operon-ec-prior')
print(' '.join(shlex.quote(a) for a in args))
EOF
)
  printf '%s\n' "$args" > "$run/args.txt"
  eval "set -- $args"
  "$launcher" exec --no-home --no-mount tmp \
    --bind "/project/k10018/gspa-v3:/data/hohndor/gspa-v3:ro" \
    --bind "/project/k10018/sw/sqsh/gapsmith-reference-bacteria-v1.sqsh:/data/hohndor/gspa-v3/gapsmith-reference-bacteria-v1/reference:image-src=/" \
    --bind "$run:$run" \
    --bind "$OPREG_ROOT:$OPREG_ROOT:ro" --bind "$CTX_ROOT:$CTX_ROOT:ro" \
    --bind "$CONTRACT_ROOT:$CONTRACT_ROOT:ro" --bind "$(dirname "$JAR"):$(dirname "$JAR"):ro" \
    --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro" \
    --bind /usr/bin/time:/usr/bin/time:ro \
    --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin --env LC_ALL=C.UTF-8 --env "TMPDIR=$run/tmp" \
    "$IMAGE" /usr/bin/time -v -o "$run/resources.txt" \
    java -Xmx$HEAP "-Djava.io.tmpdir=$run/tmp" -jar "$JAR" integrate "$@" > "$run/engine.log" 2>&1
  sha256sum "$run"/*.integrated.tsv | tee "$run/output.sha256"
  python3 - "$CELL" "$variant" "$SRC/receipt.json" "$run/output.sha256" "$run/resources.txt" >> "$OUT/$CELL/check.tsv" <<'EOF'
import json, re, sys
cell, variant, rec_path, sha_path, res_path = sys.argv[1:6]
rec = json.load(open(rec_path))
exp_arm = 'on' if variant == 'default' else 'off'
exp_sha = rec['arms'][exp_arm]['output_sha256']
out_sha = open(sha_path).read().split()[0]
match = 'yes' if out_sha == exp_sha else 'no'
res_txt = open(res_path).read()
m_wall = re.search(r'Elapsed \(wall clock\) time .*?:\s*(\S+)', res_txt)
wall = m_wall.group(1) if m_wall else ''
m_rss = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', res_txt)
rss_gb = f'{int(m_rss.group(1)) / (1024 * 1024):.1f}' if m_rss else ''
print('\t'.join([cell, variant, out_sha, exp_arm, exp_sha, match, wall, rss_gb]))
EOF
  rm -f "$run"/*.integrated.tsv
done
cat "$OUT/$CELL/check.tsv"
echo done > "$OUT/$CELL/done.txt"
