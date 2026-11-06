#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=03:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
# Default-on check for the gap-prior repair: rerun one Price cell (CELL, e.g. context-85 or contract-5) with the
# default-on jar twice, without any gap-prior flag ("default") and with --no-gap-prior-ec-namespace-fix ("no").
# The command is the GO-boost run's on-arm command with the jar and output paths replaced and the flag removed.
# Expect: default == GO-boost on output, no == release (GO-boost off output, release_identical).
set -euo pipefail
CELL=${CELL:?}
JAR=${JAR:?}
EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?}
HEAP=${HEAP:-96g}
OUT=${OUT:-/scratch/project/k10018/gspa-v3/out/gapfix-default-on-v1}
SRC=/scratch/project/k10018/gspa-v3/out/gapfix-go-boost-v1/main/cells/$CELL
FSROOT=/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47
IMAGE=/project/k10018/sw/images/debian-trixie
CTX_ROOT=/project/k10018/gspa-v3/live-inputs/price-context-v1
CONTRACT_ROOT=/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1
echo "$EXPECT_JAR_SHA256  $JAR" | sha256sum -c -
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS
module load singularity
launcher=$(readlink -f "$(command -v singularity)")
for variant in default no; do
  run=$OUT/$CELL/$variant
  mkdir -p "$run/tmp"
  # manifest: same row as the GO-boost on arm, output path moved here
  awk -F'\t' -v OFS='\t' -v out="$run" 'NR==1{print;next}{n=split($3,p,"/"); $3=out"/"p[n]; print}' "$SRC/on/manifest.tsv" > "$run/manifest.tsv"
  args=$(python3 - "$SRC/receipt.json" "$JAR" "$run" "$variant" <<'EOF'
import json, shlex, sys
rec, jar, run, variant = sys.argv[1:5]
cmd = json.load(open(rec))['arms']['on']['command']
i = cmd.index('integrate')
args = cmd[i + 1:]
args = [a for a in args if a != '--gap-prior-ec-namespace-fix']
old = '/'.join(cmd[cmd.index('--batch-manifest') + 1].split('/')[:-1])
args = [a.replace(old, run) for a in args]
if variant == 'no':
    args.append('--no-gap-prior-ec-namespace-fix')
print(' '.join(shlex.quote(a) for a in args))
EOF
)
  printf '%s\n' "$args" > "$run/args.txt"
  eval "set -- $args"
  "$launcher" exec --no-home --no-mount tmp \
    --bind "/project/k10018/gspa-v3:/data/hohndor/gspa-v3:ro" \
    --bind "/project/k10018/sw/sqsh/gapsmith-reference-bacteria-v1.sqsh:/data/hohndor/gspa-v3/gapsmith-reference-bacteria-v1/reference:image-src=/" \
    --bind "$run:$run" --bind "$CTX_ROOT:$CTX_ROOT:ro" \
    --bind "$CONTRACT_ROOT:$CONTRACT_ROOT:ro" --bind "$(dirname "$JAR"):$(dirname "$JAR"):ro" \
    --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro" \
    --bind /usr/bin/time:/usr/bin/time:ro \
    --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin --env LC_ALL=C.UTF-8 --env "TMPDIR=$run/tmp" \
    "$IMAGE" /usr/bin/time -v -o "$run/resources.txt" \
    java -Xmx$HEAP "-Djava.io.tmpdir=$run/tmp" -jar "$JAR" integrate "$@" > "$run/engine.log" 2>&1
  sha256sum "$run"/*.integrated.tsv | tee "$run/output.sha256"
  rm -f "$run"/*.integrated.tsv
done
echo done > "$OUT/$CELL/done.txt"
