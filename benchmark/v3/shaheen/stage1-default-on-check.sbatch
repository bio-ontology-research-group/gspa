#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=gspa-s1don-check
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=03:00:00
#SBATCH --no-requeue
#SBATCH --exclude=nid00022,nid00497,nid01033
#SBATCH --output=/scratch/project/k10018/gspa-v3/out/stage1-default-on-v1/slurm/%x-%j.log
# Default-on identity check for the Stage 1 multi-predictor EC conflict ranking fix:
# rerun Price cells (e.g. ec6-12, ec6-0, ec6-9, and context cell 22) with the default-on jar twice:
#   - "default": no stage1 conflict flags (uses new engine defaults: fix=true, structureWeight=0.60, bonus=0.05)
#   - "no":      --no-stage1-conflict-ranking-fix
# Compare byte-for-byte with /scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1/main/cells/$CELL
# (integrated table sha256 against receipt.json arms.on / arms.off output_sha256, every sidecar file in
# $SRC/{on,off}/, and normalized stage ledger against receipt.json arms.{on,off}.stages).
# Expect: default == regression on, no == regression off, in every file.
#
# Usage on Shaheen (after staging jar and running `lfs setstripe -p bandwidth` on $OUT):
#   OUT=/scratch/project/k10018/gspa-v3/out/stage1-default-on-v1
#   JAR=$OUT/engine/gspa-3.1.0-dev.jar
#   SHA=<expect_jar_sha256>
#   for c in ec6-12 ec6-0 ec6-9 22; do
#     sbatch --job-name=gspa-s1don-$c --export=ALL,CELL=$c,JAR=$JAR,EXPECT_JAR_SHA256=$SHA \
#       benchmark/v3/shaheen/stage1-default-on-check.sbatch
#   done
set -euo pipefail
CELL=${CELL:?}
JAR=${JAR:?}
EXPECT_JAR_SHA256=${EXPECT_JAR_SHA256:?}
HEAP=${HEAP:-96g}
OUT=${OUT:-/scratch/project/k10018/gspa-v3/out/stage1-default-on-v1}
S1_ROOT=${S1_ROOT:-/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1}
SRC=$S1_ROOT/main/cells/$CELL
FSROOT=/scratch/project/k10018/gspa-v3/shared/arm-fs-d04c9e11ee64db47
IMAGE=/project/k10018/sw/images/debian-trixie
CTX_SCRATCH=/scratch/project/k10018/gspa-v3/out/price-context-v1
CTX_LIVE=/project/k10018/gspa-v3/live-inputs/price-context-v1
CONTRACT_LIVE=/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1

echo "$EXPECT_JAR_SHA256  $JAR" | sha256sum -c -
unset JAVA_TOOL_OPTIONS JDK_JAVA_OPTIONS _JAVA_OPTIONS
module load singularity
launcher=$(readlink -f "$(command -v singularity)")
mkdir -p "$OUT/$CELL"
printf 'cell\tgenome\tpredictor\tsplit\tvariant\toutput_sha256\texpected_arm\texpected_sha256\tmatch\tsidecars_match\tledger_match\twall\tmax_rss_gb\n' > "$OUT/$CELL/check.tsv"

ctx_binds=()
if [ -d "$CTX_SCRATCH" ]; then
  ctx_binds+=(--bind "$CTX_SCRATCH:$CTX_SCRATCH:ro")
elif [ -d "$CTX_LIVE" ]; then
  ctx_binds+=(--bind "$CTX_LIVE:$CTX_SCRATCH:ro")
fi
[ -d "$CTX_LIVE" ] && ctx_binds+=(--bind "$CTX_LIVE:$CTX_LIVE:ro")
[ -d "$CONTRACT_LIVE" ] && ctx_binds+=(--bind "$CONTRACT_LIVE:$CONTRACT_LIVE:ro")

for variant in default no; do
  run=$OUT/$CELL/$variant
  mkdir -p "$run/tmp"
  # manifest: same row as the stage1-conflict-ranking on arm, output path moved here
  awk -F'\t' -v OFS='\t' -v out="$run" 'NR==1{print;next}{n=split($3,p,"/"); $3=out"/"p[n]; print}' "$SRC/on/manifest.tsv" > "$run/manifest.tsv"
  args=$(python3 - "$SRC/receipt.json" "$JAR" "$run" "$variant" <<'EOF'
import json, shlex, sys
rec, jar, run, variant = sys.argv[1:5]
STAGE1_SEQ = [
    '--stage1-conflict-ranking-fix',
    '--stage1-conflict-structure-weight', '0.60',
    '--stage1-conflict-second-opinion-bonus', '0.05',
]
cmd = json.load(open(rec))['arms']['on']['command']
i = cmd.index('integrate')
args = cmd[i + 1:]
if args[-len(STAGE1_SEQ):] != STAGE1_SEQ:
    raise SystemExit(f'Expected trailing stage1 flags {STAGE1_SEQ}, got {args[-len(STAGE1_SEQ):]}')
args = args[:-len(STAGE1_SEQ)]
old = '/'.join(cmd[cmd.index('--batch-manifest') + 1].split('/')[:-1])
args = [a.replace(old, run) for a in args]
if variant == 'no':
    args.append('--no-stage1-conflict-ranking-fix')
print(' '.join(shlex.quote(a) for a in args))
EOF
)
  printf '%s\n' "$args" > "$run/args.txt"
  eval "set -- $args"
  "$launcher" exec --no-home --no-mount tmp \
    --bind /project/k10018/sw/sqsh/gspa-tools.sqsh:/project/k10018/sw/envs/gspa-tools:image-src=/ \
    --bind "/project/k10018/gspa-v3:/data/hohndor/gspa-v3:ro" \
    --bind "/project/k10018/sw/sqsh/gapsmith-reference-bacteria-v1.sqsh:/data/hohndor/gspa-v3/gapsmith-reference-bacteria-v1/reference:image-src=/" \
    --bind "$run:$run" \
    --bind "$S1_ROOT:$S1_ROOT:ro" \
    "${ctx_binds[@]}" \
    --bind "$(dirname "$JAR"):$(dirname "$JAR"):ro" \
    --bind "$FSROOT/usr/lib/jvm/java-21-openjdk-amd64:/usr/lib/jvm/java-21-openjdk-amd64:ro" \
    --bind /usr/bin/time:/usr/bin/time:ro \
    --env PATH=/usr/lib/jvm/java-21-openjdk-amd64/bin:/usr/bin:/bin --env LC_ALL=C.UTF-8 --env "TMPDIR=$run/tmp" \
    "$IMAGE" /usr/bin/time -v -o "$run/resources.txt" \
    java -Xmx$HEAP "-Djava.io.tmpdir=$run/tmp" -jar "$JAR" integrate "$@" > "$run/engine.log" 2>&1
  sha256sum "$run"/*.integrated.tsv | tee "$run/output.sha256"
  python3 - "$CELL" "$variant" "$SRC" "$run" "$EXPECT_JAR_SHA256" "${SLURM_JOB_ID:-local}" >> "$OUT/$CELL/check.tsv" <<'EOF'
import hashlib, json, pathlib, re, sys
cell, variant, src_s, run_s, jar_sha, job_id = sys.argv[1:7]
src = pathlib.Path(src_s)
run = pathlib.Path(run_s)
rec = json.load((src / 'receipt.json').open(encoding='utf-8'))
exp_arm = 'on' if variant == 'default' else 'off'
exp_rec = rec['arms'][exp_arm]
exp_sha = exp_rec['output_sha256']
out_sha = (run / 'output.sha256').read_text(encoding='utf-8').split()[0]
match = 'yes' if out_sha == exp_sha else 'no'

asm = rec['cell']['assembly']
pred = rec['cell'].get('predictor', 'ec6' if str(cell).startswith('ec6') else 'context')
SELECTION = {
    'GCF_000327065.1', 'GCF_000698265.1', 'GCF_001307155.1',
    'GCF_001307275.1', 'GCF_001440325.1', 'GCF_001623525.1', 'GCF_001625455.1',
}
split = 'selection' if asm in SELECTION else 'held_out'

def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()

sidecar_Suffixes = [
    '.integrated.tsv.gap-context.json',
    '.integrated.tsv.gaps.jsonl',
    '.integrated.tsv.operon-ec-prior.json',
    '.integrated.tsv.quality.json',
    '.integrated.tsv.suggestions.tsv',
]
sidecars = {}
all_sidecars_match = True
for suf in sidecar_Suffixes:
    fname = f'{asm}{suf}'
    p_src = src / exp_arm / fname
    p_run = run / fname
    if p_src.is_file() or p_run.is_file():
        s_src = sha256_file(p_src) if p_src.is_file() else 'MISSING'
        s_run = sha256_file(p_run) if p_run.is_file() else 'MISSING'
        ok = (s_src == s_run)
        all_sidecars_match = all_sidecars_match and ok
        sidecars[fname] = {'expected_sha256': s_src, 'actual_sha256': s_run, 'match': ok}

def norm_stages(stages):
    out = []
    for st in stages:
        d = {k: v for k, v in st.items() if not isinstance(v, (list, dict)) and k != 'elapsed_seconds'}
        out.append(d)
    return out

stages_file = run / f'{asm}.integrated.tsv.stages.json'
actual_stages = json.loads(stages_file.read_text(encoding='utf-8'))['stages']
ledger_ok = (norm_stages(actual_stages) == norm_stages(exp_rec['stages']))

res_txt = (run / 'resources.txt').read_text(encoding='utf-8')
m_wall = re.search(r'Elapsed \(wall clock\) time \([^)]*\):\s*(\S+)', res_txt)
wall = m_wall.group(1) if m_wall else ''
m_rss = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', res_txt)
rss_kb = int(m_rss.group(1)) if m_rss else 0
rss_gb = f'{rss_kb / (1024 * 1024):.1f}' if rss_kb else ''

v_receipt = {
    'cell': cell,
    'assembly': asm,
    'predictor': pred,
    'split': split,
    'variant': variant,
    'expected_arm': exp_arm,
    'job_id': job_id,
    'jar_sha256': jar_sha,
    'regression_jar_sha256': exp_rec['jar_sha256'],
    'output_sha256': out_sha,
    'expected_sha256': exp_sha,
    'match': out_sha == exp_sha,
    'sidecars_match': all_sidecars_match,
    'sidecars': sidecars,
    'ledger_match': ledger_ok,
    'wall': wall,
    'max_rss_kb': rss_kb,
    'max_rss_gb': float(rss_gb) if rss_gb else None,
}
(run / 'variant_receipt.json').write_text(json.dumps(v_receipt, indent=2, sort_keys=True) + '\n', encoding='utf-8')

print('\t'.join([
    str(cell), asm, pred, split, variant, out_sha, exp_arm, exp_sha,
    match, 'yes' if all_sidecars_match else 'no', 'yes' if ledger_ok else 'no',
    wall, rss_gb
]))
EOF
  rm -f "$run"/*.integrated.tsv "$run"/*.integrated.tsv.stages.json
  rm -rf "$run/tmp"
done

python3 - "$OUT/$CELL" <<'EOF'
import json, pathlib, sys
cdir = pathlib.Path(sys.argv[1])
variants = {}
for v in ('default', 'no'):
    vp = cdir / v / 'variant_receipt.json'
    if vp.is_file():
        variants[v] = json.loads(vp.read_text(encoding='utf-8'))
first = next(iter(variants.values()), {})
receipt = {
    'schema': 'gspa.stage1-default-on-check/1',
    'cell': first.get('cell'),
    'assembly': first.get('assembly'),
    'predictor': first.get('predictor'),
    'split': first.get('split'),
    'job_id': first.get('job_id'),
    'jar_sha256': first.get('jar_sha256'),
    'regression_jar_sha256': first.get('regression_jar_sha256'),
    'all_match': all(v.get('match') and v.get('sidecars_match') and v.get('ledger_match') for v in variants.values()),
    'variants': variants,
}
(cdir / 'receipt.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n', encoding='utf-8')
EOF

cat "$OUT/$CELL/check.tsv"
echo done > "$OUT/$CELL/done.txt"
