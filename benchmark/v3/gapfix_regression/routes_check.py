#!/usr/bin/env python3
"""Route agreement with the gap-prior EC-namespace switch on (plan M6; glue, runs on a Shaheen compute node).

R1 single CLI vs one-genome CLI batch (pathway observation), per genome.
R2 two-genome CLI batch with explicit gap files (gaps_path) vs single CLI with --gaps, per genome.
R3 workflow-config key gapPriorEcNamespaceFix vs CLI flag, first genome, single CLI.
Commands are derived from the archived release `gaps` arm command of each DIAMOND Price cell, JAR swapped to the dev
JAR. Compared: the integrated table (sha256) and the stage ledger without timing keys.
"""
import csv, hashlib, json, subprocess, sys
from pathlib import Path

JAR, OUT, CELLS = sys.argv[1], Path(sys.argv[2]), [int(x) for x in sys.argv[3].split(',')]
SRC = Path('/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/cells')
FLAG = '--gap-prior-ec-namespace-fix'
TIMING = ('elapsed', 'seconds', 'started', 'finished', 'runtime')


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if not any(t in k.lower() for t in TIMING)}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


def ledger(out):
    p = Path(str(out) + '.stages.json')
    if not p.is_file():
        return None
    s = json.dumps(strip(json.loads(p.read_text())), sort_keys=True)
    for d in {str(Path(out).parent)}:
        s = s.replace(d, '<DIR>')
    return hashlib.sha256(s.encode()).hexdigest()


def base(i):
    rec = json.loads((SRC / str(i) / 'receipt.json').read_text())
    cmd = rec['arms']['gaps']['command']
    man = list(csv.DictReader((SRC / str(i) / 'gaps' / 'manifest.tsv').open(), delimiter='\t'))[0]
    j = cmd.index('java')
    java = ['java', '-Xmx16g', '-Djava.io.tmpdir=' + str(OUT / 'tmp'), '-jar', JAR, 'integrate']
    rest = cmd[cmd.index('integrate') + 1:]
    opts, k = {}, 0
    flags = []
    while k < len(rest):
        if k + 1 < len(rest) and not rest[k + 1].startswith('--'):
            opts[rest[k]] = rest[k + 1]; k += 2
        else:
            flags.append(rest[k]); k += 1
    return java, opts, flags, man


def common(opts, flags, d, g, obs=True):
    a = []
    for key in ('--go-owl', '--ec2go', '--pathways', '--modules', '--reasoner-cache', '--reaction-graph', '--reaction-ec-aliases'):
        a += [key, opts[key]]
    if obs:
        a += ['--pathway-observations', opts['--pathway-observations']]
    a += flags + ['--suggestions-out', str(d / f'{g}.suggestions.tsv')]
    return a


def run(cmd, d):
    d.mkdir(parents=True, exist_ok=True)
    with (d / 'engine.log').open('w') as log:
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
    (d / 'command.json').write_text(json.dumps(cmd, indent=1))
    return rc


def single(java, opts, flags, man, d, extra, obs=True):
    g = man['genome_id']; out = d / f'{g}.integrated.tsv'
    cmd = java + ['--genome-id', g, '--claims', man['claims_path'], '--out', str(out), '--taxon', man['taxon'], '--essential-profile', 'bacteria',
                  '--genome-layout', man['genome_layout_path']] + common(opts, flags, d, g, obs) + extra
    return run(cmd, d), out


def batch(java, opts, flags, mans, d, extra, gaps=None, obs=True):
    d.mkdir(parents=True, exist_ok=True)
    hdr = list(mans[0].keys())
    with (d / 'manifest.tsv').open('w') as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter='\t'); w.writeheader()
        for m in mans:
            m = dict(m); m['out_path'] = str(d / f"{m['genome_id']}.integrated.tsv")
            if gaps: m['gaps_path'] = gaps[m['genome_id']]
            w.writerow(m)
    cmd = java + ['--batch-manifest', str(d / 'manifest.tsv'), '--batch-threads', '1'] + common(opts, flags, d, 'batch', obs) + extra
    return run(cmd, d), {m['genome_id']: d / f"{m['genome_id']}.integrated.tsv" for m in mans}


(OUT / 'tmp').mkdir(parents=True, exist_ok=True)
res = {'jar_sha256': sha(JAR), 'R1': {}, 'R2': {}, 'R3': {}}
bases = {i: base(i) for i in CELLS}
gaps = {}
for i in CELLS:
    java, opts, flags, man = bases[i]; g = man['genome_id']
    rc_s, o_s = single(java, opts, flags, man, OUT / 'R1' / g / 'single', [FLAG])
    rc_b, o_b = batch(java, opts, flags, [man], OUT / 'R1' / g / 'batch', [FLAG])
    o_b = o_b[g]
    res['R1'][g] = dict(rc=[rc_s, rc_b], table_identical=rc_s == rc_b == 0 and sha(o_s) == sha(o_b),
                        ledger_identical=ledger(o_s) == ledger(o_b), sha=[sha(o_s) if o_s.is_file() else None, sha(o_b) if o_b.is_file() else None])
    gaps[g] = str(o_b) + '.gaps.jsonl'  # the single CLI writes no derived gap file; the batch run does
# R2: explicit gap files (derived by the engine from the observation, R1 single run)
java, opts, flags, _ = bases[CELLS[0]]
mans = [bases[i][3] for i in CELLS]
rc_b, outs = batch(java, opts, flags, mans, OUT / 'R2' / 'batch', [FLAG], gaps=gaps, obs=False)
for i in CELLS:
    java_i, opts_i, flags_i, man = bases[i]; g = man['genome_id']
    rc_s, o_s = single(java_i, opts_i, flags_i, man, OUT / 'R2' / g / 'single', [FLAG, '--gaps', gaps[g]], obs=False)
    o_b = outs[g]
    res['R2'][g] = dict(rc=[rc_s, rc_b], table_identical=rc_s == rc_b == 0 and sha(o_s) == sha(o_b),
                        ledger_identical=ledger(o_s) == ledger(o_b),
                        explicit_vs_observation_on=sha(o_s) == sha(OUT / 'R1' / g / 'single' / f'{g}.integrated.tsv'))
# R3: workflow-config key vs CLI flag
java, opts, flags, man = bases[CELLS[0]]; g = man['genome_id']; d = OUT / 'R3' / g
d.mkdir(parents=True, exist_ok=True)
cfg = dict(goOwlFile=opts['--go-owl'], ec2goFile=opts['--ec2go'], pathwaysFile=opts['--pathways'], moduleFiles=[opts['--modules']],
           reasonerCacheDir=opts['--reasoner-cache'], reactionGraphFile=opts['--reaction-graph'],
           reactionEcAliasesFile=opts['--reaction-ec-aliases'], pathwayObservationsFile=opts['--pathway-observations'],
           rlcSuggester=True, suggestionsOut=str(d / f'{g}.suggestions.tsv'), claimsFile=man['claims_path'],
           outFile=str(d / f'{g}.integrated.tsv'), genomeId=g, organismTaxon=man['taxon'], essentialProfile='bacteria',
           genomeLayoutFile=man['genome_layout_path'], gapPriorEcNamespaceFix=True)
(d / 'workflow.json').write_text(json.dumps(cfg, indent=1))
rc = run(java + ['--workflow-config', str(d / 'workflow.json')], d)
o = d / f'{g}.integrated.tsv'; ref = OUT / 'R1' / g / 'single' / f'{g}.integrated.tsv'
res['R3'][g] = dict(rc=rc, table_identical=rc == 0 and o.is_file() and sha(o) == sha(ref), ledger_identical=ledger(o) == ledger(ref))
(OUT / 'routes.json').write_text(json.dumps(res, indent=1, sort_keys=True) + '\n')
print(json.dumps(res, indent=1))
for p in OUT.rglob('*.integrated.tsv'):
    p.unlink()
