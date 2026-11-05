#!/usr/bin/env python3
"""Route agreement with the operon EC prior ON (plan M6; runs on a Shaheen compute node).

R1: single CLI vs one-genome CLI batch (pathway observation), per genome (two Price DIAMOND genomes).
R3: workflow-config keys (`OPERON_WORKFLOW_KEYS`) vs CLI flags (`OPERON_FLAGS`), first genome, single CLI.
Commands are derived from the archived release `gaps` arm command of each DIAMOND Price cell, JAR swapped
to the candidate JAR.
Compared: integrated table (sha256), stage ledger without timing keys, gap report (`.gap-context.json`),
and operon report (`.operon-ec-prior.json`).
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from operon_regression.cohort import OPERON_WORKFLOW_KEYS  # noqa: E402
from operon_regression.run_cell import OPERON_FLAGS  # noqa: E402

DEFAULT_SRC = Path('/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/cells')
TIMING = ('elapsed', 'seconds', 'started', 'finished', 'runtime')


def sha(p: Path | str | None) -> str | None:
    if p is None:
        return None
    path = Path(p)
    if not path.is_file():
        return None
    return hashlib.sha256(path.read_bytes()).hexdigest()


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if not any(t in k.lower() for t in TIMING)}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


def ledger(out: Path | str) -> str | None:
    p = Path(str(out) + '.stages.json')
    if not p.is_file():
        return None
    s = json.dumps(strip(json.loads(p.read_text(encoding='utf-8'))), sort_keys=True)
    for d in {str(Path(out).parent)}:
        s = s.replace(d, '<DIR>')
    return hashlib.sha256(s.encode('utf-8')).hexdigest()


def base(i: int, jar: str, out: Path, src: Path = DEFAULT_SRC):
    rec = json.loads((src / str(i) / 'receipt.json').read_text(encoding='utf-8'))
    cmd = rec['arms']['gaps']['command']
    with (src / str(i) / 'gaps' / 'manifest.tsv').open(encoding='utf-8') as fh:
        man = list(csv.DictReader(fh, delimiter='\t'))[0]
    java = ['java', '-Xmx16g', '-Djava.io.tmpdir=' + str(out / 'tmp'), '-jar', str(jar), 'integrate']
    rest = cmd[cmd.index('integrate') + 1 :]
    opts: dict[str, str] = {}
    flags: list[str] = []
    k = 0
    while k < len(rest):
        if k + 1 < len(rest) and not rest[k + 1].startswith('--'):
            opts[rest[k]] = rest[k + 1]
            k += 2
        else:
            flags.append(rest[k])
            k += 1
    return java, opts, flags, man


def common(opts: dict[str, str], flags: list[str], d: Path, g: str, obs: bool = True) -> list[str]:
    a: list[str] = []
    for key in (
        '--go-owl',
        '--ec2go',
        '--pathways',
        '--modules',
        '--reasoner-cache',
        '--reaction-graph',
        '--reaction-ec-aliases',
    ):
        a += [key, opts[key]]
    if obs:
        a += ['--pathway-observations', opts['--pathway-observations']]
    a += flags + ['--suggestions-out', str(d / f'{g}.suggestions.tsv')]
    return a


def run(cmd: list[str], d: Path) -> int:
    d.mkdir(parents=True, exist_ok=True)
    with (d / 'engine.log').open('w', encoding='utf-8') as log:
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
    (d / 'command.json').write_text(json.dumps(cmd, indent=1) + '\n', encoding='utf-8')
    return rc


def single(
    java: list[str],
    opts: dict[str, str],
    flags: list[str],
    man: dict[str, str],
    d: Path,
    extra: list[str],
    obs: bool = True,
) -> tuple[int, Path]:
    g = man['genome_id']
    out = d / f'{g}.integrated.tsv'
    cmd = (
        java
        + [
            '--genome-id',
            g,
            '--claims',
            man['claims_path'],
            '--out',
            str(out),
            '--taxon',
            man['taxon'],
            '--essential-profile',
            'bacteria',
            '--genome-layout',
            man['genome_layout_path'],
        ]
        + common(opts, flags, d, g, obs)
        + list(extra)
    )
    return run(cmd, d), out


def batch(
    java: list[str],
    opts: dict[str, str],
    flags: list[str],
    mans: list[dict[str, str]],
    d: Path,
    extra: list[str],
    gaps: dict[str, str] | None = None,
    obs: bool = True,
) -> tuple[int, dict[str, Path]]:
    d.mkdir(parents=True, exist_ok=True)
    hdr = list(mans[0].keys())
    with (d / 'manifest.tsv').open('w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter='\t')
        w.writeheader()
        for m in mans:
            m_row = dict(m)
            m_row['out_path'] = str(d / f"{m['genome_id']}.integrated.tsv")
            if gaps:
                m_row['gaps_path'] = gaps[m['genome_id']]
            w.writerow(m_row)
    cmd = (
        java
        + ['--batch-manifest', str(d / 'manifest.tsv'), '--batch-threads', '1']
        + common(opts, flags, d, 'batch', obs)
        + list(extra)
    )
    return run(cmd, d), {m['genome_id']: d / f"{m['genome_id']}.integrated.tsv" for m in mans}


def compare_route_outputs(out_a: Path, out_b: Path, rc_a: int, rc_b: int) -> dict:
    sha_a = sha(out_a)
    sha_b = sha(out_b)
    led_a = ledger(out_a)
    led_b = ledger(out_b)
    gap_a = sha(f'{out_a}.gap-context.json')
    gap_b = sha(f'{out_b}.gap-context.json')
    op_a = sha(f'{out_a}.operon-ec-prior.json')
    op_b = sha(f'{out_b}.operon-ec-prior.json')

    table_eq = rc_a == 0 and rc_b == 0 and sha_a is not None and sha_a == sha_b
    ledger_eq = led_a is not None and led_a == led_b
    gap_eq = gap_a is not None and gap_a == gap_b
    operon_eq = op_a is not None and op_a == op_b
    return {
        'rc': [rc_a, rc_b],
        'table_identical': table_eq,
        'ledger_identical': ledger_eq,
        'gap_report_identical': gap_eq,
        'operon_report_identical': operon_eq,
        'all_ok': table_eq and ledger_eq and gap_eq and operon_eq,
        'sha': [sha_a, sha_b],
        'gap_report_sha': [gap_a, gap_b],
        'operon_report_sha': [op_a, op_b],
    }


def build_r3_workflow_config(
    opts: dict[str, str],
    man: dict[str, str],
    d: Path,
) -> dict:
    g = man['genome_id']
    return {
        'goOwlFile': opts['--go-owl'],
        'ec2goFile': opts['--ec2go'],
        'pathwaysFile': opts['--pathways'],
        'moduleFiles': [opts['--modules']],
        'reasonerCacheDir': opts['--reasoner-cache'],
        'reactionGraphFile': opts['--reaction-graph'],
        'reactionEcAliasesFile': opts['--reaction-ec-aliases'],
        'pathwayObservationsFile': opts['--pathway-observations'],
        'rlcSuggester': True,
        'suggestionsOut': str(d / f'{g}.suggestions.tsv'),
        'claimsFile': man['claims_path'],
        'outFile': str(d / f'{g}.integrated.tsv'),
        'genomeId': g,
        'organismTaxon': man['taxon'],
        'essentialProfile': 'bacteria',
        'genomeLayoutFile': man['genome_layout_path'],
        **OPERON_WORKFLOW_KEYS,
    }


def run_routes_check(
    jar: Path | str,
    out: Path | str,
    cells: list[int],
    src: Path | str = DEFAULT_SRC,
) -> dict:
    jar_str = str(jar)
    out_dir = Path(out)
    src_dir = Path(src)
    (out_dir / 'tmp').mkdir(parents=True, exist_ok=True)

    res: dict = {
        'schema': 'gspa.operon-regression-routes/1',
        'jar_sha256': sha(jar_str),
        'R1': {},
        'R3': {},
    }
    bases = {i: base(i, jar_str, out_dir, src_dir) for i in cells}

    # R1: single CLI vs one-genome CLI batch with OPERON_FLAGS
    for i in cells:
        java, opts, flags, man = bases[i]
        g = man['genome_id']
        rc_s, o_s = single(java, opts, flags, man, out_dir / 'R1' / g / 'single', OPERON_FLAGS)
        rc_b, o_b_map = batch(java, opts, flags, [man], out_dir / 'R1' / g / 'batch', OPERON_FLAGS)
        o_b = o_b_map[g]
        res['R1'][g] = compare_route_outputs(o_s, o_b, rc_s, rc_b)

    # R3: workflow-config keys (OPERON_WORKFLOW_KEYS) vs CLI flags (OPERON_FLAGS) on first genome
    java, opts, _flags, man = bases[cells[0]]
    g = man['genome_id']
    d = out_dir / 'R3' / g
    d.mkdir(parents=True, exist_ok=True)
    cfg = build_r3_workflow_config(opts, man, d)
    (d / 'workflow.json').write_text(json.dumps(cfg, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    rc_wf = run(java + ['--workflow-config', str(d / 'workflow.json')], d)
    o_wf = d / f'{g}.integrated.tsv'
    ref_cli = out_dir / 'R1' / g / 'single' / f'{g}.integrated.tsv'
    res['R3'][g] = compare_route_outputs(o_wf, ref_cli, rc_wf, 0)

    r1_ok = all(v['all_ok'] for v in res['R1'].values())
    r3_ok = all(v['all_ok'] for v in res['R3'].values())
    res['r1_all_ok'] = r1_ok
    res['r3_all_ok'] = r3_ok
    res['all_ok'] = r1_ok and r3_ok

    (out_dir / 'routes.json').write_text(json.dumps(res, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    print(json.dumps(res, indent=1, sort_keys=True))
    for p in out_dir.rglob('*.integrated.tsv'):
        p.unlink()
    return res


def main(argv: list[str] | None = None) -> int:
    args = argv if argv is not None else sys.argv[1:]
    if len(args) < 2:
        print('Usage: routes_check.py <JAR> <OUT_DIR> [CELLS=0,1]', file=sys.stderr)
        return 2
    jar = args[0]
    out = Path(args[1])
    cells = [int(x) for x in (args[2] if len(args) >= 3 else '0,1').split(',') if x.strip()]
    src = Path(os.environ.get('ROUTES_SRC', str(DEFAULT_SRC)))
    res = run_routes_check(jar, out, cells, src=src)
    return 0 if res['all_ok'] else 1


if __name__ == '__main__':
    sys.exit(main())
