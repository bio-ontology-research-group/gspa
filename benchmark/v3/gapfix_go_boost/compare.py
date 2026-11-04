#!/usr/bin/env python3
"""Comparisons for the gap-prior GO-image boost (plan: benchmark/v3/results/gapfix-go-boost-v1/PLAN.md).

Subcommands
  derive   Rebuild "v1 on vs new on" pair folders from the two runs' off-relative pair files. Off is
           byte-identical in both runs, so a row absent from a run's changed.tsv.gz carries the off score. The output
           tree mirrors the input (cells/<cell>/pair-off-on, cohort/<cs>/<genome>/pair-off-on) with score_a = v1 on and
           score_b = new on, so benchmark/v3/gapfix_regression/evaluate.py runs on it unchanged.
  go       Genome-wide call accounting per claim set from changed.tsv.gz of both runs: GO and EC calls at >= 0.5
           lost/gained vs off, restored (lost in v1 on, called in new on), still lost, newly added.
  identity Off-arm and on-arm integrated-table hashes vs release / v1 from receipts.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import shutil
from collections import defaultdict
from pathlib import Path

CALL = 0.5
PRED = {'clean': 'CLEAN', 'graphec': 'GraphEC', 'dpz': 'DeepProZyme', 'mapred': 'MAPred', 'enzbert': 'EnzBERT',
        'topec': 'TopEC', 'diamond': 'DIAMOND'}


def read_tsv_gz(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with gzip.open(path, 'rt', encoding='utf-8') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def write_tsv_gz(path: Path, cols: list[str], rows: list[dict]) -> None:
    with gzip.open(path, 'wt', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def row_key(r: dict) -> tuple:
    return (r['protein_id'], r['type'], r['function_id'], r.get('go_aspect', ''))


def three_way(v1_pair: Path, new_pair: Path) -> dict[tuple, tuple[float, float, float]]:
    """key -> (off, v1on, newon) for every row changed in either run."""
    v1 = {row_key(r): r for r in read_tsv_gz(v1_pair / 'changed.tsv.gz')}
    nw = {row_key(r): r for r in read_tsv_gz(new_pair / 'changed.tsv.gz')}
    out = {}
    for k in set(v1) | set(nw):
        src = v1.get(k) or nw.get(k)
        off = float(src['score_a'])
        a = float(v1[k]['score_b']) if k in v1 else off
        b = float(nw[k]['score_b']) if k in nw else off
        out[k] = (off, a, b)
    return out


def derive_pair(v1_pair: Path, new_pair: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    cols = ['protein_id', 'type', 'function_id', 'go_aspect', 'score_a', 'score_b']
    # labelled: same row set in both runs (labelled proteins); a = v1 on, b = new on
    v1l = read_tsv_gz(v1_pair / 'labelled.tsv.gz')
    nwl = {}
    for r in read_tsv_gz(new_pair / 'labelled.tsv.gz'):
        nwl.setdefault(row_key(r), []).append(r)
    lab = []
    for r in v1l:
        k = row_key(r)
        n = nwl[k].pop(0)
        if n['score_a'] != r['score_a']:
            raise ValueError(f'off score differs for {k} in {new_pair}')
        lab.append({**{c: r.get(c, '') for c in cols}, 'score_a': r['score_b'], 'score_b': n['score_b']})
    if any(v for v in nwl.values()):
        raise ValueError(f'labelled row sets differ: {new_pair}')
    write_tsv_gz(out / 'labelled.tsv.gz', cols, lab)
    # ec_top
    v1t = {r['function_id']: r for r in read_tsv_gz(v1_pair / 'ec_top.tsv.gz')}
    nwt = {r['function_id']: r for r in read_tsv_gz(new_pair / 'ec_top.tsv.gz')}
    if set(v1t) != set(nwt):
        raise ValueError(f'ec_top function sets differ: {new_pair}')
    tcols = ['function_id', 'max_a', 'n_top_a', 'top_a', 'max_b', 'n_top_b', 'top_b']
    trows = [{'function_id': f, 'max_a': v1t[f]['max_b'], 'n_top_a': v1t[f]['n_top_b'], 'top_a': v1t[f]['top_b'],
              'max_b': nwt[f]['max_b'], 'n_top_b': nwt[f]['n_top_b'], 'top_b': nwt[f]['top_b']} for f in v1t]
    write_tsv_gz(out / 'ec_top.tsv.gz', tcols, trows)
    # changed rows and pair.json
    tw = three_way(v1_pair, new_pair)
    chg = [{'protein_id': k[0], 'type': k[1], 'function_id': k[2], 'go_aspect': k[3], 'score_a': a, 'score_b': b}
           for k, (_, a, b) in sorted(tw.items()) if a != b]
    write_tsv_gz(out / 'changed.tsv.gz', cols, chg)
    pv1 = json.loads((v1_pair / 'pair.json').read_text())
    pnw = json.loads((new_pair / 'pair.json').read_text())
    by = lambda: defaultdict(int)  # noqa: E731
    gained, lost, changed, up, down = by(), by(), by(), by(), by()
    calls = defaultdict(lambda: [False, False, ''])  # (p,t,f) -> [call_a, call_b, type]
    for (p, t, f, _), (_, a, b) in tw.items():
        c = calls[(p, t, f)]
        c[0] |= a >= CALL
        c[1] |= b >= CALL
        c[2] = t
        if a != b:
            changed[t] += 1
            (up if b > a else down)[t] += 1
    for ca, cb, t in calls.values():
        if cb and not ca:
            gained[t] += 1
        if ca and not cb:
            lost[t] += 1
    pj = {
        'schema': 'gspa.gapfix-go-boost-derived-pair/1',
        'note': 'a = v1 on, b = new on; rebuilt from off-relative pair files (off byte-identical in both runs)',
        'rows': pnw.get('rows'), 'rows_by_type': pnw.get('rows_by_type'),
        'calls_a_by_type': pv1.get('calls_b_by_type'), 'calls_b_by_type': pnw.get('calls_b_by_type'),
        'gained_calls_by_type': dict(gained), 'lost_calls_by_type': dict(lost),
        'changed_rows': len(chg), 'changed_rows_by_type': dict(changed),
        'changed_proteins': len({r['protein_id'] for r in chg}),
        'score_up_by_type': dict(up), 'score_down_by_type': dict(down),
        'sha256_a': pv1.get('sha256_b'), 'sha256_b': pnw.get('sha256_b'),
        'identical': pv1.get('sha256_b') == pnw.get('sha256_b'),
    }
    (out / 'pair.json').write_text(json.dumps(pj, indent=1, sort_keys=True) + '\n')


def cmd_derive(a) -> int:
    n = 0
    for rec in sorted((a.new / 'cells').glob('*/receipt.json')):
        cell = rec.parent.name
        v1p, nwp = a.v1 / 'cells' / cell / 'pair-off-on', rec.parent / 'pair-off-on'
        if not (v1p / 'pair.json').is_file() or not (nwp / 'pair.json').is_file():
            continue
        dst = a.out / 'cells' / cell
        dst.mkdir(parents=True, exist_ok=True)
        shutil.copy(rec, dst / 'receipt.json')
        derive_pair(v1p, nwp, dst / 'pair-off-on')
        n += 1
    for cs_dir in sorted((a.new / 'cohort').glob('*')) if (a.new / 'cohort').is_dir() else []:
        if not cs_dir.is_dir():
            continue
        for f in cs_dir.glob('*.json'):
            (a.out / 'cohort' / cs_dir.name).mkdir(parents=True, exist_ok=True)
            shutil.copy(f, a.out / 'cohort' / cs_dir.name / f.name)
        for arm in ('rel', 'off', 'on'):
            if (cs_dir / arm).is_dir():
                shutil.copytree(cs_dir / arm, a.out / 'cohort' / cs_dir.name / arm, dirs_exist_ok=True)
        for gp in sorted(cs_dir.glob('*/pair-off-on')):
            v1p = a.v1 / 'cohort' / cs_dir.name / gp.parent.name / 'pair-off-on'
            if (v1p / 'pair.json').is_file():
                derive_pair(v1p, gp, a.out / 'cohort' / cs_dir.name / gp.parent.name / 'pair-off-on')
                n += 1
    print(f'derived {n} pair folders')
    return 0


def go_counts(v1_pair: Path, new_pair: Path) -> dict:
    tw = three_way(v1_pair, new_pair)
    st = defaultdict(lambda: [False, False, False])
    for (p, t, f, _), (o, a, b) in tw.items():
        s = st[(p, t, f)]
        s[0] |= o >= CALL
        s[1] |= a >= CALL
        s[2] |= b >= CALL
    out = defaultdict(int)
    for (p, t, f), (o, a, b) in st.items():
        out[f'{t}_lost_v1'] += o and not a
        out[f'{t}_gained_v1'] += a and not o
        out[f'{t}_lost_new'] += o and not b
        out[f'{t}_gained_new'] += b and not o
        out[f'{t}_restored'] += o and not a and b
        out[f'{t}_still_lost'] += o and not a and not b
        out[f'{t}_lost_new_only'] += o and a and not b
        out[f'{t}_newly_added'] += b and not o and not a
        out[f'{t}_v1_gain_dropped'] += a and not o and not b
    return out


def cmd_go(a) -> int:
    agg: dict[str, dict] = defaultdict(lambda: defaultdict(int))
    pairs = []
    for rec in sorted((a.new / 'cells').glob('*/receipt.json')):
        d = json.loads(rec.read_text())
        cs = PRED.get(d['cell'].get('predictor'), d['cell'].get('predictor')) if d.get('source') == 'context' else 'DIAMOND'
        pairs.append((cs, a.v1 / 'cells' / rec.parent.name / 'pair-off-on', rec.parent / 'pair-off-on'))
    for gp in sorted((a.new / 'cohort').glob('*/*/pair-off-on')) if (a.new / 'cohort').is_dir() else []:
        cs_name = gp.parent.parent.name
        pairs.append((f'Cohort {cs_name}', a.v1 / 'cohort' / cs_name / gp.parent.name / 'pair-off-on', gp))
    for cs, v1p, nwp in pairs:
        if not (v1p / 'pair.json').is_file() or not (nwp / 'pair.json').is_file():
            agg[cs]['missing'] += 1
            continue
        agg[cs]['genomes'] += 1
        for k, v in go_counts(v1p, nwp).items():
            agg[cs][k] += v
    keys = ['genomes'] + [f'{t}_{m}' for t in ('GO', 'EC') for m in (
        'lost_v1', 'lost_new', 'restored', 'still_lost', 'lost_new_only', 'gained_v1', 'gained_new', 'newly_added',
        'v1_gain_dropped')]
    rows = [{'claim_set': cs, **{k: agg[cs].get(k, 0) for k in keys}} for cs in agg]
    a.out.mkdir(parents=True, exist_ok=True)
    with (a.out / 'calls_go_ec.tsv').open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['claim_set'] + keys, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)
    return 0


def cmd_identity(a) -> int:
    rows = []
    for rec in sorted((a.new / 'cells').glob('*/receipt.json')):
        d = json.loads(rec.read_text())
        v1r = a.v1 / 'cells' / rec.parent.name / 'receipt.json'
        v1 = json.loads(v1r.read_text()) if v1r.is_file() else {}
        arms = d.get('arms', {})
        rows.append({
            'cell': rec.parent.name,
            'claim_set': PRED.get(d['cell'].get('predictor'), 'DIAMOND') if d.get('source') == 'context' else 'DIAMOND',
            'genome': d['cell'].get('assembly'),
            'status': d.get('status'),
            'off_release_identical': arms.get('off', {}).get('release_identical'),
            'off_identical_to_v1': arms.get('off', {}).get('output_sha256') == v1.get('arms', {}).get('off', {}).get('output_sha256'),
            'on_identical_to_v1_on': arms.get('on', {}).get('output_sha256') == v1.get('arms', {}).get('on', {}).get('output_sha256'),
        })
    a.out.mkdir(parents=True, exist_ok=True)
    with (a.out / 'identity.tsv').open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    s = defaultdict(lambda: defaultdict(int))
    for r in rows:
        x = s[r['claim_set']]
        x['cells'] += 1
        x['complete'] += r['status'] == 'complete'
        x['off_release_identical'] += r['off_release_identical'] is True
        x['off_identical_to_v1'] += r['off_identical_to_v1']
        x['on_identical_to_v1_on'] += r['on_identical_to_v1_on']
    print(json.dumps(s, indent=1))
    (a.out / 'identity_summary.json').write_text(json.dumps(s, indent=1, sort_keys=True) + '\n')
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name in ('derive', 'go', 'identity'):
        p = sub.add_parser(name)
        p.add_argument('--v1', type=Path, required=True, help='gapfix-regression-v1 results (cells/, cohort/)')
        p.add_argument('--new', type=Path, required=True, help='this run (cells/, cohort/)')
        p.add_argument('--out', type=Path, required=True)
    a = ap.parse_args(argv)
    return {'derive': cmd_derive, 'go': cmd_go, 'identity': cmd_identity}[a.cmd](a)


if __name__ == '__main__':
    raise SystemExit(main())
