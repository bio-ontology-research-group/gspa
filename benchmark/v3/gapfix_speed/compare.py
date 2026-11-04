#!/usr/bin/env python3
"""Byte-identity and timing comparison of the gap-prior speed fix against the gapfix-regression-v1 run.

Inputs are the per-cell receipts written by benchmark/v3/gapfix_regression/run_cell.py:
  --v1      benchmark/v3/results/gapfix-regression-v1          (cells/ and timing/cells/)
  --new     local copy of /scratch/project/k10018/gspa-v3/out/gapfix-speed-v1 receipts (main/cells, timing/cells)
Writes identity.tsv, timing.tsv and summary.json to --out.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

PRED_NAMES = {'clean': 'CLEAN', 'graphec': 'GraphEC', 'dpz': 'DeepProZyme', 'mapred': 'MAPred',
              'enzbert': 'EnzBERT', 'topec': 'TopEC'}


def load(path: Path) -> dict | None:
    return json.loads(path.read_text(encoding='utf-8')) if path.is_file() else None


def ei_seconds(arm: dict) -> float | None:
    for s in arm.get('stages') or []:
        if s.get('name') == 'evidence_integration':
            return s.get('elapsed_seconds')
    return None


def identity(v1_cells: Path, new_cells: Path, indices: list[int]) -> tuple[list[dict], dict]:
    rows = []
    for i in indices:
        old = load(v1_cells / f'context-{i}' / 'receipt.json')
        new = load(new_cells / f'context-{i}' / 'receipt.json')
        row = {'index': i}
        if old:
            row.update(predictor=PRED_NAMES.get(old['cell']['predictor'], old['cell']['predictor']),
                       genome=old['cell']['assembly'], claims=old['cell']['claims'])
        for arm in ('off', 'on'):
            o = (old or {}).get('arms', {}).get(arm, {})
            n = (new or {}).get('arms', {}).get(arm, {})
            row[f'{arm}_v1_sha256'] = o.get('output_sha256')
            row[f'{arm}_new_sha256'] = n.get('output_sha256')
            row[f'{arm}_rc'] = n.get('returncode')
            row[f'{arm}_identical_to_v1'] = bool(o.get('output_sha256')) and o.get('output_sha256') == n.get('output_sha256')
        off_new = (new or {}).get('arms', {}).get('off', {})
        row['off_identical_to_release'] = off_new.get('release_identical')
        row['status'] = (new or {}).get('status')
        rows.append(row)
    summary = {
        'cells': len(indices),
        'cells_with_new_receipt': sum(1 for r in rows if r['status'] is not None),
        'on_identical_to_v1_on': sum(1 for r in rows if r['on_identical_to_v1']),
        'off_identical_to_v1_off': sum(1 for r in rows if r['off_identical_to_v1']),
        'off_identical_to_release': sum(1 for r in rows if r['off_identical_to_release'] is True),
    }
    by_pred: dict[str, dict] = {}
    for r in rows:
        p = by_pred.setdefault(r.get('predictor', '?'), {'cells': 0, 'on_identical': 0, 'off_identical_release': 0})
        p['cells'] += 1
        p['on_identical'] += int(r['on_identical_to_v1'])
        p['off_identical_release'] += int(r['off_identical_to_release'] is True)
    summary['by_predictor'] = by_pred
    return rows, summary


def timing(v1_cells: Path, new_cells: Path, indices: list[int]) -> list[dict]:
    rows = []
    for i in indices:
        old = load(v1_cells / f'context-{i}' / 'receipt.json') or {}
        new = load(new_cells / f'context-{i}' / 'receipt.json') or {}
        cell = (old or new).get('cell', {})
        row = {'index': i, 'predictor': PRED_NAMES.get(cell.get('predictor'), cell.get('predictor')),
               'claims': cell.get('claims')}
        for tag, rec in (('v1', old), ('new', new)):
            for arm in ('off', 'on'):
                a = rec.get('arms', {}).get(arm, {})
                row[f'{tag}_{arm}_wall_s'] = a.get('wall_seconds')
                row[f'{tag}_{arm}_ei_s'] = ei_seconds(a)
                row[f'{tag}_{arm}_maxrss_gb'] = round(a['max_rss_kb'] / 1048576, 1) if a.get('max_rss_kb') else None
                row[f'{tag}_{arm}_sha256'] = a.get('output_sha256')
            w_off, w_on = row[f'{tag}_off_wall_s'], row[f'{tag}_on_wall_s']
            row[f'{tag}_ratio_on_off'] = round(w_on / w_off, 2) if w_off and w_on else None
        row['on_identical_to_v1'] = bool(row['v1_on_sha256']) and row['v1_on_sha256'] == row['new_on_sha256']
        row['off_identical_to_v1'] = bool(row['v1_off_sha256']) and row['v1_off_sha256'] == row['new_off_sha256']
        rows.append(row)
    return rows


def write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open('w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--v1', type=Path, required=True)
    ap.add_argument('--new', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--cells', default='0-131')
    ap.add_argument('--timing-cells', default='0,22,44,70,84,85')
    a = ap.parse_args(argv)
    lo, hi = (int(x) for x in a.cells.split('-'))
    ids, summary = identity(a.v1 / 'cells', a.new / 'main' / 'cells', list(range(lo, hi + 1)))
    trows = timing(a.v1 / 'timing' / 'cells', a.new / 'timing' / 'cells', [int(x) for x in a.timing_cells.split(',')])
    summary['timing_on_identical_to_v1'] = sum(1 for r in trows if r['on_identical_to_v1'])
    summary['timing_off_identical_to_v1'] = sum(1 for r in trows if r['off_identical_to_v1'])
    summary['timing_cells'] = len(trows)
    a.out.mkdir(parents=True, exist_ok=True)
    write_tsv(a.out / 'identity.tsv', ids)
    write_tsv(a.out / 'timing.tsv', trows)
    (a.out / 'summary.json').write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    print(json.dumps(summary, indent=1, sort_keys=True))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
