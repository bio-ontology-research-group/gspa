#!/usr/bin/env python3
"""Descriptive breakdown of gene-rival blocks in the competition-aware operon EC prior (round 2).

Added after the round-2 plan was frozen, at the coordinator's request; descriptive only, no rule depends on it.
For each cell and each blocking setting (window op / bp5k x margin 1 / inf; the weight does not change blocking),
the exclusive-mode test is recomputed from the arm-a integrated TSV (stage-1 likelihood log-odds of every EC
candidate), the genome layout and the KEGG module table:

  anchored (g, e)   a gene h != g in g's window is called (likelihood >= 0.5) for an EC sharing a module with e
  gene-rival block  another gene h' with candidate e, itself anchored, with |s(h', e) - s(g, e)| <= margin
  protein block     another EC e' on g, (g, e') anchored, within the margin

Each key blocked by a gene rival is classed by where its blocking rivals lie: at least one in the same operon as g
(same strand, intergenic <= 300 bp: the production operon rule), and whether such a rival is also one of g's
anchors for e (two genes anchoring each other, as subunits of one enzyme would). The recomputed counts are checked
against the engine's own counts (`n_anchored_keys`, `n_blocked_gene_rival`, `n_blocked_protein_rival` in the
retained report of the x arm with the same window and margin). Reads no label.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from operon_ec_prior import design

SETTINGS = [('op', 'operon', '1'), ('op', 'operon', 'inf'), ('bp5k', 'bp', '1'), ('bp5k', 'bp', 'inf')]


def norm_ec(fid: str) -> str | None:
    s = fid.removeprefix('EC:').strip()
    p = s.split('.')
    if len(p) != 4 or any(not x or '-' in x for x in p):
        return None
    return s


def read_keys(path: Path) -> list[tuple[str, str, float]]:
    keys = {}
    with Path(path).open() as fh:
        header = fh.readline().rstrip('\n').split('\t')
        ix = {k: header.index(k) for k in ('protein_id', 'type', 'function_id', 'likelihood_logodds')}
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < len(header) or f[ix['type']] != 'EC':
                continue
            keys[(f[ix['protein_id']], f[ix['function_id']])] = float(f[ix['likelihood_logodds']])
    return [(p, fid, s) for (p, fid), s in keys.items()]


def analyse(keys, layout_rows, ecmods, window: str, margin: float) -> dict:
    placed = {r['protein_id'] for r in layout_rows}
    nb = design.neighbourhoods(layout_rows, window)
    op = design.neighbourhoods(layout_rows, 'operon')
    anchors_by_p: dict[str, set] = defaultdict(set)
    for p, fid, s in keys:
        e = norm_ec(fid)
        if e and e in ecmods and s >= 0.0:  # likelihood probability >= 0.5
            anchors_by_p[p].add(e)
    info = []
    for p, fid, s in keys:
        e = norm_ec(fid)
        anch_genes = set()
        if p in placed and e and e in ecmods:
            mods = ecmods[e]
            for h in nb.get(p, ()):
                if h != p and any(ecmods.get(e2, set()) & mods for e2 in anchors_by_p.get(h, ())):
                    anch_genes.add(h)
        info.append(dict(p=p, fid=fid, e=e, s=s, anchored=bool(anch_genes), anchor_genes=anch_genes))
    by_p, by_e = defaultdict(list), defaultdict(list)
    for k in info:
        by_p[k['p']].append(k)
        if k['e']:
            by_e[k['e']].append(k)
    close = (lambda a, b: True) if math.isinf(margin) else (lambda a, b: abs(a - b) <= margin)
    c = Counter()
    for k in info:
        if not k['anchored']:
            continue
        c['anchored_keys'] += 1
        prot = any(r is not k and r['anchored'] and (r['e'] != k['e'] if k['e'] else r['fid'] != k['fid'])
                   and close(r['s'], k['s']) for r in by_p[k['p']])
        rivals = [r for r in by_e.get(k['e'], []) if r['p'] != k['p'] and r['anchored'] and close(r['s'], k['s'])]
        if prot:
            c['blocked_protein_rival'] += 1
        if rivals:
            c['blocked_gene_rival'] += 1
            same_op = [r for r in rivals if r['p'] in op.get(k['p'], ())]
            if same_op:
                c['gene_rival_same_operon'] += 1
                if any(r['p'] in k['anchor_genes'] for r in same_op):
                    c['gene_rival_same_operon_and_anchor'] += 1
                if not prot and len(same_op) == len(rivals):
                    c['blocked_only_by_same_operon_gene_rivals'] += 1
            else:
                c['gene_rival_outside_operon_only'] += 1
        if prot or rivals:
            c['blocked'] += 1
    return dict(c)


def run_cell(task):
    genome, cs, base, layout, cells, ecmods = task
    keys = read_keys(base)
    rows = design.read_layout(layout)
    out = []
    for tag, window, m in SETTINGS:
        res = analyse(keys, rows, ecmods, window, math.inf if m == 'inf' else 1.0)
        eng = {}
        f = Path(cells) / genome / cs / f'x_{tag}_1.0_m{m}.retained.json'
        if f.is_file():
            rep = json.loads(f.read_text()).get('operon_ec_report') or {}
            eng = {k: rep.get(k) for k in ('n_anchored_keys', 'n_blocked_gene_rival', 'n_blocked_protein_rival', 'n_blocked')}
        out.append(dict(genome=genome, claim_set=cs, window=tag, margin=m, **{k: res.get(k, 0) for k in COLS},
                        engine_anchored=eng.get('n_anchored_keys'), engine_blocked_gene=eng.get('n_blocked_gene_rival'),
                        engine_blocked_protein=eng.get('n_blocked_protein_rival'), engine_blocked=eng.get('n_blocked')))
    return out


COLS = ('anchored_keys', 'blocked', 'blocked_protein_rival', 'blocked_gene_rival', 'gene_rival_same_operon',
        'gene_rival_same_operon_and_anchor', 'blocked_only_by_same_operon_gene_rivals', 'gene_rival_outside_operon_only')


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--claim-sets', type=Path, required=True)
    ap.add_argument('--baseline-dir', type=Path, required=True)
    ap.add_argument('--cells', type=Path, required=True)
    ap.add_argument('--modules', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--workers', type=int, default=32)
    a = ap.parse_args(argv)
    d = json.loads(a.claim_sets.read_text())
    layouts = {e['genome']: e['layout_tsv'] for e in d['entries'] if e['claim_set'] == 'diamond'}
    ecmods = design.read_modules(a.modules)
    tasks = []
    for base in sorted(a.baseline_dir.glob('*/*/*.integrated.tsv')):
        genome, cs = base.parent.parent.name, base.parent.name
        tasks.append((genome, cs, base, layouts[genome], a.cells, ecmods))
    rows = []
    with cf.ProcessPoolExecutor(max_workers=a.workers) as ex:
        for r in ex.map(run_cell, tasks):
            rows += r
    a.out.mkdir(parents=True, exist_ok=True)
    with (a.out / 'rival_breakdown_cells.tsv').open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    summ = {}
    for tag, _w, m in SETTINGS:
        sel = [r for r in rows if r['window'] == tag and r['margin'] == m]
        tot = {k: sum(r[k] for r in sel) for k in COLS}
        with_eng = [r for r in sel if r['engine_blocked_gene'] is not None]
        tot['cells'] = len(sel)
        tot['cells_with_engine_report'] = len(with_eng)
        tot['cells_matching_engine'] = sum(1 for r in with_eng if r['anchored_keys'] == r['engine_anchored']
                                           and r['blocked_gene_rival'] == r['engine_blocked_gene']
                                           and r['blocked_protein_rival'] == r['engine_blocked_protein'])
        by_cs = defaultdict(Counter)
        for r in sel:
            for k in COLS:
                by_cs[r['claim_set']][k] += r[k]
        tot['by_claim_set'] = {k: dict(v) for k, v in sorted(by_cs.items())}
        summ[f'{tag}_m{m}'] = tot
    (a.out / 'rival_breakdown.json').write_text(json.dumps(summ, indent=1, sort_keys=True) + '\n')
    for k, v in summ.items():
        print(k, {kk: vv for kk, vv in v.items() if kk != 'by_claim_set'})
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
