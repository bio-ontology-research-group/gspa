#!/usr/bin/env python3
"""Independent recount of labelled EC outcomes (supervisor check of evaluate.py; glue, stdlib only).

Reads pair folders directly; labels as in PLAN.md. Prints improved/harmed per claim set and the independent overall
(Price: seven claim sets without the learned duplicate; cohort: homology claims only), with one-sided sign tests.
"""
import csv, gzip, json, sys
from collections import defaultdict
from math import comb
from pathlib import Path

cells, cohort, p148, psp, clab = map(Path, sys.argv[1:6])
labels = defaultdict(set)  # (genome, protein) -> {ec}
lset = {}
for r in csv.DictReader(p148.open(), delimiter='\t'):
    if (r['price_entry'], r['host_assembly'], r['proteome_protein_id']) == ('NP_384885', 'GCA_000006965.1', 'NC_003047.1'):
        continue
    for ec in r['ground_truth_ecs'].split(';'):
        ec = ec.strip().removeprefix('EC:')
        if ec.count('.') == 3 and all(x.isdigit() for x in ec.split('.')):
            labels[(r['host_assembly'], r['proteome_protein_id'])].add(ec); lset[(r['host_assembly'], r['proteome_protein_id'], ec)] = 'price148'
for path, name in ((psp, 'price_swissprot'), (clab, 'cohort_swissprot')):
    for r in csv.DictReader(path.open(), delimiter='\t'):
        if r.get('tier', 'experimental') != 'experimental' or r['function_id'].startswith('GO:'):
            continue
        ec = r['function_id'].removeprefix('EC:')
        if ec.count('.') == 3 and all(x.isdigit() for x in ec.split('.')):
            labels[(r['genome_id'], r['protein_id'])].add(ec); lset.setdefault((r['genome_id'], r['protein_id'], ec), name)


def outcomes(pair, genome):
    rows = defaultdict(lambda: [0.0, 0.0])
    with gzip.open(pair / 'labelled.tsv.gz', 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['type'] != 'EC':
                continue
            k = (r['protein_id'], r['function_id'].removeprefix('EC:'))
            rows[k][0] = max(rows[k][0], float(r['score_a'])); rows[k][1] = max(rows[k][1], float(r['score_b']))
    top = {}
    with gzip.open(pair / 'ec_top.tsv.gz', 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            top[r['function_id'].removeprefix('EC:')] = [(float(r['max_a']), set(r['top_a'].split('|'))), (float(r['max_b']), set(r['top_b'].split('|')))]
    prot_max = defaultdict(lambda: [0.0, 0.0])
    for (p, ec), s in rows.items():
        for i in (0, 1):
            prot_max[p][i] = max(prot_max[p][i], s[i])
    res = []
    for (g, p), ecs in labels.items():
        if g != genome:
            continue
        for ec in ecs:
            s = rows.get((p, ec), [0.0, 0.0])
            ind = []
            for i in (0, 1):
                call = s[i] >= 0.5
                t1 = prot_max[p][i] > 0 and s[i] == prot_max[p][i]
                mx, ids = top.get(ec, [(0, set()), (0, set())])[i]
                tg = mx > 0 and p in ids
                ind.append((call, t1, tg))
            gained = any(b and not a for a, b in zip(*ind)); lost = any(a and not b for a, b in zip(*ind))
            res.append((lset[(g, p, ec)], 'harmed' if lost else 'improved' if gained else 'unchanged'))
    return res


def p_one(k, n):
    return sum(comb(n, i) for i in range(k, n + 1)) / 2 ** n if n else 1.0


tally = defaultdict(lambda: defaultdict(int))
for rec in sorted(cells.glob('*/receipt.json')):
    r = json.loads(rec.read_text()); c = r['cell']; g = c['assembly']
    pred = {'swissprot_diamond_baseline': 'diamond'}.get(c['predictor'], c['predictor'])
    for o in outcomes(rec.parent / 'pair-off-on', g):
        tally[pred][o[1]] += 1; tally['label:' + o[0]][o[1]] += 1
for cs in ('homology', 'diamond'):
    for gdir in sorted((cohort / cs).glob('GCA_*')):
        for o in outcomes(gdir / 'pair-off-on', gdir.name):
            tally['cohort_' + cs][o[1]] += 1
indep = defaultdict(int)
for k in ('clean', 'graphec', 'dpz', 'mapred', 'enzbert', 'topec', 'diamond', 'cohort_homology'):
    for o, n in tally[k].items():
        indep[o] += n
tally['INDEPENDENT_OVERALL'] = indep
for k, v in sorted(tally.items()):
    i, h = v['improved'], v['harmed']
    print(f"{k}\tpairs={sum(v.values())}\timproved={i}\tharmed={h}\tp_improve={p_one(i, i + h):.4g}\tp_harm={p_one(h, i + h):.4g}")
