#!/usr/bin/env python3
"""GO calls lost at 0.5 (switch on): how many are the ec2go image of an EC call gained on the same protein? (glue)"""
import csv, gzip, json, sys
from collections import defaultdict
from pathlib import Path
ec2go = defaultdict(set)
for line in open(sys.argv[1]):
    if line.startswith('!') or '>' not in line: continue
    ec = line.split('>')[0].strip(); go = line.rsplit(';', 1)[1].strip(); ec2go[ec].add(go)
out = {}
def pairs():
    for rec in Path(sys.argv[2]).glob('*/receipt.json'):
        r = json.loads(rec.read_text())
        if r['cell']['predictor'] == 'swissprot_diamond_baseline':
            yield 'diamond', rec.parent / 'pair-off-on'
    for cs in ('homology', 'diamond'):
        for g in Path(sys.argv[3], cs).glob('GCA_*'):
            yield 'cohort_' + cs, g / 'pair-off-on'
for cs, p in pairs():
    ecg, gol = defaultdict(set), []
    with gzip.open(p / 'changed.tsv.gz', 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            a, b = float(r['score_a']), float(r['score_b'])
            if r['type'] == 'EC' and a < 0.5 <= b: ecg[r['protein_id']].add(r['function_id'])
            if r['type'] == 'GO' and b < 0.5 <= a: gol.append((r['protein_id'], r['function_id']))
    t = out.setdefault(cs, dict(go_lost=0, mirrored=0, ec_gained=0))
    t['go_lost'] += len(gol); t['ec_gained'] += sum(len(v) for v in ecg.values())
    t['mirrored'] += sum(1 for pr, go in gol if any(go in ec2go[e] for e in ecg[pr]))
print(json.dumps(out, indent=1))
