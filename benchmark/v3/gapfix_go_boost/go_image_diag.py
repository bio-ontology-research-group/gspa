#!/usr/bin/env python3
"""Diagnostic (plan deviation 2026-11-05): is each still-lost or newly added GO call an ec2go image of an EC call
gained on the same protein? Usage: go_image_diag.py V1_RESULTS NEW_RESULTS EC2GO OUT_TSV"""
import collections, csv, re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import compare as C  # noqa: E402

v1, new, ec2go_path, out = (Path(a) for a in sys.argv[1:5])
ec2go = collections.defaultdict(set)
for line in ec2go_path.open(encoding='utf-8'):
    m = re.match(r'^EC:(\S+)\s*>.*;\s*(GO:\d{7})', line)
    if m:
        ec2go[m.group(1)].add(m.group(2))
dirs = [('DIAMOND', v1 / 'cells' / c.name / 'pair-off-on', c / 'pair-off-on') for c in sorted((new / 'cells').glob('contract-*'))]
dirs += [(f'Cohort {g.parent.parent.name}', v1 / 'cohort' / g.parent.parent.name / g.parent.name / 'pair-off-on', g)
         for g in sorted((new / 'cohort').glob('*/*/pair-off-on'))]
cats = collections.Counter()
for cs, vp, np_ in dirs:
    tw = C.three_way(vp, np_)
    gained = collections.defaultdict(set)
    for (p, t, f, _), (o, a, b) in tw.items():
        if t == 'EC' and b >= C.CALL and o < C.CALL:
            gained[p].add(f.removeprefix('EC:'))
    for (p, t, f, _), (o, a, b) in tw.items():
        if t != 'GO':
            continue
        img = 'image_of_gained_EC' if any(f in ec2go[e] for e in gained[p]) else 'not_image'
        if o >= C.CALL and b < C.CALL:
            cats[(cs, 'still_lost_vs_off', img)] += 1
        if b >= C.CALL and o < C.CALL:
            cats[(cs, 'added_vs_off', img)] += 1
with out.open('w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['claim_set', 'kind', 'class', 'go_calls'])
    for k, v in sorted(cats.items()):
        w.writerow([*k, v])
        print(*k, v)
