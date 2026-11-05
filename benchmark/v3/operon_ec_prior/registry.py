#!/usr/bin/env python3
"""Locus registry for the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v1/PLAN.md).

A locus is one labelled (genome, protein, EC) pair. Label sets:
  fb_new           Fitness Browser EC reannotations on the Price genomes that are not Price-148 (primary held-out)
  price148         Price et al. 2018 reannotated enzymes (seen; reported, not judged)
  price_swissprot  Swiss-Prot experimental ECs on the Price genomes (secondary held-out)
  cohort_swissprot Swiss-Prot experimental ECs on the 18 cohort genomes; split train = development,
                   calibration/test = secondary held-out
Negatives: complete-locus registry rows with label 0 on these genomes (GOA NOT / accepted Swiss-Prot negations).

The registry is label-only; it reads no engine output.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

SCHEMA = 'gspa.operon-ec-prior-registry/1'


def lid(genome: str, protein: str, ec: str, label_set: str) -> str:
    return hashlib.sha256(f'{genome}|{protein}|{ec}|{label_set}'.encode()).hexdigest()[:12]


def complete_ec(ec: str) -> bool:
    parts = ec.split('.')
    return len(parts) == 4 and all(p and p != '-' for p in parts)


def build(row5_loci: Path, row5_claim_sets: Path, fb: Path, negatives: Path) -> dict:
    r5 = json.loads(row5_loci.read_text())
    cs = json.loads(row5_claim_sets.read_text())
    genome_meta: dict[str, dict] = {}
    for loc in r5['all_loci']:
        g = loc['genome']
        genome_meta.setdefault(g, {'group': loc['group'], 'domain': loc['domain'], 'split': loc['split']})
    claim_genomes = {e['genome'] for e in cs['entries']}
    for e in cs['entries']:
        genome_meta.setdefault(e['genome'], {'group': e['group'], 'domain': e.get('essential_profile', 'bacteria'),
                                             'split': ''})
    loci: dict[str, dict] = {}

    def add(genome, protein, ec, label_set, scope, extra=None):
        ec = ec.removeprefix('EC:')
        if not complete_ec(ec) or genome not in claim_genomes:
            return
        k = lid(genome, protein, ec, label_set)
        meta = genome_meta[genome]
        loci[k] = dict(locus_id=k, genome=genome, protein_id=protein, ec=ec, label_set=label_set, scope=scope,
                       group=meta['group'], domain=meta['domain'], split=meta['split'], **(extra or {}))

    for loc in r5['all_loci']:
        ls = loc['label_set']
        if ls == 'cohort_swissprot':
            scope = 'development' if loc['split'] == 'train' else 'heldout_secondary'
        elif ls == 'price_swissprot':
            scope = 'heldout_secondary'
        elif ls == 'price148':
            scope = 'seen'
        else:
            continue
        add(loc['genome'], loc['protein_id'], loc['ec'], ls, scope)
    with fb.open() as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['overlap'] != 'new':
                continue
            add(r['genome_id'], r['protein_id'], r['function_id'], 'fb_new', 'heldout_primary',
                {'fb_locus': r['locus_id'], 'hedged': r['hedged']})
    negs = []
    with negatives.open() as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['label'] == '0' and r['genome_id'] in claim_genomes:
                negs.append(dict(genome=r['genome_id'], protein_id=r['protein_id'], function_id=r['function_id'],
                                 evidence=r['evidence'], reference=r['reference']))
    universe: dict[str, dict[str, set]] = defaultdict(lambda: defaultdict(set))
    for loc in loci.values():
        universe[loc['genome']][loc['protein_id']].add(loc['ec'])
    return {
        'schema': SCHEMA,
        'loci': dict(sorted(loci.items())),
        'label_universe': {g: {p: sorted(e) for p, e in sorted(v.items())} for g, v in sorted(universe.items())},
        'genomes': {g: genome_meta[g] for g in sorted(claim_genomes)},
        'negatives': negs,
        'sources': {str(p): hashlib.sha256(Path(p).read_bytes()).hexdigest()
                    for p in (row5_loci, row5_claim_sets, fb, negatives)},
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--row5-loci', type=Path, required=True)
    ap.add_argument('--row5-claim-sets', type=Path, required=True)
    ap.add_argument('--fb', type=Path, required=True)
    ap.add_argument('--negatives', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args(argv)
    reg = build(a.row5_loci, a.row5_claim_sets, a.fb, a.negatives)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / 'loci.json').write_text(json.dumps(reg, indent=1, sort_keys=True) + '\n')
    cols = ['locus_id', 'genome', 'protein_id', 'ec', 'label_set', 'scope', 'group', 'domain', 'split']
    with (a.out / 'loci.tsv').open('w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(cols)
        for loc in reg['loci'].values():
            w.writerow([loc[c] for c in cols])
    from collections import Counter
    print(json.dumps({'loci': len(reg['loci']),
                      'by_label_set_scope': {f'{a}/{b}': n for (a, b), n in sorted(Counter(
                          (x['label_set'], x['scope']) for x in reg['loci'].values()).items())},
                      'negatives': len(reg['negatives'])}, indent=1))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
