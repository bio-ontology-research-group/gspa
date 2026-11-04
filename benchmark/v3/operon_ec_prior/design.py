#!/usr/bin/env python3
"""Neighbourhoods, shuffled layouts and reachability counts for the operon EC prior benchmark.

The neighbourhood rules mirror the engine's EC branch of GenomicContextPrior:
  operon  maximal runs of consecutive same-strand genes (sorted by start) with next.start - prev.end <= 300 bp
  genes   the 3 genes on each side in contig order (midpoint order), any strand
  bp      genes on the same contig whose midpoint is within 5,000 bp of the gene's midpoint, any strand

Subcommands
  shuffle  write shuffled layouts (protein identities permuted across positions within each contig; seeded)
  reach    count labelled loci whose labelled EC has a KEGG module and that have a same-module anchor in the
           window: (i) by label (another labelled gene), (ii) by raw claim score >= 0.5 on a neighbour, per
           claim set, and the gap subset (labelled EC is a gap EC of the genome's unmasked gap records).
           Reads labels, layouts, claims and gap records only; reads no arm output.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import random
from collections import defaultdict
from pathlib import Path

WINDOWS = ('operon', 'genes', 'bp')


def read_layout(path: Path) -> list[dict]:
    rows = []
    with Path(path).open() as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            rows.append(dict(protein_id=r['protein_id'], contig=r['contig'], start=int(r['start']),
                             end=int(r['end']), strand=r['strand']))
    return rows


def write_layout(rows: list[dict], path: Path) -> None:
    with Path(path).open('w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['protein_id', 'contig', 'start', 'end', 'strand'])
        for r in rows:
            w.writerow([r['protein_id'], r['contig'], r['start'], r['end'], r['strand']])


def shuffle_layout(rows: list[dict], seed: int) -> list[dict]:
    by_contig: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(rows):
        by_contig[r['contig']].append(i)
    out = [dict(r) for r in rows]
    rng = random.Random(seed)
    for contig in sorted(by_contig):
        idx = by_contig[contig]
        ids = [rows[i]['protein_id'] for i in idx]
        rng.shuffle(ids)
        for i, pid in zip(idx, ids):
            out[i]['protein_id'] = pid
    return out


def neighbourhoods(rows: list[dict], window: str, genes: int = 3, bp: int = 5000, gap: int = 300) -> dict[str, set]:
    by_contig: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        by_contig[r['contig']].append(r)
    nb: dict[str, set] = {}
    for contig, loci in by_contig.items():
        if window == 'operon':
            loci = sorted(loci, key=lambda r: (r['start'], r['end']))
            runs, cur = [], [loci[0]]
            for prev, nxt in zip(loci, loci[1:]):
                if nxt['strand'] == prev['strand'] and nxt['start'] - prev['end'] <= gap:
                    cur.append(nxt)
                else:
                    runs.append(cur)
                    cur = [nxt]
            runs.append(cur)
            for run in runs:
                ids = {r['protein_id'] for r in run}
                for r in run:
                    nb[r['protein_id']] = ids - {r['protein_id']}
        else:
            loci = sorted(loci, key=lambda r: ((r['start'] + r['end']) // 2))
            mids = [(r['start'] + r['end']) // 2 for r in loci]
            for i, r in enumerate(loci):
                if window == 'genes':
                    sel = loci[max(0, i - genes):i] + loci[i + 1:i + 1 + genes]
                else:
                    lo = bisect.bisect_left(mids, mids[i] - bp)
                    hi = bisect.bisect_right(mids, mids[i] + bp)
                    sel = [loci[j] for j in range(lo, hi) if j != i]
                nb[r['protein_id']] = {o['protein_id'] for o in sel} - {r['protein_id']}
    return nb


def read_modules(path: Path) -> dict[str, set]:
    ec_mod: dict[str, set] = defaultdict(set)
    with Path(path).open() as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            pid = r['pathway_id']
            if not pid.startswith('KEGG:M'):
                continue
            for ec in (r.get('ec_number') or '').replace(',', ' ').split():
                ec = ec.removeprefix('EC:')
                parts = ec.split('.')
                if len(parts) == 4 and '-' not in parts:
                    ec_mod[ec].add(pid.removeprefix('KEGG:'))
    return ec_mod


def read_engine_likelihood(path: Path, threshold: float = 0.5) -> tuple[dict[str, set], set]:
    """From a baseline integrated TSV: EC anchors at stage-1 likelihood >= threshold, and all EC candidates."""
    import math
    strong: dict[str, set] = defaultdict(set)
    cands: set = set()
    lo_thr = math.log(threshold / (1 - threshold))
    with Path(path).open() as fh:
        header = fh.readline().rstrip('\n').split('\t')
        ix = {k: header.index(k) for k in ('protein_id', 'type', 'function_id', 'likelihood_logodds')}
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if f[ix['type']] != 'EC':
                continue
            ec = f[ix['function_id']].removeprefix('EC:')
            cands.add((f[ix['protein_id']], ec))
            if float(f[ix['likelihood_logodds']]) >= lo_thr:
                strong[f[ix['protein_id']]].add(ec)
    return strong, cands


def read_claim_strong(path: Path, threshold: float = 0.5) -> dict[str, set]:
    if str(path).endswith('.tsv'):
        return read_engine_likelihood(path, threshold)[0]
    strong: dict[str, set] = defaultdict(set)
    with Path(path).open() as fh:
        for line in fh:
            if not line.strip():
                continue
            c = json.loads(line)
            if c.get('function_type', c.get('type')) != 'EC':
                continue
            s = c.get('score', c.get('raw_score', c.get('confidence')))
            if s is None or float(s) < threshold:
                continue
            strong[c['protein_id']].add(str(c['function_id']).removeprefix('EC:'))
    return strong


def read_gap_ecs(path: Path) -> set:
    ecs = set()
    if not Path(path).is_file():
        return ecs
    with Path(path).open() as fh:
        for line in fh:
            if not line.strip():
                continue
            g = json.loads(line)
            raw = g.get('ec_number') or g.get('ecNumber') or ''
            for ec in raw.replace('/', ' ').replace(',', ' ').replace(';', ' ').split():
                ecs.add(ec.removeprefix('EC:'))
    return ecs


def cmd_shuffle(a) -> int:
    a.out.mkdir(parents=True, exist_ok=True)
    rec = {}
    for spec in a.layout:
        genome, path = spec.split('=', 1)
        rows = read_layout(Path(path))
        seed = a.seed + int.from_bytes(genome.encode()[-4:], 'big')
        sh = shuffle_layout(rows, seed)
        out = a.out / f'{genome}.layout.tsv'
        write_layout(sh, out)
        sizes = lambda rr: sorted(len(v) for v in neighbourhoods(rr, 'operon').values())
        rec[genome] = {'source': path, 'seed': seed, 'n': len(rows), 'operon_sizes_kept': sizes(rows) == sizes(sh)}
    (a.out / 'shuffle_receipt.json').write_text(json.dumps(rec, indent=1, sort_keys=True) + '\n')
    print(json.dumps({'genomes': len(rec), 'operon_sizes_kept': all(v['operon_sizes_kept'] for v in rec.values())}))
    return 0


def cmd_reach(a) -> int:
    reg = json.loads(a.registry.read_text())
    ec_mod = read_modules(a.modules)
    layouts = dict(s.split('=', 1) for s in a.layout)
    shuffled = dict(s.split('=', 1) for s in (a.shuffled or []))
    claims = defaultdict(dict)  # genome -> claim_set -> path
    for s in a.claims or []:
        key, path = s.split('=', 1)
        cs, genome = key.split(':', 1)
        claims[genome][cs] = path
    gaps = dict(s.split('=', 1) for s in (a.gaps or []))
    by_genome = defaultdict(list)
    for loc in reg['loci'].values():
        by_genome[loc['genome']].append(loc)
    rows = []
    for genome, locs in sorted(by_genome.items()):
        if genome not in layouts:
            continue
        lay = read_layout(Path(layouts[genome]))
        nbs = {w: neighbourhoods(lay, w) for w in WINDOWS}
        nbs_sh = {w: neighbourhoods(read_layout(Path(shuffled[genome])), w) for w in WINDOWS} if genome in shuffled else {}
        lu = reg['label_universe'].get(genome, {})
        gap_ecs = read_gap_ecs(Path(gaps[genome])) if genome in gaps else set()
        strong = {cs: read_claim_strong(Path(p)) for cs, p in claims.get(genome, {}).items()}
        for loc in locs:
            mods = ec_mod.get(loc['ec'], set())
            row = dict(locus_id=loc['locus_id'], genome=genome, label_set=loc['label_set'], scope=loc['scope'],
                       has_module=int(bool(mods)), gap_ec=int(loc['ec'] in gap_ecs), placed=int(loc['protein_id'] in nbs['operon']))
            for w in WINDOWS:
                nb = nbs[w].get(loc['protein_id'], set())
                row[f'label_{w}'] = int(any(mods & ec_mod.get(e, set()) for h in nb for e in lu.get(h, [])))
                if nbs_sh:
                    nb2 = nbs_sh[w].get(loc['protein_id'], set())
                    row[f'label_{w}_shuffled'] = int(any(mods & ec_mod.get(e, set()) for h in nb2 for e in lu.get(h, [])))
                for cs, st in strong.items():
                    row[f'claim_{cs}_{w}'] = int(any(mods & ec_mod.get(e, set()) for h in nb for e in st.get(h, ())))
            rows.append(row)
    cols = sorted({k for r in rows for k in r}, key=lambda k: (k not in ('locus_id', 'genome', 'label_set', 'scope'), k))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', restval='', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(f'{len(rows)} loci written to {a.out}')
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('shuffle')
    s.add_argument('--layout', nargs='+', required=True, help='GENOME=path')
    s.add_argument('--seed', type=int, default=20261104)
    s.add_argument('--out', type=Path, required=True)
    r = sub.add_parser('reach')
    r.add_argument('--registry', type=Path, required=True)
    r.add_argument('--modules', type=Path, required=True)
    r.add_argument('--layout', nargs='+', required=True, help='GENOME=path')
    r.add_argument('--shuffled', nargs='*', help='GENOME=path')
    r.add_argument('--claims', nargs='*', help='CLAIMSET:GENOME=path')
    r.add_argument('--gaps', nargs='*', help='GENOME=gaps.jsonl')
    r.add_argument('--out', type=Path, required=True)
    o = sub.add_parser('observations', help='unmasked gapsmith pathway observations (row-5 builder) for every genome')
    o.add_argument('--claim-sets', type=Path, required=True)
    o.add_argument('--models', type=Path, required=True, help='row-5 inputs-models directory')
    o.add_argument('--out', type=Path, required=True)
    g = sub.add_parser('args')
    g.add_argument('--claim-sets', type=Path, required=True)
    g.add_argument('--what', choices=('layouts', 'claims'), required=True)
    a = ap.parse_args(argv)
    if a.cmd == 'observations':
        import hashlib
        import sys as _sys
        _sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
        from price_calibration_context.build_context_inputs import observation
        d = json.loads(a.claim_sets.read_text())
        a.out.mkdir(parents=True, exist_ok=True)
        rec = {}
        for genome in sorted({e['genome'] for e in d['entries']}):
            gd = a.models / genome
            obs = observation(genome, gd / f'{genome}-all-Reactions.tbl', gd / f'{genome}-all-Pathways.tbl')
            path = a.out / f'unmasked-{genome}.json'
            path.write_text(json.dumps(obs, indent=1, sort_keys=True) + '\n', encoding='utf-8')
            rec[genome] = hashlib.sha256(path.read_bytes()).hexdigest()
        (a.out / 'receipt.json').write_text(json.dumps(rec, indent=1, sort_keys=True) + '\n')
        print(f'{len(rec)} observations written')
        return 0
    if a.cmd == 'args':
        d = json.loads(a.claim_sets.read_text())
        if a.what == 'layouts':
            print(' '.join(f"{e['genome']}={e['layout_tsv']}" for e in d['entries'] if e['claim_set'] == 'diamond'))
        else:
            print(' '.join(f"{e['claim_set']}:{e['genome']}={e['claims_path']}" for e in d['entries']))
        return 0
    return cmd_shuffle(a) if a.cmd == 'shuffle' else cmd_reach(a)


if __name__ == '__main__':
    raise SystemExit(main())
