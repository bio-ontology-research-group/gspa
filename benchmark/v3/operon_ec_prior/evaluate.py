#!/usr/bin/env python3
"""Evaluate the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v1/PLAN.md).

Per (labelled locus, claim set) and contrast X -> Y: indicators call (score >= 0.5), protein top-1 (the labelled EC
is the protein's unique highest EC), gene-for-EC (the protein is the genome's unique top protein for the EC);
improved = an indicator gained and none lost; harmed = an indicator lost (mixed counts as harmed). Indicator and
sign-test code is imported unchanged from the row-5 evaluator.

  --scope development --choose    choose window and weight on the development loci (cohort train, DIAMOND)
  --scope heldout --choice FILE   evaluate held-out and seen loci at the chosen setting (refuses without FILE)
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))
from row5_masked_context.evaluate import (  # noqa: E402
    classify_locus_outcome, compute_indicators, genome_block_bootstrap, sign_test_one_sided_p)

SCHEMA = 'gspa.operon-ec-prior-evaluation/1'
WINDOW_ORDER = ('op', 'g3', 'bp5k')
WEIGHT_ORDER = ('0.5', '1.0', '1.5')
CLAIM_SETS = ('diamond', 'clean', 'dpz', 'enzbert', 'graphec', 'mapred', 'topec')
HELDOUT_SCOPES = ('heldout_primary', 'heldout_secondary', 'seen')


def load_cells(cells: Path) -> dict:
    out: dict = defaultdict(dict)  # (genome, cs) -> arm -> retained
    for f in cells.glob('*/*/*.retained.json'):
        genome, cs = f.parent.parent.name, f.parent.name
        arm = f.name[:-len('.retained.json')]
        out[(genome, cs)][arm] = json.loads(f.read_text())
    return out


def contrast_rows(cells: dict, reg: dict, scopes: tuple, x: str, y: str, cname: str) -> list[dict]:
    rows = []
    by_genome = defaultdict(list)
    for loc in reg['loci'].values():
        if loc['scope'] in scopes:
            by_genome[loc['genome']].append(loc)
    for (genome, cs), arms in sorted(cells.items()):
        if x not in arms or y not in arms or genome not in by_genome:
            continue
        ax, ay = arms[x], arms[y]
        for loc in by_genome[genome]:
            ia = compute_indicators(ax, loc['protein_id'], loc['ec'])
            ib = compute_indicators(ay, loc['protein_id'], loc['ec'])
            outcome, raw, deltas = classify_locus_outcome(ia, ib)
            boosted = any(b.get('protein') == loc['protein_id'] and str(b.get('ec', '')).removeprefix('EC:') == loc['ec']
                          for b in ((ay.get('operon_ec_report') or {}).get('boosted_on_labelled_proteins') or []))
            rows.append(dict(contrast=cname, x=x, y=y, locus_id=loc['locus_id'], genome=genome, claim_set=cs,
                             protein_id=loc['protein_id'], ec=loc['ec'], label_set=loc['label_set'],
                             scope=loc['scope'], split=loc['split'], domain=loc['domain'], group=loc['group'],
                             organism_group=(f"price:{'Pseudomonas' if loc['split'] == 'calibration' else 'other genera'}"
                                             if loc['group'] == 'price' else f"cohort:{loc['domain']}"),
                             outcome=outcome, raw_outcome=raw, boosted=int(boosted),
                             score_x=round(ia['score'], 6), score_y=round(ib['score'], 6),
                             call=deltas['call'], protein_top1=deltas['protein_top1'],
                             gene_for_ec=deltas['gene_for_gap']))
    return rows


def counts(rows: list[dict]) -> dict:
    imp = sum(r['outcome'] == 'improved' for r in rows)
    har = sum(r['outcome'] == 'harmed' for r in rows)
    return dict(n=len(rows), improved=imp, harmed=har, mixed=sum(r['raw_outcome'] == 'mixed' for r in rows),
                discordant=imp + har, net=imp - har, p_improve=sign_test_one_sided_p(imp, imp + har),
                p_harm=sign_test_one_sided_p(har, imp + har), boosted=sum(r['boosted'] for r in rows))


def cost(cells: dict, genomes: set, y: str) -> dict:
    c = Counter()
    for (genome, cs), arms in cells.items():
        if genome not in genomes or y not in arms:
            continue
        v = arms[y].get('vs_a') or {}
        c['cells'] += 1
        for k in ('changed_scores', 'new_calls', 'lost_calls', 'new_ec_calls', 'lost_ec_calls', 'rows_missing'):
            c[k] += int(v.get(k, 0))
        c['unconfirmed_new_calls_on_labelled_proteins'] += len(v.get('unconfirmed_new_calls_on_labelled_proteins') or [])
        rep = arms[y].get('operon_ec_report') or {}
        c['boosted_keys'] += int(rep.get('n_boosted_keys', 0) or 0)
        a = arms.get('a')
        if a:
            for k, s in (arms[y].get('negative_scores') or {}).items():
                if s >= 0.5 and (a.get('negative_scores') or {}).get(k, 0.0) < 0.5:
                    c['negatives_gaining_call'] += 1
    return dict(c)


def slices(rows: list[dict]) -> dict:
    out = {}
    for key in ('claim_set', 'label_set', 'organism_group', 'genome'):
        g = defaultdict(list)
        for r in rows:
            g[r[key]].append(r)
        out[key] = {k: counts(v) for k, v in sorted(g.items())}
    return out


def verdict(primary: list[dict], all_rows: list[dict]) -> dict:
    c = counts(primary)
    sl = slices(all_rows)
    psl = slices(primary)
    failing = []
    for key in ('claim_set',):
        for k, v in psl[key].items():
            if v['discordant'] >= 3 and v['improved'] < v['harmed']:
                failing.append(f'primary {key}={k}')
    for key in ('label_set', 'organism_group'):
        for k, v in sl[key].items():
            if v['discordant'] >= 3 and v['improved'] < v['harmed']:
                failing.append(f'{key}={k}')
    boot = genome_block_bootstrap(primary)
    if c['p_improve'] <= 0.05:
        v = 'systematic improvement' if not failing else 'inconsistent'
    elif c['p_harm'] <= 0.05:
        v = 'harm'
    else:
        v = 'no detectable effect'
    return dict(verdict=v, primary=c, consistency_failures=failing, bootstrap=boot)


def _choice_table(cells: dict, reg: dict, scopes: tuple) -> list[dict]:
    table = []
    for w in WINDOW_ORDER:
        for k in WEIGHT_ORDER:
            rows = contrast_rows(cells, reg, scopes, 'a', f'b_{w}_{k}', f'choice_{w}_{k}')
            table.append(dict(window=w, weight=k, **counts(rows)))
    return table


def choose(cells: dict, reg: dict) -> dict:
    """Frozen rule: maximise net (improved - harmed); ties -> fewer harmed, smaller weight, window order.
    Fallback (plan section 6): if no development locus is discordant under any setting, apply the same rule to the
    seen Price-148 loci; if those are all-zero too, (op, 0.5)."""
    table = _choice_table(cells, reg, ('development',))
    basis = 'development'
    if all(t['discordant'] == 0 for t in table):
        dev_table = table
        table = _choice_table(cells, reg, ('seen',))
        basis = 'seen_price148_fallback'
    else:
        dev_table = table
    best = sorted(table, key=lambda t: (-t['net'], t['harmed'], WEIGHT_ORDER.index(t['weight']),
                                        WINDOW_ORDER.index(t['window'])))[0]
    return dict(schema=SCHEMA + '/choice', basis=basis, chosen_window=best['window'], chosen_weight=best['weight'],
                table=table, development_table=dev_table)


def write_tsv(rows: list[dict], path: Path) -> None:
    if not rows:
        path.write_text('')
        return
    with path.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def fmt_p(p: float) -> str:
    return f'{p:.2g}'


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--cells', type=Path, required=True)
    ap.add_argument('--registry', type=Path, required=True)
    ap.add_argument('--scope', choices=('development', 'heldout'), required=True)
    ap.add_argument('--choose', action='store_true')
    ap.add_argument('--choice', type=Path)
    ap.add_argument('--b-arm', choices=('keep', 'drop'), default='keep')
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args(argv)
    reg = json.loads(a.registry.read_text())
    cells = load_cells(a.cells)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.scope == 'development':
        ch = choose(cells, reg)
        (a.out / 'parameter_choice.json').write_text(json.dumps(ch, indent=1) + '\n')
        lines = ['| Window | Weight | Loci × claim set | Improved | Harmed | Net | p (improve) |', '|---|---|---:|---:|---:|---:|---:|']
        for t in ch['table']:
            lines.append(f"| {t['window']} | {t['weight']} | {t['n']} | {t['improved']} | {t['harmed']} | {t['net']} | {fmt_p(t['p_improve'])} |")
        lines.append(f"\nBasis: {ch['basis']}. Chosen: window {ch['chosen_window']}, weight {ch['chosen_weight']}")
        if ch['basis'] != 'development':
            lines.append('Development table (all-zero): ' + '; '.join(f"{t['window']}/{t['weight']}: {t['discordant']} discordant" for t in ch['development_table']))
        (a.out / 'tables.md').write_text('\n'.join(lines) + '\n')
        print('\n'.join(lines))
        return 0
    if a.choice is None or not a.choice.is_file():
        print('refusing: held-out evaluation needs the development parameter choice (--choice)', file=sys.stderr)
        return 2
    ch = json.loads(a.choice.read_text())
    w, k = ch['chosen_window'], ch['chosen_weight']
    specs = [('C1 operon EC branch', 'a', f'b_{w}_{k}')]
    if a.b_arm == 'keep':
        specs.append(('C2 gap-restricted branch', 'a', f'bgap_{w}_{k}'))
    specs += [('S1 shuffled layout control', 'ashuf', f'bshuf_{w}_{k}'),
              ('R1 random-anchor control', 'a', f'brand_{w}_{k}'),
              ('N1 no-op control (weight 0)', 'a', 'noop'),
              ('I1 baseline on shuffled layout', 'a', 'ashuf')]
    sens = [(f'sensitivity b_{ww}_{kk}', 'a', f'b_{ww}_{kk}') for ww in WINDOW_ORDER for kk in WEIGHT_ORDER
            if (ww, kk) != (w, k)]
    held_genomes = {l['genome'] for l in reg['loci'].values() if l['scope'] in HELDOUT_SCOPES}
    summary = dict(schema=SCHEMA, choice=dict(window=w, weight=k), contrasts={})
    all_out = []
    for name, x, y in specs + sens:
        rows = contrast_rows(cells, reg, HELDOUT_SCOPES, x, y, name)
        all_out += rows
        held = [r for r in rows if r['scope'] != 'seen']
        primary = [r for r in rows if r['scope'] == 'heldout_primary']
        res = verdict(primary, held)
        res['slices_heldout'] = slices(held)
        res['seen_price148'] = counts([r for r in rows if r['scope'] == 'seen'])
        res['secondary'] = counts([r for r in rows if r['scope'] == 'heldout_secondary'])
        res['cost'] = cost(cells, held_genomes, y)
        res['cost_baseline_x'] = cost(cells, held_genomes, x) if x != 'a' else None
        sha_same = sum(1 for (g, cs), arms in cells.items() if g in held_genomes and x in arms and y in arms
                       and arms[x]['output_sha256'] == arms[y]['output_sha256'])
        res['identical_outputs'] = sha_same
        res['cells'] = sum(1 for (g, cs), arms in cells.items() if g in held_genomes and x in arms and y in arms)
        summary['contrasts'][name] = res
    c1 = summary['contrasts']['C1 operon EC branch']
    ctl = {n: summary['contrasts'][n] for n in summary['contrasts'] if n[:2] in ('S1', 'R1', 'N1', 'I1')}
    controls_pass = (ctl['N1 no-op control (weight 0)']['primary']['discordant'] == 0
                     and ctl['N1 no-op control (weight 0)']['identical_outputs'] == ctl['N1 no-op control (weight 0)']['cells']
                     and ctl['I1 baseline on shuffled layout']['primary']['discordant'] == 0
                     and all(ctl[n]['primary']['p_improve'] > 0.05 and ctl[n]['primary']['net'] < c1['primary']['net']
                             for n in ('S1 shuffled layout control', 'R1 random-anchor control')))
    summary['controls_pass'] = controls_pass
    summary['decision_inputs'] = dict(
        c1_verdict=c1['verdict'], net=c1['primary']['net'],
        unconfirmed=c1['cost'].get('unconfirmed_new_calls_on_labelled_proteins', 0),
        negatives_gaining_call=c1['cost'].get('negatives_gaining_call', 0))
    write_tsv(all_out, a.out / 'outcomes.tsv')
    (a.out / 'summary.json').write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n')
    # tables
    L = ['## Contrasts (held-out primary: Fitness Browser reannotations not in Price-148)', '',
         '| Contrast | Arms | Primary improved | Harmed | Net | p (improve) | p (harm) | Secondary imp/harm | Price-148 (seen) imp/harm | Bootstrap net 95 % | Verdict |',
         '|---|---|---:|---:|---:|---:|---:|---|---|---|---|']
    for name, res in summary['contrasts'].items():
        p = res['primary']
        b = res['bootstrap']
        L.append(f"| {name} | `{specs_lookup(specs + sens, name)}` | {p['improved']} | {p['harmed']} | {p['net']} | "
                 f"{fmt_p(p['p_improve'])} | {fmt_p(p['p_harm'])} | {res['secondary']['improved']}/{res['secondary']['harmed']} | "
                 f"{res['seen_price148']['improved']}/{res['seen_price148']['harmed']} | [{b['ci95_low']:.0f}, {b['ci95_high']:.0f}] | {res['verdict']} |")
    L += ['', '## Cost on held-out genomes (summed over cells)', '',
          '| Contrast | Cells | Identical outputs | Changed scores | New calls | Lost calls | New EC calls | Unconfirmed new calls on labelled proteins | Negatives gaining a call | Boosted keys |',
          '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for name, res in summary['contrasts'].items():
        c = res['cost']
        L.append(f"| {name} | {res['cells']} | {res['identical_outputs']} | {c.get('changed_scores', 0)} | {c.get('new_calls', 0)} | "
                 f"{c.get('lost_calls', 0)} | {c.get('new_ec_calls', 0)} | {c.get('unconfirmed_new_calls_on_labelled_proteins', 0)} | "
                 f"{c.get('negatives_gaining_call', 0)} | {c.get('boosted_keys', 0)} |")
    for name in [n for n in summary['contrasts'] if n.startswith(('C1', 'C2'))]:
        res = summary['contrasts'][name]
        L += ['', f'## {name}: slices (held-out primary + secondary; claim sets on primary)', '',
              '| Slice | Value | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |', '|---|---|---:|---:|---:|---:|---:|---:|']
        psl = slices([r for r in all_out if r['contrast'] == name and r['scope'] == 'heldout_primary'])
        for k2, v in psl['claim_set'].items():
            L.append(f"| claim set (primary) | {k2} | {v['n']} | {v['improved']} | {v['harmed']} | {v['net']} | {fmt_p(v['p_improve'])} | {v['boosted']} |")
        for key in ('label_set', 'organism_group'):
            for k2, v in res['slices_heldout'][key].items():
                L.append(f"| {key} | {k2} | {v['n']} | {v['improved']} | {v['harmed']} | {v['net']} | {fmt_p(v['p_improve'])} | {v['boosted']} |")
        L.append(f"\nConsistency failures: {', '.join(res['consistency_failures']) or 'none'}")
        gen = psl['genome']
        L.append(f"Genomes with discordant primary loci: {sum(1 for v in gen.values() if v['discordant'])}; "
                 f"improved > harmed in {sum(1 for v in gen.values() if v['improved'] > v['harmed'])}, "
                 f"harmed > improved in {sum(1 for v in gen.values() if v['harmed'] > v['improved'])}")
    L.append(f"\nControls pass: {controls_pass}")
    (a.out / 'tables.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))
    return 0


def specs_lookup(specs, name):
    for n, x, y in specs:
        if n == name:
            return f'{x} → {y}'
    return ''


if __name__ == '__main__':
    raise SystemExit(main())
