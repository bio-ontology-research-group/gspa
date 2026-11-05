#!/usr/bin/env python3
"""Evaluate round 2 of the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v2/PLAN.md).

Modes:
  --mode repro    compare output_sha256 of shared arms against round-1 cells (reads no outcome)
  --mode choose   choose (window, weight, margin) per variant (x, r) on development loci (fallback: seen Price-148)
  --mode heldout  evaluate held-out and seen loci at the chosen settings (refuses without --choice FILE)
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from operon_ec_prior.evaluate import (  # noqa: E402
    HELDOUT_SCOPES,
    contrast_rows,
    cost,
    counts,
    fmt_p,
    load_cells,
    slices,
    specs_lookup,
    write_tsv,
)
from row5_masked_context.evaluate import (  # noqa: E402
    genome_block_bootstrap,
    sign_test_one_sided_p,
)

SCHEMA = 'gspa.operon-ec-prior-evaluation/2'
FAMILIES = ('x', 'r')
WINDOW_ORDER = ('op', 'bp5k')
WEIGHT_ORDER = ('1.0', '1.5')
MARGIN_ORDER = ('1', 'inf')
REPRO_ARMS = ('a', 'ashuf', 'noop', 'b_bp5k_1.5', 'bshuf_bp5k_1.5', 'brand_bp5k_1.5')

P_NAMES = {
    'x': 'P-x exclusive vs current GSPA',
    'r': 'P-r relative vs current GSPA',
}
V_NAMES = {
    'x': 'V-x exclusive vs round-1 branch',
    'r': 'V-r relative vs round-1 branch',
}
REF_NAME = 'REF round-1 branch'

DECISION_DEFAULT_ON = 'default on (after a full regression run)'
DECISION_SWITCH = 'switch'
DECISION_NOT_KEPT = 'not kept'

DECISION_RULE = (
    'default on (after a full regression run): P-v verdict systematic improvement, controls pass, '
    'no experimental negative gains a call, no held-out label set and not the seen Price-148 set '
    'with harmed > improved at >= 3 discordant, unconfirmed calls created <= primary net, and '
    'V-v p_harm > 0.05 (not worse than round 1 on its own primary loci); '
    'switch: P-v systematic improvement and controls pass, but any other condition above fails; '
    'not kept: otherwise.'
)


def _is_lost(val) -> bool:
    return val in ('lost', -1, '-1')


def harm_forms(rows: list[dict]) -> dict:
    harmed = [r for r in rows if r['outcome'] == 'harmed']
    return dict(
        harmed=len(harmed),
        lost_call=sum(_is_lost(r['call']) for r in harmed),
        lost_protein_top1=sum(_is_lost(r['protein_top1']) for r in harmed),
        lost_gene_for_ec=sum(_is_lost(r['gene_for_ec']) for r in harmed),
        boosted=sum(bool(r.get('boosted')) for r in harmed),
    )


def verdict(primary: list[dict], all_rows: list[dict], alpha: float = 0.05) -> dict:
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
    if c['p_improve'] <= alpha:
        v = 'systematic improvement' if not failing else 'inconsistent'
    elif c['p_harm'] <= alpha:
        v = 'harm'
    else:
        v = 'no detectable effect'
    return dict(verdict=v, alpha=alpha, primary=c, consistency_failures=failing, bootstrap=boot)


def repro(v2_cells: dict, v1_cells: dict) -> dict:
    all_keys = sorted(set(v1_cells) | set(v2_cells))
    per_arm = {}
    for arm in REPRO_ARMS:
        eq = diff = miss_v2 = miss_v1 = 0
        diff_cells = []
        for cell in all_keys:
            in1 = arm in v1_cells.get(cell, {})
            in2 = arm in v2_cells.get(cell, {})
            if in1 and in2:
                s1 = v1_cells[cell][arm].get('output_sha256')
                s2 = v2_cells[cell][arm].get('output_sha256')
                if s1 == s2 and s1 is not None:
                    eq += 1
                else:
                    diff += 1
                    diff_cells.append(f'{cell[0]}/{cell[1]}')
            elif in1 and not in2:
                miss_v2 += 1
            elif in2 and not in1:
                miss_v1 += 1
        per_arm[arm] = dict(equal=eq, differ=diff, missing_v2=miss_v2, missing_v1=miss_v1,
                            differing_cells=diff_cells)
    totals = dict(
        equal=sum(v['equal'] for v in per_arm.values()),
        differ=sum(v['differ'] for v in per_arm.values()),
        missing_v2=sum(v['missing_v2'] for v in per_arm.values()),
        missing_v1=sum(v['missing_v1'] for v in per_arm.values()),
    )
    ok = totals['differ'] == 0 and totals['missing_v1'] == 0
    return dict(schema=SCHEMA + '/repro', ok=ok, arms=per_arm, totals=totals)


def _choice_table_fam(cells: dict, reg: dict, scopes: tuple, fam: str) -> list[dict]:
    table = []
    for w in WINDOW_ORDER:
        for k in WEIGHT_ORDER:
            for m in MARGIN_ORDER:
                arm = f'{fam}_{w}_{k}_m{m}'
                rows = contrast_rows(cells, reg, scopes, 'a', arm, f'choice_{arm}')
                table.append(dict(arm=arm, window=w, weight=k, margin=m, **counts(rows)))
    return table


def choose_fam(cells: dict, reg: dict, fam: str) -> dict:
    dev_table = _choice_table_fam(cells, reg, ('development',), fam)
    if all(t['discordant'] == 0 for t in dev_table):
        table = _choice_table_fam(cells, reg, ('seen',), fam)
        basis = 'seen_price148_fallback'
    else:
        table = dev_table
        basis = 'development'
    best = sorted(
        table,
        key=lambda t: (
            -t['net'],
            t['harmed'],
            WEIGHT_ORDER.index(t['weight']),
            WINDOW_ORDER.index(t['window']),
            MARGIN_ORDER.index(t['margin']),
        ),
    )[0]
    return dict(
        basis=basis,
        window=best['window'],
        weight=best['weight'],
        margin=best['margin'],
        arm=best['arm'],
        table=table,
        development_table=dev_table,
    )


def choose(cells: dict, reg: dict) -> dict:
    out = {'schema': SCHEMA + '/choice'}
    for fam in FAMILIES:
        out[fam] = choose_fam(cells, reg, fam)
    return out


def decide_variant(p_res: dict, v_res: dict, controls_pass: bool) -> str:
    if p_res['verdict'] != 'systematic improvement' or not controls_pass:
        return DECISION_NOT_KEPT
    cost_d = p_res.get('cost') or {}
    if int(cost_d.get('negatives_gaining_call', 0)) > 0:
        return DECISION_SWITCH
    for ls_counts in (p_res.get('slices_heldout', {}).get('label_set') or {}).values():
        if ls_counts['discordant'] >= 3 and ls_counts['harmed'] > ls_counts['improved']:
            return DECISION_SWITCH
    seen = p_res.get('seen_price148') or {'discordant': 0, 'harmed': 0, 'improved': 0}
    if seen['discordant'] >= 3 and seen['harmed'] > seen['improved']:
        return DECISION_SWITCH
    if int(cost_d.get('unconfirmed_new_calls_on_labelled_proteins', 0)) > p_res['primary']['net']:
        return DECISION_SWITCH
    if v_res['primary']['p_harm'] <= 0.05:
        return DECISION_SWITCH
    return DECISION_DEFAULT_ON


def evaluate_heldout(cells: dict, reg: dict, ch: dict) -> tuple[dict, list[dict], list[tuple[str, str, str]]]:
    xsuf = f"{ch['x']['window']}_{ch['x']['weight']}_m{ch['x']['margin']}"
    rsuf = f"{ch['r']['window']}_{ch['r']['weight']}_m{ch['r']['margin']}"
    x_star = f'x_{xsuf}'
    r_star = f'r_{rsuf}'

    specs = [
        (P_NAMES['x'], 'a', x_star),
        (P_NAMES['r'], 'a', r_star),
        (V_NAMES['x'], 'b_bp5k_1.5', x_star),
        (V_NAMES['r'], 'b_bp5k_1.5', r_star),
        (REF_NAME, 'a', 'b_bp5k_1.5'),
        ('S-x', 'ashuf', f'xshuf_{xsuf}'),
        ('R-x', 'a', f'xrand_{xsuf}'),
        ('S-r', 'ashuf', f'rshuf_{rsuf}'),
        ('R-r', 'a', f'rrand_{rsuf}'),
        ('S-v1', 'ashuf', 'bshuf_bp5k_1.5'),
        ('R-v1', 'a', 'brand_bp5k_1.5'),
        ('N-x', 'a', 'noopx'),
        ('N-r', 'a', 'noopr'),
        ('N-v1', 'a', 'noop'),
        ('I', 'a', 'ashuf'),
    ]
    sens = []
    for fam, chosen_suf in (('x', xsuf), ('r', rsuf)):
        for ww in WINDOW_ORDER:
            for kk in WEIGHT_ORDER:
                for mm in MARGIN_ORDER:
                    suf = f'{ww}_{kk}_m{mm}'
                    if suf != chosen_suf:
                        arm = f'{fam}_{suf}'
                        sens.append((f'sensitivity {arm}', 'a', arm))

    held_genomes = {loc['genome'] for loc in reg['loci'].values() if loc['scope'] in HELDOUT_SCOPES}
    cost_v1 = cost(cells, held_genomes, 'b_bp5k_1.5')
    cost_keys_default = (
        'cells', 'changed_scores', 'new_calls', 'lost_calls', 'new_ec_calls', 'lost_ec_calls',
        'rows_missing', 'unconfirmed_new_calls_on_labelled_proteins', 'negatives_gaining_call', 'boosted_keys',
    )

    summary = dict(
        schema=SCHEMA,
        decision_rule=DECISION_RULE,
        choice={
            fam: {k: ch[fam][k] for k in ('basis', 'window', 'weight', 'margin')}
            for fam in FAMILIES
        },
        contrasts={},
    )
    all_out: list[dict] = []
    all_specs = specs + sens

    for name, x, y in all_specs:
        rows = contrast_rows(cells, reg, HELDOUT_SCOPES, x, y, name)
        all_out += rows
        held = [r for r in rows if r['scope'] != 'seen']
        primary = [r for r in rows if r['scope'] == 'heldout_primary']
        alpha = 0.025 if name.startswith('P-') else 0.05
        res = verdict(primary, held, alpha=alpha)
        res['slices_heldout'] = slices(held)
        res['seen_price148'] = counts([r for r in rows if r['scope'] == 'seen'])
        res['secondary'] = counts([r for r in rows if r['scope'] == 'heldout_secondary'])
        res['harm_forms'] = harm_forms(primary)
        c_y = cost(cells, held_genomes, y)
        res['cost'] = c_y
        res['cost_baseline_x'] = cost(cells, held_genomes, x) if x != 'a' else None
        if name.startswith('V-'):
            keys = sorted(set(cost_keys_default) | set(c_y) | set(cost_v1))
            res['cost_minus_round1'] = {k: int(c_y.get(k, 0)) - int(cost_v1.get(k, 0)) for k in keys}
        else:
            res['cost_minus_round1'] = None
        sha_same = sum(
            1 for (g, cs), arms in cells.items()
            if g in held_genomes and x in arms and y in arms
            and arms[x]['output_sha256'] == arms[y]['output_sha256']
        )
        res['identical_outputs'] = sha_same
        res['cells'] = sum(
            1 for (g, cs), arms in cells.items()
            if g in held_genomes and x in arms and y in arms
        )
        summary['contrasts'][name] = res

    controls_pass = {}
    decision = {}
    i_res = summary['contrasts']['I']
    for v in FAMILIES:
        p_res = summary['contrasts'][P_NAMES[v]]
        v_res = summary['contrasts'][V_NAMES[v]]
        n_res = summary['contrasts'][f'N-{v}']
        s_res = summary['contrasts'][f'S-{v}']
        r_res = summary['contrasts'][f'R-{v}']
        cp = (
            n_res['primary']['discordant'] == 0
            and n_res['identical_outputs'] == n_res['cells']
            and i_res['primary']['discordant'] == 0
            and s_res['primary']['p_improve'] > 0.05
            and s_res['primary']['net'] < p_res['primary']['net']
            and r_res['primary']['p_improve'] > 0.05
            and r_res['primary']['net'] < p_res['primary']['net']
        )
        controls_pass[v] = cp
        decision[v] = decide_variant(p_res, v_res, cp)

    summary['controls_pass'] = controls_pass
    summary['decision'] = decision
    return summary, all_out, all_specs


def format_heldout_tables(summary: dict, all_out: list[dict], all_specs: list[tuple[str, str, str]]) -> str:
    L = [
        '## Contrasts (held-out primary: Fitness Browser reannotations not in Price-148)',
        '',
        '| Contrast | Arms | alpha | Primary improved | Harmed | Net | p (improve) | p (harm) | Secondary imp/harm | Price-148 (seen) imp/harm | Bootstrap net 95 % | Verdict |',
        '|---|---|---:|---:|---:|---:|---:|---:|---|---|---|---|',
    ]
    for name, res in summary['contrasts'].items():
        p = res['primary']
        b = res['bootstrap']
        L.append(
            f"| {name} | `{specs_lookup(all_specs, name)}` | {res['alpha']} | {p['improved']} | {p['harmed']} | {p['net']} | "
            f"{fmt_p(p['p_improve'])} | {fmt_p(p['p_harm'])} | {res['secondary']['improved']}/{res['secondary']['harmed']} | "
            f"{res['seen_price148']['improved']}/{res['seen_price148']['harmed']} | [{b['ci95_low']:.0f}, {b['ci95_high']:.0f}] | {res['verdict']} |"
        )

    L += [
        '',
        '## Cost on held-out genomes (summed over cells)',
        '',
        '| Contrast | Cells | Identical outputs | Changed scores | New calls | Lost calls | New EC calls | Unconfirmed new calls on labelled proteins | Negatives gaining a call | Boosted keys |',
        '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|',
    ]
    for name, res in summary['contrasts'].items():
        c = res['cost']
        L.append(
            f"| {name} | {res['cells']} | {res['identical_outputs']} | {c.get('changed_scores', 0)} | {c.get('new_calls', 0)} | "
            f"{c.get('lost_calls', 0)} | {c.get('new_ec_calls', 0)} | {c.get('unconfirmed_new_calls_on_labelled_proteins', 0)} | "
            f"{c.get('negatives_gaining_call', 0)} | {c.get('boosted_keys', 0)} |"
        )

    L += [
        '',
        '## Harm forms on held-out primary loci',
        '',
        '| Contrast | Primary harmed | Lost call | Lost protein top-1 | Lost gene-for-EC | Harmed & boosted in y |',
        '|---|---:|---:|---:|---:|---:|',
    ]
    for name, res in summary['contrasts'].items():
        hf = res['harm_forms']
        L.append(
            f"| {name} | {hf['harmed']} | {hf['lost_call']} | {hf['lost_protein_top1']} | "
            f"{hf['lost_gene_for_ec']} | {hf['boosted']} |"
        )

    L += [
        '',
        '## V-* cost difference against round-1 branch (cost(y) - cost(b_bp5k_1.5))',
        '',
        '| Contrast | Changed scores Δ | New calls Δ | Lost calls Δ | New EC calls Δ | Unconfirmed new calls Δ | Negatives gaining a call Δ | Boosted keys Δ |',
        '|---|---:|---:|---:|---:|---:|---:|---:|',
    ]
    for name, res in summary['contrasts'].items():
        cm = res.get('cost_minus_round1')
        if cm is None:
            continue
        L.append(
            f"| {name} | {cm.get('changed_scores', 0)} | {cm.get('new_calls', 0)} | {cm.get('lost_calls', 0)} | "
            f"{cm.get('new_ec_calls', 0)} | {cm.get('unconfirmed_new_calls_on_labelled_proteins', 0)} | "
            f"{cm.get('negatives_gaining_call', 0)} | {cm.get('boosted_keys', 0)} |"
        )

    for v in FAMILIES:
        name = P_NAMES[v]
        res = summary['contrasts'][name]
        L += [
            '',
            f'## {name}: slices (held-out primary + secondary; claim sets on primary)',
            '',
            '| Slice | Value | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |',
            '|---|---|---:|---:|---:|---:|---:|---:|',
        ]
        psl = slices([r for r in all_out if r['contrast'] == name and r['scope'] == 'heldout_primary'])
        for k2, val in psl['claim_set'].items():
            L.append(f"| claim set (primary) | {k2} | {val['n']} | {val['improved']} | {val['harmed']} | {val['net']} | {fmt_p(val['p_improve'])} | {val['boosted']} |")
        for key in ('label_set', 'organism_group'):
            for k2, val in res['slices_heldout'][key].items():
                L.append(f"| {key} | {k2} | {val['n']} | {val['improved']} | {val['harmed']} | {val['net']} | {fmt_p(val['p_improve'])} | {val['boosted']} |")
        L.append(f"\nConsistency failures: {', '.join(res['consistency_failures']) or 'none'}")
        gen = psl['genome']
        L.append(
            f"Genomes with discordant primary loci: {sum(1 for val in gen.values() if val['discordant'])}; "
            f"improved > harmed in {sum(1 for val in gen.values() if val['improved'] > val['harmed'])}, "
            f"harmed > improved in {sum(1 for val in gen.values() if val['harmed'] > val['improved'])}"
        )

    L += [
        '',
        '## Controls and decisions',
        '',
        '| Variant | Chosen arm | Primary verdict | Controls pass | Decision |',
        '|---|---|---|---|---|',
    ]
    for v in FAMILIES:
        cinfo = summary['choice'][v]
        arm = f"{v}_{cinfo['window']}_{cinfo['weight']}_m{cinfo['margin']}"
        p_verdict = summary['contrasts'][P_NAMES[v]]['verdict']
        L.append(f"| {v} | `{arm}` | {p_verdict} | {summary['controls_pass'][v]} | {summary['decision'][v]} |")

    return '\n'.join(L) + '\n'


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=('repro', 'choose', 'heldout'), required=True)
    ap.add_argument('--cells', type=Path, required=True)
    ap.add_argument('--v1-cells', type=Path)
    ap.add_argument('--registry', type=Path)
    ap.add_argument('--choice', type=Path)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)

    if a.mode == 'repro':
        if a.v1_cells is None:
            print('repro mode requires --v1-cells', file=sys.stderr)
            return 2
        v2_cells = load_cells(a.cells)
        v1_cells = load_cells(a.v1_cells)
        rep = repro(v2_cells, v1_cells)
        (a.out / 'repro.json').write_text(json.dumps(rep, indent=1, sort_keys=True) + '\n')
        lines = [
            '| Arm | Equal | Differ | Missing in v2 | Missing in v1 |',
            '|---|---:|---:|---:|---:|',
        ]
        for arm in REPRO_ARMS:
            r = rep['arms'][arm]
            lines.append(f"| `{arm}` | {r['equal']} | {r['differ']} | {r['missing_v2']} | {r['missing_v1']} |")
        t = rep['totals']
        lines.append(f"| **total** | {t['equal']} | {t['differ']} | {t['missing_v2']} | {t['missing_v1']} |")
        lines.append(f"\nReproduction check ok: {rep['ok']}")
        print('\n'.join(lines))
        return 0 if rep['ok'] else 1

    if a.registry is None or not a.registry.is_file():
        print('choose/heldout modes require --registry', file=sys.stderr)
        return 2
    reg = json.loads(a.registry.read_text())
    cells = load_cells(a.cells)

    if a.mode == 'choose':
        ch = choose(cells, reg)
        (a.out / 'parameter_choice_v2.json').write_text(json.dumps(ch, indent=1, sort_keys=True) + '\n')
        lines = []
        for fam in FAMILIES:
            fc = ch[fam]
            lines += [
                f'## Variant `{fam}` (basis: {fc["basis"]})',
                '',
                '| Window | Weight | Margin | Loci × claim set | Improved | Harmed | Net | p (improve) |',
                '|---|---|---|---:|---:|---:|---:|---:|',
            ]
            for t in fc['table']:
                lines.append(
                    f"| {t['window']} | {t['weight']} | {t['margin']} | {t['n']} | {t['improved']} | "
                    f"{t['harmed']} | {t['net']} | {fmt_p(t['p_improve'])} |"
                )
            lines.append(f"\nChosen `{fam}`: window {fc['window']}, weight {fc['weight']}, margin {fc['margin']}")
            if fc['basis'] != 'development':
                lines.append(
                    'Development table (all-zero): '
                    + '; '.join(f"{t['window']}/{t['weight']}/m{t['margin']}: {t['discordant']} discordant" for t in fc['development_table'])
                )
            lines.append('')
        text = '\n'.join(lines).rstrip() + '\n'
        (a.out / 'tables.md').write_text(text)
        print(text, end='')
        return 0

    if a.choice is None or not a.choice.is_file():
        print('refusing: held-out evaluation needs the parameter choice (--choice)', file=sys.stderr)
        return 2
    ch = json.loads(a.choice.read_text())
    summary, all_out, all_specs = evaluate_heldout(cells, reg, ch)
    tsv_path = a.out / 'outcomes.tsv'
    write_tsv(all_out, tsv_path)
    with gzip.open(a.out / 'outcomes.tsv.gz', 'wb') as gz:
        gz.write(tsv_path.read_bytes())
    (a.out / 'summary.json').write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n')
    tables_text = format_heldout_tables(summary, all_out, all_specs)
    (a.out / 'tables.md').write_text(tables_text)
    print(tables_text, end='')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
