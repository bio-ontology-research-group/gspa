#!/usr/bin/env python3
"""Evaluate round 3 of the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v3/PLAN.md).

Modes:
  --mode choose   choose margin on selection genomes (Price split == 'calibration', label_set in {'fb_new', 'price148'})
  --mode test     evaluate test genomes (Price split == 'test') at the chosen margin (refuses without --choice FILE)
  --mode repro    compare output_sha256 of shared arms against round-2 cells
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from operon_ec_prior.evaluate import (  # noqa: E402
    CLAIM_SETS,
    contrast_rows,
    cost,
    counts,
    fmt_p,
    load_cells,
    slices,
    specs_lookup,
    write_tsv,
)
from operon_ec_prior.evaluate_v2 import (  # noqa: E402
    harm_forms,
    verdict as verdict_v2,
)
from operon_ec_prior.jobs_v3 import price_genome_splits  # noqa: E402
from row5_masked_context.evaluate import genome_block_bootstrap  # noqa: E402

SCHEMA = 'gspa.operon-ec-prior-evaluation/3'
MARGINS = ('0.25', '0.5', '1', '2', '4', 'inf')
SELECTION_LABEL_SETS = ('fb_new', 'price148')
TEST_SCOPES = ('fb_test', 'price_swissprot', 'price148_test')
TEST_SCOPE_BY_LABEL_SET = {
    'fb_new': 'fb_test',
    'price_swissprot': 'price_swissprot',
    'price148': 'price148_test',
}
REPRO_ARMS = (
    'a',
    'ashuf',
    'noopx',
    'x_bp5k_1.5_m1',
    'x_bp5k_1.5_minf',
    'xshuf_bp5k_1.5_m1',
    'xrand_bp5k_1.5_m1',
    'xshuf_bp5k_1.5_minf',
    'xrand_bp5k_1.5_minf',
)

SELECTION_RULE = (
    'eligible = margins with harm_rate <= harm_rate(inf) (+1e-12) (inf always eligible); '
    'choose eligible margin with largest net (improved - harmed); ties -> larger margin (inf largest).'
)

DECISION_DEFAULT_ON = 'default on (after a full regression run)'
DECISION_SWITCH = 'switch'
DECISION_NOT_KEPT = 'not kept'

DECISION_RULE = (
    'default on (after a full regression run): T1 systematic improvement, controls pass, '
    'price_swissprot not harmed > improved at >= 3 discordant, '
    'unconfirmed new calls on labelled proteins (T1 cost) <= T1 fb_test net, '
    'no experimental negative gains a call, and T2 p_harm > 0.05 (or m* = inf); '
    'switch: T1 systematic improvement and controls pass, but another condition fails; '
    'not kept: otherwise.'
)


def arm(m: str) -> str:
    return f'x_bp5k_1.5_m{m}'


def load_cells_for_genomes(cells_dir: Path, allowed_genomes: set[str],
                           forbidden_genomes: set[str] | None = None) -> dict:
    """Load only cells belonging to allowed_genomes (and the seven claim sets), never reading forbidden genomes."""
    out: dict = defaultdict(dict)
    cs_set = set(CLAIM_SETS)
    for g in sorted(allowed_genomes):
        if forbidden_genomes and g in forbidden_genomes:
            raise AssertionError(f'refusing to read forbidden genome {g}')
        gdir = Path(cells_dir) / g
        if not gdir.is_dir():
            continue
        for f in sorted(gdir.glob('*/*.retained.json')):
            cs = f.parent.name
            if cs not in cs_set:
                continue
            arm_name = f.name[:-len('.retained.json')]
            out[(g, cs)][arm_name] = json.loads(f.read_text())
    if forbidden_genomes:
        assert not ({g for g, _ in out} & forbidden_genomes), 'forbidden genome cell was read'
    return out


def _filter_cells_mapping(cells: dict | Path, allowed_genomes: set[str],
                          forbidden_genomes: set[str] | None = None) -> dict:
    if isinstance(cells, (Path, str)):
        return load_cells_for_genomes(Path(cells), allowed_genomes, forbidden_genomes)
    cs_set = set(CLAIM_SETS)
    out = {}
    for g, cs in sorted(cells.keys()):
        if g in allowed_genomes and cs in cs_set:
            out[(g, cs)] = cells[(g, cs)]
    if forbidden_genomes:
        assert not ({g for g, _ in out} & forbidden_genomes), 'forbidden genome cell was included'
    return out


def _selection_registry(reg: dict, sel_genomes: set[str]) -> dict:
    loci = {}
    for lid, loc in (reg.get('loci') or {}).items():
        if (
            loc.get('group') == 'price'
            and loc.get('split') == 'calibration'
            and loc.get('genome') in sel_genomes
            and loc.get('label_set') in SELECTION_LABEL_SETS
        ):
            c = dict(loc)
            c['scope'] = 'selection'
            loci[lid] = c
    return dict(reg, loci=loci)


def _test_registry(reg: dict, test_genomes: set[str]) -> dict:
    loci = {}
    for lid, loc in (reg.get('loci') or {}).items():
        if (
            loc.get('group') == 'price'
            and loc.get('split') == 'test'
            and loc.get('genome') in test_genomes
            and loc.get('label_set') in TEST_SCOPE_BY_LABEL_SET
        ):
            c = dict(loc)
            c['scope'] = TEST_SCOPE_BY_LABEL_SET[loc['label_set']]
            loci[lid] = c
    return dict(reg, loci=loci)


def choose(cells: dict | Path, reg: dict) -> dict:
    sel_genomes, test_genomes = price_genome_splits(reg)
    sel_cells = _filter_cells_mapping(cells, sel_genomes, forbidden_genomes=test_genomes)
    assert not any(g in test_genomes for g, _ in sel_cells), 'test-genome cell present in selection cells'
    sel_reg = _selection_registry(reg, sel_genomes)

    table = []
    for m in MARGINS:
        a_m = arm(m)
        rows = contrast_rows(sel_cells, sel_reg, ('selection',), 'a', a_m, f'choice_m{m}')
        c = counts(rows)
        harm_rate = (c['harmed'] / c['discordant']) if c['discordant'] > 0 else 0.0
        table.append(dict(margin=m, arm=a_m, **c, harm_rate=harm_rate))

    inf_row = next(t for t in table if t['margin'] == 'inf')
    inf_hr = inf_row['harm_rate']
    for t in table:
        t['eligible'] = (t['margin'] == 'inf') or (t['harm_rate'] <= inf_hr + 1e-12)

    eligible = [t for t in table if t['eligible']]
    best = max(eligible, key=lambda t: (t['net'], MARGINS.index(t['margin'])))
    return dict(
        schema=SCHEMA + '/choice',
        rule=SELECTION_RULE,
        margin=best['margin'],
        arm=best['arm'],
        harm_rate_inf=inf_hr,
        table=table,
    )


def verdict_test(fb_test_rows: list[dict], sp_rows: list[dict], alpha: float = 0.05) -> dict:
    """Verdict (alpha 0.05) on fb_test rows, checking claim_set slices on fb_test and price_swissprot."""
    # Reuse evaluate_v2.verdict where primary=fb_test_rows and all_rows=fb_test_rows + sp_rows,
    # and enforce the exact v3 consistency conditions.
    base = verdict_v2(fb_test_rows, fb_test_rows + sp_rows, alpha=alpha)
    c = base['primary']
    psl = slices(fb_test_rows)
    sp_c = counts(sp_rows)
    failing = []
    for k, v in psl['claim_set'].items():
        if v['discordant'] >= 3 and v['improved'] < v['harmed']:
            failing.append(f'primary claim_set={k}')
    if sp_c['discordant'] >= 3 and sp_c['improved'] < sp_c['harmed']:
        failing.append('label_set=price_swissprot')
    if c['p_improve'] <= alpha:
        v = 'systematic improvement' if not failing else 'inconsistent'
    elif c['p_harm'] <= alpha:
        v = 'harm'
    else:
        v = 'no detectable effect'
    return dict(verdict=v, alpha=alpha, primary=c, fb_test=c, consistency_failures=failing, bootstrap=base['bootstrap'])


def decide(t1_res: dict, t2_res: dict, controls_pass: bool, m_star: str) -> str:
    if t1_res['verdict'] != 'systematic improvement' or not controls_pass:
        return DECISION_NOT_KEPT
    sp = t1_res.get('price_swissprot') or {'discordant': 0, 'harmed': 0, 'improved': 0}
    if sp['discordant'] >= 3 and sp['harmed'] > sp['improved']:
        return DECISION_SWITCH
    cost_d = t1_res.get('cost') or {}
    if int(cost_d.get('negatives_gaining_call', 0)) > 0:
        return DECISION_SWITCH
    fb_counts = t1_res.get('fb_test') or t1_res.get('primary') or {'net': 0}
    if int(cost_d.get('unconfirmed_new_calls_on_labelled_proteins', 0)) > fb_counts['net']:
        return DECISION_SWITCH
    if m_star != 'inf':
        t2_fb = t2_res.get('fb_test') or t2_res.get('primary') or {'p_harm': 1.0}
        if t2_fb['p_harm'] <= 0.05:
            return DECISION_SWITCH
    return DECISION_DEFAULT_ON


def evaluate_test(cells: dict | Path, reg: dict, ch: dict) -> tuple[dict, list[dict], list[tuple[str, str, str]]]:
    sel_genomes, test_genomes = price_genome_splits(reg)
    test_cells = _filter_cells_mapping(cells, test_genomes, forbidden_genomes=sel_genomes)
    assert not any(g in sel_genomes for g, _ in test_cells), 'selection-genome cell present in test cells'
    test_reg = _test_registry(reg, test_genomes)

    m_star = str(ch['margin'])
    if m_star not in MARGINS:
        raise ValueError(f'invalid chosen margin {m_star!r}; expected one of {MARGINS}')
    x_star = arm(m_star)
    x_inf = arm('inf')

    specs = [
        ('T1', 'a', x_star),
        ('T0', 'a', x_inf),
        ('T2', x_inf, x_star),
        ('S', 'ashuf', f'xshuf_bp5k_1.5_m{m_star}'),
        ('R', 'a', f'xrand_bp5k_1.5_m{m_star}'),
        ('N', 'a', 'noopx'),
        ('I', 'a', 'ashuf'),
    ]

    summary = dict(
        schema=SCHEMA,
        selection_rule=SELECTION_RULE,
        decision_rule=DECISION_RULE,
        choice=dict(margin=m_star, arm=x_star),
        contrasts={},
    )
    all_out: list[dict] = []

    for name, x, y in specs:
        rows = contrast_rows(test_cells, test_reg, TEST_SCOPES, x, y, name)
        all_out += rows
        fb_rows = [r for r in rows if r['scope'] == 'fb_test']
        sp_rows = [r for r in rows if r['scope'] == 'price_swissprot']
        p148_rows = [r for r in rows if r['scope'] == 'price148_test']

        if name == 'T2' and m_star == 'inf':
            c_fb = counts(fb_rows)
            res = dict(
                verdict='not applicable',
                applicable=False,
                alpha=0.05,
                primary=c_fb,
                fb_test=c_fb,
                consistency_failures=[],
                bootstrap=genome_block_bootstrap(fb_rows),
            )
        else:
            res = verdict_test(fb_rows, sp_rows, alpha=0.05)
            res['applicable'] = True

        res['x'] = x
        res['y'] = y
        res['arms'] = f'{x} -> {y}'
        res['price_swissprot'] = counts(sp_rows)
        res['price148_test'] = counts(p148_rows)
        fb_slices = slices(fb_rows)
        res['slices_fb_test'] = fb_slices
        res['claim_set_slices'] = fb_slices['claim_set']
        res['harm_forms'] = harm_forms(fb_rows)
        res['cost'] = cost(test_cells, test_genomes, y)
        res['cost_baseline_x'] = cost(test_cells, test_genomes, x) if x != 'a' else None
        sha_same = sum(
            1 for (g, cs), arms in test_cells.items()
            if g in test_genomes and x in arms and y in arms
            and arms[x]['output_sha256'] == arms[y]['output_sha256']
        )
        res['identical_outputs'] = sha_same
        res['cells'] = sum(
            1 for (g, cs), arms in test_cells.items()
            if g in test_genomes and x in arms and y in arms
        )
        summary['contrasts'][name] = res

    t1 = summary['contrasts']['T1']
    t2 = summary['contrasts']['T2']
    s_res = summary['contrasts']['S']
    r_res = summary['contrasts']['R']
    n_res = summary['contrasts']['N']
    i_res = summary['contrasts']['I']

    n_zero_disc = (
        n_res['fb_test']['discordant'] == 0
        and n_res['price_swissprot']['discordant'] == 0
        and n_res['price148_test']['discordant'] == 0
    )
    i_zero_disc = (
        i_res['fb_test']['discordant'] == 0
        and i_res['price_swissprot']['discordant'] == 0
        and i_res['price148_test']['discordant'] == 0
    )
    controls_pass = (
        n_res['cells'] > 0
        and n_res['identical_outputs'] == n_res['cells']
        and n_zero_disc
        and i_zero_disc
        and s_res['fb_test']['p_improve'] > 0.05
        and s_res['fb_test']['net'] < t1['fb_test']['net']
        and r_res['fb_test']['p_improve'] > 0.05
        and r_res['fb_test']['net'] < t1['fb_test']['net']
    )

    summary['controls_pass'] = controls_pass
    summary['t2_better_than_inf'] = (t2['verdict'] == 'systematic improvement')
    summary['decision'] = decide(t1, t2, controls_pass, m_star)
    return summary, all_out, specs


def repro(v3_cells: dict, v2_cells: dict) -> dict:
    all_keys = sorted(set(v2_cells) | set(v3_cells))
    per_arm = {}
    for arm_name in REPRO_ARMS:
        eq = diff = miss_v3 = miss_v2 = 0
        diff_cells = []
        for cell in all_keys:
            in2 = arm_name in v2_cells.get(cell, {})
            in3 = arm_name in v3_cells.get(cell, {})
            if in2 and in3:
                s2 = v2_cells[cell][arm_name].get('output_sha256')
                s3 = v3_cells[cell][arm_name].get('output_sha256')
                if s2 == s3 and s2 is not None:
                    eq += 1
                else:
                    diff += 1
                    diff_cells.append(f'{cell[0]}/{cell[1]}')
            elif in2 and not in3:
                miss_v3 += 1
            elif in3 and not in2:
                miss_v2 += 1
        per_arm[arm_name] = dict(
            equal=eq,
            differ=diff,
            missing_v3=miss_v3,
            missing_v2=miss_v2,
            differing_cells=diff_cells,
        )
    totals = dict(
        equal=sum(v['equal'] for v in per_arm.values()),
        differ=sum(v['differ'] for v in per_arm.values()),
        missing_v3=sum(v['missing_v3'] for v in per_arm.values()),
        missing_v2=sum(v['missing_v2'] for v in per_arm.values()),
    )
    ok = totals['differ'] == 0
    return dict(schema=SCHEMA + '/repro', ok=ok, arms=per_arm, totals=totals)


def format_choose_tables(ch: dict) -> str:
    lines = [
        '## Margin selection on selection genomes (calibration split; fb_new + price148)',
        '',
        '| Margin | Arm | Loci × claim set | Improved | Harmed | Net | Harm rate | p (improve) | Eligible |',
        '|---|---|---:|---:|---:|---:|---:|---:|---|',
    ]
    for t in ch['table']:
        lines.append(
            f"| {t['margin']} | `{t['arm']}` | {t['n']} | {t['improved']} | {t['harmed']} | "
            f"{t['net']} | {t['harm_rate']:.4f} | {fmt_p(t['p_improve'])} | {t['eligible']} |"
        )
    lines.append(f"\nRule: {ch['rule']}")
    lines.append(f"Chosen margin: {ch['margin']} (`{ch['arm']}`)")
    return '\n'.join(lines) + '\n'


def format_test_tables(summary: dict, all_out: list[dict], specs: list[tuple[str, str, str]]) -> str:
    L = [
        '## Contrasts on test genomes (primary: Fitness Browser reannotations fb_test)',
        '',
        '| Contrast | Arms | fb_test improved | fb_test harmed | fb_test net | p (improve) | p (harm) | Swiss-Prot imp/harm | Price-148 imp/harm | Bootstrap net 95 % | Verdict |',
        '|---|---|---:|---:|---:|---:|---:|---|---|---|---|',
    ]
    for name, res in summary['contrasts'].items():
        p = res['fb_test']
        b = res['bootstrap']
        sp = res['price_swissprot']
        p148 = res['price148_test']
        L.append(
            f"| {name} | `{specs_lookup(specs, name)}` | {p['improved']} | {p['harmed']} | {p['net']} | "
            f"{fmt_p(p['p_improve'])} | {fmt_p(p['p_harm'])} | {sp['improved']}/{sp['harmed']} | "
            f"{p148['improved']}/{p148['harmed']} | [{b['ci95_low']:.0f}, {b['ci95_high']:.0f}] | {res['verdict']} |"
        )

    L += [
        '',
        '## Cost on test genomes (summed over cells)',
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
        '## Harm forms on fb_test loci',
        '',
        '| Contrast | fb_test harmed | Lost call | Lost protein top-1 | Lost gene-for-EC | Harmed & boosted in y |',
        '|---|---:|---:|---:|---:|---:|',
    ]
    for name, res in summary['contrasts'].items():
        hf = res['harm_forms']
        L.append(
            f"| {name} | {hf['harmed']} | {hf['lost_call']} | {hf['lost_protein_top1']} | "
            f"{hf['lost_gene_for_ec']} | {hf['boosted']} |"
        )

    t1_res = summary['contrasts']['T1']
    L += [
        '',
        '## T1 claim-set slices on fb_test',
        '',
        '| Claim set | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |',
        '|---|---:|---:|---:|---:|---:|---:|',
    ]
    for cs, val in t1_res['claim_set_slices'].items():
        L.append(
            f"| {cs} | {val['n']} | {val['improved']} | {val['harmed']} | "
            f"{val['net']} | {fmt_p(val['p_improve'])} | {val['boosted']} |"
        )
    L.append(f"\nConsistency failures: {', '.join(t1_res['consistency_failures']) or 'none'}")
    gen = t1_res['slices_fb_test']['genome']
    L.append(
        f"Genomes with discordant fb_test loci: {sum(1 for val in gen.values() if val['discordant'])}; "
        f"improved > harmed in {sum(1 for val in gen.values() if val['improved'] > val['harmed'])}, "
        f"harmed > improved in {sum(1 for val in gen.values() if val['harmed'] > val['improved'])}"
    )

    L += [
        '',
        '## Controls and decision',
        '',
        '| Chosen margin | Chosen arm | T1 verdict | T2 verdict | T2 better than inf | Controls pass | Decision |',
        '|---|---|---|---|---|---|---|',
        (
            f"| {summary['choice']['margin']} | `{summary['choice']['arm']}` | {t1_res['verdict']} | "
            f"{summary['contrasts']['T2']['verdict']} | {summary['t2_better_than_inf']} | "
            f"{summary['controls_pass']} | {summary['decision']} |"
        ),
    ]
    return '\n'.join(L) + '\n'


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=('repro', 'choose', 'test'), required=True)
    ap.add_argument('--cells', type=Path, required=True)
    ap.add_argument('--v2-cells', type=Path)
    ap.add_argument('--registry', type=Path)
    ap.add_argument('--choice', type=Path)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)

    if a.mode == 'repro':
        if a.v2_cells is None:
            print('repro mode requires --v2-cells', file=sys.stderr)
            return 2
        v3_cells = load_cells(a.cells)
        v2_cells = load_cells(a.v2_cells)
        rep = repro(v3_cells, v2_cells)
        (a.out / 'repro.json').write_text(json.dumps(rep, indent=1, sort_keys=True) + '\n')
        lines = [
            '| Arm | Equal | Differ | Missing in v3 | Missing in v2 |',
            '|---|---:|---:|---:|---:|',
        ]
        for arm_name in REPRO_ARMS:
            r = rep['arms'][arm_name]
            lines.append(f"| `{arm_name}` | {r['equal']} | {r['differ']} | {r['missing_v3']} | {r['missing_v2']} |")
        t = rep['totals']
        lines.append(f"| **total** | {t['equal']} | {t['differ']} | {t['missing_v3']} | {t['missing_v2']} |")
        lines.append(f"\nReproduction check ok: {rep['ok']}")
        table_text = '\n'.join(lines) + '\n'
        (a.out / 'tables.md').write_text(table_text)
        print(table_text, end='')
        return 0 if rep['ok'] else 1

    if a.registry is None or not a.registry.is_file():
        print('choose/test modes require --registry', file=sys.stderr)
        return 2
    reg = json.loads(a.registry.read_text())

    if a.mode == 'choose':
        ch = choose(a.cells, reg)
        (a.out / 'parameter_choice_v3.json').write_text(json.dumps(ch, indent=1, sort_keys=True) + '\n')
        text = format_choose_tables(ch)
        (a.out / 'tables.md').write_text(text)
        print(text, end='')
        return 0

    if a.choice is None or not a.choice.is_file():
        print('refusing: test evaluation needs the parameter choice (--choice)', file=sys.stderr)
        return 2
    ch = json.loads(a.choice.read_text())
    summary, all_out, specs = evaluate_test(a.cells, reg, ch)
    tsv_path = a.out / 'outcomes.tsv'
    write_tsv(all_out, tsv_path)
    with gzip.open(a.out / 'outcomes.tsv.gz', 'wb') as gz:
        gz.write(tsv_path.read_bytes())
    (a.out / 'summary.json').write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n')
    tables_text = format_test_tables(summary, all_out, specs)
    (a.out / 'tables.md').write_text(tables_text)
    print(tables_text, end='')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
