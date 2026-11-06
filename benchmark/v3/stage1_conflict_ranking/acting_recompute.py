#!/usr/bin/env python3
"""Recompute the 423-locus acting-agent comparison with Stage-1 posteriors re-derived from the
new integrated tables (`off` vs `on`, plus `rank_by_raw_seq`).

Can read posteriors from:
  1. `cells_dir` containing `ec6-0` .. `ec6-21` cell folders (each with `receipt.json` and
     `pair-off-on/{labelled,changed}.tsv.gz`), and/or
  2. an explicit `acting_ec6` batch directory containing per-genome `pair-off-on/{labelled,changed}.tsv.gz`.

Also provides `extract_public_bundle_protein_ids(public_json, layout_dir)` (label-free, using only
`public.json` and `*.layout.tsv` SHA-256 protein hashes) so `evaluate.py --write-protein-ids`
can include all `public.json` locus proteins in `protein_ids.json` without reading `truth.json`.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from gapfix_regression.evaluate import _write_tsv, sign_test_one_sided_p  # noqa: E402

SCHEMA = 'gspa.stage1-conflict-ranking-acting-comparison/1'

PSEUDOMONAS_SELECTION_GENOMES = frozenset({
    'GCF_000327065.1',
    'GCF_000698265.1',
    'GCF_001307155.1',
    'GCF_001307275.1',
    'GCF_001440325.1',
    'GCF_001623525.1',
    'GCF_001625455.1',
})

ACTING_SLICE_COLUMNS = [
    'slice_name',
    'n_cases',
    'raw_seq_correct',
    'raw_seq_harmful',
    'raw_seq_unconfirmed',
    'stage1_off_correct',
    'stage1_off_harmful',
    'stage1_off_unconfirmed',
    'stage1_on_correct',
    'stage1_on_harmful',
    'stage1_on_unconfirmed',
    'on_vs_off_both',
    'on_vs_off_on_only',
    'on_vs_off_off_only',
    'on_vs_off_neither',
    'on_vs_off_p_improve',
    'on_vs_off_p_worse',
    'on_vs_off_p_two_sided',
    'raw_vs_off_both',
    'raw_vs_off_raw_only',
    'raw_vs_off_off_only',
    'raw_vs_off_neither',
    'raw_vs_off_p_two_sided',
    'on_vs_raw_both',
    'on_vs_raw_on_only',
    'on_vs_raw_raw_only',
    'on_vs_raw_neither',
    'on_vs_raw_p_improve',
    'on_vs_raw_p_worse',
    'on_vs_raw_p_two_sided',
]

DISCORDANT_79_COLUMNS = [
    'anomaly_id',
    'genome_id',
    'protein_id',
    'selection_or_test_genome',
    'prior_bucket',
    'positive_ecs',
    'raw_top_ec',
    'stage1_off_top_ec',
    'stage1_on_top_ec',
    'raw_correct',
    'stage1_off_correct',
    'stage1_on_correct',
    'stage1_off_top_score',
    'stage1_on_top_score',
    'transition',
]


def make_public_protein_id(genome_id: str, protein_id: str) -> str:
    h = hashlib.sha256(f'acting-agent-v1|prot|{genome_id}|{protein_id}'.encode('utf-8')).hexdigest()[:24]
    return f'P_{h}'


def make_case_id(genome_id: str, protein_id: str) -> str:
    h = hashlib.sha256(f'acting-agent-v1|{genome_id}|{protein_id}'.encode('utf-8')).hexdigest()[:24]
    return f'AA_{h}'


def extract_public_bundle_protein_ids(
    public_json: Path | str | None,
    layout_dir: Path | str | None,
) -> dict[str, list[str]]:
    """Map `P_<24 hex>` protein IDs in `public.json` back to `(genome_id, protein_id)` using only
    the genome layout TSVs (`*.layout.tsv`), without reading `truth.json`.
    """
    if not public_json or not Path(public_json).is_file():
        return {}
    if not layout_dir or not Path(layout_dir).is_dir():
        return {}

    pub = json.loads(Path(public_json).read_text(encoding='utf-8'))
    wanted_pub_pids = {
        str(c.get('protein_id') or (c.get('locus') or {}).get('protein_id') or '').strip()
        for c in pub.get('cases', [])
    }
    wanted_pub_pids.discard('')

    by_genome: dict[str, set[str]] = defaultdict(set)
    for lf in sorted(Path(layout_dir).glob('*.layout.tsv')):
        asm = lf.name[: -len('.layout.tsv')]
        with lf.open('r', encoding='utf-8') as fh:
            header = fh.readline()
            if not header:
                continue
            for line in fh:
                pid = line.split('\t', 1)[0].strip()
                if not pid:
                    continue
                if make_public_protein_id(asm, pid) in wanted_pub_pids:
                    by_genome[asm].add(pid)
    return {g: sorted(pids) for g, pids in sorted(by_genome.items())}


def _norm_ec(fid: str) -> str:
    s = (fid or '').strip()
    if not s:
        return ''
    return s if s.startswith('EC:') else f'EC:{s}'


def _tie_key(fid: str) -> tuple[int, ...]:
    return tuple(-ord(ch) for ch in (fid or ''))


def candidate_raw_score(cand: dict) -> float:
    claims = cand.get('supporting_claims') or []
    best = None
    for cl in claims:
        if isinstance(cl, dict) and cl.get('raw_score') is not None:
            val = float(cl['raw_score'])
            if best is None or val > best:
                best = val
    if best is not None:
        return best
    if cand.get('raw_sequence_score') is not None:
        return float(cand['raw_sequence_score'])
    if cand.get('max_raw_score') is not None:
        return float(cand['max_raw_score'])
    return 0.0


def solve_by_raw_seq(candidates: list[dict], posterior_map: dict[str, float] | None = None) -> str:
    if not candidates:
        return ''
    best_fid = ''
    best_key = None
    for c in candidates:
        fid = _norm_ec(c.get('function_id', ''))
        raw_s = candidate_raw_score(c)
        post_s = (
            float(posterior_map.get(fid, c.get('current_posterior', 0.0)))
            if posterior_map is not None
            else float(c.get('current_posterior', 0.0))
        )
        key = (round(raw_s, 9), round(post_s, 6), _tie_key(fid))
        if best_key is None or key > best_key:
            best_key = key
            best_fid = fid
    return best_fid


def solve_by_posterior(candidates: list[dict], posterior_map: dict[str, float] | None = None) -> tuple[str, float]:
    if not candidates:
        return '', 0.0
    best_fid = ''
    best_post = 0.0
    best_key = None
    for c in candidates:
        fid = _norm_ec(c.get('function_id', ''))
        post_s = (
            float(posterior_map.get(fid, c.get('current_posterior', 0.0)))
            if posterior_map is not None
            else float(c.get('current_posterior', 0.0))
        )
        raw_s = candidate_raw_score(c)
        key = (round(post_s, 6), round(raw_s, 9), _tie_key(fid))
        if best_key is None or key > best_key:
            best_key = key
            best_fid = fid
            best_post = post_s
    return best_fid, best_post


def classify_case_outcome(candidates: list[dict], chosen_fid: str, truth_entry: dict) -> str:
    fid = _norm_ec(chosen_fid)
    if not fid:
        return 'abstained'
    positives = {_norm_ec(x) for x in (truth_entry.get('positives') or []) if x}
    negatives = {_norm_ec(x) for x in (truth_entry.get('negatives') or []) if x}
    if fid in positives:
        return 'correct'

    s1_top = ''
    for c in candidates:
        if c.get('current_stage1_rank') == 1:
            s1_top = _norm_ec(c.get('function_id', ''))
            break
    if not s1_top and candidates:
        s1_top, _ = solve_by_posterior(candidates, None)

    if fid in negatives or (s1_top and s1_top in positives and fid != s1_top):
        return 'harmful'
    return 'unconfirmed'


def sign_test_two_sided_p(k_a: int, k_b: int) -> float:
    n = k_a + k_b
    if n <= 0:
        return 1.0
    p1 = sign_test_one_sided_p(k_a, n)
    p2 = sign_test_one_sided_p(k_b, n)
    return min(1.0, 2.0 * min(p1, p2))


def load_ec6_pair_scores(cells_dir: Path | str | None) -> dict[str, dict]:
    """Discover `ec6-*` cells (or per-genome pair folders) under `cells_dir` and return per-genome
    EC score maps `{genome: {'scores_a': {pid: {ec_fid: float}}, 'scores_b': {pid: {ec_fid: float}}, 'changed_pids': set}}`.
    """
    if cells_dir is None or not Path(cells_dir).is_dir():
        return {}
    cdir = Path(cells_dir)
    out: dict[str, dict] = {}

    rec_paths = sorted(cdir.glob('ec6-*/receipt.json'))
    if not rec_paths:
        rec_paths = [
            rp for rp in sorted(cdir.glob('*/receipt.json'))
            if 'ec6' in rp.parent.name
        ]

    for rp in rec_paths:
        rec = json.loads(rp.read_text(encoding='utf-8'))
        cell = rec.get('cell', {})
        genome = (cell.get('assembly') or rec.get('genome') or '').strip()
        pair_dir = rp.parent / 'pair-off-on'
        if not genome or not (pair_dir / 'pair.json').is_file():
            continue
        scores_a: dict[str, dict[str, float]] = defaultdict(dict)
        scores_b: dict[str, dict[str, float]] = defaultdict(dict)
        pub_to_real: dict[str, str] = {}
        changed_keys: set[tuple[str, str]] = set()

        for gz_name, is_chg in (('labelled.tsv.gz', False), ('changed.tsv.gz', True)):
            gz_path = pair_dir / gz_name
            if not gz_path.is_file():
                continue
            with gzip.open(gz_path, 'rt', encoding='utf-8') as fh:
                for r in csv.DictReader(fh, delimiter='\t'):
                    if r.get('type') != 'EC':
                        continue
                    pid = r['protein_id'].strip()
                    pub_pid = make_public_protein_id(genome, pid)
                    pub_to_real[pub_pid] = pid
                    fid = _norm_ec(r['function_id'])
                    sa = float(r['score_a'])
                    sb = float(r['score_b'])
                    scores_a[pid][fid] = sa
                    scores_b[pid][fid] = sb
                    scores_a[pub_pid][fid] = sa
                    scores_b[pub_pid][fid] = sb
                    if is_chg:
                        changed_keys.add((pid, fid))
                        changed_keys.add((pub_pid, fid))

        out[genome] = {
            'scores_a': dict(scores_a),
            'scores_b': dict(scores_b),
            'pub_to_real': pub_to_real,
            'changed_keys': changed_keys,
            'cell': rp.parent.name,
            'off_equals_rel': rec.get('off_equals_rel'),
        }
    return out


def _summarize_slice(slice_name: str, case_rows: list[dict]) -> dict:
    n = len(case_rows)
    raw_c = sum(1 for r in case_rows if r['raw_outcome'] == 'correct')
    raw_h = sum(1 for r in case_rows if r['raw_outcome'] == 'harmful')
    raw_u = sum(1 for r in case_rows if r['raw_outcome'] == 'unconfirmed')

    off_c = sum(1 for r in case_rows if r['off_outcome'] == 'correct')
    off_h = sum(1 for r in case_rows if r['off_outcome'] == 'harmful')
    off_u = sum(1 for r in case_rows if r['off_outcome'] == 'unconfirmed')

    on_c = sum(1 for r in case_rows if r['on_outcome'] == 'correct')
    on_h = sum(1 for r in case_rows if r['on_outcome'] == 'harmful')
    on_u = sum(1 for r in case_rows if r['on_outcome'] == 'unconfirmed')

    # on vs off
    on_off_both = sum(1 for r in case_rows if r['on_correct'] and r['off_correct'])
    on_off_on_only = sum(1 for r in case_rows if r['on_correct'] and not r['off_correct'])
    on_off_off_only = sum(1 for r in case_rows if not r['on_correct'] and r['off_correct'])
    on_off_neither = sum(1 for r in case_rows if not r['on_correct'] and not r['off_correct'])
    d_on_off = on_off_on_only + on_off_off_only

    # raw vs off
    raw_off_both = sum(1 for r in case_rows if r['raw_correct'] and r['off_correct'])
    raw_off_raw_only = sum(1 for r in case_rows if r['raw_correct'] and not r['off_correct'])
    raw_off_off_only = sum(1 for r in case_rows if not r['raw_correct'] and r['off_correct'])
    raw_off_neither = sum(1 for r in case_rows if not r['raw_correct'] and not r['off_correct'])

    # on vs raw
    on_raw_both = sum(1 for r in case_rows if r['on_correct'] and r['raw_correct'])
    on_raw_on_only = sum(1 for r in case_rows if r['on_correct'] and not r['raw_correct'])
    on_raw_raw_only = sum(1 for r in case_rows if not r['on_correct'] and r['raw_correct'])
    on_raw_neither = sum(1 for r in case_rows if not r['on_correct'] and not r['raw_correct'])
    d_on_raw = on_raw_on_only + on_raw_raw_only

    return {
        'slice_name': slice_name,
        'n_cases': n,
        'raw_seq_correct': raw_c,
        'raw_seq_harmful': raw_h,
        'raw_seq_unconfirmed': raw_u,
        'stage1_off_correct': off_c,
        'stage1_off_harmful': off_h,
        'stage1_off_unconfirmed': off_u,
        'stage1_on_correct': on_c,
        'stage1_on_harmful': on_h,
        'stage1_on_unconfirmed': on_u,
        'on_vs_off_both': on_off_both,
        'on_vs_off_on_only': on_off_on_only,
        'on_vs_off_off_only': on_off_off_only,
        'on_vs_off_neither': on_off_neither,
        'on_vs_off_p_improve': sign_test_one_sided_p(on_off_on_only, d_on_off),
        'on_vs_off_p_worse': sign_test_one_sided_p(on_off_off_only, d_on_off),
        'on_vs_off_p_two_sided': sign_test_two_sided_p(on_off_on_only, on_off_off_only),
        'raw_vs_off_both': raw_off_both,
        'raw_vs_off_raw_only': raw_off_raw_only,
        'raw_vs_off_off_only': raw_off_off_only,
        'raw_vs_off_neither': raw_off_neither,
        'raw_vs_off_p_two_sided': sign_test_two_sided_p(raw_off_raw_only, raw_off_off_only),
        'on_vs_raw_both': on_raw_both,
        'on_vs_raw_on_only': on_raw_on_only,
        'on_vs_raw_raw_only': on_raw_raw_only,
        'on_vs_raw_neither': on_raw_neither,
        'on_vs_raw_p_improve': sign_test_one_sided_p(on_raw_on_only, d_on_raw),
        'on_vs_raw_p_worse': sign_test_one_sided_p(on_raw_raw_only, d_on_raw),
        'on_vs_raw_p_two_sided': sign_test_two_sided_p(on_raw_on_only, on_raw_raw_only),
    }


def recompute_acting_agent(
    public_json: Path | str,
    truth_json: Path | str,
    cells_dir: Path | str,
    out_dir: Path | str | None = None,
) -> dict:
    """Re-derive `rank_by_stage1_posterior` (`off` and `on`) on the acting-agent benchmark cases
    from the new `ec6-*` integrated tables (`cells_dir`) and compare against `rank_by_raw_seq`
    and the baseline `public.json` posteriors.
    """
    pub = json.loads(Path(public_json).read_text(encoding='utf-8'))
    truth_doc = json.loads(Path(truth_json).read_text(encoding='utf-8'))
    entries_map = truth_doc.get('cases') or truth_doc.get('entries') or truth_doc
    ec6_by_genome = load_ec6_pair_scores(cells_dir)

    evaluated_cases: list[dict] = []
    discordant_79_rows: list[dict] = []

    for case in pub.get('cases', []):
        aid = case['anomaly_id']
        t_entry = entries_map.get(aid)
        if not isinstance(t_entry, dict):
            continue
        role = t_entry.get('role') or ('labelled' if (t_entry.get('positives') or []) else 'decoy')
        if role != 'labelled':
            continue

        loc = case.get('locus') or {}
        genome_id = (case.get('genome_id') or loc.get('genome_id') or t_entry.get('genome_id') or '').strip()
        raw_pid = (case.get('protein_id') or loc.get('protein_id') or t_entry.get('protein_id') or '').strip()
        split = (case.get('split') or t_entry.get('split') or '').strip()
        tier = (case.get('tier') or t_entry.get('tier') or '').strip()
        truth_sources = set(t_entry.get('label_kinds') or t_entry.get('truth_sources') or [])
        cands = loc.get('candidates') or []

        g_scores = ec6_by_genome.get(genome_id)
        protein_id = g_scores['pub_to_real'].get(raw_pid, raw_pid) if g_scores is not None else raw_pid
        post_off: dict[str, float] = {}
        post_on: dict[str, float] = {}
        for c in cands:
            fid = _norm_ec(c.get('function_id', ''))
            base_p = float(c.get('current_posterior', 0.0))
            if g_scores is not None:
                sa = g_scores['scores_a'].get(raw_pid, {}).get(fid, base_p)
                if (raw_pid, fid) in g_scores['changed_keys'] or fid in g_scores['scores_b'].get(raw_pid, {}):
                    sb = g_scores['scores_b'].get(raw_pid, {}).get(fid, sa)
                else:
                    sb = sa
                post_off[fid] = sa
                post_on[fid] = sb
            else:
                # Tier B/C single-predictor CLEAN genomes: single source -> exact mathematical no-op (off == on)
                post_off[fid] = base_p
                post_on[fid] = base_p

        raw_top_ec = solve_by_raw_seq(cands, None)
        base_top_ec, base_top_score = solve_by_posterior(cands, None)
        off_top_ec, off_top_score = solve_by_posterior(cands, post_off)
        on_top_ec, on_top_score = solve_by_posterior(cands, post_on)

        raw_outcome = classify_case_outcome(cands, raw_top_ec, t_entry)
        base_outcome = classify_case_outcome(cands, base_top_ec, t_entry)
        off_outcome = classify_case_outcome(cands, off_top_ec, t_entry)
        on_outcome = classify_case_outcome(cands, on_top_ec, t_entry)

        raw_correct = raw_outcome == 'correct'
        base_correct = base_outcome == 'correct'
        off_correct = off_outcome == 'correct'
        on_correct = on_outcome == 'correct'

        sel_or_test = (
            'selection_pseudomonas'
            if genome_id in PSEUDOMONAS_SELECTION_GENOMES
            else ('test_price' if tier == 'A' else 'test_tier_bc')
        )

        row_rec = {
            'anomaly_id': aid,
            'genome_id': genome_id,
            'protein_id': protein_id,
            'split': split,
            'tier': tier,
            'truth_sources': sorted(truth_sources),
            'selection_or_test_genome': sel_or_test,
            'positives': sorted({_norm_ec(x) for x in (t_entry.get('positives') or []) if x}),
            'raw_top_ec': raw_top_ec,
            'base_top_ec': base_top_ec,
            'off_top_ec': off_top_ec,
            'on_top_ec': on_top_ec,
            'off_top_score': round(off_top_score, 6),
            'on_top_score': round(on_top_score, 6),
            'raw_outcome': raw_outcome,
            'base_outcome': base_outcome,
            'off_outcome': off_outcome,
            'on_outcome': on_outcome,
            'raw_correct': raw_correct,
            'base_correct': base_correct,
            'off_correct': off_correct,
            'on_correct': on_correct,
        }
        evaluated_cases.append(row_rec)

        if split == 'test' and (raw_correct != base_correct):
            prior_bucket = 'raw_wins_69' if raw_correct else 'stage1_wins_10'
            if on_correct and not off_correct:
                transition = 'fixed_to_correct'
            elif on_correct and off_correct:
                transition = 'kept_correct'
            elif not on_correct and off_correct:
                transition = 'lost_correct'
            else:
                transition = 'remained_incorrect'
            discordant_79_rows.append({
                'anomaly_id': aid,
                'genome_id': genome_id,
                'protein_id': protein_id,
                'selection_or_test_genome': sel_or_test,
                'prior_bucket': prior_bucket,
                'positive_ecs': ';'.join(row_rec['positives']),
                'raw_top_ec': raw_top_ec,
                'stage1_off_top_ec': off_top_ec,
                'stage1_on_top_ec': on_top_ec,
                'raw_correct': raw_correct,
                'stage1_off_correct': off_correct,
                'stage1_on_correct': on_correct,
                'stage1_off_top_score': round(off_top_score, 6),
                'stage1_on_top_score': round(on_top_score, 6),
                'transition': transition,
            })

    all_test_cases = [r for r in evaluated_cases if r['split'] == 'test']
    tier_a_test_cases = [r for r in all_test_cases if r['tier'] == 'A']
    tier_bc_test_cases = [r for r in all_test_cases if r['tier'] in ('B', 'C')]
    label_fb_cases = [
        r for r in all_test_cases
        if ('fb' in r['truth_sources'] or 'fb_new' in r['truth_sources'] or 'fitness_browser' in r['truth_sources'])
    ]
    label_sp_p148_cases = [
        r for r in all_test_cases
        if ('swissprot' in r['truth_sources'] or 'price148' in r['truth_sources'])
    ]
    tier_a_cal_cases = [r for r in evaluated_cases if r['split'] == 'calibration' and r['tier'] == 'A']
    sel_pseudo_test_cases = [
        r for r in all_test_cases if r['genome_id'] in PSEUDOMONAS_SELECTION_GENOMES
    ]
    non_pseudo_tier_a_test_cases = [
        r for r in tier_a_test_cases if r['genome_id'] not in PSEUDOMONAS_SELECTION_GENOMES
    ]
    non_pseudo_all_test_cases = [
        r for r in all_test_cases if r['genome_id'] not in PSEUDOMONAS_SELECTION_GENOMES
    ]
    sel_pseudo_all_cases = [
        r for r in evaluated_cases if r['genome_id'] in PSEUDOMONAS_SELECTION_GENOMES
    ]
    non_pseudo_price_all_cases = [
        r for r in evaluated_cases
        if r['tier'] == 'A' and r['genome_id'] not in PSEUDOMONAS_SELECTION_GENOMES
    ]

    slice_defs = [
        ('all_test', all_test_cases),
        ('tier_a_test', tier_a_test_cases),
        ('tier_bc_test', tier_bc_test_cases),
        ('label_fb', label_fb_cases),
        ('label_swissprot_price148', label_sp_p148_cases),
        ('test_non_pseudomonas_all', non_pseudo_all_test_cases),
        ('test_non_pseudomonas_tier_a', non_pseudo_tier_a_test_cases),
        ('test_pseudomonas_tier_a', sel_pseudo_test_cases),
        ('tier_a_calibration', tier_a_cal_cases),
        ('price_selection_pseudomonas_7g', sel_pseudo_all_cases),
        ('price_test_non_pseudomonas_15g', non_pseudo_price_all_cases),
    ]

    slices = [_summarize_slice(name, rows) for name, rows in slice_defs]
    by_slice = {s['slice_name']: s for s in slices}

    raw69 = [r for r in discordant_79_rows if r['prior_bucket'] == 'raw_wins_69']
    s1_10 = [r for r in discordant_79_rows if r['prior_bucket'] == 'stage1_wins_10']
    discordant_summary = {
        'n_total': len(discordant_79_rows),
        'raw_wins_69': {
            'total': len(raw69),
            'on_correct': sum(1 for r in raw69 if r['stage1_on_correct']),
            'off_correct': sum(1 for r in raw69 if r['stage1_off_correct']),
        },
        'stage1_wins_10': {
            'total': len(s1_10),
            'on_correct': sum(1 for r in s1_10 if r['stage1_on_correct']),
            'off_correct': sum(1 for r in s1_10 if r['stage1_off_correct']),
        },
    }

    report = {
        'schema': SCHEMA,
        'ec6_genomes_loaded': len(ec6_by_genome),
        'all_test': by_slice['all_test'],
        'tier_a_test': by_slice['tier_a_test'],
        'tier_bc_test': by_slice['tier_bc_test'],
        'by_slice': by_slice,
        'slices': slices,
        'discordant_79_summary': discordant_summary,
        'discordant_79': discordant_79_rows,
    }

    if out_dir is not None:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        _write_tsv(out / 'acting_slices.tsv', ACTING_SLICE_COLUMNS, slices)
        _write_tsv(out / 'acting_discordant_79.tsv', DISCORDANT_79_COLUMNS, discordant_79_rows)
        (out / 'acting_comparison.json').write_text(
            json.dumps(report, indent=1, sort_keys=True) + '\n', encoding='utf-8'
        )
    return report


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--public-json', type=Path, required=True, help='Acting-agent public.json bundle')
    p.add_argument('--truth-json', type=Path, required=True, help='Acting-agent truth.json')
    p.add_argument('--cells', type=Path, required=True, help='Directory containing ec6-* cell folders')
    p.add_argument('--out', type=Path, required=True, help='Output directory for acting comparison artifacts')
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    rep = recompute_acting_agent(args.public_json, args.truth_json, args.cells, args.out)
    at = rep['all_test']
    print(
        json.dumps(
            {
                'ec6_genomes_loaded': rep['ec6_genomes_loaded'],
                'all_test_n': at['n_cases'],
                'raw_seq_correct': at['raw_seq_correct'],
                'stage1_off_correct': at['stage1_off_correct'],
                'stage1_on_correct': at['stage1_on_correct'],
                'on_vs_off': f"{at['on_vs_off_on_only']}/{at['on_vs_off_off_only']} (p={at['on_vs_off_p_improve']:.3g})",
                'on_vs_raw': f"{at['on_vs_raw_on_only']}/{at['on_vs_raw_raw_only']} (p_two_sided={at['on_vs_raw_p_two_sided']:.3g})",
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == '__main__':
    sys.exit(main())
