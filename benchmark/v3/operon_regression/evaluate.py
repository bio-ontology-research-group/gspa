#!/usr/bin/env python3
"""Evaluate the full-pipeline operon EC prior regression (`off` vs `on`, with `rel` M1 check).

Wraps `gapfix_regression.evaluate` with:
  - `fb_new` EC labels from `benchmark/v3/results/operon-ec-prior-v1/registry/loci.json`
    (reported as its own `label_set` slice and excluded from the `independent` pooled row).
  - `--write-protein-ids` pooling gap-fix label proteins plus `fb_new` (and negative) proteins.
  - Experimental-negative check across the operon registry `negatives` list and any
    negative/NOT rows exposed by the label TSVs.
  - Runtime/memory ratio table (per claim set median paired ratio `on/off` of `wall_seconds`
    and `max_rss_kb`, range, totals; overall median over all Price cells; cohort batch `on/off`;
    optional controlled timing cells).
  - Frozen decision rule (`DECISION_RULE` and `decide()`).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from gapfix_regression.evaluate import (  # noqa: E402
    CLAIM_SET_ORDER,
    OUTCOMES_COLUMNS,
    PREDICTOR_TO_CLAIM_SET,
    SLICE_COLUMNS,
    _discover_cohort_cells,
    _discover_price_cells as _gf_discover_price_cells,
    _ordered_claim_sets,
    _write_tsv,
    build_pooled_protein_ids as _gf_build_pooled_protein_ids,
    classify_indicator_delta,
    classify_pair_outcome,
    compute_ec_indicators,
    count_unconfirmed_ec_calls,
    evaluate_cohort_go_for_genome,
    evaluate_labelled_pair,
    load_cohort_go_labels,
    load_pair_artifacts,
    sign_test_one_sided_p,
    summarize_outcome_slice,
)
from row5_masked_context.registry import EC_COMPLETE_RE, load_labels  # noqa: E402

SCHEMA = 'gspa.operon-regression-evaluation/1'

DEFAULT_OPERON_REGISTRY = V3 / 'results' / 'operon-ec-prior-v1' / 'registry' / 'loci.json'

LABEL_SET_ORDER = ('price148', 'price_swissprot', 'cohort_swissprot', 'fb_new')
INDEPENDENT_LABEL_SETS = ('price148', 'price_swissprot', 'cohort_swissprot')

RUNTIME_MEMORY_CEILING = 1.20
SIGN_TEST_ALPHA = 0.05

DECISION_RULE = """Decision rule (frozen)

Default on needs all of:
1. M1: off equals rel in every Price cell and every cohort genome file;
2. M6: routes agree; no cell, arm or genome fails because of the flag;
3. labelled EC, all label sets pooled: improved > harmed with one-sided sign test p <= 0.05;
4. no significant harm (p (harm) <= 0.05) in the independent pool, in any claim set, any label set, or either group;
5. no experimental GO label lost on balance (calls and top-1 each: lost <= gained) and no experimental negative gains a call;
6. unconfirmed EC calls created on labelled proteins not above the net number of improved labelled EC pairs (all label sets);
7. median paired wall-time ratio on/off over all Price cells <= 1.20, and median peak-memory ratio <= 1.20.

Switch (stays off by default, documented): 1 and 2 hold, but one of 3-7 fails.
Not ready: 1 or 2 fails (fix and rerun the affected cells; recorded under Deviations)."""

RUNTIME_RATIO_COLUMNS = [
    'claim_set',
    'cells',
    'm1_checked',
    'm1_identical',
    'm1_mismatched',
    'm1_unchecked',
    'failures',
    'total_wall_seconds_off',
    'total_wall_seconds_on',
    'median_wall_ratio',
    'min_wall_ratio',
    'max_wall_ratio',
    'median_delta_wall_seconds',
    'max_delta_wall_seconds',
    'total_max_rss_kb_off',
    'total_max_rss_kb_on',
    'median_rss_ratio',
    'min_rss_ratio',
    'max_rss_ratio',
    'median_delta_max_rss_kb',
    'max_delta_max_rss_kb',
]

NEGATIVES_COLUMNS = [
    'claim_set',
    'group',
    'source_set',
    'genome',
    'protein_id',
    'type',
    'function_id',
    'evidence',
    'reference',
    'score_a',
    'score_b',
    'call_a',
    'call_b',
    'call_delta',
    'gained_call',
]


class DecisionResult(dict):
    """Dict subclass representing the decision verdict that also compares equal to its string label."""

    _ALIASES = {
        'default on': {'default on', 'default_on', 'default-on'},
        'switch': {'switch', 'opt-in', 'opt_in', 'opt-in switch', 'remain an opt-in switch'},
        'not ready': {'not ready', 'not_ready', 'not-ready', 'blocked', 'block'},
    }

    def __str__(self) -> str:
        return str(self.get('recommendation', ''))

    def __eq__(self, other: object) -> bool:
        if isinstance(other, str):
            rec = str(self.get('recommendation', ''))
            aliases = self._ALIASES.get(rec, {rec})
            return other in aliases or other.strip().lower() in aliases
        return super().__eq__(other)


def load_fb_new_labels(
    operon_registry: Path | str | None = DEFAULT_OPERON_REGISTRY,
) -> list[tuple[str, str, str, str]]:
    """Return sorted unique `('fb_new', genome, protein_id, ec)` tuples from `loci.json`
    (Price genomes, complete 4-part ECs).
    """
    if not operon_registry or not Path(operon_registry).is_file():
        return []
    doc = json.loads(Path(operon_registry).read_text(encoding='utf-8'))
    raw_loci = doc.get('loci', {})
    items = raw_loci.values() if isinstance(raw_loci, dict) else (raw_loci or [])
    genomes_meta = doc.get('genomes', {})

    out: set[tuple[str, str, str, str]] = set()
    for loc in items:
        if not isinstance(loc, dict):
            continue
        if (loc.get('label_set') or '').strip() != 'fb_new':
            continue
        g = (loc.get('genome') or '').strip()
        p = (loc.get('protein_id') or '').strip()
        if not g or not p:
            continue
        grp = (loc.get('group') or (genomes_meta.get(g) or {}).get('group') or 'price').strip()
        if grp and grp != 'price':
            continue
        raw_ecs = loc.get('ec')
        if raw_ecs is None:
            raw_ecs = loc.get('ground_truth_ec') or loc.get('function_id') or ''
        ec_list = [raw_ecs] if isinstance(raw_ecs, str) else list(raw_ecs)
        for raw_ec in ec_list:
            ec = str(raw_ec).strip().removeprefix('EC:')
            if EC_COMPLETE_RE.match(ec):
                out.add(('fb_new', g, p, ec))
    return sorted(out)


def _is_negative_tsv_row(row: dict) -> bool:
    label_val = (row.get('label') or '').strip().lower()
    if label_val in ('0', '-1', 'false', 'negative', 'not'):
        return True
    tier_val = (row.get('tier') or '').strip().lower()
    if tier_val in ('negative', 'not', 'experimental_negative'):
        return True
    qual_val = (row.get('qualifier') or '').strip().upper()
    if qual_val:
        tokens = {t.strip() for t in qual_val.replace(',', '|').split('|') if t.strip()}
        if 'NOT' in tokens:
            return True
    return False


def _normalize_negative_fid(raw_fid: str) -> tuple[str, str] | None:
    fid = (raw_fid or '').strip()
    if not fid:
        return None
    if fid.startswith('GO:'):
        return ('GO', fid)
    ec = fid.removeprefix('EC:').strip()
    if EC_COMPLETE_RE.match(ec):
        return ('EC', ec)
    return None


def load_experimental_negatives(
    operon_registry: Path | str | None = DEFAULT_OPERON_REGISTRY,
    price_swissprot: Path | str | None = None,
    cohort_labels: Path | str | None = None,
) -> list[dict]:
    """Return sorted unique experimental negative records from the operon registry `negatives` list
    and any negative/NOT rows in the label TSVs.
    """
    seen: set[tuple[str, str, str, str]] = set()
    out: list[dict] = []

    def _add(
        source_set: str,
        genome: str,
        protein_id: str,
        function_id: str,
        evidence: str = '',
        reference: str = '',
    ) -> None:
        g = (genome or '').strip()
        p = (protein_id or '').strip()
        norm = _normalize_negative_fid(function_id)
        if not g or not p or norm is None:
            return
        ftype, clean_fid = norm
        key = (g, p, ftype, clean_fid)
        if key in seen:
            return
        seen.add(key)
        out.append({
            'source_set': source_set,
            'genome': g,
            'protein_id': p,
            'type': ftype,
            'function_id': clean_fid,
            'evidence': (evidence or '').strip(),
            'reference': (reference or '').strip(),
        })

    if operon_registry and Path(operon_registry).is_file():
        doc = json.loads(Path(operon_registry).read_text(encoding='utf-8'))
        for neg in doc.get('negatives', []) or []:
            if not isinstance(neg, dict):
                continue
            _add(
                'operon_registry',
                neg.get('genome', '') or neg.get('genome_id', ''),
                neg.get('protein_id', ''),
                neg.get('function_id', '') or neg.get('ec', ''),
                neg.get('evidence', ''),
                neg.get('reference', ''),
            )

    for src_name, tsv_path in (
        ('price_swissprot', price_swissprot),
        ('cohort_labels', cohort_labels),
    ):
        if not tsv_path or not Path(tsv_path).is_file():
            continue
        with Path(tsv_path).open(encoding='utf-8') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if not _is_negative_tsv_row(r):
                    continue
                _add(
                    src_name,
                    r.get('genome_id', '') or r.get('genome', ''),
                    r.get('protein_id', ''),
                    r.get('function_id', ''),
                    r.get('evidence', ''),
                    r.get('reference', ''),
                )

    out.sort(key=lambda r: (r['genome'], r['protein_id'], r['type'], r['function_id']))
    return out


def build_pooled_protein_ids(
    price148_manifest: Path | str | None,
    price_swissprot: Path | str | None,
    cohort_labels: Path | str | None,
    operon_registry: Path | str | None = DEFAULT_OPERON_REGISTRY,
) -> dict[str, list[str]]:
    """Build `{genome: sorted_protein_ids}` pooling gap-fix EC/GO label proteins plus `fb_new`
    and experimental negative proteins from the operon registry.
    """
    base = _gf_build_pooled_protein_ids(price148_manifest, price_swissprot, cohort_labels)
    by_genome: dict[str, set[str]] = defaultdict(set)
    for g, pids in base.items():
        by_genome[g].update(pids)
    for _ls, g, p, _ec in load_fb_new_labels(operon_registry):
        by_genome[g].add(p)
    for neg in load_experimental_negatives(operon_registry, price_swissprot, cohort_labels):
        by_genome[neg['genome']].add(neg['protein_id'])
    return {g: sorted(pids) for g, pids in sorted(by_genome.items())}


PRICE_CONTEXT_CLAIM_SETS = ('clean', 'graphec', 'dpz', 'mapred', 'enzbert', 'topec')
PRICE_CONTRACT_CLAIM_SETS = ('diamond', 'diamond_learned')
COHORT_CLAIM_SETS = ('cohort_homology', 'cohort_diamond', 'homology')


def _discover_price_cells(cells_dir: Path | None) -> tuple[list[dict], list[dict]]:
    """Discover Price cell receipts from `cells_dir`, computing `release_identical` (M1) ONLY
    from cells with a `rel` arm (`off_equals_rel`). Timing cells (`ARMS='off on'`, no `rel` arm)
    have `is_timing=True` and `release_identical=None` and never enter M1.
    """
    if cells_dir is None or not Path(cells_dir).is_dir():
        return [], []
    cdir = Path(cells_dir)
    entries: list[dict] = []
    failures: list[dict] = []

    rec_paths = sorted(cdir.glob('*/receipt.json'))
    if not rec_paths and (cdir / 'receipt.json').is_file():
        rec_paths = [cdir / 'receipt.json']

    for rp in rec_paths:
        folder = rp.parent
        rec = json.loads(rp.read_text(encoding='utf-8'))
        source = rec.get('source') or ('contract' if folder.name.startswith('contract') else 'context')
        cell = rec.get('cell', {})
        genome = cell.get('assembly') or rec.get('genome') or ''
        raw_pred = cell.get('predictor') or rec.get('claim_set') or ('diamond' if source == 'contract' else 'clean')
        base_cs = PREDICTOR_TO_CLAIM_SET.get(raw_pred, str(raw_pred).lower())
        arms = rec.get('arms', {}) if isinstance(rec.get('arms'), dict) else {}
        has_rel = 'rel' in arms
        is_timing = not has_rel

        pair_specs = [('off', 'on', 'pair-off-on', base_cs)]
        if (folder / 'pair-learned_off-learned_on').is_dir() or 'learned_off' in arms or 'learned_on' in arms:
            pair_specs.append(('learned_off', 'learned_on', 'pair-learned_off-learned_on', 'diamond_learned'))

        for arm_a, arm_b, pair_sub, cs_name in pair_specs:
            pair_dir = folder / pair_sub
            ra = arms.get(arm_a, {}) if isinstance(arms.get(arm_a), dict) else {}
            rb = arms.get(arm_b, {}) if isinstance(arms.get(arm_b), dict) else {}
            rc_a = ra.get('returncode')
            rc_b = rb.get('returncode')
            univ_a = ra.get('candidate_universe_preserved', True)
            univ_b = rb.get('candidate_universe_preserved', True)
            has_pair = (pair_dir / 'pair.json').is_file()
            failed_reasons: list[str] = []
            if rec.get('status') not in (None, 'complete'):
                failed_reasons.append(f'receipt_status={rec.get("status")}')
            if has_rel:
                r_rel = arms.get('rel', {}) if isinstance(arms.get('rel'), dict) else {}
                rc_rel = r_rel.get('returncode')
                if rc_rel not in (None, 0):
                    failed_reasons.append(f'rel_returncode={rc_rel}')
                if r_rel.get('candidate_universe_preserved', True) is False:
                    failed_reasons.append('rel_universe_not_preserved')
            if rc_a not in (None, 0):
                failed_reasons.append(f'{arm_a}_returncode={rc_a}')
            if rc_b not in (None, 0):
                failed_reasons.append(f'{arm_b}_returncode={rc_b}')
            if univ_a is False:
                failed_reasons.append(f'{arm_a}_universe_not_preserved')
            if univ_b is False:
                failed_reasons.append(f'{arm_b}_universe_not_preserved')
            if not has_pair:
                failed_reasons.append(f'missing_{pair_sub}')

            if failed_reasons:
                failures.append({
                    'group': 'price',
                    'source': source,
                    'claim_set': cs_name,
                    'genome': genome,
                    'cell': folder.name,
                    'is_timing': is_timing,
                    'reasons': failed_reasons,
                })

            rel_ident: bool | None = None
            if has_rel:
                if 'off_equals_rel' in rec and rec['off_equals_rel'] is not None:
                    rel_ident = bool(rec['off_equals_rel'])
                elif ra.get('off_equals_rel') is not None:
                    rel_ident = bool(ra['off_equals_rel'])
                elif (arms.get('rel') or {}).get('output_sha256') and ra.get('output_sha256'):
                    rel_ident = bool(arms['rel']['output_sha256'] == ra['output_sha256'])
                elif ra.get('release_identical') is not None:
                    rel_ident = bool(ra['release_identical'])
                elif isinstance(rec.get('release_identical'), dict) and rec['release_identical'].get(arm_a) is not None:
                    rel_ident = bool(rec['release_identical'][arm_a])

            wall_a = ra.get('wall_seconds') if ra.get('wall_seconds') is not None else ra.get('seconds')
            wall_b = rb.get('wall_seconds') if rb.get('wall_seconds') is not None else rb.get('seconds')
            rss_a = ra.get('max_rss_kb')
            rss_b = rb.get('max_rss_kb')

            if has_pair:
                entries.append({
                    'group': 'price',
                    'source': source,
                    'claim_set': cs_name,
                    'genome': genome,
                    'cell': folder.name,
                    'pair_dir': pair_dir,
                    'is_timing': is_timing,
                    'release_identical': rel_ident,
                    'wall_a': float(wall_a) if wall_a is not None else None,
                    'wall_b': float(wall_b) if wall_b is not None else None,
                    'rss_a': int(rss_a) if rss_a is not None else None,
                    'rss_b': int(rss_b) if rss_b is not None else None,
                    'failed': bool(failed_reasons),
                })

    return entries, failures


def _augment_artifacts_with_changed(artifacts: dict, pair_dir: Path) -> None:
    """Merge `changed.tsv.gz` scores into `artifacts` so negatives not in `labelled.tsv.gz`
    still have exact before/after scores if they changed.
    """
    chg_path = Path(pair_dir) / 'changed.tsv.gz'
    if not chg_path.is_file():
        return
    ec_a = artifacts['ec_scores_a']
    ec_b = artifacts['ec_scores_b']
    go_a = artifacts['go_scores_a']
    go_b = artifacts['go_scores_b']
    with gzip.open(chg_path, 'rt', encoding='utf-8') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            pid = r['protein_id']
            ftype = r['type']
            fid = r['function_id']
            sa = float(r['score_a'])
            sb = float(r['score_b'])
            if ftype == 'EC':
                ec = fid.removeprefix('EC:')
                ec_a.setdefault(pid, {})
                ec_b.setdefault(pid, {})
                if ec not in ec_a[pid] or sa > ec_a[pid][ec]:
                    ec_a[pid][ec] = sa
                if ec not in ec_b[pid] or sb > ec_b[pid][ec]:
                    ec_b[pid][ec] = sb
            elif ftype == 'GO':
                go_a.setdefault(pid, {})
                go_b.setdefault(pid, {})
                if fid not in go_a[pid] or sa > go_a[pid][fid]:
                    go_a[pid][fid] = sa
                if fid not in go_b[pid] or sb > go_b[pid][fid]:
                    go_b[pid][fid] = sb


def evaluate_negatives_for_genome(
    artifacts: dict,
    genome_negatives: list[dict],
    genome: str,
    group: str,
    claim_set: str,
) -> list[dict]:
    rows: list[dict] = []
    for neg in genome_negatives:
        pid = neg['protein_id']
        ftype = neg['type']
        fid = neg['function_id']
        if ftype == 'GO':
            sa = float(artifacts['go_scores_a'].get(pid, {}).get(fid, 0.0))
            sb = float(artifacts['go_scores_b'].get(pid, {}).get(fid, 0.0))
        else:
            ec = fid.removeprefix('EC:')
            sa = float(artifacts['ec_scores_a'].get(pid, {}).get(ec, 0.0))
            sb = float(artifacts['ec_scores_b'].get(pid, {}).get(ec, 0.0))
        call_a = sa >= 0.5
        call_b = sb >= 0.5
        call_delta = classify_indicator_delta(call_a, call_b)
        rows.append({
            'claim_set': claim_set,
            'group': group,
            'source_set': neg['source_set'],
            'genome': genome,
            'protein_id': pid,
            'type': ftype,
            'function_id': fid,
            'evidence': neg['evidence'],
            'reference': neg['reference'],
            'score_a': sa,
            'score_b': sb,
            'call_a': call_a,
            'call_b': call_b,
            'call_delta': call_delta,
            'gained_call': (not call_a) and call_b,
        })
    return rows


def _paired_ratio(val_on: float | int | None, val_off: float | int | None) -> float | None:
    if val_on is None or val_off is None:
        return None
    a = float(val_off)
    b = float(val_on)
    if a > 0.0:
        return b / a
    if a == 0.0 and b == 0.0:
        return 1.0
    return None


def _summarize_entry_ratios(entries: list[dict], failures: list[dict] | None = None) -> dict:
    wall_ratios = [
        _paired_ratio(e['wall_b'], e['wall_a'])
        for e in entries
        if _paired_ratio(e.get('wall_b'), e.get('wall_a')) is not None
    ]
    rss_ratios = [
        _paired_ratio(e['rss_b'], e['rss_a'])
        for e in entries
        if _paired_ratio(e.get('rss_b'), e.get('rss_a')) is not None
    ]
    wall_diffs = [
        float(e['wall_b']) - float(e['wall_a'])
        for e in entries
        if e.get('wall_a') is not None and e.get('wall_b') is not None
    ]
    rss_diffs = [
        int(e['rss_b']) - int(e['rss_a'])
        for e in entries
        if e.get('rss_a') is not None and e.get('rss_b') is not None
    ]
    total_wall_off = sum(float(e['wall_a']) for e in entries if e.get('wall_a') is not None)
    total_wall_on = sum(float(e['wall_b']) for e in entries if e.get('wall_b') is not None)
    total_rss_off = sum(int(e['rss_a']) for e in entries if e.get('rss_a') is not None)
    total_rss_on = sum(int(e['rss_b']) for e in entries if e.get('rss_b') is not None)

    m1_entries = [e for e in entries if not e.get('is_timing', False)]
    m1_checked = sum(1 for e in m1_entries if e.get('release_identical') is not None)
    m1_identical = sum(1 for e in m1_entries if e.get('release_identical') is True)
    m1_mismatched = sum(1 for e in m1_entries if e.get('release_identical') is False)
    m1_unchecked = sum(1 for e in m1_entries if e.get('release_identical') is None)

    return {
        'cells': len(entries),
        'm1_checked': m1_checked,
        'm1_identical': m1_identical,
        'm1_mismatched': m1_mismatched,
        'm1_unchecked': m1_unchecked,
        'failures': len(failures) if failures is not None else 0,
        'total_wall_seconds_off': round(total_wall_off, 2),
        'total_wall_seconds_on': round(total_wall_on, 2),
        'median_wall_ratio': round(float(statistics.median(wall_ratios)), 4) if wall_ratios else None,
        'min_wall_ratio': round(float(min(wall_ratios)), 4) if wall_ratios else None,
        'max_wall_ratio': round(float(max(wall_ratios)), 4) if wall_ratios else None,
        'median_delta_wall_seconds': round(float(statistics.median(wall_diffs)), 4) if wall_diffs else None,
        'max_delta_wall_seconds': round(float(max(wall_diffs)), 4) if wall_diffs else None,
        'total_max_rss_kb_off': int(total_rss_off),
        'total_max_rss_kb_on': int(total_rss_on),
        'median_rss_ratio': round(float(statistics.median(rss_ratios)), 4) if rss_ratios else None,
        'min_rss_ratio': round(float(min(rss_ratios)), 4) if rss_ratios else None,
        'max_rss_ratio': round(float(max(rss_ratios)), 4) if rss_ratios else None,
        'median_delta_max_rss_kb': int(round(float(statistics.median(rss_diffs)))) if rss_diffs else None,
        'max_delta_max_rss_kb': int(max(rss_diffs)) if rss_diffs else None,
    }


def _load_routes_status(routes_path: Path | str | None) -> dict:
    if not routes_path or not Path(routes_path).is_file():
        return {'checked': False, 'all_ok': None, 'path': str(routes_path) if routes_path else None}
    doc = json.loads(Path(routes_path).read_text(encoding='utf-8'))
    if 'all_ok' in doc and doc['all_ok'] is not None:
        all_ok = bool(doc['all_ok'])
    else:
        r1_ok = all(
            bool(v.get('table_identical'))
            and bool(v.get('ledger_identical'))
            and bool(v.get('gap_report_identical', True))
            and bool(v.get('operon_report_identical', True))
            for v in (doc.get('R1') or {}).values()
        )
        r3_ok = all(
            bool(v.get('table_identical'))
            and bool(v.get('ledger_identical'))
            and bool(v.get('gap_report_identical', True))
            and bool(v.get('operon_report_identical', True))
            for v in (doc.get('R3') or {}).values()
        )
        all_ok = bool(doc.get('R1')) and bool(doc.get('R3')) and r1_ok and r3_ok
    return {'checked': True, 'all_ok': all_ok, 'path': str(routes_path)}


def _m1_from_rm_rows(rows: list[dict]) -> bool | None:
    if not rows:
        return None
    checked = sum(int(r.get('m1_checked', 0) or 0) for r in rows)
    identical = sum(int(r.get('m1_identical', 0) or 0) for r in rows)
    mismatched = sum(int(r.get('m1_mismatched', 0) or 0) for r in rows)
    if mismatched > 0:
        return False
    if checked <= 0:
        return None
    return bool(identical == checked)


def _resolve_m1_components(summary: dict) -> tuple[bool | None, bool | None, bool | None, bool]:
    """Return `(price_context_m1, price_contract_m1, cohort_m1, explicit_false)`.
    Timing cells (`ARMS='off on'`) have `m1_checked == 0` and never enter M1.
    """
    ctx_val: bool | None = None
    con_val: bool | None = None
    coh_val: bool | None = None
    explicit_false = False

    if summary.get('m1_all_identical') is False or summary.get('off_equals_rel') is False:
        explicit_false = True

    sources = []
    for k in ('identity_checks', 'm1', 'm1_by_source'):
        sub = summary.get(k)
        if isinstance(sub, dict):
            sources.append((sub, True))
    sources.append((summary, False))

    for src, allow_short in sources:
        if ctx_val is None:
            ctx_keys = (
                'price_context_all_rel_equals_off',
                'price_context_off_equals_rel',
                'price_context',
                'context_all_rel_equals_off',
                'context_off_equals_rel',
                'm1_price_context',
            ) + (('context',) if allow_short else ())
            for ck in ctx_keys:
                if ck in src and isinstance(src[ck], bool):
                    ctx_val = src[ck]
                    break
        if con_val is None:
            con_keys = (
                'price_contract_all_rel_equals_off',
                'price_contract_off_equals_rel',
                'price_contract',
                'contract_all_rel_equals_off',
                'contract_off_equals_rel',
                'm1_price_contract',
            ) + (('contract',) if allow_short else ())
            for ck in con_keys:
                if ck in src and isinstance(src[ck], bool):
                    con_val = src[ck]
                    break
        if coh_val is None:
            coh_keys = (
                'cohort_all_rel_equals_off',
                'cohort_off_equals_rel',
                'cohort_rel_off_identical',
                'm1_cohort',
            ) + (('cohort',) if allow_short else ())
            for ck in coh_keys:
                if ck in src and isinstance(src[ck], bool):
                    coh_val = src[ck]
                    break

    rm_rows: list[dict] = []
    for r in summary.get('runtime_and_m1_by_claim_set', []) or []:
        if isinstance(r, dict) and not r.get('is_timing') and r.get('claim_set') not in ('timing', 'timing_overall'):
            rm_rows.append(r)
    if not rm_rows and isinstance((summary.get('runtime_memory') or {}).get('by_claim_set'), dict):
        for cs, r in summary['runtime_memory']['by_claim_set'].items():
            if isinstance(r, dict) and not r.get('is_timing') and cs not in ('timing', 'timing_overall'):
                rm_rows.append({'claim_set': cs, **r})

    for r in rm_rows:
        if int(r.get('m1_mismatched', 0) or 0) > 0:
            explicit_false = True

    if ctx_val is None:
        ctx_rows = [
            r for r in rm_rows
            if r.get('claim_set') in PRICE_CONTEXT_CLAIM_SETS
            or (r.get('source') == 'context' and r.get('claim_set') not in PRICE_CONTRACT_CLAIM_SETS)
        ]
        ctx_val = _m1_from_rm_rows(ctx_rows)

    if con_val is None:
        con_rows = [
            r for r in rm_rows
            if r.get('claim_set') in PRICE_CONTRACT_CLAIM_SETS or r.get('source') == 'contract'
        ]
        con_val = _m1_from_rm_rows(con_rows)

    if coh_val is None:
        coh_rows = [
            r for r in rm_rows
            if str(r.get('claim_set', '')).startswith('cohort_')
            or r.get('claim_set') in COHORT_CLAIM_SETS
            or r.get('group') == 'cohort'
        ]
        coh_val = _m1_from_rm_rows(coh_rows)
        if coh_val is None and isinstance((summary.get('runtime_memory') or {}).get('cohort_overall'), dict):
            coh_val = _m1_from_rm_rows([summary['runtime_memory']['cohort_overall']])

    return ctx_val, con_val, coh_val, explicit_false


def decide(summary: dict, routes_ok: bool | None = None) -> DecisionResult:
    """Implement the frozen decision rule from `benchmark/v3/results/operon-regression-v1/PLAN.md`.

    Returns a `DecisionResult` (`dict` subclass comparing equal to `'default on'`, `'switch'`,
    or `'not ready'`). Missing evidence never passes:
      - Condition 1 fails ('not ready') if M1 identity is missing or False for Price context cells,
        Price contract cells, or cohort.
      - Condition 2 fails ('not ready') if no route result is present or any failure is recorded.
      - Conditions 3-7 fail ('switch') when their inputs are missing, with a reason naming the missing input.
    """
    reasons: list[str] = []

    # Condition 1: M1 off == rel in every Price context cell, Price contract cell, and cohort genome file
    ctx_m1, con_m1, coh_m1, m1_explicit_false = _resolve_m1_components(summary)
    missing_m1: list[str] = []
    failed_m1: list[str] = []
    for label, val in (
        ('price_context', ctx_m1),
        ('price_contract', con_m1),
        ('cohort', coh_m1),
    ):
        if val is None:
            missing_m1.append(label)
        elif not val:
            failed_m1.append(label)

    cond1_m1 = (
        ctx_m1 is True
        and con_m1 is True
        and coh_m1 is True
        and not m1_explicit_false
    )
    if missing_m1:
        reasons.append(f"Condition 1 (M1) failed: missing M1 identity result for {', '.join(missing_m1)}.")
    if failed_m1 or m1_explicit_false:
        reasons.append('Condition 1 (M1) failed: off != rel in one or more Price cells or cohort files.')

    # Condition 2: M6 routes agree; no cell, arm or genome fails
    route_results: list[bool] = []
    if routes_ok is not None:
        route_results.append(bool(routes_ok))
    for k in ('routes_ok', 'route_parity_ok', 'm6_routes_agree'):
        if k in summary and summary[k] is not None:
            route_results.append(bool(summary[k]))
    for rp_key in ('route_parity', 'routes'):
        rp = summary.get(rp_key)
        if isinstance(rp, bool):
            route_results.append(rp)
        elif isinstance(rp, dict):
            checked = rp.get('checked')
            if checked is False:
                if rp.get('all_ok') is False:
                    route_results.append(False)
            else:
                if rp.get('all_ok') is not None:
                    route_results.append(bool(rp['all_ok']))
                elif 'R1' in rp or 'R3' in rp:
                    r1_ok = bool(rp.get('R1')) and all(
                        bool(v.get('table_identical'))
                        and bool(v.get('ledger_identical'))
                        and bool(v.get('gap_report_identical', True))
                        and bool(v.get('operon_report_identical', True))
                        for v in (rp.get('R1') or {}).values()
                    )
                    r3_ok = bool(rp.get('R3')) and all(
                        bool(v.get('table_identical'))
                        and bool(v.get('ledger_identical'))
                        and bool(v.get('gap_report_identical', True))
                        and bool(v.get('operon_report_identical', True))
                        for v in (rp.get('R3') or {}).values()
                    )
                    route_results.append(r1_ok and r3_ok)

    has_failures = False
    failures = summary.get('failures', [])
    if isinstance(failures, list) and len(failures) > 0:
        has_failures = True
    elif isinstance(failures, int) and failures > 0:
        has_failures = True
    for rm in summary.get('runtime_and_m1_by_claim_set', []) or []:
        if isinstance(rm, dict) and int(rm.get('failures', 0) or 0) > 0:
            has_failures = True

    cond2_m6 = bool(route_results) and all(route_results) and not has_failures
    if not route_results:
        reasons.append('Condition 2 (M6) failed: missing route parity result (route_parity / routes_ok).')
    elif not all(route_results):
        reasons.append('Condition 2 (M6) failed: route disagreement.')
    if has_failures:
        reasons.append('Condition 2 (M6) failed: cell/arm/genome failure.')

    # Condition 3: labelled EC, all label sets pooled: improved > harmed with one-sided sign test p <= 0.05
    cond3_overall = True
    overall = summary.get('overall')
    if not isinstance(overall, dict) or ('improved' not in overall and 'harmed' not in overall):
        cond3_overall = False
        reasons.append('Condition 3 failed: missing input overall.')
    else:
        imp = int(overall.get('improved', 0))
        har = int(overall.get('harmed', 0))
        p_imp = float(overall.get('p_improve', sign_test_one_sided_p(imp, imp + har)))
        if not (imp > har and p_imp <= SIGN_TEST_ALPHA):
            cond3_overall = False
            reasons.append(
                f'Condition 3 failed: overall pooled improved={imp}, harmed={har}, p_improve={p_imp:.4g} (need improved > harmed and p <= 0.05).'
            )

    # Condition 4: no significant harm (p_harm <= 0.05) in independent pool, any claim set, any label set, or either group
    cond4_no_harm = True
    missing_c4: list[str] = []
    checked_slices: list[tuple[str, dict]] = []

    ind_slice = (
        summary.get('independent')
        if isinstance(summary.get('independent'), dict)
        else summary.get('independent_pool')
    )
    if not isinstance(ind_slice, dict):
        for sl in summary.get('slices', []) or []:
            if isinstance(sl, dict) and (
                sl.get('slice_type') == 'independent'
                or (sl.get('slice_type') == 'overall' and sl.get('slice_name') == 'independent')
            ):
                ind_slice = sl
                break
    if isinstance(ind_slice, dict) and ('p_harm' in ind_slice or 'harmed' in ind_slice or 'improved' in ind_slice):
        checked_slices.append(('overall:independent', ind_slice))
    else:
        missing_c4.append('independent')

    for prefix, mapping_key in (
        ('claim_set', 'by_claim_set'),
        ('label_set', 'by_label_set'),
        ('group', 'by_group'),
    ):
        found_for_key: list[tuple[str, dict]] = []
        mp = summary.get(mapping_key)
        if isinstance(mp, dict):
            for k, v in sorted(mp.items()):
                if isinstance(v, dict) and ('p_harm' in v or 'harmed' in v or 'improved' in v):
                    found_for_key.append((f'{prefix}:{k}', v))
        for sl in summary.get('slices', []) or []:
            if isinstance(sl, dict) and sl.get('slice_type') == prefix:
                sn = sl.get('slice_name', '')
                if 'p_harm' in sl or 'harmed' in sl or 'improved' in sl:
                    found_for_key.append((f'{prefix}:{sn}', sl))
        if found_for_key:
            checked_slices.extend(found_for_key)
        else:
            missing_c4.append(mapping_key)

    if missing_c4:
        cond4_no_harm = False
        reasons.append(f"Condition 4 failed: missing input {', '.join(missing_c4)}.")

    seen_harm_slices: set[str] = set()
    for s_label, s_dict in checked_slices:
        if s_label in seen_harm_slices:
            continue
        seen_harm_slices.add(s_label)
        imp = int(s_dict.get('improved', 0))
        har = int(s_dict.get('harmed', 0))
        disc = int(s_dict.get('discordant', imp + har))
        if 'p_harm' in s_dict and s_dict['p_harm'] is not None:
            p_h = float(s_dict['p_harm'])
        elif disc > 0:
            p_h = sign_test_one_sided_p(har, disc)
        else:
            p_h = 1.0
        if p_h <= SIGN_TEST_ALPHA:
            cond4_no_harm = False
            reasons.append(
                f'Condition 4 failed: significant harm in slice {s_label} (improved={imp}, harmed={har}, p_harm={p_h:.4g} <= 0.05).'
            )

    # Condition 5: no experimental GO label lost on balance (calls and top-1 each: lost <= gained)
    # and no experimental negative gains a call
    cond5_go_neg = True
    missing_c5: list[str] = []
    go_summaries = summary.get('cohort_go_summary')
    if not isinstance(go_summaries, list) or len(go_summaries) == 0:
        missing_c5.append('cohort_go_summary')
    else:
        tot_call_gained = sum(int(r.get('call_gained', 0)) for r in go_summaries if isinstance(r, dict))
        tot_call_lost = sum(int(r.get('call_lost', 0)) for r in go_summaries if isinstance(r, dict))
        tot_top1_gained = sum(int(r.get('top1_gained', 0)) for r in go_summaries if isinstance(r, dict))
        tot_top1_lost = sum(int(r.get('top1_lost', 0)) for r in go_summaries if isinstance(r, dict))
        if tot_call_lost > tot_call_gained or tot_top1_lost > tot_top1_gained:
            cond5_go_neg = False
            reasons.append(
                f'Condition 5 failed: experimental GO labels lost on balance (call +{tot_call_gained}/-{tot_call_lost}, top1 +{tot_top1_gained}/-{tot_top1_lost}).'
            )

    neg_block = summary.get('experimental_negatives')
    has_neg_input = (
        (isinstance(neg_block, dict) and ('gained_call' in neg_block or 'gained_0_5' in neg_block))
        or ('negatives_gained_call' in summary and summary.get('negatives_gained_call') is not None)
        or ('negatives_gained_0_5' in summary and summary.get('negatives_gained_0_5') is not None)
    )
    if not has_neg_input:
        missing_c5.append('experimental_negatives')
    else:
        if (
            isinstance(neg_block, dict)
            and 'n_registered' in neg_block
            and int(neg_block.get('n_registered') or 0) > 0
            and int(neg_block.get('n_evaluated') or 0) <= 0
        ):
            missing_c5.append('experimental_negatives')
        neg_gained = 0
        if isinstance(neg_block, dict):
            neg_gained = int(neg_block.get('gained_call', neg_block.get('gained_0_5', 0)) or 0)
        if int(summary.get('negatives_gained_call', summary.get('negatives_gained_0_5', 0)) or 0) > 0:
            neg_gained = max(
                neg_gained,
                int(summary.get('negatives_gained_call', summary.get('negatives_gained_0_5', 0)) or 0),
            )
        if neg_gained > 0:
            cond5_go_neg = False
            reasons.append(f'Condition 5 failed: {neg_gained} experimental negative(s) gained a call at 0.5.')

    if missing_c5:
        cond5_go_neg = False
        reasons.append(f"Condition 5 failed: missing input {', '.join(missing_c5)}.")

    # Condition 6: unconfirmed EC calls created on labelled proteins <= net improved labelled EC pairs (all label sets)
    cond6_unconf = True
    missing_c6: list[str] = []
    if not isinstance(overall, dict) or ('improved' not in overall and 'harmed' not in overall):
        missing_c6.append('overall')
    if 'unconfirmed_ec_calls_created' not in summary or summary.get('unconfirmed_ec_calls_created') is None:
        missing_c6.append('unconfirmed_ec_calls_created')
    if missing_c6:
        cond6_unconf = False
        reasons.append(f"Condition 6 failed: missing input {', '.join(missing_c6)}.")
    else:
        net_improved = int(overall.get('improved', 0)) - int(overall.get('harmed', 0))
        unconf_raw = summary['unconfirmed_ec_calls_created']
        n_unconf = len(unconf_raw) if isinstance(unconf_raw, list) else int(unconf_raw)
        if n_unconf > net_improved:
            cond6_unconf = False
            reasons.append(
                f'Condition 6 failed: unconfirmed EC calls created ({n_unconf}) > net improved labelled EC pairs ({net_improved}).'
            )

    # Condition 7: median paired wall-time ratio on/off over all Price cells <= 1.20, and median peak-memory ratio <= 1.20
    cond7_rt = True
    rt = summary.get('runtime_memory', {})
    wall_candidates: list[tuple[str, float | None]] = []
    rss_candidates: list[tuple[str, float | None]] = []
    if isinstance(rt, dict):
        wall_candidates.append(('price_median_wall_ratio', rt.get('price_median_wall_ratio')))
        rss_candidates.append(('price_median_rss_ratio', rt.get('price_median_rss_ratio')))
        price_ov = rt.get('price_overall')
        if isinstance(price_ov, dict):
            wall_candidates.append(('price_overall.median_wall_ratio', price_ov.get('median_wall_ratio')))
            rss_candidates.append(('price_overall.median_rss_ratio', price_ov.get('median_rss_ratio')))
    for k in ('price_median_wall_ratio', 'median_wall_ratio', 'wall_ratio'):
        if k in summary:
            wall_candidates.append((k, summary.get(k)))
    for k in ('price_median_rss_ratio', 'median_rss_ratio', 'max_rss_ratio', 'rss_ratio'):
        if k in summary:
            rss_candidates.append((k, summary.get(k)))

    present_wall = [(name, float(val)) for name, val in wall_candidates if val is not None]
    present_rss = [(name, float(val)) for name, val in rss_candidates if val is not None]
    missing_c7: list[str] = []
    if not present_wall:
        missing_c7.append('price_median_wall_ratio')
    if not present_rss:
        missing_c7.append('price_median_rss_ratio')
    if missing_c7:
        cond7_rt = False
        reasons.append(f"Condition 7 failed: missing input runtime_memory ({', '.join(missing_c7)}).")

    for name, val in present_wall:
        if val > RUNTIME_MEMORY_CEILING:
            cond7_rt = False
            reasons.append(
                f'Condition 7 failed: {name}={val:.4f} exceeds {RUNTIME_MEMORY_CEILING:.2f}x wall-time ceiling.'
            )
    for name, val in present_rss:
        if val > RUNTIME_MEMORY_CEILING:
            cond7_rt = False
            reasons.append(
                f'Condition 7 failed: {name}={val:.4f} exceeds {RUNTIME_MEMORY_CEILING:.2f}x peak-memory ceiling.'
            )

    if not (cond1_m1 and cond2_m6):
        recommendation = 'not ready'
    elif not (cond3_overall and cond4_no_harm and cond5_go_neg and cond6_unconf and cond7_rt):
        recommendation = 'switch'
    else:
        recommendation = 'default on'

    return DecisionResult({
        'recommendation': recommendation,
        'verdict': recommendation,
        'status': recommendation,
        'conditions': {
            '1_m1_off_equals_rel': cond1_m1,
            '2_m6_routes_and_no_failures': cond2_m6,
            '3_overall_improved_gt_harmed_p_le_0_05': cond3_overall,
            '4_no_significant_harm_p_le_0_05': cond4_no_harm,
            '5_no_go_net_loss_and_no_negative_gained_call': cond5_go_neg,
            '6_unconfirmed_calls_le_net_improved': cond6_unconf,
            '7_price_median_wall_and_rss_ratio_le_1_20': cond7_rt,
        },
        'reasons': reasons,
    })


evaluate_decision = decide
apply_decision_rule = decide


def render_tables_md(summary: dict) -> str:
    lines: list[str] = []
    lines.append('# Operon EC Prior Full-Pipeline Regression Tables (`off` vs `on`)')
    lines.append('')

    dec = summary['decision']
    lines.append('## 0. Frozen Decision Rule Verdict')
    lines.append('')
    lines.append(f"- **Recommendation**: `{dec['recommendation']}`")
    for k, v in dec['conditions'].items():
        lines.append(f"- `{k}`: `{'PASS' if v else 'FAIL'}`")
    for r in dec.get('reasons', []):
        lines.append(f'  - {r}')
    lines.append('')

    # 1. Overall (all + independent), per group, per label set (including fb_new), per claim set
    lines.append('## 1. Labelled EC Pair Outcomes (Overall, Independent Pool, Group, Label Set, Claim Set)')
    lines.append('')
    lines.append(
        '| Slice type | Slice | Pairs | Improved | Harmed | Mixed | Unchanged | Discordant | p (improve) | p (harm) | Call + / - | Top-1 + / - | Top-gene + / - | Capped >500 |'
    )
    lines.append('|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---:|')
    for s in summary['slices']:
        if s['slice_type'] == 'genome':
            continue
        lines.append(
            f"| `{s['slice_type']}` | `{s['slice_name']}` | {s['n_pairs']} | {s['improved']} | "
            f"{s['harmed']} | {s['mixed']} | {s['unchanged']} | {s['discordant']} | "
            f"{s['p_improve']:.4g} | {s['p_harm']:.4g} | "
            f"+{s['call_gained']} / -{s['call_lost']} ({s['call_a']}->{s['call_b']}) | "
            f"+{s['top1_gained']} / -{s['top1_lost']} ({s['top1_a']}->{s['top1_b']}) | "
            f"+{s['topgene_gained']} / -{s['topgene_lost']} ({s['topgene_a']}->{s['topgene_b']}) | "
            f"{s['topgene_capped_cases']} |"
        )
    lines.append('')

    # 2. Per genome
    lines.append('## 2. Labelled EC Pair Outcomes Per Genome')
    lines.append('')
    lines.append(
        '| Genome | Pairs | Improved | Harmed | Mixed | Unchanged | Discordant | p (improve) | p (harm) | Call + / - | Top-1 + / - | Top-gene + / - |'
    )
    lines.append('|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|')
    for s in summary['slices']:
        if s['slice_type'] != 'genome':
            continue
        lines.append(
            f"| `{s['slice_name']}` | {s['n_pairs']} | {s['improved']} | {s['harmed']} | "
            f"{s['mixed']} | {s['unchanged']} | {s['discordant']} | "
            f"{s['p_improve']:.4g} | {s['p_harm']:.4g} | "
            f"+{s['call_gained']} / -{s['call_lost']} | "
            f"+{s['top1_gained']} / -{s['top1_lost']} | "
            f"+{s['topgene_gained']} / -{s['topgene_lost']} |"
        )
    lines.append('')

    # 3. Harmed pairs & pairs losing call or top-1
    lines.append('## 3. Harmed Pairs and Pairs Losing Call or Top-1')
    lines.append('')
    lines.append(
        '| Label set | Claim set | Genome | Protein | EC | Score off | Score on | Call | Top-1 | Top-gene | Raw outcome | Outcome |'
    )
    lines.append('|---|---|---|---|---|---:|---:|---|---|---|---|---|')
    if summary['harmed_pairs']:
        for hp in summary['harmed_pairs']:
            lines.append(
                f"| `{hp['label_set']}` | `{hp['claim_set']}` | `{hp['genome']}` | `{hp['protein_id']}` | "
                f"`{hp['ec']}` | {hp['score_a']:.6g} | {hp['score_b']:.6g} | "
                f"{hp['call_a']}->{hp['call_b']} ({hp['call_delta']}) | "
                f"{hp['top1_a']}->{hp['top1_b']} ({hp['top1_delta']}) | "
                f"{hp['topgene_a']}->{hp['topgene_b']} ({hp['topgene_delta']}) | "
                f"`{hp['raw_outcome']}` | `{hp['outcome']}` |"
            )
    else:
        lines.append('| - | - | - | - | - | 0 | 0 | - | - | - | - | - |')
    lines.append('')

    # 4. Unconfirmed EC calls on labelled proteins & genome-wide EC/GO call changes per claim set
    lines.append('## 4. Unconfirmed EC Calls on Labelled Proteins and Genome-Wide Call Changes Per Claim Set')
    lines.append('')
    lines.append(
        '| Claim set | Cells | Unconfirmed EC calls on labelled proteins | EC calls off | EC calls on | EC gained | EC lost | GO calls off | GO calls on | GO gained | GO lost | Changed EC rows | Changed GO rows |'
    )
    lines.append('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for cs_row in summary['calls_by_claim_set']:
        lines.append(
            f"| `{cs_row['claim_set']}` | {cs_row['cells']} | {cs_row['unconfirmed_ec_calls_created']} | "
            f"{cs_row['ec_calls_a']} | {cs_row['ec_calls_b']} | {cs_row['ec_gained_calls']} | {cs_row['ec_lost_calls']} | "
            f"{cs_row['go_calls_a']} | {cs_row['go_calls_b']} | {cs_row['go_gained_calls']} | {cs_row['go_lost_calls']} | "
            f"{cs_row['ec_changed_rows']} | {cs_row['go_changed_rows']} |"
        )
    lines.append('')

    # 5. Experimental negatives
    neg = summary['experimental_negatives']
    lines.append('## 5. Experimental Negatives Check')
    lines.append('')
    lines.append(
        f"- Registered negatives: {neg['n_registered']}; evaluated cell-observations: {neg['n_evaluated']}; "
        f"calls off: {neg['call_a']}; calls on: {neg['call_b']}; **gained calls (`off < 0.5 <= on`)**: {neg['gained_call']}."
    )
    lines.append('')

    # 6. Cohort GO labels
    lines.append('## 6. Cohort Experimental GO Label Outcomes')
    lines.append('')
    lines.append(
        '| Claim set | GO pairs | Call off | Call on | Call gained | Call lost | Top-1 off | Top-1 on | Top-1 gained | Top-1 lost |'
    )
    lines.append('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for gr in summary['cohort_go_summary']:
        lines.append(
            f"| `{gr['claim_set']}` | {gr['n_pairs']} | {gr['call_a']} | {gr['call_b']} | "
            f"{gr['call_gained']} | {gr['call_lost']} | {gr['top1_a']} | {gr['top1_b']} | "
            f"{gr['top1_gained']} | {gr['top1_lost']} |"
        )
    lines.append('')

    # 7. Runtime, memory ratios (on/off), failures, and M1 release identity
    lines.append('## 7. Runtime & Memory Ratios (`on / off`), Failures, and M1 Identity')
    lines.append('')
    lines.append(
        '| Claim set / Scope | Cells | M1 identical / checked | Failures | Wall off->on (s) | Median wall ratio (range) | RSS off->on (KB) | Median RSS ratio (range) |'
    )
    lines.append('|---|---:|---|---:|---|---:|---|---:|')
    for rm in summary['runtime_and_m1_by_claim_set'] + [
        {'claim_set': 'PRICE_ALL', **summary['runtime_memory']['price_overall']},
    ]:
        mw = f"{rm['median_wall_ratio']:.3f}x" if rm.get('median_wall_ratio') is not None else '-'
        rw = (
            f"[{rm['min_wall_ratio']:.3f}x, {rm['max_wall_ratio']:.3f}x]"
            if rm.get('min_wall_ratio') is not None
            else '-'
        )
        mr = f"{rm['median_rss_ratio']:.3f}x" if rm.get('median_rss_ratio') is not None else '-'
        rr = (
            f"[{rm['min_rss_ratio']:.3f}x, {rm['max_rss_ratio']:.3f}x]"
            if rm.get('min_rss_ratio') is not None
            else '-'
        )
        lines.append(
            f"| `{rm['claim_set']}` | {rm['cells']} | {rm['m1_identical']}/{rm['m1_checked']} | {rm['failures']} | "
            f"{rm['total_wall_seconds_off']:.1f}->{rm['total_wall_seconds_on']:.1f} | {mw} {rw} | "
            f"{rm['total_max_rss_kb_off']}->{rm['total_max_rss_kb_on']} | {mr} {rr} |"
        )
    lines.append('')
    return '\n'.join(lines)


def evaluate(
    cells_dir: Path | str | None,
    cohort_dir: Path | str | None,
    price148_manifest: Path | str | None,
    price_swissprot: Path | str | None,
    cohort_labels: Path | str | None,
    out_dir: Path | str,
    operon_registry: Path | str | None = DEFAULT_OPERON_REGISTRY,
    timing_dir: Path | str | None = None,
    routes_path: Path | str | None = None,
) -> dict:
    """Run full operon-regression evaluation and write TSV tables, `tables.md`, and `summary.json`."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    base_ec_labels = load_labels(
        Path(price148_manifest) if price148_manifest else None,
        Path(price_swissprot) if price_swissprot else None,
        Path(cohort_labels) if cohort_labels else None,
    )
    fb_new_labels = load_fb_new_labels(operon_registry)
    ec_labels = sorted(set(base_ec_labels) | set(fb_new_labels))
    go_labels = load_cohort_go_labels(cohort_labels)
    negatives = load_experimental_negatives(operon_registry, price_swissprot, cohort_labels)

    pooled_ec_by_genome: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    ec_labels_by_genome: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for label_set, genome, pid, ec in ec_labels:
        pooled_ec_by_genome[genome][pid].add(ec)
        ec_labels_by_genome[genome].append((label_set, pid, ec))

    go_labels_by_genome: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for genome, pid, go_id in go_labels:
        go_labels_by_genome[genome].append((pid, go_id))

    negatives_by_genome: dict[str, list[dict]] = defaultdict(list)
    for neg in negatives:
        negatives_by_genome[neg['genome']].append(neg)

    price_entries, price_failures = _discover_price_cells(Path(cells_dir) if cells_dir else None)
    cohort_entries, cohort_failures = _discover_cohort_cells(Path(cohort_dir) if cohort_dir else None)
    all_entries = price_entries + cohort_entries
    all_failures = price_failures + cohort_failures

    outcome_rows: list[dict] = []
    unconfirmed_rows: list[dict] = []
    calls_by_cell: list[dict] = []
    cohort_go_rows: list[dict] = []
    negative_rows: list[dict] = []

    present_claim_sets = {e['claim_set'] for e in all_entries} | {f['claim_set'] for f in all_failures}
    ordered_cs = _ordered_claim_sets(present_claim_sets)

    cs_rank = {cs: i for i, cs in enumerate(ordered_cs)}
    all_entries.sort(key=lambda e: (cs_rank.get(e['claim_set'], 999), e['genome'], e['cell']))

    for entry in all_entries:
        cs = entry['claim_set']
        genome = entry['genome']
        group = entry['group']
        artifacts = load_pair_artifacts(entry['pair_dir'])
        pj = artifacts['pair_json']

        # 1. Evaluate labelled EC pairs on this genome (including fb_new)
        for label_set, pid, ec in ec_labels_by_genome.get(genome, []):
            row = evaluate_labelled_pair(artifacts, label_set, group, cs, genome, pid, ec)
            outcome_rows.append(row)

        # 2. Unconfirmed EC calls on labelled proteins (pooled per genome across all EC label sets)
        created_unconf = count_unconfirmed_ec_calls(
            artifacts['ec_scores_a'],
            artifacts['ec_scores_b'],
            pooled_ec_by_genome.get(genome, {}),
        )
        for u in created_unconf:
            unconfirmed_rows.append({
                'claim_set': cs,
                'group': group,
                'genome': genome,
                'protein_id': u['protein_id'],
                'ec': u['ec'],
                'score_a': u['score_a'],
                'score_b': u['score_b'],
            })

        # 3. Calls at 0.5 and changed rows from pair.json (EC and GO separately)
        calls_a_type = pj.get('calls_a_by_type', {})
        calls_b_type = pj.get('calls_b_by_type', {})
        gained_type = pj.get('gained_calls_by_type', {})
        lost_type = pj.get('lost_calls_by_type', {})
        chg_type = pj.get('changed_rows_by_type', {})
        up_type = pj.get('score_up_by_type', {})
        down_type = pj.get('score_down_by_type', {})

        calls_by_cell.append({
            'claim_set': cs,
            'group': group,
            'genome': genome,
            'cell': entry['cell'],
            'rows': int(pj.get('rows', 0)),
            'changed_rows': int(pj.get('changed_rows', 0)),
            'changed_proteins': int(pj.get('changed_proteins', 0)),
            'unconfirmed_ec_calls_created': len(created_unconf),
            'ec_calls_a': int(calls_a_type.get('EC', 0)),
            'ec_calls_b': int(calls_b_type.get('EC', 0)),
            'ec_gained_calls': int(gained_type.get('EC', 0)),
            'ec_lost_calls': int(lost_type.get('EC', 0)),
            'ec_changed_rows': int(chg_type.get('EC', 0)),
            'ec_score_up': int(up_type.get('EC', 0)),
            'ec_score_down': int(down_type.get('EC', 0)),
            'go_calls_a': int(calls_a_type.get('GO', 0)),
            'go_calls_b': int(calls_b_type.get('GO', 0)),
            'go_gained_calls': int(gained_type.get('GO', 0)),
            'go_lost_calls': int(lost_type.get('GO', 0)),
            'go_changed_rows': int(chg_type.get('GO', 0)),
            'go_score_up': int(up_type.get('GO', 0)),
            'go_score_down': int(down_type.get('GO', 0)),
        })

        # 4. Cohort GO labels evaluation
        if genome in go_labels_by_genome:
            cohort_go_rows.extend(
                evaluate_cohort_go_for_genome(
                    artifacts['go_scores_a'],
                    artifacts['go_scores_b'],
                    go_labels_by_genome[genome],
                    genome,
                    cs,
                )
            )

        # 5. Experimental negatives evaluation
        if genome in negatives_by_genome:
            _augment_artifacts_with_changed(artifacts, Path(entry['pair_dir']))
            negative_rows.extend(
                evaluate_negatives_for_genome(
                    artifacts,
                    negatives_by_genome[genome],
                    genome,
                    group,
                    cs,
                )
            )

    # Slices: overall ('all' and 'independent' excluding fb_new), per claim set, per group, per label set, per genome
    slices: list[dict] = []
    overall_slice = summarize_outcome_slice('overall', 'all', outcome_rows)
    slices.append(overall_slice)

    independent_rows = [r for r in outcome_rows if r['label_set'] != 'fb_new']
    independent_slice = summarize_outcome_slice('overall', 'independent', independent_rows)
    slices.append(independent_slice)

    by_claim_set: dict[str, dict] = {}
    for cs in ordered_cs:
        sub = [r for r in outcome_rows if r['claim_set'] == cs]
        s = summarize_outcome_slice('claim_set', cs, sub)
        slices.append(s)
        by_claim_set[cs] = s

    by_group: dict[str, dict] = {}
    for grp in ('price', 'cohort'):
        sub = [r for r in outcome_rows if r['group'] == grp]
        if sub or any(e['group'] == grp for e in all_entries):
            s = summarize_outcome_slice('group', grp, sub)
            slices.append(s)
            by_group[grp] = s

    by_label_set: dict[str, dict] = {}
    present_ls = list(LABEL_SET_ORDER) + sorted({r['label_set'] for r in outcome_rows} - set(LABEL_SET_ORDER))
    for ls in present_ls:
        sub = [r for r in outcome_rows if r['label_set'] == ls]
        if sub or ls == 'fb_new' and fb_new_labels:
            s = summarize_outcome_slice('label_set', ls, sub)
            slices.append(s)
            by_label_set[ls] = s

    by_genome: dict[str, dict] = {}
    for g in sorted({r['genome'] for r in outcome_rows} | {e['genome'] for e in all_entries}):
        sub = [r for r in outcome_rows if r['genome'] == g]
        s = summarize_outcome_slice('genome', g, sub)
        slices.append(s)
        by_genome[g] = s

    harmed_pairs = [r for r in outcome_rows if r['outcome'] == 'harmed']
    lost_call_or_top1_pairs = [
        r for r in outcome_rows if r['call_delta'] == 'lost' or r['top1_delta'] == 'lost'
    ]

    calls_by_claim_set: list[dict] = []
    for cs in ordered_cs:
        c_sub = [c for c in calls_by_cell if c['claim_set'] == cs]
        calls_by_claim_set.append({
            'claim_set': cs,
            'cells': len(c_sub),
            'unconfirmed_ec_calls_created': sum(c['unconfirmed_ec_calls_created'] for c in c_sub),
            'ec_calls_a': sum(c['ec_calls_a'] for c in c_sub),
            'ec_calls_b': sum(c['ec_calls_b'] for c in c_sub),
            'ec_gained_calls': sum(c['ec_gained_calls'] for c in c_sub),
            'ec_lost_calls': sum(c['ec_lost_calls'] for c in c_sub),
            'ec_changed_rows': sum(c['ec_changed_rows'] for c in c_sub),
            'go_calls_a': sum(c['go_calls_a'] for c in c_sub),
            'go_calls_b': sum(c['go_calls_b'] for c in c_sub),
            'go_gained_calls': sum(c['go_gained_calls'] for c in c_sub),
            'go_lost_calls': sum(c['go_lost_calls'] for c in c_sub),
            'go_changed_rows': sum(c['go_changed_rows'] for c in c_sub),
        })

    cohort_go_summary: list[dict] = []
    for cs in ordered_cs:
        g_sub = [r for r in cohort_go_rows if r['claim_set'] == cs]
        if not g_sub and not cs.startswith('cohort_'):
            continue
        cohort_go_summary.append({
            'claim_set': cs,
            'n_pairs': len(g_sub),
            'call_a': sum(1 for r in g_sub if r['call_a']),
            'call_b': sum(1 for r in g_sub if r['call_b']),
            'call_gained': sum(1 for r in g_sub if r['call_delta'] == 'gained'),
            'call_lost': sum(1 for r in g_sub if r['call_delta'] == 'lost'),
            'call_unchanged': sum(1 for r in g_sub if r['call_delta'] == 'unchanged'),
            'top1_a': sum(1 for r in g_sub if r['top1_a']),
            'top1_b': sum(1 for r in g_sub if r['top1_b']),
            'top1_gained': sum(1 for r in g_sub if r['top1_delta'] == 'gained'),
            'top1_lost': sum(1 for r in g_sub if r['top1_delta'] == 'lost'),
            'top1_unchanged': sum(1 for r in g_sub if r['top1_delta'] == 'unchanged'),
        })
    cohort_go_changed_pairs = [
        r for r in cohort_go_rows if r['call_delta'] != 'unchanged' or r['top1_delta'] != 'unchanged'
    ]

    # Runtime, memory ratios (on/off), failures, and M1 identity per claim set, overall Price, cohort, and timing
    runtime_and_m1: list[dict] = []
    for cs in ordered_cs:
        e_sub = [e for e in all_entries if e['claim_set'] == cs]
        f_sub = [f for f in all_failures if f['claim_set'] == cs]
        runtime_and_m1.append({'claim_set': cs, **_summarize_entry_ratios(e_sub, f_sub)})

    price_overall_rt = _summarize_entry_ratios(price_entries, price_failures)
    cohort_overall_rt = _summarize_entry_ratios(cohort_entries, cohort_failures)
    cohort_by_cs = {
        cs: _summarize_entry_ratios(
            [e for e in cohort_entries if e['claim_set'] == cs],
            [f for f in cohort_failures if f['claim_set'] == cs],
        )
        for cs in ordered_cs
        if cs.startswith('cohort_')
    }

    timing_entries, timing_failures = _discover_price_cells(Path(timing_dir) if timing_dir else None)
    timing_rt = _summarize_entry_ratios(timing_entries, timing_failures) if timing_entries else None

    runtime_memory = {
        'ceiling_ratio': RUNTIME_MEMORY_CEILING,
        'by_claim_set': {r['claim_set']: r for r in runtime_and_m1},
        'price_overall': price_overall_rt,
        'price_median_wall_ratio': price_overall_rt['median_wall_ratio'],
        'price_median_rss_ratio': price_overall_rt['median_rss_ratio'],
        'cohort_overall': cohort_overall_rt,
        'cohort_by_claim_set': cohort_by_cs,
        'cohort_wall_ratio': cohort_overall_rt['median_wall_ratio'],
        'cohort_rss_ratio': cohort_overall_rt['median_rss_ratio'],
        'timing_overall': timing_rt,
    }

    gained_negatives = [r for r in negative_rows if r['gained_call']]
    experimental_negatives_summary = {
        'n_registered': len(negatives),
        'n_evaluated': len(negative_rows),
        'call_a': sum(1 for r in negative_rows if r['call_a']),
        'call_b': sum(1 for r in negative_rows if r['call_b']),
        'gained_call': len(gained_negatives),
        'gained_0_5': len(gained_negatives),
        'lost_call': sum(1 for r in negative_rows if r['call_delta'] == 'lost'),
        'all_clear': len(gained_negatives) == 0,
        'gained_rows': gained_negatives,
    }

    route_parity = _load_routes_status(routes_path)

    ctx_m1_entries = [
        e for e in price_entries
        if not e.get('is_timing', False)
        and e.get('source', 'context') == 'context'
        and e.get('claim_set') not in PRICE_CONTRACT_CLAIM_SETS
    ]
    ctx_checked = [e for e in ctx_m1_entries if e.get('release_identical') is not None]
    price_context_m1 = (
        all(e.get('release_identical') is True for e in ctx_m1_entries)
        if ctx_checked
        else None
    )

    con_m1_entries = [
        e for e in price_entries
        if not e.get('is_timing', False)
        and (e.get('source') == 'contract' or e.get('claim_set') in PRICE_CONTRACT_CLAIM_SETS)
    ]
    con_checked = [e for e in con_m1_entries if e.get('release_identical') is not None]
    price_contract_m1 = (
        all(e.get('release_identical') is True for e in con_m1_entries)
        if con_checked
        else None
    )

    coh_m1_entries = [e for e in cohort_entries if not e.get('is_timing', False)]
    coh_checked = [e for e in coh_m1_entries if e.get('release_identical') is not None]
    cohort_m1 = (
        all(e.get('release_identical') is True for e in coh_m1_entries)
        if coh_checked
        else None
    )

    identity_checks = {
        'price_context_all_rel_equals_off': price_context_m1,
        'price_contract_all_rel_equals_off': price_contract_m1,
        'cohort_all_rel_equals_off': cohort_m1,
        'price_context_m1_checked': len(ctx_checked),
        'price_contract_m1_checked': len(con_checked),
        'cohort_m1_checked': len(coh_checked),
    }
    m1_all_identical = bool(
        price_context_m1 is True
        and price_contract_m1 is True
        and cohort_m1 is True
    )

    summary = {
        'schema': SCHEMA,
        'decision_rule': DECISION_RULE,
        'overall': overall_slice,
        'independent': independent_slice,
        'independent_pool': independent_slice,
        'fb_new': by_label_set.get('fb_new', summarize_outcome_slice('label_set', 'fb_new', [])),
        'by_claim_set': by_claim_set,
        'by_group': by_group,
        'by_label_set': by_label_set,
        'by_genome': by_genome,
        'slices': slices,
        'harmed_pairs': harmed_pairs,
        'lost_call_or_top1_pairs': lost_call_or_top1_pairs,
        'unconfirmed_ec_calls_created': unconfirmed_rows,
        'unconfirmed_by_claim_set': {
            r['claim_set']: r['unconfirmed_ec_calls_created'] for r in calls_by_claim_set
        },
        'calls_by_claim_set': calls_by_claim_set,
        'calls_by_genome_claim_set': calls_by_cell,
        'cohort_go_summary': cohort_go_summary,
        'cohort_go_changed_pairs': cohort_go_changed_pairs,
        'experimental_negatives': experimental_negatives_summary,
        'runtime_and_m1_by_claim_set': runtime_and_m1,
        'runtime_memory': runtime_memory,
        'route_parity': route_parity,
        'failures': all_failures,
        'identity_checks': identity_checks,
        'm1_all_identical': m1_all_identical,
        'off_equals_rel': m1_all_identical,
    }
    summary['decision'] = decide(summary)

    # Write TSV tables (all gap-fix evaluator TSVs plus experimental_negatives.tsv)
    _write_tsv(out / 'outcomes.tsv', OUTCOMES_COLUMNS, outcome_rows)
    _write_tsv(out / 'summary_slices.tsv', SLICE_COLUMNS, slices)
    _write_tsv(out / 'harmed_pairs.tsv', OUTCOMES_COLUMNS, harmed_pairs)
    _write_tsv(out / 'lost_call_or_top1.tsv', OUTCOMES_COLUMNS, lost_call_or_top1_pairs)
    _write_tsv(
        out / 'unconfirmed_calls.tsv',
        ['claim_set', 'group', 'genome', 'protein_id', 'ec', 'score_a', 'score_b'],
        unconfirmed_rows,
    )
    _write_tsv(
        out / 'calls_by_genome_claim_set.tsv',
        [
            'claim_set', 'group', 'genome', 'cell', 'rows', 'changed_rows', 'changed_proteins',
            'unconfirmed_ec_calls_created', 'ec_calls_a', 'ec_calls_b', 'ec_gained_calls',
            'ec_lost_calls', 'ec_changed_rows', 'ec_score_up', 'ec_score_down',
            'go_calls_a', 'go_calls_b', 'go_gained_calls', 'go_lost_calls',
            'go_changed_rows', 'go_score_up', 'go_score_down',
        ],
        calls_by_cell,
    )
    _write_tsv(
        out / 'cohort_go_summary.tsv',
        [
            'claim_set', 'n_pairs', 'call_a', 'call_b', 'call_gained', 'call_lost',
            'call_unchanged', 'top1_a', 'top1_b', 'top1_gained', 'top1_lost', 'top1_unchanged',
        ],
        cohort_go_summary,
    )
    _write_tsv(
        out / 'cohort_go_changed_pairs.tsv',
        ['claim_set', 'genome', 'protein_id', 'go_id', 'score_a', 'score_b', 'call_delta', 'top1_delta'],
        cohort_go_changed_pairs,
    )
    _write_tsv(out / 'experimental_negatives.tsv', NEGATIVES_COLUMNS, negative_rows)
    _write_tsv(out / 'runtime_and_m1.tsv', RUNTIME_RATIO_COLUMNS, runtime_and_m1)

    tables_md = render_tables_md(summary)
    (out / 'tables.md').write_text(tables_md, encoding='utf-8')
    (out / 'summary.json').write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    return summary


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cells', type=Path, default=None, help='Directory of Price cell folders')
    p.add_argument('--cohort', type=Path, default=None, help='Directory of cohort claim-set folders')
    p.add_argument('--timing', type=Path, default=None, help='Optional directory of controlled timing cell folders')
    p.add_argument('--routes', type=Path, default=None, help='Optional routes.json from routes_check.py')
    p.add_argument('--price148-manifest', type=Path, default=None, help='Price-149 manifest TSV')
    p.add_argument('--price-swissprot', type=Path, default=None, help='Price-22 Swiss-Prot experimental EC TSV')
    p.add_argument('--cohort-labels', type=Path, default=None, help='Cohort labels.tsv (experimental EC and GO)')
    p.add_argument(
        '--operon-registry',
        type=Path,
        default=DEFAULT_OPERON_REGISTRY,
        help='Operon EC prior locus registry JSON (loci.json with fb_new and negatives)',
    )
    p.add_argument('--out', type=Path, required=True, help='Evaluation output directory (or protein-ids JSON file)')
    p.add_argument(
        '--write-protein-ids',
        action='store_true',
        help='Write pooled {genome: [protein_ids]} JSON (including fb_new and negatives) to --out and exit',
    )
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    if args.write_protein_ids:
        pids_map = build_pooled_protein_ids(
            args.price148_manifest,
            args.price_swissprot,
            args.cohort_labels,
            operon_registry=args.operon_registry,
        )
        out_p = Path(args.out)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(pids_map, indent=1, sort_keys=True) + '\n', encoding='utf-8')
        print(json.dumps({'genomes': len(pids_map), 'out': str(out_p)}, sort_keys=True))
        return 0

    summary = evaluate(
        cells_dir=args.cells,
        cohort_dir=args.cohort,
        price148_manifest=args.price148_manifest,
        price_swissprot=args.price_swissprot,
        cohort_labels=args.cohort_labels,
        out_dir=args.out,
        operon_registry=args.operon_registry,
        timing_dir=args.timing,
        routes_path=args.routes,
    )
    print(
        json.dumps(
            {
                'decision': summary['decision']['recommendation'],
                'overall': {
                    k: summary['overall'][k]
                    for k in ('n_pairs', 'improved', 'harmed', 'unchanged', 'p_improve', 'p_harm')
                },
                'independent': {
                    k: summary['independent'][k]
                    for k in ('n_pairs', 'improved', 'harmed', 'unchanged', 'p_improve', 'p_harm')
                },
                'm1_all_identical': summary['m1_all_identical'],
                'failures': len(summary['failures']),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == '__main__':
    sys.exit(main())
