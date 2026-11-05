#!/usr/bin/env python3
"""Evaluate the full-pipeline gap-prior EC-namespace regression (`off` vs `on`).

Reads retained small pair files (`labelled.tsv.gz`, `ec_top.tsv.gz`, `pair.json`, `receipt.json`,
`cohort_compare.json`) and experimental EC/GO labels, computes three-indicator outcomes (`call`,
`top1`, `topgene`), exact one-sided binomial sign tests (`math.comb`), unconfirmed EC calls on
labelled proteins, genome-wide call changes, GO side effects, runtime/memory deltas, failures,
and M1 release identity counts, and writes TSV tables, `tables.md`, and `summary.json`.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

if not hasattr(hashlib, 'file_digest'):
    def _file_digest(fileobj, digest):
        h = hashlib.new(digest) if isinstance(digest, str) else digest()
        while True:
            chunk = fileobj.read(65536)
            if not chunk:
                break
            h.update(chunk)
        return h

    hashlib.file_digest = _file_digest  # type: ignore[attr-defined]

from row5_masked_context.registry import load_labels  # noqa: E402

SCHEMA = 'gspa.gapfix-regression-evaluation/1'

CLAIM_SET_ORDER = (
    'clean',
    'graphec',
    'dpz',
    'mapred',
    'enzbert',
    'topec',
    'diamond',
    'diamond_learned',
    'cohort_homology',
    'cohort_diamond',
)

PREDICTOR_TO_CLAIM_SET = {
    'clean': 'clean',
    'CLEAN': 'clean',
    'graphec': 'graphec',
    'GraphEC': 'graphec',
    'dpz': 'dpz',
    'deepprozyme': 'dpz',
    'DeepProZyme': 'dpz',
    'mapred': 'mapred',
    'MAPred': 'mapred',
    'enzbert': 'enzbert',
    'EnzBERT': 'enzbert',
    'topec': 'topec',
    'TopEC': 'topec',
    'diamond': 'diamond',
    'DIAMOND': 'diamond',
    'swissprot_diamond_baseline': 'diamond',
}

OUTCOMES_COLUMNS = [
    'label_set',
    'group',
    'claim_set',
    'genome',
    'protein_id',
    'ec',
    'score_a',
    'score_b',
    'call_a',
    'call_b',
    'call_delta',
    'top1_a',
    'top1_b',
    'top1_delta',
    'topgene_a',
    'topgene_b',
    'topgene_delta',
    'capped_overflow_a',
    'capped_overflow_b',
    'raw_outcome',
    'outcome',
]

SLICE_COLUMNS = [
    'slice_type',
    'slice_name',
    'n_pairs',
    'improved',
    'harmed',
    'mixed',
    'unchanged',
    'discordant',
    'p_improve',
    'p_harm',
    'call_a',
    'call_b',
    'call_gained',
    'call_lost',
    'top1_a',
    'top1_b',
    'top1_gained',
    'top1_lost',
    'topgene_a',
    'topgene_b',
    'topgene_gained',
    'topgene_lost',
    'topgene_capped_cases',
]


def sign_test_one_sided_p(k: int, n: int) -> float:
    """Exact one-sided binomial p-value P(X >= k | n, p=0.5) using `math.comb`."""
    if n <= 0 or k <= 0:
        return 1.0
    if k > n:
        return 0.0
    total = sum(math.comb(n, i) for i in range(k, n + 1))
    return total / (2 ** n)


def classify_indicator_delta(before: bool, after: bool) -> str:
    if not before and after:
        return 'gained'
    if before and not after:
        return 'lost'
    return 'unchanged'


def load_cohort_go_labels(cohort_labels: Path | str | None) -> list[tuple[str, str, str]]:
    """Return sorted unique `(genome_id, protein_id, go_id)` tuples with `tier == 'experimental'`
    and `function_id` starting with `'GO:'`.
    """
    if not cohort_labels or not Path(cohort_labels).is_file():
        return []
    out: set[tuple[str, str, str]] = set()
    with Path(cohort_labels).open(encoding='utf-8') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if (r.get('tier') or '').strip() != 'experimental':
                continue
            fid = (r.get('function_id') or '').strip()
            if fid.startswith('GO:'):
                out.add((r['genome_id'].strip(), r['protein_id'].strip(), fid))
    return sorted(out)


def build_pooled_protein_ids(
    price148_manifest: Path | str | None,
    price_swissprot: Path | str | None,
    cohort_labels: Path | str | None,
) -> dict[str, list[str]]:
    """Build `{genome: sorted_protein_ids}` pooling all experimental EC and GO labels."""
    by_genome: dict[str, set[str]] = defaultdict(set)
    for _ls, g, p, _ec in load_labels(
        Path(price148_manifest) if price148_manifest else None,
        Path(price_swissprot) if price_swissprot else None,
        Path(cohort_labels) if cohort_labels else None,
    ):
        by_genome[g].add(p)
    for g, p, _go in load_cohort_go_labels(cohort_labels):
        by_genome[g].add(p)
    return {g: sorted(pids) for g, pids in sorted(by_genome.items())}


def load_pair_artifacts(pair_dir: Path | str) -> dict:
    """Load `labelled.tsv.gz`, `ec_top.tsv.gz`, and `pair.json` from a pair folder.
    Duplicate rows of `(protein, type, function)` take the maximum score.
    """
    pdir = Path(pair_dir)
    ec_scores_a: dict[str, dict[str, float]] = defaultdict(dict)
    ec_scores_b: dict[str, dict[str, float]] = defaultdict(dict)
    go_scores_a: dict[str, dict[str, float]] = defaultdict(dict)
    go_scores_b: dict[str, dict[str, float]] = defaultdict(dict)

    lab_path = pdir / 'labelled.tsv.gz'
    if lab_path.is_file():
        with gzip.open(lab_path, 'rt', encoding='utf-8') as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            for r in reader:
                pid = r['protein_id']
                ftype = r['type']
                fid = r['function_id']
                sa = float(r['score_a'])
                sb = float(r['score_b'])
                if ftype == 'EC':
                    ec = fid.removeprefix('EC:')
                    if ec not in ec_scores_a[pid] or sa > ec_scores_a[pid][ec]:
                        ec_scores_a[pid][ec] = sa
                    if ec not in ec_scores_b[pid] or sb > ec_scores_b[pid][ec]:
                        ec_scores_b[pid][ec] = sb
                elif ftype == 'GO':
                    if fid not in go_scores_a[pid] or sa > go_scores_a[pid][fid]:
                        go_scores_a[pid][fid] = sa
                    if fid not in go_scores_b[pid] or sb > go_scores_b[pid][fid]:
                        go_scores_b[pid][fid] = sb

    ec_top: dict[str, dict] = {}
    ec_top_path = pdir / 'ec_top.tsv.gz'
    if ec_top_path.is_file():
        with gzip.open(ec_top_path, 'rt', encoding='utf-8') as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            for r in reader:
                ec = r['function_id'].removeprefix('EC:')
                top_a_str = (r.get('top_a') or '').strip()
                top_b_str = (r.get('top_b') or '').strip()
                ec_top[ec] = {
                    'max_a': float(r['max_a']),
                    'n_top_a': int(r['n_top_a']),
                    'top_a': set(top_a_str.split('|')) if top_a_str else set(),
                    'max_b': float(r['max_b']),
                    'n_top_b': int(r['n_top_b']),
                    'top_b': set(top_b_str.split('|')) if top_b_str else set(),
                }

    pair_json_path = pdir / 'pair.json'
    pair_json = (
        json.loads(pair_json_path.read_text(encoding='utf-8'))
        if pair_json_path.is_file()
        else {}
    )

    return {
        'ec_scores_a': dict(ec_scores_a),
        'ec_scores_b': dict(ec_scores_b),
        'go_scores_a': dict(go_scores_a),
        'go_scores_b': dict(go_scores_b),
        'ec_top': ec_top,
        'pair_json': pair_json,
    }


def compute_ec_indicators(
    ec_scores: dict[str, dict[str, float]],
    ec_top: dict[str, dict],
    side: str,
    protein_id: str,
    ec: str,
) -> dict:
    """Compute `call`, `top1`, and `topgene` for `(protein_id, ec)` on arm `side` (`'a'` or `'b'`).

    - `call`: max score of `(protein, EC:ec)` rows >= 0.5 (missing row scores 0.0)
    - `top1`: `ec` is among `protein_id`'s EC rows of maximum score, with `max > 0` (ties count)
    - `topgene`: `protein_id` is in the top list of `ec` in `ec_top`, with `max > 0`
      (if `n_top > 500` and `protein_id` is not in the capped list, treat as not top and flag
      `capped_overflow=True`).
    """
    ec_clean = ec.removeprefix('EC:')
    p_ecs = ec_scores.get(protein_id, {})
    score = float(p_ecs.get(ec_clean, p_ecs.get(f'EC:{ec_clean}', 0.0)))
    call = score >= 0.5

    norm_p_ecs = {k.removeprefix('EC:'): float(v) for k, v in p_ecs.items()}
    max_p = max(norm_p_ecs.values(), default=0.0)
    top1 = (max_p > 0.0) and (ec_clean in norm_p_ecs) and (norm_p_ecs[ec_clean] == max_p)

    et = ec_top.get(ec_clean) or ec_top.get(f'EC:{ec_clean}')
    capped_overflow = False
    if et is None:
        topgene = False
    else:
        max_ec = float(et[f'max_{side}'])
        n_top = int(et[f'n_top_{side}'])
        top_set = et[f'top_{side}']
        if max_ec <= 0.0:
            topgene = False
        elif protein_id in top_set:
            topgene = True
        else:
            topgene = False
            if n_top > 500:
                capped_overflow = True

    return {
        'score': score,
        'call': call,
        'top1': top1,
        'topgene': topgene,
        'capped_overflow': capped_overflow,
    }


def classify_pair_outcome(ind_a: dict, ind_b: dict) -> tuple[str, str, dict[str, str]]:
    """Classify paired change from `ind_a` to `ind_b`.
    Returns `(outcome, raw_outcome, deltas)` where:
      - `improved`: >= 1 indicator gained, 0 lost
      - `harmed`: >= 1 indicator lost (mixed where both gained and lost >= 1 counts as `harmed`)
      - `unchanged`: 0 gained, 0 lost.
    """
    deltas = {
        'call': classify_indicator_delta(bool(ind_a['call']), bool(ind_b['call'])),
        'top1': classify_indicator_delta(bool(ind_a['top1']), bool(ind_b['top1'])),
        'topgene': classify_indicator_delta(bool(ind_a['topgene']), bool(ind_b['topgene'])),
    }
    n_gained = sum(1 for v in deltas.values() if v == 'gained')
    n_lost = sum(1 for v in deltas.values() if v == 'lost')
    if n_gained >= 1 and n_lost == 0:
        return 'improved', 'improved', deltas
    if n_lost >= 1 and n_gained == 0:
        return 'harmed', 'harmed', deltas
    if n_gained >= 1 and n_lost >= 1:
        return 'harmed', 'mixed', deltas
    return 'unchanged', 'unchanged', deltas


def evaluate_labelled_pair(
    artifacts: dict,
    label_set: str,
    group: str,
    claim_set: str,
    genome: str,
    protein_id: str,
    ec: str,
) -> dict:
    ec_clean = ec.removeprefix('EC:')
    ind_a = compute_ec_indicators(
        artifacts['ec_scores_a'],
        artifacts['ec_top'],
        'a',
        protein_id,
        ec_clean,
    )
    ind_b = compute_ec_indicators(
        artifacts['ec_scores_b'],
        artifacts['ec_top'],
        'b',
        protein_id,
        ec_clean,
    )
    outcome, raw_outcome, deltas = classify_pair_outcome(ind_a, ind_b)
    return {
        'label_set': label_set,
        'group': group,
        'claim_set': claim_set,
        'genome': genome,
        'protein_id': protein_id,
        'ec': ec_clean,
        'score_a': ind_a['score'],
        'score_b': ind_b['score'],
        'call_a': ind_a['call'],
        'call_b': ind_b['call'],
        'call_delta': deltas['call'],
        'top1_a': ind_a['top1'],
        'top1_b': ind_b['top1'],
        'top1_delta': deltas['top1'],
        'topgene_a': ind_a['topgene'],
        'topgene_b': ind_b['topgene'],
        'topgene_delta': deltas['topgene'],
        'capped_overflow_a': ind_a['capped_overflow'],
        'capped_overflow_b': ind_b['capped_overflow'],
        'raw_outcome': raw_outcome,
        'outcome': outcome,
    }


def count_unconfirmed_ec_calls(
    ec_scores_a: dict[str, dict[str, float]],
    ec_scores_b: dict[str, dict[str, float]],
    pooled_genome_labels: dict[str, set[str]],
) -> list[dict]:
    """Return unconfirmed EC calls created on labelled proteins (`score_a < 0.5 <= score_b`,
    where `protein_id` has an EC label in that genome and `ec` is not among `protein_id`'s pooled labels).
    """
    created: list[dict] = []
    for pid, true_ecs in sorted(pooled_genome_labels.items()):
        true_clean = {e.removeprefix('EC:') for e in true_ecs}
        map_a = ec_scores_a.get(pid, {})
        map_b = ec_scores_b.get(pid, {})
        for ec_raw, sb_val in sorted(map_b.items()):
            ec_clean = ec_raw.removeprefix('EC:')
            if ec_clean in true_clean:
                continue
            sb = float(sb_val)
            sa = float(map_a.get(ec_raw, map_a.get(ec_clean, 0.0)))
            if sa < 0.5 <= sb:
                created.append({
                    'protein_id': pid,
                    'ec': ec_clean,
                    'score_a': sa,
                    'score_b': sb,
                })
    return created


def evaluate_cohort_go_for_genome(
    go_scores_a: dict[str, dict[str, float]],
    go_scores_b: dict[str, dict[str, float]],
    genome_go_labels: list[tuple[str, str]],
    genome: str,
    claim_set: str,
) -> list[dict]:
    """Evaluate experimental GO labels `(protein_id, go_id)` on `genome` for `claim_set`."""
    rows: list[dict] = []
    for pid, go_id in genome_go_labels:
        map_a = go_scores_a.get(pid, {})
        map_b = go_scores_b.get(pid, {})
        sa = float(map_a.get(go_id, 0.0))
        sb = float(map_b.get(go_id, 0.0))
        call_a = sa >= 0.5
        call_b = sb >= 0.5
        call_delta = classify_indicator_delta(call_a, call_b)
        max_a = max((float(v) for v in map_a.values()), default=0.0)
        max_b = max((float(v) for v in map_b.values()), default=0.0)
        top1_a = (max_a > 0.0) and (go_id in map_a) and (sa == max_a)
        top1_b = (max_b > 0.0) and (go_id in map_b) and (sb == max_b)
        top1_delta = classify_indicator_delta(top1_a, top1_b)
        rows.append({
            'claim_set': claim_set,
            'genome': genome,
            'protein_id': pid,
            'go_id': go_id,
            'score_a': sa,
            'score_b': sb,
            'call_a': call_a,
            'call_b': call_b,
            'call_delta': call_delta,
            'top1_a': top1_a,
            'top1_b': top1_b,
            'top1_delta': top1_delta,
        })
    return rows


def summarize_outcome_slice(slice_type: str, slice_name: str, rows: list[dict]) -> dict:
    imp = sum(1 for r in rows if r['outcome'] == 'improved')
    har = sum(1 for r in rows if r['outcome'] == 'harmed')
    mix = sum(1 for r in rows if r['raw_outcome'] == 'mixed')
    unc = sum(1 for r in rows if r['outcome'] == 'unchanged')
    disc = imp + har
    return {
        'slice_type': slice_type,
        'slice_name': slice_name,
        'n_pairs': len(rows),
        'improved': imp,
        'harmed': har,
        'mixed': mix,
        'unchanged': unc,
        'discordant': disc,
        'p_improve': sign_test_one_sided_p(imp, disc),
        'p_harm': sign_test_one_sided_p(har, disc),
        'call_a': sum(1 for r in rows if r['call_a']),
        'call_b': sum(1 for r in rows if r['call_b']),
        'call_gained': sum(1 for r in rows if r['call_delta'] == 'gained'),
        'call_lost': sum(1 for r in rows if r['call_delta'] == 'lost'),
        'top1_a': sum(1 for r in rows if r['top1_a']),
        'top1_b': sum(1 for r in rows if r['top1_b']),
        'top1_gained': sum(1 for r in rows if r['top1_delta'] == 'gained'),
        'top1_lost': sum(1 for r in rows if r['top1_delta'] == 'lost'),
        'topgene_a': sum(1 for r in rows if r['topgene_a']),
        'topgene_b': sum(1 for r in rows if r['topgene_b']),
        'topgene_gained': sum(1 for r in rows if r['topgene_delta'] == 'gained'),
        'topgene_lost': sum(1 for r in rows if r['topgene_delta'] == 'lost'),
        'topgene_capped_cases': sum(
            1 for r in rows if r.get('capped_overflow_a') or r.get('capped_overflow_b')
        ),
    }


def _discover_price_cells(cells_dir: Path | None) -> tuple[list[dict], list[dict]]:
    """Return `(pair_entries, failures)` from `--cells DIR`."""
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
        raw_pred = cell.get('predictor') or rec.get('claim_set') or 'clean'
        base_cs = PREDICTOR_TO_CLAIM_SET.get(raw_pred, str(raw_pred).lower())
        arms = rec.get('arms', {})

        pair_specs = [('off', 'on', 'pair-off-on', base_cs)]
        if source == 'contract' or (folder / 'pair-learned_off-learned_on').is_dir() or 'learned_off' in arms:
            pair_specs.append(('learned_off', 'learned_on', 'pair-learned_off-learned_on', 'diamond_learned'))

        for arm_a, arm_b, pair_sub, cs_name in pair_specs:
            pair_dir = folder / pair_sub
            ra = arms.get(arm_a, {})
            rb = arms.get(arm_b, {})
            rc_a = ra.get('returncode')
            rc_b = rb.get('returncode')
            univ_a = ra.get('candidate_universe_preserved', True)
            univ_b = rb.get('candidate_universe_preserved', True)
            has_pair = (pair_dir / 'pair.json').is_file()
            failed_reasons: list[str] = []
            if rec.get('status') not in (None, 'complete'):
                failed_reasons.append(f'receipt_status={rec.get("status")}')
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
                    'claim_set': cs_name,
                    'genome': genome,
                    'cell': folder.name,
                    'reasons': failed_reasons,
                })

            rel_ident = ra.get('release_identical')
            if rel_ident is None and isinstance(rec.get('release_identical'), dict):
                rel_ident = rec['release_identical'].get(arm_a)

            wall_a = ra.get('wall_seconds') if ra.get('wall_seconds') is not None else ra.get('seconds')
            wall_b = rb.get('wall_seconds') if rb.get('wall_seconds') is not None else rb.get('seconds')
            rss_a = ra.get('max_rss_kb')
            rss_b = rb.get('max_rss_kb')

            if has_pair:
                entries.append({
                    'group': 'price',
                    'claim_set': cs_name,
                    'genome': genome,
                    'cell': folder.name,
                    'pair_dir': pair_dir,
                    'release_identical': rel_ident,
                    'wall_a': float(wall_a) if wall_a is not None else None,
                    'wall_b': float(wall_b) if wall_b is not None else None,
                    'rss_a': int(rss_a) if rss_a is not None else None,
                    'rss_b': int(rss_b) if rss_b is not None else None,
                    'failed': bool(failed_reasons),
                })

    return entries, failures


def _discover_cohort_cells(cohort_dir: Path | None) -> tuple[list[dict], list[dict]]:
    """Return `(pair_entries, failures)` from `--cohort DIR`."""
    if cohort_dir is None or not Path(cohort_dir).is_dir():
        return [], []
    cdir = Path(cohort_dir)
    entries: list[dict] = []
    failures: list[dict] = []

    cmp_paths = sorted(cdir.glob('*/cohort_compare.json'))
    if not cmp_paths and (cdir / 'cohort_compare.json').is_file():
        cmp_paths = [cdir / 'cohort_compare.json']

    for cp in cmp_paths:
        cs_folder = cp.parent
        raw_name = cs_folder.name
        if raw_name in ('homology', 'cohort_homology'):
            cs_name = 'cohort_homology'
        elif raw_name in ('diamond', 'cohort_diamond'):
            cs_name = 'cohort_diamond'
        elif raw_name.startswith('cohort_'):
            cs_name = raw_name
        else:
            cs_name = f'cohort_{raw_name}'

        cmp_data = json.loads(cp.read_text(encoding='utf-8'))
        res_block = cmp_data.get('resources', {})
        wall_a = (res_block.get('off') or {}).get('wall_seconds')
        wall_b = (res_block.get('on') or {}).get('wall_seconds')
        rss_a = (res_block.get('off') or {}).get('max_rss_kb')
        rss_b = (res_block.get('on') or {}).get('max_rss_kb')

        first_genome = True
        for genome, g_rec in sorted((cmp_data.get('genomes') or {}).items()):
            pair_dir = cs_folder / genome / 'pair-off-on'
            has_pair = (pair_dir / 'pair.json').is_file()
            rel_ident = g_rec.get('rel_off_identical')
            if not has_pair:
                failures.append({
                    'group': 'cohort',
                    'claim_set': cs_name,
                    'genome': genome,
                    'cell': f'{cs_name}/{genome}',
                    'reasons': ['missing_pair-off-on'],
                })
                continue
            entries.append({
                'group': 'cohort',
                'claim_set': cs_name,
                'genome': genome,
                'cell': f'{cs_name}/{genome}',
                'pair_dir': pair_dir,
                'release_identical': rel_ident,
                'wall_a': float(wall_a) if (first_genome and wall_a is not None) else None,
                'wall_b': float(wall_b) if (first_genome and wall_b is not None) else None,
                'rss_a': int(rss_a) if (first_genome and rss_a is not None) else None,
                'rss_b': int(rss_b) if (first_genome and rss_b is not None) else None,
                'failed': False,
            })
            first_genome = False

    return entries, failures


def _ordered_claim_sets(present: set[str]) -> list[str]:
    ordered = [cs for cs in CLAIM_SET_ORDER if cs in present]
    ordered.extend(sorted(present - set(ordered)))
    return ordered


def _write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with path.open('w', encoding='utf-8', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        for r in rows:
            out_r = {}
            for c in columns:
                v = r.get(c, '')
                if isinstance(v, bool):
                    out_r[c] = 'true' if v else 'false'
                elif v is None:
                    out_r[c] = ''
                else:
                    out_r[c] = v
            writer.writerow(out_r)


def render_tables_md(summary: dict) -> str:
    lines: list[str] = []
    lines.append('# Gap-Prior EC-Namespace Fix Regression Tables (`off` vs `on`)')
    lines.append('')

    # 1. Overall, per group, per label set, per claim set
    lines.append('## 1. Labelled EC Pair Outcomes (Overall, Group, Label Set, Claim Set)')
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

    # 5. Per-genome and claim-set new and lost calls & GO side effects
    lines.append('## 5. Per-Cell Calls and GO Side Effects')
    lines.append('')
    lines.append(
        '| Claim set | Genome | Unconfirmed EC calls | EC calls off | EC calls on | EC gained | EC lost | GO calls off | GO calls on | GO gained | GO lost | Changed EC rows | Changed GO rows |'
    )
    lines.append('|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for cr in summary['calls_by_genome_claim_set']:
        lines.append(
            f"| `{cr['claim_set']}` | `{cr['genome']}` | {cr['unconfirmed_ec_calls_created']} | "
            f"{cr['ec_calls_a']} | {cr['ec_calls_b']} | {cr['ec_gained_calls']} | {cr['ec_lost_calls']} | "
            f"{cr['go_calls_a']} | {cr['go_calls_b']} | {cr['go_gained_calls']} | {cr['go_lost_calls']} | "
            f"{cr['ec_changed_rows']} | {cr['go_changed_rows']} |"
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
    if summary['cohort_go_changed_pairs']:
        lines.append('### Changed Cohort Experimental GO Pairs')
        lines.append('')
        lines.append('| Claim set | Genome | Protein | GO term | Score off | Score on | Call delta | Top-1 delta |')
        lines.append('|---|---|---|---|---:|---:|---|---|')
        for cg in summary['cohort_go_changed_pairs']:
            lines.append(
                f"| `{cg['claim_set']}` | `{cg['genome']}` | `{cg['protein_id']}` | `{cg['go_id']}` | "
                f"{cg['score_a']:.6g} | {cg['score_b']:.6g} | `{cg['call_delta']}` | `{cg['top1_delta']}` |"
            )
        lines.append('')

    # 7. Runtime, memory, failures, and M1 release identity
    lines.append('## 7. Runtime, Memory, Failures, and M1 Release Identity')
    lines.append('')
    lines.append(
        '| Claim set | Cells | M1 checked | M1 identical | M1 mismatched | Failures | Total wall off (s) | Total wall on (s) | Median delta wall (s) | Max delta wall (s) | Median delta RSS (KB) | Max delta RSS (KB) |'
    )
    lines.append('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for rm in summary['runtime_and_m1_by_claim_set']:
        med_w = f"{rm['median_delta_wall_seconds']:.2f}" if rm['median_delta_wall_seconds'] is not None else '-'
        max_w = f"{rm['max_delta_wall_seconds']:.2f}" if rm['max_delta_wall_seconds'] is not None else '-'
        med_r = str(rm['median_delta_max_rss_kb']) if rm['median_delta_max_rss_kb'] is not None else '-'
        max_r = str(rm['max_delta_max_rss_kb']) if rm['max_delta_max_rss_kb'] is not None else '-'
        lines.append(
            f"| `{rm['claim_set']}` | {rm['cells']} | {rm['m1_checked']} | {rm['m1_identical']} | "
            f"{rm['m1_mismatched']} | {rm['failures']} | {rm['total_wall_seconds_off']:.1f} | "
            f"{rm['total_wall_seconds_on']:.1f} | {med_w} | {max_w} | {med_r} | {max_r} |"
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
) -> dict:
    """Run full gapfix-regression evaluation and write TSV tables, `tables.md`, and `summary.json`."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    ec_labels = load_labels(
        Path(price148_manifest) if price148_manifest else None,
        Path(price_swissprot) if price_swissprot else None,
        Path(cohort_labels) if cohort_labels else None,
    )
    go_labels = load_cohort_go_labels(cohort_labels)

    # Pooled EC labels per genome for "labelled protein" (protein with any experimental EC label of any label set)
    pooled_ec_by_genome: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    ec_labels_by_genome: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for label_set, genome, pid, ec in ec_labels:
        pooled_ec_by_genome[genome][pid].add(ec)
        ec_labels_by_genome[genome].append((label_set, pid, ec))

    go_labels_by_genome: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for genome, pid, go_id in go_labels:
        go_labels_by_genome[genome].append((pid, go_id))

    price_entries, price_failures = _discover_price_cells(Path(cells_dir) if cells_dir else None)
    cohort_entries, cohort_failures = _discover_cohort_cells(Path(cohort_dir) if cohort_dir else None)
    all_entries = price_entries + cohort_entries
    all_failures = price_failures + cohort_failures

    outcome_rows: list[dict] = []
    unconfirmed_rows: list[dict] = []
    calls_by_cell: list[dict] = []
    cohort_go_rows: list[dict] = []

    present_claim_sets = {e['claim_set'] for e in all_entries} | {f['claim_set'] for f in all_failures}
    ordered_cs = _ordered_claim_sets(present_claim_sets)

    # Sort entries in canonical claim_set, genome order
    cs_rank = {cs: i for i, cs in enumerate(ordered_cs)}
    all_entries.sort(key=lambda e: (cs_rank.get(e['claim_set'], 999), e['genome'], e['cell']))

    for entry in all_entries:
        cs = entry['claim_set']
        genome = entry['genome']
        group = entry['group']
        artifacts = load_pair_artifacts(entry['pair_dir'])
        pj = artifacts['pair_json']

        # 1. Evaluate labelled EC pairs on this genome
        for label_set, pid, ec in ec_labels_by_genome.get(genome, []):
            row = evaluate_labelled_pair(artifacts, label_set, group, cs, genome, pid, ec)
            outcome_rows.append(row)

        # 2. Unconfirmed EC calls on labelled proteins (pooled per genome)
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

    # Slices: overall, per claim set, per group, per label set, per genome
    slices: list[dict] = []
    overall_slice = summarize_outcome_slice('overall', 'all', outcome_rows)
    slices.append(overall_slice)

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
    for ls in ('price148', 'price_swissprot', 'cohort_swissprot'):
        sub = [r for r in outcome_rows if r['label_set'] == ls]
        if sub:
            s = summarize_outcome_slice('label_set', ls, sub)
            slices.append(s)
            by_label_set[ls] = s

    by_genome: dict[str, dict] = {}
    for g in sorted({r['genome'] for r in outcome_rows} | {e['genome'] for e in all_entries}):
        sub = [r for r in outcome_rows if r['genome'] == g]
        s = summarize_outcome_slice('genome', g, sub)
        slices.append(s)
        by_genome[g] = s

    # Harmed pairs and pairs losing call or top-1
    harmed_pairs = [r for r in outcome_rows if r['outcome'] == 'harmed']
    lost_call_or_top1_pairs = [
        r for r in outcome_rows if r['call_delta'] == 'lost' or r['top1_delta'] == 'lost'
    ]

    # Per-claim-set call and unconfirmed call totals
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

    # Cohort GO summary & changed pairs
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

    # Runtime, memory, failures, and M1 release identity per claim set
    runtime_and_m1: list[dict] = []
    for cs in ordered_cs:
        e_sub = [e for e in all_entries if e['claim_set'] == cs]
        f_sub = [f for f in all_failures if f['claim_set'] == cs]
        wall_diffs = [
            float(e['wall_b']) - float(e['wall_a'])
            for e in e_sub
            if e['wall_a'] is not None and e['wall_b'] is not None
        ]
        rss_diffs = [
            int(e['rss_b']) - int(e['rss_a'])
            for e in e_sub
            if e['rss_a'] is not None and e['rss_b'] is not None
        ]
        total_wall_off = sum(float(e['wall_a']) for e in e_sub if e['wall_a'] is not None)
        total_wall_on = sum(float(e['wall_b']) for e in e_sub if e['wall_b'] is not None)

        m1_checked = sum(1 for e in e_sub if e['release_identical'] is not None)
        m1_identical = sum(1 for e in e_sub if e['release_identical'] is True)
        m1_mismatched = sum(1 for e in e_sub if e['release_identical'] is False)
        m1_unchecked = sum(1 for e in e_sub if e['release_identical'] is None)

        runtime_and_m1.append({
            'claim_set': cs,
            'cells': len(e_sub),
            'm1_checked': m1_checked,
            'm1_identical': m1_identical,
            'm1_mismatched': m1_mismatched,
            'm1_unchecked': m1_unchecked,
            'failures': len(f_sub),
            'total_wall_seconds_off': round(total_wall_off, 2),
            'total_wall_seconds_on': round(total_wall_on, 2),
            'median_delta_wall_seconds': round(float(statistics.median(wall_diffs)), 4) if wall_diffs else None,
            'max_delta_wall_seconds': round(float(max(wall_diffs)), 4) if wall_diffs else None,
            'median_delta_max_rss_kb': int(round(float(statistics.median(rss_diffs)))) if rss_diffs else None,
            'max_delta_max_rss_kb': int(max(rss_diffs)) if rss_diffs else None,
        })

    summary = {
        'schema': SCHEMA,
        'overall': overall_slice,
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
        'runtime_and_m1_by_claim_set': runtime_and_m1,
        'failures': all_failures,
        'm1_all_identical': (
            all(r['m1_mismatched'] == 0 for r in runtime_and_m1)
            and sum(r['m1_checked'] for r in runtime_and_m1) > 0
        ),
    }

    # Write TSV tables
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
    _write_tsv(
        out / 'runtime_and_m1.tsv',
        [
            'claim_set', 'cells', 'm1_checked', 'm1_identical', 'm1_mismatched', 'm1_unchecked',
            'failures', 'total_wall_seconds_off', 'total_wall_seconds_on',
            'median_delta_wall_seconds', 'max_delta_wall_seconds',
            'median_delta_max_rss_kb', 'max_delta_max_rss_kb',
        ],
        runtime_and_m1,
    )

    tables_md = render_tables_md(summary)
    (out / 'tables.md').write_text(tables_md, encoding='utf-8')
    (out / 'summary.json').write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    return summary


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cells', type=Path, default=None, help='Directory of Price cell folders')
    p.add_argument('--cohort', type=Path, default=None, help='Directory of cohort claim-set folders')
    p.add_argument('--price148-manifest', type=Path, default=None, help='Price-149 manifest TSV')
    p.add_argument('--price-swissprot', type=Path, default=None, help='Price-22 Swiss-Prot experimental EC TSV')
    p.add_argument('--cohort-labels', type=Path, default=None, help='Cohort labels.tsv (experimental EC and GO)')
    p.add_argument('--out', type=Path, required=True, help='Evaluation output directory (or protein-ids JSON file)')
    p.add_argument('--write-protein-ids', action='store_true', help='Write pooled {genome: [protein_ids]} JSON to --out and exit')
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    if args.write_protein_ids:
        pids_map = build_pooled_protein_ids(
            args.price148_manifest,
            args.price_swissprot,
            args.cohort_labels,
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
    )
    print(
        json.dumps(
            {
                'overall': {
                    k: summary['overall'][k]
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
