#!/usr/bin/env python3
"""Streamed paired comparison of two GSPA integrated TSV outputs."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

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

REQUIRED_COLUMNS = ('protein_id', 'type', 'function_id', 'go_aspect', 'posterior_prob')
PAIR_TSV_HEADER = 'protein_id\ttype\tfunction_id\tgo_aspect\tscore_a\tscore_b\n'
EC_TOP_HEADER = 'function_id\tmax_a\tn_top_a\ttop_a\tmax_b\tn_top_b\ttop_b\n'
EC_TOP_CAP = 500
TIMING_KEYS = frozenset({'elapsed_seconds', 'elapsed_ms', 'started', 'finished', 'seconds'})
PLACEHOLDER = '<OUT_DIR>'


def sha256_file(path: Path | str) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def files_identical(path_a: Path | str, path_b: Path | str) -> bool:
    """Return True iff `path_a` and `path_b` have identical bytes via SHA-256."""
    return sha256_file(path_a) == sha256_file(path_b)


def _is_timing_key(key: str) -> bool:
    return key in TIMING_KEYS or key.endswith('_seconds')


def _load_stages_doc(stages_or_path) -> tuple[object, str | None]:
    if isinstance(stages_or_path, Path):
        return json.loads(stages_or_path.read_text(encoding='utf-8')), str(stages_or_path.parent)
    if isinstance(stages_or_path, str):
        s = stages_or_path.lstrip()
        if s.startswith(('{', '[')):
            return json.loads(stages_or_path), None
        p = Path(stages_or_path)
        return json.loads(p.read_text(encoding='utf-8')), str(p.parent)
    return stages_or_path, None


def _replace_prefixes(val: str, prefixes: list[str]) -> str:
    out = val
    for p in prefixes:
        if p:
            out = out.replace(p, PLACEHOLDER)
    return out


def _normalize_ledger(obj, prefixes: list[str]):
    if isinstance(obj, dict):
        return {
            _replace_prefixes(str(k), prefixes): _normalize_ledger(v, prefixes)
            for k, v in obj.items()
            if not _is_timing_key(str(k))
        }
    if isinstance(obj, list):
        return [_normalize_ledger(x, prefixes) for x in obj]
    if isinstance(obj, str):
        return _replace_prefixes(obj, prefixes)
    return obj


def _prefix_list(prefix_arg, inferred: str | None) -> list[str]:
    raw: list[str] = []
    if prefix_arg is not None:
        if isinstance(prefix_arg, (list, tuple, set)):
            raw.extend(str(x).rstrip('/') for x in prefix_arg if x)
        else:
            s = str(prefix_arg).rstrip('/')
            if s:
                raw.append(s)
    elif inferred:
        s = inferred.rstrip('/')
        if s:
            raw.append(s)
    # Sort longest first so a more specific prefix is replaced before its parent
    return sorted(set(raw), key=len, reverse=True)


def ledger_equal(
    stages_a,
    stages_b,
    prefix_a: str | Path | list[str] | tuple[str, ...] | None = None,
    prefix_b: str | Path | list[str] | tuple[str, ...] | None = None,
) -> bool:
    """Compare two `*.stages.json` documents after recursively removing timing keys
    (`elapsed_seconds`, `elapsed_ms`, `started`, `finished`, `seconds`, `*_seconds`)
    and replacing each run's output directory prefix with a placeholder.
    """
    doc_a, inf_a = _load_stages_doc(stages_a)
    doc_b, inf_b = _load_stages_doc(stages_b)
    norm_a = _normalize_ledger(doc_a, _prefix_list(prefix_a, inf_a))
    norm_b = _normalize_ledger(doc_b, _prefix_list(prefix_b, inf_b))
    return norm_a == norm_b


def compare_pair(
    path_a: Path | str,
    path_b: Path | str,
    out_dir: Path | str,
    protein_ids: set[str] | None = None,
) -> dict:
    """Stream two integrated TSV files in lockstep, verify row-by-row identity, and write
    `changed.tsv.gz`, `labelled.tsv.gz`, `ec_top.tsv.gz`, and `pair.json` into `out_dir`.
    """
    pa = Path(path_a)
    pb = Path(path_b)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    labelled_set: set[str] = set(protein_ids) if protein_ids else set()

    sha_a = hashlib.sha256()
    sha_b = hashlib.sha256()

    rows = 0
    changed_rows = 0
    labelled_rows = 0
    rows_by_type: Counter[str] = Counter()
    changed_rows_by_type: Counter[str] = Counter()
    score_up_by_type: Counter[str] = Counter()
    score_down_by_type: Counter[str] = Counter()
    changed_proteins: set[str] = set()

    # For calls at >= 0.5 on unique (protein, type, function) with max over duplicates:
    # max(duplicates) >= 0.5 iff at least one duplicate row has score >= 0.5.
    called_a: dict[str, set[tuple[str, str]]] = defaultdict(set)
    called_b: dict[str, set[tuple[str, str]]] = defaultdict(set)

    # Per-EC top score tracking: function_id -> [max_float, max_str, set_of_pids]
    ec_top_a: dict[str, list] = {}
    ec_top_b: dict[str, list] = {}

    changed_gz_path = out / 'changed.tsv.gz'
    labelled_gz_path = out / 'labelled.tsv.gz'
    ec_top_gz_path = out / 'ec_top.tsv.gz'
    pair_json_path = out / 'pair.json'

    with (
        pa.open('rb') as fa,
        pb.open('rb') as fb,
        gzip.open(changed_gz_path, 'wt', encoding='utf-8', newline='', compresslevel=3) as f_chg,
        gzip.open(labelled_gz_path, 'wt', encoding='utf-8', newline='', compresslevel=3) as f_lab,
    ):
        f_chg.write(PAIR_TSV_HEADER)
        f_lab.write(PAIR_TSV_HEADER)

        raw_ha = fa.readline()
        raw_hb = fb.readline()
        if not raw_ha or not raw_hb:
            raise ValueError('Empty integrated TSV file (missing header)')
        sha_a.update(raw_ha)
        sha_b.update(raw_hb)

        ha = raw_ha.decode('utf-8').rstrip('\r\n').split('\t')
        hb = raw_hb.decode('utf-8').rstrip('\r\n').split('\t')
        if ha != hb:
            raise ValueError(f'Header mismatch between {pa} and {pb}: {ha} != {hb}')
        missing_cols = [c for c in REQUIRED_COLUMNS if c not in ha]
        if missing_cols:
            raise ValueError(f'Missing required columns in {pa}: {missing_cols}')

        i_pid = ha.index('protein_id')
        i_type = ha.index('type')
        i_fid = ha.index('function_id')
        i_aspect = ha.index('go_aspect')
        i_prob = ha.index('posterior_prob')
        min_fields = max(i_pid, i_type, i_fid, i_aspect, i_prob) + 1

        for line_no, (raw_a, raw_b) in enumerate(itertools.zip_longest(fa, fb), start=2):
            if raw_a is None or raw_b is None:
                raise ValueError(f'Row count mismatch between {pa} and {pb} at line {line_no}')
            sha_a.update(raw_a)
            sha_b.update(raw_b)

            la = raw_a.decode('utf-8').rstrip('\r\n')
            lb = raw_b.decode('utf-8').rstrip('\r\n')
            if not la and not lb:
                continue
            if not la or not lb:
                raise ValueError(f'Row mismatch (empty vs non-empty) at line {line_no}')

            fa_fields = la.split('\t')
            fb_fields = lb.split('\t')
            if len(fa_fields) < min_fields or len(fb_fields) < min_fields:
                raise ValueError(f'Truncated row at line {line_no}')

            pid_a, type_a, fid_a, asp_a = (
                fa_fields[i_pid],
                fa_fields[i_type],
                fa_fields[i_fid],
                fa_fields[i_aspect],
            )
            pid_b, type_b, fid_b, asp_b = (
                fb_fields[i_pid],
                fb_fields[i_type],
                fb_fields[i_fid],
                fb_fields[i_aspect],
            )
            if (pid_a, type_a, fid_a, asp_a) != (pid_b, type_b, fid_b, asp_b):
                raise ValueError(
                    f'Row identity mismatch at line {line_no}: '
                    f'{(pid_a, type_a, fid_a, asp_a)!r} != {(pid_b, type_b, fid_b, asp_b)!r}'
                )

            pid = sys.intern(pid_a)
            ftype = sys.intern(type_a)
            fid = sys.intern(fid_a)
            sa_str = fa_fields[i_prob]
            sb_str = fb_fields[i_prob]
            sa = float(sa_str)
            sb = float(sb_str)

            rows += 1
            rows_by_type[ftype] += 1

            out_line = None
            if sa_str != sb_str:
                out_line = f'{pid}\t{ftype}\t{fid}\t{asp_a}\t{sa_str}\t{sb_str}\n'
                f_chg.write(out_line)
                changed_rows += 1
                changed_rows_by_type[ftype] += 1
                changed_proteins.add(pid)
                if sb > sa:
                    score_up_by_type[ftype] += 1
                elif sb < sa:
                    score_down_by_type[ftype] += 1

            if pid in labelled_set:
                if out_line is None:
                    out_line = f'{pid}\t{ftype}\t{fid}\t{asp_a}\t{sa_str}\t{sb_str}\n'
                f_lab.write(out_line)
                labelled_rows += 1

            if sa >= 0.5:
                called_a[ftype].add((pid, fid))
            if sb >= 0.5:
                called_b[ftype].add((pid, fid))

            if ftype == 'EC':
                # [max, max_str, protein ids at the max (kept only while max > 0), count of distinct ids at the max]
                # Ties at score 0 can cover every protein of a dense matrix; they are never "top" (max > 0 rule),
                # so only their count is kept (memory O(ECs) instead of O(rows)).
                for top, s_val, s_str in ((ec_top_a, sa, sa_str), (ec_top_b, sb, sb_str)):
                    rec = top.get(fid)
                    if rec is None or s_val > rec[0]:
                        top[fid] = [s_val, s_str, {pid} if s_val > 0 else set(), 1]
                    elif s_val == rec[0]:
                        if s_val > 0:
                            if pid not in rec[2]:
                                rec[2].add(pid)
                                rec[3] = len(rec[2])
                        else:
                            rec[3] += 1  # may count duplicate rows of one protein; only used when max == 0

    with gzip.open(ec_top_gz_path, 'wt', encoding='utf-8', newline='', compresslevel=3) as f_ec:
        f_ec.write(EC_TOP_HEADER)
        for fid in sorted(ec_top_a.keys()):
            _sa_val, sa_max_str, pids_a, n_top_a = ec_top_a[fid]
            _sb_val, sb_max_str, pids_b, n_top_b = ec_top_b[fid]
            sorted_a = sorted(pids_a)
            sorted_b = sorted(pids_b)
            top_a_str = '|'.join(sorted_a[:EC_TOP_CAP])
            top_b_str = '|'.join(sorted_b[:EC_TOP_CAP])
            f_ec.write(f'{fid}\t{sa_max_str}\t{n_top_a}\t{top_a_str}\t{sb_max_str}\t{n_top_b}\t{top_b_str}\n')

    all_types = sorted({'EC', 'GO'} | set(rows_by_type.keys()))
    digest_a = sha_a.hexdigest()
    digest_b = sha_b.hexdigest()

    summary = {
        'schema': 'gspa.gapfix-regression-pair/1',
        'path_a': str(pa),
        'path_b': str(pb),
        'sha256_a': digest_a,
        'sha256_b': digest_b,
        'identical': digest_a == digest_b,
        'rows': rows,
        'rows_by_type': {t: int(rows_by_type.get(t, 0)) for t in all_types},
        'changed_rows': changed_rows,
        'changed_rows_by_type': {t: int(changed_rows_by_type.get(t, 0)) for t in all_types},
        'changed_proteins': len(changed_proteins),
        'calls_a_by_type': {t: len(called_a.get(t, set())) for t in all_types},
        'calls_b_by_type': {t: len(called_b.get(t, set())) for t in all_types},
        'gained_calls_by_type': {
            t: len(called_b.get(t, set()) - called_a.get(t, set()))
            for t in all_types
        },
        'lost_calls_by_type': {
            t: len(called_a.get(t, set()) - called_b.get(t, set()))
            for t in all_types
        },
        'score_up_by_type': {t: int(score_up_by_type.get(t, 0)) for t in all_types},
        'score_down_by_type': {t: int(score_down_by_type.get(t, 0)) for t in all_types},
        'labelled_rows': labelled_rows,
        'ec_functions': len(ec_top_a),
    }

    pair_json_path.write_text(json.dumps(summary, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    return summary


def load_protein_ids_file(path: Path | str | None, genome: str | None = None) -> set[str]:
    """Load protein IDs from a line-per-id file or a `{genome: [protein_ids]}` JSON file."""
    if path is None:
        return set()
    p = Path(path)
    if not p.is_file():
        return set()
    text = p.read_text(encoding='utf-8').strip()
    if not text:
        return set()
    if text.startswith('{'):
        data = json.loads(text)
        if genome is not None:
            return {str(x).strip() for x in data.get(genome, []) if str(x).strip()}
        out: set[str] = set()
        for vals in data.values():
            if isinstance(vals, list):
                out.update(str(x).strip() for x in vals if str(x).strip())
        return out
    return {
        line.split('\t')[0].strip()
        for line in text.splitlines()
        if line.strip() and not line.strip().startswith('#')
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='subcommand', required=True)
    p_pair = sub.add_parser('pair', help='Compare two integrated TSV files')
    p_pair.add_argument('--a', type=Path, required=True, help='First integrated TSV (arm a / off)')
    p_pair.add_argument('--b', type=Path, required=True, help='Second integrated TSV (arm b / on)')
    p_pair.add_argument('--out', type=Path, required=True, help='Output directory for pair artifacts')
    p_pair.add_argument('--protein-ids', type=Path, default=None, help='File with one protein_id per line (or JSON)')
    args = parser.parse_args(argv)

    pids = load_protein_ids_file(args.protein_ids)
    summary = compare_pair(args.a, args.b, args.out, pids)
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == '__main__':
    sys.exit(main())
