#!/usr/bin/env python3
"""Compare operon-regression Price cell receipts (`arms.off.output_sha256` and
`arms.rel.output_sha256`) against go-boost Price cell receipts (`arms.on.output_sha256`).

Reads hashes only from `*/receipt.json` in both cell trees, writes `identity.tsv`
and `identity.json` to `--out`, and exits 0 iff every compared cell has `off_equal`
and `rel_equal`.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from gapfix_regression.evaluate import PREDICTOR_TO_CLAIM_SET  # noqa: E402

SCHEMA = 'gspa.operon-regression-goboost-identity/1'
DEFAULT_GOBOOST_CELLS = Path('/scratch/project/k10018/gspa-v3/out/gapfix-go-boost-v1/main/cells')

IDENTITY_TSV_COLUMNS = [
    'cell',
    'claim_set',
    'off_equal',
    'rel_equal',
    'off_sha256',
    'rel_sha256',
    'goboost_on_sha256',
]


def _cell_sort_key(name: str) -> tuple[str, int, str]:
    if '-' in name:
        prefix, _, rest = name.rpartition('-')
        if rest.isdigit():
            return (prefix, int(rest), name)
    return (name, -1, name)


def _discover_receipts(cells_dir: Path | str) -> dict[str, Path]:
    root = Path(cells_dir)
    if not root.is_dir():
        return {}
    out: dict[str, Path] = {}
    for child in root.iterdir():
        if not child.is_dir():
            continue
        if child.name.startswith('.') or '.failed-' in child.name:
            continue
        rec_path = child / 'receipt.json'
        if rec_path.is_file():
            out[child.name] = rec_path
    return out


def _extract_claim_set(operon_rec: dict, goboost_rec: dict) -> str:
    for rec in (operon_rec, goboost_rec):
        if not isinstance(rec, dict):
            continue
        cell = rec.get('cell') if isinstance(rec.get('cell'), dict) else {}
        raw = (
            cell.get('claim_set')
            or rec.get('claim_set')
            or cell.get('predictor')
            or rec.get('predictor')
        )
        if raw:
            raw_s = str(raw).strip()
            return PREDICTOR_TO_CLAIM_SET.get(raw_s, raw_s)
    return ''


def _arm_output_sha256(rec: dict, arm: str) -> str | None:
    if not isinstance(rec, dict):
        return None
    arms = rec.get('arms')
    if not isinstance(arms, dict):
        return None
    arm_rec = arms.get(arm)
    if not isinstance(arm_rec, dict):
        return None
    sha = arm_rec.get('output_sha256')
    return str(sha) if sha else None


def compare_goboost_identity(
    cells_dir: Path | str,
    goboost_cells_dir: Path | str = DEFAULT_GOBOOST_CELLS,
    out_dir: Path | str | None = None,
) -> dict:
    operon_map = _discover_receipts(cells_dir)
    goboost_map = _discover_receipts(goboost_cells_dir)

    operon_names = set(operon_map.keys())
    goboost_names = set(goboost_map.keys())

    shared_names = sorted(operon_names & goboost_names, key=_cell_sort_key)
    missing_in_goboost = sorted(operon_names - goboost_names, key=_cell_sort_key)
    missing_in_operon = sorted(goboost_names - operon_names, key=_cell_sort_key)

    rows: list[dict] = []
    mismatched_cells: list[str] = []
    off_equal_count = 0
    rel_equal_count = 0

    for cell_name in shared_names:
        operon_rec = json.loads(operon_map[cell_name].read_text(encoding='utf-8'))
        goboost_rec = json.loads(goboost_map[cell_name].read_text(encoding='utf-8'))

        claim_set = _extract_claim_set(operon_rec, goboost_rec)
        off_sha = _arm_output_sha256(operon_rec, 'off')
        rel_sha = _arm_output_sha256(operon_rec, 'rel')
        goboost_on_sha = _arm_output_sha256(goboost_rec, 'on')

        off_eq = bool(off_sha and goboost_on_sha and off_sha == goboost_on_sha)
        rel_eq = bool(rel_sha and goboost_on_sha and rel_sha == goboost_on_sha)

        if off_eq:
            off_equal_count += 1
        if rel_eq:
            rel_equal_count += 1
        if not (off_eq and rel_eq):
            mismatched_cells.append(cell_name)

        rows.append({
            'cell': cell_name,
            'claim_set': claim_set,
            'off_equal': off_eq,
            'rel_equal': rel_eq,
            'off_sha256': off_sha or '',
            'rel_sha256': rel_sha or '',
            'goboost_on_sha256': goboost_on_sha or '',
        })

    cells_compared = len(rows)
    all_equal = (
        cells_compared > 0
        and off_equal_count == cells_compared
        and rel_equal_count == cells_compared
    )

    totals = {
        'cells_compared': cells_compared,
        'off_equal': off_equal_count,
        'rel_equal': rel_equal_count,
        'missing_in_goboost': len(missing_in_goboost),
        'missing_in_operon': len(missing_in_operon),
    }
    report = {
        'schema': SCHEMA,
        **totals,
        'totals': totals,
        'all_equal': all_equal,
        'missing_in_goboost_cells': missing_in_goboost,
        'missing_in_operon_cells': missing_in_operon,
        'mismatched_cells': mismatched_cells,
    }

    if out_dir is not None:
        odir = Path(out_dir)
        odir.mkdir(parents=True, exist_ok=True)
        tsv_path = odir / 'identity.tsv'
        with tsv_path.open('w', encoding='utf-8', newline='') as fh:
            writer = csv.DictWriter(fh, fieldnames=IDENTITY_TSV_COLUMNS, delimiter='\t')
            writer.writeheader()
            for r in rows:
                writer.writerow(r)
        json_path = odir / 'identity.json'
        json_path.write_text(json.dumps(report, indent=1, sort_keys=True) + '\n', encoding='utf-8')

    return report


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        '--cells',
        type=Path,
        required=True,
        help='Operon-regression cells directory containing <cell>/receipt.json',
    )
    p.add_argument(
        '--goboost-cells',
        type=Path,
        default=DEFAULT_GOBOOST_CELLS,
        help='Go-boost cells directory containing <cell>/receipt.json',
    )
    p.add_argument(
        '--out',
        type=Path,
        required=True,
        help='Output directory for identity.tsv and identity.json',
    )
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    report = compare_goboost_identity(
        cells_dir=args.cells,
        goboost_cells_dir=args.goboost_cells,
        out_dir=args.out,
    )
    print(json.dumps(report, sort_keys=True))
    return 0 if report['all_equal'] else 1


if __name__ == '__main__':
    sys.exit(main())
