#!/usr/bin/env python3
"""Cohort batch input builder and three-arm (`rel`, `off`, `on`) comparator for operon-regression.

Reuses `gapfix_regression.cohort` for observations, gap-manifest, file validation, and
three-arm comparison (`rel` vs `off` M1 byte + ledger identity across all per-genome files
and `off` vs `on` paired diffs). For `batch-inputs`:
  - `arm == 'on'` sets `OPERON_WORKFLOW_KEYS` in `workflow.json`
  - `arm in ('rel', 'off')` sets no operon keys
  - gap keys (including `gapPriorEcNamespaceFix`) are left untouched (never set or popped).
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from gapfix_regression.cohort import (  # noqa: E402
    GAP_MANIFEST_COLUMNS,
    OBS_RECEIPT_SCHEMA,
    SIDECAR_SUFFIXES,
    _find_sidecar,
    _read_arm_resources,
    _resolve_arm_out_dir,
    _resolve_claims_path,
    _verify_base_config_files,
    build_arg_parser,
    build_gap_manifest,
    build_observations,
    compare_cohort as _gf_compare_cohort,
    parse_genomes_arg,
)
from operon_regression.run_cell import slim_operon_report  # noqa: E402

COMPARE_SCHEMA = 'gspa.operon-regression-cohort-compare/1'

OPERON_WORKFLOW_KEYS: dict[str, object] = {
    'operonEcPrior': True,
    'operonEcWindow': 'bp',
    'operonEcWindowBp': 5000,
    'operonEcWeight': 1.5,
    'operonEcCompetition': 'exclusive',
    'operonEcCompetitionMargin': 'Infinity',
}


def build_batch_inputs(
    base_config_path: Path | str,
    cohort_manifest_path: Path | str,
    claims_dir: Path | str,
    claims_pattern: str,
    gaps_dir: Path | str,
    arm: str,
    out_dir: Path | str,
    layout_dir: Path | str | None = None,
) -> dict:
    """Write `DIR/workflow.json` and `DIR/manifest.tsv` for cohort batch arm `rel`, `off`, or `on`.

    Leaves gap keys in `base_config` untouched (never sets or pops `gapPriorEcNamespaceFix`).
    Only `arm == 'on'` adds `OPERON_WORKFLOW_KEYS`.
    """
    if arm not in ('rel', 'off', 'on'):
        raise ValueError(f'Invalid cohort arm: {arm!r} (expected rel, off, or on)')
    bc_path = Path(base_config_path)
    cm_path = Path(cohort_manifest_path)
    if not bc_path.is_file():
        raise FileNotFoundError(f'Missing base config: {bc_path}')
    if not cm_path.is_file():
        raise FileNotFoundError(f'Missing cohort manifest: {cm_path}')

    base_config = json.loads(bc_path.read_text(encoding='utf-8'))
    _verify_base_config_files(base_config)

    c_dir = Path(claims_dir)
    g_dir = Path(gaps_dir)
    out = Path(out_dir)

    with cm_path.open(encoding='utf-8') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        columns = list(reader.fieldnames or [])
        rows = list(reader)
    if not rows:
        raise ValueError(f'Cohort manifest has no rows: {cm_path}')
    if 'gaps_path' not in columns:
        columns.append('gaps_path')

    manifest_rows: list[dict[str, str]] = []
    for r in rows:
        g = r['genome_id'].strip()
        claims_p = _resolve_claims_path(c_dir, claims_pattern, g)
        gaps_p = g_dir / f'{g}.gaps.jsonl'
        layout_p = (
            Path(layout_dir) / f'{g}.layout.tsv'
            if layout_dir is not None
            else Path(r['genome_layout_path'].strip())
        )
        for p in (claims_p, gaps_p, layout_p):
            if not p.is_file():
                raise FileNotFoundError(f'Missing referenced file for genome {g}: {p}')
        for aux_col in ('operons_path', 'orthogroups_path', 'cluster_consensus_path'):
            val = (r.get(aux_col) or '-').strip()
            if val and val != '-':
                if not Path(val).is_file():
                    raise FileNotFoundError(f'Missing auxiliary file {aux_col} for genome {g}: {val}')

        row_copy = dict(r)
        row_copy['claims_path'] = str(claims_p)
        row_copy['out_path'] = str(out / 'out' / f'{g}.integrated.tsv')
        row_copy['gaps_path'] = str(gaps_p)
        row_copy['genome_layout_path'] = str(layout_p)
        manifest_rows.append(row_copy)

    out.mkdir(parents=True, exist_ok=True)
    (out / 'out').mkdir(parents=True, exist_ok=True)

    workflow = dict(base_config)
    workflow['featureExportDir'] = str(out / 'out' / 'features')
    if arm == 'on':
        workflow.update(OPERON_WORKFLOW_KEYS)

    wf_path = out / 'workflow.json'
    man_out_path = out / 'manifest.tsv'
    wf_path.write_text(json.dumps(workflow, indent=2) + '\n', encoding='utf-8')
    with man_out_path.open('w', encoding='utf-8', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter='\t', restval='-', lineterminator='\n')
        writer.writeheader()
        writer.writerows(manifest_rows)

    return {
        'arm': arm,
        'workflow': str(wf_path),
        'manifest': str(man_out_path),
        'genomes': len(manifest_rows),
    }


def compare_cohort(
    rel_dir: Path | str,
    off_dir: Path | str,
    on_dir: Path | str,
    genomes: list[str],
    protein_ids_path: Path | str | None,
    out_dir: Path | str,
) -> dict:
    """Compare `off` vs `rel` (M1 byte & ledger identity) and `off` vs `on` (`compare_pair`)
    for every genome in `genomes`, retain slimmed operon reports from `on`, and write
    `<out>/cohort_compare.json`.
    """
    report = _gf_compare_cohort(
        rel_dir=rel_dir,
        off_dir=off_dir,
        on_dir=on_dir,
        genomes=genomes,
        protein_ids_path=protein_ids_path,
        out_dir=out_dir,
    )
    n_base = _resolve_arm_out_dir(Path(on_dir), genomes)
    out = Path(out_dir)

    for g in genomes:
        op_src = _find_sidecar(n_base, g, '.operon-ec-prior.json')
        slim = slim_operon_report(op_src)
        if slim is not None:
            slim_txt = json.dumps(slim, indent=1, sort_keys=True) + '\n'
            if op_src is not None:
                op_src.write_text(slim_txt, encoding='utf-8')
            g_out = out / g
            g_out.mkdir(parents=True, exist_ok=True)
            (g_out / 'operon-ec-prior.json').write_text(slim_txt, encoding='utf-8')
            if g in report.get('genomes', {}):
                report['genomes'][g]['operon_ec_prior'] = slim

    report['schema'] = COMPARE_SCHEMA
    report['off_equals_rel'] = report['rel_off_identical']
    (out / 'cohort_compare.json').write_text(
        json.dumps(report, indent=1, sort_keys=True) + '\n', encoding='utf-8'
    )
    return report


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    if args.subcommand == 'observations':
        genomes = parse_genomes_arg(args.genomes)
        rec = build_observations(args.models_dir, genomes, args.out)
        print(json.dumps({'genomes': len(rec['genomes']), 'out': str(args.out)}, sort_keys=True))
        return 0

    if args.subcommand == 'gap-manifest':
        tsv_path = build_gap_manifest(
            args.observations,
            args.claims_dir,
            args.claims_pattern,
            args.layout_dir,
            args.cohort_manifest,
            args.out,
        )
        print(json.dumps({'gap_manifest': str(tsv_path)}, sort_keys=True))
        return 0

    if args.subcommand == 'batch-inputs':
        info = build_batch_inputs(
            args.base_config,
            args.cohort_manifest,
            args.claims_dir,
            args.claims_pattern,
            args.gaps_dir,
            args.arm,
            args.out,
            layout_dir=args.layout_dir,
        )
        print(json.dumps(info, sort_keys=True))
        return 0

    if args.subcommand == 'compare':
        genomes = parse_genomes_arg(args.genomes)
        rep = compare_cohort(
            args.rel,
            args.off,
            args.on,
            genomes,
            args.protein_ids,
            args.out,
        )
        print(
            json.dumps(
                {
                    'genomes': rep['genomes_count'],
                    'rel_off_identical': rep['rel_off_identical'],
                    'out': str(args.out),
                },
                sort_keys=True,
            )
        )
        return 0

    return 1


if __name__ == '__main__':
    sys.exit(main())
