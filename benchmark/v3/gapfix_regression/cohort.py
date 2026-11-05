#!/usr/bin/env python3
"""Cohort batch input builder and three-arm (`rel`, `off`, `on`) comparator for gapfix-regression."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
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

from price_calibration_context import build_context_inputs  # noqa: E402
from gapfix_regression.compare import (  # noqa: E402
    compare_pair,
    files_identical,
    ledger_equal,
    load_protein_ids_file,
    sha256_file,
)
from gapfix_regression.run_cell import parse_time_v  # noqa: E402

OBS_RECEIPT_SCHEMA = 'gspa.gapfix-regression-cohort-observations/1'
COMPARE_SCHEMA = 'gspa.gapfix-regression-cohort-compare/1'
GAP_MANIFEST_COLUMNS = ['genome', 'observation', 'claims', 'layout', 'taxon']

SIDECAR_SUFFIXES = (
    '',
    '.cohort.json',
    '.learned.json',
    '.provenance.json',
    '.quality.json',
    '.rescues.tsv',
    '.suggestions.tsv',
)


def parse_genomes_arg(raw_genomes: list[str] | str) -> list[str]:
    if isinstance(raw_genomes, str):
        tokens = [raw_genomes]
    else:
        tokens = list(raw_genomes)
    if len(tokens) == 1 and Path(tokens[0]).is_file():
        p = Path(tokens[0])
        text = p.read_text(encoding='utf-8')
        first_line = text.splitlines()[0] if text.splitlines() else ''
        if '\t' in first_line and 'genome_id' in first_line.split('\t'):
            with p.open(encoding='utf-8') as fh:
                return [
                    r['genome_id'].strip()
                    for r in csv.DictReader(fh, delimiter='\t')
                    if (r.get('genome_id') or '').strip()
                ]
        return [
            line.split('\t')[0].strip()
            for line in text.splitlines()
            if line.strip() and not line.strip().startswith('#')
        ]
    out: list[str] = []
    for tok in tokens:
        for part in tok.replace(',', ' ').split():
            if part.strip():
                out.append(part.strip())
    return out


def _resolve_claims_path(claims_dir: Path, claims_pattern: str, genome: str) -> Path:
    rel = claims_pattern.format(g=genome, genome=genome, genome_id=genome)
    cand1 = claims_dir / rel
    if cand1.is_file():
        return cand1
    cand2 = claims_dir / 'claims' / rel
    if cand2.is_file():
        return cand2
    return cand1


def build_observations(models_dir: Path | str, genomes: list[str], out_dir: Path | str) -> dict:
    """Build `<out>/<g>.json` pathway-search observations for `genomes` and write `receipt.json`."""
    mdir = Path(models_dir)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    inputs_sha: dict[str, str] = {}
    outputs_sha: dict[str, str] = {}
    genome_records: dict[str, dict] = {}

    for g in genomes:
        rx = mdir / g / f'{g}-all-Reactions.tbl'
        pw = mdir / g / f'{g}-all-Pathways.tbl'
        if not rx.is_file():
            raise FileNotFoundError(f'Missing reactions table for {g}: {rx}')
        if not pw.is_file():
            raise FileNotFoundError(f'Missing pathways table for {g}: {pw}')
        inputs_sha[str(rx)] = sha256_file(rx)
        inputs_sha[str(pw)] = sha256_file(pw)

        obs = build_context_inputs.observation(g, rx, pw)
        obs_path = out / f'{g}.json'
        obs_path.write_text(json.dumps(obs, indent=1, sort_keys=True) + '\n', encoding='utf-8')
        obs_sha = sha256_file(obs_path)
        outputs_sha[str(obs_path)] = obs_sha
        genome_records[g] = {
            'observation': str(obs_path),
            'observation_sha256': obs_sha,
            'reaction_table_sha256': obs['reaction_table_sha256'],
            'pathway_table_sha256': obs['pathway_table_sha256'],
            'reaction_rows': len(obs['reaction_rows']),
            'pathway_rows': len(obs['pathway_rows']),
            'conflicting_pathway_ids_dropped': obs['conflicting_pathway_ids_dropped'],
        }

    receipt = {
        'schema': OBS_RECEIPT_SCHEMA,
        'inputs': inputs_sha,
        'outputs': outputs_sha,
        'genomes': genome_records,
    }
    (out / 'receipt.json').write_text(json.dumps(receipt, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    return receipt


def build_gap_manifest(
    observations_dir: Path | str,
    claims_dir: Path | str,
    claims_pattern: str,
    layout_dir: Path | str,
    cohort_manifest: Path | str,
    out_dir: Path | str,
) -> Path:
    """Write TSV `genome observation claims layout taxon` for single-genome gap derivation runs."""
    obs_dir = Path(observations_dir)
    c_dir = Path(claims_dir)
    l_dir = Path(layout_dir)
    man_path = Path(cohort_manifest)
    if not man_path.is_file():
        raise FileNotFoundError(f'Missing cohort manifest: {man_path}')

    with man_path.open(encoding='utf-8') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    if not rows:
        raise ValueError(f'Cohort manifest has no rows: {man_path}')

    out_rows: list[dict[str, str]] = []
    for r in rows:
        g = r['genome_id'].strip()
        taxon = r['taxon'].strip()
        obs_p = obs_dir / f'{g}.json'
        claims_p = _resolve_claims_path(c_dir, claims_pattern, g)
        layout_p = l_dir / f'{g}.layout.tsv'
        for p in (obs_p, claims_p, layout_p):
            if not p.is_file():
                raise FileNotFoundError(f'Missing referenced file for {g}: {p}')
        out_rows.append({
            'genome': g,
            'observation': str(obs_p),
            'claims': str(claims_p),
            'layout': str(layout_p),
            'taxon': taxon,
        })

    out_p = Path(out_dir)
    if out_p.suffix == '.tsv':
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tsv_path = out_p
    else:
        out_p.mkdir(parents=True, exist_ok=True)
        tsv_path = out_p / 'gap_manifest.tsv'

    with tsv_path.open('w', encoding='utf-8', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=GAP_MANIFEST_COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(out_rows)
    return tsv_path


def _verify_base_config_files(base_config: dict) -> None:
    for k, v in base_config.items():
        if k == 'featureExportDir':
            continue
        if k in ('provenanceFile', 'suggestionsOut', 'featuresOut') and v in ('enabled', 'disabled', None):
            continue
        if k.endswith('File') and isinstance(v, str) and v not in ('', '-', 'enabled', 'disabled'):
            if not Path(v).is_file():
                raise FileNotFoundError(f'Missing file referenced by workflow config {k}: {v}')
        elif k.endswith('Files') and isinstance(v, list):
            for item in v:
                if not Path(item).is_file():
                    raise FileNotFoundError(f'Missing file referenced by workflow config {k}: {item}')
        elif k.endswith('Dir') and isinstance(v, str) and v not in ('', '-', 'enabled', 'disabled'):
            if not Path(v).exists():
                raise FileNotFoundError(f'Missing directory referenced by workflow config {k}: {v}')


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
    """Write `DIR/workflow.json` and `DIR/manifest.tsv` for cohort batch arm `rel`, `off`, or `on`."""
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
        workflow['gapPriorEcNamespaceFix'] = True
    else:
        workflow.pop('gapPriorEcNamespaceFix', None)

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


def _resolve_arm_out_dir(arm_dir: Path, genomes: list[str]) -> Path:
    if genomes:
        g0 = genomes[0]
        if (arm_dir / f'{g0}.integrated.tsv').is_file():
            return arm_dir
        if (arm_dir / 'out' / f'{g0}.integrated.tsv').is_file():
            return arm_dir / 'out'
    if (arm_dir / 'out').is_dir():
        return arm_dir / 'out'
    return arm_dir


def _find_sidecar(base_dir: Path, genome: str, suffix: str) -> Path | None:
    if suffix == '':
        p = base_dir / f'{genome}.integrated.tsv'
        return p if p.is_file() else None
    for cand in (base_dir / f'{genome}.integrated.tsv{suffix}', base_dir / f'{genome}{suffix}'):
        if cand.is_file():
            return cand
    return None


def _read_arm_resources(arm_dir: Path) -> dict[str, float | int | None]:
    for cand in (
        arm_dir / 'resources.txt',
        arm_dir.parent / 'resources.txt',
        arm_dir / 'time.txt',
        arm_dir.parent / 'time.txt',
    ):
        if cand.is_file():
            return parse_time_v(cand)
    return {'wall_seconds': None, 'max_rss_kb': None}


def compare_cohort(
    rel_dir: Path | str,
    off_dir: Path | str,
    on_dir: Path | str,
    genomes: list[str],
    protein_ids_path: Path | str | None,
    out_dir: Path | str,
) -> dict:
    """Compare `off` vs `rel` (M1 byte & ledger identity) and `off` vs `on` (`compare_pair`)
    for every genome in `genomes`, writing `<out>/cohort_compare.json`.
    """
    r_root, o_root, n_root = Path(rel_dir), Path(off_dir), Path(on_dir)
    r_base = _resolve_arm_out_dir(r_root, genomes)
    o_base = _resolve_arm_out_dir(o_root, genomes)
    n_base = _resolve_arm_out_dir(n_root, genomes)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    prefixes_rel = [str(r_base), str(r_root)]
    prefixes_off = [str(o_base), str(o_root)]

    genome_results: dict[str, dict] = {}
    all_rel_off_identical = True

    for g in genomes:
        g_pids = load_protein_ids_file(protein_ids_path, genome=g)
        files_rec: dict[str, dict] = {}
        g_identical = True

        for suffix in SIDECAR_SUFFIXES:
            key = suffix if suffix else '.integrated.tsv'
            pr = _find_sidecar(r_base, g, suffix)
            po = _find_sidecar(o_base, g, suffix)
            if suffix == '':
                if pr is None or po is None:
                    files_rec[key] = {'rel': str(pr) if pr else None, 'off': str(po) if po else None, 'equal': False}
                    g_identical = False
                else:
                    eq = files_identical(pr, po)
                    files_rec[key] = {
                        'rel': str(pr),
                        'off': str(po),
                        'sha256_rel': sha256_file(pr),
                        'sha256_off': sha256_file(po),
                        'equal': eq,
                    }
                    g_identical = g_identical and eq
            else:
                if pr is None and po is None:
                    files_rec[key] = {'present': False, 'equal': True}
                elif (pr is None) != (po is None):
                    files_rec[key] = {
                        'present': True,
                        'rel': str(pr) if pr else None,
                        'off': str(po) if po else None,
                        'equal': False,
                    }
                    g_identical = False
                else:
                    assert pr is not None and po is not None
                    eq = files_identical(pr, po)
                    files_rec[key] = {
                        'present': True,
                        'rel': str(pr),
                        'off': str(po),
                        'sha256_rel': sha256_file(pr),
                        'sha256_off': sha256_file(po),
                        'equal': eq,
                    }
                    g_identical = g_identical and eq

        # Stage ledger (.stages.json)
        sr = _find_sidecar(r_base, g, '.stages.json')
        so = _find_sidecar(o_base, g, '.stages.json')
        if sr is None or so is None:
            files_rec['.stages.json'] = {
                'rel': str(sr) if sr else None,
                'off': str(so) if so else None,
                'equal': False,
            }
            g_identical = False
        else:
            st_eq = ledger_equal(sr, so, prefixes_rel, prefixes_off)
            files_rec['.stages.json'] = {
                'rel': str(sr),
                'off': str(so),
                'equal': st_eq,
            }
            g_identical = g_identical and st_eq

        # Features directory (features/<g>/)
        fr = r_base / 'features' / g
        fo = o_base / 'features' / g
        if fr.is_dir() or fo.is_dir():
            r_files = sorted(str(p.relative_to(fr)) for p in fr.rglob('*') if p.is_file()) if fr.is_dir() else []
            o_files = sorted(str(p.relative_to(fo)) for p in fo.rglob('*') if p.is_file()) if fo.is_dir() else []
            f_eq = (r_files == o_files) and all(files_identical(fr / fn, fo / fn) for fn in r_files)
            files_rec['features'] = {
                'present': True,
                'rel_files': r_files,
                'off_files': o_files,
                'equal': f_eq,
            }
            g_identical = g_identical and f_eq
        else:
            files_rec['features'] = {'present': False, 'equal': True}

        all_rel_off_identical = all_rel_off_identical and g_identical

        off_tsv = _find_sidecar(o_base, g, '')
        on_tsv = _find_sidecar(n_base, g, '')
        if off_tsv is None or on_tsv is None:
            raise FileNotFoundError(f'Missing integrated TSV for genome {g}: off={off_tsv}, on={on_tsv}')

        pair_dir = out / g / 'pair-off-on'
        pair_summary = compare_pair(off_tsv, on_tsv, pair_dir, g_pids)

        genome_results[g] = {
            'genome_id': g,
            'rel_off_identical': g_identical,
            'rel_off_files': files_rec,
            'pair_off_on': pair_summary,
        }

    resources = {
        'rel': _read_arm_resources(r_base),
        'off': _read_arm_resources(o_base),
        'on': _read_arm_resources(n_base),
    }

    report = {
        'schema': COMPARE_SCHEMA,
        'rel_dir': str(r_base),
        'off_dir': str(o_base),
        'on_dir': str(n_base),
        'genomes_count': len(genomes),
        'rel_off_identical': all_rel_off_identical,
        'resources': resources,
        'genomes': genome_results,
    }
    (out / 'cohort_compare.json').write_text(json.dumps(report, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    return report


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='subcommand', required=True)

    p_obs = sub.add_parser('observations', help='Build pathway-search observations for cohort genomes')
    p_obs.add_argument('--models-dir', type=Path, required=True)
    p_obs.add_argument('--genomes', nargs='+', required=True)
    p_obs.add_argument('--out', type=Path, required=True)

    p_gm = sub.add_parser('gap-manifest', help='Write TSV manifest for single-genome gap derivation runs')
    p_gm.add_argument('--observations', type=Path, required=True)
    p_gm.add_argument('--claims-dir', type=Path, required=True)
    p_gm.add_argument('--claims-pattern', default='{g}.claims.jsonl')
    p_gm.add_argument('--layout-dir', type=Path, required=True)
    p_gm.add_argument('--cohort-manifest', type=Path, required=True)
    p_gm.add_argument('--out', type=Path, required=True)

    p_bi = sub.add_parser('batch-inputs', help='Write workflow.json and manifest.tsv for one cohort batch arm')
    p_bi.add_argument('--base-config', type=Path, required=True)
    p_bi.add_argument('--cohort-manifest', type=Path, required=True)
    p_bi.add_argument('--claims-dir', type=Path, required=True)
    p_bi.add_argument('--claims-pattern', default='{g}.claims.jsonl')
    p_bi.add_argument('--gaps-dir', type=Path, required=True)
    p_bi.add_argument('--layout-dir', type=Path, default=None)
    p_bi.add_argument('--arm', choices=('rel', 'off', 'on'), required=True)
    p_bi.add_argument('--out', type=Path, required=True)

    p_cmp = sub.add_parser('compare', help='Compare rel vs off and off vs on across cohort genomes')
    p_cmp.add_argument('--rel', type=Path, required=True)
    p_cmp.add_argument('--off', type=Path, required=True)
    p_cmp.add_argument('--on', type=Path, required=True)
    p_cmp.add_argument('--genomes', nargs='+', required=True)
    p_cmp.add_argument('--protein-ids', type=Path, default=None)
    p_cmp.add_argument('--out', type=Path, required=True)

    return p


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
