#!/usr/bin/env python3
"""Run one Price cell in Stage-1 conflict-ranking regression arms (`rel`, `off`, `on`),
compare `off` vs `rel` (M1 byte identity) and `off` vs `on` (`pair-off-on`), and clean up large outputs.
Supports `--source context` (132 single-predictor Price cells), `--source contract` (22 DIAMOND cells),
and `--source ec6` (22 merged 6-predictor Price cells), plus `build-ec6-plan`.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from gapfix_regression import run_cell as gf_run_cell  # noqa: E402
from gapfix_regression.compare import compare_pair, load_protein_ids_file, sha256_file  # noqa: E402
from gapfix_regression.run_cell import (  # noqa: E402
    _check_release_identical,
    _cleanup_arm_directory,
    _count_tsv_rows_and_sha,
    _load_release_receipt,
    _prepare_cell_dir,
    contract_runner,
    ctx_runner,
    parse_time_v,
)
from row11_ec_go.merge_claims import DEFAULT_PREDICTORS, merge_claims  # noqa: E402

SCHEMA = 'gspa.stage1-conflict-ranking-cell/1'

STAGE1_CONFLICT_FLAGS: list[str] = [
    '--stage1-conflict-ranking-fix',
    '--stage1-conflict-structure-weight',
    '0.60',
    '--stage1-conflict-second-opinion-bonus',
    '0.05',
]

ARMS = ('rel', 'off', 'on')

SOURCE_ARMS = {
    'context': ('rel', 'off', 'on'),
    'contract': ('rel', 'off', 'on'),
    'ec6': ('rel', 'off', 'on'),
}

BASE_ARM_MAP = {
    'rel': 'gaps',
    'off': 'gaps',
    'on': 'gaps',
}


def cell_folder_name(source: str, index: int) -> str:
    """Return canonical cell folder name (`'0'` for context, `'contract-0'` for contract, `'ec6-0'` for ec6)."""
    return str(index) if source == 'context' else f'{source}-{index}'


def _resolve_base_jar(args) -> Path:
    base_jar = getattr(args, 'base_jar', None) or os.environ.get('BASE_JAR')
    if not base_jar:
        raise ValueError('--base-jar (or BASE_JAR environment variable) is required for arm rel')
    return Path(base_jar)


def count_unique_candidates_in_claims(claims_path: Path | str) -> int:
    """Count distinct `(protein_id, function_id)` candidate keys in a `claims.jsonl` file."""
    seen: set[tuple[str, str]] = set()
    with Path(claims_path).open('r', encoding='utf-8') as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            pid = str(rec.get('protein_id', '')).strip()
            fid = str(rec.get('function_id', '')).strip()
            if pid and fid:
                seen.add((pid, fid))
    return len(seen)


def _build_one_ec6_cell(task: tuple[int, str, str, list[str], float, str]) -> dict:
    idx, asm, parts_root_s, preds, min_raw, out_dir_s = task
    parts_root = Path(parts_root_s)
    out_dir = Path(out_dir_s)
    part_out = out_dir / 'parts' / 'ec6' / asm
    part_json = part_out / 'part.json'
    claims_file = part_out / 'claims.jsonl'
    if part_json.is_file() and claims_file.is_file():
        rec = json.loads(part_json.read_text(encoding='utf-8'))
        if sha256_file(claims_file) != rec['claims']['sha256']:
            rec = merge_claims(parts_root, preds, asm, min_raw, part_out)
    else:
        rec = merge_claims(parts_root, preds, asm, min_raw, part_out)

    unique_cands = rec['claims'].get('unique_candidates')
    if not unique_cands:
        unique_cands = count_unique_candidates_in_claims(claims_file)
        rec['claims']['unique_candidates'] = unique_cands
        part_json.write_text(json.dumps(rec, indent=2, sort_keys=True) + '\n', encoding='utf-8')

    return {
        'index': idx,
        'assembly': asm,
        'predictor': 'ec6',
        'part': str(part_out),
        'claims': int(rec['claims']['claims']),
        'unique_candidates': int(unique_cands),
        'claims_sha256': rec['claims']['sha256'],
    }


def build_ec6_plan(
    parts_root: Path | str,
    layout_dir: Path | str,
    out_dir: Path | str,
    min_raw: float = 0.05,
    predictors: list[str] | None = None,
    workers: int = 22,
) -> dict:
    """Merge the 6 Price predictors (`clean, dpz, enzbert, graphec, mapred, topec`) for all 22 Price
    assemblies into `<out_dir>/parts/ec6/<assembly>/claims.jsonl` and write `<out_dir>/plan_ec6.json`.
    """
    parts_root = Path(parts_root)
    layout_dir = Path(layout_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    preds = list(predictors) if predictors else list(DEFAULT_PREDICTORS)

    layout_files = sorted(layout_dir.glob('*.layout.tsv'))
    if not layout_files:
        raise FileNotFoundError(f'No *.layout.tsv files found in {layout_dir}')

    tasks = [
        (idx, lf.name[: -len('.layout.tsv')], str(parts_root), preds, min_raw, str(out_dir))
        for idx, lf in enumerate(layout_files)
    ]
    n_workers = max(1, min(int(workers), len(tasks)))
    if n_workers == 1:
        cells = [_build_one_ec6_cell(t) for t in tasks]
    else:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            cells = list(pool.map(_build_one_ec6_cell, tasks))
    cells.sort(key=lambda c: c['index'])

    plan = {
        'schema': 'gspa.stage1-conflict-ranking-ec6-plan/1',
        'layout': str(layout_dir),
        'min_raw': min_raw,
        'predictors': preds,
        'cells': cells,
    }
    plan_path = out_dir / 'plan_ec6.json'
    plan_path.write_text(json.dumps(plan, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    return plan


def command(
    args,
    cell: dict,
    arm: str,
    directory: Path | str,
    scratch_or_inputs: Path | str | None = None,
    maybe_scratch: Path | str | None = None,
) -> tuple[list[str], Path, dict]:
    """Build the CLI command for `arm` (`rel`, `off`, `on`).

    - `--source context` or `--source ec6`: delegates to `run_context_cell.command(args, cell, 'gaps', directory, inputs, scratch)`
    - `--source contract`: delegates to `price_contract_learned.run_cell.command(args, cell, 'gaps', directory, scratch)`
    - `rel` swaps `--jar` for `--base-jar` (`BASE_JAR`), default flags.
    - `off` uses `--jar` (candidate engine), default flags.
    - `on` uses `--jar` (candidate engine) and appends `STAGE1_CONFLICT_FLAGS`.
    """
    source = getattr(args, 'source', 'context') or 'context'
    if source not in SOURCE_ARMS:
        raise ValueError(f'Unknown source: {source!r}')
    if arm not in SOURCE_ARMS[source]:
        raise ValueError(f'Invalid arm {arm!r} for source={source!r}')

    dir_path = Path(directory)
    dir_path.mkdir(parents=True, exist_ok=True)

    if maybe_scratch is not None:
        inputs_path = Path(scratch_or_inputs) if scratch_or_inputs is not None else Path(args.inputs)
        scratch_path = Path(maybe_scratch)
    else:
        inputs_path = Path(args.inputs)
        scratch_path = (
            Path(scratch_or_inputs)
            if scratch_or_inputs is not None
            else Path(getattr(args, 'scratch', dir_path))
        )

    base_arm = BASE_ARM_MAP[arm]
    if source in ('context', 'ec6'):
        cmd, output, bound = ctx_runner.command(args, cell, base_arm, dir_path, inputs_path, scratch_path)
    else:
        margs = argparse.Namespace(**vars(args))
        margs.inputs = inputs_path
        cmd, output, bound = contract_runner.command(margs, cell, base_arm, dir_path, scratch_path)

    cmd = list(cmd)
    bound = dict(bound)

    if arm == 'rel':
        base_jar = _resolve_base_jar(args)
        try:
            jar_idx = cmd.index('-jar') + 1
        except ValueError as exc:
            raise ValueError(f'Command does not contain -jar: {cmd}') from exc
        old_jar = cmd[jar_idx]
        cmd[jar_idx] = str(base_jar)
        if old_jar != str(base_jar):
            bound.pop(old_jar, None)
        bound[str(base_jar)] = None
    elif arm == 'on':
        cmd.extend(STAGE1_CONFLICT_FLAGS)

    return cmd, output, bound


def run_cell(args) -> int:
    source = args.source
    plan = json.loads(Path(args.plan).read_text(encoding='utf-8'))
    cell = next((c for c in plan['cells'] if c['index'] == args.index), None)
    if cell is None:
        raise KeyError(f'Cell index {args.index} not found in {args.plan}')

    asm = cell['assembly']
    folder_name = cell_folder_name(source, args.index)
    cell_dir = Path(args.out) / folder_name
    _prepare_cell_dir(cell_dir, bool(getattr(args, 'resume', False)))

    scratch = Path(args.scratch)
    scratch.mkdir(parents=True, exist_ok=True)

    protein_ids: set[str] = set()
    if getattr(args, 'protein_ids', None):
        protein_ids = load_protein_ids_file(args.protein_ids, genome=asm)
    elif getattr(args, 'manifest', None) and Path(args.manifest).is_file():
        protein_ids = set(ctx_runner.read_manifest_reference(args.manifest, asm).keys())

    release_receipt = _load_release_receipt(getattr(args, 'release_receipt', None))
    arms = tuple(args.arms) if getattr(args, 'arms', None) else SOURCE_ARMS[source]
    expected_rows = int(cell.get('unique_candidates', cell['claims']))

    receipt: dict = {
        'schema': SCHEMA,
        'source': source,
        'index': args.index,
        'cell': cell,
        'arms': {},
        'pairs': {},
        'release_identical': {},
        'release_3_0_identical': None,
        'off_equals_rel': None,
        'started': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
        'host': os.uname().nodename,
        'heap': args.heap,
        'feature_export': bool(getattr(args, 'feature_export', False)),
    }

    outputs: dict[str, Path] = {}
    arm_dirs: dict[str, Path] = {}

    for arm in arms:
        directory = cell_dir / arm
        directory.mkdir(parents=True, exist_ok=True)
        arm_scratch = scratch / f'{source}-{args.index}' / arm
        arm_scratch.mkdir(parents=True, exist_ok=True)

        cmd, output, bound = command(args, cell, arm, directory, arm_scratch)
        for p in list(bound.keys()):
            if bound[p] is None and Path(p).is_file():
                bound[p] = sha256_file(p)

        arm_jar_path = _resolve_base_jar(args) if arm == 'rel' else Path(args.jar)
        jar_sha = sha256_file(arm_jar_path) if arm_jar_path.is_file() else bound.get(str(arm_jar_path))

        t0 = time.time()
        with (directory / 'engine.log').open('w', encoding='utf-8') as log:
            rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout).returncode
        elapsed = round(time.time() - t0, 1)

        res_metrics = parse_time_v(directory / 'resources.txt')
        record: dict = {
            'command': cmd,
            'jar_sha256': jar_sha,
            'inputs': bound,
            'returncode': rc,
            'seconds': elapsed,
            'wall_seconds': res_metrics['wall_seconds'],
            'max_rss_kb': res_metrics['max_rss_kb'],
        }

        if rc == 0 and output.is_file():
            rows, digest = _count_tsv_rows_and_sha(output)
            outputs[arm] = output
            arm_dirs[arm] = directory
            record.update(
                output=str(output),
                output_sha256=digest,
                rows=rows,
                prediction_rows=rows,
                published_claims=cell['claims'],
                expected_rows=expected_rows,
                candidate_universe_preserved=(rows == expected_rows),
                stages=ctx_runner.ledger_scalars(str(output) + '.stages.json'),
            )
            gaps_file = Path(str(output) + '.gaps.jsonl')
            if gaps_file.is_file():
                record['gap_records'] = sum(
                    1 for line in gaps_file.read_text(encoding='utf-8').splitlines() if line.strip()
                )
            else:
                record['gap_records'] = 0

            gap_ctx = ctx_runner.small_json(str(output) + '.gap-context.json')
            if isinstance(gap_ctx, dict):
                record['gap_context'] = {
                    k: v for k, v in gap_ctx.items() if not isinstance(v, (list, dict))
                }

            for name in ('resources.txt', 'batch_stats.tsv'):
                p_meta = directory / name
                if p_meta.is_file():
                    record[name] = p_meta.read_text(encoding='utf-8', errors='replace')[-4000:]
        else:
            record['candidate_universe_preserved'] = False

        receipt['arms'][arm] = record

    # Determine off_equals_rel (M1 identity check: ONLY from rel and off arms of the same cell)
    off_equals_rel: bool | None = None
    if 'rel' in arms and 'off' in arms:
        sha_rel = (receipt['arms'].get('rel') or {}).get('output_sha256')
        sha_off = (receipt['arms'].get('off') or {}).get('output_sha256')
        off_equals_rel = bool(sha_rel and sha_off and sha_rel == sha_off)
        if sha_rel is not None and 'off' in receipt['arms']:
            receipt['arms']['off']['release_expected_sha256'] = sha_rel

    release_3_0_identical: bool | None = None
    if 'off' in receipt['arms'] and release_receipt is not None:
        sha_off = (receipt['arms'].get('off') or {}).get('output_sha256')
        release_3_0_identical, rel_3_0_exp = _check_release_identical('off', sha_off, release_receipt)
        if rel_3_0_exp is not None:
            receipt['arms']['off']['release_3_0_expected_sha256'] = rel_3_0_exp

    receipt['off_equals_rel'] = off_equals_rel
    receipt['release_3_0_identical'] = release_3_0_identical
    if 'off' in receipt['arms']:
        receipt['arms']['off']['off_equals_rel'] = off_equals_rel
        receipt['arms']['off']['release_identical'] = off_equals_rel
        receipt['arms']['off']['release_3_0_identical'] = release_3_0_identical
        receipt['release_identical']['off'] = off_equals_rel

    expected_pairs: list[tuple[str, str, str]] = []
    if 'off' in arms and 'on' in arms:
        expected_pairs.append(('off', 'on', 'pair-off-on'))

    pairs_ok = True
    for arm_a, arm_b, folder_name in expected_pairs:
        if arm_a in outputs and arm_b in outputs:
            try:
                pair_summary = compare_pair(
                    outputs[arm_a],
                    outputs[arm_b],
                    cell_dir / folder_name,
                    protein_ids,
                )
                receipt['pairs'][folder_name] = pair_summary
            except Exception as e:  # noqa: BLE001
                receipt['pairs'][folder_name] = {'error': repr(e)}
                pairs_ok = False
        else:
            receipt['pairs'][folder_name] = {'error': 'missing arm output'}
            pairs_ok = False

    for arm, out_path in outputs.items():
        _cleanup_arm_directory(arm_dirs[arm], out_path, receipt['arms'][arm])

    all_arms_ok = all(
        receipt['arms'].get(a, {}).get('returncode') == 0
        and receipt['arms'].get(a, {}).get('candidate_universe_preserved') is True
        for a in arms
    )
    m1_ok = True if off_equals_rel is None else bool(off_equals_rel)
    receipt['finished'] = time.strftime('%Y-%m-%dT%H:%M:%S%z')
    receipt['status'] = (
        'complete'
        if (all_arms_ok and pairs_ok and len(expected_pairs) > 0 and m1_ok)
        else 'failed'
    )

    with (cell_dir / 'receipt.json').open('w', encoding='utf-8') as fh:
        json.dump(receipt, fh, indent=1, sort_keys=True)
        fh.write('\n')

    print(
        json.dumps(
            {
                'source': source,
                'index': args.index,
                'status': receipt['status'],
                'off_equals_rel': receipt['off_equals_rel'],
                'release_3_0_identical': receipt['release_3_0_identical'],
                'release_identical': receipt['release_identical'],
                'arms': {
                    a: (r.get('returncode'), r.get('seconds'))
                    for a, r in receipt['arms'].items()
                },
            },
            sort_keys=True,
        )
    )
    return 0 if receipt['status'] == 'complete' else 1


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('subcommand', nargs='?', choices=('cell', 'build-ec6-plan'), default='cell')
    p.add_argument('--source', choices=('context', 'contract', 'ec6'), default='context')
    p.add_argument('--plan', type=Path, default=None)
    p.add_argument('--parts-root', type=Path, default=None, help='Parts root for build-ec6-plan')
    p.add_argument('--min-raw', type=float, default=0.05, help='Min raw score for build-ec6-plan')
    p.add_argument('--index', type=int, default=None)
    p.add_argument('--arms', nargs='+', default=None)
    p.add_argument('--layout', type=Path, default=None)
    p.add_argument('--reference', type=Path, default=None)
    p.add_argument('--jar', type=Path, default=None)
    base_jar_env = os.environ.get('BASE_JAR')
    p.add_argument(
        '--base-jar',
        type=Path,
        default=Path(base_jar_env) if base_jar_env else None,
        help='Base engine JAR for the rel arm (defaults to $BASE_JAR)',
    )
    p.add_argument('--inputs', type=Path, default=None)
    p.add_argument('--orthogroups', type=Path, default=None)
    p.add_argument('--pathway-groups', type=Path, default=None)
    p.add_argument('--reaction-graph', type=Path, default=None)
    p.add_argument('--reaction-aliases', type=Path, default=None)
    p.add_argument('--model', type=Path, default=None)
    p.add_argument('--model-gbdt', type=Path, default=None)
    p.add_argument('--layout-metadata', type=Path, default=None)
    p.add_argument('--manifest', type=Path, default=None)
    p.add_argument('--release-receipt', type=Path, default=None)
    p.add_argument('--protein-ids', type=Path, default=None)
    p.add_argument('--heap', default='24g')
    p.add_argument('--timeout', type=int, default=21600)
    p.add_argument('--scratch', type=Path, default=None)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--feature-export', action='store_true', default=False)
    p.add_argument('--resume', action='store_true', default=False)
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if args.subcommand == 'build-ec6-plan':
        if not args.parts_root or not args.layout:
            parser.error('--parts-root and --layout are required for build-ec6-plan')
        plan = build_ec6_plan(args.parts_root, args.layout, args.out, min_raw=args.min_raw)
        print(json.dumps({'cells': len(plan['cells']), 'plan': str(Path(args.out) / 'plan_ec6.json')}, sort_keys=True))
        return 0
    for req in ('plan', 'layout', 'reference', 'jar', 'inputs', 'reaction_graph', 'reaction_aliases', 'scratch'):
        if getattr(args, req, None) is None:
            parser.error(f'--{req.replace("_", "-")} is required for cell runs')
    if args.index is None:
        parser.error('--index is required for cell runs')
    return run_cell(args)


if __name__ == '__main__':
    sys.exit(main())
