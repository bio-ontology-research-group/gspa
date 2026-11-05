#!/usr/bin/env python3
"""Run one Price cell in operon EC prior regression arms (`rel`, `off`, `on`),
compare `off` vs `rel` (byte identity) and `off` vs `on` (`pair-off-on`), retain the
slimmed operon report `<out>.operon-ec-prior.json`, and clean up large outputs.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from gapfix_regression import run_cell as gf_run_cell  # noqa: E402
from gapfix_regression.compare import compare_pair, load_protein_ids_file, sha256_file  # noqa: E402
from gapfix_regression.run_cell import (  # noqa: E402
    FIVE_MB,
    _check_release_identical,
    _cleanup_arm_directory,
    _count_tsv_rows_and_sha,
    _load_release_receipt,
    _prepare_cell_dir,
    contract_runner,
    ctx_runner,
    parse_time_v,
)

SCHEMA = 'gspa.operon-regression-cell/1'

OPERON_FLAGS: list[str] = [
    '--operon-ec-prior',
    '--operon-ec-window',
    'bp',
    '--operon-ec-window-bp',
    '5000',
    '--operon-ec-weight',
    '1.5',
    '--operon-ec-competition',
    'exclusive',
    '--operon-ec-competition-margin',
    'Infinity',
]

ARMS = ('rel', 'off', 'on')

SOURCE_ARMS = {
    'context': ('rel', 'off', 'on'),
    'contract': ('rel', 'off', 'on'),
}

BASE_ARM_MAP = {
    'rel': 'gaps',
    'off': 'gaps',
    'on': 'gaps',
}


def _resolve_base_jar(args) -> Path:
    base_jar = getattr(args, 'base_jar', None) or os.environ.get('BASE_JAR')
    if not base_jar:
        raise ValueError('--base-jar (or BASE_JAR environment variable) is required for arm rel')
    return Path(base_jar)


def slim_operon_report(report_or_path: Path | str | dict | None) -> dict | None:
    """Keep only scalar keys from `<out>.operon-ec-prior.json` plus the count of boosted records."""
    if report_or_path is None:
        return None
    if isinstance(report_or_path, dict):
        raw = report_or_path
    else:
        p = Path(report_or_path)
        if not p.is_file():
            return None
        raw = json.loads(p.read_text(encoding='utf-8'))
    if not isinstance(raw, dict):
        return None
    slim: dict = {k: v for k, v in raw.items() if not isinstance(v, (list, dict))}
    boosted = raw.get('boosted')
    n_boosted = len(boosted) if isinstance(boosted, list) else int(raw.get('boosted_count', raw.get('n_boosted_keys', 0)) or 0)
    slim['boosted_count'] = n_boosted
    if 'n_boosted_keys' not in slim:
        slim['n_boosted_keys'] = n_boosted
    return slim


def command(
    args,
    cell: dict,
    arm: str,
    directory: Path | str,
    scratch_or_inputs: Path | str | None = None,
    maybe_scratch: Path | str | None = None,
) -> tuple[list[str], Path, dict]:
    """Build the CLI command for `arm` (`rel`, `off`, `on`).

    - `--source context`: delegates to `run_context_cell.command(args, cell, 'gaps', directory, inputs, scratch)`
    - `--source contract`: delegates to `price_contract_learned.run_cell.command(args, cell, 'gaps', directory, scratch)`
    - `rel` swaps `--jar` for `--base-jar` (`BASE_JAR`), default flags.
    - `off` uses `--jar` (candidate engine), default flags.
    - `on` uses `--jar` (candidate engine) and appends `OPERON_FLAGS`.
    - No arm passes `--gap-prior-ec-namespace-fix` (now the engine default).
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
    if source == 'context':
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
        cmd.extend(OPERON_FLAGS)

    return cmd, output, bound


def run_cell(args) -> int:
    source = args.source
    plan = json.loads(Path(args.plan).read_text(encoding='utf-8'))
    cell = next((c for c in plan['cells'] if c['index'] == args.index), None)
    if cell is None:
        raise KeyError(f'Cell index {args.index} not found in {args.plan}')

    asm = cell['assembly']
    cell_dir = Path(args.out) / f'{source}-{args.index}'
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
                candidate_universe_preserved=(rows == cell['claims']),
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

            if arm == 'on':
                operon_rep_src = Path(str(output) + '.operon-ec-prior.json')
                slim_rep = slim_operon_report(operon_rep_src)
                if slim_rep is not None:
                    slim_txt = json.dumps(slim_rep, indent=1, sort_keys=True) + '\n'
                    operon_rep_src.write_text(slim_txt, encoding='utf-8')
                    (cell_dir / 'operon-ec-prior.json').write_text(slim_txt, encoding='utf-8')
                    (cell_dir / f'{asm}.integrated.tsv.operon-ec-prior.json').write_text(slim_txt, encoding='utf-8')
                    record['operon_ec_prior'] = slim_rep
                    receipt['operon_ec_prior'] = slim_rep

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

    # Informational comparison against the archived 3.0.x release receipt (never used for any decision)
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
    p = gf_run_cell.build_arg_parser()
    base_jar_env = os.environ.get('BASE_JAR')
    p.add_argument(
        '--base-jar',
        type=Path,
        default=Path(base_jar_env) if base_jar_env else None,
        help='Base engine JAR for the rel arm (defaults to $BASE_JAR)',
    )
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if args.index is None:
        parser.error('--index is required for cell runs')
    return run_cell(args)


if __name__ == '__main__':
    sys.exit(main())
