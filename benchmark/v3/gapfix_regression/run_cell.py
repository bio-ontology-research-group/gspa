#!/usr/bin/env python3
"""Run one Price cell in gap-prior EC-namespace regression arms (`off`, `on`, and for
`--source contract` also `learned_off`, `learned_on`), compare pairs, and clean up large outputs.
Also implements the `g0` precheck (pathway-observations vs derived explicit gaps.jsonl).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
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

from price_calibration_context import run_context_cell as ctx_runner  # noqa: E402
from price_contract_learned import run_cell as contract_runner  # noqa: E402
from gapfix_regression.compare import compare_pair, load_protein_ids_file, sha256_file  # noqa: E402

SCHEMA = 'gspa.gapfix-regression-cell/1'
G0_SCHEMA = 'gspa.gapfix-regression-g0/1'
FIVE_MB = 5_000_000
SWITCH_FLAG = '--gap-prior-ec-namespace-fix'

SOURCE_ARMS = {
    'context': ('off', 'on'),
    'contract': ('off', 'on', 'learned_off', 'learned_on'),
}
BASE_ARM_MAP = {
    'off': 'gaps',
    'on': 'gaps',
    'learned_off': 'gaps_learned',
    'learned_on': 'gaps_learned',
}
RELEASE_ARM_MAP = {
    'off': 'gaps',
    'learned_off': 'gaps_learned',
}

_ELAPSED_RE = re.compile(r'Elapsed \(wall clock\) time.*?:\s*([0-9:.]+)')
_MAX_RSS_RE = re.compile(r'Maximum resident set size \(kbytes\):\s*(\d+)')


def parse_time_v(resources_text_or_path: Path | str | None) -> dict[str, float | int | None]:
    """Parse `wall_seconds` and `max_rss_kb` from `/usr/bin/time -v` output."""
    if resources_text_or_path is None:
        return {'wall_seconds': None, 'max_rss_kb': None}
    if isinstance(resources_text_or_path, Path):
        if not resources_text_or_path.is_file():
            return {'wall_seconds': None, 'max_rss_kb': None}
        text = resources_text_or_path.read_text(encoding='utf-8', errors='replace')
    else:
        s = str(resources_text_or_path)
        if '\n' not in s and Path(s).is_file():
            text = Path(s).read_text(encoding='utf-8', errors='replace')
        else:
            text = s

    wall_seconds: float | None = None
    max_rss_kb: int | None = None

    m_el = _ELAPSED_RE.search(text)
    if m_el:
        raw = m_el.group(1).strip()
        parts = raw.split(':')
        try:
            if len(parts) == 3:
                wall_seconds = round(int(parts[0]) * 3600 + int(parts[1]) * 60 + float(parts[2]), 4)
            elif len(parts) == 2:
                wall_seconds = round(int(parts[0]) * 60 + float(parts[1]), 4)
            elif len(parts) == 1:
                wall_seconds = round(float(parts[0]), 4)
        except ValueError:
            wall_seconds = None

    m_rss = _MAX_RSS_RE.search(text)
    if m_rss:
        try:
            max_rss_kb = int(m_rss.group(1))
        except ValueError:
            max_rss_kb = None

    return {'wall_seconds': wall_seconds, 'max_rss_kb': max_rss_kb}


def command(
    args,
    cell: dict,
    arm: str,
    directory: Path | str,
    scratch_or_inputs: Path | str | None = None,
    maybe_scratch: Path | str | None = None,
) -> tuple[list[str], Path, dict]:
    """Build the CLI command for `arm` (`off`, `on`, `learned_off`, `learned_on`).

    - `--source context`: delegates to `run_context_cell.command(args, cell, 'gaps', directory, args.inputs, scratch)`
    - `--source contract`: delegates to `price_contract_learned.run_cell.command(args, cell, base_arm, directory, scratch)`
      with `base_arm` = `'gaps'` (`off`/`on`) or `'gaps_learned'` (`learned_off`/`learned_on`).
    - `on` and `learned_on` append `--gap-prior-ec-namespace-fix`. Nothing else differs.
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
        cmd, output, bound = ctx_runner.command(args, cell, 'gaps', dir_path, inputs_path, scratch_path)
    else:
        margs = argparse.Namespace(**vars(args))
        margs.inputs = inputs_path
        cmd, output, bound = contract_runner.command(margs, cell, base_arm, dir_path, scratch_path)

    cmd = list(cmd)
    if arm in ('on', 'learned_on'):
        cmd.append(SWITCH_FLAG)
    return cmd, output, bound


def _count_tsv_rows_and_sha(path: Path) -> tuple[int, str]:
    h = hashlib.sha256()
    lines = 0
    with path.open('rb') as fh:
        for raw in fh:
            h.update(raw)
            if raw.strip():
                lines += 1
    return max(0, lines - 1), h.hexdigest()


def _load_release_receipt(path: Path | None) -> dict | None:
    if path is None or not Path(path).is_file():
        return None
    return json.loads(Path(path).read_text(encoding='utf-8'))


def _check_release_identical(arm: str, output_sha256: str | None, release_receipt: dict | None) -> tuple[bool | None, str | None]:
    if arm not in RELEASE_ARM_MAP:
        return None, None
    if release_receipt is None or output_sha256 is None:
        return None, None
    rel_arm = RELEASE_ARM_MAP[arm]
    exp_sha = (release_receipt.get('arms') or {}).get(rel_arm, {}).get('output_sha256')
    if not exp_sha:
        return None, None
    return (output_sha256 == exp_sha), str(exp_sha)


def _cleanup_arm_directory(directory: Path, output: Path, record: dict) -> None:
    """Delete the integrated table; keep small ledger files < 5 MB; delete `*.learned.json`
    and `features/` if > 5 MB after recording their sha256.
    """
    learned_path = Path(str(output) + '.learned.json')
    if learned_path.is_file():
        l_size = learned_path.stat().st_size
        record['learned_sha256'] = sha256_file(learned_path)
        record['learned_bytes'] = l_size
        record['learned'] = ctx_runner.summarise_learned(ctx_runner.small_json(learned_path))
        if l_size > FIVE_MB:
            learned_path.unlink()
            record['learned_deleted'] = True

    feat_dir = directory / 'features'
    if feat_dir.is_dir():
        feat_files = sorted(p for p in feat_dir.rglob('*') if p.is_file())
        feat_shas = {str(p.relative_to(feat_dir)): sha256_file(p) for p in feat_files}
        feat_size = sum(p.stat().st_size for p in feat_files)
        record['features_sha256'] = feat_shas
        record['features_bytes'] = feat_size
        if feat_size > FIVE_MB:
            shutil.rmtree(feat_dir)
            record['features_deleted'] = True

    if output.is_file():
        output.unlink()

    for p in sorted(directory.iterdir()):
        if p.is_file() and p.stat().st_size > FIVE_MB:
            record.setdefault('deleted_large_files_sha256', {})[p.name] = sha256_file(p)
            p.unlink()


def _prepare_cell_dir(cell_dir: Path, resume: bool) -> None:
    if not cell_dir.exists():
        cell_dir.mkdir(parents=True, exist_ok=False)
        return
    if not resume:
        raise FileExistsError(f'Refusing to overwrite existing cell folder: {cell_dir}')
    rec_path = cell_dir / 'receipt.json'
    if not rec_path.is_file():
        raise FileExistsError(f'Refusing to overwrite existing cell folder without receipt.json: {cell_dir}')
    old_rec = json.loads(rec_path.read_text(encoding='utf-8'))
    if old_rec.get('status') != 'failed':
        raise FileExistsError(
            f'Refusing to overwrite cell folder with status={old_rec.get("status")!r}: {cell_dir}'
        )
    ts = time.strftime('%Y%m%dT%H%M%S')
    backup = cell_dir.parent / f'{cell_dir.name}.failed-{ts}'
    suffix = 1
    while backup.exists():
        backup = cell_dir.parent / f'{cell_dir.name}.failed-{ts}-{suffix}'
        suffix += 1
    shutil.move(str(cell_dir), str(backup))
    cell_dir.mkdir(parents=True, exist_ok=False)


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

        t0 = time.time()
        with (directory / 'engine.log').open('w', encoding='utf-8') as log:
            rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout).returncode
        elapsed = round(time.time() - t0, 1)

        res_metrics = parse_time_v(directory / 'resources.txt')
        record: dict = {
            'command': cmd,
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

            rel_ident, rel_exp = _check_release_identical(arm, digest, release_receipt)
            record['release_identical'] = rel_ident
            if rel_exp is not None:
                record['release_expected_sha256'] = rel_exp
            if arm in RELEASE_ARM_MAP:
                receipt['release_identical'][arm] = rel_ident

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
            if arm in RELEASE_ARM_MAP:
                record['release_identical'] = None
                receipt['release_identical'][arm] = None

        receipt['arms'][arm] = record

    expected_pairs: list[tuple[str, str, str]] = []
    if 'off' in arms and 'on' in arms:
        expected_pairs.append(('off', 'on', 'pair-off-on'))
    if source == 'contract' and 'learned_off' in arms and 'learned_on' in arms:
        expected_pairs.append(('learned_off', 'learned_on', 'pair-learned_off-learned_on'))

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
    receipt['finished'] = time.strftime('%Y-%m-%dT%H:%M:%S%z')
    receipt['status'] = 'complete' if (all_arms_ok and pairs_ok and len(expected_pairs) > 0) else 'failed'

    with (cell_dir / 'receipt.json').open('w', encoding='utf-8') as fh:
        json.dump(receipt, fh, indent=1, sort_keys=True)
        fh.write('\n')

    print(
        json.dumps(
            {
                'source': source,
                'index': args.index,
                'status': receipt['status'],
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


def command_with_explicit_gaps(cmd: list[str], gaps_path: Path | str) -> list[str]:
    """Replace `--pathway-observations <obs>` in `cmd` with `--gaps <gaps_path>`."""
    out: list[str] = []
    skip = False
    replaced = False
    for tok in cmd:
        if skip:
            out.append(str(gaps_path))
            skip = False
            replaced = True
            continue
        if tok == '--pathway-observations':
            out.append('--gaps')
            skip = True
            continue
        out.append(tok)
    if not replaced:
        raise ValueError(f'Command does not contain --pathway-observations: {cmd}')
    return out


def run_g0(args) -> int:
    """Precheck G0 on Price DIAMOND cells (`--cells`, default `0 1`):
    For each cell and each switch state (`off`, `on`), run:
      (a) `gaps` arm command with `--pathway-observations`
      (b) the same command with `--gaps <derived gaps.jsonl>` instead of `--pathway-observations`
    Record the four SHA-256 digests and whether `a == b` for each switch state in `<out>/g0.json`.
    """
    plan = json.loads(Path(args.plan).read_text(encoding='utf-8'))
    indices = [int(x) for x in (getattr(args, 'cells', None) or [args.index] if getattr(args, 'index', None) is not None else [0, 1])]
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    scratch = Path(args.scratch)
    scratch.mkdir(parents=True, exist_ok=True)

    g0_cells: dict[str, dict] = {}
    all_ok = True

    for idx in indices:
        cell = next((c for c in plan['cells'] if c['index'] == idx), None)
        if cell is None:
            raise KeyError(f'Cell index {idx} not found in {args.plan}')
        asm = cell['assembly']
        cell_work = out_dir / f'cell-{idx}'
        cell_work.mkdir(parents=True, exist_ok=True)
        cell_rec: dict = {'index': idx, 'assembly': asm, 'states': {}}

        for state in ('off', 'on'):
            dir_a = cell_work / f'{state}-obs'
            dir_b = cell_work / f'{state}-gaps'
            dir_a.mkdir(parents=True, exist_ok=True)
            dir_b.mkdir(parents=True, exist_ok=True)
            scr_a = scratch / f'g0-{idx}-{state}-obs'
            scr_b = scratch / f'g0-{idx}-{state}-gaps'
            scr_a.mkdir(parents=True, exist_ok=True)
            scr_b.mkdir(parents=True, exist_ok=True)

            margs = argparse.Namespace(**vars(args))
            margs.source = 'context'
            cmd_a, out_a, _bound_a = command(margs, cell, state, dir_a, scr_a)
            with (dir_a / 'engine.log').open('w', encoding='utf-8') as log_a:
                rc_a = subprocess.run(cmd_a, stdout=log_a, stderr=subprocess.STDOUT, timeout=args.timeout).returncode
            derived_gaps = Path(str(out_a) + '.gaps.jsonl')
            sha_a = sha256_file(out_a) if (rc_a == 0 and out_a.is_file()) else None
            gaps_sha = sha256_file(derived_gaps) if derived_gaps.is_file() else None

            cmd_b_base, out_b, _bound_b = command(margs, cell, state, dir_b, scr_b)
            cmd_b = command_with_explicit_gaps(cmd_b_base, derived_gaps)
            rc_b = -1
            sha_b = None
            if rc_a == 0 and derived_gaps.is_file():
                with (dir_b / 'engine.log').open('w', encoding='utf-8') as log_b:
                    rc_b = subprocess.run(cmd_b, stdout=log_b, stderr=subprocess.STDOUT, timeout=args.timeout).returncode
                if rc_b == 0 and out_b.is_file():
                    sha_b = sha256_file(out_b)

            if out_a.is_file():
                out_a.unlink()
            if out_b.is_file():
                out_b.unlink()

            eq = bool(sha_a and sha_b and sha_a == sha_b)
            all_ok = all_ok and eq
            cell_rec['states'][state] = {
                'obs_returncode': rc_a,
                'gaps_returncode': rc_b,
                'obs_sha256': sha_a,
                'gaps_sha256': sha_b,
                'derived_gaps_sha256': gaps_sha,
                'equal': eq,
            }

        cell_rec['off_equal'] = cell_rec['states']['off']['equal']
        cell_rec['on_equal'] = cell_rec['states']['on']['equal']
        cell_rec['all_equal'] = cell_rec['off_equal'] and cell_rec['on_equal']
        g0_cells[str(idx)] = cell_rec

    report = {
        'schema': G0_SCHEMA,
        'cells': g0_cells,
        'all_equal': all_ok,
        'finished': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
    }
    g0_json_path = out_dir / 'g0.json' if out_dir.suffix != '.json' else out_dir
    g0_json_path.parent.mkdir(parents=True, exist_ok=True)
    g0_json_path.write_text(json.dumps(report, indent=1, sort_keys=True) + '\n', encoding='utf-8')
    print(json.dumps(report, sort_keys=True))
    return 0 if all_ok else 1


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('subcommand', nargs='?', choices=('cell', 'g0'), default='cell')
    p.add_argument('--g0', action='store_true', help='Run G0 precheck mode')
    p.add_argument('--source', choices=('context', 'contract'), default='context')
    p.add_argument('--plan', type=Path, required=True)
    p.add_argument('--index', type=int, default=None)
    p.add_argument('--cells', nargs='+', type=int, default=None, help='Cell indices for g0 mode (default: 0 1)')
    p.add_argument('--arms', nargs='+', default=None)
    p.add_argument('--layout', type=Path, required=True)
    p.add_argument('--reference', type=Path, required=True)
    p.add_argument('--jar', type=Path, required=True)
    p.add_argument('--inputs', type=Path, required=True)
    p.add_argument('--orthogroups', type=Path, default=None)
    p.add_argument('--pathway-groups', type=Path, default=None)
    p.add_argument('--reaction-graph', type=Path, required=True)
    p.add_argument('--reaction-aliases', type=Path, required=True)
    p.add_argument('--model', type=Path, default=None)
    p.add_argument('--model-gbdt', type=Path, default=None)
    p.add_argument('--layout-metadata', type=Path, default=None)
    p.add_argument('--manifest', type=Path, default=None)
    p.add_argument('--release-receipt', type=Path, default=None)
    p.add_argument('--protein-ids', type=Path, default=None)
    p.add_argument('--heap', default='24g')
    p.add_argument('--timeout', type=int, default=21600)
    p.add_argument('--scratch', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--feature-export', action='store_true', default=False)
    p.add_argument('--resume', action='store_true', default=False)
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if args.g0 or args.subcommand == 'g0':
        if args.cells is None:
            args.cells = [args.index] if args.index is not None else [0, 1]
        return run_g0(args)
    if args.index is None:
        parser.error('--index is required for cell runs')
    return run_cell(args)


if __name__ == '__main__':
    sys.exit(main())
