#!/usr/bin/env python3
"""Generate round-2 task lists for the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v2/PLAN.md)."""
from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))
from operon_ec_prior.run_cell import all_arms_v2  # noqa: E402

SEED = 20261104
DRYRUN_ARMS = (
    'noop', 'noopx', 'noopr', 'b_bp5k_1.5',
    'x_bp5k_1.5_m1', 'r_bp5k_1.5_m1', 'x_op_1.0_minf', 'r_op_1.0_minf',
    'xshuf_bp5k_1.5_m1', 'xrand_bp5k_1.5_m1', 'rshuf_bp5k_1.5_m1', 'rrand_bp5k_1.5_m1',
)


def read_cells(v1_jobs_dir: Path) -> list[tuple[str, str]]:
    cells: set[tuple[str, str]] = set()
    for p in sorted(Path(v1_jobs_dir).glob('a_*.tsv')):
        for line in p.read_text().splitlines():
            if not line.strip():
                continue
            g, cs, arm = line.split('\t') if '\t' in line else line.split()
            if arm != 'a':
                raise ValueError(f'expected third column "a" in {p}, got {arm!r}')
            cells.add((g, cs))
    if not cells:
        raise ValueError(f'no a_*.tsv cells found in {v1_jobs_dir}')
    return sorted(cells, key=lambda c: (c[1], c[0]))


def write_tasks(path: Path, tasks: list[tuple[str, str, str]]) -> None:
    path.write_text(''.join(f'{g}\t{cs}\t{arm}\n' for g, cs, arm in tasks))


def build_jobs(v1_jobs_dir: Path, out: Path, nodes: int = 36, dryrun_cell: str | None = None,
               a_shards: int = 4) -> dict:
    cells = read_cells(v1_jobs_dir)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)

    a_buckets: list[list[tuple[str, str, str]]] = [[] for _ in range(a_shards)]
    for i, (g, cs) in enumerate(cells):
        a_buckets[i % a_shards].append((g, cs, 'a'))
    for i, b in enumerate(a_buckets):
        write_tasks(out / f'a_{i}.tsv', b)

    non_a_arms = [arm for arm in all_arms_v2() if arm != 'a']
    p2_tasks = [(g, cs, arm) for g, cs in cells for arm in non_a_arms]
    random.Random(SEED).shuffle(p2_tasks)
    p2_buckets: list[list[tuple[str, str, str]]] = [[] for _ in range(nodes)]
    for i, t in enumerate(p2_tasks):
        p2_buckets[i % nodes].append(t)
    for i, b in enumerate(p2_buckets):
        write_tasks(out / f'p2_{i:02d}.tsv', b)

    if dryrun_cell is None:
        dg, dcs = ('GCA_000007005.1', 'diamond') if ('GCA_000007005.1', 'diamond') in cells else cells[0]
    else:
        p1, p2 = dryrun_cell.split(':', 1)
        if (p1, p2) in cells or (p2, p1) not in cells:
            dg, dcs = p1, p2
        else:
            dg, dcs = p2, p1

    write_tasks(out / 'dryrun_a.tsv', [(dg, dcs, 'a')])
    write_tasks(out / 'dryrun.tsv', [(dg, dcs, 'a'), *((dg, dcs, arm) for arm in DRYRUN_ARMS)])

    summary = {
        'cells': len(cells),
        'a_shards': a_shards,
        'a_tasks': len(cells),
        'p2_nodes': nodes,
        'p2_arms': len(non_a_arms),
        'p2_tasks': len(p2_tasks),
        'dryrun_cell': f'{dg}:{dcs}',
        'dryrun_a_tasks': 1,
        'dryrun_tasks': 1 + len(DRYRUN_ARMS),
    }
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--cells-from', type=Path, required=True, help='v1 jobs directory containing a_*.tsv')
    ap.add_argument('--nodes', type=int, default=36)
    ap.add_argument('--dryrun-cell', default=None, help='GENOME:CLAIMSET for dryrun_a.tsv and dryrun.tsv')
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args(argv)
    summary = build_jobs(args.cells_from, args.out, nodes=args.nodes, dryrun_cell=args.dryrun_cell)
    print(json.dumps(summary))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
