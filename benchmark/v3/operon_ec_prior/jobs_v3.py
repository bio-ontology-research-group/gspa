#!/usr/bin/env python3
"""Generate round-3 task lists for the operon EC prior benchmark (plan benchmark/v3/results/operon-ec-prior-v3/PLAN.md)."""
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

from operon_ec_prior.jobs_v2 import read_cells, write_tasks  # noqa: E402

SEED = 20261104
CLAIM_SETS = ('diamond', 'clean', 'dpz', 'enzbert', 'graphec', 'mapred', 'topec')
MARGINS = ('0.25', '0.5', '1', '2', '4', 'inf')
SELECTION_ARMS = ('a', *(f'x_bp5k_1.5_m{m}' for m in MARGINS))


def price_genome_splits(reg: dict) -> tuple[set[str], set[str]]:
    sel: set[str] = set()
    test: set[str] = set()
    for loc in (reg.get('loci') or {}).values():
        if loc.get('group') == 'price':
            if loc.get('split') == 'calibration':
                sel.add(loc['genome'])
            elif loc.get('split') == 'test':
                test.add(loc['genome'])
    for g, info in (reg.get('genomes') or {}).items():
        if isinstance(info, dict) and info.get('group') == 'price':
            if info.get('split') == 'calibration':
                sel.add(g)
            elif info.get('split') == 'test':
                test.add(g)
    return sel, test


def split_price_cells(v1_jobs_dir: Path, reg: dict) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    sel_genomes, test_genomes = price_genome_splits(reg)
    if len(sel_genomes) != 7 or len(test_genomes) != 15 or (sel_genomes & test_genomes):
        raise AssertionError(
            f'expected 7 selection and 15 disjoint test Price genomes, got {len(sel_genomes)} and {len(test_genomes)}'
        )
    all_cells = read_cells(v1_jobs_dir)
    cs_set = set(CLAIM_SETS)
    sel_cells = [(g, cs) for g, cs in all_cells if g in sel_genomes and cs in cs_set]
    test_cells = [(g, cs) for g, cs in all_cells if g in test_genomes and cs in cs_set]
    if len(sel_cells) != 49 or len(test_cells) != 105:
        raise AssertionError(
            f'expected 49 selection cells and 105 test cells, got {len(sel_cells)} and {len(test_cells)}'
        )
    return sel_cells, test_cells


def test_arms_for_margin(margin: str) -> list[str]:
    if margin not in MARGINS:
        raise ValueError(f'unknown margin {margin!r}; expected one of {MARGINS}')
    raw = [
        'a',
        'ashuf',
        'noopx',
        'x_bp5k_1.5_minf',
        f'x_bp5k_1.5_m{margin}',
        f'xshuf_bp5k_1.5_m{margin}',
        f'xrand_bp5k_1.5_m{margin}',
    ]
    return list(dict.fromkeys(raw))


def _deal_whole_cells(cells: list[tuple[str, str]], arms: tuple[str, ...] | list[str], nodes: int,
                      out: Path, prefix: str) -> int:
    if nodes < 1:
        raise ValueError(f'nodes must be >= 1, got {nodes}')
    if not arms or arms[0] != 'a':
        raise ValueError(f'first arm of each cell must be "a", got {arms!r}')
    shuffled = list(cells)
    random.Random(SEED).shuffle(shuffled)
    buckets: list[list[tuple[str, str, str]]] = [[] for _ in range(nodes)]
    for i, (g, cs) in enumerate(shuffled):
        b = buckets[i % nodes]
        for arm in arms:
            b.append((g, cs, arm))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for i, b in enumerate(buckets):
        write_tasks(out / f'{prefix}_{i:02d}.tsv', b)
    return sum(len(b) for b in buckets)


def build_selection_jobs(v1_jobs_dir: Path, reg: dict, out: Path, nodes: int = 7) -> dict:
    sel_cells, test_cells = split_price_cells(v1_jobs_dir, reg)
    arms = list(SELECTION_ARMS)
    n_tasks = _deal_whole_cells(sel_cells, arms, nodes, out, 'sel')
    return {
        'mode': 'selection',
        'selection_cells': len(sel_cells),
        'test_cells': len(test_cells),
        'cells': len(sel_cells),
        'arms': len(arms),
        'arm_names': arms,
        'tasks': n_tasks,
        'nodes': nodes,
    }


def build_test_jobs(v1_jobs_dir: Path, reg: dict, choice_path: Path, out: Path, nodes: int = 15) -> dict:
    sel_cells, test_cells = split_price_cells(v1_jobs_dir, reg)
    ch = json.loads(Path(choice_path).read_text())
    margin = str(ch['margin'])
    arms = test_arms_for_margin(margin)
    n_tasks = _deal_whole_cells(test_cells, arms, nodes, out, 'test')
    return {
        'mode': 'test',
        'margin': margin,
        'selection_cells': len(sel_cells),
        'test_cells': len(test_cells),
        'cells': len(test_cells),
        'arms': len(arms),
        'arm_names': arms,
        'tasks': n_tasks,
        'nodes': nodes,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('subcommand', nargs='?', choices=('selection', 'test'))
    ap.add_argument('--mode', dest='mode_flag', choices=('selection', 'test'))
    ap.add_argument('--registry', type=Path, required=True, help='loci.json registry')
    ap.add_argument('--cells-from', type=Path, required=True, help='v1 jobs directory containing a_*.tsv')
    ap.add_argument('--choice', type=Path, help='parameter_choice_v3.json (required for test)')
    ap.add_argument('--nodes', type=int, default=None)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args(argv)

    mode = args.subcommand or args.mode_flag
    if mode not in ('selection', 'test'):
        print('must specify subcommand selection or test', file=sys.stderr)
        return 2

    reg = json.loads(args.registry.read_text())
    if mode == 'selection':
        nodes = args.nodes if args.nodes is not None else 7
        summary = build_selection_jobs(args.cells_from, reg, args.out, nodes=nodes)
    else:
        if args.choice is None or not args.choice.is_file():
            print('refusing: test job generation requires --choice FILE', file=sys.stderr)
            return 2
        nodes = args.nodes if args.nodes is not None else 15
        summary = build_test_jobs(args.cells_from, reg, args.choice, args.out, nodes=nodes)

    print(json.dumps(summary))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
