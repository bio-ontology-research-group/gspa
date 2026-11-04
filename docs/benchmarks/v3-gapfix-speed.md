# Speed of the gap-prior EC-namespace repair: cause and fix (outputs unchanged)

Date: 2026-11-04. Branch `agent/gapfix-speed` (from 9f40c468). Evidence: `benchmark/v3/results/gapfix-speed-v1/`
(`SHA256SUMS`; `identity.tsv`, `timing.tsv`, `main_runtime.tsv`, `summary.json`, all cell receipts, profile excerpt).
Code: `benchmark/v3/gapfix_speed/compare.py`, Shaheen wrapper `benchmark/v3/shaheen/gapfix-speed-submit.sh` (reuses
the gapfix-regression harness, `benchmark/v3/gapfix_regression/run_cell.py`, unchanged). Previous run:
`docs/benchmarks/v3-gapfix-regression.md`.

## Result

The repair (`--gap-prior-ec-namespace-fix`) no longer carries a large runtime or memory cost. Every integrated table
is byte-identical to the previous run, with the switch on and with it off, and the flag-off tables still equal the
release engine's. With the switch on, a dense genome now finishes faster than it did before the fix with the switch
off. Most of the remaining on/off difference is iterations that the repair really adds: the refinement loop now runs
six cheaper rounds instead of one.

## Where the time went

The guessed cause (a regular expression in `GapFillingPrior.matchId`, larger rescue lists) was not the main cost.
A profiled run of the CLEAN cell for GCF_000236665.1 (Shaheen job 15808468: flight recorder, GC log, thread dumps;
excerpt in `profile/profile-excerpt.txt`) showed:

- With the switch off, every dense cell converges at iteration 0. With the switch on, the boosted EC rows keep
  moving, so the loop runs all six iterations. The gap prior's own work per iteration takes seconds.
- Each iteration took 12 to 15 minutes on 18 M function keys. The main thread was always inside Groovy's
  dynamic-call relinking (`IndyInterface.fallback`), called from `PriorEngine.totalBoost`. Six prior classes pass
  through one dynamic call site, more than its cache holds, so the site was relinked on every call. The same happens
  once more when per-prior contributions are written out, so the flag-off run paid for it too.
- Garbage collection was not the bottleneck. The extra memory came from per-iteration copies of the 18 M-entry
  posterior map (stable snapshot, union key set) on top of G1 heap growth.

## Fix (no change to any computed value)

- `PriorEngine` and `IterativeRefiner` are statically compiled, so prior calls are ordinary interface calls.
- The convergence measure walks the two key sets in the same order as before without building their union.
- The stable snapshot keeps a reference instead of copying the map (the map is never changed after it is built).
- `matchId` uses a prefix check instead of a regular expression.

Spock tests compare the new refiner against a copy of the old algorithm, with exact equality on every double.
`./gradlew clean build` passes.

## Byte identity (integrated table SHA-256)

| Check | Cells | Identical |
|---|---:|---:|
| Switch on, new engine vs v1 switch on | 132 | 132 |
| Switch off, new engine vs v1 switch off | 132 | 132 |
| Switch off, new engine vs release engine | 132 | 132 |
| Controlled timing cells, on and off vs v1 | 6 | 6 |

Per claim set (22 genomes each: CLEAN, GraphEC, DeepProZyme, EnzBERT, MAPred, TopEC) all cells match;
see `identity.tsv`.

## Runtime and memory, controlled timing (one cell per exclusive node, off then on)

| Cell | Claims | Wall off → on, v1 (min) | Ratio v1 | Wall off → on, new (min) | Ratio new | Evidence integration on, v1 → new (min) | Peak memory on, v1 → new (GB) |
|---|---:|---|---:|---|---:|---|---|
| CLEAN, 85 | 18.3 M | 31.0 → 105.7 | 3.41 | 11.2 → 24.5 | 2.18 | 102.1 → 21.0 | 100.8 → 88.5 |
| GraphEC, 84 | 17.7 M | 29.9 → 106.7 | 3.57 | 10.9 → 24.3 | 2.23 | 103.3 → 21.0 | 100.9 → 82.3 |
| DeepProZyme, 70 | 11.5 M | 19.7 → 71.0 | 3.61 | 7.9 → 16.6 | 2.09 | 68.3 → 14.3 | 100.1 → 59.0 |
| EnzBERT, 44 | 0.35 M | 1.4 → 1.0 | 0.71 | 0.7 → 0.6 | 0.92 | 0.6 → 0.2 | 5.9 → 5.9 |
| MAPred, 22 | 54 k | 0.8 → 0.7 | 0.80 | 0.4 → 0.4 | 1.03 | 0.4 → 0.2 | 5.4 → 5.4 |
| TopEC, 0 | 3.5 k | 0.7 → 0.3 | 0.47 | 0.4 → 0.3 | 0.81 | 0.1 → 0.1 | 4.7 → 4.8 |

Peak memory is the process maximum resident set (`/usr/bin/time -v`). With the switch on it is now within a few GB of
the switch-off run and close to the v1 switch-off peak (`timing.tsv`). Values are
from single runs on one node each.

## Runtime, all 132 cells

| Claim set | Median on/off, v1 | Median on/off, new | Total off → on, v1 (h) | Total off → on, new (h) | Median memory on/off, v1 | Median memory on/off, new |
|---|---:|---:|---|---|---:|---:|
| CLEAN | 3.54 | 2.20 | 17.6 → 57.4 | 6.3 → 13.5 | 1.24 | 0.99 |
| GraphEC | 3.56 | 2.29 | 17.0 → 57.9 | 6.1 → 13.5 | 1.17 | 0.99 |
| DeepProZyme | 3.42 | 2.28 | 9.6 → 31.5 | 3.5 → 7.9 | 1.37 | 1.00 |
| EnzBERT | 2.15 | 1.50 | 0.56 → 1.14 | 0.32 → 0.47 | 1.03 | 0.98 |
| MAPred | 1.36 | 1.07 | 0.26 → 0.34 | 0.20 → 0.21 | 1.02 | 1.04 |
| TopEC | 1.10 | 0.94 | 0.14 → 0.15 | 0.15 → 0.14 | 1.02 | 1.02 |

The v1 main run shared each node between two cells. Here every dense cell had its own node and the small cells were
packed, so absolute totals are not strictly comparable between the runs. The controlled table above carries the
runtime comparison.

## Limits

- The remaining on/off ratio of about 2.2 on dense cells is the number of refinement iterations, which the repair
  changes on purpose. Removing it would change outputs and was out of scope.
- The other prior set-up steps still scan all function keys every iteration (about 1 minute per iteration on dense
  cells). This was not changed.
- Two `EggNogContractSpec` cases fail on a fresh checkout because `.gitignore` (`*.log`) excludes their fixture
  `execution.log` files. This was already the case before this change. The build was run with those fixtures present.
