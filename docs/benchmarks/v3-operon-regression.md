# Full-pipeline regression of operon support for enzyme numbers (operon off versus on, gap fix on in both)

Date: 2026-11-05. Frozen plan: `benchmark/v3/results/operon-regression-v1/PLAN.md` (SHA-256 of the text before
"Deviations" `e4b336a3…` in `PLAN.sha256`, recorded before any arm ran; two dated deviations, a staging repair and an
added timing table, none changes a measure or the rule). Evidence: `benchmark/v3/results/operon-regression-v1/`
(`SHA256SUMS`; per-cell receipts and operon reports under `cells/`, `timing/`, `cohort/`, `routes/`, evaluator output
under `evaluation/`). Code: `benchmark/v3/operon_regression/` (reuses `benchmark/v3/gapfix_regression/`), tests
`benchmark/v3/tests/test_operon_regression.py`, Shaheen wrappers `benchmark/v3/shaheen/operon-regression*`. Raw
outputs on Shaheen under `/scratch/project/k10018/gspa-v3/out/operon-regression-v1/`. Model:
`v3-gapfix-regression.md`. Operon rounds: `v3-operon-ec-prior.md`, `-v2.md`, `-v3.md`.

## Recommendation

**Default on.** Every condition of the frozen rule holds. Switched on, operon support changes no labelled
outcome on the cohort and no GO call anywhere, loses no call, and moves labelled enzymes on the Price genomes 36 times
for the better and 5 times for the worse; most of the movement is on the Fitness Browser loci the prior was developed
on, and the independent label sets alone give 8 against 1. Its cost is small. One limit belongs in the release
note: on the dense, unfiltered predictor matrices (CLEAN, GraphEC, DeepProZyme) the unlimited margin blocks every
candidate, so the prior does nothing there while still costing a little time.

## What was run

| Item | Value |
|---|---|
| Base engine (`rel`) | development/v3.0.0 2aa14f81 (gap-prior repair and GO-image boost on by default), the default-on jar `65f8bb20…` |
| Candidate engine (`off`, `on`) | branch agent/operon-regression 827673b2 = 2aa14f81 + agent/operon-ec-prior; jar `ff07c25f…`; `./gradlew --max-workers=2 clean build` passes (1,680 tests, 0 failures) |
| `on` | `--operon-ec-prior --operon-ec-window bp --operon-ec-window-bp 5000 --operon-ec-weight 1.5 --operon-ec-competition exclusive --operon-ec-competition-margin Infinity` (cohort and route R3: the same as workflow keys) |
| Price | 22 genomes x 6 enzyme predictors, full published matrices (132 cells), plus 22 DIAMOND Swiss-Prot contract cells; release `gaps` configuration with each genome's gapsmith pathway observation |
| Cohort | 18 genomes, one joint CLI batch with cohort inference, contract-3 logistic model, gapsmith gaps; homology and DIAMOND claim sets |
| Labels | EC: Price-148, Price Swiss-Prot, cohort Swiss-Prot (independent); Fitness Browser reannotations (used to develop the prior, reported separately); GO: cohort experimental; negatives: operon registry |
| Compute | Shaheen: 72 Price jobs, 2 contract, 1 cohort, 6 exclusive timing, 1 routes; 0 failed cells |

## M1. Flag off reproduces the base

| Set | Compared | Identical |
|---|---|---:|
| Price context cells, `off` vs `rel` (integrated table SHA-256) | 132 | 132 |
| Price contract cells, `off` vs `rel` | 22 | 22 |
| Price, `off` and `rel` vs the go-boost run's flag-on table | 154 | 154 / 154 |
| Cohort, `off` vs `rel`, every per-genome file (2 claim sets x 18 genomes) | 36 | 36 |

## M2. Labelled EC pairs, operon off → on

Indicators and test as in the gap-prior regression (call at 0.5, protein top-1, top gene for the EC; mixed = harmed;
one-sided exact sign test).

| Slice | Pairs | Improved | Harmed | p (improve) | p (harm) | Call + / − | Top-1 + / − | Top gene + / − |
|---|---:|---:|---:|---:|---:|---|---|---|
| All label sets | 6,473 | 36 | 5 | 3.9e-07 | 1.00 | 18 / 0 | 16 / 0 | 10 / 5 |
| Independent label sets | 1,972 | 8 | 1 | 0.020 | 1.00 | 3 / 0 | 5 / 0 | 4 / 1 |
| Fitness Browser (development set of the prior) | 4,501 | 28 | 4 | 9.7e-06 | 1.00 | 15 / 0 | 11 / 0 | 6 / 4 |
| Price-148 | 1,057 | 7 | 1 | 0.035 | 1.00 | 3 / 0 | 5 / 0 | 3 / 1 |
| Price Swiss-Prot | 245 | 1 | 0 | 0.50 | 1 | 0 / 0 | 0 / 0 | 1 / 0 |
| Cohort Swiss-Prot | 670 | 0 | 0 | 1 | 1 | 0 / 0 | 0 / 0 | 0 / 0 |

| Claim set | Pairs | Improved | Harmed | p (improve) | p (harm) |
|---|---:|---:|---:|---:|---:|
| CLEAN | 829 | 0 | 0 | 1 | 1 |
| GraphEC | 829 | 0 | 0 | 1 | 1 |
| DeepProZyme | 829 | 0 | 0 | 1 | 1 |
| MAPred | 829 | 20 | 1 | 1.0e-05 | 1.00 |
| EnzBERT | 829 | 4 | 2 | 0.34 | 0.89 |
| TopEC | 829 | 5 | 0 | 0.031 | 1 |
| DIAMOND (Price contract) | 829 | 7 | 2 | 0.090 | 0.98 |
| Cohort, homology claims | 335 | 0 | 0 | 1 | 1 |
| Cohort, DIAMOND claims | 335 | 0 | 0 | 1 | 1 |

Genomes with discordant pairs: 17, of which 13 net positive, 2 net negative and 2 balanced (`evaluation/tables.md`, section 2).

## M3. Harm and cost

Every harmed pair (each lost only the top gene for its EC; none lost a call or a protein top-1):

| Label set | Claim set | Genome | Protein | EC | Score off → on |
|---|---|---|---|---|---|
| Fitness Browser | MAPred | GCF_000016065.1 | WP_011864940.1 | 1.5.1.2 | 0.572 → 0.572 |
| Fitness Browser | EnzBERT | GCF_000203935.1 | WP_011715966.1 | 1.5.5.2 | 0.081 → 0.081 |
| Fitness Browser | EnzBERT | GCF_001633105.1 | WP_063460716.1 | 1.5.5.2 | 0.082 → 0.082 |
| Fitness Browser | DIAMOND | GCF_000236665.1 | WP_014235632.1 | 6.4.1.3 | 0.509 → 0.509 |
| Price-148 | DIAMOND | GCF_001625455.1 | WP_063341556.1 | 1.2.1.26 | 0.308 → 0.308 |

Calls at 0.5 per claim set (all cells):

| Claim set | Cells | Unconfirmed EC calls created on labelled proteins | EC calls off → on | EC gained | EC lost | GO gained | GO lost | Changed EC rows |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| CLEAN | 22 | 0 | 23,812 → 23,812 | 0 | 0 | 0 | 0 | 0 |
| GraphEC | 22 | 0 | 26,071 → 26,071 | 0 | 0 | 0 | 0 | 0 |
| DeepProZyme | 22 | 0 | 29,738 → 29,738 | 0 | 0 | 0 | 0 | 0 |
| MAPred | 22 | 0 | 58,059 → 58,208 | 149 | 0 | 0 | 0 | 2,141 |
| EnzBERT | 22 | 0 | 28,154 → 28,190 | 36 | 0 | 0 | 0 | 1,744 |
| TopEC | 22 | 4 | 44,394 → 44,654 | 260 | 0 | 0 | 0 | 1,150 |
| DIAMOND (Price contract) | 22 | 0 | 1,158 → 1,293 | 135 | 0 | 0 | 0 | 157 |
| Cohort, each claim set | 18 | 0 | 654 → 713 | 59 | 0 | 0 | 0 | 88 |

Experimental negatives: 1 registered (a GOA NOT row), 2 cell observations, 0 gain a call (no power).

Why the three dense predictors are untouched (operon reports, `cells/*/…operon-ec-prior.json`):

| Cell | Claim set | Anchored candidates | Blocked by a competitor | Boosted |
|---|---|---:|---:|---:|
| context-85 | CLEAN | 38,236 | 38,236 | 0 |
| context-84 | GraphEC | 2,211 | 2,211 | 0 |
| context-70 | DeepProZyme | 46,223 | 46,223 | 0 |
| context-22 | MAPred | 1,027 | 941 | 86 |
| context-0 | TopEC | 110 | 70 | 40 |
| contract-5 | DIAMOND | 11 | 7 | 4 |

## M4. GO

| Claim set | Experimental GO pairs | Call off → on | Calls gained / lost | Top-1 off → on | Top-1 gained / lost |
|---|---:|---|---|---|---|
| Cohort, homology claims | 755 | 31 → 31 | 0 / 0 | 201 → 201 | 0 / 0 |
| Cohort, DIAMOND claims | 755 | 31 → 31 | 0 / 0 | 201 → 201 | 0 / 0 |

No GO row changes in any claim set: the operon branch reads and writes EC keys only.

## M5. Runtime and memory

Main run (cells packed by memory), paired ratio on/off:

| Claim set | Cells | Median wall ratio (range) | Total wall off → on (h) | Median peak-memory ratio (range) |
|---|---:|---|---|---|
| CLEAN | 22 | 1.00 (0.92–1.10) | 13.7 → 13.9 | 0.99 (0.88–1.09) |
| GraphEC | 22 | 1.03 (0.95–1.12) | 13.8 → 14.1 | 1.01 (0.90–1.16) |
| DeepProZyme | 22 | 1.04 (0.95–1.14) | 7.8 → 8.1 | 0.99 (0.84–1.09) |
| MAPred | 22 | 1.16 (1.03–1.29) | 0.22 → 0.25 | 1.01 (0.82–1.14) |
| EnzBERT | 22 | 1.14 (0.99–1.77) | 0.47 → 0.54 | 1.00 (0.93–1.13) |
| TopEC | 22 | 1.22 (1.01–1.36) | 0.14 → 0.17 | 1.00 (0.92–1.41) |
| DIAMOND | 22 | 1.08 (0.76–1.19) | 0.28 → 0.29 | 1.01 (0.83–1.15) |
| All Price cells | 154 | 1.08 (0.76–1.77) | 36.4 → 37.4 | 1.01 (0.82–1.41) |
| Cohort batch, homology / DIAMOND | 1 / 1 | 1.01 / 1.02 | 252 → 255 s / 291 → 297 s | 0.73 / 1.00 |

Controlled timing (one cell per exclusive node, off then on):

| Cell | Claim set | Wall off → on (s) | Ratio | Peak memory off → on (GB) |
|---|---|---|---:|---|
| 0 | TopEC | 20 → 20 | 1.00 | 5.2 → 5.5 |
| 22 | MAPred | 27 → 32 | 1.17 | 6.1 → 5.6 |
| 44 | EnzBERT | 37 → 62 | 1.70 | 6.3 → 6.2 |
| 70 | DeepProZyme | 1,080 → 1,044 | 0.97 | 60.5 → 63.6 |
| 84 | GraphEC | 1,529 → 1,722 | 1.13 | 86.7 → 90.6 |
| 85 | CLEAN | 1,586 → 1,678 | 1.06 | 84.6 → 92.0 |

## M6. Routes (operon on)

| Check | Genomes | Table identical | Ledger identical (times excluded) |
|---|---|---|---|
| R1 single CLI vs one-genome CLI batch | 2 Price DIAMOND genomes | 2 / 2 | 2 / 2 |
| R3 workflow keys (margin as the string "Infinity") vs CLI flags | 1 | 1 / 1 | 1 / 1 |

## Verdict against the frozen rule

| Condition (default on needs all) | Result |
|---|---|
| 1. Off reproduces the base (and the go-boost flag-on tables) | pass (154 Price cells, 36 cohort genome runs; 154 / 154 against go-boost) |
| 2. Routes agree, no failure | pass |
| 3. All label sets pooled: improved > harmed, p ≤ 0.05 | pass (36 vs 5, p = 3.9e-07) |
| 4. No significant harm in the independent pool, any claim set, label set or group | pass (largest: EnzBERT 4 vs 2, p (harm) = 0.89) |
| 5. No experimental GO label lost on balance; no negative gains a call | pass (GO unchanged; 0 of 1 negative) |
| 6. Unconfirmed calls created ≤ net improved | pass (4 ≤ 31) |
| 7. Median wall-time and peak-memory ratio ≤ 1.20 over Price cells | pass (1.08 and 1.01) |

Outcome under the rule: **default on**.

## What this shows

In the full pipeline, with the gap repair already on, operon support behaves as the held-out rounds predicted: it
adds enzyme calls and top answers on labelled proteins, takes away no call, and its only harm is the top gene for an
EC moving to another gene five times. The gain is concentrated on the Fitness Browser loci the prior was developed
on; on the independent label sets it is small (8 against 1) but in the same direction, and the cohort genomes, which
carry only homology or DIAMOND claims, are unchanged.

The prior works only where a protein has few competing EC candidates. With the unlimited margin, any anchored
competitor blocks the boost; the full CLEAN, GraphEC and DeepProZyme matrices give almost every protein thousands of
EC candidates, so every anchored candidate has an anchored competitor and nothing is boosted. Rounds 2 and 3 filtered
those predictors to ten ECs per protein, which is why they showed gains there. For users of these dense predictors
the default changes no output; it costs between 0 and 13 % more wall time on a dense cell (median 1.00 to 1.04 in the
main run), spent on the competition check.

## Limits

- Labelled pairs that move are few (41 of 6,473); per claim set and per genome the counts are small.
- 32 of the 41 discordant pairs are on the Fitness Browser loci used to develop the prior; the independent result
  (8 vs 1) carries the regression claim on its own only weakly.
- The negative check has no power (one registered negative).
- Small-cell timing ratios are noisy (EnzBERT cell 44: 37 → 62 s); the controlled dense cells carry the runtime
  conclusion.
- Pre-existing repository issue found while building the merged branch: `*.log` in `.gitignore` hides the EggNOG test
  fixtures `gspa-predictors/src/test/resources/observed-output/eggnog/v{2,3}/execution.log`, so a fresh worktree fails
  two `EggNogContractSpec` tests until they are copied in; not fixed here.

## Reproduction

| Step | Command / file |
|---|---|
| Engine | branch agent/operon-regression 827673b2; `./gradlew --max-workers=2 clean build`; `:gspa-cli:shadowJar` |
| Protein ids, runs, routes | `operon-regression-submit.sh JAR_SHA BASE_JAR_SHA protein-ids / contract / routes / main / cohort / timing` (jobs 15828664, 15828677–79, 15828733–15828828) |
| Identity, evaluation | parts `goboost-identity` (15830560), `evaluate` (15830561); `operon_regression/{goboost_identity,evaluate}.py` |
| Tests | `PYTHONPATH=benchmark/v3 python -m unittest discover -s benchmark/v3/tests -p 'test_*regression*.py'` (19) |

## Switched on by default (2026-11-05)

On branch `agent/operon-default-on`, the regression's `on` arm is now the engine and workflow default (`--operon-ec-prior --operon-ec-window bp --operon-ec-window-bp 5000 --operon-ec-weight 1.5 --operon-ec-competition exclusive --operon-ec-competition-margin Infinity`; workflow keys `operonEcPrior: true`, `operonEcWindow: "bp"`, `operonEcWindowBp: 5000`, `operonEcWeight: 1.5`, `operonEcCompetition: "exclusive"`, `operonEcCompetitionMargin: "Infinity"`). Runs without a genome layout skip `<out>.operon-ec-prior.json` and the operon ledger note so layout-free outputs remain byte-identical to the previous default. Off switch: `--no-operon-ec-prior` or workflow key `operonEcPrior: false` (`OperonDefaultOnIdentitySpec`, `benchmark/v3/shaheen/operon-default-on-check.sbatch`).
