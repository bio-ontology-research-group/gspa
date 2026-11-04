# Gap prior with the EC-namespace repair: also boosting the GO image of a rescued EC row

Date: 2026-11-05. Frozen plan: `benchmark/v3/results/gapfix-go-boost-v1/PLAN.md` (`PLAN.sha256` `1f13ff66…`;
three dated deviations appended, none changes the rule or a measure). Evidence: `benchmark/v3/results/gapfix-go-boost-v1/`
(`SHA256SUMS`; receipts and pair files under `cells/` and `cohort/`, evaluator output under `evaluation/vs-off` and
`evaluation/vs-v1-on`, `calls_go_ec.tsv`, `identity.tsv`, `timing.tsv`, `go_image_diag.tsv`). Code: rule in
`GapFillingPrior` (branch `agent/gapfix-go-boost`), comparison `benchmark/v3/gapfix_go_boost/`, Shaheen wrapper
`benchmark/v3/shaheen/gapfix-go-boost-submit.sh`, evaluator `benchmark/v3/gapfix_regression/evaluate.py` (unchanged).
Previous runs: `v3-gapfix-regression.md` (v1), `v3-gapfix-speed.md`.

## Result

The GO image rule gives back almost all of the GO calls the repair had taken away. It keeps every EC gain and every
labelled EC outcome, and it costs no runtime.
- The experimental cohort GO call that v1 lost is called again; no experimental GO call is lost against flag off.
- The two experimental GO top-1 gains of v1 are gone. The protein's GO top-1 is back to its flag-off state.
- A small remainder of GO calls stays lost. None of them is the GO image of an EC call gained on the same protein,
  so this rule cannot reach them.
- A few GO calls are new compared with both flag off and v1. They are all GO images of gained EC calls.

## Rule

With `--gap-prior-ec-namespace-fix` on, when the targeted rescue boosts an EC row `P|EC|e`, every existing GO row
`P|GO|g` with `g` in ec2go(`e`) also gets the rescue boost.
- **Mapping:** the pipeline `ec2go.txt` (GO release 2026-03-25, SHA-256 `98ca99f8…`), the file the row-11 and v1 runs
  used.
- **Boost:** the same rule as the EC row, evaluated on the GO row: `max(1.15*mag, 0.14 - L)`, times the same context
  factor.
- **Combination:** boosts combine by maximum, never by sum.
- Flag off is unchanged. There is no new switch.

## (a) Flag off identical to release, and the enzyme predictors

Integrated-table SHA-256 per cell:

| Claim set | Cells | Off = release | Off = v1 off | On = v1 on |
|---|---:|---:|---:|---:|
| CLEAN | 22 | 22 | 22 | 22 |
| GraphEC | 22 | 22 | 22 | 22 |
| DeepProZyme | 22 | 22 | 22 | 22 |
| MAPred | 22 | 22 | 22 | 22 |
| EnzBERT | 22 | 22 | 22 | 22 |
| TopEC | 22 | 22 | 22 | 22 |
| DIAMOND (Price contract) | 22 | 22 | 22 | 0 |

The six enzyme predictors emit no GO rows, so the rule cannot touch them: their flag-on tables are byte-identical to
v1. Cohort: off equals rel for all 18 genomes in both claim sets (`cohort/*/cohort_compare.json`).

## (b) Labelled EC outcomes

Same labels, indicators and classification as v1. Sign tests are one-sided exact tests on discordant pairs.

| Comparison | Slice | Pairs | Improved | Harmed | p (improve) | p (harm) |
|---|---|---:|---:|---:|---:|---:|
| new on vs flag off | all | 1,972 | 13 | 5 | 0.048 | 0.98 |
| new on vs flag off | Price | 1,302 | 9 | 1 | 0.011 | 1.00 |
| new on vs flag off | Cohort (both claim sets) | 670 | 4 | 4 | 0.64 | 0.64 |
| new on vs v1 on | all | 1,972 | 0 | 0 | 1 | 1 |

New on and v1 on give identical outcomes on every labelled EC pair. The Price pool has 1,302 pairs instead of v1's
1,488 because the DIAMOND learned arm was not rerun (plan, deviation 1). The five harmed pairs are the same as in v1
(`evaluation/vs-off/harmed_pairs.tsv`).

## (c) GO calls

Cohort experimental GO labels (755 pairs per claim set; both claim sets identical):

| Comparison | GO calls at 0.5, before → after | Gained | Lost | GO top-1, before → after | Top-1 gained | Top-1 lost |
|---|---|---:|---:|---|---:|---:|
| new on vs flag off | 31 → 31 | 0 | 0 | 201 → 201 | 0 | 0 |
| new on vs v1 on | 30 → 31 | 1 | 0 | 203 → 201 | 0 | 2 |

- The regained call is CAL34427.1, GO:0019171.
- The two lost top-1 positions are AAK78442.1, GO:0006633 and GO:0050343. Their own scores never change (0.317).
  In v1 they became top-1 only because the protein's GO:0004318 fell from 0.527 to 0.317 when its rescue moved to EC
  1.3.1.9. GO:0004318 is the ec2go image of 1.3.1.9, and the rule restores it to 0.527, the flag-off state.

Genome-wide calls at 0.5 (sums over genomes; cohort per claim set). "Restored" means lost in v1 on and called in new
on. "Added" means called in new on but in neither flag off nor v1 on.

| Claim set | Genomes | GO lost, v1 on vs off | GO lost, new on vs off | Restored | Still lost | Lost only in new | GO added | EC gained, v1 | EC gained, new |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| DIAMOND (Price) | 22 | 228 | 13 | 215 | 13 | 0 | 5 | 354 | 354 |
| Cohort, homology claims | 18 | 86 | 6 | 80 | 6 | 0 | 9 | 119 | 119 |
| Cohort, DIAMOND claims | 18 | 86 | 6 | 80 | 6 | 0 | 9 | 119 | 119 |
| CLEAN, GraphEC, DeepProZyme, MAPred, EnzBERT, TopEC | 22 each | 0 | 0 | 0 | 0 | 0 | 0 | 122 / 235 / 445 / 483 / 81 / 227 | same |

Diagnostic (`go_image_diag.tsv`, plan deviation 3):

| Claim set | Still lost: GO image of a gained EC | Still lost: not an image | Added: GO image of a gained EC | Added: not an image |
|---|---:|---:|---:|---:|
| DIAMOND (Price) | 0 | 13 | 5 | 0 |
| Cohort, each claim set | 0 | 6 | 9 | 0 |

The remaining lost GO calls are not GO renderings of the new EC calls. They are GO rows whose gap rescue now goes to
an EC row of a different function or protein. The GO image rule leaves such rows alone, because the rescue still
boosts one candidate per gap. The added GO calls are unconfirmed; none falls on an experimental GO label.

## (d) Runtime and memory

Controlled timing (one cell per exclusive node, off then on) against the speed-fix run:

| Cell | Claims | Wall off → on, speed fix (min) | Wall off → on, GO boost (min) | Ratio speed fix → GO boost | Peak memory on, speed fix → GO boost (GB) |
|---|---:|---|---|---|---|
| CLEAN, 85 | 18.3 M | 11.2 → 24.5 | 11.3 → 26.7 | 2.18 → 2.38 | 88.5 → 87.3 |
| GraphEC, 84 | 17.7 M | 10.9 → 24.3 | 11.3 → 25.2 | 2.23 → 2.24 | 82.3 → 80.9 |
| DeepProZyme, 70 | 11.5 M | 7.9 → 16.6 | 7.6 → 17.7 | 2.09 → 2.34 | 59.0 → 60.9 |
| EnzBERT, 44 | 0.35 M | 0.7 → 0.6 | 0.6 → 0.6 | 0.92 → 0.94 | 5.9 → 6.1 |
| MAPred, 22 | 54 k | 0.4 → 0.4 | 0.4 → 0.4 | 1.03 → 1.02 | 5.4 → 5.6 |
| TopEC, 0 | 3.5 k | 0.4 → 0.3 | 0.3 → 0.3 | 0.81 → 0.94 | 4.8 → 4.9 |

Median on/off wall-time ratio over all cells, reference run → this run:

| Claim set | Wall ratio | Memory ratio |
|---|---|---|
| CLEAN | 2.20 → 2.19 | 0.99 → 1.00 |
| GraphEC | 2.29 → 2.25 | 0.99 → 1.01 |
| DeepProZyme | 2.28 → 2.31 | 1.00 → 0.98 |
| EnzBERT | 1.50 → 1.52 | 0.98 → 1.01 |
| MAPred | 1.07 → 1.08 | 1.04 → 1.05 |
| TopEC | 0.94 → 0.88 | 1.02 → 1.03 |
| DIAMOND, reference v1 | 0.94 → 0.97 | 0.98 → 0.99 |

The enzyme-predictor tables are byte-identical to the speed-fix run's, so the GO image rule does no work there.
Their timing differences are node-to-node variation from single runs.

## Limits

- The GO side of Price has no experimental labels. Only call counts are compared there; the experimental check is the
  cohort's 755 GO pairs per claim set, which hold a single affected call.
- The still-lost GO calls (13 Price, 6 per cohort claim set) would need a different rescue (more than one candidate
  per gap), which this plan did not test.
- The added GO calls (5 Price, 9 per cohort claim set) are unverified, as the EC calls they mirror are.
- The DIAMOND learned arm was not rerun; v1 showed it repeats the DIAMOND arm when gaps are present.
