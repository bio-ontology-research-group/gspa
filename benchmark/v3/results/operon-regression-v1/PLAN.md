# Full-pipeline regression of operon support for enzyme numbers (operon off versus on, gap fix on in both)

Status: FROZEN (see the FROZEN line). The SHA-256 of this file up to the line `## Deviations` is recorded in
`PLAN.sha256` before any arm runs. Later changes are appended under "Deviations", dated. Model:
`docs/benchmarks/v3-gapfix-regression.md` and its plan. Approved by Robert on 2026-11-05 as the full regression run
that the ledger row "Default on, after the full regression run" requires.

## Question

The 3.1.0-dev engine has operon support for enzyme numbers in the competition-aware exclusive form
(`--operon-ec-prior --operon-ec-window bp --operon-ec-window-bp 5000 --operon-ec-weight 1.5
--operon-ec-competition exclusive --operon-ec-competition-margin Infinity`). On held-out loci it corrected more
enzyme assignments than it harmed (round 2: 60 vs 10 on 643 Fitness Browser loci; round 3: 30 vs 8 on 15 genomes not
used for its choice). Before it can become the default: what does it do on the full pipeline, on real data, with the
gap-prior repair already on by default, compared with itself switched off on identical inputs?

## What has been seen

All operon round 1–3 outcomes (Fitness Browser, Price-148, Price Swiss-Prot loci on the Price genomes, under the
`gaps`-free operon benchmark configuration). No run of this regression configuration (full matrices, gapsmith gaps,
gap fix on by default, cohort batch) has been made with the operon prior on.

## Engines

- Base: `development/v3.0.0` at 2aa14f81 (gap-prior repair with the GO-image boost on by default, context weighting
  mode none). Base jar: the default-on jar the coordinator built and checked on Shaheen
  (`/scratch/project/k10018/gspa-v3/out/gapfix-default-on-v1/engine/gspa-3.1.0-dev.jar`, SHA-256
  `65f8bb20eba0b4094fc2e7ab2c46313fd29281be964ce805fb601babd31f4654`; its default reproduces the go-boost flag-on
  tables, `results/gapfix-default-on-v1/check.tsv`). 2aa14f81 changes no engine source after that jar.
- Candidate: branch agent/operon-regression, commit 827673b2 = 2aa14f81 plus `agent/operon-ec-prior` (engine
  difference: the nine operon files); `./gradlew --max-workers=2 clean build` passes (1,680 tests, 0 failures);
  jar `gspa-3.1.0-dev-operon-reg.jar`, SHA-256 `ff07c25fc46c4a4b22a3944f488ec1e983fcaabd3c31ffa1601caa441e503623`.

## Arms (identical inputs within a cell)

| Arm | Engine | Flags |
|---|---|---|
| `rel` | base | default |
| `off` | candidate | default (must equal `rel`) |
| `on` | candidate | the operon flags above; cohort and route R3 through the equivalent workflow keys |

## Inputs and runs (as the gap-prior regression)

A. Price, 22 genomes. Six enzyme predictors (CLEAN, GraphEC, DeepProZyme, MAPred, EnzBERT, TopEC), full published
matrices of the release-candidate collection (132 cells, unfiltered), and the contract-bearing DIAMOND Swiss-Prot
claims (22 cells); the `gaps` configuration of the release (default priors, organism taxon, genome layout, the
genome's gapsmith pathway observation, reaction-local-context suggester). Learned arms are not run (with gap
observations the learned stage scored no candidate in the gap-prior regression).

B. Cohort, 18 genomes, one joint CLI batch with cohort inference, the contract-3 logistic model, full ontology
inference and feature export, plus each genome's gapsmith gaps as explicit gap files; two claim sets
(training-cohort homology claims, contract-bearing DIAMOND claims); arms `rel`, `off`, `on`.

C. Routes, operon on: R1 single CLI versus one-genome CLI batch (two Price DIAMOND genomes); R3 workflow keys
versus CLI flags (one genome). Compared: integrated table, stage ledger without times, gap and operon reports.

D. Timing: six cells (0, 22, 44, 70, 84, 85: TopEC, MAPred, EnzBERT, DeepProZyme, GraphEC, CLEAN), one cell per
exclusive node, `off` then `on`.

## Labels (experimentally supported only; unconfirmed never wrong)

- EC: Price-148 reannotated pairs; Swiss-Prot experimental ECs of the 22 Price genomes; Swiss-Prot experimental ECs of
  the 18 cohort genomes (the gap-prior regression label sets, same loaders).
- EC, reported separately and excluded from the independent pool: the Fitness Browser reannotations of the operon
  registry (643 loci on 21 Price genomes), because they were used to develop the operon prior.
- GO: experimental GO labels of the 18 cohort genomes (exact term).
- Experimental negatives: the negatives of the operon registry and any negative rows exposed by the label loaders.

## Measures (paired, `off` versus `on`, same cell)

- M1 Identity: `off` equals `rel` byte for byte (Price integrated table hash per cell; cohort every per-genome file,
  stage ledger without times); and `off` and `rel` equal the flag-on tables of the go-boost run
  (`gapfix-go-boost-v1/main/cells/*/receipt.json`) in every Price cell both runs share.
- M2 Labelled EC pairs: call at 0.5, protein top-1, top gene for the EC (gap-prior regression definitions); improved /
  harmed (mixed = harmed); one-sided exact sign tests; overall, independent pool, per claim set, per label set, per
  group (Price, cohort), per genome.
- M3 Harm and cost: harmed pairs listed; unconfirmed EC calls at 0.5 created on labelled proteins; EC and GO calls
  gained and lost at 0.5 per claim set; experimental negatives gaining a call.
- M4 GO: experimental GO labels (call and top-1 gained / lost); GO calls lost and gained.
- M5 Runtime and memory: per claim set median paired ratio on/off of wall time and peak memory (main run), totals;
  the controlled timing cells; cohort batch.
- M6 Routes agree.

## Decision rule (frozen)

**Default on** needs all of:
1. M1: `off` equals `rel` in every Price cell and every cohort genome file, and both equal the go-boost flag-on table
   in every shared Price cell;
2. M6: routes agree; no cell, arm or genome fails because of the flag;
3. labelled EC, all label sets pooled: improved > harmed with one-sided sign test p <= 0.05;
4. no significant harm (p (harm) <= 0.05) in the independent pool, in any claim set, any label set, or either group;
5. no experimental GO label lost on balance (calls and top-1 each: lost <= gained) and no experimental negative gains
   a call;
6. unconfirmed EC calls created on labelled proteins not above the net number of improved labelled EC pairs (all label
   sets);
7. median paired wall-time ratio on/off over all Price cells <= 1.20, and median peak-memory ratio <= 1.20.

**Switch** (stays off by default, documented): 1 and 2 hold, but one of 3–7 fails.
**Not ready**: 1 or 2 fails (fix and rerun the affected cells; recorded under Deviations).

## Compute

Shaheen, account k10018, `--exclude=nid00022,nid00497,nid01033`, ssh in BatchMode only, job names `gspa-opreg-*`;
outputs under `/scratch/project/k10018/gspa-v3/out/operon-regression-v1/`. Code:
`benchmark/v3/operon_regression/` (reuses `benchmark/v3/gapfix_regression/`), wrappers
`benchmark/v3/shaheen/operon-regression*.sbatch`, helper `operon-regression-submit.sh`.

FROZEN: 2026-11-05, candidate engine commit 827673b2 (jar `ff07c25f…`), base jar `65f8bb20…` (development/v3.0.0 2aa14f81), harness commits 584f9d86 and 3ae866b0 on branch agent/operon-regression. No arm has run.

## Deviations

- 2026-11-05 (before any outcome was read; no rule or measure changed). The first code slice staged on Shaheen
  missed the top-level `benchmark/v3/*.py` files, so the first two contract jobs (15828672–73) and the first routes
  job (15828674) failed at import before any engine ran. The slice was corrected, the failed cell folders removed, and
  the jobs resubmitted (15828677–79).
- 2026-11-05 (after the run, before the evaluation). Added the controlled-timing summary from the six timing receipts
  to the report (the evaluator's runtime table covers the main run only); no decision input changed.
