# Plan: operon support for enzyme numbers, round 3 (finite competition margin, chosen on one genome group)

Date: 2026-11-04. Status: FROZEN (see the FROZEN line); its SHA-256 is recorded in `PLAN_SHA256` before any
round-3 run is started. Later changes are appended under "Deviations", dated; the body above that heading is not
edited after freezing. Rounds 1 and 2: `docs/benchmarks/v3-operon-ec-prior.md`, `docs/benchmarks/v3-operon-ec-prior-v2.md`.
Approved by Robert on 2026-11-04 (one more round: exclusive mode with a finite margin, chosen on part of the data
and tested on the rest). Ledger rule: improvement ledger, `tasks/v3-acceptance.md` (2026-11-04).

## 1. What has been seen before this plan

- All round-1 and round-2 outcomes have been read. They cover every locus used here.
- Round 2, exclusive variant at window bp5k, weight 1.5, pooled over the 21 Price genomes with Fitness Browser
  loci: margin infinity 60 improved / 10 harmed (Pseudomonas group 30 / 2, other genera 31 / 9, these organism
  slices including the Swiss-Prot loci); margin 1 147 / 26 (sensitivity row, not split by group). Margins 0.25, 0.5,
  2 and 4 have never been run.
- So the test-set result at margins 1 and infinity is partly known in pooled form. The round-3 claims rest on the
  selection rule being fixed here, before any per-group or new-margin result is computed, and on the paired test
  comparisons and controls. This is stated wherever the result is reported.

## 2. Mechanism

Engine unchanged from round 2 (branch `agent/operon-ec-prior`, commit f6ff6cc7, jar SHA-256 94ec5a66…):
`--operon-ec-prior --operon-ec-window bp --operon-ec-window-bp 5000 --operon-ec-weight 1.5
--operon-ec-competition exclusive --operon-ec-competition-margin <m>`. An anchored EC candidate (g, e) is boosted
by the fixed weight only if no anchored rival (another EC on g, or another gene's candidate for e) has a stage-1
likelihood log-odds within m of its own. Window and weight are fixed at the round-1/2 setting; only the margin is
chosen.

Margin grid (fixed): 0.25, 0.5, 1, 2, 4 log-odds and infinity (any anchored rival blocks).

## 3. Split

The 22 Price genomes, all seven claim sets (DIAMOND, CLEAN, DeepProZyme, EnzBERT, GraphEC, MAPred, TopEC); cells,
claim-set registry, locus registry, observations and shuffled layouts as in rounds 1 and 2.

| Set | Genomes | Cells | Loci used |
|---|---|---:|---|
| Selection | the 7 Pseudomonas / Stutzerimonas genomes (registry split "calibration") | 49 | Fitness Browser reannotations (319) and Price-148 (78) on these genomes |
| Test | the other 15 Price genomes (registry split "test") | 105 | primary: Fitness Browser reannotations (324); reported separately: Price Swiss-Prot experimental ECs (35), Price-148 (73) |

The cohort genomes are not used (DIAMOND-only, no anchors in rounds 1 and 2).

## 4. Selection (on the selection set only)

For each margin m: contrast a -> x_m (a = current GSPA, operon prior off), improved and harmed locus x claim-set
pairs (round-1 indicators: call at 0.5, protein top-1, gene-for-EC; mixed = harmed), harm rate =
harmed / (improved + harmed), 0 when nothing is discordant.

Rule: the eligible margins are those whose harm rate is not above the harm rate of margin infinity (infinity is
always eligible). Choose the eligible margin with the largest improved - harmed; ties: the larger margin.

The evaluator's choose mode reads only selection-genome cells; the test mode refuses to run without the written
choice. Only after the choice are test runs submitted.

## 5. Arms on the test set

`a` (current GSPA), `x_minf` (comparator: round-2 exclusive variant at its chosen setting), `x_m*` (chosen margin),
`xshuf_m*` (shuffled gene order), `xrand_m*` (anchors from a random unrelated neighbourhood), `ashuf`, `noopx`
(weight 0). If m* = infinity the chosen arm and the comparator coincide.

## 6. Contrasts and outcomes on the test set

| Id | Contrast | Role |
|---|---|---|
| T1 | a -> x_m* | primary |
| T0 | a -> x_minf | comparator, reported |
| T2 | x_minf -> x_m* | secondary: does the finite margin beat infinity? (not applicable if m* = infinity) |
| S | ashuf -> xshuf_m* | control: real gene order removed |
| R | a -> xrand_m* | control: unrelated anchors |
| N | a -> noopx | control: weight 0, identical outputs |
| I | a -> ashuf | control: baseline independent of layout |

Per contrast, separately for the Fitness Browser test loci (primary), the Price Swiss-Prot loci and the Price-148
test loci: improved, harmed, net, one-sided exact sign tests (improve and harm), genome-block bootstrap of the
primary net (reported). Claim-set slices, the form of the harm, and cost on test genomes (new EC calls, unconfirmed
new calls on labelled proteins, lost calls, experimental negatives gaining a call). Unconfirmed labels never count
as wrong.

## 7. Decision rule (frozen)

- T1 verdict: "systematic improvement" when p (improve) <= 0.05 on the primary loci and improved >= harmed in every
  claim set with >= 3 discordant primary loci and on the Price Swiss-Prot loci if they have >= 3 discordant;
  "inconsistent" when significant but a condition fails; "harm" when p (harm) <= 0.05; otherwise "no detectable
  effect".
- Controls pass when N gives identical outputs in every test cell and 0 discordant loci, I gives 0 discordant
  loci, and S and R each have p (improve) > 0.05 and a net below T1's.
- Ledger decision:
  - **Default on (after a full regression run)**: T1 systematic improvement, controls pass, Price Swiss-Prot not
    harmed > improved at >= 3 discordant, unconfirmed new calls on labelled proteins not above the T1 net, no
    experimental negative gains a call, and T2 harm test p > 0.05 (or m* = infinity).
  - **Switch**: T1 systematic improvement and controls pass, but another condition fails.
  - **Not kept**: otherwise.

## 8. Reproduction gate

Arms shared with round 2 (a, ashuf, noopx, x_m1, x_minf and their shuffled / random controls where run) use the
round-2 engine and must reproduce round-2 output hashes in every cell they share (`evaluate_v3.py --mode repro`,
hashes only). Any difference stops the evaluation until explained under Deviations.

## 9. Compute

Shaheen, account k10018, `--exclude=nid00022,nid00497,nid01033`, ssh in BatchMode only; outputs under
`/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v3/`; round-1 and round-2 folders read-only. Wrapper
`benchmark/v3/shaheen/operon-ec-prior-v3.sbatch`, helper `operon-ec-prior-v3-submit.sh` (stage, selection, test).
Selection: 49 cells x 7 arms = 343 runs; test: 105 cells x 7 arms (6 if m* = infinity). Jobs hold whole cells, arm
`a` first. Code: `benchmark/v3/operon_ec_prior/{run_cell,jobs_v3,evaluate_v3}.py`.

FROZEN: 2026-11-04, engine commit f6ff6cc7 (jar sha256 94ec5a66…, `engine/jar.sha256`, the round-2 jar), benchmark code commit 3e066ad9 on branch agent/operon-ec-prior. No round-3 run has been started.

## Deviations

- 2026-11-05 (after all outcomes were read; no rule changed). Selection (jobs 15812486–90, 343 runs, 0 failures)
  chose margin infinity: every finite margin had a higher harm rate than infinity, and margin 4 equalled infinity
  (tie, larger margin). Test runs (jobs 15812738–45, 630 runs, 0 failures). The submit helper started the test
  evaluation (job 15812747) without waiting for the reproduction check (job 15812746); its output was read only after
  the check had passed (777 cell x arm hashes equal round 2, 0 different).
