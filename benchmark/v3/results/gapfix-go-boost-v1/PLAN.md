# Frozen plan: the gap prior with the EC-namespace repair also boosts the GO image of a rescued EC row

Written 2026-11-04 before any result of this run. The SHA-256 of the text above the line "## Deviations" is stored
in `PLAN.sha256`. Later changes are appended under "Deviations" with a date and are never edited into the frozen text.

## Question

With `--gap-prior-ec-namespace-fix` the targeted gap rescue picks the EC row of a function where it used to pick the
GO row of the same protein. The regression (`docs/benchmarks/v3-gapfix-regression.md`) showed the GO-side cost: on the
Price DIAMOND claims 228 GO calls were lost at 0.5, 215 of them reappearing as the EC call of the same protein. On each
cohort claim set 86 were lost, 80 of them as EC. One experimental cohort GO call was lost (CAL34427.1, GO:0019171).
Does also boosting the GO image of every rescued EC row remove that cost, while keeping the EC gains and the runtime?

## Rule (fixed in advance)

Base: branch `agent/gapfix-speed` at 0c07c16b. The change is active only when `--gap-prior-ec-namespace-fix` is on
(default off). There is no new switch: the flag is off by default and its v1 behaviour has its own published run, so
it does not need to stay reachable.

1. **Mapping.** The engine's ec2go mapping, as loaded into `IntegrationState.ecToGoAlternatives` from the `--ec2go`
   file. That file is the pipeline's `ec2go.txt`: GO release `releases/2026-03-25`, generated 2026-03-25T19:02Z,
   SHA-256 `98ca99f82e1ec02e4b6dad83be91ca54ddf2c0191839a51eb1f4b9c044da5abd`. It is the same file the row-11 run and the
   gapfix-regression run used (`gap_context.ec2go_sha256` in every v1 receipt). If `ecToGoAlternatives` is absent, the
   single-term `pathwayDatabase.ec2go` mapping is used. All GO terms mapped to the EC are used, keyed by the bare EC
   number.
2. **When.** The targeted rescue of one gap selects a top candidate. If that candidate is an EC row `P|EC|e` that
   receives a boost (rescue tier >= 1), then every mapped GO term `g` of `e` for which the row `P|GO|g` exists among
   the candidate rows of protein `P` receives a boost too. Only rows that already exist are touched; no row is created.
3. **How much.** The GO row gets the same rescue rule as the EC row, evaluated on the GO row:
   `max(1.15 * mag, 0.14 - L(P|GO|g))`, times the same context factor `0.5 + c(P)` when a gap-prior context mode is
   active. The constant term and the context factor are identical to the EC row's. The lift term uses the GO row's own
   likelihood because a GO row below its EC row would otherwise stay under the call threshold, which the rule is meant
   to prevent. The integration loop's existing ceiling for weak rows (`0.12 - L`) still applies.
4. **No double counting.** A GO row that is also boosted for another reason (it is itself a gap candidate, the image
   of another rescued EC, or a specificity adjustment) keeps the maximum of its boosts. Boosts are never added.
5. **Unchanged.** Flag off, the GO-only fallback path (no claim counts), candidate choice, and the EC boost itself.

## Runs (Shaheen, one engine jar, built from the commit that implements the rule)

- Price context cells, all 132 (22 genomes x CLEAN, GraphEC, DeepProZyme, MAPred, EnzBERT, TopEC), arms off and on.
  These predictors emit no GO rows, so here the change can only affect runtime.
- Price contract cells, all 22 (DIAMOND Swiss-Prot claims), arms off and on. This is where Price GO calls change.
  The learned arms are not rerun: in v1 the learned stage scored no candidate when gaps were present and repeated
  the DIAMOND arm.
- Cohort, 18 genomes x homology and DIAMOND claim sets, arms rel (release jar), off and on, through the harness's
  cohort mode. This carries the experimental GO labels.
- Controlled timing: Price cells 0, 22, 44, 70, 84, 85, one cell per exclusive node, off then on.
Harness: `benchmark/v3/gapfix_regression/` (unchanged, the v1 code slice on Shaheen) through
`benchmark/v3/shaheen/gapfix-regression.sbatch`; job names without "gapfix". The evaluator is
`benchmark/v3/gapfix_regression/evaluate.py`, unchanged.

## Checks (no fixed pass marks; everything is reported, negatives included)

(a) **Flag off identical to release.** Integrated-table SHA-256 of the off arm equals the release engine's on all
    132 + 22 Price cells. Cohort off tables equal rel for all 18 genomes x 2 claim sets.
(b) **Labelled EC outcomes.** Same labels, indicators and classification as the regression (call at 0.5, top-1,
    top gene; improved / harmed / mixed). Two comparisons:
    - new on vs flag off (evaluator as is);
    - new on vs v1 on. Because off is byte-identical in both runs, v1-on and new-on scores are rebuilt exactly from
      the two runs' off-relative pair files: a row not in a run's `changed.tsv.gz` has the off score. The evaluator
      then runs on these rebuilt pairs.
    One-sided exact sign test on discordant pairs, per claim set and pooled (Price, cohort).
(c) **GO.**
    - Cohort experimental GO labels (755 pairs per claim set): GO calls at 0.5 and GO top-1 gained and lost, new on
      vs flag off (the goal is 0 lost) and new on vs v1 on.
    - Genome-wide GO calls at 0.5 per claim set (Price DIAMOND, each cohort set, each enzyme predictor):
      - lost and gained, new on vs off;
      - restored: lost in v1 on, called in new on;
      - still lost: lost in both v1 on and new on;
      - newly added: called in new on, called in neither off nor v1 on.
    - EC calls gained vs off, to show the EC gains are kept.
(d) **Runtime and memory.** Controlled-timing wall time, evidence-integration time and peak RSS, new vs the
    speed-fix run (`benchmark/v3/results/gapfix-speed-v1/timing.tsv`), plus the median on/off ratio over all Price
    cells.

## Outputs

`benchmark/v3/results/gapfix-go-boost-v1/` (receipts, pair summaries, evaluation tables, `SHA256SUMS`),
`docs/benchmarks/v3-gapfix-go-boost.md`, commits on `agent/gapfix-go-boost` (no push).

## Deviations

- 2026-11-05 (after the runs, before writing the report): the evaluator lists 22 "failures" with reason
  `missing_pair-learned_off-learned_on`. These are the DIAMOND learned arms, which the plan did not rerun; no run
  failed. The evaluator skips that claim set, so the pooled Price row covers 1,302 labelled pairs instead of 1,488.
- 2026-11-05: check (d) for the 22 DIAMOND contract cells compares against the v1 regression run, because the
  speed-fix run did not include contract cells. These cells are small, so the speed fix does not change their
  timing materially.
- 2026-11-05: added a diagnostic not in the plan. Each GO call that is still lost, or newly added, is classified by
  whether its term is an ec2go image of an EC call gained on the same protein. It is reported as a diagnostic only.
