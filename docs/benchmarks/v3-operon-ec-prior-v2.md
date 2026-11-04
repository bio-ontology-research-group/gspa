# Operon support for enzyme numbers, round 2: boosting only where competitors lack the same support

Status: complete (2026-11-04). Plan frozen before any round-2 outcome was read:
`benchmark/v3/results/operon-ec-prior-v2/PLAN.md` (SHA-256 `a2d3faee…` at freezing, frozen copy `plan_frozen.md`;
two dated Deviations entries change no rule). Round 1: `docs/benchmarks/v3-operon-ec-prior.md`. Engine: branch
`agent/operon-ec-prior`, commit `f6ff6cc7` (jar SHA-256 `94ec5a66…`); benchmark code `afb46faf`. Results:
`benchmark/v3/results/operon-ec-prior-v2/` (`SHA256SUMS`); raw outputs on Shaheen under
`/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v2/`.

All round-1 outcomes, including the 643 held-out loci, had been read before this round was designed. The two
variants were written from round 1's harm mechanism as a whole, not from individual loci; the claims below rest on
the paired comparisons with current GSPA and with round 1, and on the controls.

## Question

Round 1 raised a candidate enzyme number (EC) on gene g when a neighbour is called for a step of the same KEGG
module. It gained on held-out Fitness Browser enzymes, but every harmed locus lost its answer to a competitor that
was boosted: another EC on the same protein, or another gene for the same EC. Does boosting only where the
competitors lack the same support keep the gain and remove that harm?

## What was built

`--operon-ec-competition none|exclusive|relative` (with `--operon-ec-prior`), `--operon-ec-competition-margin`,
`--operon-ec-relative-delta`; default `none` is round 1, byte-identical. Scores are stage-1 likelihood log-odds.

| Variant | Rule |
|---|---|
| exclusive | boost an anchored candidate (g, e) by the fixed weight only if no anchored rival (another EC on g, or another gene's candidate for e) scores within the margin |
| relative | the exclusive test, then lift (g, e) just above its best unboosted rival, at most by the fixed weight; no lift when it already wins |

Spock: `GenomicContextPriorEcSpec`, `IntegrationWorkflowConfigSpec`, `OperonEcPriorIdentitySpec`;
`./gradlew clean build` passes (1,660 tests, 0 failures, 6 skipped).

## Design in brief

Cells, claim sets, loci, scopes, controls and indicators are round 1's (172 cells, 643 primary loci x 7 claim
sets). Each variant ran on a grid (window op / bp5k x weight 1.0 / 1.5 x margin 1 / infinity) with shuffled-layout,
random-anchor and weight-0 controls, beside current GSPA (`a`) and the round-1 branch (`b_bp5k_1.5`): 56 arms,
9,632 engine runs, 0 failures. The round-1 arms re-run with the new engine reproduced round 1 byte for byte
(1,032 of 1,032 cell x arm hashes). Development loci were again all-zero, so each variant's setting was chosen on
Price-148; two primary contrasts, each judged at p <= 0.025.

## Parameter choice (Price-148, fallback)

Both variants chose window bp5k, weight 1.5, margin infinity (`evaluation-choice/tables.md`). The choice rests on
few discordant loci:

| Variant | Setting | Improved | Harmed | Net |
|---|---|---:|---:|---:|
| exclusive | bp5k / 1.5 / margin inf (chosen) | 10 | 5 | 5 |
| exclusive | bp5k / 1.5 / margin 1 | 14 | 11 | 3 |
| relative | bp5k / 1.5 / margin inf (chosen) | 9 | 5 | 4 |
| relative | bp5k / 1.5 / margin 1 | 11 | 11 | 0 |

## Results on held-out loci

Primary = 643 Fitness Browser loci x 7 claim sets; interval = genome-block bootstrap of the primary net.

| Contrast | Primary improved | Harmed | Net | p (improve) | p (harm) | Price Swiss-Prot imp / harm | Price-148 imp / harm | Net, 95 % interval | Verdict |
|---|---:|---:|---:|---:|---:|---|---|---|---|
| P-x exclusive vs current GSPA | 60 | 10 | 50 | 4e-10 | 1 | 1 / 1 | 10 / 5 | [28, 71] | inconsistent |
| P-r relative vs current GSPA | 36 | 10 | 26 | 7.8e-05 | 1 | 1 / 1 | 9 / 5 | [10, 40] | inconsistent |
| V-x exclusive vs round-1 branch | 63 | 182 | -119 | 1 | 7e-15 | – | 17 / 46 | [-178, -63] | harm |
| V-r relative vs round-1 branch | 63 | 210 | -147 | 1 | 6e-20 | – | 17 / 48 | [-213, -85] | harm |
| REF round-1 branch (reproduced) | 242 | 72 | 170 | 6e-23 | 1 | 4 / 10 | 56 / 21 | [101, 241] | inconsistent |

Consistency: the one failing condition for both variants is EnzBERT on the primary set (exclusive 1 improved /
2 harmed; relative the same). The Price Swiss-Prot label set, which failed round 1, is balanced.

| Variant slice (P-x / P-r) | Improved | Harmed |
|---|---|---|
| CLEAN | 7 / 5 | 1 / 1 |
| DIAMOND | 7 / 3 | 1 / 1 |
| DeepProZyme | 12 / 7 | 5 / 5 |
| EnzBERT | 1 / 1 | 2 / 2 |
| GraphEC | 13 / 3 | 0 / 0 |
| MAPred | 15 / 13 | 1 / 1 |
| TopEC | 5 / 4 | 0 / 0 |
| Pseudomonas / Stutzerimonas genomes | 30 / 19 | 2 / 2 |
| eleven other genera | 31 / 18 | 9 / 9 |

Controls (chosen setting):

| Control | Exclusive imp / harm | Relative imp / harm | Round 1 imp / harm |
|---|---|---|---|
| shuffled layout | 2 / 15 | 2 / 15 | 10 / 72 |
| random anchor | 1 / 18 | 1 / 18 | 4 / 72 |
| weight 0 (identical outputs, cells) | 0 / 0 (160 / 160) | 0 / 0 (160 / 160) | 0 / 0 (160 / 160) |
| baseline on shuffled layout | 0 / 0 | | |

Harm form and cost (160 held-out cells):

| Contrast | Harmed | Lost top-1 | Lost gene-for-EC | Lost call | New EC calls | Unconfirmed new calls on labelled proteins | Negatives gaining a call |
|---|---:|---:|---:|---:|---:|---:|---:|
| P-x | 10 | 1 | 9 | 0 | 961 | 11 | 0 |
| P-r | 10 | 1 | 9 | 0 | 475 | 7 | 0 |
| round 1 | 72 | 22 | 51 | 0 | 12,616 | 256 | 0 |
| V-x (vs round 1) | 182 | 25 | 56 | 117 | | | |
| V-r (vs round 1) | 210 | 25 | 56 | 145 | | | |

Sensitivity (reported, not judged; same table in `evaluation-heldout/tables.md`):

| Setting | Exclusive imp / harm | Verdict | Relative imp / harm | Verdict | Unconfirmed new calls (x / r) |
|---|---|---|---|---|---|
| op / 1.0 / m1 | 117 / 21 | systematic improvement | 79 / 21 | systematic improvement | 21 / 14 |
| op / 1.5 / m1 | 127 / 25 | systematic improvement | 85 / 26 | systematic improvement | 37 / 24 |
| bp5k / 1.0 / m1 | 133 / 23 | systematic improvement | 83 / 23 | systematic improvement | 25 / 16 |
| bp5k / 1.5 / m1 | 147 / 26 | systematic improvement | 91 / 27 | systematic improvement | 43 / 25 |
| op / 1.0 / inf | 51 / 11 | inconsistent | 32 / 11 | inconsistent | 8 / 7 |
| op / 1.5 / inf | 53 / 13 | inconsistent | 32 / 13 | inconsistent | 11 / 10 |
| bp5k / 1.0 / inf | 57 / 9 | inconsistent | 34 / 9 | inconsistent | 7 / 4 |
| bp5k / 1.5 / inf (chosen) | 60 / 10 | inconsistent | 36 / 10 | inconsistent | 11 / 7 |

## Where the gene-rival blocks come from (descriptive; added after freezing)

`rival_breakdown.py` recomputes the exclusive test from the arm-a likelihoods, layouts and module table and agrees
with the engine's own counts in 172 of 172 cells under every setting. Keys over all 172 cells (all genomes, not
only held-out ones); "same operon" = same strand, intergenic distance <= 300 bp.

| Window / margin | Anchored keys | Blocked | By a protein rival | By a gene rival | Gene rival in the same operon | ...and that rival is one of the candidate's anchors | Blocked only by same-operon gene rivals | Gene rivals only outside the operon |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| op / 1 | 115,801 | 95,579 | 59,774 | 80,957 | 41,646 | 15,471 | 5,940 | 39,311 |
| op / inf | 115,801 | 107,146 | 76,197 | 93,336 | 50,912 | 24,001 | 3,708 | 42,424 |
| bp5k / 1 | 161,120 | 138,567 | 81,439 | 122,983 | 37,080 | 14,134 | 4,637 | 85,903 |
| bp5k / inf (chosen) | 161,120 | 151,689 | 99,637 | 137,830 | 46,703 | 22,131 | 2,450 | 91,127 |

Per cell and per claim set: `rival-breakdown/rival_breakdown_cells.tsv`, `rival_breakdown.json`.

## What this shows

The harm round 1 caused came from competition, and the exclusivity test removes most of it: harmed loci fall from
72 to 10 under both variants, unconfirmed calls created from 256 to 11 or fewer, new EC calls by more than 90 %, and
the Price Swiss-Prot loci that failed round 1 are now balanced. The gain remaining is real gene-order signal: the
shuffled and random-anchor controls give almost no improvement. But the test is blunt. At the chosen setting it
blocks nearly every anchored candidate (151,689 of 161,120), so most of round 1's gain goes with the harm; on its
own primary loci each variant is clearly worse than round 1 (V contrasts), mainly through calls round 1 created and
the variants do not.

Most gene-rival blocks are not neighbours. About a third have a blocking rival in the same operon, often one of the
candidate's own anchors, as two subunits of one enzyme, or a duplicated gene pair, would be; but a key blocked only
by same-operon rivals is rare (2,450 at the chosen setting), so exempting operon partners would release few
candidates. Most gene rivals sit elsewhere in the genome, which suggests the infinite margin, under which any
anchored candidate for the same EC anywhere blocks, is the main cost. The margin-1 settings keep about twice the
gain for about twice the harm and reach the "systematic improvement" verdict on held-out loci, but they were not
chosen: Price-148 favoured the infinite margin on 15 discordant loci, and the held-out sensitivity rows cannot be
used to change the choice.

The relative variant adds nothing over exclusive: the same harmed loci, fewer improvements, slightly fewer calls.
Lifting a candidate only past its best competitor gives up the calls that the fixed boost creates on correct
answers, and those calls are most of the gain.

## Verdict and ledger decision

| Variant | Frozen verdict | Controls | Ledger decision |
|---|---|---|---|
| exclusive (bp5k, 1.5, margin inf) | inconsistent: 60 improved, 10 harmed (p = 4e-10), but EnzBERT 1 / 2 on the primary set | pass | **Not kept** (frozen rule). Also worse than round 1 on its own loci (V-x harm, p = 7e-15) |
| relative (bp5k, 1.5, margin inf) | inconsistent: 36 / 10 (p = 7.8e-05), EnzBERT 1 / 2 | pass | **Not kept** |

Round 1 stays the ledger's "switch" entry. The new option stays in the 3.1.0-dev engine, off by default. A further
round, if pursued, would pre-register a finite margin (for example 1 log-odds) on a choice set other than these
loci; the failing EnzBERT condition rests on 3 discordant loci.

## Limits

* The primary loci are those of round 1, whose outcomes were read before the variants were designed; the variant
  rules target round 1's aggregate harm mechanism, not loci.
* The setting was again chosen on Price-148 (seen), on 11 to 25 discordant loci per setting; the choice between
  margins is weakly supported.
* Scores for competition are stage-1 likelihoods; the final ranking also includes the other priors, so "within the
  margin" and "just above" are approximate.
* The operon breakdown is descriptive; "subunits of one enzyme" is a reading of mutual anchoring within an operon,
  not checked against complex membership.
* Experimental negatives: as round 1, no power.

## Reproduction

| Step | Command / file |
|---|---|
| Job lists | `benchmark/v3/operon_ec_prior/jobs_v2.py` -> `results/operon-ec-prior-v2/jobs/` |
| Stage, dry run, runs | `benchmark/v3/shaheen/operon-ec-prior-v2-submit.sh stage / dryrun / submit` (dry run jobs 15806932–33; arm a 15807009–12; arms 15807013–51) |
| Reproduction gate | MODE=repro (job 15807052) -> `repro/repro.json` |
| Choice, held-out | `submit.sh evaluate` (jobs 15807849, 15807850); `evaluate_v2.py` |
| Gene-rival breakdown | MODE=breakdown (job 15807851); `rival_breakdown.py` |
| Tests | `PYTHONPATH=benchmark/v3 python -m unittest discover -s benchmark/v3/tests -p 'test_operon_ec_prior*.py'`; `./gradlew clean build` |
