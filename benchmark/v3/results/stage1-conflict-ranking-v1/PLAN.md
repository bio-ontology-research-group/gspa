# Full-pipeline regression of Stage 1 multi-predictor EC conflict ranking (`--stage1-conflict-ranking-fix` off versus on)

Status: FROZEN (see the FROZEN line). The SHA-256 of this file up to the line `## Deviations` is recorded in
`PLAN_SHA256` (and `PLAN.sha256`) before any arm runs. Later changes are appended under "Deviations", dated. Model:
`docs/benchmarks/v3-operon-regression.md` (`benchmark/v3/results/operon-regression-v1/PLAN.md`) and
`docs/benchmarks/v3-acting-agent.md`.

## Question

On the 423 held-out labelled test loci of the acting-agent benchmark (`acting-agent-v1/bundles/public.json`), ranking
protein candidates by raw sequence score (`rank_by_raw_seq`) was right 248 times whereas ranking by GSPA's Stage 1
posterior (`rank_by_stage1_posterior`) was right 189 times: 69 loci where only raw score was right versus 10 where only
Stage 1 posterior was right ($p = 5.5\times 10^{-12}$, two-sided exact sign test). On the 94 Tier B/C single-predictor
CLEAN loci, both agreed (47/47); all 79 discordant loci occur on Tier A Price genomes where 6 EC predictors (`CLEAN`,
`GraphEC`, `DeepProZyme`, `MAPred`, `EnzBERT`, `TopEC`) are merged.

Root-cause diagnosis of the 79 discordant loci (see `stage1-rawscore/INTERIM.md`) established that two interacting
Stage 0 evidence-combiner properties invert the raw-score ranking on multi-predictor proteins:
1. Cross-group independence (`SEQUENCE_DEEPLEARNING` for `CLEAN`/`TopEC`/`EnzBERT` vs `STRUCTURE_DEEPLEARNING` for
   `GraphEC`/`DeepProZyme`/`MAPred`) sums log-odds across groups when only one predictor is structurally enabled and
   awards `STRUCTURE_DEEPLEARNING` higher reliability (`0.70` vs `0.65`).
2. Within-group correlation dampening (`1/\sqrt{k}` with per-source reliability weights) allows two weak lower-weight
   predictions to outscore a single high-confidence `CLEAN` call, or allows a single weak `CLEAN` call (`0.10`) to tie
   a stronger `TopEC`/`EnzBERT` call (`0.50`).

The candidate engine adds `--stage1-conflict-ranking-fix` (`stage1ConflictRankingFix: false` by default, with companion
tunables `--stage1-conflict-structure-weight 0.60` and `--stage1-conflict-second-opinion-bonus 0.05`) in
`EvidenceCombiner.alignProteinConflictLikelihoods`: when a protein has competing EC claims from multiple predictor
sources, it ranks competing EC candidates under a unified deep-learning correlation group (`SEQUENCE_DEEPLEARNING` +
`STRUCTURE_DEEPLEARNING`) and proportionally caps lower-raw-score conflicting EC claims whose Stage 0 likelihood would
otherwise invert or tie the top-raw candidate, while preserving single-predictor proteins (100% invariant) and
multi-predictor consensus above the `0.50` call threshold.

Before `--stage1-conflict-ranking-fix` can be evaluated for promotion: what does it do on the full pipeline, on real
data, across single-predictor and merged 6-predictor (`ec6`) Price cells and the 18-genome cohort, and does re-deriving
`rank_by_stage1_posterior` from the new integrated tables close the 69 vs 10 gap on the 423-locus acting-agent
benchmark?

## Pre-registered selection versus held-out test split

- **Selection (7 Pseudomonas-group Price genomes)**: `GCF_000327065.1`, `GCF_000698265.1`, `GCF_001307155.1`,
  `GCF_001307275.1`, `GCF_001440325.1`, `GCF_001623525.1`, `GCF_001625455.1`.
- **Held-out test (15 non-Pseudomonas Price genomes + 18 cohort genomes)**:
  - 15 Price test genomes: `GCA_000006965.1`, `GCA_003443575.1`, `GCA_004402975.1`, `GCF_000015245.1`,
    `GCF_000016065.1`, `GCF_000018145.1`, `GCF_000020125.1`, `GCF_000146165.2`, `GCF_000166295.1`,
    `GCF_000203935.1`, `GCF_000236665.1`, `GCF_000237365.1`, `GCF_000832305.1`, `GCF_001633105.1`,
    `GCF_002797435.1`.
  - 18 cohort genomes: `GCA_000007005.1`, `GCA_000007065.1`, `GCA_000008485.1`, `GCA_000008765.1`,
    `GCA_000009085.1`, `GCA_000009965.1`, `GCA_000009985.1`, `GCA_000011125.1`, `GCA_000011205.1`,
    `GCA_000011585.1`, `GCA_000012285.1`, `GCA_000012525.1`, `GCA_000025685.1`, `GCA_000027305.1`,
    `GCA_000046845.1`, `GCA_000145295.1`, `GCA_000147055.1`, `GCA_000195915.1`.

## What has been seen

The 79 discordant loci file (`stage1-rawscore/data/discordant_loci.json`, extracted from the prior acting-agent run)
was inspected in Step 1 to diagnose H1–H4. Full-table ground truth (`acting-agent-v1/truth/truth.json`) on the 423
held-out test loci has not been read prior to freezing this plan, and no full-pipeline Shaheen regression cell or
cohort batch has been run with `--stage1-conflict-ranking-fix`.

## Engines

- Base: `development/v3.0.0` at `47d1172c` (gap-prior repair and operon EC prior both on by default). Base jar:
  `/project/k10018/gspa-v3/out-archive/operon-default-on-v1/operon-default-on-v1.tar.zst` (`engine/gspa-3.1.0-dev.jar`,
  staged to `/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1/engine/gspa-3.1.0-base.jar`), SHA-256
  `3689030f4c1e45dcaf2b23d06c355e5683a563f0ec61d7366e2898cdbe455429`. `47d1172c` changes no engine source after that jar.
- Candidate: branch `agent/stage1-conflict-ranking` in `/home/leechuck/tmp/gspa-wt-stage1`, adding
  `--stage1-conflict-ranking-fix` (`stage1ConflictRankingFix: false` by default); `./gradlew --max-workers=2 clean build :gspa-cli:shadowJar`
  passes (1,691 tests, 0 failures); jar `gspa-3.1.0-dev.jar`, SHA-256
  `88646be9814c1538d7e3977a67d9b39db923fc98983065bd8d68c557c0009115`.

## Arms (identical inputs within a cell)

| Arm | Engine | Flags / Workflow keys |
|---|---|---|
| `rel` | base (`3689030f…`) | default |
| `off` | candidate (`88646be9…`) | default (must equal `rel` byte for byte) |
| `on` | candidate (`88646be9…`) | `--stage1-conflict-ranking-fix --stage1-conflict-structure-weight 0.60 --stage1-conflict-second-opinion-bonus 0.05`; cohort and route R3 through equivalent workflow keys (`stage1ConflictRankingFix: true`, `stage1ConflictStructureWeight: 0.60`, `stage1ConflictSecondOpinionBonus: 0.05`) |

## Inputs and runs

A. **Price merged 6-predictor cells (`ec6`, 22 genomes)**: Deterministic merge (`row11_ec_go.merge_claims`,
`min_raw >= 0.05`) of `CLEAN`, `GraphEC`, `DeepProZyme`, `MAPred`, `EnzBERT`, and `TopEC` claims from
`/project/k10018/gspa-v3/price-full-matrix-v2/parts` for all 22 Price genomes (`ec6-0`..`ec6-21`), run under the
release `gaps` configuration across arms `rel`, `off`, `on`.

B. **Price single-predictor cells (132 context cells + 22 DIAMOND contract cells)**: Six enzyme predictors (`CLEAN`,
`GraphEC`, `DeepProZyme`, `MAPred`, `EnzBERT`, `TopEC`) on the 22 Price genomes (132 unfiltered release-candidate
cells) plus the 22 contract-bearing DIAMOND Swiss-Prot cells (`contract-0`..`contract-21`), run under the release
`gaps` configuration across arms `rel`, `off`, `on`. Because every protein in a single-predictor cell has at most one
predictor source, `on` must also be invariant (0 changed rows) on all 154 single-predictor cells and match the
`operon-regression-v1` `on` arm tables byte for byte.

C. **Cohort (18 genomes)**: Joint CLI batch with cohort inference, the contract-3 logistic model, full ontology
inference and feature export, plus each genome's gapsmith gaps as explicit gap files; two claim sets (training-cohort
homology claims, contract-bearing DIAMOND claims); arms `rel`, `off`, `on`.

D. **Routes (`on` arm)**: R1 single CLI versus one-genome CLI batch (two Price DIAMOND genomes plus merged `ec6`
genome 0); R3 workflow keys versus CLI flags (Price DIAMOND genome 0 plus merged `ec6` genome 0). Compared: integrated
table SHA-256, stage ledger without timing keys, and gap report (`.gap-context.json`).

E. **Timing**: Six controlled timing cells (`0, 22, 44, 70, 84, 85`: `TopEC`, `MAPred`, `EnzBERT`, `DeepProZyme`,
`GraphEC`, `CLEAN`), one cell per exclusive node, `off` then `on`.

F. **423-locus acting-agent benchmark recomputation**: Re-derive `rank_by_stage1_posterior` (`off` and `on`) on the
423 held-out labelled test loci of `acting-agent-v1/bundles/public.json` from the new `ec6-0`..`ec6-21` integrated
tables (`off` and `on`) and compare against `rank_by_raw_seq` across `all_test` ($N=423$), `tier_a_test` ($N=329$),
`tier_bc_test` ($N=94$), `label_fb`, `label_swissprot_price148`, `price_selection_pseudomonas_7g`,
`price_test_non_pseudomonas_15g`, and the 79 discordant loci.

## Labels (experimentally supported only; unconfirmed never wrong)

- EC: Price-148 reannotated pairs; Swiss-Prot experimental ECs of the 22 Price genomes; Swiss-Prot experimental ECs of
  the 18 cohort genomes; and Fitness Browser reannotations (`fb_new`, 643 loci on 21 Price genomes, reported
  separately and excluded from the `independent` pool).
- Pre-registered genome splits: `selection_pseudomonas_*` (7 Pseudomonas Price genomes) and `test_*` (15 held-out
  non-Pseudomonas Price genomes + 18 cohort genomes).
- GO: experimental GO labels of the 18 cohort genomes (exact term).
- Experimental negatives: negatives of the operon registry and any negative rows exposed by the label loaders.

## Measures (paired, `off` versus `on`, same cell)

- M1 Identity: `off` equals `rel` byte for byte in every Price cell (`context`, `contract`, and `ec6`) and every cohort
  genome file (integrated table and stage ledger without times); and single-predictor `off`/`on` equal the `on` tables
  of `operon-regression-v1/main/cells/*/receipt.json`.
- M2 Labelled EC pairs: call at 0.5, protein top-1, top gene for the EC; improved / harmed (mixed = harmed); one-sided
  exact sign tests; overall, independent pool, pre-registered selection (`7` Pseudomonas genomes) and held-out test
  (`15` non-Pseudomonas Price genomes + `18` cohort genomes) splits, per claim set (`ec6`, `clean`, `graphec`, `dpz`,
  `mapred`, `enzbert`, `topec`, `diamond`, `cohort_homology`, `cohort_diamond`), per label set, per group, per genome;
  plus the 423-locus acting-agent benchmark top-1 comparison (`rank_by_stage1_posterior` `on` vs `off` and vs
  `rank_by_raw_seq`).
- M3 Harm and cost: harmed pairs listed; unconfirmed EC calls at 0.5 created on labelled proteins; EC and GO calls
  gained and lost at 0.5 per claim set; experimental negatives gaining a call.
- M4 GO: experimental GO labels (call and top-1 gained / lost); GO calls lost and gained.
- M5 Runtime and memory: per claim set median paired ratio `on/off` of wall time and peak memory (main run), totals;
  controlled timing cells; cohort batch.
- M6 Routes agree (`R1` and `R3` on DIAMOND and `ec6`).

## Decision rule (frozen)

**Default on** needs all of:
1. M1: `off` equals `rel` in every Price cell (`context`, `contract`, and `ec6`) and every cohort genome file;
2. M6: routes agree (`R1` CLI and `R3` Nextflow); no cell, arm or genome fails because of the flag;
3. labelled EC, all label sets pooled (`overall` and held-out `test_all`): improved > harmed with one-sided sign test
   $p \le 0.05$;
4. no significant harm ($p_{\text{harm}} \le 0.05$) in the independent pool, held-out `test_independent` pool, in any
   claim set, any label set, or either group;
5. no experimental GO label lost on balance (calls and top-1 each: lost <= gained) and no experimental negative gains
   a call;
6. unconfirmed EC calls created on labelled proteins not above the net number of improved labelled EC pairs (all label
   sets);
7. median paired wall-time ratio `on/off` over all Price cells <= 1.20, and median peak-memory ratio <= 1.20.

**Switch** (stays off by default, documented): 1 and 2 hold, but one of 3–7 fails.
**Not ready**: 1 or 2 fails (fix and rerun the affected cells; recorded under Deviations).

## Compute

Shaheen, account `k10018`, `--exclude=nid00022,nid00497,nid01033`, ssh in BatchMode only, job names `gspa-s1c-*`;
outputs under `/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1/`. Code:
`benchmark/v3/stage1_conflict_ranking/` (reuses `benchmark/v3/operon_regression/` and `benchmark/v3/gapfix_regression/`),
wrappers `benchmark/v3/shaheen/stage1-conflict-ranking*.sbatch`, helper `stage1-conflict-ranking-submit.sh`.

FROZEN: 2026-11-06, candidate engine jar `88646be9814c1538d7e3977a67d9b39db923fc98983065bd8d68c557c0009115`, base jar `3689030f4c1e45dcaf2b23d06c355e5683a563f0ec61d7366e2898cdbe455429` (`development/v3.0.0` `47d1172c`), on branch `agent/stage1-conflict-ranking`. No arm has run.

## Deviations

- 2026-11-06 (before any engine arm ran; no rule, parameter, or measure changed). (1) The first code slice staged on
  Shaheen omitted `benchmark/v3/price_calibration_context/` (imported transitively by `operon_regression`), so the first
  `protein-ids` (`15836623`) and `ec6-plan` (`15836624`) jobs failed at Python import; the complete `benchmark/v3/`
  package tree was staged and `protein-ids` (`15836625`) succeeded. (2) `build_ec6_plan` in `run_cell.py` initially
  merged the 22 genomes sequentially (`15836626`); it was parallelized across the 22 genomes with `ProcessPoolExecutor`
  (`15836738`), producing identical deterministic sorted JSONL files. (3) `routes_check.py` initially looked for
  `price-contract-learned-v1/cells/0/gaps/manifest.tsv` (`15836741`), which had been cleaned up after the contract run
  while `receipt.json` was retained; a fallback reconstructing the manifest entry from `receipt.json` and
  `layout/report.json` was added and `routes` (`15837118`) succeeded.
- 2026-11-06 (before running the evaluation job; no rule, parameter, or measure changed). Updated `acting_recompute.py`
  to read the `cases` list and `label_kinds` keys in `acting-agent-v1/truth/truth.json` and index `labelled.tsv.gz`
  by both real protein ID and deterministic `P_<24-hex>` public-bundle protein ID.
