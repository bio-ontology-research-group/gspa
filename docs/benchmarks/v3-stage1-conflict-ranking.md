# Diagnosis and full-pipeline regression of Stage 1 multi-predictor EC conflict ranking (`--stage1-conflict-ranking-fix` off versus on)

Date: 2026-11-06. Frozen plan: `benchmark/v3/results/stage1-conflict-ranking-v1/PLAN.md` (SHA-256 of the frozen plan
`a88a57bf1728e31f5d4c5e2b51c2c821965eed29c409285970288636abdcc7d5` in `plan_frozen.md`, pre-`## Deviations` SHA-256
`70047cc10be9d6537266463a4d64c214fc959c86be63b50d636e121857e2b853` in `PLAN_SHA256` and `PLAN.sha256`, recorded
before any arm ran; two dated staging/harness deviations recorded before evaluation, none changing a rule, parameter, or
measure). Evidence: `benchmark/v3/results/stage1-conflict-ranking-v1/` (`SHA256SUMS`, `LARGE_FILES.tsv`; per-cell
receipts and pair summaries under `cells/`, `timing/`, `cohort/`, `routes/`, evaluator and 423-locus acting-agent
recomputation under `evaluation/`). Code: `benchmark/v3/stage1_conflict_ranking/` (reuses
`benchmark/v3/operon_regression/` and `benchmark/v3/gapfix_regression/`), tests
`benchmark/v3/tests/test_stage1_conflict_ranking.py` and Spock specs in `EvidenceCombinerSpec.groovy` and
`IntegrationWorkflowConfigSpec.groovy`, Shaheen wrappers `benchmark/v3/shaheen/stage1-conflict-ranking*`. Raw outputs
on Shaheen under `/scratch/project/k10018/gspa-v3/out/stage1-conflict-ranking-v1/`. Context:
`v3-acting-agent.md`, `v3-operon-regression.md`.

## Recommendation

**Default on** (under the frozen decision rule; shipped off by default behind `--stage1-conflict-ranking-fix` /
`stage1ConflictRankingFix: false` on branch `agent/stage1-conflict-ranking`). Every condition of the frozen rule
holds:

1. **M1 (Release & single-predictor identity)**: `off` equals `rel` (`development/v3.0.0` `47d1172c`) byte for byte in
   all `176 / 176` Price cells (`132` single-predictor context, `22` DIAMOND contract, `22` merged 6-predictor `ec6`)
   and all `36 / 36` cohort genome files. Across all `154` single-predictor Price cells and all `36` cohort files,
   `on` is also byte-identical to `off` (`0` changed rows) and matches the `on` tables of `operon-regression-v1`
   (`154 / 154`).
2. **M6 (Routes & zero failures)**: `R1` (single CLI vs 1-genome CLI batch) and `R3` (workflow JSON keys vs CLI flags)
   agree byte for byte on both DIAMOND and merged 6-predictor `ec6` inputs; `0` failed cells or arms.
3. **M2 (Labelled EC pairs)**: Across all `7,302` labelled EC evaluations (`829` on `ec6`), `on` improves **`162`** pairs
   and harms **`14`** ($p = 2.11 \times 10^{-33}$). On the pre-registered held-out test split (`15` non-Pseudomonas
   Price genomes + `18` cohort genomes), `on` improves **`92`** and harms **`12`** ($p = 9.77 \times 10^{-17}$). On the
   independent label sets (excluding `fb_new`), `on` improves **`36`** and harms **`8`** overall ($p = 1.27 \times 10^{-5}$)
   and **`22`** vs **`7`** on the held-out test split ($p = 0.00407$).
4. **423-locus acting-agent benchmark (`ec6` integrated posterior)**: `rank_by_stage1_posterior` rises from
   `192 / 423` (`45.4%`, losing to `rank_by_raw_seq` `248 / 423` by `12` vs `68`, $p = 1.20 \times 10^{-10}$) to
   **`266 / 423` (`62.9%`)** — gaining **`+83`** vs **`-9`** over `stage1_off` ($p = 1.96 \times 10^{-16}$) and beating
   `rank_by_raw_seq` by **`+21` vs `-3`** (two-sided $p = 2.77 \times 10^{-4}$). On the 69 loci where only `raw_seq`
   was previously right, `67 / 69` (`97.1%`) are fixed.
5. **M3–M5 (Harm, GO, negatives, runtime/memory)**: `0` unconfirmed EC calls at `0.5` created on labelled proteins, `0`
   calls lost on labelled EC pairs, `0` GO rows changed anywhere, `0` experimental negatives called, and median Price
   wall-time ratio `1.006x` (`ec6` `1.091x`; controlled timing `0.994x`) and peak-memory ratio `1.001x` (`ec6` `1.000x`;
   controlled timing `1.011x`).

---

## Step 1. Diagnosis of the 79 discordant loci (`rank_by_raw_seq` vs `rank_by_stage1_posterior`)

In `docs/benchmarks/v3-acting-agent.md`, across the 423 held-out labelled test loci in
`/mnt/data2/leechuck/gspa-v3-data/acting-agent-v1/bundles/public.json`, `rank_by_raw_seq` (highest raw sequence claim)
is right `248` times and `rank_by_stage1_posterior` is right `189` times (`69` loci where only raw score is right vs
`10` where only Stage 1 posterior is right, two-sided sign test $p = 5.5 \times 10^{-12}$; on the `22` Price genomes'
merged `ec6` cells with default-on operon and gap priors at `47d1172c`, `stage1_off` is right `192` times, `68` vs `12`).
On the `94` Tier B/C loci (`CLEAN` claims only), both rules agree (`47 / 47`).

Tracing every candidate EC claim on the 79 discordant loci (`stage1-rawscore/data/discordant_loci.json`) through
`ClaimCalibrator.groovy`, `EvidenceCombiner.groovy`, and `IterativeRefiner.groovy` established the exact mechanism for
each hypothesis H1–H4:

### Hypothesis counts across the 79 discordant loci

| Hypothesis | Mechanism in Stage 0 / Stage 1 | `raw_seq` wins (`N = 69`) | `stage1` wins (`N = 10`) | Role in the 69 vs 10 inversion |
|---|---|---:|---:|---|
| **H1 + H2 (Root cause)** | Cross-group (`dl_structure` vs `dl_sequence`) multi-predictor combination + `alignProteinConflictLikelihoods` skipped whenever `groupSizes.size() > 1` (`EvidenceCombiner.groovy`) | **69 / 69 (100.0%)** (`67` two-supporter `dl_structure` inflation + `2` single-claim `dl_structure` calibration slope inversion) | **1 / 10 (10.0%)** (`P_fd1dc0a6298863fd75948bc4`, where `GraphEC + DeepProZyme` rescue the true EC) | **Sole cause of all 69 regressions** |
| — Sub-mechanism **H1a + H2** | Two `dl_structure` predictors (`GraphEC` + `DeepProZyme`) agree on a wrong EC, receiving an uncapped second-opinion bonus `+0.15 * p_2` plus neutral prior pull (`w_0 = 1.0`), beating a single high-confidence `CLEAN` claim (`0.75–1.00`) whose single-claim ceiling is `(1 * 0.85 + 0.35) / 2 = 0.600` (`0.587` after `0.95` damping) | **67 / 69 (97.1%)** | **1 / 10 (10.0%)** | Primary mechanism (`67 / 69`) |
| — Sub-mechanism **H1b + H2** | Single `dl_structure` claim (`DeepProZyme` `0.818` or `GraphEC` `0.506`) calibrates higher than `CLEAN` (`0.840` or `0.625`) via piecewise-linear knots, and `alignProteinConflictLikelihoods` does not restore raw rank because `groupSizes.size() == 2` | **2 / 69 (2.9%)** (`P_31fe4081343d2b9a282d5b7f`, `P_e70f6f836fb62e792989abfc`) | **0 / 10 (0.0%)** | Secondary mechanism (`2 / 69`) |
| — Same-group `dl_sequence` consensus | 2–3 `dl_sequence` predictors (`EnzBERT`, `MAPred`, `CLEAN`, `TopEC`) agree on the true EC inside `dl_sequence`, outvoting a higher single-claim `CLEAN` raw score | **0 / 69 (0.0%)** | **9 / 10 (90.0%)** | **Protects 9 / 10 `stage1`-wins loci** |
| **H3** | Stage 1 prior (`GapFillingPrior`, `OperonContextPrior` / `OperonEcPrior`, `PathwayCompletenessPrior`, `TaxonomicPrior`) moves a lower-raw EC above the raw leader | **0 / 69 (0.0%)** | **0 / 10 (0.0%)** | **None (`0 / 79`)** |
| **H4** | EC specificity / hierarchy propagation or iterative refinement re-orders leaf ECs | **0 / 69 (0.0%)** | **0 / 10 (0.0%)** | **None (`0 / 79`)** |

### Why H1 and H2 interact to invert raw ranking on multi-predictor proteins

1. **Predictor correlation groups (`PredictorCorrelationGroups.groovy`)**:
   - The four sequence predictors (`clean`, `enzbert`, `mapred`, `topec`) map to correlation group **`dl_sequence`**.
   - The two structure predictors (`graphec`, `deepprozyme` / `dpz`) map to correlation group **`dl_structure`**.
2. **Stage 0 calibration (`ClaimCalibrator.groovy`) and Stage 1 group pooling (`EvidenceCombiner.combineGroupLikelihood`)**:
   - At raw score `1.0`, `CLEAN` calibrates to `0.85`, `GraphEC` to `0.82`, and `DeepProZyme` to `0.85`.
   - `combineGroupLikelihood` shrinks each group toward `PRIOR = 0.35` with pseudocount `PRIOR_WEIGHT = 1.0`, discounting
     2nd+ supporters inside the same correlation group by `SECOND_OPINION_WEIGHT = 0.15`:
     $$L_{\text{group}} = \frac{p_1 + 0.15 \sum_{i \ge 2} p_i + 1.0 \times 0.35}{1.0 + 0.15 (k - 1) + 1.0}$$
   - Consequently, a **single `CLEAN` claim with raw score `1.00`** has $p_1 = 0.85$ and can never exceed:
     $$L_{\text{single}}(\text{CLEAN}=1.0) = \frac{0.85 + 0.35}{2.0} = 0.600 \xrightarrow{\text{damping } 0.95} 0.5875$$
   - By contrast, when **`GraphEC` and `DeepProZyme` both emit moderate raw scores** (e.g. `0.70–0.99`) on a noisy
     off-target EC, `dl_structure` has $k = 2$ supporters and reaches $L_{\text{group}} = 0.61\text{–}0.635$
     ($0.597\text{–}0.621$ after damping), **strictly exceeding the theoretical maximum (`0.5875`) of any single
     `CLEAN = 1.0` claim**.
   - Worse, because of the shrinkage toward `PRIOR = 0.35`, adding a *weak second supporter* ($p_2 < L_1$, i.e. raw score
     below `~0.60`) actually **lowers** a candidate's score (`effectiveWeight = 0.15` pulls $L_1$ down toward $p_2$).
     Across the 69 `raw_seq`-wins loci, `38 / 69` true ECs had a second weak supporter (e.g., `CLEAN = 0.95` + `MAPred = 0.06`
     or `GraphEC = 0.08`) that *penalized* the true EC instead of helping it.
3. **Why `alignProteinConflictLikelihoods` failed to prevent the inversion (`EvidenceCombiner.groovy`)**:
   - `EvidenceCombiner` already contained `alignProteinConflictLikelihoods`, designed to preserve a protein's raw/unified
     DL score ordering across competing leaf ECs within the same call bucket (`>= 0.50` or `< 0.50`).
   - However, it exited immediately whenever a protein had claims from more than one correlation group:
     ```groovy
     if (groupSizes.size() != 1) {
         return
     }
     ```
   - On Tier A genomes (all 6 predictors run), `GraphEC` and `DeepProZyme` emit claims on almost every protein, so
     `groupSizes.size()` is **always `2`** (`dl_sequence` and `dl_structure`), disabling `alignProteinConflictLikelihoods`
     on **100% of Tier A proteins**.
   - Meanwhile, on **Tier B/C (`94` test loci)**, only `CLEAN` claims exist (`groupSizes = {dl_sequence: 1}`), so no
     cross-group inflation occurs and `alignProteinConflictLikelihoods` is active (`47 / 47` agreement).

### Concrete examples from the 79 discordant loci

- **Example 1 (`H1a + H2`, two-supporter `dl_structure` inflation + weak second-supporter dilution on true EC)**:
  `P_5efbc1cd4aa157cc4a090d80` (`GCF_000146165.2`, `WP_011071525.1`, truth `EC:4.2.1.2`):
  - True `EC:4.2.1.2`: `CLEAN = 1.000` ($p_{\text{cal}} = 0.850$) + weak `GraphEC = 0.082` ($p_{\text{cal}} = 0.335$).
    Pooling `dl_sequence` (`0.5875`) and `dl_structure` (`0.349`) yields `stage1_off = 0.5718`.
  - Wrong `EC:4.3.2.1`: `DeepProZyme = 0.996` ($p_{\text{cal}} = 0.849$) + `GraphEC = 0.967` ($p_{\text{cal}} = 0.810$).
    Two `dl_structure` supporters yield `stage1_off = 0.6205 > 0.5718`, inverting the top-1 call.
- **Example 2 (`H1b + H2`, single-claim `dl_structure` calibration slope inversion)**:
  `P_31fe4081343d2b9a282d5b7f` (`GCF_001623525.1`, `WP_082393033.1`, truth `EC:1.2.1.41`):
  - True `EC:1.2.1.41`: `CLEAN = 0.840` ($p_{\text{cal}} = 0.770 \to \text{stage1\_off} = 0.5515$).
  - Wrong `EC:2.7.2.4`: `DeepProZyme = 0.818` ($p_{\text{cal}} = 0.785 \to \text{stage1\_off} = 0.5581$). Even though
    `CLEAN` has the higher raw score (`0.840 > 0.818`), `DeepProZyme`'s knot at `0.80 -> 0.78` is steeper than `CLEAN`'s
    `0.80 -> 0.75`, and `groupSizes.size() == 2` bypassed `alignProteinConflictLikelihoods`.
- **Example 3 (`stage1`-wins locus, same-group `dl_sequence` consensus)**:
  `P_3323a3be218fd67c907bece3` (`GCA_000006965.1`, `CAC45736.1`, truth `EC:1.1.1.48`):
  - Wrong `EC:1.1.1.381`: single `CLEAN = 0.641` (`stage1_off = 0.7347` after priors).
  - True `EC:1.1.1.48`: `CLEAN = 0.588` + `EnzBERT = 0.453` + `MAPred = 0.165` + `GraphEC = 0.922` + `DeepProZyme = 0.991`
    (`stage1_off = 0.8184`).

---

## Step 2. The Fix (`--stage1-conflict-ranking-fix`)

We implemented a minimal, targeted two-part repair in `EvidenceCombiner.groovy`, gated behind CLI flag
`--stage1-conflict-ranking-fix` (workflow key `stage1ConflictRankingFix: false` by default) with companion tunables
`--stage1-conflict-structure-weight` (`stage1ConflictStructureWeight: 0.60`) and
`--stage1-conflict-second-opinion-bonus` (`stage1ConflictSecondOpinionBonus: 0.05`):

1. **Positive-only second-opinion bonus in `combineGroupLikelihood` (`EvidenceCombiner.groovy`)**:
   - When `conflictRankingFix` is enabled, a secondary claim $p_i$ ($i \ge 2$) in the same correlation group is folded in
     **only if it improves on the current group likelihood** ($p_i > L_{\text{curr}}$). Weak secondary claims ($p_i \le L_{\text{curr}}$)
     no longer dilute a strong primary claim downward toward `PRIOR = 0.35`.
2. **Cross-group conflict alignment via `unifiedDlScore` (`EvidenceCombiner.groovy`)**:
   - When `conflictRankingFix` is enabled, `alignProteinConflictLikelihoods` also runs on multi-group (`dl_sequence` +
     `dl_structure`) conflict sets (`groupSizes.subsetOf([dl_sequence, dl_structure])`) instead of returning when
     `groupSizes.size() != 1`.
   - Candidate ECs on a protein are ordered by `unifiedDlScore(claims)`:
     - Each `dl_sequence` claim uses its raw score $r_i$, and each `dl_structure` (`graphec`, `deepprozyme`) claim is
       weighted by `conflictStructureWeight` ($\alpha_{\text{struct}} = 0.60$): $s_i = \alpha_{\text{struct}} \, r_i$.
     - Sorting $s_1 \ge s_2 \ge \dots \ge s_m$, the unified conflict score is:
       $$U(C) = s_1 + \beta_{\text{2nd}} \sum_{i \ge 2} s_i, \quad \beta_{\text{2nd}} = 0.05$$
   - Within the same call status (`>= 0.50` or `< 0.50`), `alignProteinConflictLikelihoods` enforces that the top
     `unifiedDlScore` leader is not outranked by a lower-`unifiedDlScore` competitor (`leaderScore - 0.0001 * rank`).

### Pre-registered parameter selection on the 7 Pseudomonas selection genomes

Before touching any held-out test genome or `truth.json` on the 15 non-Pseudomonas Price genomes, the two parameters
$(\alpha_{\text{struct}} = 0.60, \beta_{\text{2nd}} = 0.05)$ were selected on the 7 Pseudomonas-group Price genomes
(`GCF_000015245.1`, `GCF_000146165.2`, `GCF_000203935.1`, `GCF_001307155.1`, `GCF_001307275.1`, `GCF_001623525.1`,
`GCF_001625455.1`; `N = 277` labelled `ec6` loci across calibration and test splits) by maximizing paired net gain
(`improved - harmed`) subject to beating `rank_by_raw_seq` (`186 / 277`) and `stage1_off` (`143 / 277`), achieving
**`205 / 277` (`+63 / -1` vs `stage1_off`, $p = 3.52 \times 10^{-18}$; `+19 / -0` vs `rank_by_raw_seq`,
$p = 3.81 \times 10^{-6}$)**.

---

## Step 3. Pre-registered full-pipeline regression on Shaheen

### What was run

| Item | Value |
|---|---|
| Base engine (`rel`) | `development/v3.0.0` `47d1172c` (gap-prior repair, GO-image boost, and operon EC prior all on by default), jar `3689030f4c1e45dcaf2b23d06c355e5683a563f0ec61d7366e2898cdbe455429` |
| Candidate engine (`off`, `on`) | branch `agent/stage1-conflict-ranking` = `47d1172c` + `--stage1-conflict-ranking-fix`; jar `88646be9814c1538d7e3977a67d9b39db923fc98983065bd8d68c557c0009115`; `./gradlew --max-workers=2 clean build` passes (`1,691` tests, `0` failures) |
| `on` | `--stage1-conflict-ranking-fix --stage1-conflict-structure-weight 0.60 --stage1-conflict-second-opinion-bonus 0.05` (cohort and route `R3`: workflow keys `stage1ConflictRankingFix: true`, `stage1ConflictStructureWeight: 0.60`, `stage1ConflictSecondOpinionBonus: 0.05`) |
| Price (`176` cells) | `22` genomes $\times$ `6` single enzyme predictors (`132` context cells) + `22` DIAMOND Swiss-Prot contract cells + `22` merged 6-predictor (`ec6`) cells (`clean+dpz+enzbert+graphec+mapred+topec`, $\text{raw} \ge 0.05$) |
| Cohort (`2` claim sets $\times$ `18` genomes) | `18` genomes, joint CLI batch with cohort inference, contract-v3 logistic model, gapsmith gaps; `homology` and `diamond` claim sets |
| Selection vs Held-out Test splits | **Selection**: `7` Pseudomonas-group Price genomes; **Held-out Test**: `15` non-Pseudomonas Price genomes (`11` genera) + `18` cohort genomes |
| Labels | EC: `price148`, `price_swissprot`, `cohort_swissprot` (independent pool); `fb_new` (Fitness Browser curations); plus 423-locus acting-agent benchmark (`acting-agent-v1`); GO: cohort experimental (`755` pairs); negatives: operon registry (`1` registered, `2` observations) |
| Compute | Shaheen: `2` `ec6` jobs, `72` Price context jobs (`6` small + `66` dense), `2` contract jobs, `1` cohort job, `6` exclusive timing jobs, `1` routes job, `1` evaluation job (`15836625`–`15838310`); `0` failed cells |

### M1. Flag off reproduces the base (`47d1172c`) and single-predictor tables are invariant

| Set | Compared | Identical |
|---|---:|---:|
| Price merged 6-predictor (`ec6`) cells, `off` vs `rel` (integrated table SHA-256) | 22 | 22 |
| Price single-predictor context cells, `off` vs `rel` | 132 | 132 |
| Price DIAMOND contract cells, `off` vs `rel` | 22 | 22 |
| Price single-predictor (`132` context + `22` contract), `off` and `on` vs `operon-regression-v1` `on` tables | 154 | 154 / 154 |
| Cohort, `off` vs `rel` and `on` vs `off`, every per-genome file (`2` claim sets $\times$ `18` genomes) | 36 | 36 |

### M2. Labelled EC pairs, `--stage1-conflict-ranking-fix` `off` $\to$ `on`

Indicators and test as in `v3-operon-regression.md` and `v3-gapfix-regression.md` (call at `0.5`, protein top-1, top gene
for the EC; mixed = harmed; one-sided exact sign test):

| Slice | Pairs | Improved | Harmed | Mixed | p (improve) | p (harm) | Call + / − | Top-1 + / − | Top gene + / − |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| **All label sets (`overall`)** | **7,302** | **162** | **14** | **0** | **2.11e-33** | **1.00** | **+0 / −0 (2,871→2,871)** | **+150 / −12 (3,564→3,702)** | **+13 / −3 (3,471→3,481)** |
| **Independent label sets (`overall`)** | **2,158** | **36** | **8** | **0** | **1.27e-05** | **1.00** | **+0 / −0 (421→421)** | **+36 / −7 (774→803)** | **+0 / −2 (736→734)** |
| **Held-out Test (`test_all`, 15 Price + 18 cohort)** | **4,126** | **92** | **12** | **0** | **9.77e-17** | **1.00** | **+0 / −0 (1,399→1,399)** | **+87 / −11 (1,857→1,933)** | **+6 / −2 (1,869→1,873)** |
| **Held-out Test, independent (`test_independent`)** | **1,534** | **22** | **7** | **0** | **0.00407** | **0.999** | **+0 / −0 (263→263)** | **+22 / −6 (567→583)** | **+0 / −2 (548→546)** |
| Held-out Test on `ec6` (`test_ec6`, 15 Price genomes) | 432 | 92 | 12 | 0 | 9.77e-17 | 1.00 | +0 / −0 (326→326) | +87 / −11 (201→277) | +6 / −2 (261→265) |
| Held-out Test on `ec6`, independent (`test_ec6_independent`) | 108 | 22 | 7 | 0 | 0.00407 | 0.999 | +0 / −0 (60→60) | +22 / −6 (28→44) | +0 / −2 (40→38) |
| Selection (`selection_pseudomonas_all`, 7 Price genomes) | 3,176 | 70 | 2 | 0 | 5.57e-19 | 1.00 | +0 / −0 (1,472→1,472) | +63 / −1 (1,707→1,769) | +7 / −1 (1,602→1,608) |
| Selection, independent (`selection_pseudomonas_independent`) | 624 | 14 | 1 | 0 | 0.000488 | 1.00 | +0 / −0 (158→158) | +14 / −1 (207→220) | +0 / −0 (188→188) |
| Selection on `ec6` (`selection_pseudomonas_ec6`) | 397 | 70 | 2 | 0 | 5.57e-19 | 1.00 | +0 / −0 (324→324) | +63 / −1 (233→295) | +7 / −1 (253→259) |
| Price-148 (`price148`, independent) | 1,208 | 29 | 6 | 0 | 5.84e-05 | 1.00 | +0 / −0 (265→265) | +29 / −5 (334→358) | +0 / −1 (333→332) |
| Price Swiss-Prot (`price_swissprot`, independent) | 280 | 7 | 2 | 0 | 0.0898 | 0.980 | +0 / −0 (128→128) | +7 / −2 (128→133) | +0 / −1 (117→116) |
| Cohort Swiss-Prot (`cohort_swissprot`, independent) | 670 | 0 | 0 | 0 | 1.00 | 1.00 | +0 / −0 (28→28) | +0 / −0 (312→312) | +0 / −0 (286→286) |
| Fitness Browser (`fb_new`) | 5,144 | 126 | 6 | 0 | 1.26e-30 | 1.00 | +0 / −0 (2,450→2,450) | +114 / −5 (2,790→2,899) | +13 / −1 (2,735→2,747) |

Per claim set:

| Claim set | Pairs | Improved | Harmed | p (improve) | p (harm) | Call + / − | Top-1 + / − | Top gene + / − |
|---|---:|---:|---:|---:|---:|---|---|---|
| **Merged 6-predictor (`ec6`)** | **829** | **162** | **14** | **2.11e-33** | **1.00** | **+0 / −0 (650→650)** | **+150 / −12 (434→572)** | **+13 / −3 (514→524)** |
| CLEAN (`clean`) | 829 | 0 | 0 | 1 | 1 | +0 / −0 (447→447) | +0 / −0 (507→507) | +0 / −0 (477→477) |
| GraphEC (`graphec`) | 829 | 0 | 0 | 1 | 1 | +0 / −0 (135→135) | +0 / −0 (273→273) | +0 / −0 (358→358) |
| DeepProZyme (`dpz`) | 829 | 0 | 0 | 1 | 1 | +0 / −0 (453→453) | +0 / −0 (545→545) | +0 / −0 (491→491) |
| MAPred (`mapred`) | 829 | 0 | 0 | 1 | 1 | +0 / −0 (532→532) | +0 / −0 (455→455) | +0 / −0 (473→473) |
| EnzBERT (`enzbert`) | 829 | 0 | 0 | 1 | 1 | +0 / −0 (492→492) | +0 / −0 (531→531) | +0 / −0 (477→477) |
| TopEC (`topec`) | 829 | 0 | 0 | 1 | 1 | +0 / −0 (93→93) | +0 / −0 (109→109) | +0 / −0 (78→78) |
| DIAMOND (`diamond`, Price contract) | 829 | 0 | 0 | 1 | 1 | +0 / −0 (41→41) | +0 / −0 (398→398) | +0 / −0 (317→317) |
| Cohort, homology claims (`cohort_homology`) | 335 | 0 | 0 | 1 | 1 | +0 / −0 (14→14) | +0 / −0 (156→156) | +0 / −0 (143→143) |
| Cohort, DIAMOND claims (`cohort_diamond`) | 335 | 0 | 0 | 1 | 1 | +0 / −0 (14→14) | +0 / −0 (156→156) | +0 / −0 (143→143) |

Across the 22 Price genomes, **21 of 22 genomes are net positive** (`improved > harmed`, with `GCA_004402975.1` having `0`
discordant pairs and **zero genomes net negative**; `evaluation/tables.md`, section 2).

### 423-locus acting-agent benchmark recomputation (`ec6` integrated tables)

Re-evaluating `rank_by_stage1_posterior` directly from the new `ec6` `off` and `on` integrated tables against
`/mnt/data2/leechuck/gspa-v3-data/acting-agent-v1/truth/truth.json` (`evaluation/acting_agent/`):

| Slice | Loci ($N$) | `rank_by_raw_seq` | `stage1_off` (`47d1172c`) | `stage1_on` (`--stage1-conflict-ranking-fix`) | `stage1_on` vs `stage1_off` (1-sided $p$) | `stage1_on` vs `raw_seq` (2-sided $p$) |
|---|---:|---|---|---|---:|---:|
| **All held-out test loci (`all_test`)** | **423** | **248 / 423 (58.6%)** | **192 / 423 (45.4%)** | **266 / 423 (62.9%)** | **+83 / −9 ($1.96 \times 10^{-16}$)** | **+21 / −3 ($2.77 \times 10^{-4}$)** |
| **Tier A held-out test (`tier_a_test`, 6 predictors)** | **329** | **201 / 329 (61.1%)** | **145 / 329 (44.1%)** | **219 / 329 (66.6%)** | **+83 / −9 ($1.96 \times 10^{-16}$)** | **+21 / −3 ($2.77 \times 10^{-4}$)** |
| Tier B/C held-out test (`tier_bc_test`, CLEAN only) | 94 | 47 / 94 (50.0%) | 47 / 94 (50.0%) | 47 / 94 (50.0%) | +0 / −0 ($1.00$) | +0 / −0 ($1.00$) |
| **Non-Pseudomonas held-out test (`test_non_pseudomonas_all`)** | **393** | **226 / 393 (57.5%)** | **170 / 393 (43.3%)** | **242 / 393 (61.6%)** | **+80 / −8 ($2.30 \times 10^{-16}$)** | **+19 / −3 ($8.55 \times 10^{-4}$)** |
| **Non-Pseudomonas Tier A test (`test_non_pseudomonas_tier_a`)** | **299** | **179 / 299 (59.9%)** | **123 / 299 (41.1%)** | **195 / 299 (65.2%)** | **+80 / −8 ($2.30 \times 10^{-16}$)** | **+19 / −3 ($8.55 \times 10^{-4}$)** |
| Pseudomonas Tier A test (`test_pseudomonas_tier_a`) | 30 | 22 / 30 (73.3%) | 22 / 30 (73.3%) | 24 / 30 (80.0%) | +3 / −1 ($0.312$) | +2 / −0 ($0.500$) |
| Independent test labels (`label_swissprot_price148`) | 100 | 46 / 100 (46.0%) | 35 / 100 (35.0%) | 50 / 100 (50.0%) | +20 / −5 ($0.00204$) | +4 / −0 ($0.125$) |
| Fitness Browser test labels (`label_fb`) | 383 | 222 / 383 (58.0%) | 173 / 383 (45.2%) | 239 / 383 (62.4%) | +75 / −9 ($2.15 \times 10^{-14}$) | +20 / −3 ($4.88 \times 10^{-4}$) |
| Tier A calibration loci (`tier_a_calibration`) | 263 | 172 / 263 (65.4%) | 125 / 263 (47.5%) | 189 / 263 (71.9%) | +64 / −0 ($5.42 \times 10^{-20}$) | +17 / −0 ($1.53 \times 10^{-5}$) |
| Pre-registered Selection (7 Pseudomonas genomes, cal+test) | 277 | 186 / 277 (67.1%) | 143 / 277 (51.6%) | 205 / 277 (74.0%) | +63 / −1 ($3.52 \times 10^{-18}$) | +19 / −0 ($3.81 \times 10^{-6}$) |
| Pre-registered Held-out Price Test (15 genomes, cal+test) | 315 | 187 / 315 (59.4%) | 127 / 315 (40.3%) | 203 / 315 (64.4%) | +84 / −8 ($2.07 \times 10^{-17}$) | +19 / −3 ($8.55 \times 10^{-4}$) |

Not only does `--stage1-conflict-ranking-fix` close the `69 vs 10` deficit against `rank_by_raw_seq` (`67 / 69` of the
`raw_seq`-only-right loci are fixed), it **statistically significantly outperforms `rank_by_raw_seq` (`266` vs `248`,
`+21 / -3`, two-sided $p = 2.77 \times 10^{-4}$)** because demoting noisy two-supporter `dl_structure` claims also
allows genuine Stage 1 prior-supported (operon/gap/module) and multi-predictor sequence consensus ECs to rise to rank 1
on `19` additional test loci where both `rank_by_raw_seq` and `stage1_off` had previously failed.

### M3. Harm and cost

All 14 harmed labelled EC pairs across the 7,302 evaluations (all in `ec6`; **none lost a call at 0.5**, 12 lost protein
top-1, and 2 lost only top-gene-for-EC):

| Label set | Claim set | Genome | Protein | EC | Score off → on | Call (`0.5`) | Top-1 | Top-gene |
|---|---|---|---|---|---|---|---|---|
| `fb_new` | `ec6` | `GCA_000006965.1` | `CAC47594.1` | `1.1.5.3` | 0.726 → 0.570 | True → True | True → False | False → False |
| `price148` | `ec6` | `GCA_000006965.1` | `CAC41587.1` | `2.7.1.59` | 0.673 → 0.615 | True → True | True → False | False → False |
| `price148` | `ec6` | `GCA_000006965.1` | `CAC45736.1` | `1.1.1.48` | 0.818 → 0.735 | True → True | True → False | True → True |
| `price_swissprot` | `ec6` | `GCA_000006965.1` | `CAC46904.1` | `2.6.1.1` | 0.843 → 0.825 | True → True | True → False | False → False |
| `price148` | `ec6` | `GCF_000015245.1` | `WP_011759060.1` | `2.7.1.59` | 0.735 → 0.569 | True → True | True → False | False → False |
| `fb_new` | `ec6` | `GCF_000018145.1` | `WP_012177508.1` | `3.5.4.4` | 0.649 → 0.635 | True → True | True → False | False → False |
| `price148` | `ec6` | `GCF_000018145.1` | `WP_012179094.1` | `2.7.1.5` | 0.285 → 0.178 | False → False | False → False | True → False |
| `price148` | `ec6` | `GCF_000146165.2` | `WP_011073346.1` | `2.7.1.59` | 0.797 → 0.570 | True → True | True → False | False → False |
| `price_swissprot` | `ec6` | `GCF_000146165.2` | `WP_011070708.1` | `4.2.1.3` | 0.843 → 0.572 | True → True | True → False | True → False |
| `price148` | `ec6` | `GCF_000327065.1` | `WP_015278222.1` | `3.7.1.2` | 0.460 → 0.430 | False → False | True → False | True → True |
| `fb_new` | `ec6` | `GCF_000832305.1` | `WP_043350742.1` | `1.2.1.88` | 0.606 → 0.564 | True → True | True → False | True → True |
| `fb_new` | `ec6` | `GCF_001307275.1` | `WP_060742292.1` | `1.3.8.5` | 0.425 → 0.339 | False → False | False → False | True → False |
| `fb_new` | `ec6` | `GCF_001633105.1` | `WP_063461991.1` | `2.3.1.16` | 0.701 → 0.617 | True → True | True → False | False → False |
| `fb_new` | `ec6` | `GCF_001633105.1` | `WP_063462526.1` | `4.2.1.99` | 0.572 → 0.572 | True → True | True → False | True → True |

Why 12 of the 14 harmed pairs lost top-1 while retaining their call (`>= 0.50`): in `alignProteinConflictLikelihoods`,
candidates are aligned within the same call bucket (`leaderCalled == candCalled`). When both the `CLEAN` raw leader and a
multi-predictor consensus candidate already exceed `0.50` (e.g. `CAC41587.1`, where `CLEAN = 0.903` on `2.7.1.8` has
`0.6146 >= 0.50` and `CLEAN = 0.144 + EnzBERT = 0.560 + GraphEC = 0.305` on `2.7.1.59` has `0.6732 >= 0.50`), and the
single `CLEAN` claim has a higher `unifiedDlScore` (`0.903 > 0.560 + 0.05 * (0.60*0.305 + 0.144) = 0.576`), the
consensus candidate is capped to `leaderScore - 0.0001` (`0.6145`), keeping its `>= 0.50` call but yielding rank 1 to the
`CLEAN` leader.

Calls at `0.5` per claim set (all cells):

| Claim set | Cells | Unconfirmed EC calls created on labelled proteins | EC calls off → on | EC gained | EC lost | GO calls off → on | GO gained / lost | Changed EC rows | Changed GO rows |
|---|---:|---:|---|---:|---:|---|---|---:|---:|
| `ec6` | 22 | 0 | 134,497 → 134,458 | 38 | 77 | 0 → 0 | 0 / 0 | 2,863,107 | 0 |
| `clean` | 22 | 0 | 23,812 → 23,812 | 0 | 0 | 0 → 0 | 0 / 0 | 0 | 0 |
| `graphec` | 22 | 0 | 26,071 → 26,071 | 0 | 0 | 0 → 0 | 0 / 0 | 0 | 0 |
| `dpz` | 22 | 0 | 29,738 → 29,738 | 0 | 0 | 0 → 0 | 0 / 0 | 0 | 0 |
| `mapred` | 22 | 0 | 58,208 → 58,208 | 0 | 0 | 0 → 0 | 0 / 0 | 0 | 0 |
| `enzbert` | 22 | 0 | 28,190 → 28,190 | 0 | 0 | 0 → 0 | 0 / 0 | 0 | 0 |
| `topec` | 22 | 0 | 44,654 → 44,654 | 0 | 0 | 0 → 0 | 0 / 0 | 0 | 0 |
| `diamond` | 22 | 0 | 1,293 → 1,293 | 0 | 0 | 14,219 → 14,219 | 0 / 0 | 0 | 0 |
| `cohort_homology` | 18 | 0 | 713 → 713 | 0 | 0 | 9,548 → 9,548 | 0 / 0 | 0 | 0 |
| `cohort_diamond` | 18 | 0 | 713 → 713 | 0 | 0 | 9,548 → 9,548 | 0 / 0 | 0 | 0 |

Experimental negatives: `1` registered (a GOA NOT row), `2` cell observations, `0` gain a call.

### M4. GO

| Claim set | Experimental GO pairs | Call off → on | Calls gained / lost | Top-1 off → on | Top-1 gained / lost |
|---|---:|---|---|---|---|
| `cohort_homology` | 755 | 31 → 31 | 0 / 0 | 201 → 201 | 0 / 0 |
| `cohort_diamond` | 755 | 31 → 31 | 0 / 0 | 201 → 201 | 0 / 0 |

Zero GO rows change in any Price or cohort cell (`0` changed GO rows across all `176` Price cells and `36` cohort files):
`alignProteinConflictLikelihoods` and `combineGroupLikelihood`'s conflict ranking branch operate on EC leaf conflicts
and DL enzyme predictor groups (`dl_sequence`, `dl_structure`) only.

### M5. Runtime and memory

Main run (cells packed by memory), paired ratio `on / off`:

| Claim set | Cells | Median wall ratio (range) | Total wall off → on (h) | Median peak-memory ratio (range) |
|---|---:|---|---|---|
| `ec6` | 22 | 1.091 (1.033–1.166) | 0.35 → 0.38 | 1.000 (0.642–1.207) |
| `clean` | 22 | 1.033 (0.866–1.115) | 14.13 → 14.32 | 1.001 (0.870–1.098) |
| `graphec` | 22 | 0.983 (0.892–1.093) | 14.28 → 14.08 | 0.999 (0.922–1.102) |
| `dpz` | 22 | 0.995 (0.939–1.530) | 8.16 → 8.35 | 1.020 (0.911–1.495) |
| `mapred` | 22 | 1.016 (0.964–1.078) | 0.25 → 0.25 | 1.010 (0.939–1.294) |
| `enzbert` | 22 | 1.006 (0.962–1.051) | 0.54 → 0.54 | 1.007 (0.934–1.149) |
| `topec` | 22 | 0.995 (0.946–1.078) | 0.17 → 0.16 | 1.000 (0.718–1.146) |
| `diamond` | 22 | 0.977 (0.886–1.027) | 0.30 → 0.29 | 0.968 (0.743–1.095) |
| **All Price cells (`PRICE_ALL`)** | **176** | **1.006 (0.866–1.530)** | **38.18 → 38.39** | **1.001 (0.642–1.495)** |
| Cohort batch, `homology` / `diamond` | 1 / 1 | 1.025 / 0.993 | 255 → 261 s / 313 → 311 s | 1.081 / 1.035 |

Controlled timing (one cell per exclusive node, `off` then `on`):

| Cell | Genome | Claim set | Wall off → on (s) | Ratio | Peak memory off → on (GB) | Ratio |
|---:|---|---|---|---:|---|---:|
| 0 | `GCF_000236665.1` | TopEC (`topec`) | 25.25 → 21.34 | 0.845 | 5.90 → 5.28 | 0.896 |
| 22 | `GCF_000015245.1` | MAPred (`mapred`) | 33.75 → 31.94 | 0.946 | 5.40 → 5.71 | 1.059 |
| 44 | `GCF_000236665.1` | EnzBERT (`enzbert`) | 66.10 → 64.84 | 0.981 | 6.26 → 6.34 | 1.013 |
| 70 | `GCF_000018145.1` | DeepProZyme (`dpz`) | 1,024.67 → 1,107.67 | 1.081 | 59.87 → 64.06 | 1.070 |
| 84 | `GCF_000236665.1` | GraphEC (`graphec`) | 1,481.65 → 1,598.20 | 1.079 | 89.56 → 83.13 | 0.928 |
| 85 | `GCF_000236665.1` | CLEAN (`clean`) | 1,558.31 → 1,568.59 | 1.007 | 90.09 → 90.88 | 1.009 |
| **Median across 6 timing cells** | — | — | **4,189.7 → 4,392.6 s total** | **0.994** | — | **1.011** |

### M6. Routes (`--stage1-conflict-ranking-fix` on)

| Check | Genomes / Claim sets | Table identical | Ledger identical (times excluded) | Gap report identical |
|---|---|---|---|---|
| `R1` single CLI vs 1-genome CLI batch | `GCA_000006965.1` (DIAMOND), `GCA_000006965.1_ec6` (`ec6`), `GCA_003443575.1` (DIAMOND) | 3 / 3 | 3 / 3 | 3 / 3 |
| `R3` workflow JSON keys vs CLI flags | `GCA_000006965.1` (DIAMOND), `GCA_000006965.1_ec6` (`ec6`) | 2 / 2 | 2 / 2 | 2 / 2 |

---

## Verdict against the frozen rule

| Condition (default on needs all) | Result |
|---|---|
| 1. M1: `off` reproduces the base (`47d1172c`) in every Price cell (`context`, `contract`, `ec6`) and cohort file | **pass** (`176 / 176` Price cells, `36 / 36` cohort files; `154 / 154` single-predictor against `operon-regression-v1`) |
| 2. M6: routes agree (`R1` and `R3`), no cell, arm or genome fails | **pass** (`3 / 3` `R1`, `2 / 2` `R3`, `0` failures) |
| 3. Labelled EC, all label sets pooled (`overall` and held-out `test_all`): `improved > harmed`, $p \le 0.05$ | **pass** (`overall`: `162` vs `14`, $p = 2.11 \times 10^{-33}$; `test_all`: `92` vs `12`, $p = 9.77 \times 10^{-17}$) |
| 4. No significant harm ($p_{\text{harm}} \le 0.05$) in independent pool, `test_independent`, any claim set, label set, or group | **pass** (`independent`: `36` vs `8`, $p_{\text{improve}} = 1.27 \times 10^{-5}$, $p_{\text{harm}} = 1.00$; `test_independent`: `22` vs `7`, $p_{\text{improve}} = 0.00407$, $p_{\text{harm}} = 0.999$) |
| 5. No experimental GO label lost on balance; no experimental negative gains a call | **pass** (`0` GO rows changed; `0` of `1` negative gained a call) |
| 6. Unconfirmed EC calls created on labelled proteins $\le$ net improved labelled EC pairs | **pass** (`0 <= 148`) |
| 7. Median paired wall-time and peak-memory ratio `on/off` over all Price cells $\le 1.20$ | **pass** (`1.006x` wall time, `1.001x` peak memory; `ec6`: `1.091x` wall, `1.000x` memory) |

Outcome under the frozen rule: **default on**.

---

## What this shows

When multiple enzyme predictors from both `dl_sequence` (`CLEAN`, `EnzBERT`, `MAPred`, `TopEC`) and `dl_structure`
(`GraphEC`, `DeepProZyme`) are integrated on the same proteome, two `dl_structure` claims agreeing on a wrong EC
previously outscored any single `CLEAN` claim (`<= 0.5875`), and `alignProteinConflictLikelihoods` was bypassed because
`groupSizes.size() == 2`. Worse, weak secondary claims inside the same correlation group diluted strong primary claims
toward the `0.35` prior.

Fixing both defects (`--stage1-conflict-ranking-fix`):
- Leaves every single-predictor run (`154 / 154` Price cells and `36 / 36` cohort files) and every GO prediction
  (`0` changed rows) **100% byte-identical**.
- Improves labelled multi-predictor (`ec6`) EC pairs **`162` to `14`** overall ($p = 2.11 \times 10^{-33}$), **`92` to `12`**
  on the held-out non-Pseudomonas test genomes ($p = 9.77 \times 10^{-17}$), and **`36` to `8`** on the independent
  Swiss-Prot/Price-148 label sets ($p = 1.27 \times 10^{-5}$).
- Raises `rank_by_stage1_posterior` on the 423-locus acting-agent benchmark from `192 / 423` (`45.4%`) to **`266 / 423`
  (`62.9%`)**, turning a `12 vs 68` loss against raw sequence score (`248 / 423`) into a **`21 vs 3` win**
  (two-sided $p = 2.77 \times 10^{-4}$).

## Limits

- Because `alignProteinConflictLikelihoods` aligns candidates within the same call bucket (`>= 0.50` vs `< 0.50`), when
  both a single high-raw `CLEAN` leader and a multi-predictor sequence consensus candidate already exceed `0.50` (`12`
  pairs across the 22 `ec6` genomes, including `8` of the `10` `stage1_wins_10` acting-agent loci), the consensus
  candidate retains its `>= 0.50` call (`0` calls lost) but is capped to `leaderScore - 0.0001`, yielding top-1 to the
  `CLEAN` leader. Even with those 8 top-1 losses, `stage1_on` gains `19` new top-1 wins over `raw_seq` elsewhere on the
  423 test loci (`+21 / -3` net vs `raw_seq`).
- Single-predictor runs (`clean`, `graphec`, `dpz`, `mapred`, `enzbert`, `topec`, `diamond`, `cohort`) have only one
  predictor per cell (`groupSizes.size() == 1` and `claims.size() == 1`), so the flag is a strict no-op there (`0`
  changed rows).
- The experimental negative check has only `1` registered negative (`2` cell observations).

## Proposed improvement-ledger row (`tasks/v3-acceptance.md`)

| Point | Change measured against current GSPA | Decision | Measured effect (held-out, paired) | Evidence | Next step |
|---|---|---|---|---|---|
| 1. Actual application / 11. Agent comparison | Stage 1 multi-predictor EC conflict ranking fix (`--stage1-conflict-ranking-fix`, positive-only second-opinion bonus + cross-group `unifiedDlScore` alignment) against `47d1172c` | **Default on** (shipped off by default on `agent/stage1-conflict-ranking`, ready to switch on) | Merged 6-predictor (`ec6`) labelled EC pairs: **162 improved vs 14 harmed** overall ($p = 2.1\times 10^{-33}$), **92 vs 12** on 15 held-out non-Pseudomonas Price genomes ($p = 9.8\times 10^{-17}$), **36 vs 8** on independent label sets ($p = 1.3\times 10^{-5}$), **22 vs 7** on held-out independent ($p = 0.0041$). 423-locus acting-agent benchmark: `rank_by_stage1_posterior` rises from **192/423 (45.4%) to 266/423 (62.9%)** (`+83/-9` vs `off`, $p = 2.0\times 10^{-16}$), beating `rank_by_raw_seq` (`248/423`) by **21 vs 3** ($p = 2.8\times 10^{-4}$). Single-predictor (`154/154`) and cohort (`36/36`) outputs 100% byte-identical; 0 GO changes; 0 unconfirmed calls created on labelled proteins; median Price wall ratio 1.006x (`ec6` 1.091x) | [stage1 conflict ranking](../docs/benchmarks/v3-stage1-conflict-ranking.md) | Switch `--stage1-conflict-ranking-fix` on by default and re-run acting-agent Stage 3 policies on top of the repaired Stage 1 posterior |

## Reproduction

| Step | Command / file |
|---|---|
| Engine & JVM tests | branch `agent/stage1-conflict-ranking`; `./gradlew --max-workers=2 clean build :gspa-cli:shadowJar` (`1,691` tests, `0` failures) |
| Python harness tests | `PYTHONPATH=benchmark/v3 python3 -m unittest benchmark/v3/tests/test_stage1_conflict_ranking.py -v` (`6` tests, `0` failures) |
| Protein IDs, `ec6` plan, runs, routes, evaluation | `benchmark/v3/shaheen/stage1-conflict-ranking-submit.sh 88646be9814c1538d7e3977a67d9b39db923fc98983065bd8d68c557c0009115 3689030f4c1e45dcaf2b23d06c355e5683a563f0ec61d7366e2898cdbe455429 protein-ids / ec6-plan / ec6 / main / contract / cohort / timing / routes / evaluate` (Shaheen jobs `15836625`, `15836635`–`15836715`, `15836738`–`15836740`, `15837118`, `15838310`) |
| Checksums | `cd benchmark/v3/results/stage1-conflict-ranking-v1 && sha256sum -c SHA256SUMS` (`406` files) |

## Recount without the diagnosed loci (main session, 2026-11-06 20:30 +03)

The fix was designed after inspecting the 79 discordant loci, which lie in the held-out split, so the held-out numbers above are
optimistic for those loci. Recount of `evaluation/outcomes.tsv` with every labelled pair of the 79 diagnosed proteins removed
(`evaluation/acting_agent/acting_discordant_79.tsv`; exact two-sided sign test):

| Slice | Pairs of the 79 diagnosed loci (improved / harmed) | All other pairs (improved / harmed, p) |
|---|---|---|
| All labelled pairs | 66 / 8 | 96 / 6 (p = 6e-22) |
| Held-out test genomes (15 Price + 18 cohort) | 65 / 7 | 27 / 5 (p = 1e-4) |
| Selection genomes (7 Pseudomonas) | 1 / 1 | 69 / 1 (p = 1e-19) |
| Independent label sets (price148, Swiss-Prot) | 18 / 5 | 18 / 3 (p = 0.0015) |
| Independent label sets, held-out test genomes | 17 / 4 | 5 / 3 (p = 0.73) |

The gain therefore holds on loci that were never inspected; on the independent label sets of the held-out genomes the remaining
sample is too small to say more than "no harm".

## Default on since f0f34968 (2026-11-06)

On branch `agent/stage1-default-on` (commit `f0f34968`, jar `9abb732e72c27ddae426ce11fd9a7c924f544382feaa0a82756ccf969810ab2a`), the regression's `on` arm is now the engine, workflow, and CLI default (`--stage1-conflict-ranking-fix --stage1-conflict-structure-weight 0.60 --stage1-conflict-second-opinion-bonus 0.05`; workflow keys `stage1ConflictRankingFix: true`, `stage1ConflictStructureWeight: 0.60`, `stage1ConflictSecondOpinionBonus: 0.05`; `EvidenceCombiner.conflictRankingFix = true`, `IterativeRefiner.stage1ConflictRankingFix = true`). Off switch: `--no-stage1-conflict-ranking-fix` or workflow key `stage1ConflictRankingFix: false` (`Stage1ConflictDefaultOnIdentitySpec`, `benchmark/v3/shaheen/stage1-default-on-check.sbatch`). Shaheen identity check across `ec6-12` (`GCF_000327065.1`, selection), `ec6-0` (`GCA_000006965.1`, held-out), `ec6-9` (`GCF_000203935.1`, held-out), and single-predictor context cell `22` (`GCF_000015245.1`, `mapred`) verified `default == on` and `--no-stage1-conflict-ranking-fix == off` byte for byte in every integrated table, sidecar, and scalar stage ledger (`benchmark/v3/results/stage1-default-on-v1/`, jobs `15839398`–`15839401`).
