# Operon co-annotation of enzyme numbers: the EC branch of the genomic context prior

Status: complete (2026-11-04). Plan frozen before any held-out outcome was read:
`benchmark/v3/results/operon-ec-prior-v1/PLAN.md` (SHA-256 `c8cd2a4c…` in `PLAN_SHA256`, frozen copy
`plan_frozen.md`, one dated entry under "Deviations" that changes no rule). Design source:
`docs/benchmarks/v3-options-contig-context.md`, option A with option B as an extra arm. Engine: branch
`agent/operon-ec-prior`, commit `6e9060ef` (3.1.0-dev, on top of the gap-prior EC-namespace repair). Results folder:
`benchmark/v3/results/operon-ec-prior-v1/` (`SHA256SUMS`, `LARGE_FILES.tsv`); retained cell outputs on ws under
`/mnt/data2/leechuck/gspa-v3-data/operon-ec-prior-v1/`, raw outputs on Shaheen under
`/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v1/`.

## Question

The genomic context prior reads GO keys only, so it has never acted on an enzyme-number (EC) candidate, and every
held-out label set with experimental support is made of EC claims. Does an EC branch, which raises a candidate EC on
gene g when a neighbouring gene is already called for a step of the same KEGG module, put the right enzyme number on
the right gene more often than current GSPA, on held-out reannotations, without harm elsewhere?

## What was built

A new flag `--operon-ec-prior`, off by default (default output byte-identical: Spock identity spec, and the
weight-0 arm below reproduces the baseline in all 160 held-out cells). With the flag on, every EC candidate (g, e)
gains a fixed log-odds weight when a gene h != g in g's neighbourhood has stage-1 likelihood >= 0.5 for an EC that
shares a KEGG module with e (module table `kegg_modules.tsv`, complete EC numbers; the same EC counts). The weight is
multiplied by the existing `alphaGapCtx` (1.5) when e is the EC of a derived pathway gap; `--operon-ec-gap-only`
restricts the branch to such ECs (option B). Anchors use likelihoods, so the branch never chains on its own boosts.
It never lowers a score and never creates a candidate. Windows: `operon` (same strand, intergenic <= 300 bp, the
production rule), `genes` (k genes each side), `bp` (midpoints within a distance). A control mode takes anchors from
the neighbourhood of a seeded random gene whose neighbourhood is disjoint from g's. Report: `<out>.operon-ec-prior.json`.
Code: `OperonEcSupport.groovy`, `GenomicContextPrior.groovy`; tests `GenomicContextPriorEcSpec`,
`OperonEcPriorIdentitySpec`, `IntegrationWorkflowConfigSpec`; `./gradlew clean build` passes.

## Design in brief

| Element | Choice |
|---|---|
| Cells | 172 genome x claim-set cells from the row-5 registry: DIAMOND Swiss-Prot contract claims on 40 genomes; the six Price predictors on the 22 Price genomes (CLEAN, DeepProZyme, GraphEC filtered to top-10 ECs per protein and top-64 proteins per EC) |
| Arms | `a` = stage 1 + default priors + gap-prior repair, unmasked gapsmith observations; `b` (9 settings: windows op / g3 / bp5k x weights 0.5 / 1.0 / 1.5); `bgap`; controls `ashuf` / `bshuf` (protein identities permuted within contigs, operon sizes kept), `brand` (random-anchor mode), `noop` (weight 0). All 39 arms in every cell, 6,708 engine runs |
| Primary truth | 643 Fitness Browser EC reannotations on the Price genomes that are not Price-148 |
| Secondary | Swiss-Prot experimental ECs on the cohort calibration/test genomes and on the Price genomes; Price-148 seen |
| Outcome | per locus x claim set: call at 0.5, protein top-1, gene-for-EC; improved / harmed (mixed = harmed); one-sided exact sign test |
| Parameter choice | development loci (cohort train genomes); fallback to Price-148 if development is all-zero (fixed before freezing) |

## Reach, and what it decided before the outcomes were read

| Scope | Loci | Loci with an engine anchor of the same module (operon, any claim set) | Locus x claim-set cells reachable, op / g3 / bp5k | Gap EC with an engine anchor (operon) |
|---|---:|---:|---|---:|
| development (cohort train) | 232 | 0 | 0 / 0 / 0 | 0 |
| held-out primary | 643 | 269 | 1127 / 1206 / 1239 | 3 |
| held-out secondary | 138 | 6 | 27 / 27 / 27 | 0 |
| Price-148 (seen) | 151 | 31 | 87 / 116 / 124 | 4 |

Two consequences were written into the plan before freezing. The DIAMOND contract claims make between 4 and 352 EC
calls at >= 0.5 per genome, so the cohort genomes, which carry only DIAMOND claims, have no anchors at all; the
development set cannot choose a setting and the pre-registered fallback chose it on Price-148. And the gap-restricted
arm reaches 3 primary loci, far below the threshold of about 40, so option B is reported but not judged.

## Parameter choice (Price-148, fallback)

Development: 0 discordant loci under all nine settings (`evaluation-development/tables.md`).

| Window | Weight | Improved | Harmed | Net | p (improve) |
|---|---|---:|---:|---:|---:|
| op | 0.5 | 30 | 14 | 16 | 0.011 |
| op | 1.0 | 34 | 18 | 16 | 0.018 |
| op | 1.5 | 39 | 20 | 19 | 0.0092 |
| g3 | 0.5 | 40 | 15 | 25 | 0.00051 |
| g3 | 1.0 | 46 | 18 | 28 | 0.00031 |
| g3 | 1.5 | 53 | 19 | 34 | 3.8e-05 |
| bp5k | 0.5 | 43 | 17 | 26 | 0.00053 |
| bp5k | 1.0 | 49 | 20 | 29 | 0.00032 |
| **bp5k** | **1.5** | 56 | 21 | 35 | 4.1e-05 |

## Results on held-out loci

Loci x claim sets; primary = 643 Fitness Browser loci x 7 claim sets; secondary = 138 Swiss-Prot loci (cohort loci
under DIAMOND only); interval = genome-block bootstrap of the primary net (2,000 resamples).

| Contrast | Primary improved | Harmed | Net | p (improve) | p (harm) | Secondary improved / harmed | Price-148 improved / harmed | Net, 95 % interval | Verdict |
|---|---:|---:|---:|---:|---:|---|---|---|---|
| C1 `a -> b_bp5k_1.5` | 242 | 72 | 170 | 6e-23 | 1 | 4 / 10 | 56 / 21 | [101, 241] | inconsistent |
| C2 `a -> bgap_bp5k_1.5` (descriptive) | 1 | 4 | -3 | 0.97 | 0.19 | 0 / 4 | 1 / 8 | [-6, 0] | no detectable effect |
| S1 shuffled layout `ashuf -> bshuf` | 10 | 72 | -62 | 1 | 5.1e-13 | 0 / 4 | 6 / 25 | [-82, -43] | harm |
| R1 random anchor `a -> brand` | 4 | 72 | -68 | 1 | 1.8e-17 | 0 / 1 | 2 / 16 | [-95, -41] | harm |
| N1 weight 0 `a -> noop` | 0 | 0 | 0 | 1 | 1 | 0 / 0 | 0 / 0 | [0, 0] | identical outputs in 160 / 160 cells |
| I1 `a -> ashuf` | 0 | 0 | 0 | 1 | 1 | 0 / 0 | 0 / 0 | [0, 0] | identical outputs in 160 / 160 cells |

C1 by slice:

| Slice | Improved | Harmed | Net | p (improve) |
|---|---:|---:|---:|---:|
| DIAMOND (primary) | 12 | 1 | 11 | 0.0017 |
| CLEAN | 33 | 9 | 24 | 0.00014 |
| DeepProZyme | 65 | 16 | 49 | 1.8e-08 |
| EnzBERT | 14 | 11 | 3 | 0.35 |
| GraphEC | 47 | 19 | 28 | 0.00038 |
| MAPred | 65 | 14 | 51 | 2.6e-09 |
| TopEC | 6 | 2 | 4 | 0.14 |
| Fitness Browser (primary label set) | 242 | 72 | 170 | 6e-23 |
| Swiss-Prot, Price genomes | 4 | 10 | -6 | 0.97 |
| Swiss-Prot, cohort calibration/test | 0 | 0 | 0 | 1 |
| Price, Pseudomonas / Stutzerimonas genomes | 133 | 30 | 103 | 5.6e-17 |
| Price, eleven other genera | 113 | 52 | 61 | 1.2e-06 |

| C1, distinct loci | Only improved | Only harmed | Both, under different claim sets | Loci |
|---|---:|---:|---:|---:|
| held-out primary | 152 | 47 | 10 | 643 |
| held-out secondary | 2 | 5 | 1 | 138 |
| Price-148 (seen) | 26 | 8 | 4 | 151 |

Genomes with discordant primary loci: 21; improved > harmed in 17, harmed > improved in 4.

How the indicators move (C1, primary): every improved locus is one the branch boosted, and no call is ever lost.
Every harmed locus was not boosted itself; it lost protein top-1 (22) or gene-for-EC (51) because a competing EC on
the same protein, or another gene for the same EC, was boosted. Under the shuffled layout and the random anchor the
gains vanish (10 and 4) while the harm from boosted competitors stays at the same size (72 in both).

Cost on the 160 held-out cells (summed), with the sensitivity settings:

| Contrast | Changed scores | New calls (all EC) | Lost calls | Unconfirmed new calls on labelled proteins | Experimental negatives gaining a call |
|---|---:|---:|---:|---:|---:|
| C1 bp5k / 1.5 | 173,629 | 12,616 | 0 | 256 | 0 |
| op / 0.5 | 121,518 | 3,603 | 0 | 90 | 0 |
| op / 1.0 | 128,345 | 6,655 | 0 | 145 | 0 |
| g3 / 1.0 | 147,460 | 7,110 | 0 | 157 | 0 |
| bp5k / 1.0 | 173,655 | 7,909 | 0 | 162 | 0 |
| S1 shuffled | 117,971 | 4,424 | 0 | 37 | 0 |
| R1 random anchor | 98,600 | 3,793 | 0 | 33 | 0 |

| C1 cost by claim set | Cells | EC calls in `a` | New EC calls | Unconfirmed on labelled proteins |
|---|---:|---:|---:|---:|
| DIAMOND | 28 | 1,624 | 492 | 8 |
| CLEAN | 22 | 23,812 | 800 | 30 |
| DeepProZyme | 22 | 29,738 | 2,570 | 36 |
| EnzBERT | 22 | 28,154 | 729 | 4 |
| GraphEC | 22 | 26,076 | 1,921 | 47 |
| MAPred | 22 | 58,059 | 4,935 | 124 |
| TopEC | 22 | 44,394 | 1,169 | 7 |

The sensitivity settings on the primary set (`evaluation-heldout/tables.md`) all point the same way: net +96 to +170,
p <= 5e-12, every one "inconsistent" for the same reason.

## What this shows

Gene order carries the signal the design count promised. On the held-out Fitness Browser reannotations, raising a
candidate enzyme number when a neighbour is called for the same KEGG module corrects about three loci for every one
it harms, in every claim set and in both organism groups, and in 17 of the 21 genomes. The controls separate the
mechanism from the boost itself: with the same boost, the same candidates and a gene order that has been shuffled, or
with anchors taken from an unrelated neighbourhood, the gains disappear and only the harm remains. This is the first
contig test in this round in which contig information changes enzyme assignments for the better on held-out labels.

The harm is real and has one form. The branch never removes a call, but it pushes boosted competitors above the right
answer: another EC on the labelled protein, or another gene for the labelled EC. On the Swiss-Prot experimental ECs
of the Price genomes this harm outweighs the gain (2 loci only improved, 5 only harmed), which fails the frozen
consistency condition. The branch also adds many calls: 12,616 new EC calls over 160 cells at the chosen setting,
a 30 % increase for DIAMOND, and 256 new calls on labelled proteins for ECs outside their labels against a primary
net of 170. The smaller settings halve that cost (operon window, weight 0.5: 3,603 new calls, 90 unconfirmed) and
keep about half the gain.

The gap-restricted variant (option B) has nothing to work on: only 3 primary loci are both gap ECs and anchored, and
where it acts it harms more than it helps.

## Verdict and ledger decision

| Contrast | Frozen verdict | Ledger decision |
|---|---|---|
| C1 EC branch of the genomic context prior (bp5k, 1.5) | inconsistent: systematic gain on the primary set (242 vs 72, p = 6e-23, controls pass), but harmed > improved on the Price Swiss-Prot label set | **Not kept** (frozen rule: only "systematic improvement" can be default on or a switch). Also, unconfirmed calls created (256) exceed the net gain (170), which alone would have made it a switch |
| C2 gap-restricted branch | not judged (reach 3 loci); descriptively harm | Not kept |
| Controls | pass (weight 0 and baseline-on-shuffled byte-identical; shuffled and random-anchor controls show no gain) | |

The flag stays in the 3.1.0-dev engine, off by default, as an experimental option. Next step, if pursued: a new
pre-registered round that targets the one failure mode measured here, for example boosting a candidate only when the
competing genes for that EC (and the competing ECs on that protein) lack such an anchor, or using the smallest
setting; the choice set should not be Price-148 again, since the cohort genomes cannot anchor with DIAMOND claims.

## Limits

* The development set had no reachable locus, so the setting was chosen on Price-148, which shares its 22 genomes
  (not its loci) with the primary set. The choice rule favoured the largest boost; the operon window and smaller
  weights give the same direction with lower cost.
* Secondary sets are small where the branch reaches (27 locus x claim-set cells); the cohort genomes show nothing
  because DIAMOND anchors are rare there, not because the branch was tested and failed.
* Experimental negatives on these genomes: one GOA NOT row (a GO term the EC branch cannot touch). The negative check
  has no power.
* Unconfirmed calls are cost, not error; the Fitness Browser set is catabolic-operon rich by construction (most curated
  enzymes have a specific phenotype), so the size of the gain may not carry over to biosynthetic enzymes.
* Outcomes count locus x claim set; the distinct-locus table gives the per-locus picture.

## Reproduction

| Step | Command / file |
|---|---|
| Registry | `benchmark/v3/operon_ec_prior/registry.py` -> `registry/loci.json` |
| Observations, shuffled layouts, reach | `operon-ec-prior.sbatch` MODE=stage and MODE=reach (`design.py observations / shuffle / reach`); the 28 genomes shared with row 5 reproduce its unmasked observations byte for byte |
| Runs | `operon-ec-prior.sbatch` MODE=tasks with `jobs/a_*.tsv` (arm a, jobs 15802057–60) then `jobs/p2_*.tsv` (24 nodes, jobs 15802225–48); 6,708 tasks, 0 failures |
| Evaluation | MODE=evaluate SCOPE=development (job 15802898), SCOPE=heldout (job 15802953); `benchmark/v3/operon_ec_prior/evaluate.py` |
| Tests | `PYTHONPATH=benchmark/v3 python -m unittest benchmark/v3/tests/test_operon_ec_prior.py`; `./gradlew clean build` |
