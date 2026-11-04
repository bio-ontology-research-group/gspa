# Plan: operon co-annotation of enzyme numbers (EC branch of the genomic context prior)

Date: 2026-11-04. Status: FROZEN (see the FROZEN line); its SHA-256 is recorded in
`PLAN_SHA256` before any held-out outcome is read. Later changes are appended under "Deviations", dated; the body
above that heading is not edited after freezing. Design source: `docs/benchmarks/v3-options-contig-context.md`,
option A with option B as an extra arm. Ledger rule: top of `tasks/v3-acceptance.md` (2026-11-04).

## 1. What has been seen before this plan

- Design-time label counts (`docs/benchmarks/v3-options-contig-context.md`, and the label-only table in section 4
  below): labels, layouts and KEGG module membership only. No arm of this benchmark has been evaluated.
- Row 5 (`docs/benchmarks/v3-row5-masked-context.md`) used the same 40 genomes, claim sets and gap observations;
  its loci were gapsmith gaps and almost never operonic. Its outcomes on the masked loci are known; they are not
  re-used as outcomes here.
- The arm-a (baseline) runs exist before freezing only to provide the genome's derived gap records
  (`<out>.gaps.jsonl`, which depend on the gapsmith observation and ec2go, not on claims or labels) for the B-arm
  reach count. No arm-a score is read before freezing.

## 2. Mechanism under test

Engine: branch `agent/operon-ec-prior` (3.1.0-dev, on top of the gap-prior EC-namespace repair). New flag
`--operon-ec-prior`, off by default; default output byte-identical to the parent commit. With the flag on, for each
EC candidate (g, e): if a gene h != g in g's neighbourhood has an EC claim with stage-1 likelihood >= 0.5 for an
enzyme e' that shares a KEGG module with e (module membership from the `--modules` KEGG module table, complete EC
numbers only; e' = e allowed), the candidate gains a fixed log-odds weight (x alphaGapCtx = 1.5 when e is the EC of a
derived pathway gap). Never a reduction, never a new candidate. Anchors use likelihoods (evidence before priors), so
the branch cannot chain on its own boosts.

Windows: `op` = same operon (consecutive same-strand genes, intergenic distance <= 300 bp, the production rule);
`g3` = three genes on each side, either strand; `bp5k` = midpoints within 5 kb, either strand.
Weights: 0.5, 1.0, 1.5 log-odds.

## 3. Cells, arms and claim sets

Cells: genome x claim set, 172 in total, from the row-5 claim-set registry (`row5-masked-context-v1/registry/
claim_sets.json`, unchanged): 40 genomes with DIAMOND Swiss-Prot contract claims (22 Price, 18 cohort); the 22 Price
genomes also with the six Price predictors (CLEAN, DeepProZyme, GraphEC filtered label-free to each protein's top-10
ECs and each EC's top-64 proteins; EnzBERT, MAPred, TopEC as published). Every arm uses the unmasked gapsmith
pathway observation of the genome (`row5 inputs/observations/unmasked-<genome>.json`), default priors, the RLC
suggester as in row 5, and `--gap-prior-ec-namespace-fix`.

| Arm | Change from `a` |
|---|---|
| `a` | none (baseline: stage 1 + default priors + gap-prior repair) |
| `b_<win>_<k>` | EC branch on, window win, weight k (9 settings) |
| `bgap_<win>_<k>` | EC branch on, gap ECs only (option B), 9 settings |
| `noop` | EC branch on, weight 0 |
| `ashuf` | `a` on the shuffled layout |
| `bshuf_<win>_<k>` | `b` on the shuffled layout |
| `brand_<win>_<k>` | `b` with anchors from the neighbourhood of a random gene whose neighbourhood is disjoint from g's (engine control mode, seed 20261104) |

Shuffled layout: within each contig, protein identities permuted across positions (seeded per genome from
20261104), so coordinates, strands and operon sizes are kept; written once by `design.py shuffle`.

All arms are run on all cells (labels never enter the engine). Only the contrasts named below are judged.

## 4. Loci and scopes

A locus is a labelled (genome, protein, complete EC) pair (`benchmark/v3/operon_ec_prior/registry.py`).

| Label set | Scope | Loci | Placed | With a KEGG module | Same-module labelled neighbour, op / g3 / bp5k | Same, shuffled layout op / g3 / bp5k |
|---|---|---:|---:|---:|---|---|
| Fitness Browser reannotations not in Price-148 (21 Price genomes) | held-out, primary | 643 | 643 | 424 | 178 / 189 / 192 | 0 / 0 / 0 |
| Swiss-Prot experimental ECs, cohort calibration + test genomes (6) | held-out, secondary | 103 | 103 | 51 | 18 / 18 / 18 | 2 / 0 / 0 |
| Swiss-Prot experimental ECs, Price genomes | held-out, secondary | 35 | 35 | 12 | 2 / 2 / 2 | 0 / 0 / 0 |
| Price-148 | seen (reported, not judged) | 151 | 151 | 79 | 24 / 31 / 31 | 0 / 0 / 0 |
| Swiss-Prot experimental ECs, cohort train genomes (11) | development | 232 | 232 | 125 | 30 / 30 / 30 | 0 / 0 / 0 |

Cohort loci are evaluated under the DIAMOND claim set only (the predictors were not run on the cohort); Price loci
under all seven claim sets. Experimental negatives on these 40 genomes: one GOA NOT row (GO term, cohort); the role
registry's negatives lie on model genomes outside this panel. The negative check therefore has almost no power and
is reported as such.

Reach with claim anchors (raw claim score >= 0.5 on a neighbour as a proxy for the stage-1 call) and the B-arm reach
(labelled EC is a derived gap EC of its genome) are counted by `design.py reach` before freezing and entered in
section 9.

## 5. Outcomes

Per locus x claim set and contrast X -> Y, three indicators: call (score >= 0.5), protein top-1 (labelled EC is the
protein's unique top EC), gene-for-EC (the protein is the genome's unique top protein for the EC). Improved: an
indicator gained, none lost. Harmed: an indicator lost (mixed counts as harmed). Code: `compute_indicators` and
`classify_locus_outcome` from `benchmark/v3/row5_masked_context/evaluate.py`, unchanged.

Cost and harm elsewhere, per contrast, summed over held-out cells: changed scores, new and lost calls genome-wide,
new EC calls, new calls on labelled proteins for ECs outside their labels (unconfirmed calls created; unconfirmed
labels never count as wrong), experimental negatives gaining a call.

## 6. Parameter choice (development only)

On the 232 development loci (11 cohort train genomes, DIAMOND), for each of the nine `b` settings, contrast
a -> b. Choose the setting with the largest net (improved - harmed); ties: fewer harmed, then smaller weight, then
window order op < g3 < bp5k. The same setting is used for `bgap`, `bshuf` and `brand`. The evaluator refuses a
held-out run without the written choice file.

Fallback, fixed before freezing because the reach count of section 9 shows that no development locus has an anchor
called by the engine (0 of 232 under every window): if no development locus is discordant under any of the nine
settings, the same rule is applied to the seen Price-148 loci (all seven claim sets). Price-148 is never judged, it
shares genomes but no locus with the primary set, and this use is reported. If Price-148 is also all-zero, (op, 0.5).

## 7. Contrasts on held-out loci

| Id | Contrast | Role |
|---|---|---|
| C1 | a -> b (chosen setting) | primary |
| C2 | a -> bgap (chosen setting) | option B; descriptive only (dropped by the reach gate, section 9) |
| S1 | ashuf -> bshuf | control: real gene order removed |
| R1 | a -> brand | control: anchor from an unrelated neighbourhood |
| N1 | a -> noop | control: branch on, weight 0; must give identical outputs |
| I1 | a -> ashuf | control: baseline does not depend on the layout |
| sensitivity | a -> b at the other eight settings | reported, not judged |

## 8. Decision rule (frozen)

Primary set: held-out primary loci (Fitness Browser reannotations not in Price-148), pooled over the seven claim sets.

- Verdict "systematic improvement": one-sided exact sign test on discordant primary loci, p <= 0.05, and improved >=
  harmed in every primary claim set with >= 3 discordant loci, in every held-out label set (primary and the two
  secondary sets) with >= 3 discordant loci, and in each organism group with >= 3 discordant loci (Price
  calibration-split genomes = Pseudomonas/Stutzerimonas, Price test-split genomes = 11 other genera; cohort
  archaea / bacteria). If p <= 0.05 but a consistency condition fails: "inconsistent". If the harm sign test is
  p <= 0.05: "harm". Otherwise "no detectable effect". The genome-block bootstrap of the net (2,000 resamples) is
  reported, not judged.
- Controls pass when N1 gives byte-identical outputs in every cell and 0 discordant loci, I1 gives 0 discordant
  loci, and S1 and R1 each have p (improve) > 0.05 and a net below C1's net.
- Ledger decision for C1 (C2 is descriptive, section 9):
  - **Default on**: systematic improvement, controls pass, no experimental negative gains a call, no held-out label
    set with harmed > improved at >= 3 discordant loci, and unconfirmed calls created on labelled proteins not above
    the net gain. (Switching on by default still waits for a full regression run, as for the gap-prior repair.)
  - **Switch**: systematic improvement with controls passing, but unconfirmed calls created exceed the net gain, or
    the seen Price-148 set or a secondary set shows harmed > improved: shipped off by default with both sides in
    numbers.
  - **Not kept**: any other verdict, or controls fail.

## 9. B-arm reach gate and claim-anchor reach (filled before freezing)

Counted on 2026-11-04 by `design.py reach` (Shaheen jobs 15801577 and 15802224; tables
`design/reach_claims.tsv`, `design/reach_claims_gaps.tsv`, `design/reach_likelihood_gaps.tsv`). Anchors are either a
raw claim score >= 0.5 on a neighbour, or the engine's own stage-1 likelihood >= 0.5 read from the arm-a output
(`likelihood_logodds` column; evidence before priors, the quantity the branch uses; no posterior or outcome read).
Gap ECs: the arm-a `<out>.gaps.jsonl` of the DIAMOND cell (claim-independent).

| Scope | Loci | Same-module anchor in operon, any claim set: raw claims / engine likelihood | Locus x claim-set cells reachable (engine likelihood) op / g3 / bp5k | Labelled EC is a gap EC | Gap EC and engine anchor (operon) |
|---|---:|---|---|---:|---:|
| development (cohort train) | 232 | 7 / 0 | 0 / 0 / 0 | 2 | 0 |
| held-out primary (Fitness Browser) | 643 | 273 / 269 | 1127 / 1206 / 1239 | 14 | 3 |
| held-out secondary (two Swiss-Prot sets) | 138 | 6 / 6 | 27 / 27 / 27 | 2 | 0 |
| seen (Price-148) | 151 | 34 / 31 | 87 / 116 / 124 | 8 | 4 |

Engine anchors by claim set on primary loci (operon window): DIAMOND 13, CLEAN 226, DeepProZyme 230, EnzBERT 232,
GraphEC 105, MAPred 257, TopEC 64. The DIAMOND contract claims make few calls at >= 0.5 (4 to 352 EC calls per
genome in arm a), so DIAMOND cells can rarely anchor.

Decisions taken here, before any held-out outcome is read:
1. **The gap-restricted arm (option B) is dropped as a judged contrast**: 3 held-out primary loci are reachable
   (gap EC with an engine anchor in the operon), far below the threshold of about 40. Its runs exist (all arms are
   run) and C2 is reported as descriptive only.
2. The development set cannot choose a setting (0 reachable loci); the fallback of section 6 applies.

## 10. Compute

Shaheen, account k10018, `--exclude=nid00022,nid00497,nid01033`; outputs under
`/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v1/`; wrapper `benchmark/v3/shaheen/operon-ec-prior.sbatch`.
Arm `a` first (keeps its integrated TSV for the differences), then all other arms; other TSVs deleted after
retention. Retained per task: `cells/<genome>/<claim_set>/<arm>.retained.json`.

FROZEN: 2026-11-04, engine commit 6e9060ef on branch agent/operon-ec-prior (jar sha256 ed02312e…, `engine/jar.sha256`). Phase-2 arm runs were submitted (jobs 15802225–15802248) before freezing; none of their outputs is read before the SHA-256 of this file is recorded.

## Deviations

- 2026-11-04 14:10 (after all outcomes were read; no rule changed). The development evaluation found 0 discordant
  development loci under all nine settings, so the pre-registered fallback of section 6 chose the setting on the
  seen Price-148 loci: window bp5k, weight 1.5 (`evaluation-development/parameter_choice.json`). The held-out
  evaluation was run once, with C2 reported as descriptive (section 9). No arm, locus, rule or threshold was changed
  after freezing. `PLAN.md` differs from `plan_frozen.md` only by this Deviations entry.
