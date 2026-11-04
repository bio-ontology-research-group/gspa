# Plan: operon support for enzyme numbers, round 2 (competition-aware boost)

Date: 2026-11-04. Status: FROZEN (see the FROZEN line); its SHA-256 is recorded in `PLAN_SHA256` before any
round-2 outcome is read. Later changes are appended under "Deviations", dated; the body above that heading is not
edited after freezing. Round 1: `benchmark/v3/results/operon-ec-prior-v1/PLAN.md` and
`docs/benchmarks/v3-operon-ec-prior.md`. Ledger rule: top of `tasks/v3-acceptance.md` (improvement ledger,
2026-11-04).

## 1. What has been seen before this plan

- **All round-1 outcomes have been read**, including the 643 held-out Fitness Browser loci (primary), both
  Swiss-Prot secondary sets and Price-148. Round 1 at window bp5k, weight 1.5: 242 improved, 72 harmed on the
  primary set; the shuffled-layout and random-anchor controls kept the harm (72 each) and lost the gain (10 and 4).
  Every harmed locus was not boosted itself; it lost protein top-1 or gene-for-EC because a competing EC on the same
  protein, or another gene for the same EC, was boosted past it. 256 unconfirmed calls were created on labelled
  proteins; the Price Swiss-Prot loci went 4 improved / 10 harmed.
- The round-2 rules (section 2) were written from that aggregate harm mechanism. They were not fitted to
  individual loci, and no round-2 arm has been evaluated. Because the primary loci are the same as in round 1, the
  round-2 claims on them rest on the paired comparison against current GSPA, on the paired comparison against the
  round-1 branch, and on the controls; the design is informed by round 1 and this is stated wherever the result is
  reported.
- A one-cell dry run (section 10) checks that the engine runs, that disabled settings reproduce round-1 outputs
  byte for byte, and that the report carries the new counts. Its outcomes are not read.

## 2. Mechanism under test

Engine: branch `agent/operon-ec-prior` (3.1.0-dev). New option `--operon-ec-competition none|exclusive|relative`
(with `--operon-ec-prior`), default `none` = round-1 behaviour, byte-identical. Scores are stage-1 likelihood
log-odds, the evidence the anchors already use, so nothing chains on its own boosts. A candidate (g, e) is
*anchored* when round 1 would boost it: a gene h != g in g's window is called at stage-1 likelihood >= 0.5 for an EC
sharing a KEGG module with e. *Rivals* of (g, e): every other EC candidate on g (protein rivals) and every other
gene's candidate for e (gene rivals).

| Variant | Rule |
|---|---|
| `exclusive` (x) | Boost (g, e) by the fixed round-1 weight only if it is anchored and no anchored rival on either axis has a score within the margin of (g, e)'s score. Two anchored candidates that compete closely are ambiguous evidence, and neither is raised |
| `relative` (r) | The exclusive eligibility, then lift (g, e) to just above its best rival that is not boosted (by the score difference plus 0.1 log-odds), at most by the fixed weight; no lift if (g, e) already scores above every unboosted rival. Operon support then decides which candidate wins; it does not push a candidate that already wins, so it creates calls only where the winning rival was already called |

Margin: 1 log-odds or infinity (any anchored rival blocks). The weight is multiplied by alphaGapCtx = 1.5 for a
derived gap EC, as in round 1.

## 3. Cells, claim sets, inputs (reused from round 1, unchanged)

The 172 genome x claim-set cells, the claim-set registry (row 5), the locus registry
(`operon-ec-prior-v1/registry/loci.json`), the unmasked gapsmith observations, the shuffled layouts (seed
20261104), the gap-prior repair flag, the RLC suggester and the evaluator indicators are those of round 1, read from
the round-1 output folder on Shaheen. Loci, scopes and label sets: round-1 plan section 4.

## 4. Arms (56, all run on all 172 cells; labels never enter the engine)

| Arm | Change from `a` |
|---|---|
| `a` | none (current GSPA: stage 1 + default priors + gap-prior repair) |
| `b_bp5k_1.5` | round-1 branch at its chosen setting (reference) |
| `x_<win>_<k>_m<m>` | exclusive variant; win in {op, bp5k}, weight k in {1.0, 1.5}, margin m in {1, inf}: 8 settings |
| `r_<win>_<k>_m<m>` | relative variant, same 8 settings (k is the cap) |
| `ashuf`, `bshuf_bp5k_1.5`, `xshuf_*`, `rshuf_*` | the same on the shuffled layout (round-1 control) |
| `brand_bp5k_1.5`, `xrand_*`, `rrand_*` | anchors from a random unrelated neighbourhood (round-1 control mode, seed 20261104) |
| `noop`, `noopx`, `noopr` | branch on, weight 0 (round 1; exclusive; relative) |

Runner: `benchmark/v3/operon_ec_prior/run_cell.py` (arm flags in `arm_flags`, list in `all_arms_v2`), job lists
from `jobs_v2.py`. Retained per task as in round 1.

## 5. Outcomes

As round 1 (section 5 of its plan): per locus x claim set, call / protein top-1 / gene-for-EC; improved, harmed
(mixed = harmed); one-sided exact sign test. Cost per contrast on held-out cells: changed scores, new calls, lost
calls, new EC calls, unconfirmed new calls on labelled proteins, experimental negatives gaining a call. New in
round 2: the form of the harm (lost call / lost top-1 / lost gene-for-EC; harmed locus itself boosted or not), and
for the comparison with round 1 the cost difference.

## 6. Parameter choice (per variant, separately)

Round-1 rule, applied per variant over its 8 settings: development loci first (cohort train, DIAMOND); if no
development locus is discordant under any setting (round 1: 0 reachable, expected again), the seen Price-148 loci
(all seven claim sets). Maximise net (improved - harmed); ties: fewer harmed, smaller weight, window op before bp5k,
margin 1 before infinity. Controls use the chosen setting of their variant. Price-148 is never judged.
Code: `evaluate_v2.py --mode choose`; the held-out mode refuses to run without the written choice.

## 7. Contrasts on held-out loci

| Id | Contrast | Role |
|---|---|---|
| P-x | a -> x (chosen) | primary, exclusive variant against current GSPA |
| P-r | a -> r (chosen) | primary, relative variant against current GSPA |
| V-x, V-r | b_bp5k_1.5 -> x / r (chosen) | secondary: the variant against the round-1 branch (harm removed, gain kept?) |
| REF | a -> b_bp5k_1.5 | round 1 re-run (must reproduce round 1, section 9) |
| S-x, S-r, S-v1 | ashuf -> xshuf / rshuf / bshuf | control: real gene order removed |
| R-x, R-r, R-v1 | a -> xrand / rrand / brand | control: anchors from an unrelated neighbourhood |
| N-x, N-r, N-v1 | a -> noopx / noopr / noop | control: weight 0 must give identical outputs |
| I | a -> ashuf | control: baseline does not depend on the layout |
| sensitivity | a -> the other 7 settings of each variant | reported, not judged |

## 8. Decision rule (frozen)

Primary set: the 643 held-out Fitness Browser loci, pooled over the seven claim sets. Two primary contrasts (P-x,
P-r), so the significance level is 0.025 for each (Bonferroni); 0.05 elsewhere.

- Verdict per variant, as round 1: "systematic improvement" when the one-sided sign test on discordant primary loci
  gives p <= 0.025 and improved >= harmed in every primary claim set, every held-out label set (primary and the two
  Swiss-Prot sets) and each organism group, each with >= 3 discordant loci; "inconsistent" when significant but a
  consistency condition fails; "harm" when the harm test is significant; otherwise "no detectable effect". The
  genome-block bootstrap of the net is reported, not judged.
- Controls pass for a variant when its weight-0 arm gives byte-identical outputs in every cell and 0 discordant
  primary loci, `a -> ashuf` gives 0 discordant primary loci, and its shuffled and random-anchor controls each have
  p (improve) > 0.05 and a net below its primary net.
- Ledger decision per variant (improvement ledger, 2026-11-04):
  - **Default on (after a full regression run)**: systematic improvement, controls pass, no experimental negative
    gains a call, no held-out label set and not Price-148 with harmed > improved at >= 3 discordant loci,
    unconfirmed calls created on labelled proteins not above the primary net, and not worse than round 1 on the
    primary loci (V contrast, harm sign test p > 0.05).
  - **Switch**: systematic improvement with controls passing, but one of the other conditions fails; shipped off by
    default with both sides of the trade in numbers.
  - **Not kept**: any other verdict, or controls fail.
  If both variants reach the same decision, both are reported and the ledger records the one with fewer harmed
  primary loci (ties: fewer unconfirmed calls created).

## 9. Reproduction gate (before any outcome is read)

The arms shared with round 1 (`a`, `ashuf`, `noop`, `b_bp5k_1.5`, `bshuf_bp5k_1.5`, `brand_bp5k_1.5`) are re-run
with the round-2 engine. Their integrated outputs must have the same SHA-256 as round 1 in every cell
(`evaluate_v2.py --mode repro`, which reads hashes only). If any cell differs, the evaluation is not run; the cause
is found and recorded under Deviations first.

## 10. Compute

Shaheen, account k10018, `--exclude=nid00022,nid00497,nid01033`; outputs under
`/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v2/`; round-1 inputs read-only from
`/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v1/`. Wrapper `benchmark/v3/shaheen/operon-ec-prior-v2.sbatch`,
submit helper `benchmark/v3/shaheen/operon-ec-prior-v2-submit.sh` (stage, dryrun, submit, evaluate). Arm `a`
first (4 jobs, keeps its integrated TSV), then 55 arms x 172 cells = 9,460 tasks on 36 nodes, then the
reproduction gate, then choice and held-out evaluation. Dry run: one cell (GCF_000015245.1, MAPred claims), 13 tasks
(`jobs/dryrun.tsv`), one node, followed by the reproduction check on that cell; its retained files stay in `cells/`
and are reused by the full run (same engine), and only hashes and report counts are read from them.

Engine: commit f6ff6cc7 on branch agent/operon-ec-prior; jar `engine/gspa-3.1.0-dev-operon-v2.jar`, SHA-256
94ec5a6643a5b665540a984c2f0b38e9f074ca6cdd984834ef7f68dee5daf78d (`engine/jar.sha256`). Benchmark code: commit
afb46faf.

Dry run before freezing: Shaheen jobs 15806932 (13 tasks, 0 failures) and 15806933 (reproduction check on the
one cell: `a`, `noop`, `b_bp5k_1.5` equal to round 1). Only hashes and engine report counts were read.

FROZEN: 2026-11-04, engine commit f6ff6cc7 on branch agent/operon-ec-prior (jar sha256 94ec5a66…, `engine/jar.sha256`), benchmark code commit afb46faf. No round-2 outcome has been read.

## Deviations

- 2026-11-04 (after the full run was submitted, before any outcome was read; no rule changed). At the
  coordinator's request a descriptive breakdown of gene-rival blocks was added: `rival_breakdown.py` (sbatch
  MODE=breakdown) recomputes the exclusive-mode blocking test from the arm-a likelihoods and classes each block by
  whether a blocking rival lies in the same operon as the candidate. It reads no label, is checked against the
  engine's own block counts, and enters no decision.
- 2026-11-04 (after all outcomes were read; no rule changed). Reproduction gate passed (1,032 / 1,032 cell x arm
  hashes equal round 1, job 15807052). Choice (jobs 15807849): development all-zero again, so Price-148 chose
  bp5k / 1.5 / margin infinity for both variants. Held-out evaluation run once (job 15807850).
