# Operon support for enzyme numbers, round 3: a finite competition margin chosen on one genome group

Status: complete (2026-11-05). Plan frozen before any round-3 run: `benchmark/v3/results/operon-ec-prior-v3/PLAN.md`
(SHA-256 `d6f850ab…` at freezing, frozen copy `plan_frozen.md`; one dated Deviations entry, no rule changed). Engine
as round 2 (branch `agent/operon-ec-prior`, commit `f6ff6cc7`, jar SHA-256 `94ec5a66…`); benchmark code `3e066ad9`.
Results: `benchmark/v3/results/operon-ec-prior-v3/` (`SHA256SUMS`); raw outputs on Shaheen under
`/scratch/project/k10018/gspa-v3/out/operon-ec-prior-v3/`. Rounds 1 and 2: `v3-operon-ec-prior.md`,
`v3-operon-ec-prior-v2.md`.

All round-1 and round-2 outcomes had been read before this round, including pooled results at margins 1 and
infinity on these loci; margins 0.25, 0.5, 2 and 4 had never been run. The selection rule was fixed before any
per-group result was computed.

## Question

Round 2 showed that boosting an enzyme number only where no anchored competitor scores within a margin removes most
of the harm of operon support, but at margin infinity it also blocks most of the gain. Does a finite margin, chosen
on the seven Pseudomonas-group genomes, keep more gain without more harm on the other fifteen Price genomes?

## Design in brief

| Element | Choice |
|---|---|
| Mechanism | exclusive competition mode, window bp5k, weight 1.5 (round-2 setting); only the margin varies |
| Margin grid | 0.25, 0.5, 1, 2, 4 log-odds, infinity |
| Selection set | 7 Pseudomonas / Stutzerimonas genomes x 7 claim sets (49 cells): Fitness Browser (319) and Price-148 (78) loci |
| Selection rule | margins whose harm rate (harmed / discordant) is not above infinity's; largest improved - harmed; ties: larger margin |
| Test set | other 15 Price genomes x 7 claim sets (105 cells): Fitness Browser loci (324, primary); Price Swiss-Prot (35) and Price-148 (73) reported separately |
| Comparators | current GSPA (operon prior off), exclusive at margin infinity |
| Controls | shuffled gene order, random unrelated anchors, weight 0, baseline on shuffled layout |
| Outcome | per locus x claim set: call at 0.5, protein top-1, gene-for-EC; improved / harmed (mixed = harmed); one-sided sign tests; unconfirmed labels never wrong |

Runs: 343 on selection, 630 on test, 0 failures. Every arm shared with round 2 reproduced its output hash (777 of
777 cell x arm pairs).

## Selection

| Margin | Improved | Harmed | Net | Harm rate | p (improve) | Eligible |
|---|---:|---:|---:|---:|---:|---|
| 0.25 | 124 | 32 | 92 | 0.205 | 2.8e-14 | no |
| 0.5 | 109 | 22 | 87 | 0.168 | 2.4e-15 | no |
| 1 | 89 | 18 | 71 | 0.168 | 8.9e-13 | no |
| 2 | 65 | 13 | 52 | 0.167 | 9.0e-10 | no |
| 4 | 35 | 6 | 29 | 0.146 | 2.4e-06 | yes |
| infinity | 35 | 6 | 29 | 0.146 | 2.4e-06 | yes (chosen) |

Every finite margin up to 2 gains more than infinity on the selection genomes but harms at a higher rate, so the
rule keeps margin infinity; margin 4 behaves exactly like infinity here. The chosen arm and the margin-infinity
comparator are therefore the same arm, and the finite-versus-infinity contrast does not apply.

## Results on the test genomes

| Contrast | Fitness Browser improved | Harmed | Net | p (improve) | p (harm) | Price Swiss-Prot imp / harm | Price-148 imp / harm | Net, 95 % interval | Verdict |
|---|---:|---:|---:|---:|---:|---|---|---|---|
| chosen (= margin infinity) vs current GSPA | 30 | 8 | 22 | 0.00024 | 1 | 1 / 1 | 5 / 1 | [4, 41] | inconsistent |
| shuffled gene order | 1 | 11 | -10 | 1 | 0.0032 | 0 / 0 | 0 / 0 | [-18, -3] | harm |
| random anchors | 0 | 11 | -11 | 1 | 0.00049 | 0 / 0 | 0 / 1 | [-19, -5] | harm |
| weight 0 (105 / 105 cells identical) | 0 | 0 | 0 | 1 | 1 | 0 / 0 | 0 / 0 | [0, 0] | no effect |
| baseline on shuffled layout | 0 | 0 | 0 | 1 | 1 | 0 / 0 | 0 / 0 | [0, 0] | no effect |

| Claim set (Fitness Browser test loci) | Improved | Harmed | Net | p (improve) |
|---|---:|---:|---:|---:|
| CLEAN | 3 | 1 | 2 | 0.31 |
| DIAMOND | 5 | 1 | 4 | 0.11 |
| DeepProZyme | 5 | 3 | 2 | 0.36 |
| EnzBERT | 1 | 2 | -1 | 0.88 |
| GraphEC | 5 | 0 | 5 | 0.031 |
| MAPred | 7 | 1 | 6 | 0.035 |
| TopEC | 4 | 0 | 4 | 0.062 |

| Cost and harm form (105 test cells) | Value |
|---|---:|
| New EC calls | 583 |
| Lost calls | 0 |
| Unconfirmed new calls on labelled proteins | 2 |
| Experimental negatives gaining a call | 0 |
| Harmed loci: lost gene-for-EC / lost protein top-1 / lost call | 7 / 1 / 0 |
| Genomes with discordant loci: net positive / net negative | 7 / 2 |

## What this shows

The finite margins do not survive the selection rule. On the Pseudomonas genomes each step down from infinity
recovers more of round 1's gain, but the extra corrections come with proportionally more harm, so the harm rate
rises above that of margin infinity and the rule, fixed in advance to protect the harm reduction, keeps infinity.
The trade between gain and harm along the margin is smooth, with no margin that buys gain at infinity's harm rate.

On the fifteen test genomes the margin-infinity variant repeats what round 2 found on the pooled set: a significant
gain over current GSPA (about four corrections per harmed locus), almost no unconfirmed calls created, no lost calls,
and controls that show the gain comes from real gene order. The frozen consistency condition fails for the same
reason as in round 2: EnzBERT has one improved and two harmed loci. That condition rests on three discordant loci,
and the remaining claim sets all have improved >= harmed, but the rule was fixed before the result and is applied as
written.

## Verdict and proposed ledger decision

| Item | Result |
|---|---|
| Chosen margin (selection rule) | infinity |
| Test verdict (frozen) | inconsistent: 30 improved / 8 harmed, p = 0.00024; consistency fails on EnzBERT (1 / 2) |
| Finite margin vs infinity | not applicable (same arm) |
| Controls | pass |
| Frozen decision | not kept |

**Proposed ledger decision: Not kept.** Neither a finite margin nor infinity meets the frozen rule. A finite margin
is not supported: it was not chosen on the selection genomes because it raises the harm rate. The margin-infinity
variant stays in the 3.1.0-dev engine, off by default, as an experimental option. Its gain is consistent outside
EnzBERT, it creates few unconfirmed calls (2 here), and its controls pass. A later decision to make it a switch
should rest on a larger EnzBERT sample or on a rule that sets a minimum discordant count per claim set, fixed before
any new data are read.

Note for the ledger: round 2 recorded this variant as "not kept" (frozen verdict "inconsistent", worse than round 1
on its own loci). Round 3 does not change that entry.

## Limits

* All loci had been evaluated in rounds 1 and 2; the pooled margin-infinity result on the test genomes was known in
  aggregate. Only the selection rule and the split are new.
* The selection set is small (2,779 locus x claim-set pairs, 41 to 156 discordant per margin); the harm-rate
  comparison between margins rests on 6 to 32 harmed pairs.
* Finite margins were not run on the test genomes (plan: only the chosen margin and the comparators), so their test
  performance is unknown.
* Experimental negatives: no power, as in rounds 1 and 2.

## Reproduction

| Step | Command / file |
|---|---|
| Job lists | `benchmark/v3/operon_ec_prior/jobs_v3.py selection / test` -> `results/operon-ec-prior-v3/jobs/` |
| Stage, selection, test | `benchmark/v3/shaheen/operon-ec-prior-v3-submit.sh stage / selection / test` (selection jobs 15812486–89, choice 15812490; test 15812738–45; reproduction 15812746; evaluation 15812747) |
| Evaluation | `benchmark/v3/operon_ec_prior/evaluate_v3.py --mode choose / test / repro` |
| Tests | `PYTHONPATH=benchmark/v3 python -m unittest discover -s benchmark/v3/tests -p 'test_operon_ec_prior*.py'` |
