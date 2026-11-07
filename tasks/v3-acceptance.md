# GSPA: implementation and acceptance of all twelve audit requirements

## Improvement ledger: the rule from 2026-11-04 (current)

Robert set this rule on 2026-11-04. It replaces the fixed pass marks below, such as "precision ≥ 0.75" or "≥ 20 loci".

- GSPA improves by stacking small changes that are measured to be reliable. Each change is compared with the GSPA
  it would modify, on the same held-out cases, before it is accepted. Earlier pass marks are not used to judge it.
- **Reliable** means a paired comparison on held-out data that is consistent. It holds across label sets,
  predictors and organism groups, it is significant where the sample allows a test (sign test, p ≤ 0.05), and it
  causes no measured harm elsewhere. Controls must pass.
- **Default on**: the change improves the main measure with no reliable harm. It is switched on by default after a
  full regression run.
- **Switch**: the change trades one measure for another, for example precision against recall. It ships off by
  default as a documented option, with both sides of the trade in numbers.
- **Not kept**: the change gives no measured gain, or reliable harm. It is recorded here and stays out of the
  default.
- **Verified**: the point is about correctness, not accuracy. Routes, adapters and reports either agree with
  independent checks or they do not.
- Unconfirmed labels never count as wrong. Plans are frozen before results are read, and later changes are dated.

| Point | Change measured against current GSPA | Decision | Measured effect (held-out, paired) | Evidence | Next step |
|---|---|---|---|---|---|
| 1. Actual application | Integration (stage 1) over raw predictor scores, six predictors, 22 Price genomes | Default on (already) | Top-1 unchanged for every predictor. Calibration error lower for all six (CLEAN 0.392 → 0.198). Fewer unconfirmed calls at 0.5 | [Price rc](../docs/benchmarks/v3-price-rc-evaluation.md), [calibration](../docs/benchmarks/v3-price-calibration-context.md) | None |
| 1. Actual application | Taxon/EC consistency fix | Default on (already) | Calls forbidden in bacteria 465 → 0 across six predictors. No Price top call changed | [taxon fix](../docs/benchmarks/v3-price-taxon-fix.md) | None |
| 1. Actual application | Stage 2B on Price-148 | Not kept | Improves no predictor. The README's +0.10 F-max is not reproduced | [Stage 2B](../docs/benchmarks/v3-price-stage2b.md) | None |
| 2. Routes and state | CLI, batch, Nextflow and web routes | Verified | Byte-identical outputs across routes on real genomes (484,202 rows); requested, missing, failed and no-work states agree | [routes](../docs/benchmarks/v3-routes-reporting-closure.md), [learned/cohort](../docs/benchmarks/v3-routes-learned-cohort.md) | Run the Nextflow predictor containers |
| 3. Predictors | Eleven more tool adapters and failure handling | Verified | Raw claims equal an independent oracle; every injected failure gives its typed outcome | [adapters](../docs/benchmarks/v3-adapter-certification.md) | SignalP 6 / DeepTMHMM need offline builds |
| 4. Learned inference | Learned stage (contract-v3 models) on Price with contract-bearing claims | Switch | Gains 6 reference pairs at 0.5 with no harm, but loses 2 top-1 answers. Supported precision 0.34–0.37 | [Price contract](../docs/benchmarks/v3-price-contract-learned.md) | A larger paired test |
| 4. Learned inference | Positive-unlabelled training (after PU-GO), at the planned prior | Not kept | Calibration error lower (0.081 vs 0.094). But precision lower (0.179 vs 0.250) and it calls 4 of 6 experimental negatives against 0 | [PU round](../docs/benchmarks/v3-row4-pu-learning.md) | More reviewed negatives (22 queued plus model-genome GOA NOT), then choose the prior on one set and test it on another; the low prior (0.20) looked better but cannot be chosen fairly yet |
| 5. Reaction context | Gap prior with the EC-namespace repair and GO-image boost (3.1.0-dev, `--[no-]gap-prior-ec-namespace-fix`) | **Default on** (since 2026-11-05, development/v3.0.0 at 2aa14f81; off switch reproduces the release; context weighting stays off) | 47 improved, 2 harmed of 253 held-out cases (p = 2.2e-12). 0 harm to other labelled genes. Consistent across label sets, predictors, domains and gap kinds. Sham control 0 of 195 | [masked context](../docs/benchmarks/v3-row5-masked-context.md), [full regression](../docs/benchmarks/v3-gapfix-regression.md) | Full regression done (2026-11-04): flag off byte-identical to the release; on real gaps 11 improved / 3 harmed labelled pairs (p = 0.029), Price 10 / 1, cohort 4 / 4; no labelled call lost; 8 unconfirmed calls; GO calls move to the EC number of the same function (DIAMOND −228 GO calls, 215 reappear as EC; 1 experimental GO call lost, 0 gained). Blocker: evidence integration about 3.5× slower on dense predictor tables. Speed fix done (2026-11-04, branch agent/gapfix-speed 7fdc83cc/0c07c16b): all 132 cells byte-identical (flag on and off vs v1; flag off vs release); dense cells flag on 106 → 24 min (CLEAN), 107 → 24 (GraphEC), 71 → 17 (DeepProZyme), now faster than the old flag-off run; peak memory with flag on within a few GB of flag off. GO image boost added at Robert's request (2026-11-05, branch agent/gapfix-go-boost d35403d8, plan 1f13ff66…): a rescued EC also boosts its ec2go GO terms. Flag off still identical to release (154 / 154 Price cells, cohort 18 × 2); EC outcomes identical to the speed-fix run (13 improved / 5 harmed vs off, p = 0.048, 0 / 0 vs previous on); GO calls lost vs off: DIAMOND 228 → 13, cohort 86 → 6 per claim set; experimental GO calls lost 0; runtime and memory unchanged. Switched on by default 2026-11-05 (Robert): default and off switch checked byte-identical on Shaheen (dense CLEAN cell and DIAMOND cell) |
| 5. Reaction context | Context weighting of the gap prior (universal, pathway-only, organism-specific) | Not kept | Held-out improved/harmed 1/6, 1/2, 1/5. Harm on development loci | same | None |
| 5. Reaction context | Operon support for enzyme numbers: raise an enzyme on a gene when a neighbour within 5 kb is called for a step of the same KEGG module (3.1.0-dev flag `--operon-ec-*`, branch agent/operon-ec-prior) | **Switch** (frozen-plan verdict "inconsistent") | 643 held-out Fitness Browser enzymes × 7 claim sets: 242 improved, 72 harmed (p = 6e-23), gain in every claim set, 17 of 21 genomes net positive. Shuffled gene order: 10 improved, 72 harmed; random anchor: 4 / 72, so the gain comes from real gene order while the harm comes from the boost itself. Harm: competing enzymes or genes boosted past the right one. Cost: 256 new unconfirmed calls on labelled proteins, about 30 % more calls for DIAMOND. Price Swiss-Prot loci: 4 improved, 10 harmed | operon EC prior report (branch agent/operon-ec-prior, docs/benchmarks/v3-operon-ec-prior.md) | Boost only when competing genes or enzymes lack such a neighbour, to remove the measured harm (done, next row) |
| 5. Reaction context | Operon support, competition-aware: boost only when no anchored competing enzyme on the gene and no anchored other gene for the enzyme exists (`--operon-ec-competition exclusive`, margin unlimited) | **Default on** (since 2026-11-06, development/v3.0.0 at 47d1172c, `--[no-]operon-ec-prior`; off switch reproduces the previous default; no effect without a genome layout) (frozen-plan verdict "inconsistent", from EnzBERT 1 improved / 2 harmed on 3 loci) | 643 held-out enzymes × 7 claim sets: 60 improved, 10 harmed (p = 4e-10); Price Swiss-Prot 1 / 1; 11 unconfirmed calls, 961 new calls. Controls pass (shuffled 2 / 15, random anchor 1 / 18, weight 0 identical). Keeps a quarter of the round-1 gain with a seventh of its harm. The relative variant (36 / 10) adds nothing over it: not kept. A finite margin looked better (147 / 26) but was not the pre-registered choice | operon EC prior round 2 (branch agent/operon-ec-prior, docs/benchmarks/v3-operon-ec-prior-v2.md) | Round 3 (2026-11-05, plan d6f850ab…, frozen before any run): margin chosen on the 7 Pseudomonas-group genomes = unlimited; on the other 15 genomes vs current GSPA 30 improved / 8 harmed (p = 0.00024), Price Swiss-Prot 1 / 1, Price-148 5 / 1, 583 new calls, 0 lost, 2 unconfirmed; controls pass (shuffled 1 / 11, random anchors 0 / 11, weight 0 identical). Frozen verdict again "inconsistent" from EnzBERT 1 / 2 on 3 loci. Full regression done 2026-11-05 on top of the gap-prior default (branch agent/operon-regression 2f11ffcd, plan e4b336a3…, docs/benchmarks/v3-operon-regression.md): off identical to the base on all 154 Price cells and 36 cohort runs; labelled EC 36 improved / 5 harmed (p = 3.9e-07), 18 calls gained, 0 lost; independent label sets (Price-148, Price Swiss-Prot, cohort Swiss-Prot) 8 / 1 (p = 0.020), Fitness Browser loci 28 / 4; 4 unconfirmed calls (TopEC); GO unchanged; runtime ×1.08, memory ×1.01. No effect on full CLEAN, GraphEC, DeepProZyme matrices (every anchor blocked by a competitor). Switched on by default 2026-11-06 (Robert): default and off switch checked byte-identical on Shaheen (MAPred and DIAMOND cells). Limit for the release note: no effect on full CLEAN/GraphEC/DeepProZyme matrices |
| 5. Reaction context | Operon support, competition-aware with a finite score margin (`--operon-ec-competition-margin` 0.25–4) | Not kept (stays reachable through the flag) | On the 7 Pseudomonas-group genomes every finite margin gains more than the unlimited margin (0.25: 124 / 32; 1: 89 / 18; 2: 65 / 13) but at a higher harm rate (0.17–0.21 vs 0.15); margin 4 equals unlimited (35 / 6). The pre-registered rule therefore chose the unlimited margin; finite margins were not run on the test genomes | operon EC prior round 3 (branch agent/operon-ec-prior a872faf4, docs/benchmarks/v3-operon-ec-prior-v3.md) | – |
| 5. Reaction context | Regulons as context (experiment 3, 2026-11-06): enzyme support transferred between operons that share a transcription-factor binding motif (RegPrecise 3.2 + CollecTF, fenced; or de novo STREME motifs), through the operon-support path with the exclusive competition rule; plus GO process transfer onto HTH regulators | Not kept | Plan frozen before any run (72c794d5…, one dated deviation on the anchor threshold, recorded on the selection genomes). 33 test genomes, 3,359 labelled loci: known motifs 3 improved / 3 harmed (Fitness Browser 1 / 1), de novo motifs 0 / 0, degree-matched random regulons 5 / 2 — no signal above random. Cause: regulons hold about 29 proteins, so 99.9 % of the 1.12 M regulon-anchored candidates are blocked by the exclusive competition rule; only 1,325 keys were boosted. HTH GO transfer 0 / 0 on the 14 labelled regulators; random control equal. No-op identical in 123 / 123 cells; determinism 3 / 3 | [regulons](../docs/benchmarks/v3-ctx-regulons.md) (branch agent/context-regulons b8ed1f1c) | The exclusive gate is wrong for many-member regulons; a regulon-specific competition rule (margin within the regulon, not genome-wide) would be the next test, pre-registered |
| 5. Reaction context | Sensor kinases and what they sense (experiment 4, 2026-11-06): GO "response to X" terms for two-component sensors and response regulators from the KEGG modules of their adjacent and co-regulated operons | Not kept (cannot be tested on these genomes) | Plan frozen (7ba6c146…). Only 6 of the 1,595 sensor kinases and 2,187 response regulators in the 40 genomes carry experimental GO process labels (power gate 15). On those 6: 0 / 0 for every arm; 0 of 17 specific stimulus terms recovered. The adjacency-only arm fires on 1.5 % of two-component targets; adding regulons fires on 11.4 %, the same as random regulons (10.9 %), so the regulon part is noise | [sensors](../docs/benchmarks/v3-ctx-sensors.md) | Needs a curated sensor–stimulus benchmark (E. coli K-12, B. subtilis 168; ≥ 50 pairs) before it can be judged |
| 5. Reaction context | Conserved gene neighbourhoods across 20,515 species (experiment 1, 2026-11-06): genes called in every fenced AllTheBacteria species representative (85 M proteins), clustered into 5.3 M families; 101,528 family pairs adjacent in ≥ 10 genomes and ≥ 3 phyla enter the operon-support path as an extra neighbour relation (`--operon-ec-neighbourhood-*`, s_min 4.0, weight 1.0 chosen on the selection set) | Switch (off by default; weak positive) | Plan frozen before any run (8f09668f…; one dated deviation: the first off-arm baseline had been copied from the earlier operon round with its jar field overwritten; rerun with the current jar, enzyme scores identical in 171 / 171 cells, numbers unchanged). Held-out Price test loci (n = 2,268): added to current GSPA 6 improved / 2 harmed (p = 0.29), on the six family-excluded predictor sets 4 / 0 (p = 0.13); replacing the single-genome operon rule 12 / 25 (p = 0.047); held-out cohort 0 / 0; shuffled-family controls 0 / 0 (they never fire). Operon support itself vs none on the same cells 30 / 8. Determinism 6 / 6. About 270 core-hours for the species pipeline | [neighbourhoods](../docs/benchmarks/v3-ctx-neighbourhoods.md) (branch agent/context-neighbourhoods d65d532c) | The cross-species signal is real but almost entirely inside same-strand proximity; a wider window or pairs that are not adjacent in the genome at hand would be the next test |
| 5. Reaction context | Phylogenetic co-occurrence profiles for pathway holes (experiment 2, 2026-11-06): presence of the 86,291 informative families across 2,718 GTDB genera, correlation z-scores against the gap's known enzyme families, added to the gap prior (`--gap-prior-profile-*`, z_sat 5.0, weight 1.0) or replacing its uniform boost | Not kept | Plan frozen before any run (7b917f10…). Held-out masked loci (n = 134): added profile vs current gap prior 4 improved / 6 harmed (p = 0.75); unmasked Price test loci (n = 2,268) 0 / 6 (p = 0.03), no better than the genus-permuted control (2 / 5 and 0 / 4); profile replacing the uniform boost 6 / 30 (p = 7e-5). The gap prior itself vs none on the same masked loci 27 / 2 (p = 2e-6). Determinism 6 / 6 | [profiles](../docs/benchmarks/v3-ctx-profiles.md) (same branch) | None; co-occurrence at genus level is too coarse to rank candidates within one genome |
| 5. Reaction context | Structures to settle pathway-hole candidates (experiment 7, 2026-11-06): ESMFold models of every gap candidate (5,599 proteins) and of fenced Swiss-Prot reference enzymes of the gap ECs (1,070), scored as FoldSeek TM-score × pocket similarity (P2Rank pockets, superimposed centre distance or aligned-residue overlap), maximised over the fenced references of the gap's EC; the score enters the gap prior as an additive boost (`--gap-structure-mode prior`, cut 0.70 chosen on the selection set) or as a re-ranking of the gap candidates | Switch (off by default; needs the structure scores supplied as a file) — strongest lead of the context round | Plan frozen before folding (41ea8124…, no deviations). 8.6 H200 GPU-hours on Orix, 430 node-hours on Shaheen. Held-out Price test loci (n = 3,694): 6 improved / 1 harmed (p = 0.06), calls 1,073 → 1,077, top-1 1,656 → 1,657; masked row-5 test loci 3 / 0, all masked held-out loci 7 / 0 (p = 0.008); combined held-out 9 / 1 (p = 0.01). Re-ranking arm 6 / 2 on Price test and 2 / 3 on masked loci. Shuffled-EC structure controls 0 / 0 everywhere. 15 unconfirmed new calls on labelled proteins; cohort GO unchanged; experimental negatives 0 of 2 called; runtime 1.00×; determinism 78 / 78; baseline arm byte-identical to the operon default-on output in 190 / 190 cells (same jar for every arm) | [structures](../docs/benchmarks/v3-ctx-structures.md) (branch agent/context-structures a148f2e0; report reconciled with the code on 2026-11-06, outcomes unchanged) | Full regression as a default-on candidate once the structure scores come from the pipeline's own tooling (ProstT5 3Di + FoldSeek without GPU folding, or an ESMFold stage); test whether the pocket term matters |
| 5. Reaction context | Knockout fitness-defect agreement (experiment 6, 2026-11-06): single-enzyme knockouts in the draft metabolic model, simulated on the carbon and nitrogen media of the Fitness Browser screens (1,714 of 1,797 C/N experiments mapped, 22 Price genomes), compared with the measured mutant fitness; a competing EC is boosted when its predicted defect profile agrees with the measured one (MCC ≥ 0.30) | Not kept | Plan frozen before any run (8d51bea4…, no deviations). Primary non-circular label set (32 Swiss-Prot experimental EC loci in the Price test genomes): 0 improved / 0 harmed for every rule and all 36 sensitivity settings; shuffled-gene and permuted-condition controls 0 / 0. Cause: only 6 of the 32 loci have a measured C/N fitness defect and 2 have both a measured and a model-predicted one; 94 % of draft models need gap-filling on minimal media and alternative routes buffer single-enzyme knockouts (96 % of candidates predict no defect anywhere). Circular check on the Fitness Browser reannotation labels (derived from the same screens): 7 / 0 on 367 held-out loci (p = 0.016), 12 / 0 on all 747; Price-148 test loci 2 / 0. Determinism 3 / 3 genomes identical; 15.6 node-hours | [fitness](../docs/benchmarks/v3-ctx-fitness.md) (branch agent/context-phenotypes 139974c0) | Usable only where organism-specific mutant fitness screens exist; needs a label set with measured defects (dozens, not 6) before it can be judged |
| 5. Reaction context | Cofactor and maturation compatibility (experiment 14, 2026-11-06): 13 curated cofactor and maturation systems (B12, F420, PQQ, molybdenum cofactor, siroheme, biotin, lipoate, urease nickel insertion, NiFe and FeFe hydrogenase maturation, formate dehydrogenase, anaerobic ribonucleotide reductase, nitrous-oxide reductase, cytochrome c haem) with 52 dependent ECs, 132 cofactor-independent rival ECs and 75 Pfam 39.0 models scanned in all 40 genomes; a candidate EC whose cofactor the genome cannot make, import or insert is penalised (`--cofactor-mode penalty`), one whose maturation partner is present is boosted (`boost`); weights chosen on the selection set (penalty 1.0, boost 0.5) | Not kept (`--cofactor-prior`, off by default) | Plan frozen before any run (01b5b3b6…, no deviations; the choice job crashed after writing its decision file, and the selection table was re-rendered from that unchanged file after the test jobs had been submitted). Opportunity: 428 test loci, 39 of them cofactor-dependent. Selection set: boost 8 improved / 3 harmed (seven of the gains are urease subunits next to their nickel chaperones), penalty 1 / 3. Held-out test loci (n = 3,359): penalty 0 / 2, boost 0 / 2, both 0 / 3; on the 219 cofactor-dependent pairs 0 / 0, while the same rule with permuted systems harms 15 of 219 (p = 6e-5) and 19 overall, so the table is right but moves no held-out call. Cause: the penalised rivals already sit far below 0.5 and the prior does not renormalise the competing ECs of one protein; no held-out labelled locus lies within 10 kb of a maturation partner (all nine urease loci are in the selection genomes). Zero-weight arm byte-identical in 123 / 123 cells, determinism 6 / 6, no negative gains, one unconfirmed new call, median 50 s per cell; 1,235 runs, one jar for every arm | [cofactors](../docs/benchmarks/v3-ctx-cofactors.md) (branch agent/context-dependencies 25167e5c) | Restrict the boost to maturation partners within 10 kb and let the penalty act inside the per-protein competition rather than on each candidate alone; test on genomes with labelled urease, hydrogenase or nitrogenase loci outside the selection set |
| 5. Reaction context | Riboswitches as chemically specific local context (experiment 15, 2026-11-06): Infernal 1.1.5 with 38 bacterial riboswitch families from Rfam 15.1 scanned over the 60,841 operon 5' regions (500 bp upstream to 50 bp downstream) of the 40 genomes; a ligand-matched EC among the downstream genes would receive a bounded Stage 1 boost (`--riboswitch-prior`) | Not kept (underpowered; switch exists, off by default) | Plan frozen before any run (ff7e906b…, no deviations). 266 hits in 259 operons across 32 of 40 genomes, 0 hits in 60,841 composition-preserving shuffled upstream sequences; Rfam seed sequences fenced (manifest 757f47d7…). Reachable labelled loci: 0 in the selection genomes, 9 in the test genomes (8 EC, 1 GO process; one with a true EC matching the ligand class), below the pre-registered gate of 30, so no weight was tuned and no outcome was read | [riboswitches](../docs/benchmarks/v3-ctx-riboswitches.md) (branch agent/context-dependencies 25167e5c) | Needs a Bacillota or Actinomycetota label set with at least 30 riboswitch-regulated enzymes or transporters; bound the propagation by terminators rather than intergenic distance |
| 5. Reaction context | Biochemically credible competition in operon EC support (experiment 10, 2026-11-07): the operon rule's veto of rival ECs on a protein is restricted to rivals the protein could actually catalyse, judged from a fenced Swiss-Prot table of 100,568 proteins (75,446 catalytic, 10,578 accessory, 14,520 non-enzymatic domain) at EC4 resolution with rivals below likelihood 0.05 ignored (`--operon-ec-competition eligible`, setting chosen on the selection set); a domain-only variant and a random-veto-removal control run beside it | Not kept (switch, off by default) | Plan frozen before any run (f8c36660…, no deviations in the plan; one campaign note: the cells were rerun once after a jar fix so that every arm shares one jar, the off arm passes `--no-operon-ec-prior`; the choice rule is mechanical, reads selection genomes only, and gave the same setting before and after the rerun). Opportunity 232 held-out loci where the two rules differ. Selection set vs the current rule: 8 harmed / 25 improved. Held-out Fitness Browser test loci (n = 2,268 locus × predictor pairs): 5 harmed / 16 improved (p = 0.013), but the random-veto control gives 7 / 18, the same gain, and head-to-head eligible vs random 18 / 16; Price Swiss-Prot 3 / 0, Price-148 1 / 0, cohort 0 / 0; all held-out 9 / 16 (p = 0.12). So the gain comes from vetoing less, not from knowing which rivals are credible. Domain-only variant: all held-out 36 harmed / 64 improved (loci 31 / 55, p = 0.006) with the gains in DIAMOND cells (2 / 26) and the cohort (2 / 21) and harms on Price-148 (8 / 1) and two learned predictors. Zero-weight arm identical 123 / 123, shuffled layouts 2 / 5, random anchors 11 / 1 (harm, as expected), determinism 3 / 3, about 0.4 s per cell extra; 1,407 runs, 69 node-hours | [competition](../docs/benchmarks/v3-ctx-competition.md) (branch agent/context-competition 1b9867a7) | The operon veto is too eager in general; test a weaker veto (margin instead of exclusivity) against the random-removal control, and look at why the domain-only rule helps DIAMOND and the cohort but harms Price-148 |
| 5. Reaction context | Enzyme complexes as assemblies of roles (experiment 12, 2026-11-07): a catalogue of 138 enzyme complexes over 47 ECs; a subunit's EC claim is boosted when the other subunits of its complex sit in the same operon, a non-catalytic subunit's claim is penalised, and the annotation is role-qualified (`--complex-assembly-prior`, weight 0.4, penalty 1.5); controls: shuffled catalogue, partner subunits masked (single-subunit behaviour only), shuffled layouts | Not kept (switch, off by default) | Plan frozen before any run (9b38fcd2…, no deviations). Opportunity 55 held-out complex-EC loci and 89 multi-subunit role cases. Held-out Fitness Browser test loci (n = 2,268): 8 harmed / 6 improved; complex-EC loci 3 / 6 (test) and 5 / 8 (all); Price 0 / 0; cohort 2 / 2. Role registry (89 cases, 2,141 subunit × predictor pairs): intact prior 22 harmed / 25 improved, partner-masked control 0 / 25 (p = 3e-8), shuffled catalogue 11 / 1: every role gain comes from the single-subunit non-catalytic penalty, none from assembly; the assembly boost adds only harm. Zero-weight arm identical 123 / 123, determinism 3 / 3, 0.9 s per cell extra; 916 runs, 45 node-hours | [complexes](../docs/benchmarks/v3-ctx-complexes.md) (branch agent/context-competition 1b9867a7) | The non-catalytic-subunit penalty alone (no assembly boost) is the part worth retesting as a plain switch on a larger role-labelled set |
| 5. Reaction context | Conserved pathway position without local adjacency (experiment 11, 2026-11-07): protein families of the 20,515 fenced AllTheBacteria species representatives that recur inside or next to a multi-step module or pathway cassette (≥ 10 genomes, ≥ 3 phyla; 5,399 family–module–step rows); a family member in a target genome whose module is present (≥ 2 other steps called) receives a bounded Stage 1 boost even when its gene is dispersed (`--pathway-position-prior`, s_min 2.0, s_sat 6.0, weight 1.5 chosen on the selection set) | Switch (off by default); the measured gain is mostly a family-consensus homology vote gated by pathway presence, not cassette position, so it is not a default-on candidate as described | Plan frozen before discovery (69a3ba18…, no deviations; the hand-back misquotes the hash). Opportunity 94 held-out loci (63 non-local). Selection set 25 improved / 12 harmed. Held-out Fitness Browser test loci (n = 2,268): 49 improved / 1 harmed (p = 5e-14), all in the non-local stratum; family-excluded predictors 26 / 0, DIAMOND 23 / 1, cohort 8 / 2, all held-out 57 / 3; masked loci 0 / 0; rewired family–module table 5 / 2; leave-phylum-out 28 / 1; no negative gains; determinism 6 / 6; 1.31× time; 1,913 receipts, one jar; the selection genomes finished (03:10) and the choice was written (03:15) before any held-out cell existed (03:32 on). Mechanism check (files in ~/tmp/gspa-v3-agy/ctx2-positions/mechanism-check): of the 57 improved cells, 55 are proteins whose AllTheBacteria family (matched at 32–77 % identity) already carries a fenced Swiss-Prot consensus EC equal to the label (51 at EC4, 4 at EC3), and the code matches directly on that anchor; only 2 go through the inference of a missing cassette step that the plan describes. The family-excluded channel removes DIAMOND hits at ≥ 30 % identity by design, so its 26 / 0 is that information coming back through the family table and does not count; the DIAMOND and cohort gains (31 / 3) are real paired gains over current GSPA, but they come from a second homology vote that lifts claims from 0.2–0.5 to just above 0.5 when a pathway is present. The rewired control destroys the pathway gate together with the position signal, so it does not separate the two | [positions](../docs/benchmarks/v3-ctx-positions.md) (branch agent/context-neighbourhoods-2 21492743) | Run the mechanism controls before any default-on test: (a) family-consensus EC vote with the pathway-presence gate and no position table, (b) position table with the anchor path disabled; keep only what (b) adds over (a), and if (a) explains the gain, present the switch as a family-vote-plus-pathway prior |
| 5. Reaction context | Gene fusion and fission as partner evidence (experiment 13, 2026-11-07): fusion pairs discovered in the same 20,515 species; a split partner of a fusion seen in ≥ 3 genera receives a bounded Stage 1 boost (`--fusion-prior`, min genera 3, s_sat 4.0, weight 1.0 chosen on the selection set) | Not kept (switch, off by default) | Plan frozen before discovery (cc39a642…, no deviations). Opportunity 1,069 held-out proteins matching a fusion pair, but 955 of them are themselves multi-domain fusions in the target genome and only 196 are split and non-local. Selection set 5 / 4. Held-out Fitness Browser test loci (n = 2,268): 4 improved / 2 harmed (p = 0.34); family-excluded 0 / 0; cohort 0 / 0; rewired 1 / 1; leave-phylum-out 2 / 2; determinism 6 / 6; 4.89× time on the learned-predictor routes because the EC3 fallback evaluates 393,197 candidate keys. Cause: the benchmark genomes mostly carry the fused form, and when split partners are subunits sharing one EC, boosting one displaces the other | [fusions](../docs/benchmarks/v3-ctx-fusions.md) (branch agent/context-neighbourhoods-2 21492743) | Only worth retesting with a label set rich in split enzymes and with the EC3 fallback removed |
| 5. Reaction context | Rival-aware structure evidence for pathway-hole candidates (experiment 8, 2026-11-07): ESMFold + P2Rank + FoldSeek (GPU) and ProstT5 3Di + FoldSeek (CPU) scores of each candidate against fenced references of the target EC and of its rival ECs (1,817 new rival structures, 4.6 GPU-hours); plain prior (`--gap-structure-mode`) and margin gate (target minus best rival ≥ 0.1–0.3, `--gap-structure-rival-margin`) | Not kept (switches, off by default) | Plan frozen before any score table (9a46dae4…, one deviation before any cell: FoldSeek probability replaced by 1/(1+e-value) on the 3Di route). Opportunity 85 held-out labelled loci. Selection set: plain prior 3 improved / 6 harmed. Held-out test (3,694 observations): plain prior 6 / 1 (5 / 1 loci, p = 0.11), CPU 3Di 6 / 2; masked held-out loci 7 / 0 and 8 / 0; margin gate 0 / 0 everywhere, because true rescues and harms both sit within 0.06 of their rival. A decoy control that scores each candidate against its best rival EC as if it were the target gives the same 6 / 2 and 8 / 0, and permuted references give 0 / 0: structure identifies the superfamily, not the substrate, so its gains come from the pathway hole naming the reaction. Zero-weight arm identical 190 / 190; one jar in 2,051 receipts; Spock 1,710 tests pass. The CPU 3Di route matches the GPU route without folding | [structures round 2](../docs/benchmarks/v3-ctx-structures-2.md) (branch agent/context-structures-2 a076059f) | Structure is not a specificity signal at this resolution; close unless pocket-residue or docking evidence is added |
| 5. Reaction context | Demand-directed candidate retrieval for supported pathway holes (experiment 9, 2026-11-07): when a predicted pathway has an open hole with at least two anchored steps and no protein above 0.5 for it, the hole's EC is searched against a fenced reference (Swiss-Prot with all panel taxa and 60 panel genera removed, exact and ≥ 95 % identical sequences removed, 179,268 entries; ECs with fewer than 5 entries topped up from the existing fenced gapsmith reference, 185,922 in all) with sensitive DIAMOND and phmmer; the top 5 hits enter the candidate table with a Stage 0 probability capped at 0.34 and are promoted only through the pathway gate (`--gap-retrieval`, minimum 0.22, rival margin 0.03) | Switch (off by default); strongest lead of round 2, but see the open items before any default-on test | Plan frozen before any run (89e017ca…, three dated deviations: a score-field mismatch, a post-registration change to admit only promoted candidates so that baselines stay byte-identical, the determinism genomes; the whole campaign was rerun after the change with one jar for all 11,850 cells). Opportunity: 61 held-out masked loci (51 supported), 89 reaction-called growth-test holes. Held-out masked loci, hidden gene removed: 57 improved / 0 harmed on 253 cells (p = 7e-18), 32 of 51 supported loci recovered / 0 harmed; attenuated 56 / 3 on supported cells; natural (unmodified inputs) 27 / 1 on supported cells, 17 / 1 on supported loci, no harm elsewhere. Random-hole control 0 / 0 on supported cells in every regime (5 seeds); against simply lowering the gap threshold everywhere 19 / 0 (removed) and 14 / 2 (natural), while that alternative harms 103 cells. Growth-test hold-out (25 genomes, 340 masked cases): recovered genes 45 → 62 (17 / 0, p = 8e-6), with the gene removed 0 → 51; unmasked precision 17 of 22 → 18 of 23. Unmasked 40-genome regression 1 / 0 on 1,637 labelled pairs, 3 unconfirmed new calls; determinism 3 / 3; engine overhead 3–8 %, retrieval precompute 4 s per proteome. Independent check (2026-11-07): the 60 held-out true genes have no Swiss-Prot sequence from another genus at ≥ 95 % identity, and the retrieval scores they received match the best other-genus Swiss-Prot hit (e.g. 87, 89, 83 % identity), so the genus fence was applied. Open items: the fenced reference file was deleted by the agent at the end of the run and the code that built it is not in the branch, so the fence cannot be rebuilt from the repository yet; the raw score formula in the code differs from the one in the frozen plan and this is not among the recorded deviations | [retrieval](../docs/benchmarks/v3-ctx-retrieval.md) (branch agent/context-retrieval f4faee96; check in ~/tmp/gspa-v3-agy/ctx2-retrieval/leakage-check) | Commit the fence builder and regenerate the fenced reference with a manifest; record the score formula; then a full regression as a default-on candidate, and test whether the gain survives when the gapsmith top-up is withheld |
| 6. Joint recurrence | Cohort recurrence context | Not kept | No gain from close relatives; all invariance controls pass | [cohort](../docs/benchmarks/v3-wp4-cohort-recurrence.md) | Retest when more labelled cases exist |
| 7. Retention and roles | Role-fenced DIAMOND claims compared with legacy claims | Default on, small sample | Strict top-1 1.000 vs 0.667. Experimental negatives called 0 of 18 vs 4 of 18. Only 6 scored cases | [roles](../docs/benchmarks/v3-roles-agent-closure.md) | Confirm on a larger role-truth set |
| 8. Absence/environment | Scoring of four competing explanations for a missing function | Kept (new output) | Pathway-loss recall 0.861, precision 0.637 on 2,640 auxotroph comparisons; independent COBRApy check agrees in 1,208 cells | [absence](../docs/benchmarks/v3-absence-crossfeeding-closure.md) | Separate external supply from pathway loss |
| 9. Cross-feeding | Community growth and rescue predictions | Not kept as an accuracy claim | Printed-medium predictions are below constant baselines; coculture endpoints barely detect misassignment | [community](../docs/benchmarks/v3-nutrient-community-results.md) | Needs measured exchange data |
| 10. Reporting | Reports, ledgers and states | Verified | 192 + 103 checks reconcile reports with raw files | [reporting](../docs/benchmarks/v3-routes-reporting-closure.md) | None |
| 11. Agent comparison | EC-aware locus agent (Qwen) compared with GSPA's combined top call, on labelled test loci of the 22 Price genomes. This agent only reads stored evidence (four lookup tools, usually two calls per locus) and runs no experiment, so it does not meet the agent definition of 2026-11-04 (the agent must choose and run actions such as growth simulations, evaluate them and decide the next action). An acting agent is being designed | Not kept (lookup-only agent; optional, off) | Ungated, paired: DIAMOND-free claim set 28 vs 19 correct (12 agent only, 3 GSPA only, p = 0.035); with DIAMOND contract claims 24 vs 24 (5/5, p = 1.0). Harm 0 for every method. The raw predictor score alone gets 29 and 26 correct, so the agent adds nothing over it. Under the frozen calibration rule no method, agent included, earns a call (best 0.80 on 56 decisions; rule ≥ 0.90). Leak check passes (agent call rate on labelled vs decoy loci 0.83 vs 0.84). Cost about 3.5 M tokens and 30 min per 22 genomes | [agent](../docs/benchmarks/v3-row11-ec-go-agent.md) | A larger labelled locus set |
| 11. Agent comparison | Raw predictor score instead of the combined (stage 1) posterior for the top call where predictors conflict | Not kept; cause found and fixed (next row) | First test 16 vs 6 (p = 0.053) and 11 vs 9. Acting-agent benchmark 2026-11-06 (423 held-out labelled loci, 36 genomes, independent recount): 248 vs 189 correct, 69 gained / 10 lost against current GSPA (p = 5.5e-12), 10 harmful; on the 94 tier B/C loci identical to current GSPA (47 / 47) | [acting agent](../docs/benchmarks/v3-acting-agent.md) | Pre-register a stage-1 change that uses the raw score among conflicting ECs on one protein; full regression with runtime |
| 11. Agent comparison | Stage 1 conflict ranking fix (`--stage1-conflict-ranking-fix`, 2026-11-06): where several predictors compete on one protein, a weak second supporter no longer lowers a candidate's combined score, and sequence- and structure-predictor groups are ranked on one common scale (structure weight 0.60, second-opinion bonus 0.05, fixed before the run); single-predictor claim sets untouched by construction | Default on (fe008185; `--no-stage1-conflict-ranking-fix` switches it off) | Cause of the raw-score lead (row above): 69 of 69 inversions came from the group pooling, none from priors or the EC hierarchy. Plan frozen before any run (a88a57bf…, two deviations on staging only). Full regression against 47d1172c: off byte-identical to release in 176 / 176 Price cells and 36 / 36 cohort files; labelled EC pairs 162 improved / 14 harmed overall, held-out test genomes 92 / 12 (p = 1e-16), independent label sets 36 / 8, held-out independent 22 / 7 (p = 0.004); the 423-locus benchmark goes from 192 to 266 correct and now beats the raw score (248) 21 / 3. No GO change, no unconfirmed calls on labelled proteins, no negative gains a call, runtime 1.01×. Caveat: the fix was designed on the 79 discordant held-out loci; without them the gain is still 96 / 6 overall, 27 / 5 on held-out genomes, 69 / 1 on the selection genomes, 18 / 3 on independent labels (held-out independent 5 / 3, too few) | [stage 1 conflict ranking](../docs/benchmarks/v3-stage1-conflict-ranking.md) (merged; default-on check 8 / 8 byte-identical, benchmark/v3/results/stage1-default-on-v1) | Rerun the acting-agent and additive comparisons on the repaired posterior; confirm on a label set not used in the diagnosis when one exists |
| 11. Agent comparison | Acting locus agent (Qwen 3, seven evidence-creating tools: growth simulation, differential fill, knockout, fenced sequence and structure search, neighbourhood, pathway gap; hypothesis–prediction protocol, frozen prompt v1.4) on 1,269 held-out cases (423 labelled, 846 decoys) | **Switch** (additive mode, off by default; under the frozen replacement protocol: not kept) | Plan frozen before any label was joined (24772fcf…, 13 dated deviations, public-bundle digest c7301a71…); independent recount agrees with the evaluator. Primary stratum (94 tier B/C loci): 32 correct vs 47 for current GSPA, 6 gained / 21 lost (p = 0.006), abstains on 43; all 423 test loci: 175 vs 189, 70 gained / 84 lost (p = 0.29), 33 harmful vs 0, 107 unconfirmed. The agent really acts (A1–A5 pass: 93 % of decided trajectories acting; 95 % of trajectories diverge from the shuffled-output run after step 1; 84 % change course when the first outcome is flipped), but shuffling its experiment outputs barely changes the outcome (28 vs 32 on tier B/C; 160 vs 175 overall): decisions rest on the searches. 23 % of acting assignments cite a simulation; only 8 of its 70 gains are simulation-only. Cost 85 M prompt tokens, 8,290 requests, 13 k LPs, 5.6 h wall. Additive reading (deviation 14, post-hoc, 2026-11-06, Robert's objection that experiments only add): the agent never demotes; GSPA's call stands and the agent adds calls: all 423 loci 259 vs 189 (70 gained / 0 harmful, p = 2e-21), 140 unconfirmed additions, addition precision 0.33 against 0.04 with shuffled experiment outputs (Fisher p = 2e-14); tier B/C 53 vs 47 (6 / 0, p = 0.03). 33 of its 70 gains are on loci where the raw-score fix is also wrong. Adds a call on 60 % of unlabelled decoy loci; 1.24 M tokens per gained call | [acting agent](../docs/benchmarks/v3-acting-agent.md) | Use only additively (prior boost on the promoted EC), after the stage-1 ranking fix lands; re-test with decoys matched on evidence strength |
| 11. Agent comparison | Acting locus agent rerun on the repaired Stage 1 posterior (2026-11-07): same 1,269 held-out cases, frozen prompt, seven tools; arms: agent, shuffled-output agent, Qwen-read fixed battery, rule battery, raw score | Replacement: not kept. Additive: switch, gain much smaller than in round 1 | Plan frozen before any run (310e1adf…, no deviations); both agent arms run fresh (1,273 trajectories each, 06 Nov 23:55 to 07 Nov 10:10). Current GSPA 266 / 423 correct. Replacement: agent 171 (120 lost, 25 gained, p = 4e-16), it overrides a correct call on 65 of 266 loci, mostly to a sibling EC in the same sub-subclass; Qwen battery 170. Additive: agent 291 (25 gained / 0 harmful, addition precision 0.14 vs 0 for shuffled outputs, p = 2e-6), battery 290 (24 / 0, precision 0.18); tier B/C +5 and +6. Round 1 gave +70; 45 of those gains are now made by the repaired posterior itself. Cost per gained call: agent 3.4 M tokens, battery 1.0 M tokens and 17.5 CPU-hours. Caveats: the agent calls on 77 % of labelled loci and 65 % of decoys (p = 2e-5), as in round 1, while the shuffled control does not; the public bundle carries no truth fields, so this more likely reflects better evidence on labelled loci, but it is not excluded; the first-outcome flip probe was not rerun; 9 harness tests fail identically on the development copy (solver set on ws differs) | [acting agent v2](../docs/benchmarks/v3-acting-agent-v2.md) (branch agent/acting-agent-v2 86054626) | If kept at all, the Qwen-read battery is the cheaper additive pass; neither form is worth the cost as a default |
| 11. Agent comparison | Same agent, simulations only (no sequence or structure search) | Not kept | 17 vs 47 on tier B/C (1 / 31, p = 1.5e-8), 61 vs 189 on all test loci (20 / 148), abstains on 266 of 423; 33 harmful. Simulation steps single out one EC in 17 % of steps; 62 % of experiments needed a hypothetical uptake. Additive reading: 209 vs 189 (20 / 0, p = 2e-6), 96 unconfirmed additions, precision 0.17 (shuffled 0.04, p = 0.0003); 4.4 M tokens per gained call | same | None |
| 11. Agent comparison | Fixed experiment battery (same 7 tools run by a script, no choice; rule-based or Qwen-read) | Not kept | Rule-based: 47 / 47 on tier B/C, 170 vs 189 overall (17 / 36, p = 0.013), 36 harmful, 217 unconfirmed; Qwen-read: 23 vs 47 and 172 vs 189 (63 / 80). 2.46 M LPs, 420 CPU-hours. Additive reading: rule-read 17 / 0 but precision 0.06 (no better than shuffled, p = 0.39); Qwen-read 63 / 0, precision 0.36, 0.4 M tokens per gained call — the cheapest acting variant with a real gain, lead for a switch | same | None |
| 11. Agent comparison | Controls of the acting-agent benchmark (shuffled outputs, null outputs, abstain-only, language model only, lookup-only agent) | Verified | Null outputs give 0 calls (guardrail demotes every unsupported call); shuffled outputs 160 / 423; language model alone 150 / 423; lookup-only agent 158 / 423 (1 / 94 on tier B/C). Leak check: labelled loci carry stronger fenced-search evidence than decoys (call-rate gap 0.14, p = 7e-7), a benchmark-design bias to fix before the next round, not label leakage (public bundle hashed before the truth join) | same | Match decoys on evidence strength in the next design |
| 11. Agent comparison | EC-aware anomaly extractor, gene-anchored cases, decoys and leak check | Verified | Produces cases where there were none; input reduction exact (largest posterior difference 0.0, 0 status changes) | same | None |
| 12. Experiments | Targeted growth tests compared with biomass gap-filling | Switch (discovery mode) | 34 of 466 off-growth enzymes recovered vs 2 (p = 2.3e-10), but about 0.8 of calls on labelled genes are wrong | [full panel](../docs/benchmarks/v3-offgrowth-full-panel.md) | None |
| 12. Experiments | Stable-fill gate and abstention, on top of targeted tests | Switch (precision mode) | Precision 0.543 vs 0.317 and harm 0.46 vs 0.68, but 91 vs 241 recoveries (six-predictor table). On 25 unseen genomes 17 of 22 calls are correct and 45 enzymes are recovered; 13–24 enzymes not named by sequence evidence; 20 pathways | [improvement](../docs/benchmarks/v3-offgrowth-improvement.md) | Thin the candidate table before metabolic reasoning, which is where most precision comes from |
| 12. Experiments | Rank cut of the six-predictor candidate table (cut_k3_m3, cut_k5_m3, cut_k3_m5), re-simulated | Not kept (cut_k3_m3 kept as a candidate for a larger label set) | Re-simulation on 21 genomes (plan bdacbdfb…, noise addendum fab6daea…, 2026-11-05): cut_k3_m3 recoveries 55 vs 54, supported − harmful +5, precision 0.67 vs 0.55, 4 genomes better / 0 worse (p = 0.125); swapped test 32 vs 28 (p = 0.34), +2. cut_k5_m3 59 vs 54 (5/0, p = 0.063) but −1 on swapped test; cut_k3_m5 loses recoveries on swapped and selection sets. Controls pass (shuffled 0; random cuts 1–5 recoveries). One genome did not finish in 24 h under the k3 cuts. Off-growth simulation is not deterministic: two identical re-simulations differ in 60,235 of 330,764 fills (0 of 158 runs identical in called reactions; gene-recovery flags agree); cause is the worker pool (1 worker identical, 192 workers differ). Noise is a few calls per set, the size of the effects tested | [sparse cuts re-simulation](../docs/benchmarks/v3-sparse-cuts-resim.md) | Make the off-growth engine deterministic (fresh or reset solver per test), then re-test cut_k3_m3 on a larger label set |
| 12. Experiments | Deterministic growth-test engine (2026-11-06): the LP solver state is reset before every simulation (`--determinism reset`, also `GSPA_OFFGROWTH_DETERMINISM=reset`) so that two runs of the same genome give byte-identical fills; alternatives measured were a fresh process per test (`fork`) and lexicographic tie-breaking of the optimum (`lexi`) | Verified; switch, proposed as the default for all growth-test runs (the code default is still `off` until approved) | Plan frozen before any run (94f4d5b6…, one dated deviation: five of 22 `lexi` genomes stalled on the secondary LP and were cancelled; they had run 5 h 20 min when a user-wide `scancel` issued by another supervisor at 23:08 killed them, while the other 17 had finished in 18 min to 3.5 h). Current engine: two identical runs of 3 genomes disagree in 0 / 158 runs and 68,422 of 330,764 test fills. `reset`: identical in 3 / 3 probe genomes and then 22 / 22 tier-A genomes (845 runs, 1,723,950 fills, 0 differences) at 1.41× wall time and the same number of LPs; `fork` identical at 3.66×; `lexi` identical at 1.86× with 1.27× more LPs. Published growth-test numbers do not move beyond run-to-run noise under `reset`: gene recovery 94 / 800 vs 94 / 800 for a rerun of the current engine (3 gained / 3 lost, p = 1.0) and 91 / 800 stored; reaction recovery 203 vs 205 (p = 0.79); held-out Fitness Browser decisions 25 supported / 22 harmful vs 24 / 20 (p = 1.0); seen-label precision 4 / 5 in all. `lexi` on 17 genomes: no gain over `reset` (66 vs 62 of 608, p = 0.39), worse held-out decisions, inflated random-panel recoveries | [determinism](../docs/benchmarks/v3-offgrowth-determinism.md) (benchmark/v3/results/offgrowth-determinism-v1, uncommitted on development) | Switch the default to `reset` for every later growth-test run; `lexi` not kept |
| 12. Experiments | Soft rank penalty in gene naming (no rows removed) | Not kept | 15 test genomes: 16/6 vs 12/10, 7 genomes better and 0 worse (p = 0.016); swapped test: no net gain. Inconsistent across label sets | same | None |
| 12. Experiments | Name a gene only next to a transporter for the tested compound | Not kept | Loses 18 of 86, 10 of 87 and 7 of 42 recoveries (p < 0.0001, 0.002, 0.016). Cannot reduce harm, because the wrong names come from tests with no compound to pair. The gene-order signal is real (above shuffled layouts) | [replay](../docs/benchmarks/v3-transporter-pairing-replay.md) | None |
| 12. Experiments | Measured growth phenotypes as the experiment set (experiment 5, 2026-11-06): the sole-carbon/nitrogen growth panel restricted to the substrates on which the Fitness Browser organism was measured to grow (20 organisms with Swiss-Prot experimental EC labels, 942 loci; 62 panel compounds reached from 50 condition strings), against the full 62-compound panel and the genomic transporter-gated panel, with a within-genus shuffled control; deterministic engine (`--determinism reset`) | Not kept | Plan frozen before any run (5d066b35…, no deviations). Growth-test stage alone: the measured panel changes 0 top-1 calls in every stratum and both candidate sets, loses the 2 rescues the full panel makes (413 → 415 of 920 test loci), and cuts masked reaction recovery from 25 (full panel) and 12 (transporter-gated) to 3; the transporter-gated panel already has 0 harmful level-1 calls. Cause: a median of 4 of the 62 panel substrates are measured positive per organism. All three stages together: 7 / 1 (measured) vs 8 / 1 (full or transporter-gated) on 942 loci. 13.5 M LPs, 26.8 node-hours; 3 repeat genomes identical in 151,424 evaluations | [phenotypes](../docs/benchmarks/v3-ctx-phenotypes.md) (branch agent/context-phenotypes 139974c0) | Keep the genomic transporter gating; measured panels could only help where an organism was screened on many substrates |

The 2026-10-31 verdict table below is kept as history. Its "Met" and "Not met" labels refer to the old fixed pass
marks.

## Verdicts under the old pass marks (2026-10-31, superseded 2026-11-04)

Each requirement is either met with empirical evidence or was tested fairly and is reported as not met, with the
reason. "Met" means the bar is reached with empirical evidence; remaining limits are stated. "Not met (mechanism verified)" means the implementation is verified on real data but the empirical
acceptance bar is not reached; the reason column says what is missing.
Datasets are established benchmarks (Price et al. 2018 reannotated enzymes, Swiss-Prot experimental ECs, the training
and peer cohorts, the published nutrient and coculture assays); AllTheBacteria is not used.

| Item | Verdict | Evidence | Why not met (where applicable) |
|---|---|---|---|
| 1. Actual application | Met (negative result) | Whole-proteome claims for six enzyme predictors on the 22 Price genomes, 132 verified cells, matched raw-export / stage 0 / stage 1 / taxon-fix / Stage 2B comparisons ([report](../docs/benchmarks/v3-price-rc-evaluation.md)). New: a pre-registered genus-blocked split (thresholds chosen on 7 Pseudomonas/Stutzerimonas genomes, tested on 15 genomes from 11 genera, and the swap), GSPA's fixed-precision call rule applied on calibration genomes only, Brier, 10-bin ECE and reliability tables, corrections and harms, genome-bootstrap intervals ([report](../docs/benchmarks/v3-price-calibration-context.md)). The rule finds no supported threshold for any of the 24 predictor × arm combinations in either split (best support at ≥ 10 calls 12 of 18, CLEAN); integration leaves top-1 unchanged, cuts unconfirmed calls at 0.5 and lowers top-call ECE for every predictor (CLEAN 0.392 → 0.198) | The measured result is negative: no calibrated operating point exists for these predictors, so calibrated calls, corrections and harms are empty, and integration improves no ranking; the full system with learned and cohort stages now also runs on Price with genuine claims from the learned models' own training predictor (22 genomes, 1,234,318 claims): no arm obtains a calibrated threshold either, and with actual gap observations the learned stage declines every candidate ([report](../docs/benchmarks/v3-price-contract-learned.md)) |
| 2. Routes and state | Met | On one real genome the CLI and web routes give byte-identical outputs and the annotation route matches them on every score, candidate, stage state, provenance record and enforcement action (only the web route's intended GO-aspect column differs); four mixed enzyme predictors give identical results through the portal and the plain CLI; CLI batch and Nextflow are byte-identical on 18 real genomes (484,202 rows) ([report](../docs/benchmarks/v3-routes-reporting-closure.md)). With genuine claims from the learned models' training predictor on three Price genomes, the learned stage scores (25,838–28,201 rescored per genome), CLI batch matches the single CLI byte for byte, and CLI batch, Nextflow and a new web cohort job (the batch route inside the service, off by default) are byte-identical on every file with cohort context executed, on ws and on Shaheen ([report](../docs/benchmarks/v3-routes-learned-cohort.md)). Requested, missing, failed and no-work states agree on all routes. Three route defects fixed (web quality-step crash, `annotate --preset` ignoring integration defaults, web cohort browser layout) | Limits: the annotation route and single-genome web uploads run predictors that carry no predictor contract, so the learned stage abstains there with an explicit reason (146,160 of 146,160 claims); orthogroups are supplied evidence; Nextflow `main.nf` predictor containers were not run |
| 3. Predictors | Met (with limits) | Eleven more tool adapters (DIAMOND, MMseqs2, FoldSeek/ProstT5, VFDB, AntiFam, metapredict, dbCAN 5, MinCED, PhiSpy, geNomad, CheckV), the gapseq nucleotide route and the six default Nextflow predictor containers were run on public inputs with pinned, hashed versions on ws and Shaheen; raw claims equal an oracle written without GSPA code, the three command-line routes agree byte for byte, and every injected failure (missing tool, malformed, truncated or header-only output, dropped or unknown protein, region outside or on an unknown contig) gives its exact typed outcome with zero claims; the Nextflow trace records every process completed in its own container with consistent outputs. Eight engine defects and one pipeline defect repaired with regression tests (including identical gene copies at several loci being merged into one protein) ([report](../docs/benchmarks/v3-adapter-certification.md)). Earlier: HMMER, InterProScan, AMRFinder, eggNOG, gapsmith, antiSMASH, Prodigal/Pyrodigal | Limits: SignalP 6 and DeepTMHMM cannot be obtained offline (parser fixtures only); PhiSpy is not deterministic between runs; CheckV calls a complete bacterial chromosome viral (tool behaviour, passed through); the gapseq nucleotide route is certified as its documented refusal, not as a source of claims; antiSMASH output is captured, not rerun; neural sidecars and the built-in operon predictor are outside this bar |
| 4. Learned inference | Not met | New, pre-registered PU-learning round (positive-unlabelled training after PU-GO; plan sha 9ef5576a…, eight dated deviations; [report](../docs/benchmarks/v3-row4-pu-learning.md)): PU models train and run unchanged in the JVM engine (253,743 production candidates agree to 3.3e-16), but at the pre-registered Elkan–Noto prior they fail precision (0.179 vs 0.250 family-excluded; 0.375 vs 0.452 homology) and call 4 of 6 experimental (GOA NOT / Swiss-Prot) negatives against 0 for the current model; calibration error improves (0.081 vs 0.094; 0.062 vs 0.132); at a low prior (0.20) the direction reverses in its favour, but choosing that prior would use the only negative set; the null layer cannot train (1 and 3 single-positive calibration competitions against a gate of 5). Contract-v3 logistic/tree models, family-excluded refits, JVM/Python parity ([report](../docs/benchmarks/v3-family-excluded-training.md)). New, pre-registered and score-blind: complete-locus labels from public data over 43 genomes (941 complete competitions, 1,156 labels, every one experimental with a PMID; 812 usable by the null layer, 23 in calibration/test); the production builder certifies 66 of 68 cohort groups; the refit reproduces the frozen models exactly ([report](../docs/benchmarks/v3-complete-locus-labels.md)). On the 22 Price genomes with the training predictor's claims the learned stage scores 460 of 462 Price enzyme candidates; against stage 1 it corrects 6 reference pairs at 0.5 and harms none, loses 2 top-1 answers, and reaches 0.34–0.37 supported precision at its own threshold ([report](../docs/benchmarks/v3-price-contract-learned.md)) | Only 6 complete competitions have two or more candidates (none in calibration/test) and no genome has an all-negative competition, so the null outcome cannot be trained (gate 20, found 0); public experimental negatives are too sparse. On complete test loci the frozen models call 0 of 7 (logistic) and 1 of 7 (tree) experimentally confirmed candidates; supported test precision 25–29 %. Found on the way: the training reference's genus fence compares only the first word of the Swiss-Prot organism name, so 25 entries of *S. meliloti* 1021 (named Rhizobium) pass it; Price results are unchanged without that genome, but the training reference is affected and the fence should be repaired |
| 5. Reaction/interaction context | Met (negative result) | Pre-registered masked-locus benchmark (plan sha ed8a65ea…, deviations dated; [report](../docs/benchmarks/v3-row5-masked-context.md)): 119 maskable enzyme loci in 28 genomes with actual gapsmith gaps, 61 held-out loci (253 cells) across seven claim sets, unmasked and sham controls, 311/311 cells complete. The three-mode ablation (universal, pathway-only, organism-specific context weighting of the gap prior) shows no detectable effect on held-out loci (improved/harmed 1/6, 1/2, 1/5) and harm on development loci; pathway-only ≥ universal in every scope (4/0 held-out, p = 0.0625). The release gap prior was structurally null for enzyme numbers (EC-namespace mismatch); its repair (3.1.0-dev flag, off by default) is a systematic, consistent improvement: 47 improved / 2 harmed of 253 held-out cells, p = 2.2e-12, 0 harm to other labelled pairs, sham mask 0 of 195 (supervisor recount from outcomes.tsv agrees). Earlier evidence: Three-mode context comparison ([report](../docs/benchmarks/v3-context-comparison-results.md)); Stage 2B on Price-148 and six follow-ups ([report](../docs/benchmarks/v3-price-stage2b.md), [follow-ups](../docs/benchmarks/v3-stage2b-followups.md)). New, pre-registered: actual gapsmith gaps for all 22 Price genomes (1,714 gap records), 132 cells and 462 arms on Shaheen; the gap prior changes 29–75,852 scores per predictor but no Price call or top-1 answer; the universal, pathway-only and organism-specific modes give identical scores (0 differing of 11.6 M, 2.0 M and 0.1 M rows for EnzBERT, MAPred, TopEC); no-priors arms equal the release-candidate scores for all six predictors ([report](../docs/benchmarks/v3-price-calibration-context.md)) | The mode ablation is unpowered (8 gap-linked Price loci against a pre-registered gate of 20) and structurally null: the modes feed only the learned stage, which abstains on every candidate because these predictors' claims carry no predictor contract. With contract-bearing claims from the training predictor the modes still give 0 differing scores out of 1,234,318 rows, both with gaps (the learned stage then declines every candidate as an unseen availability profile) and without gaps (it scores; cohort context changes 55,929 scores) ([report](../docs/benchmarks/v3-price-contract-learned.md)). The modes were not run on CLEAN, DeepProZyme and GraphEC (9–42 h per cell, beyond the pre-registered 12 h rule). Stage 2B improves no predictor; the README's +0.10 F-max is not reproduced |
| 6. Joint recurrence | Met (negative result) | Every element of the bar is measured on the 18-genome cohort with pre-registered criteria: clade holdouts, duplicate strains (exact-copy invariance holds; relabelled copies inflate scores by 0.21–0.67 as expected), shuffled orthogroup and pathway neighbourhoods, real nucleotide-block removal and fragmentation tiers, candidate- and genome-level effects; all invariance controls pass ([report](../docs/benchmarks/v3-wp4-cohort-recurrence.md)) | The measured effect is negative: close relatives give no gain, and the narrowing test is not testable because too few labelled cases pass the pre-registered power gate (fewer than 20) |
| 7. Retention and roles | Met (with limits) | Every registry case now records its operon context under the production 300 bp rule; three same-operon cases with experimental role truth (GatY/GatZ, AddA/AddB, GuaB2/GuaB3) and two different-operon paralog cases added from a score-blind Swiss-Prot miner (ECO:0000269 negatives). Six arms on 15 cases with real predictor scores: legacy claims strict top-1 0.667 [0.354, 0.879], MRR 0.815, 4 of 18 negatives called; role-fenced DIAMOND claims strict top-1 1.000 [0.610, 1.000] on 6 scored cases, 0 of 18 negatives called; same-operon subunits ranked correctly where proposed (AddA 0.613 > AddB 0.262); no-candidate cases abstain ([report](../docs/benchmarks/v3-roles-agent-closure.md); earlier [benchmark](../docs/benchmarks/v3-role-truth-benchmark.md)) | Limits: small n (15 cases, 3 same-operon); the miner found only two new same-operon pairs, short of the plan's target of three; no same-operon paralog pair with an experimental negative exists in these genomes; fenced claims never propose the non-catalytic subunits; legacy claims tie at saturated scores; default priors change no role-locus score; no labelled role training set |
| 8. Absence/environment | Met (with limits) | The four competing explanations are scored against known truth, separately from growth and knockout accuracy, on all three input families ([report](../docs/benchmarks/v3-absence-crossfeeding-closure.md)): nutrient auxotroph deletions in iML1515/iYO844 (2,640 primary comparisons; pathway loss recall 0.861 [0.847, 0.874], precision 0.637; external supply recall 0.490 overall, 0.86–0.89 in aerated arms), controlled sequence loss (missing sequence available in 22 of 22 removed labelled enzymes, missing annotation correctly unavailable in exactly those 22), and Price-148 complete genomes (missing annotation available in 100 of 100 constructible cases, 49 not constructible). Independent COBRApy check agrees on status and class in 1,208 cells. Earlier four-scenario comparison and 1,144 nutrient assays ([report](../docs/benchmarks/v3-nutrient-phenotypes.md)) | Limits: with one growth endpoint, pathway loss and external supply often predict the same outcome (external supply never uniquely identified); missing annotation cannot be scored on the curated auxotroph models; the genome families have no per-case phenotype, so the explanations stay indistinguishable there; unperturbed controls select an explanation in 6.3 % of cells, all where the model already disagrees with the measurement; one growth value differs from the independent check by 1.3e-6 relative, just outside its tolerance; rescue accuracy remains below the constant-rescue comparator |
| 9. Cross-feeding | Not met | Measured mono- and coculture: 1,200 primary coculture cases, 7,920 matched plans, independent checks ([report](../docs/benchmarks/v3-nutrient-community-results.md)). False enzyme assignment effects now measured separately: 19 seeded arms × 7,920 plans with an exact rate-0 control; even reassigning every deleted gene's reaction leaves bulk growth at 0.4875 and moves paired rescue only 0.6125 → 0.6075, so these coculture endpoints barely detect misassignment ([report](../docs/benchmarks/v3-absence-crossfeeding-closure.md)) | Measured exchanged metabolites and coculture transporter knockouts are missing: no obtainable published dataset fits (Mee 2014 has neither and its data could not be downloaded; Harcombe 2014 is not open access; follow-ups report no exporter knockouts); printed-medium predictions underperform constant baselines |
| 10. Reporting | Met | 11 real or controlled production outputs (Price taxon fix, Stage 2B, cohort run, web jobs including a failed one) through the packaged CLI, FastAPI and Chromium, 192 checks ([report](../docs/benchmarks/v3-routes-reporting-closure.md)); four real learned-scored (mixed) outputs, including a web cohort genome, 103 checks: scored and null candidates, probabilities equal to the learned report, rescored counts, cohort context, roles ([report](../docs/benchmarks/v3-routes-learned-cohort.md)). Enforcement removals, taxon applied or not applied, failed, no-work, abstained/null, roles, partial data, missing ledger and missing learned report all reconcile with the raw files | Limits: no fully learned (all candidates supported) output, since the model declines about a quarter of candidates for training-profile reasons; the missing-ledger and missing-report states are controlled copies of real outputs |
| 11. Agent comparison | Not met | Replacement production comparison on 196 real unresolved cases with frozen policies, abstention and cost ([report](../docs/benchmarks/v3-stage3-production-comparison.md)). New: the anomaly extractor was run on all 22 Price genomes for three predictors (66 verified cells, genus-blocked split) and finds 0 cases, because these outputs hold enzyme rows only and every anomaly type keys on GO terms ([report](../docs/benchmarks/v3-roles-agent-closure.md)). With GO-bearing claims from the training predictor the extractor finds 484 real cases (1,167 candidate pairs) on the 22 Price genomes, but none meets experimental truth: only 3 pairs fall on labelled proteins, all for another function ([report](../docs/benchmarks/v3-price-contract-learned.md)) | Correctness and harm cannot be measured: none of the cohort's unresolved cases has experimental truth, and the only collection with experimental enzyme truth on new genomes cannot produce cases. Closing it needs GO-bearing production claims on genomes with experimental truth |
| 12. Experiments | Not met (mechanism verified) | Improvement round, pre-registered (plan sha 36af054b…, dated deviations; [report](../docs/benchmarks/v3-offgrowth-improvement.md)): differential growth tests with a stable-fill gate and abstention, 94 Shaheen jobs, 1,216 masked cases, 643 held-out Fitness Browser curated enzymes. Primary table (six predictors): precision 25/46 = 0.543 vs 0.317 for round one, harm 0.46 vs 0.68, but 91 vs 241 gene recoveries (criteria 1, 3 not met). Own-CLEAN tables (pre-registered): tier A 24/29 = 0.828; genome-level hold-out tiers B+C (25 genomes not used anywhere else) 17/22 = 0.773 with 45 of 340 hidden enzymes recovered (criterion 6 met except biomass gap-filling recovers 1, not 0). 13–24 curated enzymes not named by sequence evidence recovered (tyrosine and inositol catabolism, Entner–Doudoroff, sugar isomerases), 20 pathway-level recoveries; controls pass. Precision is set mainly by the density of the candidate table. Off-growth discovery: targeted tests recover 23 of 178 hidden experimental enzymes vs 0 for biomass gap-filling, pre-registered H1/H2 hold ([report](../docs/benchmarks/v3-offgrowth-discovery.md)); masked recovery benchmark ([report](../docs/benchmarks/v3-wp5-masked-recovery.md)) Full benchmark panel, pre-registered addendum ([report](../docs/benchmarks/v3-offgrowth-full-panel.md)): 520 experimentally labelled hidden enzymes in 49 of the 145 genomes (the other 96 have none), genus-fenced homology candidates with 0 identical or ≥ 95 % identical reference entries; targeted tests recover 34 of 466 off-growth enzymes (0.073 [0.049, 0.097]) against 2 for biomass gap-filling, H1 and all H2 hold after Holm correction (union 32 vs 0, p = 2.3e-10), shuffled-gene control 0 of 520. | Calls are mostly wrong on labelled proteins (harm rate about 0.8), the rule budget does not keep 80 % of recovery, and no arm reaches fixed precision in the masked benchmark. Follow-ups: competitive gene assignment 25 of 54 vs 23 (bar 35); a transporter-selected panel keeps 9 of 10 recoveries at 40 % of tests (bar 25 %); against RB-TnSeq fitness the gene assignments are at chance (AUC 0.51) and the gap-filled models grow on no sole-source well Full panel: the rule-selected quarter of tests keeps 59 % of the recovery (H3 not met); four arms exceed the pre-registered harm gate (union harm rate 0.82 vs 0.70 for A0; 117 of 216 distinct labelled decisions wrong); with homology candidates recovery on the Price reannotations falls from 23 to 7 of 180, so gene attribution is the limit; measured secondary-product labels are still missing. |

Biology of the predictions is tested directly ([biology checks](../docs/benchmarks/v3-biology-checks.md)); they exposed
the taxon/EC consistency gap, which is fixed in release candidate 2 (EC claims checked via ec2go, strain lineages,
explicit "not applied" state; 1,583 JVM tests pass). The matched Price run with the fix removes every above-threshold enzyme call forbidden in bacteria (465 → 0 across six predictors) and changes no Price top call ([report](../docs/benchmarks/v3-price-taxon-fix.md)).

The [supplied GFF3/protein route repair](../docs/benchmarks/v3-supplied-gene-models.md)
now preserves native Prodigal coordinates. Actual baseline 10523 placed none of
4,359 single-mode or 4,286 meta-mode proteins; repaired CLI 10527 places all and
restores 819/813 neighborhood groups. Pyrodigal exports remain byte-identical.
Final 10526 passes 67 focused cases and 1,569 full cases (six optional skips);
all ten actual CLI controls pass. This restores context evidence; it is not an EC
accuracy gain or whole-item completion. All twelve requirements remain open.

Objective: fully implement, validate, test, and document **every** requirement in
`tasks/todo.md`, including the detailed item-12 proposal. This is the current
acceptance record. The release claims at `498560f` are not completion evidence.
AllTheBacteria remains excluded as specified in the existing implementation plan.

Status: **in progress**. No whole item is signed off yet. Passing mechanism tests,
running a stage, or producing a report alone does not establish biological validity.
Negative empirical results must remain visible; success cannot be redefined as
an easier simulation or a smaller benchmark after inspecting test labels.

The [antiSMASH repair](../docs/benchmarks/v3-antismash-observed.md) now registers
the requested adapter and preserves three native regions and 70 protein
memberships across a 145-record, 4,915-protein captured-output replay. All 124
focused cases and 1,502 JVM cases pass (six optional skips); four actual CLI
comparisons and independent native-feature membership checks pass. Membership
remains unscored and creates no enzyme calls. The [Nextflow follow-up](../docs/benchmarks/v3-antismash-nextflow.md)
now passes 46 focused cases, 1,521 JVM cases (six optional skips), and actual
annotation/import/Nextflow parity on all 70 memberships plus a zero-region sample;
missing native output fails the workflow. Fresh antiSMASH execution, learned BGC
contributions and biological function recovery remain open; no whole item is accepted.

The suspected Nextflow operon ID defect was **not reproduced with pinned
Pyrodigal 3.7.1**: actual single/meta runs retain matching IDs for all 4,359/4,291
proteins and 3,867/3,789 operon members (job 10484). The previous synthetic GFF
used numeric IDs, unlike the actual pinned caller. No ID-normalization patch is
warranted. The comments claiming a three-predictor operon ensemble were inaccurate
and now describe the actual same-strand distance grouping. [Actual Nextflow context
verification](../docs/benchmarks/v3-pyrodigal-operon-route.md) passes in both modes
on this assembly: all 819/812 groups match exhaustive adjacency checks, direct/NF
predictions agree, the controlled in-group candidate changes while other candidates
stay fixed, and numeric-ID controls lose the context effect. All nine command
checks and the portable archive verifier pass. This is not proof of operon or
function accuracy; no whole item is accepted.

The [full six-predictor Price reference comparison](../docs/benchmarks/v3-price-reference-evaluation.md#full-six-predictor-comparison-queued)
is queued as job 10432 after complete collection audit 10410. It retains all
132 cells, 148 eligible proteins and 151 reference functions per predictor.
The unchanged evaluator passes 15 tests; 73 completed-cell metadata checks pass.
Full scoring is pending. All twelve requirements remain open.

The [extracellular-product experiment repair](../docs/benchmarks/v3-extracellular-products.md)
now passes 168 experiment tests, 70 related benchmark tests and all independent
Sco-GEM comparisons (8 standard, 36 masked endpoints and 18 classifications).
Nine new Python checks reproduce the original omissions. The same repair now
extends to evidence-guided Java condition construction. Job 10422 passes 55
focused checks, the full 1,474-case JVM gate (six optional skips), and four actual
CLI runs with independent solver comparisons. These are mechanism checks, not
measured production accuracy or recovered unknown functions. Item 12 remains open.

The [secondary-product identity audit](../docs/benchmarks/v3-germicidin-identity.md)
now checks the actual primary tables and all four model germicidin products.
Five source-based tests expose a name/formula conflict and ambiguous formula
matches; no model or assay is relabelled. Full planner/function-recovery validation
remains open. Largest Price job 10295 completes both 45,290,880-candidate arms;
collection finalizer 10410 is queued behind the remaining arrays.

A real mixed-source probe found an EC identity defect: 511 shared protein/EC
pairs remained separate because DIAMOND used bare identifiers and CLEAN used
`EC:` prefixes. The ingestion and claim-serialization corrections now pass
cluster regression tests. Corrected real-genome probe 10403 completes with exit
zero and verifies all 511 shared EC assignments. Independent audit 10413 passes
all 145 published output hashes and 178,605 feature rows across nine exports.
The earlier literal-string audit passes do not establish correct evidence combination.
All twelve whole items remain open.

The [five-source context comparison](../docs/benchmarks/v3-source-context-comparison.md)
now has preparation, export, 40-model fitting, production replay and fixed-reference
EC analysis code. Its real probe exposed the EC-prefix defect above and a second
claim-roundtrip defect that loses structured predictor contracts. Ingestion and
serialization corrections pass 30 focused JVM checks and the full 1,473-case
JVM suite (six skips, no failures), with 105 focused Python checks passing.
Runtime preflight 10400 verifies the original parent inputs and numerical runtime.
The original supervision has 6,706 unique canonical identities, with no duplicate
labels to discard.
Full comparison job 10406 is queued behind successful corrected probe 10403
and complete CLEAN audit 10368, with exact prerequisites bound before fitting.
These are integration and scheduling findings, not accuracy results or whole-item
sign-offs.

The [complete EnzBERT reference panel](../docs/benchmarks/v3-price-reference-evaluation.md)
now adds all 22 genomes, 11,553,500 acquired claims and 148 eligible proteins.
Raw/no-prior/default-prior top-1 agreement is unchanged at 53/148; candidate
coverage is 96/151 and both integration comparisons have zero corrections or
harms. Job 10313 passes 15 tests and rehashes all 506 bound files. The independent
41-file archive checks 888 records and the unchanged top-1 identities. This is a
third completed scoped panel, not native predictor accuracy or full-system
validation; all twelve whole requirements remain open.

The [native CLEAN cohort acquisition](../docs/benchmarks/v3-clean-cohort-acquisition.md)
retains all 18 genomes and 49,463 proteins. Setup 10330 installed its environment
but failed before inference because one protein contains J outside ESM's alphabet.
Its dependent jobs were cancelled after that terminal failure. A fresh schema-2
snapshot records an explicit abstention for this protein and runs the other
49,462 unchanged sequences, retaining the original denominator. Thirty focused
checks pass after Sonnet review. New setup 10365 passes all 44 remote checks
and exits zero. Native pilot 10366 completes all 2,994 proteins with 3,695
calls, preserving 801 zero-confidence calls. Array 10367 is running and audit
10368 is pending. Preparation finds 3,730 exact reference-sequence matches, which must remain
visible in the comparison. Completed native results, joint-source feature exports,
training and accuracy remain pending. The multi-source export extension separately
passes 18 new and six compatibility tests. All whole requirements remain open.

The [complete TopEC/MAPred reference evaluation](../docs/benchmarks/v3-price-reference-evaluation.md)
scores all 44 original-collection cells, all 148 eligible proteins and 151 original
EC references. Default priors change no top-1 outcomes: MAPred remains 50/148 and
TopEC 5/148. Exact and unambiguous-current EC policies agree; candidate coverage is
114/151 and 5/151. Job 10306 passes 15 tests, checks canonical protein identities
and all 792 bound files. Independent reduced-table arithmetic verifies 1,776
records. This completes those two scoped reference panels, with a negative prior
result; remaining predictors, ensemble/context/learned and biological evaluations
are still required. No whole item is accepted.

The [local execution/publication checkpoint](../docs/benchmarks/v3-price-local-execution.md)
passes 64 remote cases and both complete TopEC pilot comparisons with unchanged
predictions and non-timing ledger contents. Job 10292 registers the full 132-cell,
1,526,919,081-claim comparison under the tested compact-audit JAR. Jobs 10295–10298
cover every remaining cell, with explicit validation dependencies. Diagnostic
10230 now verifies all 45,290,880 CLEAN identities in the no-prior arm. The
96-file portable archive checks sources, small outputs, publication and complete
scheduling coverage. Full execution, ensemble/context comparisons and biological
scoring remain unfinished; no whole item is accepted.

The [compact audit implementation](../docs/benchmarks/v3-compact-audit.md) passes
11 focused tests, all 1,443 JVM cases (six optional skips), and both complete
TopEC pilot comparisons. All prediction bytes and non-timing ledger content agree.
The actual one-million-record helper comparison reduces retained audit heap from
583 MB to 22 MB with identical serialized records. The 261-file portable archive
verifies sources, tests and small outputs. Complete DPZ parity job 10279 passes
against both baseline arms, preserving all 9,790,188 candidates and output content
apart from stage durations. Peak RSS falls 15.4%/4.2% in these single observations,
while default-prior wall time increases. Dependent jobs 10295–10297 are running;
biological accuracy remains separate and full collection execution is unfinished.
The original DPZ baseline 10235 completes both arms; the largest CLEAN no-prior
diagnostic subsequently verifies all candidate identities. No whole item is accepted.

The [EC identity audit](../docs/benchmarks/v3-ec-identity.md) checks all 8,472
entries in a pinned ENZYME release and all 1,309 legacy replacements. Of those,
101 choose a split branch and six lead to deleted entries; 1,202 resolve uniquely.
Eight tests and complete independent source recomputation pass. No labels, raw
exports, predictions or scores changed. This prevents an unsafe normalization
shortcut in the forthcoming full comparison; it is not an accuracy result.

The [shared ledger-verifier repair](../docs/benchmarks/v3-generic-ledger.md) closes
the generic runner’s remaining full-document read and nonfinite trailing-JSON
acceptance. Local and remote gates each pass 105 cases with one optional JVM skip.
Job 10244 reproduces both dense artifact hashes through both entry points at
24,400 KiB peak RSS. Frozen live benchmark code is unchanged; this is verification
progress, not biological accuracy or whole-item acceptance.

The [Price production collection](../docs/benchmarks/v3-price-production-collection.md)
now registers all 132 single-source cells and both prior settings. Its streaming
verifier preserves the retained dense prediction/ledger hashes with 23,424 KiB
peak RSS (job 10226); 44 local and 24 remote focused tests pass. The first 66-cell
wave and a separate largest-CLEAN capacity diagnostic are running after the pilot passed both arms. Collection,
ensemble/cohort comparisons and biological scoring are unfinished; no whole item
is accepted.

The [intracellular-product extension](../docs/benchmarks/v3-intracellular-products.md)
now connects declared demands to both production experiment routes. It preserves
growth/product endpoint validity separately, reports reporter bounds and absolute
growth floors, and sends typed synthesis results to Qwen. Final validation passes
280 Python/benchmark tests, 54 focused Java checks and 1,436 Java cases (six optional
skips), both CLI routes and six exact legacy comparisons. Independent results agree
for all 12 real standard capacity comparisons, 72 masked phenotype comparisons and
36 demand classifications. Six final live agent selections are valid. Known model
assignments, controlled candidates, unmatched experimental conditions and remaining
Qwen overinterpretation prevent a biological recovery or agent-benefit claim. This
is scoped implementation progress; all twelve whole items remain open.

The [knockout identity repair](../docs/benchmarks/v3-knockout-identity.md) now
uses a shared resolver for single-organism and community experiments, rejects
unknown/ambiguous identities and preserves the union of repeated organism
deletions. Final job 10218 passes 144 experiment/community and 118 benchmark
tests. The [germicidin diagnostic](../docs/benchmarks/v3-germicidin-diagnostic.md)
retains 18 exact native-ID pairs, 90 independent LP comparisons and two real-model
label regressions. It demonstrates unchanged growth despite loss of secondary
capacity, plus maintenance-supported capacity without growth. These are known-GPR
model checks, not function discovery or experimental secretion predictions.
All 24 primary table cells are retained with detected/not-detected/not-determined
states; none is coerced into a compatible-model accuracy label. The 81-file archive
verifies independently. Intracellular agent targets were still open at that
checkpoint; biological acceptance remains open and all twelve whole items remain
unfinished.

The [standard planner feedback repair](../docs/benchmarks/v3-planner-feedback.md)
passes 95 experiment and 67 benchmark tests. Six fixed/random/evidence output
pairs are exactly unchanged; eight live Qwen requests satisfy the menu and solver
budgets, with transcript-bound prompt hashes. Qwen sees product/FVA results and
prior evidence, but its retained rationales still confuse flux feasibility with
expression and growth dispensability with absence of secondary function. The
synthetic diagnostic establishes plumbing only; its 91-file archive verifies.
No biological agent benefit or whole-item acceptance follows.

The [Sco-GEM intake](../docs/benchmarks/v3-secondary-source-intake.md) verifies
26 pinned source files and 104 measurement-table rows in a 39-file archive.
Conflicting strain headers, censored/missing outcomes, intracellular product
demands and product measurements used as fitted flux bounds prevent treating
this intake as an independent biological benchmark. Accepted cases remain zero.

Latest numerical checkpoint: family-excluded production verification passes all
544,732 candidate/model comparisons; [details and limitations](../docs/benchmarks/v3-family-excluded-training.md).
Community replay 10158 completes all 6,600 independent LP and 2,640 GPR checks,
with 6,204 exact prefix matches. The community collection and frozen endpoint analysis are complete: 39,599/39,600
LP agreements, the original unknown, and all 15,840 GPR agreements. Independent
endpoint recomputation passes. [Complete results](../docs/benchmarks/v3-nutrient-community-results.md)
retain the negative printed-medium outcomes and all sensitivity arms.
Neither result establishes biological validity or whole-item acceptance.

Observed-gap cohort comparison verifies all 72 genome/arm executions for both
transfer regimes and all 18 genomes. Complete score-change inventories retain
202 homology and 106 family-excluded changes, with unchanged sequence likelihoods.
All four models are frozen and evaluated; 13,412 Python/JVM table comparisons
agree. All 1,513,136 full-production candidate/model comparisons and the matched
final-score analysis are verified. Homology rule F1 remains higher than either
learned arm; all negative outcomes remain reported. The 716-test benchmark gate
passes with 13 optional skips. See the
[comparison record](../docs/benchmarks/v3-observed-gap-cohort.md). These are not
biologically verified corrections or unseen-family results. Each training regime
has only two gap-linked supervised rows, both unconfirmed; the family-excluded
test table has none, so these metrics cannot validate gap-linked recovery.

Community result validation now rejects incomplete, over-budget and contradictory
reports. All 76 focused tests, 1,356 JVM tests (six optional skips) and fourteen
old/new production CLI runs pass. Valid outputs remain byte-identical; this
repairs report acceptance without establishing biological cross-feeding or gene
attribution. See the [contract repair](../docs/benchmarks/v3-community-result-contract.md).

The [genomic contract repair](../docs/benchmarks/v3-genomic-contract.md) now rejects
malformed six-column output, nonfinite/out-of-range scores and ambiguous metadata;
failed scans clear prior full-region records. The geNomad sidecar requires both
validated native summaries before publishing. Thirteen JVM failures and fifteen
Python failing subcases are reproduced; six Python methods, 33 focused checks,
1,384 JVM tests (six optional skips), sixteen CLI fixture runs and independent
retained-output checks pass. These controlled native-process fixtures do not
establish real geNomad execution, biological validity or whole-item acceptance.

The [sulfonate transport diagnostic](../docs/benchmarks/v3-sulfonate-diagnostic.md)
checks a complete published growth table while retaining missing outcomes and an
uncertain genotype. Fourteen tests, 414 independent LP comparisons and two
no-sulfur controls pass; all 780 case/setting records remain in the report. Six
butanesulfonate low-growth observations disagree with model no-growth predictions.
Changing sulfur sources separates four genotype response patterns where sulfate
alone separates none, but several genotypes remain indistinguishable. This is
known-genotype developmental evidence, not masked function recovery, an agent
comparison or whole-item acceptance.

The [CLEAN contract audit](../docs/benchmarks/v3-clean-contract.md) repairs native
score ambiguity, run/protein isolation and typed import/Nextflow propagation.
All 541 proteins from the authors' new/Price datasets execute; 646 selected calls
retain exact native values through typed output and raw claims. Fourteen Python
contract tests, 436 predictor and 88 CLI cases (four optional skips), 84 rendering
checks (20 optional skips), and 21 controlled route invocations pass. The unchanged
core passes 909 cases (two skips). The complete 768-file archive independently
verifies sequences, scores, metadata, hashes and gate counts. Reference micro-F1
is 0.498/0.426 at the fixed native selections; this is not a GSPA comparison.
The existing downstream probability transform remains heuristic, and annotation
still returns exit zero under its best-effort policy while correctly recording
predictor failure in its manifest. Learned calibration, comparative/biological
validity and all whole-item acceptance remain open.

Latest reporting repair: [complete EC reference populations and candidate trace](../docs/benchmarks/v3-ec-candidate-coverage.md)
traces all 335 experimental EC assertions across both regimes and 756,568 raw
claims. Of 39 test assertions, 19 lack a qualifying annotation in the fenced
reference and five lack a matching retained hit; family exclusion removes ten
more. There is no observed integration loss. Schema-2 routine comparison reports
now include every reference protein/function and zero-reference genomes at the
unchanged cutoffs. Job 10224 verifies all 36 panels against the independent audit,
with all 18 cutoffs, 36 original summaries and 48 paired statistics unchanged.
Nine focused tests and the portable 53-file archive pass. This controlled
DIAMOND-source comparison is not a full-ensemble accuracy claim; no predictor or
model was changed, and all twelve whole items remain open.

## Acceptance matrix

[Gene-caller repair validation](../docs/benchmarks/v3-gene-caller-repair.md) now
supersedes the unimplemented status below: the implementation is present and
intermediate build 10517 passes 53 focused / 1,548 full JVM cases (six skips).
Final source gate 10520 passes 57 focused and 1,552 full JVM cases (six skips);
actual native CLI job 10521 passes all 23 invocations. Valid Pyrodigal/Prodigal
exports remain byte-identical, zero/failure/unavailable states and incomplete-output
rejection are verified, and unscored antiSMASH imports agree. The independent
830-file repair archive passes. Native Prodigal observation 10515 completes all
seven cases. No biological improvement or whole item is accepted.

Latest pre-repair evidence: [gene-caller outcomes and mapping](../docs/benchmarks/v3-gene-caller-status.md).
Four completed remote jobs reproduce successful-zero misreporting, accepted
incomplete output, order-dependent wrong assignments and numeric-contig ambiguity
in the proposed shared strict reader. The complete native full-assembly outputs
remain correctly mapped. These are verified defects for items 2/3, not repaired
contracts or whole-item acceptance; all twelve requirements remain open.

The [completed context comparison](../docs/benchmarks/v3-context-comparison-results.md)
now retains all twelve fits, 216 production runs and 40,236 table-reader checks.
Independent job 10223 verifies all 6,981 bound files and reproduces the thresholds,
scores and statistics. The registry was already bound by the parent registration;
previous wording claiming otherwise was incorrect. The expanded EC panel includes
all 37 experimental-reference proteins and 39 assertions: only 15 assertions are
candidates with homology and five after family exclusion. At frozen selected
cutoffs, the best arms match 11/39 and 5/39; at 0.5 recovery is much lower. There
is no consistent context advantage or matched CLEAN comparison. The portable
203-file archive verifies all 36 EC panels; all twelve whole items remain open.

[Empty-input annotation dispatch and stale state](../docs/benchmarks/v3-empty-input-dispatch.md)
are repaired: seven intended before/after failures, 88 focused checks and the
1,364-test full JVM gate pass (six optional skips). The subsequent
[genomic-region output repair](../docs/benchmarks/v3-genomic-region-output.md)
preserves full regions without CDS and correct protein matching for colocated CDS.
Four before/after failures, nine focused checks, 1,369 JVM tests (six optional
skips), twelve actual CLI runs and independent retained-output verification pass.
These checks do not certify all annotation routes or real predictor accuracy.

| Item | Implementation and regression proof required | Empirical acceptance required | Current evidence / remaining work |
|---|---|---|---|
| 1. Actual application | Production inference for every arm; content-addressed execution evidence; all failures retained; no label-dependent input generation. | Whole-proteome claims; matched stage/full-system comparisons; frozen family/genome splits; calibration-only thresholds; calibration, correction/harm counts and paired genome uncertainty. | Verified-batch receipts, invalidation tests and process-group timeout cleanup pass. All 132 full-matrix parts have verified publication receipts (1,526,919,081 claims); collection-wide job 10109 independently rehashed all 851 bound files successfully. TopEC/EnzBERT and complete DeepProZyme baseline/default-prior capacity pass. Indexed dense job 10080 and independent comparison 10108 completed with exit 0: all 9,790,188 identities and full prediction bytes match, with 37 files rehashed twice; larger/cohort capacity, complete comparisons and biological validation remain pending. |
| 2. Routes and state | Single CLI, annotation, web, batch and Nextflow share scores, provenance and candidate identity, including joint cohort execution. Requested/missing/no-work/failed states tested. | Matched-input comparisons through each actual route, including multi-genome context and mixed suggesters. | Shared workflow and no-work RLC state repaired. Nextflow now runs one joint batch; 18 real genomes match direct CLI predictions, full cohort reports, learned candidates and stage states. Eight live Nextflow regressions cover parity, cache/input bindings and failures. The typed ClaimKey parser now preserves pipe-containing protein IDs; old/new CLI replay proves the targeted-rescue crash fixed with ordinary-ID scores unchanged. The AntiFam quality path now preserves typed observations and scan coverage through annotation/direct integration, with unchanged heuristic functional scores and explicit learned abstention. Other upstream annotation, route combinations and reporting remain pending. |
| 3. Predictors | eggNOG columns/scores, HMMER database, genome dispatch, InterPro output types, BP-only operon transfer; typed failures and partial output. | Versioned genuine tool outputs and complete parser/dispatch paths, including injected failures and coverage loss. | Real HMMER 3.4 exposed repaired availability, malformed-statistic/accession and CLI-thread defects. Versioned synthetic-input observed outputs, three live adapter tests and old/new annotation CLI replay now pass; annotation/direct integration predictions agree. Older mock files are explicitly format fixtures. The separate AntiFam adapter now passes equivalent availability/contract repairs and real synthetic-model execution, and its quality observations now survive raw export, integration and annotation projection; current learned models explicitly abstain on flagged proteins. See the AntiFam quality repair record for scope and verification. Observed InterProScan 5.72 output now reproduces and verifies repaired statistic types, malformed-value rejection and thread forwarding; the actual annotation/direct-integration replay passes with nine identical raw claims and byte-identical predictions. A genuine gapsmith training-genome search now exposes and verifies repaired input, configuration, parser, candidate identity and reporting contracts. All 13,147 observed rows survive seven production CLI replays, producing 3,469 candidates; annotation/direct predictions agree and both learned models abstain on the new source. AMRFinder 4.2.7 now passes named-column parsing, explicit registration, missing-score exclusion, real tool outcomes and annotation/direct integration parity; 14 observed calls are preserved. See the [AMRFinder report](../docs/benchmarks/v3-amrfinder-observed.md). Other adapters, real-family accuracy, nucleotide attribution and full dispatch/coverage-loss paths remain to be certified. |
| 4. Learned inference | Revisable calibrated scoring, correlated channels, trained no-candidate outcome; no irreversible floor or candidate-count artifact. | Honest complete locus labels; OOF training; family/genus holdouts; logistic/tree/rule comparisons; calibration and harm; supported predictor distributions. | The legacy 100-candidate scoring discontinuity, negative polarity, per-genome locus grouping and post-filter completeness checks are repaired. Both models now use contract v3, excluding raw cohort counts, and were refitted with all 4,262 supervision rows preserved; their target is reference support. A separately augmented table now has one reviewed experimental negative and one complete two-member training competition; no calibration/test or all-negative groups. Null remains untrained. Actual source identity and frozen train/calibration profile checks now prevent unsupported rescoring, with matching JVM/Python and real CLI verification. Exact predictor identities and observed sequence-range gates now pass eight parameter-preserving refits, 40 CLI replays and 34,096 JVM/Python comparisons. Separate family-excluded logistic/tree models now use 2,444 eligible supervision rows and pass 4,888 table plus 544,732 production reader comparisons; defaults select matching transfer identities. Supported test precision is only 25–29%, and null remains untrained. Broader null/role data, calibration transfer and independent evaluation remain pending; prior EC-specialist transfer failures remain unresolved. |
| 5. Reaction/interaction context | Explicit shared candidates, alternative EC mappings, direction, organism feasibility, independent interaction roles. | Pathway-only versus universal-network versus organism-specific ablations on held-out enzyme loci with actual gaps/context. | Missing GO evidence incorrectly contributed probability 0.5 to RLC diversity, commitment and self penalties. Three failing-before/passing-after tests and ten production CLI runs now verify the repair. Functional TSVs remain unchanged because RLC emits separate suggestions. Prior RLC runs had no gaps. A verified training-genome gapsmith observation now supplies 50 candidate-gap records across 46 reactions, without held-out labels. The single-genome local-context bridge now preserves local/intrinsic features with recurrence unavailable: eight real CLI runs on 29,079 unchanged claims and the 50 observed gap hypotheses verify 1,182 local contexts, unchanged sequence evidence and exact peer-run feature compatibility. Both models abstain on these new local-context inputs. Observed proteome-search gaps now reach shared integration automatically: ten real CLI replays verify all 50 audited records, file/in-memory/explicit-gap feature parity, complete/zero/missing/failed distinctions, and unchanged raw claims. Standalone RLC anchor mapping and alternative preservation are now repaired and verified. The complete three-mode observed-gap comparison is now independently audited across both transfer regimes, with no consistent context advantage; the expanded EC panel exposes low candidate recall. Calibrated contribution, independent gap/function truth and broader input coverage remain pending. |
| 6. Joint recurrence | Two-pass cohort inference, singleton conservation, density-matched background, ancestry/completeness weighting, complementary gaps. | Clade holdouts; duplicate strains; shuffled neighborhoods; genuinely fragmented/missing sequence; candidate-level and genome-level effects. | Real nucleotide-loss controls remove sequences, claims and memberships together (54 verified genome/arm runs). Contract-v3 replay previously passed exact-copy probability invariance on 118 outputs but exposed a heterogeneous-cluster defect. Complete observed-input identities now repair that defect, with 27 added JVM cases and a successful replay of the original failure. Both models are refitted from 484,202 re-exported candidates with unchanged supervision; updated controls independently verify all 118 outputs with exactly invariant numeric probabilities for both models across all 18 original genomes. Independent validation, near-duplicate/fragmentation scope and complementary-gap acceptance remain open. The close-relative recurrence benchmark (WP4) is now complete on the seed-fixed engine (`ec-prefix-identity-v4`, content-keyed permutation seed after the first run failed the R0-SC invariance control). Every invariance control passes. Narrowing toward labelled functions is not testable under the pre-registered power gate in any relation, there is no complementary narrowing, the frozen models gain nothing from close-relative features, and labelled removals are not localized above the random base rate ([WP4 report](../docs/benchmarks/v3-wp4-cohort-recurrence.md)). This is a completed benchmark with a negative result, not acceptance. |
| 7. Retention and roles | Weak-candidate retention independent of display; catalytic/accessory/transporter/regulator/paralog/subunit distinctions. | Real predictor scores and difficult same-operon alternatives; experimentally supported role truth; recall and locus ranking, including no-candidate cases. | Gapsmith now retains weak hits and preserves complex-subunit candidates separately from whole EC activity, including all source rows. The raw-claim role handoff is now repaired: 829 observed complex-subunit roles survive both learned models, with 14 mechanism tests and before/after production proof; both models still abstain on this source. Independent role training remains incomplete. The reviewed ThrRS catalytic/editing pair provides one complete GO-function training competition, not a role-labelled benchmark. Raw roles now also survive masked experiment construction; complex candidates require supported partners, and mixed catalytic/subunit absence candidates cannot bypass that requirement. Full context and role truth/training remain incomplete. |
| 8. Absence/environment | Competing missing-annotation, missing-sequence, pathway-loss and external-supply explanations; explicit medium/biomass/transport assumptions. | Gene attribution scored separately from growth/KO accuracy on complete genomes, auxotrophs and controlled sequence loss. | Explicit four-scenario absence comparison now runs through the production workflow with retained-candidate binding, bounded supply/transport, unavailable states and whole-condition budgets. Nine CLI runs and 147 independent GLPK comparisons pass; no gene attribution is promoted. A newly audited two-species nutrient dataset supplies 2,464 real assay inputs (2,240 primary), with raw-derived uncertainty and outcome-independent case construction. All 1,144 single-organism assays now run under six frozen arms (6,864 conditions), with one solver-unknown prediction retained. Paired rescue accuracy remains below the 80% constant-rescue comparator in both species for every arm; numerical verification and its solver-history diagnosis are documented in the nutrient-phenotype report. Biological absence discrimination, actual sequence-loss evaluation, empirical cohort-wide absence comparisons and separate gene-attribution accuracy remain pending. Automatic construction from run gaps now has shared budgets and preserves unavailable evidence, verified by 100 synthetic CLI/GLPK comparisons. |
| 9. Cross-feeding | Separate organism models, transport and extracellular exchange under common environmental constraints; conservative attribution. | Measured mono/coculture, exchanged metabolites and transporter KOs; separate false enzyme assignment effects. | Growth-rescue benchmark exists. New primary raw data include 1,200 primary-condition coculture cases alongside matched monocultures and supplementation; organism identities stay separate. All 7,920 matched production plans and independent checks are registered across six arms. All 39,600 scalar comparisons are audited: 39,599 agree and one original solver unknown remains; all 15,840 GPR checks agree. Replay retains all 6,204 exact prefix rows. Frozen endpoint analysis and independent recomputation are complete; printed-medium Bs underperforms constant baselines, while Ec produces no community-growth calls. Added-inorganic sensitivity improvements do not establish cross-feeding attribution. The community stage now rejects incomplete ledgers, missing organisms and contradictory summaries, with fourteen old/new CLI checks and unchanged valid outputs. Exchanged-metabolite/transporter validation and annotation effects remain pending. |
| 10. Reporting | Stage-wise baseline/final changes, evidence, alternatives and uncertainty; ontology/EC enzyme classes; browser/export reconciliation. | Real production output rendered with correct no-work, failed, missing, learned/null/role and partial-data states. | Portal mixed-scoring and complete-abstention reports now agree with the results browser; nested stage assumptions and unknown values are readable. Seven actual stored production-output replays pass through the packaged CLI, FastAPI endpoints and Chromium, preserving all candidate identities/scores and complete input-protein denominators. Gates pass 46 service and 73 visualization tests. The rebuilt JAR differs only in the visualization resource. Broader route, provenance and production-state coverage remain pending. |
| 11. Agent comparison | Public evidence separated from truth before selection; opaque IDs; no invented scores; identical inputs/guardrails/budgets for simple and learned methods; unresolved-only calls. | Unseen genomes/families; real unresolved cases; calibration-frozen decisions; correctness/harm/abstention and complete inference/tool cost. | Invalid v1 generator replaced; 21 fresh production runs yield 196 real cases, but none has matching experimental truth. All seven calibrated methods therefore abstain. Live agent completed 392 calls with usage recorded; independent outcome data and full validation remain required. |
| 12. Experiments | Evidence-informed competing assignments; bounded carbon/nitrogen/oxygen/nutrient/KO/product experiments; alternative feasible fluxes; negative/inconclusive cases and all assumptions retained. | Mask target assignments from ALL evidence/model inputs; held-out organisms and measured media/KO/secondary-product labels; single-medium, fixed, random, simple evidence and agent under equal solver budgets; fixed-precision recovery/harm/abstention/cost. | Masked GPR scenarios run through Python/Java with null, paired phenotypes, FVA, products and common budgets. Guided construction now uses raw/context candidates and independent reaction mappings; five production CLI mechanism runs agree with GLPK on 54 comparisons and preserve hidden-assignment invariance. Earlier real-model runs still disagree with the measured phenotype. The new nutrient/supplementation benchmark also fails to beat a constant-rescue comparator, despite improved individual-assay agreement in the unprinted-inorganic sensitivity arms. Supported complex/multifunction clauses now pass 200 independent synthetic CLI comparisons; combined knockouts and oracle isolation are repaired. Real partner/architecture evidence, calibrated recovery and held-out biological/product validation remain required. The masked recovery benchmark (WP5) now runs all arms under equal budgets on fully masked inputs with a passing masking audit and an independent COBRA replay: no experiment-design arm, Qwen included, obtained a calibration threshold, so none recovers any test function at fixed precision, while sequence evidence alone recovers a minority without harm. The 13-case test split cannot separate arms ([WP5 report](../docs/benchmarks/v3-wp5-masked-recovery.md)). |

## Work order and verification

1. Repair execution/evidence integrity and truthful reporting; preserve old artifacts
   as historical, with their limitations attached.
2. Verify/acquire complete prediction inputs and traceable independent labels for
   loci, roles, phenotypes, transport and products; freeze splits and exclusions.
3. Complete route parity, context/absence/role integration, train calibrated
   marginal and null models on supported channels, and run all production ablations.
4. Replace the agent evaluation and implement masked-function experiment recovery;
   run frozen equal-budget comparisons on held-out experimental truth.
5. Run regression, route, browser and empirical gates; inspect source/output hashes;
   reconcile documentation and perform a requirement-by-requirement completion audit.

Environment: use `TMPDIR=${TMPDIR:-$HOME/tmp}` for scratch work, with Java
`-Djava.io.tmpdir` set to that directory. Python test environment:
`$HOME/tmp/gspa-v3-testenv/bin/python`; set `GSPA_TEST_PYTHON` for JVM sidecars.
Do not infer a live process from old task notes; inspect the actual job/session.

## Verified progress

- 2026-10-27: [Predictor role handoff](../docs/benchmarks/v3-claim-role-bridge.md) now preserves supplied roles through the shared learned extractor and raw JSONL route. The preceding JAR fails the real-output role oracle; the repaired JAR passes all seven CLI replays. Exactly 829 complex-subunit identities change, while the other 2,640 feature digests and all functional TSVs remain unchanged. Fourteen added regressions, 1,161 JVM tests (two skips), and nine live Nextflow cases pass. This is evidence preservation, not trained role accuracy or whole-item acceptance.

- 2026-10-26: `IntegrationRunAudit` distinguishes a requested stage with no eligible
  work from executed inference. RLC with no gaps records `skipped`, reason and
  unchanged candidate counts; missing graph/layout still fails. Regression tests
  cover state preservation and the actual shared workflow.
- 2026-10-26: `verified_batch.py` replaces file-count reuse in cohort ablations and
  perturbations. Receipts cover command, executable/JAR, inputs/references/models,
  runner source, stage ledgers and output hashes. Failed/skipped required stages
  cannot certify an ablation. Old outputs are archived; changed inputs invalidate
  reuse. Thirteen process-level regression tests pass (stub engine, not biological evidence),
  including `--option=value`, multiple module files and directory dependency changes.
- 2026-10-26: the main `v3_runner.py` now checks a pre/post inference identity and
  verifies it on evaluation-only reuse. Changed launch scripts, references/models,
  auxiliary files, arguments and genome context invalidate reuse; legacy records
  without an identity are refused. Gradle build sources/resources are hashed.
  Schema-2 ledgers must identify the genome and execute requested ablation stages;
  changed sidecars also invalidate reuse. Six new hardening tests reproduced the
  failures before the fix. All 33 hardening tests pass after it. Indirect wrapper/
  manifest dependencies must be declared in `gspa.input_files`; package versions
  and remote service state remain outside the content receipt.
- 2026-10-26: JVM verification: 948 tests, zero failures/errors, two skipped;
  `:gspa-cli:shadowJar` succeeds. Python benchmark verification after the main
  runner changes: 446 tests, three optional checks skipped. The real-engine
  runner suite was also run with `GSPA_V3_ENGINE_SMOKE=1`: 22 tests pass,
  including actual Gradle-launched integration. The subsequent two additional
  verified-batch cases pass in the 13-test focused suite. These are engineering
  checks, not acceptance of the outstanding biological claims.
- Full Price input scale from the committed matrix audit: 1,517,016,382 nonzero
  complete-EC scores across six predictors. At an assumed 300 bytes per JSONL
  claim this would be about 455 GB before ensembles. This estimate is not an
  exported dataset or a production run. Whole-proteome inference still needs an
  explicit, validated memory/storage strategy; silently reusing truncated inputs
  is not an acceptable substitute.

The old Price context report used the same 154 claim-file hashes as the earlier
truncated-input evaluation. Both shipped models have `locus_model.trained=false`.
The old Stage-3 evaluation embeds answers and uses hard-coded model probabilities.
These artifacts must not be recertified without rebuilding the relevant inputs,
running the corrected pipeline and obtaining the required independent evidence.

## Replacement agent comparison (2026-10-26)

The v1 truth-selected generator has been removed from the executable evaluator.
The v2 pipeline separates verified production export, public prediction,
calibration-only policy selection and test scoring. Missing labels stay unknown,
constraints are identical across methods, unsupported thresholds abstain, failures
remain failures, and model scores come from actual matched production runs.
Sixteen comparator/evaluator regressions and the private positive-join regression
pass. The full benchmark suite after the evaluator replacement ran 462 tests
with three optional skips and no failures; the private-join test was added and
passed afterwards.

Fresh inference completed 21 genome/arm runs, yielding 38 calibration and 158 test
anomalies. The experimental truth join supports **zero** selected assignments.
Thus the run validates execution and exposes a data gap; it supplies no evidence
of accuracy. Every simple method's frozen policy abstains. The live agent also
completed all 196 cases: 392 calls, no failures, 589.932 seconds, 730,626 prompt
tokens and 71,169 completion tokens. Its calibrated policy likewise abstains.
Source receipts, public cases, private truth provenance, proposals, policies,
reports and checksums are archived in
`benchmark/v3/results/stage3-agent-evaluation-v2/`. See
[the version-2 report](../docs/benchmarks/v3-stage3-production-comparison.md).
Item 11 remains open for independent biological validation and the wider
requirements in the matrix above; the objective is unchanged.

## Masked metabolic assignment mechanism (2026-10-26)

The production experiment entry point now supports explicit competing assignments
after deleting the target's original GPR clauses and aliases. OR alternatives and
AND partners are preserved. Planning sees only opaque hypotheses, bounded numeric
evidence, structured conditions and previous conditional outcomes. A null
assignment is required. Complete candidate comparisons share one solver ledger;
growth, infeasibility, errors, alternative fluxes and conditional products remain
distinct. Java verifies requested scenarios/budgets and reports them without
promotions or calibrated attribution.

Eighteen focused Python tests, the existing 53 metabolic tests, the real Python
CLI and shared Java workflow pass. The full benchmark suite passes (463 tests,
three optional skips); the full Java suite passes (949 tests, two skips). The
Python script suite's Gradle-calling visualization test conflicts with concurrent
Gradle `test`; the Java suite was rerun separately after identifying that test
infrastructure interaction. The production JAR was rebuilt successfully.

On the stored iML1515 model, a documented hand-specified mechanism example ran
three assignments under two conditions: 20 solver calls for both fixed and live
Qwen selectors. COBRApy/GLPK agreed with all 12 control/knockout states and their
flux intervals for each arm. Qwen made two successful API requests (7,601 input
tokens, 16 output tokens). All assignments predict alanine growth despite the
registered experimental no-growth label: that mismatch is retained, and no
function recovery is claimed. See
[the mechanism report](../docs/benchmarks/v3-masked-assignment-experiments.md) and
`benchmark/v3/results/masked-assignment-mechanism/`.

Automatic generation from real candidate evidence, independent hidden function
truth, calibration and the full held-out biological/product experiment benchmark
remain outstanding. The explicitly supplied-manifest path is implemented; the
`evidence_guided` builder rejects this new format until those mappings are
implemented. This work advances item 12 without accepting it as complete.

## Actual sequence-loss control (2026-10-26)

`prepare_sequence_loss.py` deletes deterministic 10 kb blocks from real assemblies,
keeps only complete CDSs in retained fragments, and filters protein FASTAs, claims
and orthogroups consistently. Unknown-position proteins stay explicitly outside
the intervention. It reads no labels. The matched intact/coordinate-loss/sequence-
loss runner completed 54 production genome/arm runs with content-verified receipts.
The independent input audit verified exact nucleotide slices, retained protein
translations, byte-identical claims and filtered memberships. Eleven focused tests
and the full benchmark suite pass (474 tests, three optional skips).

The evaluator preserves genome/protein identity instead of merging identical
sequences. Removed proteins remain in the original reference denominator and are
also reported separately from retained proteins. Calibration is frozen before test
scoring, GO ancestor dependencies and incomplete positive-only truth are explicit,
and unmatched functions remain unverified rather than experimental negatives.

EC top-1 reference matches are 14/37 intact, 12/37 under coordinate loss and 6/37
under actual sequence loss. Among 13 retained labelled proteins, the corresponding
counts are 7, 6 and 6. No improvement is demonstrated. The EC policy meets its
90% reference-support rule on calibration (25/27 calls) but not intact test (6/12);
GO has no qualifying threshold and abstains. The policy is not retuned to this
negative result. These data advance items 6 and 8 and expose a calibration issue
under item 4; they do not complete any of those items. See
[the protocol and report](../docs/benchmarks/v3-sequence-loss.md) and the archived
`benchmark/v3/results/sequence-loss-v1/` artifacts.

## Nextflow joint cohort route (2026-10-26)

`gspa-nf/modules/cohort.nf` stages all genomes' claims/layouts and shared references,
then invokes the production two-pass batch workflow once. Both `main.nf` after
claim merging and the integration-only `cohort.nf` entry point use it. Per-genome
provenance, cohort/learned reports, stage ledgers and optional feature exports are
preserved. Required/malformed inputs fail explicitly; runtime cohort failures leave
failed ledgers for every genome in the Nextflow work directory.

Live tests reproduced two orchestration bugs before fixes: swapping claim files
between genomes could reuse an old cache entry, and an empty manifest could exit
successfully without inference. Explicit file bindings now enter the task hash,
deep hashing catches same-size/same-timestamp content edits, and empty collections
reach the required-input validator. The official Nextflow launcher is necessary;
direct framework-JAR invocation omitted JVM options needed for cache persistence.

The final Nextflow 26.04.6 execution matches the verified direct batch CLI over all
18 development genomes: 484,202 prediction rows byte-for-byte, all cohort reports,
all learned candidate records/model identity, and stage states. Inputs/engine hashes
and per-genome staged bindings verify. Eight live Nextflow regressions pass; the
full benchmark suite passes (482 tests, three optional skips) and 15 service config
tests pass. The main annotation entry point is preview-checked with the existing
Groovy parser, not a full upstream predictor run. See
[the route protocol](../docs/benchmarks/v3-nextflow-cohort.md) and
`benchmark/v3/results/nextflow-cohort-v1/`. Item 2 remains open for its other route
and reporting requirements; no biological accuracy claim follows from parity.

## Evidence-guided masked assignments (2026-10-26)

The production experiment workflow now constructs masked assignment hypotheses
from the requested protein's raw EC claims and measured neighborhood/cohort
context. It retains weak candidates, records the raw sources/scores, validates
independent reaction-level mappings, separates alternative reactions, and includes
null. Original target GPRs, final probabilities, metabolic/learned inferred claims
and refiner reaction tables cannot select the hypotheses. Conditions come from
exact chemical identity or explicit supported exchange hints; all inputs still
pass the sidecar's structured-condition and boundary checks. Explicit non-catalytic
and complex-only roles are not silently made catalytic. Automatic complex and
multifunction clauses remain open; supported explicit clauses remain available.

Fourteen added JVM cases cover construction and the real Java/Python path. The
full JVM suite passes: 963 tests, zero failures/errors, two skips; the JAR builds.
A cleanup regression also reproduces and fixes an old construction report
surviving a later run with experiments disabled. A concurrent Gradle recompile
invalidated one intermediate test run; that evidence was discarded, and the final
full suite was executed serially against the final sources.
The final benchmark suite passes (482 tests, three optional skips, including eight
live Nextflow checks against the rebuilt engine); all 18 Python masking tests pass.

Five built-CLI executions on a declared synthetic network cover single-medium,
fixed, seeded-random and evidence-guided selection, plus a changed hidden original
assignment. All use the same generated public problem and the same 20-call cap;
the single-medium arm uses 10 calls and the others 20. Changing the original target
assignment leaves the public problem and comparison cells unchanged. Independent
COBRApy/GLPK checks agree on all 54 control/knockout states and their checked flux
intervals. These are mechanism checks, not an accuracy benchmark or an agent
comparison. The earlier real-model negative phenotype result remains unchanged.

See [the updated protocol](../docs/benchmarks/v3-masked-assignment-experiments.md)
and `benchmark/v3/results/guided-masked-assignment-v1/`. This advances item 12;
source-level masking/splits for real predictor data, complex/multifunction
construction, frozen confidence policies and held-out biological/product
validation remain required. No whole item is accepted by this work.

## Locus/null truth integrity and real-data replay (2026-10-26)

Five failing preparation regressions and a failing trainer regression reproduced
three problems: an explicit negative label was read as positive; incomplete groups
could survive label filtering; and equal locus names in different genomes merged.
The repaired builder preserves explicit polarity and referenced negative truth,
keeps GO negatives exact, rejects conflicting assertions, and verifies each group
against the complete exported function/role/genome candidate universe after
label joining and family masking. Incomplete groups retain marginal rows but
cannot teach null. Production training/evaluation verify the membership/source
certificate again. Unconfirmed closed-world labels cannot supervise null.

Ten preparation and six trainer regressions were added. The full benchmark suite
passes (492 tests, three optional skips, including eight live Nextflow tests);
all 40 trainer tests pass. No JVM implementation changed. Rebuilding the real
18-genome cohort preserves every original feature, label and split for all 4,262
rows. Both models refit with exactly unchanged scoring/calibration parameters;
the new artifacts explicitly identify their closed-world reference-support target.
Four production CLI runs verify old/new logistic and tree artifacts on one real
genome: each pair has 26,328 byte-identical prediction rows and identical learned
candidate records.

The cohort has 541 positive candidate rows, 3,721 unconfirmed rows, no explicit
negative rows and no complete locus declarations. Both locus layers therefore
remain correctly untrained. This fixes prerequisites for items 4/7, not the
missing empirical validation. See [the protocol](../docs/benchmarks/v3-locus-truth.md)
and `benchmark/v3/results/locus-truth-v2/`. An available next data source to audit
is the local 11 GB `benchmark/neural/cafa6_recon/goa_uniprot_all.gaf.gz` snapshot;
its negative assertions and suitability for complete groups have not been checked.

## GOA negative audit and first reviewed competition (2026-10-26)

The complete GAF scan now verifies all 667,198,446 lines, gzip integrity and
pre/post source/code/mapping hashes. It finds 10,526 negative annotations,
4,117 with experimental codes. Thirteen rows join cohort accessions; one is
nonexperimental. Exact intersection with all 484,202 production candidates in
18 genomes finds four candidate matches. Relations, isoforms and assay context
are preserved; neither missing annotations nor accession matches create truth.

Full-text review of PMID:15240874 and exact sequence/versioned-accession checks
support one complete two-protein GO:0004829 competition in the existing training
genome GCA_000007005.1. The standard builder and trainer validator accept its
complete membership after family masking. A separate augmented table preserves
all 4,262 original identities/features/binary labels/splits; one unconfirmed zero
now has explicit negative support. There are no complete calibration/test groups
and no all-negative outcomes, so no null model was fitted or promoted.

Other assertions remain excluded or pending, including a source/reaction mismatch
for Q6LZY8 and broader process negatives that cannot be copied into generic GO
labels. The audit does not claim an exhaustive review of every reference.
See [the source audit and reproduction protocol](../docs/benchmarks/v3-gaf-negative-audit.md),
`benchmark/v3/results/gaf-negative-audit-v1/` and
`benchmark/v3/results/reviewed-thrs-locus-v1/`. Items 4 and 7 remain open.

The final benchmark suite passes: 504 tests, no failures, three optional skips,
including eight live Nextflow tests. Twelve new tests cover inventory/coverage
integrity and exact sequence/version checks. No JVM implementation changed.

## Learned-model input coverage (2026-10-26)

Actual source names now survive extraction, labelled-table preparation and the
training/calibration digest. The trainer freezes exact source/function/role/
availability profiles using only train/calibration data. Both classes must occur
in both splits. Unsupported production candidates receive null learned scores,
retain their preceding annotations/floors and cannot form a filtered locus
competition. Reports, exports and the browser preserve the reasons. Partial
coverage records mixed scoring even when all supported scores remain report-only;
an entirely unsupported workload records a skipped learned stage.

The real 18-genome replay preserves 484,202 numerical vectors and 4,262 training
rows, with unchanged fitted parameters for both models. Only 462/608 previously
examined test rows meet the coverage rule; 146 remain explicit exclusions. Null
is still untrained: one complete positive/negative training group does not supply
an all-negative outcome or calibration/test groups.

Six actual CLI executions compare both models to matched baselines. For the real
homology genome, 18,698 scores agree with Python to below 4e-15, and 7,630
unsupported function rows remain unchanged. All 94,338 compact CLEAN candidates
remain unsupported; both model runs produce TSVs byte-identical to baseline.
These truncated, previously examined Price inputs are not a whole-proteome or
independent accuracy benchmark. Real mixed output also renders in Chromium with
26,328 joined candidates, correct unsupported reasons and no JavaScript errors.

The final JVM suite passes 968 tests (two skips, zero failures/errors), including
a regression that first reproduced the report-only mixed-state defect. The
Python model tests pass 47 cases; browser payload tests pass 37 and real Chromium
tests pass 14. The benchmark suite passes 504 tests with three optional skips;
all eight live Nextflow regressions also pass after the final build.
See [the protocol and limitations](../docs/benchmarks/v3-model-input-support.md)
and `benchmark/v3/results/model-input-support-v1/` for receipts and checksums.

This supplies a necessary categorical coverage guard. Predictor versions,
reference databases, score distributions and taxonomic transfer remain unchecked;
profile coverage is not proof of calibration/generalization. Items 2, 4, 7 and 10
remain open, as do all other whole-item acceptance gates.

## Lossless Price matrix export and capacity measurement (2026-10-26)

The historical Price runner still points at the earlier compact input directory;
its full-context completion claim has now also been corrected in the data/export
protocols. The 132 verified source matrices contain 1,526,919,081 nonzero complete
and preliminary EC scores. A frozen all-matrix plan exports on node-local scratch
and publishes only independently verified, hash-matching copies to persistent
storage. Raw scores/identifiers and weak/unplaced/unresolved candidates survive.
No threshold or top-k is introduced to fit the benchmark into available resources.

The first real run exposed a false target-statistics check: the compact extractor
had converted to float32 and remapped obsolete ECs using maximum reduction, while
the full exporter compared untransformed values. Array 9890 was stopped and its
failures retained. The corrected comparison reproduces only that historical
projection and now checks complete target-vector hashes as well as counts/maxima.
Its mapping reference matches the archived extraction snapshot exactly. Raw export
values and identifiers remain unchanged. Previously failing TopEC and EnzBERT
parts now pass every-claim verification (7,163 and 349,400 claims respectively).

The corrected full plan is `/data/hohndor/gspa-v3/price-full-matrix-v2/`: array 9965
completed the two regression cases; array 9967 processes the other 130 matrices,
two at a time. This remains an ongoing acquisition, not a completed benchmark.
Inspect live Slurm state and receipts before continuing; do not infer liveness
from this note. The persistent store had 7.2 TB available at launch.

Production capacity job 9913 completed stage 0 and stage 1 for the complete TopEC
GCF_000236665.1 matrix. Both preserve all 3,481 nonzero candidates from 3,494 matrix
rows. Peak RSS was 4.68/4.77 GiB; elapsed time was 44.77/1,010.67 seconds. Stage 1
rebuilt the ontology dependency cache, dominating its first-run time. This small,
sparse matrix does not prove dense-input or cohort capacity. Job 10011 measures
the already verified 349,400-claim EnzBERT matrix separately.

Eleven new regressions cover independent matrix verification, corrupted or missing
claims, wrong accession versions, changed inputs, immutable publication, damaged
copies and compact-statistics projection. The focused suite passes 37 tests; the
full benchmark suite passes 515 with three optional skips, including live Nextflow.
No JVM source changed. See [the protocol](../docs/benchmarks/v3-price-streaming-export.md)
and `benchmark/v3/results/price-full-matrix-v1/` for the partial evidence snapshot.

Remaining under item 1: finish/reconcile all exports, measure and support dense
inference/cohort memory requirements, consistently handle obsolete/current EC
identity in biological evaluation, and run the complete frozen comparison.
Original predictor FASTA identity, independent calibration/truth and every other
whole-item acceptance gate remain open. These engineering results do not change
that status.

## Larger capacity check and bounded candidate comparison (2026-10-26)

Job 10011 completed both production capacity arms for the full 349,400-candidate
EnzBERT GCF_000236665.1 matrix. The no-priors combiner takes 94.47 seconds and
7,782,496 KiB peak Java RSS; default priors take 403.07 seconds and 6,492,324 KiB.
Both outputs retain every candidate and are byte-identical. This is retention and
resource evidence, not an accuracy improvement. These capacity arm names must not
be confused with the raw-predictor maximum-score accuracy baseline.

The earlier checker materialized the expected key set and entire output in Python.
It now externally sorts identity keys on job scratch with a 64 MiB sort buffer and
compares every key, including duplicate detection. Eight regressions cover exact
identity, missing/extra/changed/duplicate candidates, malformed inputs, bounded
Python allocation, and retained failure evidence. Independent job 10040 compares
both real EnzBERT outputs with the new checker and verifies 33 recorded file hashes.
The broader benchmark run reports 523 tests with no failures and 11 skips: the
eight live Nextflow opt-ins plus three other optional checks. Existing live results
apply to the unchanged JAR/route. No JVM source changed.

Job 10037 runs complete DeepProZyme GCF_000236665.1 baseline integration on
9,790,188 candidates with a 64 GiB heap/80 GiB allocation. At the latest check it
has loaded all claims and entered inference, but has not completed. The frozen
code/launch metadata and EnzBERT receipts are archived under
`benchmark/v3/results/price-capacity-v2/`. Its export progress snapshot records
70/132 parts and 55,334,600 claims at 17:44 UTC, with no failures. This snapshot
counts worker receipts; it does not rehash all published bulk bytes.

Dense/cohort memory, complete export reconciliation, full ablations and independent
biological validation remain open. The disk-based candidate comparison does not
make the JVM or the separate full-JSON stage-ledger validator memory-bounded.

## Remove the legacy 100-candidate scoring switch (2026-10-26)

The legacy refiner still gated its weak-evidence positive-prior ceiling on the
total number of protein/function candidates. A regression reproduced a score
change from 0.92765 to 0.52410 when an unrelated candidate crossed that boundary.
The candidate's own likelihood and prior contribution now determine the ceiling;
the rule already used for runs of at least 100 candidates remains unchanged.
Strong positive and negative context contributions retain their prior behavior.

Eight actual production CLI genome/build runs independently reproduce the defect
using a declared synthetic metabolic gap: the old target score changes from
0.96095 at 99 candidates to 0.52434 at 100. The repaired score is 0.52434 for
1/99/100/101 candidates, and the complete 100/101-candidate outputs are
byte-identical between builds. Content receipts bind both JARs and every input
and output. These are mechanism fixtures, not biological labels or evidence
of improved accuracy.

The complete JVM suite passes 972 tests (two skips, no failures/errors); the JAR
build succeeds. The benchmark suite passes 523 tests with three optional skips,
including eight live Nextflow checks against the rebuilt JAR. The learned-context
overview no longer incorrectly says that real training has never occurred, and
documents the version-2 contract, supported-input guard and untrained null layer.
See [the repair and reproduction protocol](../docs/benchmarks/v3-candidate-count.md)
and `benchmark/v3/results/candidate-count-v1/`. The preserved repaired JAR is
`58dbebf1cf6ad97cd216d676b0cf1221600a97c7350f6f45abf27b54c9669654`.

The cap itself remains a legacy heuristic. Null/role training, full biological
calibration and generalization remain outstanding; item 4 is not complete.
Running remote capacity jobs retain their frozen older engine and are not
silently recertified against this build.

## First dense baseline capacity gate completed (2026-10-26)

Job 10037 has completed with its original frozen `c469273...` JAR. All 9,790,188
DeepProZyme GCF_000236665.1 candidates survive production no-priors integration
and the final exact disk-based key comparison. JVM elapsed time is 930.31 seconds,
with 56,327,604 KiB peak RSS (53.72 GiB). Output consists of an approximately
859 MiB prediction TSV and 2.5 GiB full stage ledger. Job 10053 independently
rehashes 25 recorded input/output files after measurement and confirms every hash.
Receipts, resource records, code identity and the recheck are archived under
`benchmark/v3/results/price-capacity-v3/`; bulk outputs stay at the recorded paths.

Array 9967's throttle is now four, following a live resource check (40 logical
CPUs, 128,722 MiB configured node memory; each export requests two CPUs/8 GiB).
This scheduling change does not alter the frozen export code, sources or inputs.
The all-matrix export is still incomplete. Baseline capacity for this single dense
matrix does not establish larger-matrix, default-prior or joint-cohort capacity.
IBEX currently offers batch nodes with at least 336,896 MiB and large-memory nodes
with at least 3,018,752 MiB; these are observed resources, not inference results.

## Observed HMMER and timeout regressions (2026-10-26)

[HMMER verification](../docs/benchmarks/v3-hmmer-observed.md) records real
HMMER execution on synthetic inputs, failed before-fix cases, and old/new CLI
outputs. A valid installed tool previously produced UNAVAILABLE because
`hmmsearch --version` is unsupported. Corrected probing, strict numeric/accession
contracts and CLI thread forwarding now pass. Seventeen adapter cases include
three live-tool checks; two added CLI cases and the pipeline assertion cover the
thread setting. Annotation and direct integration agree byte-for-byte under the
same no-prior workflow; this is not a biological accuracy result. Full JVM tests:
991, zero failures/errors, two skips. Full benchmark tests with the final cached
JAR: 525, zero failures, three optional skips; all eight live Nextflow cases run.

The timeout regression reproduced a surviving SIGTERM-ignoring descendant after
the old runner timed out. The repaired runner terminates the separate process
group and writes no success receipt; it cannot guarantee cleanup of a process
that deliberately creates a new session. All 23 focused runner/capacity tests
pass. `benchmark/v3/results/batch-timeout-v1/` retains the old code, failed log,
passing gates and frozen dense-prior launch. Capacity results now record both
per-arm inference deadlines and total elapsed time including verification.
Slurm 10058 uses a four-hour inference deadline for the full 9.79-million-claim
DeepProZyme stage1 run, on the original capacity JAR. Results remain pending;
its running state does not establish dense-prior capacity.

AntiFam follow-up: the same unsupported version probe and malformed-statistic
contracts were reproduced in the second hmmsearch adapter. Twelve new cases
failed before repair and pass afterwards, including real matching/no-hit and
missing-gathering-threshold failure paths. Both adapters share the verified
probe and honor CLI thread settings. The final JVM suite passes 1,003 tests
(two skips), and all eight live Nextflow tests pass against that exact JAR.
Old/new AntiFam CLI runs change from UNAVAILABLE/zero annotations to
SUCCESS/one expected synthetic PSEUDOGENE annotation. Both emit zero raw
integration claims; the source-to-evidence map lacks AntiFam. Functional
rescoring from that quality flag is still unverified. The four-run direct-HMMER
route comparison passes again after extracting the shared probe. Evidence:
`benchmark/v3/results/antifam-observed-v1/`; no biological accuracy claim.

## Essentiality candidate indexing and protein identity (2026-10-26)

[Verified investigation](../docs/benchmarks/v3-essentiality-index.md) found a
second key parser splitting UniProt-shaped protein IDs at the wrong delimiters.
Three new round-trip tests and actual old/new CLI inference reproduce and repair
the targeted-rescue crash; ordinary-ID scores remain unchanged.

A live stack from dense-prior job 10058 samples repeated essentiality candidate
scans and expensive Groovy array conversion. A fresh per-iteration GO index and
direct key-array construction preserve all 240 recorded prior states (90 with
rescues) across both modes and repeated/changed inputs. The 2,000-EC/32-category
regression reduces key visits from 64,000 to 2,000. Synthetic 100,000-candidate
prior initialization falls from median 4.493 s to 0.072 s; this is not an
end-to-end or biological improvement claim. Existing heuristic floors remain.

Final local validation: 1,010 JVM tests, zero failures/errors, two skips; 525
benchmark tests, zero failures, three optional skips, including eight live
Nextflow checks on the indexed JAR. Frozen full-input jobs: EnzBERT stage1 10079
completed (349,400 candidates, 8 GiB heap/12 GiB allocation), DeepProZyme stage1 10080
(9,790,188 candidates, 64 GiB heap/80 GiB allocation, waits for original 10058).
Original frozen jobs and outputs are unchanged. EnzBERT inference takes 224.56 s
with 3.37 GiB peak RSS; total measurement including verification is 243.40 s.
Independent job 10082 compares every candidate and rehashes 36 recorded files
twice: predictions are byte-identical to the prior complete stage1 run. Both
jobs report COMPLETED/exit 0. Heap and concurrent-load differences prevent
treating this as a controlled end-to-end speedup. Dense/cohort results remain
required before broader capacity acceptance. Evidence archives:
`benchmark/v3/results/claim-key-v1/` and `benchmark/v3/results/essentiality-index-v1/`.


## Supported complex/multifunction construction and combined knockouts (2026-10-26)

Independent measured evidence now supplies explicit partner AND clauses and named
joint activity groups in the guided route. Alternative EC mappings remain separate,
complex-subunit roles cannot silently become monomers, and non-catalytic roles stay
excluded. Deterministic per-group enumeration and final hypothesis caps expose
omissions; no hidden GPR, function confirmation or calibrated score is introduced.
Sixteen added JVM cases cover semantics, roles, aliases, grouping, deduplication,
ordering, truncation and hidden-assignment invariance. The final JVM suite passes
1,026 tests, two skips, zero failures/errors.

Two failing real LP regressions showed that separately applied gene knockouts
could leave OR isozyme alternatives active. All condition deletions and the paired
target deletion now evaluate together. Twenty masked-assignment tests and all 53
metabolic tests pass. The independent COBRA checker also leaked an unused gene's
knockout state across cells. Its two failing isolation/order regressions now pass
with a separate model copy per simulation; three oracle regressions pass in total.
The first failed random-arm check and independent isolated comparisons are retained.

Five new actual CLI runs construct null, complex, second-activity and joint
hypotheses against six conditions. All 200 phenotype/FVA comparisons agree with
independent GLPK, within the shared 256-call cap; changing hidden target assignments
preserves the public problem and every cell. Five earlier simple-fixture CLI runs
also pass all 54 comparisons on the same JAR. These synthetic tests establish
mechanisms, not biological recovery or planner superiority. The full benchmark
suite passes 528 tests with 11 opt-in/optional skips; all eight live Nextflow tests
pass separately on this build. No further JVM changes occurred after the build.

Evidence: `benchmark/v3/results/supported-assignments-v1/` and the
[updated protocol](../docs/benchmarks/v3-masked-assignment-experiments.md).
JAR: `006ecc5339125b5845c1a27cceb175077a4f24975dc02c9f2285f414455664cc`.
Real partner/architecture evidence acquisition, source-level masking/splits,
frozen confidence rules and held-out phenotype/product validation remain open.
No whole item is accepted by this work. Dense-prior job 10058 remains live and
optimized job 10080 remains dependent on it; the all-matrix export is still running.


## InterProScan score contracts and genuine output (2026-10-26)

The parser treated every method statistic as an E-value. Its fallback also turned
malformed statistics into 0.9, and valid profile scores could become negative.
Seventeen focused regressions reproduced score/provenance/batch-failure/thread
problems. The corrected parser distinguishes known E-values from profile and
unreported statistics, preserves original values and semantics, and marks its
legacy score transforms as uncalibrated. The annotation route now honors the
thread budget and exposes the adapter's local-database-only option.

Completed Slurm job 10095 ran installed InterProScan 5.72-103.0 with four analyses,
two public proteins and a synthetic control, rechecking 3,951 bound files. The
actual output reproduces three negative scores in nine old-engine annotations;
all nine identities survive repair, while the six valid E-value-derived scores
remain unchanged. Seven historical TSV parser replays preserve all 379,740
annotation identities and repair 33,758 negative scores. Their historical execution
provenance and biological correctness are not newly established by this replay.

The final JVM state passes 1,046 tests with two skips, zero failures/errors; 19
score/observed-output cases and the pipeline regression pass. The benchmark suite
passes 528 tests with three optional skips, including all eight live Nextflow
checks on JAR c0def1656fc17170869b1d8f25b80e1bf433ecbc583794f63c27aff23b1bc821.
The two CLI test helpers now default to ~/tmp rather than the forbidden RAM tmpfs.
Frozen job 10096 completed with exit 0: actual annotation runs produce nine
identical raw claims, and annotation-plus-integration matches direct integration
byte for byte. All 24 copied output hashes verify independently after transfer. See
[the protocol](../docs/benchmarks/v3-interpro-observed.md) and
`benchmark/v3/results/interpro-observed-v1/` for the observed fixture and evidence.

Per-method confidence remains a legacy heuristic; explicit metadata does not
calibrate the provisional integration model. Other adapters, full route/coverage
failure combinations and independent biological acceptance remain open. No whole
item is accepted. Original dense-prior 10058 and optimized dependency 10080 retain
their frozen engines; no result from them is silently attributed to this JAR.


## Verified shuffle and duplicate-strain controls (2026-10-26)

The historical no-argument perturbation entry point now dispatches to explicit
prepare/run/calibrate/evaluate commands. Frozen preparation preserves all 49,463
proteins and claims, shuffles 49,418 within their original contigs, and creates
five exact copies of a training strain with its original clade/cluster metadata.
Independent checks rehash all inputs/outputs and verify metadata, memberships,
FASTA coverage and coordinate-slot conservation. All 59 production genome/arm
outputs have executed cohort and learned stages and valid receipts.

Calibration uses intact calibration genomes only. EC selects 0.44 (25/27 supported);
GO abstains. Test EC top-1 agreement is 14/37 in each arm. Intact and duplicate EC
calls are 6 supported/6 unverified; shuffle gives 7/5, with net supported change
+1 (paired genome-bootstrap interval −3 to +3). This does not validate a benefit
from intact neighborhoods or transfer of 90% calibration support.

All 156,101 test candidate identities survive duplication. Of these, 114,697 have
numeric probabilities in both arms and 41,404 are unsupported in both; no support
transitions occur. Maximum learned probability change is 0.0017367852562789055.
Raw peer/background counts and duplicate-sensitive permutation features still
reach the fitted model, so exact score invariance remains a repair requirement.
These observations were not used to retune thresholds.

Three pre-fix evaluator cases fail on null probabilities, missing coverage and
malformed/duplicate records. Ten new focused tests and eleven sequence-loss
regressions pass; the full benchmark gate passes 538 tests, three skips, including
eight live Nextflow checks. No JVM changes were made in this slice. Evidence and
source snapshots: `benchmark/v3/results/cohort-controls-v2/`;
[protocol](../docs/benchmarks/v3-cohort-controls.md). No whole item is accepted.


## Strain-cluster permutation correction (2026-10-26)

The label-free duplicate replay exposed a false significance gain: independent
background draws for exact copies reduced the strain cluster's null variance.
One shared random stream per cluster and permutation now keeps corresponding
member draws dependent and prevents copies consuming other units' random draws.
Five before-fix checks fail and pass after repair. The production synthetic replay
now preserves permutation p-value/excess across zero/one/three/five copies. Raw
peer/background count columns still change model margins and require a separate
feature-contract/training repair.

The final JVM gate passes 1,050 tests, two optional skips, zero failures/errors.
The frozen rebuilt JAR is a792849b501e7ad7a9989488ea3b2ce2bd85242de44b0f279b213272bd5a8547.
The complete benchmark gate passes 538 tests, three skips, including eight live
Nextflow checks. The fresh 59-output production replay completed with independently verified
hashes/stages and unchanged original candidate identities. Each arm retains all
484,202 original candidates. Across all 18 genomes, duplicate-probability change
falls from 0.00196057 to 0.00164723; 346,269 numeric pairs and 137,933 unsupported
pairs remain, with no support transitions. No function labels were read and no
policy was refitted. The nonzero residual remains a failed invariance requirement.
Model calibration for corrected features and full duplication invariance remain
unaccepted. [Protocol](../docs/benchmarks/v3-cohort-permutation.md), evidence under
`benchmark/v3/results/cohort-permutation-v1/`.


## Cohort feature contract migration and broader duplicate failure (2026-10-27)

Version 3 removes six legacy unweighted cohort columns and two raw peer/background
count columns. The exporter now reports weighted-context availability, and two
metadata coverage fractions use clade/strain weights. Three failing regressions
now pass; a genuine version-2 fixture is rejected. The rebuilt engine passes
1,055 JVM tests with two optional skips. The complete benchmark gate passes 543
tests, three skips, including nine live Nextflow checks and actual rejection of
an incompatible model. The Python trainer passes 40 tests.

The production re-export preserves all 484,202 candidate identities/source profiles
and non-cohort values, drops exactly eight columns, and changes only repaired
permutation statistics among retained columns. Both models are refitted under the
original training/calibration protocol with all 4,262 supervision rows unchanged.
The 462/608 supported test rows remain a reference-support evaluation; 146 are
withheld. At frozen display thresholds, reference support is 15/32 for logistic and
21/59 for the tree. Both null layers remain untrained; no biological accuracy or
generalization claim follows.

Both models complete all three real controls: 118 independently verified
genome/arm outputs. Across all 18 original genomes, duplication preserves 346,269
numeric probabilities and 137,933 unsupported pairs, with no missing identities
or support transitions. Maximum difference is 2.22e-16 for logistic and zero for
the tree. Separate whole-genome policies select logistic EC 0.44; GO and both tree
policies abstain. Test EC top-1 agreement remains 14/37 for logistic and 13/37 for
the tree in each arm. Logistic intact/duplicate calls are 6 supported/6 unverified;
shuffle is 7/5. The calibration-support failure remains visible.

A broader synthetic replay still fails: when a strain cluster contains differing
observations, exact copies of one member shift the cluster's average. Effective
N stays 1 but smoothed support rises from 0.5 to 0.678571 with five copies. This
requires deduplicating identical evidence within heterogeneous clusters while
preserving distinct members. The real-control success cannot certify general
duplication invariance.

Old engines/models/results remain preserved; current local cohort, sequence-loss
and agent runners default to the version-3 models, with an explicit model-directory
override. Engine ec9be608a606c05fa5d543fddec2434e9d7ce51f185465f7d151a30def33e136.
[Protocol](../docs/benchmarks/v3-cohort-contract.md); evidence/models/source snapshots
under `benchmark/v3/results/cohort-contract-v3/`. No whole item is accepted.

## Heterogeneous-cluster repair and complete export coverage (2026-10-27)

The previous review turn produced fresh test/reproduction evidence and a persistent
review record; it was progress, not a blocked or no-progress turn. The active
objective remains all twelve original requirements.

The complete observed-input identity repair fixes duplicate reweighting inside
heterogeneous strain clusters, consistently across all weighted cohort summaries.
Four cases failed before repair. Twenty-seven added JVM cases cover the failure,
metadata/role/coordinate distinctions, multiple contigs/paralogs, identifier/order
invariance, subset representatives and preservation of every output candidate.
The archived production replay now gives support 0.5 for 0/1/3/5 copies with zero
model-column or attributable margin change. Full JVM gates pass 1,082 tests
(six optional skips); the benchmark gate passes 551 tests (three optional skips,
including nine executed Nextflow cases).

Fresh 18-genome export preserves 484,202 identities/source profiles and all
non-cohort values. Canonical permutation sampling changes 5,043 excess values and
893 p-values. Both models are refitted with all 4,262 supervision rows/splits
unchanged. Test coverage remains 462/608, and null layers remain untrained.
Updated logistic/tree control replays independently verify all 118 outputs. Across
all 18 original genomes, 346,269 numeric probabilities per model are exactly
invariant under duplication; 137,933 unsupported candidates retain their status,
with no missing candidates. Frozen call policies and held-out reference-support
counts are unchanged, including failed calibration transfer. No biological
acceptance claim follows from the correctness repair. See
[the repair protocol](../docs/benchmarks/v3-cohort-evidence-identity.md).

All 132 full Price matrix parts now have verified publication receipts, totaling
1,526,919,081 claims with no count mismatches. Independent collection audit 10109
is rehashing all 851 bound files. Its seven integrity tests pass. Dense
DeepProZyme default-prior job 10058 completed with 9,790,188 candidates preserved,
2:44:34 Java time and 49.91 GiB peak RSS; optimized job 10080 is running and
comparison 10108 is queued. These are capacity/integrity results, not annotation
accuracy or completion of recommendation 1.

## AntiFam quality repair (2026-10-27)

[Typed quality preservation](../docs/benchmarks/v3-antifam-quality.md) addresses review finding 5.
Raw observations have no fabricated functional probability, regional evidence is
preserved, and current learned models abstain on flagged proteins. Training and
label-join readers reject unsupported quality inputs. This does not establish
biological detection accuracy or a learned penalty, and no whole item is signed off.

## Reaction-local missing evidence (2026-10-27)

The [repair record](../docs/benchmarks/v3-rlc-missing-evidence.md) archives
three reproduced regressions, ten before/after production CLI runs, the 1,113-test
JVM gate (two optional skips), and nine passing live Nextflow checks. Missing
predictions contribute no diversity, commitment or self penalty; explicit 0.5
claims are preserved. This closes a scoring defect, not item 5. Genuine gaps and
suggestion-aware biological comparisons remain open.

## Reaction-table gap eligibility (2026-10-27)

The [converter repair](../docs/benchmarks/v3-gap-table-contract.md) groups all
hits before gap selection, excludes strong/unknown/spontaneous/complex evidence,
normalizes EC mappings and rejects malformed tables before opening output. Eleven
of twelve initial CLI regressions fail before repair; all seventeen final checks
pass. The 569-test benchmark gate passes with 12 optional skips. Genuine installed
tool validation, pathway namespaces and subunit-aware gap inference remain open.

## Completed dense-prior and collection checks (2026-10-27)

The [dense-prior archive](../benchmark/v3/results/price-capacity-v4/README.md)
now includes the optimized run and successful independent full-candidate/TSV
comparison. The [collection archive](../benchmark/v3/results/price-full-matrix-v2/README.md)
now includes the successful 851-file audit of all 132 full export parts. These
close the recorded engineering checks, not biological evaluation or larger/cohort
capacity.

## Genuine pathway output and adapter repair (2026-10-27)

The [observed gapsmith record](../docs/benchmarks/v3-gapsmith-observed.md) binds
a complete training-proteome search to the repaired adapter. Job 10111 completed
with exit 0 and unchanged references/inputs. The old parser yields zero claims
from 13,147 rows; the repair retains 3,469 candidates for 802 proteins, separating
EC candidates from reaction/subunit candidates and retaining every raw row.
Nine input and fourteen initial output regressions fail before repair; the final
change adds 34 JVM cases. The full 1,147-test gate passes (two optional skips), as
do nine live Nextflow cases and seven CLI replays. An added failure-before check
also prevents stale observation files when reusing an output directory. Both
learned models explicitly abstain on the unseen source. The complete real-table
gap audit verifies 50 candidate records covering all 46 eligible reactions.

Intermediate build/parser and external staging failures are preserved. These
checks establish acquisition, parsing, retention and route behavior, not pathway
accuracy, calibrated role assignment or the required held-out context comparison.
No whole item is accepted.

## Independent RLC anchor mappings (2026-10-27)

The [mapping repair](../docs/benchmarks/v3-rlc-mapping.md) removes the hidden
pathway-database dependency, retains all supplied EC-to-GO associations, and
prevents correlated labels from multiplying diversity. Ten added JVM cases
pass; the full gates are 1,221 JVM tests (two optional skips), 573 benchmark
tests (twelve optional discovery skips), and nine live Nextflow checks.
Twenty-nine CLI replays cover real mapping recovery, preserved automatic gaps,
and missing-evidence controls. Real standalone mapping now yields the same
820 feature rows and 41 suggestions as the previous pathway-backed route,
with identical functional predictions. The real map is single-valued, so
multiple-association behavior is supported by synthetic regressions only.
RLC remains heuristic; item 5 and every whole audit item remain open.

## Full-cohort pathway acquisition checkpoint (2026-10-27)

The [acquisition protocol](../docs/benchmarks/v3-cohort-pathway-acquisition.md)
freezes all 18 acquired proteomes before searching, without function-label
selection. Array 10112 finished with eight verified bacterial searches, retaining
147,818 reaction rows and 15,384 pathway rows, and ten explicit archaeal preflight
failures. The installed archaeal database was incomplete; real execution also
exposed a directory-marker requirement. Both are covered by added regression
checks. The full benchmark gate passes 591 tests, with twelve optional skips.

Reference acquisition 10120 is publishing 46,477 files from checksum-verified
downloads; its time limit was extended to three hours because shared-storage metadata
I/O is slow. Retry array 10131 waits on `afterok:10120`. The independent audit
still reports incomplete (8/18), and preserves all failed attempts. Complete
search acquisition, production gap replay, reference-overlap audit and matched
context/biological evaluation remain required. No whole item is accepted.

## Partial cohort replay and confirmed reference overlap (2026-10-27)

The [replay and audit](../docs/benchmarks/v3-cohort-pathway-replay.md) completes
32 production CLI calls for all eight verified bacterial searches. It preserves
42,795 raw candidates and checks all 372 eligible reaction groups. Automatic and
explicit gap routes have identical features, gap records and suggestions for
264,687 homology candidates, 389 gap records and 282 suggestions. Functional TSVs
remain byte-identical. These are local-context execution checks, not joint
cohort, trained-model or biological comparisons. Ten archaeal searches still
depend on reference publication; the replay receipt remains `partial_verified`.

Full-sequence audit 10133 confirms 395 target proteins identical to named
reference sequences, including 93 test proteins. This lower-bound finding rules
out treating these searches as proof of unseen-sequence performance. The first
scan job's scheduler failure is retained. A repeated training-genome search also
adds two weak-hit EC candidates with identical query/tool/reference hashes; its
pathway table and 50 production gaps remain unchanged. The cause is unresolved.
No accuracy thresholds or labels are adjusted in response to these diagnostics.

Nine added benchmark regressions pass; the complete gate is 600 tests with
twelve optional skips. No JVM code changed. All replay outputs, exact commands,
hashes, source snapshots and negative findings are preserved under
`benchmark/v3/results/cohort-pathway-replay-v1/`. Full acquisition, reproducibility,
reference independence and matched context/biological acceptance remain open.
No whole audit item is accepted.

## Untestable reaction signatures (2026-10-27)

The [signature-availability repair](../docs/benchmarks/v3-signature-availability.md)
prevents an empty signature, or one smaller than the required anchor count, from
creating negative recurrence evidence. Present families become unknown-context;
family presence/copy observations and layout availability survive. Local context
is withheld from learned inputs when structurally untestable. Testable negative
windows and certified/uncertified family absence remain distinct.

Three initial cohort failures and an intermediate local-bridge failure are
preserved. Eight added JVM cases, ten before/after CLI runs, the 1,229-test JVM
gate, all four live HMMER/AntiFam checks and the 600-test benchmark gate pass.
The latter includes all nine live Nextflow checks with three other optional skips.
Matched eighteen-genome exports preserve all 484,202 identities, non-cohort values
and functional TSV bytes. Context features change for 4,780 candidates; 4,779 lose
unsupported local context and 4,064 lose informative peer evidence. Both models
are refitted with all 4,262 supervision records and original splits preserved.
Null layers remain untrained and test coverage remains 462/608; these models
predict reference support, not independently established enzyme correctness.

Both models' 118 intact/shuffled/duplicated outputs now verify. For each model,
346,269 numeric probabilities are exactly invariant to duplication and 137,933
unsupported candidates remain unsupported. Logistic EC selects 0.45 on calibration
(25/26 supported) but still yields only 6 supported/6 unverified test calls;
shuffle yields 7/5, with net change +1 and interval −3 to +3. Other policies abstain.
Reference independence, actual context ablations, independent locus/role/null
truth and biological validation remain required. No whole item is accepted.
# Three context modes and complete acquisition (2026-10-27)

The [context-mode implementation and comparison](../docs/benchmarks/v3-context-modes.md)
adds universal-network, named-pathway and organism-restricted context to the
shared workflow, CLI and Nextflow. Correlated pathway alternatives remain one
anchor; indirect focal alternatives are excluded. Each organism peer uses its
own restricted graph, including intermediate-node restrictions. Missing input
fails; known empty context remains untestable. Models bind coverage to mode and
abstain on unseen modes. Numerical contract v3 and default universal behavior
are preserved.

The gates pass 1,245 JVM cases (two optional skips), 610 benchmark cases (three
optional skips, ten executed live Nextflow cases), 41 trainer cases and 13
model-input-support cases. Initial implementation failures and a separate
workbook-fixture timestamp defect remain preserved. The first real input
preparation included an empty-stoichiometry reaction that the loader excludes;
the production batch rejected it. Corrected inputs match all 34,703 production
graph IDs.

All 18 pathway searches now verify, including ten completed archaeal retries:
49,463 proteins, 175,272 reaction rows and 19,424 pathway rows. The complete
acquisition does not remove the previously confirmed reference overlap.
Prepared context mappings audit 145 unknown graph IDs and 4,732 groups without
usable mappings. Organism sets describe observed hypotheses, not flux feasibility.

All 72 genome/arm exports verify. Each arm preserves 484,202 candidate/source
identities, non-cohort features and functional TSV bytes. The default control
also reproduces every prior numerical feature. Six separately fitted models
preserve all 4,262 supervision records and splits. Their JVM/Python support and
probabilities agree on 25,572 combinations, with maximum difference 6.11e−16.
Mode-specific supported test coverage is 462/608, 463/608 and 461/608; the common
intersection has 460 rows. All paired genome-level Brier difference intervals
include zero, so this establishes no reliable context benefit. Null models
remain untrained. These are reference-support comparisons on an already examined
cohort, not independent enzyme correctness or biological validation.

Evidence is retained under `benchmark/v3/results/context-modes-v1/`.
Full reference/family exclusions, independent locus/role/null truth, biological
context and organism-feasibility evaluation, complete gap-route replay for the
new archaeal inputs, and the other original requirements remain open. No whole
audit item is accepted.

## Explicit absence comparisons and complete gap replay (2026-10-27)

The [absence comparison](../docs/benchmarks/v3-absence-comparison.md) now runs through
the production metabolic-experiment stage. It compares missing annotation,
unobserved sequence activity, focal-reaction loss and bounded external supply.
Candidate interventions are assignment-specific; they are not whole-gene knockout
predictions. Retained measured EC evidence and validated reaction mapping are
required before testing a candidate. Missing candidates/supply stay unavailable.
Explicit transport, alternative ports, withdrawal, maintenance, incomplete
assemblies, solver errors and whole-condition budgets are tested. Pairwise growth
patterns preserve ambiguity and cannot select an explanation or promote a gene.

Nine actual CLI calls preserve functional TSV and candidate feature bytes. All
147 independent COBRApy/GLPK phenotype comparisons agree. The gates pass 1,251
JVM cases (two optional skips), 613 benchmark cases (three optional skips, ten
executed live Nextflow cases) and 89 metabolic Python cases. Initial test/API
compatibility failures and final passing evidence are preserved in
`benchmark/v3/results/absence-comparison-v1/`.

Separately, the complete 18-genome pathway replay passes 72 production CLI calls:
175,272 reaction rows, 19,424 pathway rows, 56,613 retained raw candidates, 497
eligible reaction groups and 521 gap records (464 with GO). Automatic and explicit
gap routes match across all 484,202 homology candidates, 7,448 RLC rows and 373
suggestions, preserving functional predictions. Evidence is archived under
`benchmark/v3/results/cohort-pathway-replay-v2/`. This uses the prior context-mode
engine and does not evaluate the new absence scenarios on those genomes.

The new absence mechanism uses explicit single-reaction scenarios and synthetic
models; its fragmented variant changes metadata/candidate availability, not real
nucleotide sequences. Real auxotroph and fragmented-assembly evaluation,
independent gene-attribution truth, automatic cohort-gap scenario construction,
community-derived supply and the other original gates remain open. Previously
confirmed pathway-reference overlap remains unresolved. No whole item is accepted.

## Measured nutrient-environment inputs (2026-10-27)

The [new raw-data audit](../docs/benchmarks/v3-nutrient-environments.md) acquires
version 3 of the 2026 nutrient-environment preprint and thirteen files from its
pinned author repository. It reconstructs 16,608 wells into 2,464 assay summaries
across *E. coli* and *B. subtilis*. The 2,240 primary-condition cases include 480
unsupplemented monocultures, 480 supplemented monocultures, 1,200 cocultures and
80 wild-type controls. No-nitrogen controls remain explicit. The missing F+S
replicate and missing measurements are never converted to negative outcomes.

All author-export means reconstruct. The 616 supplemented-export SEM values
incorrectly repeat the mean; the notebook confirms their construction from the
mean columns. Every discrepancy is retained, source files remain unchanged, and
derived uncertainty uses raw replicates with separate pooled-well and
experiment-mean summaries. Simulation inputs contain only identities and assay
conditions; tests prove outcome and coverage changes cannot alter that input set.

Both supplied models map all twelve study genes. Model GPRs preserve the three
affected iML1515 serA reactions and the leuB isozyme bypass instead of forcing
single-reaction losses. Coculture inputs keep organisms separate. These mappings
are suitable for known-genotype phenotype checks, not independent function truth.

Thirteen focused tests and the complete 626-case benchmark gate pass, with three
optional skips and ten executed live Nextflow cases. Sources, models, all derived
versions, exact commands, initial acquisition failure and final tests are retained
in `benchmark/v3/results/nutrient-environments-v1/`. Production JVM code is unchanged.

Flux/media/transport assumptions and matched model runs on these observations
remain to be completed. No phenotype accuracy, independent gene attribution,
transporter knockout validation or whole-item completion is claimed.

## Matched nutrient and supplementation phenotypes (2026-10-27)

The [production benchmark](../docs/benchmarks/v3-nutrient-phenotypes.md) now runs
all 1,144 single-organism assays under six frozen medium/oxygen arms: 6,864
conditions and 13,200 production LPs. Planning and simulation cannot read the
observations. Canonical gene deletion preserves complete GPRs, including the
leuB isozyme bypass and all three affected serA reactions. Exact chemical
exchanges, unrepresented ingredients, maintenance, no-added-source controls,
WT controls, budgets and unknown solver outcomes remain explicit.

The run gives 1,889 growth predictions, 4,974 no-growth predictions and one
unknown. Under the printed medium, E. coli fails to grow in every primary
condition, including 37 measured growing WT assays. Unprinted inorganic supply
improves individual-assay agreement, but every arm in both species remains below
the 80% constant-positive supplementation-rescue comparator. No arm, method,
annotation or learned model is promoted on these results.

Twelve focused regressions and the full 638-test benchmark gate pass, with
three optional skips. The independent GLPK replay exposed solver-history
dependence in two finite objective values; fresh-model diagnosis agrees with
production, and the revised checker resets the solver basis and checks numerical
residuals. The separate HiGHS unknown remains unknown in the frozen predictions.
The final replay verifies all 13,200 GPR comparisons and 13,198 flux comparisons;
one production unknown and one finite discrepancy keep the strict oracle exit status at 1.
Original failures and diagnoses are retained alongside the final verification
in `benchmark/v3/results/nutrient-phenotypes-v1/`.

This validates known-genotype phenotype execution and records its empirical
limitations. It does not supply independent gene-function truth, discriminate
biological absence causes, validate coculture transport or recover a masked
enzyme assignment. Those requirements and whole-item acceptance remain open.

## Production reporting parity (2026-10-27)

The [reporting audit](../docs/benchmarks/v3-reporting-parity.md) reproduces and
repairs three defects: mixed scoring was unknown in the portal; valid complete
model-abstention reports were hidden as untrusted; nested stage records displayed
as `[object Object]`. Failed stages and hash-mismatched/scored abstention reports
remain rejected. Structured values are escaped and preserve unknowns and nulls.

Seven stored production-output sets pass packaged CLI rendering, actual FastAPI
summary/artifact endpoints and Chromium checks. Both models retain all 26,328
rows in each mixed run (7,630 unsupported) and all 3,469 rows in each gapsmith
abstention run. Three synthetic absence-mechanism outputs cover unknown metadata,
insufficient budget and a disabled baseline. The replay adapter was corrected
to retain the complete 2,661-protein input behind the 802 annotated proteins;
initial attempts and the compact-key assertion error remain documented.

The new gates pass 46 service and 73 visualization tests. JAR
`b410dadec00ead589f1f2fd0280ced8eea460755c202c41784f4de3df8a012d5`
differs from `a625288a…` only in `visualize/make_viz.py`; all other entries are
byte-identical. Evidence, source snapshots, screenshots and checksums are in
`benchmark/v3/results/reporting-parity-v1/`. This is reporting correctness on
stored inference, with batch provenance still unavailable. Broader reporting
coverage, biological validation and whole-item acceptance remain open.

## Automatic absence comparisons from run gaps (2026-10-27)

The [guided absence route](../docs/benchmarks/v3-guided-absence.md) now accepts
completed pathway-observation gaps and explicit gap records, retaining each raw
candidate and independently mapped reaction alternative. It rejects same-run
refiner topology and table-only automatic mappings, respects adapter roles,
preserves unavailable candidate/supply states, and shares solver, condition and
time budgets across child comparisons. Every child passes the existing absence
verifier. Failure preserves the verified prefix and stops subsequent work;
reruns clear owned artifacts without deleting unrelated child files.

Fifty focused tests pass. The full JVM suite reports 1,265 tests, zero failures
and six optional skips (including four live-HMMER checks without their optional
environment variable); all 89 Python mechanism tests pass. Six packaged CLI runs
include a baseline and five guided cases. All 100 executed phenotype comparisons
agree with independent GLPK; annotation and feature bytes remain identical to
baseline. Initial implementation/test failures and final receipts are archived
in `benchmark/v3/results/guided-absence-v1/`.

These are synthetic mechanism checks. Queue ordering is an unevaluated heuristic,
peer fractions do not establish target absence metadata, and supplied models are
not automatically independent. Biological absence discrimination, empirical
cohort-wide validation, community-derived supply and calibrated gene recovery
remain open. No whole audit item is accepted.

## Experiment candidate-role repair (2026-10-27)

The [experiment role audit](../docs/benchmarks/v3-experiment-role-bridge.md)
reproduces ignored raw roles in masked-assignment construction. The shared
resolver now preserves raw candidate roles, rejects malformed values, excludes
derived-role overrides and records role provenance for proposed hypotheses.
Subunits require explicit supported partner clauses, including catalytic/subunit
combinations. Explicit and guided absence paths now apply that same standalone
activity restriction; the absence format has no partner clause.

Thirteen regression cases include twelve failing-before cases; all 105 focused
cases pass after repair. The full JVM gate has 1,278 tests, zero failures and six
optional skips. Eighteen matched old/new CLI runs complete as expected and all
90 executed phenotype comparisons agree with independent GLPK. Five masked
cases now abstain, one absence request fails validation, and the valid default
and supported cases preserve their public problems and phenotype cells.
Successful pairs preserve annotation bytes. Initial harness metadata failure,
final results and source snapshots are retained under
`benchmark/v3/results/experiment-role-bridge-v1/`.

These fixtures establish implementation behavior, not biological role or partner
accuracy. Independent role-labelled training/evaluation and calibrated recovery
remain required; no whole item is accepted.

## Matched coculture execution checkpoint (2026-10-27)

The [new community evaluation](../docs/benchmarks/v3-nutrient-community.md)
freezes all 1,320 measured coculture identities, including 120 no-nitrogen
controls, across the same six medium/oxygen arms. Separate genotype/model blocks
preserve complete GPR effects. Every case/arm has matched permissive monocultures
and three community exchange policies under a five-call budget. Pool supplies,
removals, native maintenance and unknown transport support remain explicit.
The bulk endpoint is treated as a proxy, not proof of both strains growing or
measured metabolite exchange.

Seven focused tests and the 645-test benchmark gate pass, with 13 optional skips.
All 60 preliminary real-model LP comparisons agree with an independent GLPK
formulation. The immutable package passes checksums. Slurm array 10150 runs the
7,920 production plans and full independent replay in six bounded shards.
The final plan hash is eaa665f93ea9a2c9b4bbd943b28b441711222c8cc77d5c770ebea59c4a438b46.

Complete numerical verification and endpoint evaluation remain pending. No
whole-item acceptance, transporter validation or gene-attribution claim follows
from this checkpoint.

## Paired coculture analysis checkpoint (2026-10-27)

The [analysis specification](../docs/benchmarks/v3-nutrient-community-analysis.md)
is frozen separately from execution, before any full coculture accuracy result.
It reports every registered arm with common-case paired denominators, unknowns,
corrections and new errors. Whole-environment resampling preserves within-medium
pairs; shared-strain resampling and leave-one-strain-out checks expose panel
sensitivity. Six selected strains cannot support calibrated unseen-genotype
inference, so all ranges are explicitly descriptive.

Seven focused tests pass after repairing mutable aliasing in the returned freeze;
the complete benchmark gate passes 652 tests with 13 optional skips. The freeze
binds all 1,320 cases and 7,920 plans to the unchanged execution package. Source,
tests, initial failure, successful reruns and reference receipts are archived in
`benchmark/v3/results/nutrient-community-analysis-v1/`. Array 10150 remains in
progress. Full numerical/endpoint validation and whole-item acceptance are open.

## Installed eggNOG compatibility and provenance (2026-10-27)

The [eggNOG repair](../docs/benchmarks/v3-eggnog-observed.md) reproduces two
production defects: ignored thread limits and an obsolete command-line option
that makes version 3 fail. Typed configuration and version-specific commands
now pass six final real-tool CLI replays. All 67 version-2 claim identities and
scores are preserved; version 3 produces 26 claims instead of a failed status.
Both annotation routes retain identical raw provenance, and direct integration
matches annotation integration byte-for-byte for each version.

Fifteen focused contract regressions pass, including ten initially failing
cases. The full JVM gate passes 1,293 tests with six optional skips. Named-column
parsing, safe legacy fallback, tool/seed/statistic metadata and CLI CPU overrides
are verified. Full database-directory hashes include the GO ontology; upstream
sources, miniature data, logs, tests and final receipts are archived in
`benchmark/v3/results/eggnog-observed-v1/`. These selected reference queries are
not independent biological truth, and broader predictor/version eligibility and
the other original acceptance gates remain open.

## Predictor identity reconstruction (2026-10-27)

The [fresh DIAMOND replay](../docs/benchmarks/v3-predictor-contract-replay.md)
reproduces all 164,787 alignment rows and all 756,568 historical claims across
18 genomes and both homology-transfer modes. Enriched copies carry verified
tool/reference/parameter/adapter/score-transform identities. Every reconstructed
file matches its old hash; removing the added metadata restores the original
bytes. Seven focused tests and the 659-test benchmark gate pass (13 optional
skips). The original inputs and learned artifacts remain unchanged.

This supplies verified inputs for the outstanding version/distribution gate.
Metadata propagation, feature/table migration, Java/Python eligibility, model
refitting and current-route validation remain pending. It does not certify
calibration or independent biological accuracy, and no whole item is accepted.

## Predictor identity and observed-range gate (2026-10-27)

The [support migration](../docs/benchmarks/v3-predictor-support.md) completes the
preceding propagation/refit checkpoint. Exact source/predictor identities survive
extraction, training tables and reports. Schema-3 support binds those identities
to context/function/role/availability profiles, both classes in train/calibration,
and inclusive observed ranges for every sequence feature. Missing or changed
identities, legacy support manifests and out-of-range values abstain. A weaker
unidentified claim cannot hide behind a stronger identified one.

Four real exports each preserve 484,202 candidates, numeric vectors and annotation
bytes. Eight refits each preserve 4,262 supervision records/splits and exactly
unchanged coefficients/trees, normalization, calibration, thresholds and untrained
locus layers. All 34,096 JVM/Python comparisons agree (maximum probability error
6.11e-16). Forty old/new/baseline CLI runs cover 1,921 real EC candidates and all
declared identity/range fault cases, retaining every unsupported legacy row.

Full gates pass 1,307 JVM tests (six optional skips), 286 Python script tests
(sixteen optional skips) and 667 benchmark tests (thirteen optional skips).
All ten optional live Nextflow tests pass separately. Initial snapshot, verifier
and test-import failures are retained with their repairs. Current model/claim
defaults use the verified migration; exact executed sources are frozen before
those default changes and archived separately from current defaults.

This is a necessary eligibility gate, not proof of joint-distribution support,
calibration, taxonomic transfer or biological accuracy. Family-excluded and other
predictor contracts still need their own training support. Experimental role/locus
truth, null learning and the other original acceptance requirements remain open.
No whole audit item is accepted.

## Community shard audit and numerical diagnosis (2026-10-27)

The [community audit](../docs/benchmarks/v3-nutrient-community-audit.md) now verifies
package/source/model identities, exact shard and LP coverage, solver budgets,
organism/GPR identity, raw-result binding, scalar tolerances, growth thresholds
and terminal dispositions. It preserves missing verification, numerical conflicts
and prior interrupted prefixes. Sixteen focused regressions and all 683 benchmark
tests pass, with thirteen optional skips. A threshold regression demonstrates why
scalar tolerance alone cannot establish agreement of growth classifications.

The first terminal shard has 1,320 production plans and 6,600 independent checks:
6,599 scalar agreements, all 2,640 GPR checks agreeing, and one explicit production
solver unknown. Comparable growth classifications all agree. Its exit code 1
correctly records strict numerical disagreement. The second shard's production is
complete, but its independent verification stopped at the time limit (exit 143)
with 6,204 prefix rows and no complete receipt. Both directories are preserved;
only the independent verification is being repeated in job 10158. Prior-prefix
invariance is checked separately, and no prefix is reused as newly solved output.

Diagnostic jobs 10159 and 10160 reproduce the sole first-shard exception and
retain the exact production LP. Default/dual-simplex HiGHS return unknown;
interior-point HiGHS, disabled-presolve HiGHS and GLPK return zero growth with
valid residuals and bounds. The original unknown remains unchanged. No biological
outcome was read or used to tune solver settings. The complete 39,600-comparison
collection and registered endpoint analysis remain pending; no whole item is
accepted.

## Observed AMRFinder repair (2026-10-27)

The [AMRFinder report](../docs/benchmarks/v3-amrfinder-observed.md) documents
actual output corruption and ignored registration in the previous engine. The
repair uses official version-3/4 fixtures and a real 4.2.7 run against database
2026-08-07.1. All 16 initial regressions fail before the repair; 21 final focused
cases pass. Seven live CLI checks preserve all 14 reference calls, raw provenance,
thread/database arguments and byte-identical annotation/direct integration.
Missing executable, invalid database/input, and genuine no-hit output receive
distinct statuses. A long-banner failure also exposed and repaired truncation
that hid the diagnostic from the manifest. Unscored HMM observations remain raw
claims with no functional probability or influence on inference/cohort anchors.

The complete JVM gate passes 1,327 tests with no failures and six optional skips.
The immutable archive is `benchmark/v3/results/amrfinder-observed-v1/`; the engine
is `74d9e8fc8c170adcb8d222cc0fb2ba82199b877e63a51efffca40f8dac512405`.
Scored AMR calls still use the legacy calibration transform; this is adapter
verification, not biological resistance accuracy or learned-model qualification.
The full twelve-item acceptance remains open.

## Role-truth benchmark, negative-statement mining and peer selection (2026-10-28)

Supervised session (Fable/Opus supervising, pi-opencode implementing; log in
`tasks/v3-supervision-plan-2026-10-28.md`). Evidence added for items 4, 6, 7 and 11; nothing promoted.

- **Role-truth registry** (`benchmark/v3/role_truth_cases.jsonl`, `role_truth_negative_only.jsonl`, schema in
  `role_truth_cases.schema.md`): 11 complete-universe paralog/subunit loci (8 accepted after independent
  review of archived primary texts; 3 pending) and 3 negative-only loci. `prepare_role_truth_loci.py`
  validates the registry and builds locus groups with declared positive additions and unknown members;
  `evaluate_role_truth.py` scores any integration output (integrated TSV, training table, claims) on
  within-locus ranking with strict and lenient top-1, MRR, threshold calls and negative-only false-positive
  counts. 50 tests.
- **Negative evidence pipeline**: `mine_negative_function_statements.py` (Swiss-Prot CC negatives with
  ECO:0000269 gating + GAF NOT), `propose_negated_functions.py` (GO/ENZYME name matching with negation
  scope, abbreviation normalisation and a broad-synonym guard) and `draft_role_cases.py` (complete
  universes + experimental positives, ec2go-backed, routed into cases / null groups / negative-only /
  rejected). All Swiss-Prot prokaryotes: 1,324 CC statements, 227 GAF NOT rows; on the three
  development-examined genomes' legacy claims: 4 drafts, 3 merged after review.
- **Results so far** (`docs/benchmarks/v3-role-truth-benchmark.md`, archive
  `benchmark/v3/results/role-truth-v1/`): on the seven scorable cases the legacy additive integration,
  the current JAR 10526 with priors none / layout / operons, and a best-single-claim simple method all
  leave the three hard M. tuberculosis paralog loci (CoaA/CoaX, GuaB1/2/3, FolP1/2) tied or inverted
  (current arms strict 4/7, lenient 6/7; simple method strict 4/7, lenient 7/7; legacy strict 5/7 with
  one tie broken wrongly by the genomic-context bonus). The three drafted loci are decided by sequence
  evidence in every arm. **Open:** the learned-context arm (10406 `diamond_homology` models) on these
  genomes — inputs built today (`prepare_role_genome_arm.py`: fenced DIAMOND reference, contracted claims,
  21-genome families and metadata; gapsmith searches job 10630), run plans in preparation.
- **Item 6 (joint recurrence) design**: the 18 cohort genomes are 18 genera, so no run has tested
  recurrence from close relatives. `select_peer_genomes.py` selected 111 unlabelled complete RefSeq
  peers (≤6 close peers per target, one per species, same genus first; one near-duplicate of the same
  species; the targets' own GenBank/RefSeq twins excluded) — `benchmark/v3/results/peer-selection-v1/`.
  Acquisition, claims and the no/distant/close/near-duplicate peer arms are the next steps.

## Masked assignment recovery benchmark (2026-10-30)

The [WP5 report](../docs/benchmarks/v3-wp5-masked-recovery.md) documents the
first complete run of the masked condition-dependent recovery benchmark
(design `tasks/v3-wp5-masked-recovery-design-2026-10-29.md`). Keio auxotrophs
form the calibration split; nutrient auxotrophs (*E. coli*, *B. subtilis*) and
sulfonate transport controls form the test split. Of 70 problems, 41 were
constructed and 29 had no admissible experiment. The masking audit passed with
0 gating hits (shared identifiers adjudicated under the design §14 addendum) and
the Qwen transcript audit passed. Deterministic arms ran on Shaheen III, the
Qwen arm on unimatrix01. The independent COBRA/GLPK replay agrees on every cell;
86 deterministic-arm endpoints differ from production at a relative 1.3e-6
against the frozen 1e-6 tolerance, without changing any cell outcome, and the
tolerance was not relaxed.

Six of the 82 Qwen runs failed on endpoint transport (HTTP errors with 8
concurrent workers, the most likely cause) and were rerun alone; the 29 runs that failed by re-selecting
a visited condition were kept as model failures. Calibration and evaluation were
then repeated (round 2, reported; round 1 retained), after the round-1 test
results had been seen; every arm's policy decision is unchanged. The policy is
frozen on calibration before test labels are joined (round-2 policy SHA-256
`e683670a…`). Only sequence-only evidence obtained a threshold. Every
experiment-design arm abstains on test by rule and recovers nothing at fixed
precision; sequence-only recovers a minority of test cases with zero harm. No
arm made a harmful call. The test split is too small to separate arms, and the
Keio calibration panel was selected with the target GPR. This is a negative
result for items 8 and 12: experiments and the agent add no measurable recovery
under this protocol. Neither item is accepted.

## Cohort recurrence benchmark (2026-10-30)

The [WP4 report](../docs/benchmarks/v3-wp4-cohort-recurrence.md) documents the
first complete run of the close-relative recurrence benchmark for item 6
(design `tasks/v3-wp4-recurrence-design-2026-10-29.md`, decisions D1–D5). The
18 cohort genomes are 18 genera. WP4 adds the unlabelled close peers of each
target's NCBI family (105 RefSeq accessions) and compares R2 (cohort + peers,
`STRAIN_CLUSTER` holdout) with R0 (cohort only, `CLADE`) inside each context
relation (pathway-only, universal network, organism model). Target claims stay
byte-identical, and the frozen 10406 models are not refitted. Add-one,
orthogroup and pathway shuffles, duplicate strains, true removal and
fragmentation run as controls. Leakage is gated by a fenced gapsmith reference,
a receipt audit (passed for both domains) and a label-blind seal before scoring.

The first full run (v1) failed the R0-SC invariance control. The permutation
null was seeded with the holdout key, so identical peer pools drew different
nulls. The engine now uses a content-keyed seed (`content:v2`,
`CohortPermutationSeedSpec`, seven cases that fail on the old code; see the
[permutation note](../docs/benchmarks/v3-cohort-permutation.md)). It was rebuilt
as `ec-prefix-identity-v4` (unimatrix01 10699; full suite 1,480 tests, 0
failures, 6 skipped). All 420 WP4 runs were then re-planned and rerun on it
(Shaheen 15699717, runs from 15700359, analysis 15700443) with the unchanged
analyzer and analysis plan. In v2 every invariance control passes exactly.

Outcome. Narrowing toward the labelled function is **not testable** in any
relation: too few labelled multi-candidate assertions keep their function
available in both genome sets to meet the pre-registered power gate. No
assertion moved toward or away, and no complementary narrowing occurred.
Label-free narrowing is not above the shuffles for pathway-only and organism
model. For the universal network it exceeds every orthogroup-shuffle seed on a
handful of proteins; this is label-free, untested and not evidence of
correctness. Adding single congeners never lifts a labelled function above its
best competitor. The frozen models gain no recovery from R2 over R0; the
logistic models lose some recoveries (not significant). The gains over SEQONLY
only reflect SEQONLY abstention. Labelled removals do not reach the observed gaps
more often than random removals. Fragmentation keeps or lowers recovery. The
fenced reference shifts R0 inputs relative to 10406 (reported, not interpreted).
Results: `benchmark/v3/results/wp4-recurrence-v2/` (seal `7f9f9742…`); the
invalid v1 results are kept in `wp4-recurrence-v1/`.

This is a completed benchmark with a negative result for item 6. Close relatives
do not measurably concentrate context evidence on labelled functions, and they
do not improve the current models, under this configuration. Item 6 is not
accepted. Earlier cohort results were produced with the hold-out-keyed seed and
have not been rerun; whether their numbers change is unverified.
