# Context experiments, round 2 (designed 2026-11-06, evening)

Eight further ways to use genome context or system properties for protein function, selected from an outside review
(Codex, Astra model, read-only over this repository; answer kept at `~/tmp/gspa-v3-agy/ideas-astra/answer.md` on ws) after
the first round of seven (`v3-context-experiments-2026-11-06.md`). Four ideas from that review are deliberately not
run: stricter regulator modules (today's regulon result shows random membership does as well), evolutionary
replacement of enzyme families (expensive, low expected return), direct co-fitness priors (circular with the labels,
which come from the same screens) and model-uncertainty-aware simulation menus (an efficiency gain, not new biology).

## Shared protocol

Everything in the shared protocol of round 1 applies unchanged (frozen plan with hash before any result; species fence;
selection = the 7 Pseudomonas-group Price genomes, test = the other 15 Price genomes and the 18-genome cohort; paired
improved/harmed counts with exact sign tests; destroyed-signal controls that can actually fire; determinism check on 3
genomes; results folder with `SHA256SUMS` and `LARGE_FILES.tsv`; one report per experiment; proposed ledger row). Three
additions from today's lessons:

1. **Baseline is `development/v3.0.0` at fe008185**: gap prior fix, GO-image boost, operon support and the Stage 1
   conflict-ranking fix are all on by default. Every arm of a paired comparison, including the "off" arm, is produced by
   the same jar built from the experiment branch in the same campaign (`--no-operon-ec-prior`,
   `--no-gap-prior-ec-namespace-fix`, `--no-stage1-conflict-ranking-fix` must be passed explicitly where an off arm is
   needed). Provenance fields in result files are never edited; nothing is copied in from an older run as an arm.
2. **Opportunity count before implementation**: before any engine change, count the candidates the new evidence can
   reach, the labelled loci among them, the genomes, and whether the evidence differs between the real rivals on those
   loci. If fewer than 30 labelled loci are reachable on the test split, write that down and stop the experiment as
   "underpowered" (that is a result).
3. **Units**: report locus × claim-set observations and distinct loci separately; never add gains across experiments.

Compute: Shaheen (account k10018; outputs under `/scratch/project/k10018/gspa-v3/out/<name>/` on the `bandwidth`
pool; inputs from `/project`; wrappers in `benchmark/v3/shaheen/` with the SquashFS binds) and Orix GPUs for folding
(experiment 8 only). The 20,515-species family collection of round 1 (pyrodigal calls, MMseqs2 families, family
positions, pair scores) lives under `/scratch/project/k10018/gspa-v3/out/ctx-neighbourhoods-v1/` and
`benchmark/v3/results/ctx-neighbourhoods-v1/` on branch `agent/context-neighbourhoods`; experiments 11 and 13 reuse it.

## Experiment 8: structure evidence against a candidate's own rival activities (Orix + Shaheen; from idea 1)

**Principle.** Paralogues that catalyse different reactions share a fold. "Looks like the missing enzyme" is weak when
the candidate looks equally like its competing enzymes. The question is whether the candidate resembles the references
of the gap's reaction *more* than the references of the other reactions it is a candidate for.

**Compute.** Start from round 1 (`agent/context-structures`, 6,633 ESMFold models, FoldSeek TM-align, P2Rank pockets,
score s = TM × pocket similarity). For every (candidate protein, gap EC) pair add the rival set: every other EC the
protein has a Stage 0/1 claim for, plus the ECs of the gap's competing candidates. Fold the fenced Swiss-Prot references
of the rival ECs that are not yet folded (Orix, array jobs). New score: margin m = s(target EC) − max over rivals s(rival
EC), with "no rival reference available" recorded as unknown (not as a win). Second, a CPU route: ProstT5 3Di strings +
FoldSeek 3Di/TM-align without folding (the adapter exists in gspa-predictors; the ProstT5 cache from the acting agent
under `/mnt/data2/leechuck/gspa-v3-data/acting-agent-v1/`), scored the same way, so GSPA can produce the evidence itself.

**Plugs in.** `GapFillingPrior`, `--gap-structure-mode prior`, with the margin instead of the plain score behind a new
option (`--gap-structure-rival-margin`), bounded additive boost; the CPU route is a second scores file.

**Arms.** (a) current GSPA; (b) round-1 plain structure prior (reproduced with the new jar); (c) rival-aware margin prior;
(d) CPU 3Di route, plain; (e) CPU 3Di route, rival-aware. Cut chosen on the selection set from {0.5, 0.6, 0.7} for the
plain score and from {0.1, 0.2, 0.3} for the margin. Controls: same-superfamily wrong-substrate references as hard
decoys (references of the rival ECs used *as if* they were the target's), and the round-1 EC permutation.

**Test.** Row-5 masked cells, gapfix-regression real-gap cells, operon-regression unmasked cells; independent Swiss-Prot
strata reported separately from Fitness Browser. Expected: a few loci; the value is precision on the cases where the
plain score was harmed by acyl-CoA dehydrogenase-type rivals, and a GPU-free route.

## Experiment 9: demand-directed candidate retrieval for supported pathway holes (Shaheen; from idea 2)

**Principle.** Context can only re-rank what is in the candidate table. A pathway hole supported by independent
evidence (neighbouring steps present, module otherwise complete, or a stable differential fill) raises the value of a
deeper search for that one reaction.

**Compute.** For every supported hole (definition frozen in the plan: ≥ 2 anchored steps of the same module present with
posterior ≥ 0.5, or a stable gap fill in the draft model), run a bounded deep search for the hole's EC only: DIAMOND
`--ultra-sensitive` against the fenced reference restricted to that EC, an HMM/profile search (hmmsearch with Pfam
families mapped to the EC, or MMseqs2 profile from the fenced reference family) and, if the acting-agent ESM embedding
index is reusable, an embedding nearest-neighbour search. Admit hits below the ordinary exporter threshold as explicitly
sourced weak EC claims ("retrieval:<method>", with their e-values/identities) and rerun Stage 1 once. The candidate
table of the ordinary run stays fixed otherwise; the hole itself is never encoded as sequence confidence.

**Plugs in.** A new Stage 0 claim source consumed by the existing gap prior; flag `--gap-retrieval` off by default.

**Arms.** (a) current GSPA; (b) retrieval for supported holes; (c) the same depth of search for *every* reaction (no
context; same budget) — the control that separates "deeper search" from "context-directed search"; (d) retrieval for
random holes of the same number. Masking as in row 5 (true gene's claims attenuated, and completely removed), plus
unmasked harm.

**Test.** Row-5 masked recovery (report candidate coverage before ranking, rank of the true gene, calls); offgrowth2 tier
B/C genomes as an extra organism holdout; unmasked regression cells for harm. Expected: a few to ten masked
recoveries; the unmasked gain is uncertain and must be shown separately.

## Experiment 10: biochemically credible competition in operon support (Shaheen; from idea 3)

**Principle.** The exclusive rule lets any competing claim, however weak or implausible, veto a context boost, which is
why the operon prior never fires on the dense predictors. Two credible alternatives should compete; an unrelated weak
entry should not; isozymes and subunits of one complex should not compete at all.

**Compute.** Eligibility for a rival claim from independent evidence: InterPro/Pfam catalytic-domain family compatible
with the rival EC (EC→domain map built from the fenced Swiss-Prot reference, recorded with hash), catalytic versus
accessory role (round-1 role registry and domain classes), and the pair not being an isozyme/subunit pair (same EC on
two genes in one operon = isozymes or subunits, not rivals). Only eligible rivals may veto; unknown compatibility stays
conservative (veto allowed). Within the eligible set the existing exclusive rule applies unchanged.

**Plugs in.** `OperonEcSupport` competition stage, flag `--operon-ec-competition eligible` (new value), off by default.

**Arms.** (a) current GSPA (exclusive); (b) eligible competition; (c) eligibility by domain but no neighbourhood signal
(sequence filtering alone, to separate it from context); (d) the same number of vetoes removed at random. Full dense
CLEAN/GraphEC/DeepProZyme matrices as in the operon rounds, not only the sparse top-10 tables.

**Test.** Operon-regression cells (Price, contract, cohort), row-7 role negatives. Expected: one to eight loci if real
candidates survive eligibility; the danger is the broad-boost harm of the first operon round, so harm on every slice is
the first number reported.

## Experiment 11: conserved pathway position without local adjacency (Shaheen; from idea 4)

**Principle.** A family that recurs at a fixed position in a conserved cassette across many lineages keeps its role even
where rearrangement has separated it from its partners in the genome at hand. Round 1 required a neighbour in the
target genome's own window; this experiment does not.

**Compute.** From the 20,515-species family positions: recurring cassettes with ≥ 2 distinct anchored pathway steps
(families with consensus EC from the fenced reference) and a candidate family at a reproducible flanking or intervening
position in ≥ 10 genomes across ≥ 3 phyla. Associate that position with the unresolved step at full-EC resolution where the
cassette's own members allow it, else at EC3. In the target genome, map proteins to the candidate family and assert the
association even if the partners are far away or on another contig, provided the pathway is present in the target
(anchored steps called) and the family's paralogues in the target are distinguishable (subfamily by domain
architecture; abstain otherwise).

**Plugs in.** A separate Stage 1 context term (`--pathway-position-prior`), off by default; it neither needs nor
blocks local operon support.

**Arms.** (a) current GSPA; (b) pathway-position prior; (c) the same with cassette-degree-matched rewired positions; (d)
leave-clade-out reference (the target's phylum removed from the cassette collection). Primary stratum: loci not reached by
the 5 kb rule, chosen without truth; all other loci for harm.

**Test.** Operon-regression and row-5 cells. Expected: one to five loci.

## Experiment 12: enzyme complexes as assemblies of roles (Shaheen; from idea 5)

**Principle.** A heteromeric enzyme is realised by complementary subunits, some of which do not catalyse the reaction
alone. Treating every nearby gene as a rival catalyst assigns the catalytic enzyme number to the wrong subunit.

**Compute.** A curated catalogue (hash recorded) of bacterial complexes with required subunit families, optional members
and catalytic roles, built from Swiss-Prot subunit annotations and InterPro families (no service needing an account).
Match domain-compatible genes to subunit positions using local order and conserved partners (experiment 11's cassettes
where available). A missing subunit stays missing. Role-qualified candidates go through the suggestion/role layer; an
assembly-support prior enters Stage 1; "member of the complex" is projected to the enzyme number only for catalytic
roles.

**Arms.** (a) current GSPA; (b) assembly prior; (c) shuffled subunit catalogue (families permuted within size classes).
Mask one subunit's evidence at a time, keep the others' real scores; compare against other proteins of the same operon,
not random decoys.

**Test.** The role registry (GatY/GatZ, AddA/AddB, GuaB2/GuaB3 and the rest), extended score-blind with experimentally
annotated subunits from Swiss-Prot in the benchmark genomes; row-7 role negatives; catalytic false calls and assembly
membership scored separately (gene-for-EC unique-winner is unsuitable for co-required subunits). Expected: a handful of
correct role assignments, few enzyme-number changes; the value is fewer wrong catalytic calls.

## Experiment 13: gene fusion and fission as partner evidence (Shaheen; from idea 6)

**Principle.** Proteins encoded separately in one genome but fused in another are functional partners (Marcotte 1999).
Fusion establishes association, not identity of catalytic function.

**Compute.** Over the fenced 20,515-species proteomes, find proteins with non-overlapping regions matching two different
families (DIAMOND/MMseqs2 of family representatives against the proteomes; coverage ≥ 70 % of each component; promiscuous
domains and repeats excluded by a frozen list; count independent fusion events by genus, not sequences). For a candidate
family fused elsewhere to a confidently assigned pathway partner, add partner support to its existing reaction hypothesis;
for a fused target protein, allow different supported functions for different regions.

**Plugs in.** Stage 1 context term (`--fusion-prior`), off by default; feeds experiment 12's role representation.

**Arms.** (a) current GSPA; (b) fusion prior; (c) size- and frequency-matched artificial fusions; (d) domain-only
baseline (what InterProScan already says), so that a gain already supplied by domains is not counted as fusion context.

**Test.** Row-5 and unmasked regression cells on a pre-declared fusion-supported subset (chosen without truth), harm on
the rest. Expected: zero to four loci, possibly at high precision.

## Experiment 14: cofactor and maturation compatibility (Shaheen; from idea 7)

**Principle.** Alternative enzyme systems for one reaction need different cofactors, assembly factors or electron
partners. A candidate is more credible when the genome encodes what that particular system needs; the absence of the
machinery is interpretable only with good assembly completeness.

**Compute.** A small reviewed table of discriminating dependencies (hash recorded): hydrogenase maturation systems,
nitrogenase, molybdopterin/tungsten enzymes, cobalamin-dependent versus independent isoforms (e.g. MetH/MetE,
ribonucleotide reductase classes), PQQ-, F420-, heme-dependent variants. Dependencies are alternatives (biosynthesis,
uptake/salvage, maturation, partner). Support for the whole system is scored from an immutable pre-context evidence
snapshot, leaving the candidate itself out; positive support only in the first version.

**Plugs in.** Stage 1 compatibility prior (`--cofactor-prior`), off by default.

**Arms.** (a) current GSPA; (b) compatibility prior; (c) dependency map shuffled within prevalence classes; (d)
biosynthesis-only versus biosynthesis-or-import. Opportunity count first: how many labelled loci in the 40 genomes are
candidates of a dependency-discriminated system; stop if < 30.

**Test.** Swiss-Prot and Fitness Browser EC labels in the family strata the table covers; role/GO negatives where
applicable. Expected: zero to four loci.

## Experiment 15: riboswitches as chemically specific local context (Shaheen, small; from idea 9)

**Principle.** A ligand-binding RNA upstream of an operon names the metabolite the operon is about (TPP, FMN, SAM,
lysine, glycine, purine, cobalamin, glmS, Mg, Mn, ZTP, c-di-GMP…) without inferring a regulator's specificity.

**Compute.** Rfam covariance models of experimentally characterised riboswitch families (Infernal `cmscan`, Rfam
download on ws with version and hash recorded; no account needed) scanned over the 40 genomes' intergenic regions; hit
assigned to the downstream operon by orientation and distance. Ligand class → favoured enzyme families / transporter
candidates among that operon's genes (a frozen table in the plan), as a bounded Stage 1 boost (`--riboswitch-prior`)
and a process-level GO suggestion.

**Arms.** (a) current GSPA; (b) riboswitch prior; (c) ligand classes exchanged between hits; (d) upstream sequence
shuffled with composition preserved (hits must disappear). All riboswitch-adjacent loci selected before any outcome is
read. Opportunity count first (expected to be small; the experiment is cheap).

**Test.** Price/cohort EC labels and experimental GO process labels. Expected: zero to three enzyme-number loci; the GO
process effect may be real but hard to measure.

## Supervisors and branches

| Supervisor | Experiments | Branch (from fe008185 unless noted) | Main compute |
|---|---|---|---|
| S1 | 8 | agent/context-structures-2 (from agent/context-structures 6197a97e, rebased onto fe008185) | Orix GPUs + Shaheen |
| S2 | 9 | agent/context-retrieval | Shaheen |
| S3 | 10, 12 | agent/context-competition | Shaheen |
| S4 | 11, 13 | agent/context-neighbourhoods-2 (from agent/context-neighbourhoods d65d532c, rebased onto fe008185) | Shaheen |
| S5 | 14, 15 | agent/context-dependencies | ws (downloads) + Shaheen |

## What would make each one worth keeping

As in round 1: a reliable paired gain on the held-out split against the current default with no significant harm on any
slice, controls that fire and give nothing, determinism, runtime within 1.1×, and a report. A trade-off becomes a
documented switch; no measured gain is "not kept" with the cause written down.

## Outcomes (2026-11-06, night; filled in as supervisors report)

| Experiment | Decision | Held-out paired result against current GSPA | Controls | Branch |
|---|---|---|---|---|
| 14 cofactor and maturation compatibility | Not kept | Selection: boost 8 / 3 (urease next to UreDEFG), penalty 1 / 3. Test (3,359 pairs): penalty 0 / 2, boost 0 / 2, both 0 / 3; on 219 cofactor-dependent pairs 0 / 0 | Permuted systems harm 15 / 219 and 19 overall; zero-weight arm identical 123 / 123; determinism 6 / 6 | agent/context-dependencies 25167e5c |
| 15 riboswitch context | Not kept (underpowered) | 0 selection and 9 test labelled loci in riboswitch operons, gate 30; stopped before tuning | 266 hits in true upstream regions, 0 in 60,841 shuffled ones | agent/context-dependencies 25167e5c |
| 10 credible competition | Not kept | Fitness Browser test 5 / 16 (p = 0.013) vs current rule, but random veto removal gives 7 / 18, head-to-head 18 / 16; Price 3 / 0 and 1 / 0; cohort 0 / 0 | zero-weight identical 123 / 123; shuffled layouts 2 / 5; random anchors 11 / 1; determinism 3 / 3 | agent/context-competition 1b9867a7 |
| 12 complex assembly | Not kept | Fitness Browser test 8 / 6; role registry 22 / 25, all gains reproduced by the partner-masked control (0 / 25) | shuffled catalogue 11 / 1; zero-weight identical 123 / 123; determinism 3 / 3 | agent/context-competition 1b9867a7 |
| 9 demand-directed retrieval | Switch, strongest lead of round 2 (open items) | Held-out masked loci: removed 57 / 0 cells, 32 of 51 supported loci; natural 27 / 1 cells; growth-test hold-out 45 → 62 genes (17 / 0); unmasked regression 1 / 0 | random holes 0 / 0 (5 seeds); global threshold lowering harms 103 cells; determinism 3 / 3 | agent/context-retrieval f4faee96 |
| 11 pathway position | Switch; gain is mostly family-consensus homology gated by pathway presence | Fitness Browser test 49 / 1 (all non-local); family-excluded 26 / 0; DIAMOND 23 / 1; cohort 8 / 2; masked 0 / 0 | rewired 5 / 2; leave-phylum-out 28 / 1; determinism 6 / 6; 55 of 57 improved cells carry the family's own Swiss-Prot consensus EC | agent/context-neighbourhoods-2 21492743 |
| 13 fusions | Not kept | Fitness Browser test 4 / 2; family-excluded 0 / 0; cohort 0 / 0 | rewired 1 / 1; leave-phylum-out 2 / 2; 955 of 1,069 reachable proteins are fused themselves; 4.89× time | agent/context-neighbourhoods-2 21492743 |
| 8 rival-aware structures | Not kept | held-out test 6 / 1 plain prior, masked loci 7 / 0; margin gate 0 / 0 | decoy rival scored as target gives the same 6 / 2 and 8 / 0; permuted references 0 / 0; structure sees superfamily, not substrate | agent/context-structures-2 a076059f |

Verification of the hand-back for 14 and 15 (2026-11-06 23:30): frozen-plan hashes match the files, SHA256SUMS verify, all
1,235 cell receipts on Shaheen carry the same jar (1f9217e5…), the parameter choice file is dated 22:44:58 and the test
jobs were submitted at 22:48:43 (the choice job itself failed on a table-writing bug after writing the choice; fixed and
re-rendered at 22:49:26 from the same file), Spock tests 3 + 2 + 39 pass, Python tests 5 pass.

Verification of the hand-back for 10 and 12 (2026-11-07 01:50): plan hashes match (full-file hashes, no deviations), SHA256SUMS verify, all 1,407 + 916 cell receipts on Shaheen carry one jar (ef150088…), the off arm passes `--no-operon-ec-prior` in the task code, the selection rule reads selection genomes only and gave the same setting before and after the one campaign rerun; Spock 3 + 4 tests and 8 Python tests pass. The supervisor's report misquoted the domain-only locus counts (21 / 32, not 21 / 29); the benchmark document has the right numbers.

Verification of the hand-back for 9 (2026-11-07 03:45): plan hash matches, SHA256SUMS verify, all 11,850 cell receipts on Shaheen carry one jar (717f0f51…), Spock 2 + 38 tests and the Python tests pass. Independent leakage check (files in ~/tmp/gspa-v3-agy/ctx2-retrieval/leakage-check): the 60 held-out true genes searched against full Swiss-Prot; none has a sequence from another genus at ≥ 95 % identity, and the retrieval scores imply identities that match the best other-genus hit, so the genus fence was applied. Open items: the fenced reference FASTA (bb0bcbd3…) was deleted from the worktree at the end of the run and is not on Shaheen although LARGE_FILES.tsv says so; the fence builder for the Swiss-Prot part is not committed; the implemented raw score (clip((bits − 20)/110) × (0.65 + 0.35 × identity × coverage)) differs from the plan's formula and is not recorded as a deviation.

Verification of the hand-back for 11 and 13 (2026-11-07 05:30): plan hashes match the frozen plans (the report quotes a wrong hash for 11), SHA256SUMS verify, all 1,913 cell receipts on Shaheen carry one jar (aaca839e…), the selection genomes finished at 03:10 and the choice files were written at 03:15 before the first held-out cell at 03:32, Spock 665 tests and the 5 Python tests pass. Mechanism check for 11 (files in ~/tmp/gspa-v3-agy/ctx2-positions/mechanism-check): the 60 changed held-out cells were joined to their AllTheBacteria family and the family's fenced Swiss-Prot consensus EC; 55 of the 57 improved cells have a consensus EC equal to the label and are matched by the code's direct anchor path, 2 by the missing-step inference the plan describes. The report does not mention this split and recommends default-on; the ledger keeps it as a switch pending the two mechanism controls.

Incident (2026-11-06 23:08:29): the competition supervisor's resubmission script for experiments 10 and 12 ran `scancel -u $USER` on Shaheen and cancelled all 181 jobs of the shared account, among them 21 of Robert's own jobs from another project (19 `mobhyp_megahit*` array tasks, 2 `eq-arch-map` tasks; all resubmitted and running again by the morning), 529 structures wave-1 jobs, the positions discovery job and the ten stalled `lexi` determinism jobs. The agent noticed within five minutes, recorded the rule, and did not repeat it; every GSPA job was resubmitted by its supervisor. The rule (explicit job ids or exact `--name` only) is now in SUPERVISOR-COMMON.md.

Verification of the hand-backs for 8 and the acting-agent rerun (2026-11-07 11:30): plan hashes match (9a46dae4…, 310e1adf…), SHA256SUMS verify, one jar in 2,051 structure receipts (e886c782…), Spock 1,710 tests pass on the structures branch; the acting-agent harness tests give the same 9 environment failures on the branch and on the development copy. Round 2 is complete: 9 and 11 are switches (11 relabelled as a family-consensus vote gated by pathway presence), 8, 10, 12, 13, 14 and 15 are not kept.
