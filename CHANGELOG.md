# Changelog

All notable changes to GSPA are documented here. Format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); this project
uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Per-version benchmark numbers, ablation tables, and the F-max protocol
notes live in `benchmark/RESULTS.md`. This file summarises the
user-visible deltas; for measured impact, follow the cross-references.

## 3.1.0-dev (unreleased)

- Context-weighted gap prior (`--gap-prior-context-mode`), off by default; `none` is byte-identical to 3.0.1.
- Gap-prior repair, **on by default** (2026-11-05): the gap-filling prior compares EC ids of gap records (bare) and integrated candidates (`EC:` prefixed) in one namespace; without it the targeted rescue never reaches an EC candidate (found 2026-11-02 on the masked-locus benchmark). When the rescue boosts an EC row it also boosts that protein's existing GO rows mapped from the EC by ec2go (same rescue rule, maximum not sum), so GO users keep the calls. Off switch: `--no-gap-prior-ec-namespace-fix` or workflow key `gapPriorEcNamespaceFix: false`, byte-identical to 3.0.x. Evidence: [regression](docs/benchmarks/v3-gapfix-regression.md), [speed](docs/benchmarks/v3-gapfix-speed.md), [GO image](docs/benchmarks/v3-gapfix-go-boost.md).
- Integration loop: priors are dispatched statically (`PriorEngine`, `IterativeRefiner`); dense predictor matrices integrate about 3 times faster with byte-identical output.
- Operon EC support **on by default** (2026-11-05): the EC branch of the genomic-context prior (`--operon-ec-prior`) boosts existing EC candidates on a gene when a neighbouring gene (`--operon-ec-window bp`, `--operon-ec-window-bp 5000` from `--genome-layout`) has a stage-1 EC call ($\ge 0.5$) in the same KEGG module (`--operon-ec-weight 1.5`), only where no anchored competing EC on the gene or competing gene for the EC is present (`--operon-ec-competition exclusive`, `--operon-ec-competition-margin Infinity`), with optional metabolic-gap filtering (`--operon-ec-gap-only`), seeded random-neighbourhood control (`--operon-ec-anchor-control random`), and `<out>.operon-ec-prior.json` audit output when a layout is supplied. On dense unfiltered predictor matrices (CLEAN, GraphEC, DeepProZyme) the unlimited margin blocks every candidate, so those matrices see no effect. Off switch: `--no-operon-ec-prior` or workflow key `operonEcPrior: false`, byte-identical to the previous behaviour. Evidence: [regression](docs/benchmarks/v3-operon-regression.md), [round 2](docs/benchmarks/v3-operon-ec-prior-v2.md), [round 3](docs/benchmarks/v3-operon-ec-prior-v3.md).
- Stage 0/1 within-protein EC conflict-ranking fix, **on by default** (2026-11-06): `--stage1-conflict-ranking-fix` (or workflow key `stage1ConflictRankingFix: true`, default `true`) resolves within-protein rank inversions among competing multi-predictor EC candidates caused by `STRUCTURE_DEEPLEARNING` (`0.75`) outweighing `SEQUENCE_DEEPLEARNING` (`0.65`) and by cross-group Noisy-OR between `ml_protein_seq` and `structure` (`graphec`/`topec`) beating 4 agreeing sequence predictors collapsed via `max`. On proteins with $\ge 2$ competing EC candidates and multi-predictor or mixed sequence/structure deep-learning evidence, candidates within each call tier ($L^{(0)} \ge 0$ and $L^{(0)} < 0$) are ordered by a unified deep-learning conflict ranker (`SEQUENCE_DEEPLEARNING`/`PROTEIN_LM_EMBEDDING` weight `0.65`, `STRUCTURE_DEEPLEARNING` weight `--stage1-conflict-structure-weight 0.60`, distinct-source second-opinion bonus `--stage1-conflict-second-opinion-bonus 0.05`) and inverted lower-ranked rivals are monotone-capped below the higher-ranked candidate without changing call status ($p \ge 0.5$) or single-predictor runs. Off switch: `--no-stage1-conflict-ranking-fix` or workflow key `stage1ConflictRankingFix: false`, byte-identical to the previous behaviour. Evidence: [stage1-conflict-ranking](docs/benchmarks/v3-stage1-conflict-ranking.md).

## Unreleased audit repairs

- Supplied Prodigal/Pyrodigal GFF3 and protein FASTA now use native header identity
  and coordinates to preserve genomic placement and neighborhood membership.
  Ambiguous or conflicting placements retain the sequence without genomic context;
  duplicate protein IDs are rejected. This repairs lost evidence, not a demonstrated
  increase in enzyme-prediction accuracy. See the
  [supplied gene-model audit](docs/benchmarks/v3-supplied-gene-models.md).

## [3.0.0] - 2026-10-26

**Follow-up audit (2026-10-27): acceptance reopened.** The entry below preserves
historical release claims; it is not current validation evidence. The initial
Stage 3 comparison leaked answers, historical reaction-context ablations supplied
no gaps, the claimed null layer was not trained, and the README's claimed Price
EC gains contradicted the linked results. Current predictor eligibility checks,
refitted models and benchmark repairs are tracked in
[the acceptance record](tasks/v3-acceptance.md). All twelve requirements remain
open, including independent biological validation. Historical gains below must
not be used as evidence that those requirements are complete.

### Added
- **Production context workflow and learned integration (`gspa.context-features/2`):**
  - Shared workflow stages `cohort_context`, `metabolic_experiments`, `community_metabolism`, `learned_integration`,
    and `feature_export` (ledger schema 2: `scoring_mode`, stage-0 vs legacy-prior baseline definitions).
  - **Learned stage** (`--learned-model`, `--learned-stage`): runs last over the original raw claims, replaces the
    heuristic scores with calibrated revisable probabilities and explicit per-protein null-assignment (`<null>`)
    posteriors, refuses missing, mechanism-test, and contract-mismatched artifacts (the run fails with a ledger), and
    never reintroduces GO terms forbidden by taxon constraints. `<out>.learned.json` carries model hash and per-
    candidate scores.
  - **Production trained models** (`benchmark/v3/results/training-cohort/learned_models/model_logistic.json` and
    `model_gbdt.json`): fitted on out-of-fold family-disjoint splits of the 18-genome `swissprot_label_rich_v1` cohort
    (`4,262` candidate rows across `12` train, `3` calibration, and `3` held-out test genomes;
    `family_disjoint_verified = true`). On held-out test families (`n = 608`), `learned_logistic` (`AUROC = 0.7934`,
    `Brier = 0.0997`, `ECE = 0.0577`) improves GO $F_{\max}$ under homology claims from `0.2881` (`stage0`) to `0.3221`
    (`+0.0340`, precision `0.2733 -> 0.3529`) and under family-excluded claims from `0.1841` to `0.1921`, while
    `learned_gbdt` (`AUROC = 0.7533`) improves family-excluded EC top-1 from `0.1081` to `0.1351`
    (`docs/benchmarks/v3-training-cohort.md`).
  - **Feature export** (`--feature-export-dir`): production rows from the same extractor (`114` features in
    `gspa.context-features/2`, including weighted `cohort.w.*` columns and `fba.optional_fraction`), with or without a
    model, without label leakage.
  - **Two-pass cohort** (`--cohort`, `--cohort-manifest`, `--cohort-metadata`, ...): stage-0 raw baseline of every
    genome, one joint `CohortRecurrenceEngine` pass with phylogenetic clade weighting, assembly-completeness weighting,
    singleton conservation, and matched-window backgrounds, exporting held-out features per genome. Validated under
    shuffled neighborhoods (`-0.0111` GO $F_{\max}$), $50\%$ fragmented assemblies (`-0.0177` GO $F_{\max}`,
    `-0.0541` EC top-1), and $5\times$ strain duplication (`+0.0000` GO $F_{\max}$ and EC top-1,
    `max_abs_probability_diff = 0.0017`).
  - **Metabolic experiments and community** (`--experiment-*`, `--community-*`, `scripts/metabolic_experiments.py`,
    `scripts/community_metabolism.py`): bounded, fresh-output, hash-checked execution of SBML/FBA experiment planning
    (`fixed`, `random`, `evidence`, `qwen`) and coupled multi-organism community FBA (`Wintermute 2010` 1,035-pair
    benchmark in `docs/benchmarks/v3-community-development.md`; 61-case 3-protocol auxotroph benchmark in
    `docs/benchmarks/v3-metabolic-development.md`; equal-budget condition-planner evaluation in
    `docs/benchmarks/v3-planner-evaluation.md`).
  - **Stage 3 anomaly resolution evaluation** (`benchmark/v3/evaluate_stage3_agent.py`): held-out benchmark comparing
    `qwen3.8-27b` (`http://unimatrix01.kaust.edu.sa:8000/v1`, guarded and unguarded) against equally informed simple
    rankings and learned classifiers (`docs/benchmarks/v3-stage3-agent-evaluation.md`).
  - **Price-148 full-proteome context, cohort, learned-model, and locus-decoy benchmark**
    (`benchmark/v3/run_price_context_ablation.py`, `benchmark/v3/evaluate_price_locus_decoys.py`): 42 production runs
    across 7 predictor variants and 6 inference arms over 115,542 proteins (`docs/benchmarks/v3-price-development.md`).
  - **Auditable change ledger and browser reconciliation** (`scripts/visualize_results.py`, `service/`): stage-wise
    change classification using GO ancestry and EC hierarchy, learned role/null-hypothesis (`<null>`) panels, and
    reconciled browser/export statistics.
  - Nextflow: staged `--learned_model`, `--external_context`, `--feature_export`.
- `gspa annotate --integrate` / `--integration-config`, `gspa integrate --workflow-config`, the stage ledger
  `<genome>_integrated.tsv.stages.json`, and stage-level assumptions (FBA medium and Gram template) in the ledger.
- `gspa annotate --claims-out` writes the predictors' claims losslessly (typed JSONL, before integration and
  before `--min-score` pruning); the web portal integrates that file instead of reconstructing claims from display
  rows. `gspa annotate --intragenome-cluster` configures pre-inference clustering.
- Ledger stage `reference_preparation`: validation and reference loading failures leave a readable ledger
  (requested stages `not_run`) and remove outputs of earlier runs; a failed batch-wide reference load is recorded
  for every genome. `gspa integrate --workflow-overlay` for the Nextflow route.

### Changed
- **One inference workflow for every route.** `gspa.integration.workflow.IntegrationWorkflow` (core) now holds
  the stage order, reference loading, stage-2 enforcement, exports and stage ledger that were private to
  `IntegrateCommand`. `gspa integrate` (single and batch), `AnnotationPipeline.integrate`, the web portal and the
  Nextflow `INTEGRATE` process run it from one typed `IntegrationWorkflowConfig` (`--workflow-config`,
  `integration.workflow`, `--integration_config`).
- **Predictor contracts and failure reporting (`gspa-predictors`, `benchmark/neural/`):** repaired eggNOG bitscore/e-value
  calibration, HMMER database dispatch, genomic predictor sidecar contracts, InterPro EC extraction, and operon GO
  aspect propagation with typed adapter statuses (`OK`, `SKIPPED`, `FAILED`, `PARTIAL`).
- **Ontology reasoner single-flight concurrency (`OntologyGraph`):** thread-safe single-flight `has_part` extraction,
  immutable cached sets, and source/revision-aware cache validation.
- Requested references that cannot be loaded (GO, pathways, modules, reaction graph, layout, essential
  functions, taxon checker), missing named files, unknown prior names and enforcement modes, and a metabolic model
  requested without EC predictions now fail instead of being skipped with a warning.
- Dark-matter `top-q`/`distributed` modes apply only dark-matter suggestions; reaction-context suggestions stay on
  the suggestion channel instead of being written as dark-matter annotations.

### Fixed
- `gspa integrate --intragenome-cluster <x>` and `--gapseq-target proteome|reps` were accepted and ignored; they
  now fail (claims-only integration has no sequences and does not run gapseq).
- Ledger `reason` fields were serialized as objects instead of text.
- `run_gspa_agent.py` increased `max_tokens` to `1024`, restricted the final turn to `propose_resolution` so long
  tool-call rationales are not truncated, and added `X-Session-Affinity` support for load-balanced vLLM endpoints.

## [2.2.2] - 2026-10-25

### Changed
- Coherence prior in module mode (`--module-defs`): applies only module-step rescues and the complex-singleton
  penalty; the has_part process rescues and complex-partner boosts, validated at 16-29 % precision, are no longer
  applied in this mode. Nine reference genomes: refinement adds 37 correct and 17 wrong annotations (2.1.0 prior:
  191 and 674); with 774 correct steps hidden it recovers 379 (off: 233) for 10 wrong additions elsewhere.

## [2.2.1] - 2026-10-25

### Changed
- **Pathway coherence and refinement (`--module-defs`)**, final version of the module-based method shipped as
  experimental in 2.2.0. Module definitions keep KEGG's step logic; a step is present, a partial complex,
  sub-threshold evidence, missing, unmappable (no GO mapping, including partial EC numbers) or excluded for the
  taxon. A module is scored only when its evidence activates it (enzyme specificity weighted, so shared enzymes
  activate nothing alone), when at least two steps covering half of it map to GO, and when KEGG finds it complete
  in at least five other organisms of the genome's domain (organism context from BRITE br08601; name hints for
  domain variants). Module-mode refinement lifts one candidate per open step of an activated module that is at
  least half complete, at most two steps per module, only when the candidate's evidence-adjusted odds are at
  least even; the coherence prior's has_part process rescues and complex-partner boosts use the same gate. With
  `--module-defs` the coherence prior runs in module mode by default (`coh_pathway_mode`).
- Validation (`benchmark/pathway_coherence/`): on nine reference genomes, against the 2.1.0 coherence prior,
  module mode removes 96 % of its wrong additions (674 to 29) and has the higher F-max in all nine; with 774
  correct module steps hidden in the borderline zone, module mode recovers 384 (refinement off: 233; 2.1.0 prior:
  488 with 688 wrong additions elsewhere) and adds 22 wrong annotations.

### Added
- `--module-exclude-organisms` (integrate, evaluate) for leave-one-out validation of reference organisms.
- Results page: modules not scored say why (sparse reference mapping, not expected in the organism, insufficient
  evidence).

## [2.2.0] - 2026-10-25

### Changed
- **Essentiality prior: targeted rescue (`EssentialityPrior`, theta `ess_rescue_mode`, default `targeted`)**.
  For every uncovered essential category the borderline candidates (Stage 0 likelihood in `[0.16, 0.50]`) are
  scored on the evidence that separates a missing essential gene from a spurious alignment: Stage 0 log-odds,
  corroboration across claims, whether the protein is otherwise unannotated, whether it already carries a
  confident annotation of the same aspect outside the category, and the fraction of its operon partners
  annotated to the essential domain. The top candidate is pinned to the posterior `ess_rescue_target`
  (default `0.60`) through the refiner's floor, so a rescued function is present at the decision threshold by
  construction. In v2.1.0 the rescue boost was capped by the refiner's genome-scale limit on prior lifts
  (log-odds 0.12) and damped, so rescued claims ended between 0.47 and 0.53; over the 458,223 AllTheBacteria
  genomes only 44 % of the essential rescues crossed 0.50 (`benchmark/macroevolution/results/t10_rescue_floor.tsv`).
  `ess_rescue_mode: legacy` reproduces the v2.1.0 behaviour exactly. Evaluation in `benchmark/essentiality_rescue/`:
  on the nine reference genomes both modes choose the same proteins and F-max is unchanged; on 214 AllTheBacteria
  genomes in the Stage D regime the share of rescues crossing 0.50 goes from 42.6 % to 99.8 % and mean essential
  completeness from 15.1 to 23.7 of 32 categories (Stage 0: 8.9).
- **Pathway coherence (`--module-defs`, experimental, opt-in)**: KEGG module definitions with step logic
  (`benchmark/pathway_coherence/data/kegg_module_defs.json`) give an evidence-gated module completeness
  (`gspa.ontology.ModuleAssessor`: per-step status present / partial complex / sub-threshold evidence / missing /
  unmappable / excluded for the taxon; a module counts only once its present steps are specific to it or cover a
  third of it), reported by `gspa evaluate` as `module_coherence` next to the historical `pathway_coherence`
  (now also `pathway_map_coverage`, a breadth measure), and a module-based refinement in the coherence prior
  (theta `coh_*`: only activated modules at least half complete, one scored candidate per open step, at most two
  steps per module, pinned to 0.60, never forced to completion). `gspa integrate --module-defs` writes
  `<out>.modules.json` (modules before and after refinement, changed annotations with evidence, open gaps with
  their best candidate) and the results page shows it. Without `--module-defs` nothing changes.

### Added
- `<out>.rescues.tsv` next to every `gspa integrate` output that made a rescue: prior, mode, category,
  protein, term, Stage 0 likelihood, score and target (`IntegrationState.rescueLog`).
- Theta keys `ess_rescue_mode`, `ess_rescue_target`, `ess_min_candidate`, `ess_max_rescue`, `ess_w_support`,
  `ess_w_free`, `ess_w_competing`, `ess_w_context` (see `docs/reference/theta.md`).
- `benchmark/macroevolution/`: macro-evolution of bacterial function from the AllTheBacteria Stage D
  annotation (458,223 genomes, 11,438 GTDB r220 species), Stage 0 versus full GSPA at posterior 0.50 and 0.30:
  annotation by phylum and by distance to the experimentally annotated organisms, Fitch parsimony on the
  bac120 tree, scaling exponents, within-species core and accessory functions, ancestral states, and the
  effect of the integrator's taxonomy coverage on forbidden terms.
- `benchmark/emptyquarter_mags/`: full-pipeline annotation of 16,333 Empty Quarter soil bins and 722 culture
  genomes, reported by dataset.

## [2.1.0] - 2026-10-14

### Added
- **Stage 2B Flux-Certified Stoichiometric Locus Refiner (`StoichiometricLocusRefiner`, `--enable-fba-refiner`)**:
  - Implemented `GprMechanismCompiler`, `SparseRoleAggregator` (Top-$M$ isozyme OR and geometric-mean subunit AND), positive-cost LP/MILP repair + two-step lexicographic parsimonious FBA (`pFBA`) in HiGHS (`scripts/stoichiometric_locus_refiner.py`), and `LocusResponsibilityUpdater` ($r_{j,u}(p) \propto w_{j,u}(p)$ with explicit unassigned/novel gene hypothesis $h_\varnothing$).
  - Audited across 108 bacterial metabolic reconstructions (`results/pillar2_invariant_audit_summary.tsv`), eliminating the `83.72%` uncertified zero-flux reaction padding of negative-cost MILP gap-filling (`METEOR v8`: `262.34 / 313.35` zero-flux additions/genome and `51.01` flux-carrying additions vs. `StoichiometricLocusRefiner`: `5.70` pFBA-active additions/genome and `0.00` zero-flux additions by construction, of which `2.29` are certified FVA-essential at $\le 1.01 C^*$ and `1.96` are certified knockout-essential at $\le 1.10 C^*$).
- **Multi-Channel Homology Masking (`Protocol H`), Out-of-Clade Generalization (`Protocol D`), and 8 Immutable Benchmark Suites (`benchmark/manifests/`)**:
  - Implemented `benchmark/manifests/apply_protocol_H.py` and `build_all_manifests.py` with SHA-256 verification (`MANIFEST_CHECKSUMS.sha256`) covering `Suite 1` (CAFA Temporal Holdouts + `Holdout-125`), `Suite 2` (25 Reference Proteomes under `Protocol H` at 100%, $\le 70\%$, $\le 50\%$, $\le 30\%$, Genus, Family + `Protocol D`), `Suites 3–5` (Role-Stratified LRO across `Strata A, B, C` and 5 formal Recoverability Ceilings $\mathcal{C}_{\text{struct}}, \mathcal{C}_{\text{task}}, \mathcal{C}_{\text{unique}}, \mathcal{C}_{\text{operon}}, \mathcal{C}_{\text{complex}}$), `Suite 6` (`Price-149` RB-TnSeq proteins across 8 enzyme predictors), and `Suites 7–8` (`BacDive` bacterial strains across `50,075` diagnostic enzyme pairs, `17,496` type-strain enzyme assays, and `2,332` carbon-source assays in `Track 1` and `Track 2`).
- **Non-Agentic Reranker Baselines (`Pillar 5`) & Empty Quarter Extremophile Vignette (`Pillar 6`)**:
  - Added 5-fold cross-validated Logistic Regression and GBDT tabular reranker baselines (`results/pillar4_ml_baselines.tsv`) and desert extremophile case study (`results/pillar6_empty_quarter_vignette.tsv`).

## [2.0.0] - 2026-10-12

### Added
- **Unified Four-Stage Neuro-Symbolic Architecture (`GSPA v2.0.0`)**:
  - **Stage 1 — Iterative Bayesian Evidence Integration (`IterativeRefiner`)**: Jointly refines calibrated per-protein posteriors across all six genome-scale priors (`essentiality`, `coherence`, `consistency`, `anatomical`, `gap_filling`, `genomic_context`).
  - **Stage 2A — Deterministic Symbolic Constraint & Coherence Enforcement (`ConsistencyEnforcer`, `--enforce-stage2`)**: Guarantees $100\%$ taxonomic and anatomical consistency via semantic ancestor relaxation (`--enforce-consistency-mode relax`) and prunes isolated singleton subunit false positives of obligate heteromeric complexes (`--prune-singleton-complexes`).
  - **Stage 3 — Optional Neuro-Symbolic Agentic Annotation Completion (`gspa-agent`, `--enable-agent` / `./gspa agent`)**: Extracts post-Stage-2 genome-scale anomalies (`PATHWAY_GAP`, `INCOMPLETE_COMPLEX`, `BORDERLINE_ESSENTIAL`, `BORDERLINE_CONFLICT`) via `AnomalyExtractor` and resolves them using local/cluster open-weight language models (`Qwen/Qwen3.8-27B-FP8` or fast 1-step SLM mode) equipped with five read-only genomic tools and gated by a deterministic `SymbolicGuardrail` (`0.0%` ontology violations).
- **Cross-Ontology Anatomical & Developmental Constraints (`AnatomicalConstraints`, `AnatomicalPrior`)**:
  - Programmatically extracted and bundled **2,715** verified GO–Uberon/Plant Ontology (`PO`)/Cell Ontology (`CL`) logical definitions (`go-anatomical-constraints.tsv`), **8,331** anatomical taxon constraints (`uberon-po-taxon-constraints.tsv`), **7,722** anatomical `is_a`/`part_of` hierarchy edges (`uberon-po-hierarchy.tsv`), and **1,818** NCBI taxonomy hierarchy edges (`ncbi-taxon-hierarchy.tsv`).
  - Active-structure developmental boost (`+0.65` log-odds) rescues borderline true developmental/morphogenetic GO terms when structural markers of the target organ/tissue are supported in the genome (`81.2%` recovery, `502/618`, across held-out eukaryotic developmental annotations; `results/pillar3_eukaryote_anatomy.tsv`).
- **Obligate Heteromeric Protein Complex Completion (`CoherencePrior`, `complex_terms.tsv`)**:
  - Bundled `complex_terms.tsv` (1,923 GO protein complex terms classified into homomeric `h`, obligate heteromeric `n`, and ambiguous `a`, plus 27 complexes with explicit required catalytic/structural subunit mappings).
  - Boosts borderline missing subunits when strong partner subunits are present (`+0.85` log-odds for 1 strong partner, `+0.5525` for $\ge 2$ strong partners, with `+0.95` co-operonic partner boost in `GenomicContextPrior`) and attenuates isolated singleton subunit false positives (`-0.75` log-odds), raising weighted mean Leave-Subunit-Out (LSO) $F_1$@0.50 from `0.0000` to `0.6680` in Stage 1 Coherence + Operon Context (`92.57%` Recall@0.50, `93.71%` Hit@1) and `0.6737` with Stage 3 Agent (`93.14%` Recall@0.50, `94.29%` Hit@1 across 175 held-out subunits in 6 prokaryotes; `results/pillar3_complex_lso.tsv`).
- **Stand-Alone Packaging & Documentation (`./gspa`, `gspa-2.1.0.jar`, `docs/CLI_REFERENCE.md`)**:
  - Self-contained executable fat JAR (`gspa-2.1.0.jar`) bundling all ontology constraint tables, essentiality presets, HTML5 visualization templates, and the Stage 3 `run_gspa_agent.py` sidecar.
  - Stand-alone root launcher script (`./gspa`) and comprehensive CLI documentation (`docs/CLI_REFERENCE.md`).
- **Empirical Benchmark Suite (`benchmark/unified/`, `results/`, `paper/`)**:
  - Complete reproducible benchmark suite and empirical results across 21 reference genomes, 13 PGAP/DeepFRI genomes, 97 uncultured MAGs (16 phyla), LRO metabolic gap-filling reactions, 175 LSO complex subunits, 6 multicellular/unicellular eukaryotes, and 120 Stage 3 agent anomalies.

### Added (v1.5.x — v2.0.0 Pre-Release Development)
- **DeepGO-PlusPlus-Light webservice + bridge optimization** (`deepgo-plusplus/service/`,
  `pipeline/apply_net_bridge.py`, model `deepgo_plusplus_light_fast.json`). The
  homology-bridged `net` is made request-fast by precomputing each train node's
  STRING-neighbour vote once (`build_net_component.py` over the train nodes →
  `train_net_index.tsv`); at inference the bridge is a DIAMOND search + index lookup
  (**8 s vs ~13 min**, recovering ~99 % of the slow bridge's f_w: 0.517 vs 0.521 on
  the set-B hold-out). A FastAPI service (`POST /predict` FASTA → JSON GO terms,
  ~5 s/protein, CPU-only) + Dockerfile serve the fast `diam+net_union` model by
  default with an opt-in `?interpro=true` (3-component, needs InterProScan). One
  DIAMOND search powers both `diam` (BLAST-KNN) and the bridged `net`; novel
  proteins not in STRING are handled via the bridge. Verified end-to-end (image
  builds, `/health` + `/predict` serve real predictions). **Optional composable
  components**: `?cnn=true` adds the CPU 1D-CNN (orphan coverage — a signal for
  proteins with no homolog, where `diam`/`net` are blind; bundles CPU PyTorch,
  needs `cnn_model.pt`), `?interpro=true` adds InterProScan domains (not bundled).
  Four frozen models cover the combinations (`deepgo_plusplus_light_{fast,fast_cnn,cpu,full}.json`);
  each optional path 400s if its asset is absent.
- **DeepGO-PlusPlus full ablation + aggregator study** (`deepgo-plusplus/pipeline/ablation.py`;
  raw numbers `deepgo-plusplus/ablation_no_results.tsv`, deep dive in
  `RESULTS.md`). One reproducible pass (loads each component once, scores all
  configs in a single `cafaeval` call) reports per-component standalone,
  leave-one-out, and cumulative-build-up f_w plus a **logistic-regression vs
  gradient-boosted-trees** aggregator comparison. Findings: **`net` is the only
  large marginal contributor** (+0.049 LOO); the PLM/homology/domain channels are
  largely redundant for novel proteins and **`clean` *decreases* the score**;
  **leak-free XGBoost does not beat the linear stacker** (0.478 vs 0.483) and
  XGBoost + term-identity features **leaks** to a non-credible MF 0.963 — the
  bottleneck is signal diversity/generalisation, not aggregator capacity. This is
  why DG++ ships the linear, scores-only integrator.
- **DeepGO-PlusPlus-Light — no-GPU variant** (`eval_light.py` + `build_cnn_component.py`
  + `build_net_bridge.py` + `extract_sprot_fasta.py`; models
  `deepgo_plusplus_light_cpu.json`, `deepgo_plusplus_light.json`,
  `deepgo_plusplus_light_cnn.json`). Drops the GPU PLM heads (`mlp`/`prostt5`/
  `esm2_3b`) and uses only CPU components (DIAMOND, FoldSeek over AlphaFold-DB
  structures, InterProScan/-LR, STRING Net-KNN, optional BM25 `lit`) plus a CPU
  **1D-CNN over sequence** (`cnn`, DeepGOCNN-style, frequency-weighted BCE, trained
  on the 80,750 pre-t0 SwissProt proteins) meant to replace the PLM heads. Runs
  through the existing predictor unchanged (component list read from the JSON).
  Two CAFA6 findings (no-knowledge IA-weighted f_w; tables in `RESULTS.md`):
  **(1) the best no-GPU panel `diam+foldseek+interpro+net` (0.550) beats the full
  GPU model (0.532) on novel proteins** — the PLM heads are redundant with `net`;
  **(2) the 1D-CNN does not improve novel-protein f_w** (standalone 0.206; −0.012
  in panel) — a sequence model trained on pre-t0 data hits the same generalisation
  wall, so it ships as the separate coverage-first `_cnn` model (0.516, predicts for
  every protein incl. orphans) rather than in the default.
  **(3) `foldseek` is not unconditionally GPU-free** (it needs a query structure —
  a CPU AFDB lookup, but folding a novel sequence needs a GPU); the strictly-no-GPU
  panel drops it (`diam+interpro+net`, 0.544, −0.006). **(4) `net` only fires for
  STRING members**, so `build_net_bridge.py` adds a DIAMOND homology bridge (query →
  pre-t0 STRING-member homolog → neighbour labels) that takes the 356 no-STRING
  no-knowledge proteins from f_w 0 → 0.42 and lifts the structure-free panel to
  **0.564** — shipped as **`deepgo_plusplus_light_cpu.json`** (`diam,interpro,net_union`),
  the **recommended strictly-no-GPU model** (works for any sequence, incl. proteins
  not in STRING). Bridge is leak-safe (pre-t0 homolog DB; novel queries can't
  self-match). **Validated by a hold-out-from-STRING sweep** across all three
  knowledge classes (delete each in-STRING protein's STRING node, recover via the
  bridge; 0 % node-self contamination): the bridge recovers **~100 %** of the
  direct-STRING f_w for no-knowledge (0.5210 vs 0.5213) and limited (0.5217 vs
  0.5227) proteins and **~96 %** for partial (0.432 vs 0.449) — a near-perfect
  substitute for STRING membership, not just a fallback.
- **`deepgo-plusplus` module + reproducible retraining pipeline**
  (`deepgo-plusplus/`). The learned-stacker predictor is consolidated into a
  self-contained module — the predictor was renamed **`cafa-baseline` →
  `deepgo-plusplus`** (the old id stays a working alias everywhere: sidecar
  runner, CLI flags `--cafa-baseline*`, and the `RUNNERS` registry). The new
  folder is **re-runnable at every UniProt / STRING release**: a `Makefile`
  drives the full DAG (UniProt index → CAFA6 ground truth → Net-KNN/literature
  components → train + freeze the integrator → `cafaeval`), inputs are declared
  in `config.mk`, dependencies are pinned in `pyproject.toml` (uv), and input
  release provenance is recorded in `VERSIONS.md`. Apply via the same canonical
  runner (`pipeline/apply_integrator.py` reuses `run_deepgo_plusplus` — one
  copy of the integration math). Frozen models shipped under
  `deepgo-plusplus/models/` (`deepgo_plusplus_integrator{,_net,_lit_net}.json`).
  **Comprehensive regression tests** (`deepgo-plusplus/tests/`, pure-CPU/offline
  pytest): ground-truth knowledge-class + t0 logic, the UniProt index parser,
  Net-KNN (vote/min-conf/corrupt-file skip), the literature **name-only leak
  guard** + sharding, integrator schema/stability/leak-config guard, the frozen
  apply (DAG propagation, min-score, the stable-sigmoid extreme-`z` regression),
  an end-to-end signal-recovery chain, and a shipped-model schema check.

- **DeepGO-PlusPlus learned-stacker GO predictor** (`DeepGoPlusPlusPredictor`,
  sidecar id `deepgo-plusplus`). A CAFA6-competitive predictor built with no new
  model architecture: it replaces naive max-merge of GSPA's component predictors
  (DIAMOND/BLAST-KNN, FoldSeek-KNN, CLEAN, InterPro, an ESM2 MLP head and a
  structure-aware ProstT5 head) with a **frozen per-aspect logistic-regression
  stacker**. On a faithful CAFA6 reconstruction (GOA snapshot,
  t0 = 2026-02-02, official `cafaeval` + `IA.tsv`) this recovers
  **novel-protein IA-weighted f_w from 0.359 → 0.483** (vs the 0.524
  first-place GOAlpha entry; our original entry was 0.377, rank 263/2177) —
  the gain is integration done right, not bigger models. ProstT5 is the one
  PLM that complements rather than cannibalises the MLP head; ESM2-3B and
  LR-InterPro proved redundant.

  At inference there is no ground truth, so the integrator is trained once and
  **frozen** to a 2 KB JSON
  (`deepgo-plusplus/pipeline/train_integrator.py --save-model`); an apply-only
  sidecar runner (`run_neural_predictors.py --predictor deepgo-plusplus`)
  combines precomputed per-component score TSVs, propagates each to GO
  ancestors (max) and emits `sigmoid(w·x + b)`. Applying the frozen model to
  the no-knowledge set scores 0.489, confirming the deployable artifact is
  faithful. New `DeepGoPlusPlusConfig` block in `GspaConfig`; wired into
  `AnnotationPipeline.createAllPredictors()`; `--deepgo-plusplus*` CLI flags
  (legacy `--cafa-baseline*` aliases retained); Spock coverage for flag
  serialisation, 4-column output parsing and fail-fast on missing config.
  Shipped model `deepgo-plusplus/models/deepgo_plusplus_integrator.json`;
  recipe and verified numbers in `deepgo-plusplus/README.md` + `RESULTS.md`.
  Off by default.

- **DeepGO-PlusPlus network + literature signals (Net-KNN, BM25 text-kNN).**
  Two more components for the stacker, reproducing the rest of GOAlpha's
  heterogeneous panel. **Net-KNN** (`net`) votes a query protein's STRING-v12
  PPI neighbours' pre-t0 GO labels (guilt-by-association); it is leak-free
  (STRING 2023 edges + `train_terms` labels both pre-t0) and the clear win —
  adding it lifts the official 3-class IA-weighted f_w on the CAFA6
  reconstruction **0.629 → 0.647** (no-knowledge 0.489 → 0.538), with gains
  across novel/limited proteins and only a small partial-knowledge dip.
  **Literature** (`lit`, BM25 text-kNN over SwissProt names) pushes
  no-knowledge higher (→ 0.553 combined) but lowers the 3-class mean by hurting
  partial-knowledge proteins and carries a name-leakage caveat, so it ships as
  an optional no-knowledge booster, not a default. New shipped models
  `deepgo_plusplus_integrator_net.json` (recommended) and
  `deepgo_plusplus_integrator_lit_net.json`; builders
  `pipeline/build_text_string_index.py`, `pipeline/build_net_component.py`,
  `pipeline/build_lit_component.py`, `benchmark/neural/run_net_ws.sh`. The
  Groovy predictor is unchanged (component list lives in the integrator JSON).

### Changed
- **Renamed `cafa-baseline` → `deepgo-plusplus`** across the predictor, config
  (`GspaConfig.neural.deepGoPlusPlus`), CLI flags, sidecar runner and shipped
  model filenames, and relocated the training scripts + models + docs into the
  new `deepgo-plusplus/` module. The `cafa-baseline` id and `--cafa-baseline*`
  flags continue to work as aliases, so existing pipelines and frozen models are
  unaffected.

### Fixed
- **DeepGO-PlusPlus sidecar: numerically stable logistic sigmoid.** The apply
  path computed `1/(1+exp(-z))` directly, which raised `OverflowError` for
  extreme component combinations (large negative `z`); switched to the
  branchless-by-sign stable form. The 6-component model was unaffected; the
  fix is required for the larger net/lit models. Now pinned by a regression
  test (`tests/test_apply_integrator.py::test_extreme_z_does_not_overflow`).

## [1.5.3] — 2026-05-11 — AntiFam pseudogene scanner

### Added
- **AntiFam pseudogene scanner** (`AntiFamPredictor`). Runs
  `hmmsearch --cut_ga` against the AntiFam HMM library (EBI/Pfam),
  which is the same pseudogene / spurious-ORF filter that Bakta uses.
  Hits become `Annotation` records with `type = PSEUDOGENE`,
  `source = 'antifam'`, and the AntiFam accession as the value, so
  downstream consumers (integrator, quality scorer, visualiser) can
  drop or down-weight claims attached to flagged proteins.
  Off by default — download the database from
  `https://ftp.ebi.ac.uk/pub/databases/Pfam/AntiFam/current/AntiFam.tar.gz`
  and enable via:
  ```yaml
  predictors:
    antifam:
      enabled: true
      database: /refs/AntiFam.hmm
  ```
  New `AnnotationType.PSEUDOGENE` enum value; new `AntiFamConfig`
  block in `GspaConfig`; wired into `AnnotationPipeline.createAllPredictors()`.
  Spock spec covers domtblout parsing, duplicate-domain
  de-duplication, the `--cut_ga` / `--domE` toggle, and the default
  output type. Validated end-to-end through Singularity on unimatrix01
  against the MR59-6 *Pontibacter* prokka FAA (4,372 proteins;
  0 canonical hits, 11 sub-threshold AntiFam matches under loose
  E-value gating). Bakta-as-replacement-gene-caller (parsing Bakta's
  GFF `pseudo=true` attributes) is a separate v1.6 task; this release
  adds the AntiFam capability that Bakta's pseudogene step depends on.
- Docker image `leechuck/gspa-cli:1.5.3` published; bundles the new
  predictor. `gspa-nf/modules/integrate.nf` pinned to the new tag.

## [1.5.2] — 2026-05-11 — container + documentation hygiene

Closes the documentation / containerisation gaps surfaced after 1.5.1
shipped (none of the new 1.5.x features were end-to-end-validated under
Docker, and the top-level README didn't mention any of them).

### Added
- **`leechuck/gspa-cli:1.5.2`** Docker image, built from
  `docker/Dockerfile` and published on Docker Hub. java 21 + python3 +
  DIAMOND + HMMER + BLAST+ + prodigal + barrnap + pyrodigal + cobra +
  embedded `gapsmith` (Rust). Sized for orchestrating `gspa annotate /
  integrate / visualize` end-to-end without depending on the heavier
  predictor-stack images. Replaces the unpublished `gspa/gspa:latest`
  placeholder previously referenced by `gspa-nf/modules/integrate.nf`.
- README v1.5.x section walks through `gspa visualize`,
  `benchmark/fetch_kegg_modules.py`, and pathway-source stacking via
  `--modules`. `gspa-nf/README.md` documents the six integrate-path
  processes (`BUILD_CLAIMS`, `SIDECAR_CLAIMS`, `MERGE_CLAIMS`,
  `OPERONS`, `INTEGRATE`, `VISUALIZE`) and the orchestration image.
- CI `docker-build` job (`.github/workflows/test.yml`): runs after
  `gradle-test`, builds `docker/Dockerfile` end-to-end, smoke-tests
  `gspa --version` and `gspa --help | grep visualize` inside the
  resulting image. Future Dockerfile drift now fails CI rather than
  being caught only at release time.

### Fixed
- `docker/Dockerfile` — `minced` package no longer in Ubuntu 24.04
  (Noble) repos; image was failing to build at the apt-install step.
  Dropped from the orchestration image; CRISPR detection remains
  available through the dedicated `quay.io/biocontainers/minced`
  container that `gspa-nf` already wires for the `MINCED` process.
- `gspa-nf/modules/integrate.nf` — `VISUALIZE` referenced
  `container 'gspa/gspa:latest'` which had never been published, so
  `--run_visualize` would have failed at the image-pull step. Now
  pinned to `leechuck/gspa-cli:1.5.2`. `MERGE_CLAIMS` was missing an
  explicit `container` directive (relied on the default); pinned to
  `python:3.12-slim` for parity with the other Python-only steps.



Discovered while building an interactive HTML browser for the MR59-6
*Pontibacter* tutorial: the visualisation surfaced a real product bug
in the integrator (only 5 of 10 tools contributing to posteriors)
plus several reporting gaps. All fixed end-to-end. The bug fix alone
shifts MR59-6 GAF coverage from 53.8% → 94.0% (15,938 → 75,130 GAF
rows; integrated annotations 84,215 → 311,440).

### Fixed
- `ClaimExtractor.SOURCE_TO_TYPE` was missing entries for `mdf`,
  `mdeepfri`, `proteinfer`, `clean`. Claims with these source names
  silently dropped at extract time (line 158: `if (type == null)
  return // unresolved claim; skip`), so 261k claims from those 3 tools
  never reached the Bayesian integrator. Added entries mapping all four
  to `EvidenceType.SEQUENCE_DEEPLEARNING`. Regression test in
  `ClaimExtractorSpec` loads a JSONL with each new source and asserts
  the claims survive.

### Added
- **GAEF report detail** — `quality_gspa.json` now ships per-pathway
  and per-process detail with human-readable names (not just bare GO
  ids), so callers can ask which essentials are missing or which
  pathway is incoherent without their own GO-ontology lookup.
  - `QualityReport.incoherentProcessPairs` — list of unsatisfied
    `(required, missing)` `has_part` pairs from the process-coherence
    check.
  - `QualityReport.incoherentPathways` — per-triggered-pathway
    completeness with present/missing GO terms.
  - `QualityReport.goLabels` — id → name lookup populated by
    QualityScorer / QualityPipeline whenever a `GoOntology` is
    available; consumed by `QualityReportWriter` so the JSON has both
    ids and names.
  - `Coherence.evaluate()` now wires the per-pair / per-pathway detail
    through `CoherenceResult` to the report.
  - `PathwayDatabase.computePathwayCoherenceDetailed()` returns the
    per-pathway result object alongside the existing aggregate score
    (backwards compatible).
  - `QualityReportWriter.buildReportMap` emits two new sections:
    `coherence.process_unsatisfied_pairs` and `coherence.pathway_detail`,
    plus `*_named` variants of the essential-functions lists.

- **Operon predictor ensemble + Noisy-OR** — `OperonEnsemble` runs three
  independent predictors per adjacent gene-pair (distance ≤ 300 bp,
  strict ≤ 50 bp, functional with shared GO BP terms ≤ 1000 bp) and
  combines per-predictor sensitivity θ via Noisy-OR. `Operon` now
  carries `supportSet`, `minPairPosterior`, `meanPairPosterior` so
  callers can rank operons by confidence. The original
  `OperonPredictor` (single rule) is unchanged.

- **`gspa annotate` persists operons by default** — `AnnotateCommand`
  re-detects operons after the predictor stack runs and writes
  `operons.tsv` (verbose), `protein_to_operon.tsv` (reverse index),
  and `operons_for_integrate.tsv` (the format `gspa integrate
  --operons` consumes) to the output dir. Cheap O(n log n) re-run
  that closes the gap between "operons were predicted" and "downstream
  steps can find them on disk".

- **`gspa visualize` subcommand** — emits a single self-contained HTML
  browser (~25 MB with embedded FASTA) for any GSPA workspace. Tabs:
  Proteins (virtualised search/filter table), Functions (confidence
  histogram + aspect donut + top GO terms), Genome browser (igv.js
  with CDS / operons / BGCs / AMR / localisation tracks), Operons
  (enrichment-based names + ensemble support + dominant pathway when
  significant), Pathways (per-KEGG-pathway coverage with per-reaction
  colouring + cross-references to operons), Special features (AMR +
  BGC tables), Quality (GAEF metrics + named missing essentials +
  incoherent process pairs + per-pathway completeness), Pipeline.
  Uses the bundled Python templater (`gspa-cli/src/main/resources/
  visualize/make_viz.py`) extracted at runtime. No external deps
  beyond `python3` and standard library.

- **Operon naming + pathway tags via hypergeometric enrichment** — the
  visualisation derives operon names by running a one-sided
  hypergeometric test on every GO BP term carried by ≥2 operon
  members (genome-wide BP-annotation frequency as the background).
  The smallest p-value with k≥2 wins; ties broken by global rarity
  (more specific first); name shown with `(k/M, p, fold)` qualifier.
  Falls back to the dominant non-hypothetical Prokka product when no
  term reaches p<0.05. On MR59-6 this recovers textbook bacterial
  operons (trp, F-ATPase, NUO, ribosomal-protein cluster, thiamine
  biosynthesis, …) at typical fold-enrichment 30–500×.

  Pathway tags use the same hypergeometric over pathway-membership
  in the genome background. Top-3 enriched pathways shown per operon;
  a pathway is labelled "dominant" only when k≥2 AND coverage≥25%
  AND p<0.05 — kills the noisy "1/M" tags that were misleading
  (single-member pathway hits are statistically meaningless on a
  large bacterial genome). Display caps coverage at 100% when the
  same enzyme slot is hit by paralogous operon members
  (e.g. NUO complex subunits all carrying GO:0008137).

- **gspa-nf integrator pipeline upgrades** —
  - `SIDECAR_CLAIMS` process: parses mDeepFRI / ProteInfer / CLEAN
    sidecar TSVs into a parallel claims.jsonl. With this + the
    ClaimExtractor fix, the Nextflow path now matches the JVM CLI's
    8-source claim coverage.
  - `MERGE_CLAIMS` process: concatenates builtin + sidecar claims.
  - `OPERONS` process: wraps the bundled 3-predictor operon ensemble
    so the Nextflow path produces the same `operons_for_integrate.tsv`
    that `gspa annotate` writes locally.
  - `INTEGRATE` process now consumes operons (not just claims) so
    `GenomicContextPrior` fires.
  - `VISUALIZE` process scaffold (gated on `params.run_visualize`,
    auto-trigger pending until `gspa evaluate` is wired in).
  - All processes documented inline in `gspa-nf/modules/integrate.nf`.

### Changed
- `Operon` model gains three optional fields (`supportSet`,
  `minPairPosterior`, `meanPairPosterior`); existing callers that
  construct `Operon` without them keep working (defaults are empty).

- **Pathway database supports stacking multiple sources**. New
  `PathwayLoader.loadPathwaysInto(db, file)` merges an additional
  pathway TSV into an existing `PathwayDatabase` so KEGG main maps,
  KEGG Modules, MetaCyc, BioCyc — and any future source in the same
  schema — can be layered. `gspa integrate --modules` and
  `gspa evaluate --modules` accept comma-separated TSV paths to stack.

- **KEGG Modules ingest** — new `benchmark/fetch_kegg_modules.py`
  fetches KEGG Modules from the public REST API (`/list/module` +
  `/link/ec/module`) and joins to GO via `ec2go.txt` to emit
  `kegg_modules.tsv` in the existing `kegg_pathways.tsv` schema. 520
  modules / 2,822 (module, EC) rows. Modules are smaller, more focused
  units (5–15 enzymes) than KEGG main pathways (50+), so per-genome
  enrichment is meaningful — on MR59-6, switching to main + Modules
  raised the count of operons with a significant dominant pathway
  from **20 → 58** while keeping the strict bar (k≥2, coverage≥25%,
  p<0.05) unchanged.

  The Pathways tab in the visualisation now classifies each entry by
  source (KEGG main / KEGG Module / other) with a per-source filter
  and badge.

### Fixed
- `PathwayGraph.computeCompleteness` used path-based scoring that
  collapsed to 1.0 whenever a pathway had no dependency edges (every
  single-node "path" reported 0 or 1; max → 1 if any enzyme present).
  KEGG Modules built from `link/ec/module` carry no reaction order,
  so all 274 module entries reported 100% coverage on MR59-6 — the
  metric was degenerate. Fixed: when the reaction graph has no edges,
  fall back to fraction-of-required-terms-covered, the honest
  aggregate. MR59-6 pathway coherence is now 95.7% → 55.8% with
  modules in the mix (314 of 397 triggered pathways are genuinely
  partial), and the per-pathway detail in the report finally calls
  out which enzymes are missing.

- `GoOntology.getLabel` and `buildLabelCache` rendered every GO label
  as the literal string `"true"`. Root cause: in Groovy, the property
  shorthand `((OWLLiteral) ann.value).literal` resolves to
  `OWLAnnotationValue.isLiteral()` (returns the boolean `true`), not
  `OWLLiteral.getLiteral()` (the lexical form). Coerced to `String`
  on the way into the label cache, every entry became `"true"`. The
  `goLabels` map shipped in `quality_gspa.json` therefore mapped every
  id to `"true"`, so the visualisation rendered "missingtrue
  GO:0090482" instead of "missing vitamin transmembrane transporter
  activity GO:0090482" for every essential function, every
  process-coherence pair, and every pathway term. Fix: explicit
  `getLiteral()` calls; defence-in-depth `resolveGoName` helper in the
  HTML viewer falls back to the top-level GO map when an inline name
  is `"true"`/`"false"` so already-generated quality JSONs render
  correctly without re-running `gspa evaluate`. Regression test in
  `GoOntologySpec` loads the bundled `go-tiny.obo` and asserts
  `getLabel('GO:0006259') == 'DNA metabolic process'`.

## [1.5.0] — 2026-05-07

### Added
- gspa-nf integrator parity: `--run_integrate` flag wires
  `BUILD_CLAIMS` + `INTEGRATE` processes after `MERGE_ANNOTATIONS`,
  producing per-(protein, function) posterior probabilities with the
  full Phase 7 prior stack from inside Nextflow. Closes the documented
  parity gap with the JVM CLI.
  (`gspa-nf/modules/integrate.nf`, `gspa-nf/README.md` "End-to-end
  with Phase 7 integration".)
- GPL-3.0-or-later `LICENSE` at repo root with dependency
  compatibility notes in `README.md` (covers OWL API LGPL, ELK / picocli
  / Jackson / Spock Apache-2.0, SAT4J via the LGPL leg, AGPL-3.0
  DeepEC via subprocess sidecar boundary).
- `VersionProvider` reads the GSPA version from a build-generated
  `version.properties` resource. Picocli's `--version` flag, the
  shadowJar artefact name, and the Gradle project version are now
  guaranteed in sync; future bumps require editing only the root
  `build.gradle.kts`.
- `CHANGELOG.md` (this file) and `.github/workflows/test.yml`.
  CI runs `./gradlew clean test` + `:gspa-cli:shadowJar` + version
  smoke on push to `main` and on PRs targeting `main`.
- Comparison vs metagenomic-deepFRI (mdF; Bezshapkin et al., bioRxiv
  2026-04-29). Sequence-only mdF F-max micro = 0.157, CAFA = 0.153
  on the 13-genome PGAP-comparison panel; GSPA C1 baseline averages
  0.842 / 0.868. **Mean GSPA / mdF ratio = 5.4× (micro), 5.6× (CAFA).**
  Frames the integrator's value vs. single-modality structure-aware
  prediction. Full tables in `benchmark/RESULTS.md` "v1.5.0 —
  comparison with metagenomic-deepFRI".
- mdF→GSPA-shape adapter `benchmark/parse_mdf_predictions.py`
  (BSD-3-licensed mdF v1.0 weights consumed via the canonical
  `results.tsv` schema; --self-test passes).
- Phase C / Phase D SLURM array drivers + scoring scripts under
  `benchmark/`: `phase10_retune.{sh,sbatch}`,
  `phase10_retune_array.{sh,sbatch}`, `mdf_array.{sh,sbatch}`,
  `score_phase_c.sh`, `score_mdf.sh`.

### Changed
- Phase 10 outer iterative loop (`--iterate-gapseq`) retune verdict
  for v1.5.0: **NO-GO for default-on**. Higher `qBase` (0.50 → 0.70 /
  0.75) narrows the regression vs. the C1 baseline (Δ −0.029 → −0.027
  micro F-max) but every tuned variant still regresses on every
  genome. q=0.70 and q=0.75 collapse to the same numbers because the
  default `qCap = 0.75` saturates both threshold paths. Default-off
  retained as in v1.4.x; flag remains opt-in for users who want it.
  Full data in `benchmark/RESULTS.md` "v1.5.0 — Phase 10 retune".

### Removed
- Phase 11 gLM operon caller and supporting benchmark artefacts.
  Gating verdict was NO-GO (mean micro F-max Δ = +0.0002, fails the
  +0.005 threshold). Full Phase 11 history preserved on the
  `parking/phase11-glm` branch for any future reroll (e.g. with
  gLM2). The `--operon-caller {heuristic,glm}` switch in
  `benchmark/run_integrate_full_priors.sh` is also gone.

## [1.4.1] — 2026-04-26

### Added
- ScanNet end-to-end validated on unimatrix01 (PPI interface sites
  via Apache-2 SIF + cwd-symlink workaround for /ScanNet read-only
  layout). Closes the v1.4 FOSS-protein-predictor line: 10/10 live.

See `benchmark/RESULTS.md` "v1.4 — Track A finishers" for the
hpylori-panel install gotchas and per-tool row counts.

## [1.4.0] — 2026-04-21

### Added
- TPpred3 (GPL-3.0, transit peptides), MusiteDeep (MIT, PTM sites),
  TMbed (Apache-2.0, TM regions via ProtT5) via per-tool Singularity
  images.
- Track B genomic-region ensemble: `build_genomic_ensemble.py` fuses
  geNomad / CheckV / PhiSpy / VirSorter2 / VIBRANT 6-column genomic
  region TSVs by reciprocal interval overlap.
- VirSorter2 + VIBRANT wired into main.nf as `params.run_virsorter2`
  / `params.run_vibrant` (FOSS biocontainers).

See `benchmark/RESULTS.md` "v1.4 — Track A finishers + viral
expansion + genomic-region ensemble".

## [1.3.0] — 2026-04-15

### Added
- Track A — DeepFRI (BSD-3, sequence-only GO via GCN) and DeepEC
  (AGPL-3, EC numbers) productionised after upstream API and pickle
  shimming. v1.3 hpylori panel: DeepFRI 10,591 GO rows; DeepEC 366 EC.
- Track B — phage / prophage genomic-region track with geNomad
  (Apache-2), CheckV (BSD-3), PhiSpy (BSD-3) using a 6-column
  genomic-region TSV shape. RDF / JSON-LD vocabulary extended with
  `gspa:Prophage`, `gspa:ViralContig`, etc.

See `benchmark/RESULTS.md` "v1.3 — Track A predictor fixes + Track B
phage / prophage track".

## [1.2.0] — 2026-04-08

### Added
- 10 OSI-licensed FOSS protein predictors with three new output
  shapes (region, term-extras, site): Metapredict v2, DeepSig v3,
  TMbed, TPpred 3, PSORTb 3.0, DeepFRI, DeepEC, DeepARG, MusiteDeep,
  ScanNet. Replaces license-walled DeepLoc 2 / DeepTMHMM / IUPred3 /
  TargetP 2 / SignalP 6 / NetPhos for production use.
- HTML, RDF/Turtle, JSON-LD report extended to all three shapes; SIO
  vocabulary added for `gspa:Region`, `gspa:Site`, `gspa:Prophage`
  and friends.
- Three new Docker images: `leechuck/gspa-region-stack:0.1`,
  `leechuck/gspa-tf-stack:0.1`, `leechuck/gspa-struct-stack:0.1`.

See `benchmark/RESULTS.md` "v1.2 — FOSS-only fast ML predictors".

## [1.1.0] — 2026-04-04

### Added
- Modern ML/DL function predictors via the neural sidecar pattern:
  ESM2-DeepGOPlus (frozen ESM2 + FC head), ProteInfer (CNN),
  ESM2-centroid (NPZ centroids over Swiss-Prot), CLEAN (ESM2 +
  contrastive head, EC).
- Multi-format reports (HTML / TTL / JSON-LD) replacing the v1.0
  text-only report.
- Phase 12 cross-genome layer scaffolding: `ReactionLocalContextSuggester`
  (M1, in-tree), `ReactionLocusCatalog` + `CrossGenomeReScorer` (M2,
  conditional-LR re-weighting with Jeffreys-prior CIs), `gspa.integration.ranker`
  package (M3 scaffold).

## [1.0.0] — 2026-03-25

### Added
- Initial release. Multi-module Gradle build (Java 21+, Groovy 4),
  five `gspa-cli` subcommands (annotate, evaluate, compare, report,
  integrate), Phase 7 evidence integrator (Noisy-OR with correlation
  groups, IterativeRefiner, 5 priors: Essentiality, Coherence,
  Consistency [SAT4J UNSAT-core], GapFilling, GenomicContext), GAEF
  quality metrics, Phase 8 one-shot DarkMatterSuggester. 22 predictor
  wrappers covering similarity (DIAMOND, MMseqs2), domains (Pfam,
  InterProScan), structure (FoldSeek), orthology (eggNOG-mapper),
  pathways (gapseq), localization (SignalP, DeepTMHMM), and several
  specialized tools (AMRFinder, dbCAN, antiSMASH, VFDB).
- gspa-nf Nextflow sibling (Docker / Singularity / SLURM profiles).
- 13-genome head-to-head benchmark vs PGAP, mean GSPA/PGAP F-max
  ratio = 1.93× micro, 1.96× CAFA. See `benchmark/RESULTS.md`
  "Main result" and "10-Genome PGAP Comparison".

[1.5.0]: https://github.com/bio-ontology-research-group/gspa/compare/v1.4.1...v1.5.0
[1.4.1]: https://github.com/bio-ontology-research-group/gspa/compare/v1.4.0...v1.4.1
[1.4.0]: https://github.com/bio-ontology-research-group/gspa/compare/v1.3.0...v1.4.0
[1.3.0]: https://github.com/bio-ontology-research-group/gspa/compare/v1.1.0...v1.3.0
[1.1.0]: https://github.com/bio-ontology-research-group/gspa/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/bio-ontology-research-group/gspa/releases/tag/v1.0.0
