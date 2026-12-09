# GSPA v9.6 Master Plan (Rev 4) — Typed Multi-Evidence Annotation Beyond Single-Protein Sequence

**Date:** 2026-12-09 (Rev 4 — final pre-Stage-A revision incorporating bidirectional scoring, held-out systems test, and blind two-party evaluation)  
**Base Release:** Frozen `GSPA v9.5.1` (`477,050` genomes, `140,259,504` unique sequences, `1,474,933,332` raw ORFs; `v7.2`–`v9.5.1` remain 100% read-only).  
**Evidence Inputs:**
- [WHAT_CAN_HELP_BEYOND_SEQUENCE.md](file:///mnt/data2/leechuck/gspa/literature/genome_context_evidence_2026_12/WHAT_CAN_HELP_BEYOND_SEQUENCE.md)
- [HOW_STRUCTURE_CAN_HELP.md](file:///mnt/data2/leechuck/gspa/literature/structure_function_evidence_2026_12/HOW_STRUCTURE_CAN_HELP.md)

---

## 1. Revisions Made Across Reviews (Rev 2 → Rev 4)

### A. Final 3+1 Tightening Fixes in Rev 4
1. **Bidirectional Layer A1 scoring (evidence can LOWER as well as raise scores):** Rev 3's `max(p_seq, p_ev)` was strictly upward-only, leaving our strongest structural signal — the **Standing Structural Veto** — purely passive. Rev 4 builds and scores **both** integrated Layer A1 variants head-to-head against Layer A0 (`v9.5.1`):
   - **`Layer A1-additive` (`v96_integrated_additive_go_ia2_ge50.parquet`):** Raises scores via calibrated positive evidence (`max(p_seq, p_ev)`); keeps `STRUCTURAL_VETO` as a non-destructive flag.
   - **`Layer A1-bidirectional` (`v96_integrated_bidirectional_go_ia2_ge50.parquet`):** Additionally lets confident structural disagreement (`STRUCTURAL_VETO`) **lower** `p_seq` using an empirically `dev`-calibrated downweighting factor `P(correct | veto)` — scoped strictly to the **contradicted enzymatic/MF branch**, with an explicit **multi-domain safeguard** (only downweight when the structural match covers the target domain or no secondary catalytic domain explains the EC/MF call, never blindly zeroing orthogonal BP/CC terms or multi-domain second activities).
2. **Restored the Held-Out Systems Pilot before Pillar 5 scales:** Pillar 5 (Known Systems as Genomic Anchors) no longer jumps straight to `477k` scale. It is explicitly **pilot-gated** by a held-out systems test (`20%` of known DefenseFinder/PADLOC/AMRFinder/CRISPR/secretion/CAZy/TA/flagellar system families masked, scored both on native system recovery and via `System-Anchor → GO-BP` paired against `v9.5.1`, plus shuffled-contig and in-operon `SHUF`/`REV` controls).
3. **Strict Two-Party Blind Evaluation (Implementer ≠ Sealed-Test Scorer):** Following the November protocol, **Agy (implementer)** builds crosswalks, tooling, `dev` validation splits, and negative-control decoys, and writes frozen blind prediction tables (`.parquet`) for each pilot/method — **with zero access to the sealed test labels**. The **independent scorer (Claude)** owns and holds all `sealed_eval` answer keys (`Regime 1/2/3A` masked labels, strict `EXP/IDA/IMP` truth, held-out systems, held-out complexes) and scores Agy's frozen prediction tables directly from raw files.
4. **Explicit Riboswitch Power Limit:** Strictly experimental (`EXP/IDA/IMP/IGI/IEP`) bacterial riboswitch truth will be modest (**tens of cases**, concentrated primarily in `Bacillus subtilis` and `E. coli` plus a handful of model bacteria). Pilot A1 explicitly ensures `B. subtilis` and `E. coli` `.fna` assemblies are included, reports exact `n` stratified by organism with exact Wilson/Clopper-Pearson CIs, and never overclaims precision beyond `n` (`Fitness Browser` knockout phenotypes across `74` species remain strictly a secondary prior-inspected breadth check, not a fresh gate).

### B. Core Rev 3 Fixes Retained
5. **No ground truth on `both-annotators-blank` (`Regime 3B`):** Directly measured error/PPV is reported only on `Regime 3A` (`single-annotator-blank`) and experimental benchmarks; `Regime 3B` reports *only* reach, shuffled-null FDR, cross-phylum reproducibility, and veto/agreement rates.
6. **Audited `Typed-Assertion → GO Crosswalk` (`A0.2`):** Maps GO-mappable pillars via verified Shaheen tables (`ec2go`, `ko_ec.tsv`, `ko_rn.tsv`, `rhea2go`, `rhea2kegg.tsv`, `go-dag.tsv`) plus hand-audited Riboswitch/T-box → ChEBI → GO and System-Anchor → GO-BP tables, enabling direct paired scoring against `v9.5.1` on GO alongside native typed-claim evaluation.
7. **Family-ID Crosswalk (`A0.1`) audited before Pilot A2:** Reconciles `E/F/G/P/Tier-2/R/rk_` ↔ `md5_hex` ↔ `family_int` ↔ `step5_units`/`step6_struct`/`step15_all_species` ↔ `v8.1` ESMFold/Boltz ↔ `477k` operon graphs with exact per-prefix coverage counts.
8. **DNA `.fna` scope honestly bounded at `207,343` genomes:** `spire_v1` (`107,007`), `atb_stratified` (`85,188`), `empty_quarter` (`14,426`), `rakpr_722` (`722`); `gtdb_r232` (`199,923`) and `mgnify18` (`69,784`) are AA-only on Shaheen.
9. **Corrupt `rfam-go.tsv` & missing `infernal` fixed in `A0.3`:** Provision `infernal` (`cmscan`/`cmfetch`/`cmpress`), `cmfetch` ONLY the `~35–45` prokaryotic riboswitch/T-box CMs from `ncRNA-regions.i1m` into `v96_riboswitches.cm`, and ignore the corrupt `492`-byte HTML `bakta-6.0/db/rfam-go.tsv`.
10. **Strict non-circularity & negative-control hygiene:** Context anchors use ONLY high-specificity HMM/reference hits (`KOfam`, `PfamA`, `PADLOC`, `DefenseFinder`, `AMRFinder2026`, `Swiss-Prot` — never dark `v9.5` predictions). Includes `10k` **in-operon `SHUF`/`REV` decoys**, `0` AntiFam leaks across all layers, and separate fragment (`partial != 00`) vs complete (`partial == 00`) reporting.
11. **Tight `v9.6 Core` scope:** Pocket docking dropped (crystal-only in literature); new Boltz-2 GPU folding, Metal3D, pathway-hole rescue, and EQ habitat/co-abundance deferred to `v9.7`.

---

## 2. Core Architecture & Explicit Non-Goals

`GSPA v9.6` produces strictly separated, independently audited layers:
- **Layer A0 (`v96_seq_plus_audit_go_ia2_ge50.parquet`):** Frozen `v9.5.1` negative-calibrated single-protein GO probabilities (`0` post-hoc term deletions, `0` AntiFam leaks, `Bacteria vs Archaea` hard rule only) + non-destructive `STRUCTURAL_VETO` / `STRUCTURAL_CONFIRMED` and `TAXON_FLAG_*` columns.
- **Layer A1 (Dual Variants — Scored Head-to-Head Blindly vs A0):**
  - **`Layer A1-additive` (`v96_integrated_additive_go_ia2_ge50.parquet`):** Raises scores only (`max(p_seq, p_ev)`) from out-of-sample calibrated passing evidence pillars with explicit `evidence_source` provenance and `go-dag.tsv` ancestor closure; structural veto remains a non-destructive flag.
  - **`Layer A1-bidirectional` (`v96_integrated_bidirectional_go_ia2_ge50.parquet`):** Same calibrated positive additions PLUS empirically `dev`-calibrated **score downweighting** of contradicted enzymatic/MF predictions under confident `STRUCTURAL_VETO` (subject to the multi-domain safeguard). Both variants are evaluated blindly against `A0` (`v9.5.1`) on identical GO benchmarks (`ΔFmax`, `ΔSmin`, `ΔRecall@matched-precision`, calibration) and identical negative controls (`189.9k` OOS Tier-2 AntiFam, `61.5k` clustered AntiFam, `20k` `SHUF`/`REV` + `10k` in-operon decoys).
- **Layer B (`v96_planetary_typed_assertions.parquet`):** Typed, provenance-linked assertions (`CHEMISTRY_CLASS_FOLD`, `EXACT_ACTIVITY_CONTEXT_X_STRUCTURE`, `EXACT_ACTIVITY_POSITIONAL_REPLACEMENT`, `SUBSTRATE_RIBOSWITCH_TBOX`, `SYSTEM_MEMBERSHIP_ANCHOR`), each carrying `null_fdr`, `empirical_ppv_single_blank` (`Regime 3A`), `stratum` (`studied` / `3A_single_blank` / `3B_both_blank`), and `go_mapped_ids`.
- **Layer C (`v96_same_claim_concordance.parquet` & `v96_rakpr_multifacet_targets.parquet`):**
  - `SAME_CLAIM_CONCORDANCE`: strictly pairs/triples of independent pillars voting on the **identical claim**, reporting directly measured precision for *that exact channel combination*.
  - `MULTI_FACET_DOSSIER`: for living `131` RAK-PR isolates and `71` thermophilic cultures, surfaces dark proteins with complementary typed facts, each keeping its own independent calibrated error estimate.

### Explicit Non-Goals (Excluded from `v9.6`)
- No iterated/joint belief propagation or GNN over operon networks (5 negative results).
- No blind metabolic gap-filling / FBA hole-filling without a sequence/fold candidate (4 negative results).
- No phylogenetic presence/absence guilt-by-association (`~90%` false).
- No gene-fusion channel (`0` gain after domains).
- No learned structure-embedding classifier replacing `v9.5` sequence scoring.
- No pocket intermediate docking on predicted structures (crystal-only in literature).
- No chromosome-position / leading-strand / codon-usage predictors.
- No prediction-inferred taxonomic traits, no hard phylum-level GO deletions, and no post-hoc GO term deletion masks.

---

## 3. Verified Existing Assets on Shaheen (Audited On Disk)

| Asset | Verified Shaheen Path | Scale / Audited Caveat |
|---|---|---|
| Base catalog (`v9.5` + `v9.5.1`) | `/scratch/project/k10018/gspa-v3/gspa-v9.5{,.1}/release/` | `477,050` genomes, `140.26M` seqs (`E/F/G/P/T2/R/rk_`) |
| DNA `.fna` assemblies | `spire_v1` (`107,007`), `atb_stratified` (`85,188`), `empty_quarter` (`14,426`), `rakpr_722` (`722`) | **`207,343` DNA-backed genomes** (`gtdb_r232` & `mgnify18` are AA-only!) |
| GO & EC/KO/Rhea crosswalks | `/scratch/project/k10018/gspa-v3/gspa-v9.0/data/dgpp_ref/{go-dag.tsv,go_mapping/}` | Verified `ec2go`, `ko_ec.tsv`, `ko_rn.tsv`, `rhea2go`, `rhea2kegg.tsv`, `go-basic.obo.gz` |
| Official GO taxon constraints | `/scratch/project/k10018/gspa-v3/gspa-v9.0/data/constraints/` | `go_taxon_constraints_updated.tsv` (`1.1 MB`), `ncbitaxon_constraint_parents.tsv`, `protein_complexes.tsv` |
| Experimental reference sets | `/scratch/project/k10018/gspa-v3/gspa-v9.0/data/uniprot_exp_296/` | `296` UniProt experimental proteomes (filter strictly to `EXP/IDA/IMP/IGI/IEP` only!) |
| Prior-inspected sanity ref | `/project/k10018/sw/db/fitness-browser-20261205/feba.db.gz` | `74` orgs, `~9,300` phenotype-specific fams (secondary breadth check ONLY, never a gate!) |
| Foldseek & structure DBs | `/project/k10018/sw/images/eq-annot/foldseek.sif` + `/project/k10018/sw/db/proteome-structures-20261205/foldseek/` | `afdb.sqsh`, `pdb100.sqsh`, `pdb_interface_cluster.sqsh` |
| ESMFold + Boltz structures | `/project/k10018/empty-quarter/data/orix-structures-20261118/`, `gspa-v8.1/release/` | `~350k` ESMFold monomers, `9,957` Boltz pairs (`v81_boltz10k_deep_msa_complexes.parquet`) |
| Spacedust & 3Di structural units | `/scratch/project/k10018/gspa-v3/family-evidence-spacedust68/work/{step5_units,step6_struct,step15_all_species}/` | Reused (NOT re-running 860 node-hr!); joined via `A0.1` crosswalk |
| Operon graphs (`477k`) | `v93_476k_fam_operon_edges_16p7m.parquet`, `v80_planetary_operon_pairs.parquet`, `v951_eq_rakpr_operon_edges.parquet` | `477,050` genomes (all have `.genes.tsv.gz` coordinates) |
| System HMMs (6-DB, 100%) | `v81_{canon_amr_def,p_novel_profile_hmm}_master.parquet`, `v94_t2_hmm_master.parquet`, `v951_eq_rakpr_72k_hmm_master.parquet` | `PADLOC`, `DefenseFinder`, `AMRFinder2026`, `PfamA`, `KOfam`, `AntiFam` |
| Rfam CMs (needs `infernal` + subsetting!) | `/project/k10018/sw/db/bakta-6.0/db/ncRNA-regions.i1{f,i,m,p}` | Extract ONLY `~35–45` prokaryotic riboswitch/T-box CMs; ignore corrupt `rfam-go.tsv`! |

---

## 4. Three-Stage Execution Plan ("Audit Crosswalks & Measure First, Score Blindly, Scale Second")

### STAGE A — Infrastructure, Crosswalks, Blind-Scoring Interface, & First Three Pilots (`~5–10` Shaheen node-hr, `0` ORIX GPU-hr, `~1–2` days)
*Goal: Resolve every join/tool blocker up front, establish the blind two-party evaluation boundary, run the two priority pilots (**Riboswitches** and **Structure × Neighborhood + Bidirectional Veto**) plus the **Taxon-2.0 flag audit**, write frozen prediction tables, and hand off to the independent scorer for blind evaluation + raw-table recount before Stage B.*

#### A0. Crosswalks, Tooling, Negative Controls, & Blind-Scoring Split (`/scratch/project/k10018/gspa-v3/gspa-v9.6/`)
1. **A0.1 Family-ID Crosswalk (`v96_family_crosswalk.parquet`):** Reconcile `v9.5.1` `fam_id` (`E/F/G/P/Tier-2/R/rk_`) ↔ `md5_hex` ↔ `family_int` ↔ `step5_units`/`step6_struct`/`step15_all_species` ↔ `v8.1` ESMFold/Boltz ↔ `477k` operon graphs. Publish exact join-coverage counts per prefix before Pilot A2 starts.
2. **A0.2 Audited `Typed-Assertion → GO Crosswalk` (`v96_statement_to_go_map.tsv`):** Build directly from verified Shaheen `ec2go`, `ko_ec.tsv`, `ko_rn.tsv`, `rhea2go`, `rhea2kegg.tsv`, and `go-dag.tsv`, plus a hand-audited `~35–45`-entry Riboswitch/T-box → ChEBI → GO table (separate `TM ≥ 4` transporter vs soluble biosynthesis mappings) and System-Anchor → GO-BP table.
3. **A0.3 `infernal` Provisioning & Clean Riboswitch CM DB:** Check existing `.sqsh` images; if absent, install `infernal` (`cmscan`, `cmfetch`, `cmpress`) cleanly into `/project/k10018/sw/envs/infernal`, extract ONLY the `~35–45` prokaryotic riboswitch/T-box CMs from `ncRNA-regions.i1m`, and `cmpress` `v96_riboswitches.cm`.
4. **A0.4 Two-Party Blind Evaluation Protocol & Negative Controls:**
   - **Owned by Agy (implementer — NO access to sealed truth):**
     - Defines `dev` calibration sets and negative controls (`189.9k` OOS Tier-2 AntiFam, `61.5k` clustered AntiFam, `20k` `SHUF`/`REV`, plus **NEW `10k` In-Operon `SHUF`/`REV` Decoys** placed inside real conserved bacterial operons and real riboswitch downstream slots).
     - Verifies `.fna` availability for model experimental reference genomes (including `B. subtilis 168`, `E. coli K-12`, `S. aureus`, `P. aeruginosa`, `L. monocytogenes`, `M. tuberculosis`, etc., inside `atb_stratified`/`spire_v1`, or stages missing RefSeq `.fna` assemblies) so Pilot A1 covers them cleanly.
     - Writes frozen, full-coverage blind prediction tables (`stage_a_predictions/*.parquet`) with explicit `stratum`, `partial_flag`, `evidence_source`, and `go_mapped_ids`, plus an integrity/count check (`v96_raw_table_audit.py`).
   - **Owned by Independent Scorer (Claude — sealed truth held away from Agy):**
     - Constructs and holds the **`sealed_eval` answer keys** across all four strata:
       - `Regime 1 (Seq <30% id)`
       - `Regime 2 (Profile/Fold-Disjoint: excluding shared Pfam/CATH or Foldseek E < 1e-3)`
       - `Regime 3A (Single-Annotator-Blank)` — empirical error/PPV measured directly here
       - `Regime 3B (Both-Annotators-Blank / Truly Dark)` — reach, null FDR, reproducibility, and veto rates only (no claimed accuracy)
     - Holds the **strictly experimental (`EXP/IDA/IMP/IGI/IEP`) riboswitch/transporter truth**, **held-out system families (`20%` masked across DefenseFinder/PADLOC/AMRFinder/CRISPR/secretion/CAZy/TA/flagellar)**, and **held-out complex pairs**.
     - Scores Agy's frozen prediction tables blindly (paired `95%` bootstrap CIs over `v9.5.1`, exact Wilson/Clopper-Pearson CIs for small-`n` experimental riboswitch sets stratified by organism, plus independent raw-table recounts).
   - **Segregated prior-inspected sanity references (NEVER fresh gates):** `Fitness Browser` (`74` species, `~9,300` phenotype-specific fams) and the reused `3,677`-protein GO holdout.

#### A1. Pilot 1 — Riboswitch & T-Box Substrate Pilot (`~2,000` DNA-backed genomes + `722` RAK-PR + experimental model `.fna` genomes; `~1–2` Shaheen node-hr)
- Extract non-overlapping upstream intergenic regions (`-450..+50 bp`) and run `cmscan --rfam --cut_ga` against curated `v96_riboswitches.cm` (plus identical **dinucleotide-shuffled upstream controls** and **in-operon `SHUF`/`REV` downstream controls**).
- Require multi-lineage downstream family conservation (`≥3` non-redundant lineages, or `≥2` phyla for dark families) + TMbed topology (`TM ≥ 4` → ligand transporter; soluble → biosynthesis/salvage).
- Emit frozen blind prediction tables (`stage_a_predictions/pilot1_riboswitch_{typed,go}.parquet`) + exact measured `cmscan` cost (`node-hr / 1,000 genomes`) to size Stage B within our `207,343` DNA-backed genomes.
- Independent scorer evaluates blindly on strict `EXP/IDA/IMP` truth (reporting exact `n` by organism — e.g., `B. subtilis` vs `E. coli` vs other — and Wilson CIs), paired GO gain over `v9.5.1`, `Regime 3A/3B`, AntiFam/shuffled/fragment controls, and `Fitness Browser` breadth check.

#### A2. Pilot 2 — Structure × Neighborhood + Bidirectional Structural Veto (reusing `A0.1` crosswalk + existing structures; `~3–5` Shaheen node-hr)
- **Zero Spacedust recomputation & zero prediction circularity:** Anchor flanking genes strictly using high-specificity `KOfam`/`PfamA`/`Swiss-Prot` HMM hits (never dark `v9.5` predictions), joined via `A0.1` `v96_family_crosswalk.parquet`.
- Calibrate both **positive additions** (`Structure × Neighborhood` exact EC4/KO + GO mapping) and **bidirectional `STRUCTURAL_VETO` downweighting** (with multi-domain safeguard) strictly on `dev` + shuffled structure→EC null + in-operon `SHUF`/`REV`.
- Emit frozen blind prediction tables (`stage_a_predictions/pilot2_struct_neighbor_{typed,go_additive,go_bidirectional}.parquet`) so the independent scorer evaluates **`A0` (`v9.5.1`) vs `A1-additive` vs `A1-bidirectional`** head-to-head on `Regimes 1, 2, 3A` (+ `3B` reach/veto stats, AntiFam, in-operon `SHUF`/`REV`, fragment vs complete).
- Run `10,000`-structure dark ESMFold **domain-chopping pilot (`Chainsaw`/`Merizo`)** to measure incremental dark-superfamily recovery and exact compute cost per `10k` structures before committing `350k`.

#### A3. Pilot 3 — `Taxon-2.0` Non-Destructive Flag Audit (`~0.5` Shaheen node-hr)
- Apply phylum/class official GO taxon constraints (`gspa-v9.0/data/constraints/go_taxon_constraints_updated.tsv`) + curated envelope/physiology flags (`monoderm outer-membrane/LPS`, `phototrophy`, `sporulation`, `methanogenesis`) strictly as **read-only diagnostic flags** on `v9.5.1`.
- Stratify flagged calls across **pure isolates (`RAK-PR 131`, `atb_stratified`) vs MAGs (`spire_v1`, `mgnify18`, `empty_quarter`)** and known biological exceptions (`Negativicutes`, anoxygenic phototrophs, non-euryarchaeotal methanogens). **No hard deletions in `v9.6`.**

#### A4. Stage A Blind Scoring & Decision Checkpoint
- Agy runs `v96_raw_table_audit.py` (counts, schemas, AntiFam/shuffled/in-operon controls, exact `node-hr/1k-genomes` timings) and freezes `stage_a_predictions/`.
- Independent scorer (Claude) runs blind evaluation against sealed `Regime 1/2/3A` + `EXP/IDA/IMP` truth and independently recounts raw tables.
- **Pause and review blind Stage A results with Robert** before committing Stage B compute!

---

### STAGE B — Tightly Scoped `v9.6 Core` Scale-Up (Budget Refined from Stage A Timings; Est. `~60–200` Shaheen node-hr, `0–15` ORIX GPU-hr)

Only Stage A winners (blindly verified paired GO or native gain `95% CI > 0` without negative-control inflation) plus two pilot-gated CPU pillars scale into `v9.6 Core`:

1. **Pillar 1 (`Taxon-2.0` Flags):** Attach audited non-destructive `TAXON_FLAG_*` columns to Layer A0/A1 (`477,050` genomes).
2. **Pillar 2 (Structure × Neighborhood + Bidirectional Veto + Dark Domain Chopping):** Full-scale join across `v9.5.1` via `v96_family_crosswalk.parquet`, emitting both `A1-additive` and `A1-bidirectional` inputs, plus dark ESMFold domain-chopping (`350k` monomers) if Pilot A2 confirms clean gain and cost.
3. **Pillar 3 (Positional Replacement + Within-Species ATB Swaps — Pilot-Gated):** Cross-lineage non-homologous positional replacement across `477k` genomes (tagged fold-same vs fold-different from Pillar 2, anchored strictly by HMM-validated flanks) + timed `20`-species pilot scored blindly before scaling the `200+`-species ATB locus-swap pipeline (`~20–50` Shaheen node-hr).
4. **Pillar 4 (Riboswitches & T-Box Leaders on DNA-Backed Genomes):** Scale curated `~35–45`-CM `cmscan` to **`~50k–75k` species-dereplicated DNA-backed genomes + all `15,148` EQ/RAK-PR** (or all **`207,343` DNA-backed genomes** if Stage A timing fits cleanly in budget; est. `~25–120` Shaheen node-hr).
5. **Pillar 5 (Known Systems as Genomic Anchors — Pilot-Gated Before `477k` Scale):**
   - **Mandatory compact pilot first (`~1–2` Shaheen node-hr):** Run phylogeny-corrected anchor enrichment with `20%` of known system families masked (DefenseFinder, PADLOC, AMRFinder2026, CRISPR/Cas, Retron, BGC, PUL, secretion, flagellar, hydrogenase) + shuffled-contig null + in-operon `SHUF`/`REV` decoys; write blind prediction tables for the independent scorer to verify native system recovery and paired `System-Anchor → GO-BP` gain over `v9.5.1`.
   - **Scale to `477k` + formally score Empty Quarter `step 46` and `722` RAK-PR cultures ONLY if the pilot passes** (`~5–15` Shaheen node-hr).

#### Explicitly Pilot-Only / Deferred to `v9.7` (Will NOT Delay or Bloat `v9.6`)
- **Physical Contact (`9,957` existing Boltz pairs) + `≤10 nt` gene overlap:** Run the cheap CPU benchmark of the existing `9,957` Boltz pairs (scored blindly against held-out bacterial complexes) and test `≤10 nt` overlap across `477k` (`~5` Shaheen node-hr). **New Boltz-2 GPU folding (`25–60` ORIX GPU-hr) is deferred to `v9.7`** unless existing-pair results show an unusually clean win.
- **Pathway-Hole Weak-Candidate Rescue, Metal3D, & Habitat/EQ Co-Abundance:** Deferred to `v9.7` (or standalone post-core pilots, never blocking `v9.6` freeze).
- **Pocket Intermediate Docking:** **Dropped from `v9.6`** (predicted structures do not reliably rank the true substrate first).

---

### STAGE C — Layer A0/A1 Integration (`Additive` vs `Bidirectional`), Concordance, Blind Final Audit, & `GSPA v9.6` Freeze (`~5–8` Shaheen node-hr)
1. **Build & Blindly Benchmark Layer A0 vs `A1-additive` vs `A1-bidirectional`:** Integrate ONLY GO-mapped assertions from blindly verified Stage B pillars using `dev`-calibrated positive additions and `dev`-calibrated multi-domain-safe veto downweighting; hand frozen release candidates to the independent scorer for final blind GO scoring and negative-control recount (`189.9k` OOS Tier-2 AntiFam, `61.5k` clustered AntiFam, `20k` `SHUF`/`REV`, `10k` in-operon decoys). Designate the blindly superior Layer A1 variant primary (shipping both if complementary).
2. **Build Layer C (`SAME_CLAIM_CONCORDANCE` & `RAK-PR` Multi-Facet Dossiers):** Restrict concordance strictly to independent channels voting on the identical claim (with directly measured `Regime 3A` precision per channel combination); build wet-lab-ready dark dossiers for living `131` RAK-PR isolates and `71` thermophilic cultures.
3. **Final Freeze & Verification:** Freeze `/scratch/project/k10018/gspa-v3/gspa-v9.6/release/` with sober `RELEASE_NOTES.md` (explicitly documenting blindly scored gains, dropped pillars, small-`n` riboswitch CIs, and `Regime 3A` vs `3B` limits), `v96_compute_accounting.json`, `v96_code_reproducibility.tar.gz`, `MANIFEST.sha256`, and verify `sha256sum -c MANIFEST.sha256` passes `rc=0` across **all 16 frozen releases (`v7.2` through `v9.6`)**.

---

## 5. Honest Resource Estimate (Stage A Measured Before Committing Stage B)

| Stage | Shaheen III (`workq`, 192c) | ORIX (`1× H200` / `freecycle`) | Wall Time |
|---|---:|---:|---|
| **Stage A (Crosswalks, `infernal`, Controls, Riboswitch + Struct×Neighbor/Veto + Taxon-2.0 Pilots)** | **~5–10 node-hr** | **0 GPU-hr** | **~1–2 days** |
| **Stage B (`v9.6 Core` Scale-Up — tuned from Stage A timings)** | **~60–200 node-hr** | **0–15 GPU-hr** *(only if domain-chopping uses GPU)* | **~5–10 days** |
| **Stage C (Layer A0 / A1-add / A1-bi Integration, Concordance, Blind Audit, 16-Release Freeze)** | **~5–8 node-hr** | **0 GPU-hr** | **~0.5 day** |
| **Total (`v9.6 Core`, honest range)** | **~70–220 node-hr** | **0–15 GPU-hr** | **~1–1.5 weeks** |
