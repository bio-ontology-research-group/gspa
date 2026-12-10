# GSPA v9.6 Release Notes

**Release Date:** 2026-12-10
**Release Directory:** `/project/k10018/gspa-v3/gspa-v9.6/release/`
**Basis:** Dual-approved [GSPA_v96_STAGE_B_REPORT.md](file:///mnt/data2/leechuck/gspa/gspa-nesy/docs/GSPA_v96_STAGE_B_REPORT.md) (`94294b1b…`), Stage C Plan Rev 2 (`0e2228e0…`), independent blind evaluations (`c1_riboswitch_tiers`, `c3_systems_catalog`, `c4_domain_chop_60k`), and final release review `c8-v96-release`.

---

## 1. What GSPA v9.6 Ships (Non-Destructive Two-Layer Design)

GSPA v9.6 preserves **Layer A (`v9.5.1` main GO catalog) completely unchanged** and adds **four typed, non-destructive Layer B side tables** plus a **boolean-only family presence index**. Zero GO probabilities in `v9.5.1` are modified, and zero scores are blended across pillars.

| Table (`release/`) | Rows | Unique Families | Shown by Default (`default_display = true`) | SHA-256 Prefix |
|---|---:|---:|---:|---|
| **Layer A (`v9.5.1` main GO catalog)** | `140,259,504` catalog seqs (`140,259,530` xwalk rows; `477,050` genomes; `1.47B` proteins) | — | Unchanged (`0` GO probs altered) | Archived `gspa-v9.5.1.tar` (`ce765e96…`) |
| `v96_layerB_chemistry_class_ec3.parquet` | `1,201,033` | `1,201,033` | `1,006,328` rows (`1,006,328` fams) | `6110854b…` |
| `v96_layerB_exact_ec4_fold_only.parquet` | `746,555` | `746,555` | `541,381` rows (`541,381` fams) | `dd9c1d0b…` |
| `v96_layerB_systems_operon.parquet` | `181,539` | `158,752` | `48,012` rows (`40,701` fams) | `f366b038…` |
| `v96_layerB_riboswitch_207k.parquet` | `283,105` | `238,086` | **`0`** (all hidden & unverified) | `28884952…` |
| `v96_layerB_summary_by_family.parquet` | `1,562,414` | `1,562,414` | `1,052,329` fams w/ `>= 1` default-display call | `7bf4b102…` |

---

## 2. Per-Table Rules, Blind Measured Performance, & Mandatory Caveats

### 2.1 Layer B-1: Structure 3-Digit Enzyme Class (`v96_layerB_chemistry_class_ec3.parquet`)
Built directly from frozen Stage B Step 4E-1 (`321d087f…`) with zero altered scores or calls, adding `display_tier`, `default_display`, and `supplier_evidence_class`.

**Measured blind accuracy is quoted PER SCORE BAND ONLY (never a single pooled number)** because `31%` of catalog rows sit below `15%` sequence identity against `~4%` of scored hidden calls (`score_requests/b2_chem_recal/result.md` & `score_requests/b4e1_struct_ec_catalog/result.md`):

| `display_tier` | `score` Range | Catalog Rows (Reviewed / `catalog_t1prok`) | `default_display` | Blind Hidden Accuracy (Strict / Lenient) |
|---|---|---:|---|---|
| `HIGH_CONFIDENCE` | `>= 0.80` | `567,028` (`506,526` / `60,502`) | `true` | `>= 0.80`: `0.874–0.877` / `0.923` (`>= 0.90`: `0.896–0.899` / `0.945–0.946`) |
| `MODERATE_CONFIDENCE` | `0.50 <= score < 0.80` | `439,300` (`431,622` / `7,678`) | `true` | `0.7–0.8`: `0.729 / 0.770` (`n=1,102`); `0.6–0.7`: `0.613 / 0.638` (`n=478`); `0.5–0.6`: `0.511 / 0.526` (`n=272`) |
| `LOW_CONFIDENCE_HIDDEN_DEFAULT` | `< 0.50` | `194,705` (`193,959` / `746`) | `false` | `0.314–0.346` strict |

**Caveats:**
- `68,926` rows from catalog-family donors (`supplier_type == 'catalog_t1prok'`) are tagged `supplier_evidence_class = 'PROFILE_LABEL_AGREEMENT_NOT_FOLD'` (reflecting profile-to-profile agreement rather than independent fold-to-reviewed-protein transfer); the remaining `1,132,107` rows are tagged `'REVIEWED_SWISSPROT_FOLD'`.
- Approximately `1.13M` unlabelled catalog rows have **no measured error**. On hidden families distant from any same-EC reference (`far_all`), blind strict accuracy reads `0.42–0.72` against a `0.85` mean model score.
- `37,589` families from the `115,902`-family evaluation banlist appear unflagged as target rows (not a leak: `0` banned families are used as suppliers or anchors; their calls are ordinary predictions from non-banned donors).
- `237` rows (`0.020%`) overlap `v8.1`/`v9.5.1` AntiFam entries (preserved unchanged from frozen Step 4E-1).

### 2.2 Layer B-2: Structure 4-Digit Exact Activity (`v96_layerB_exact_ec4_fold_only.parquet`)
Built directly from frozen Stage B Step 4E-1 (`c19e23b4…`). **Contains NO probability or score column.** Rows are stratified strictly by supplier, sequence identity band, and operon neighbourhood support (`score_requests/b4e1_struct_ec_catalog/result.md`; Step 1 blind chance = `0.005`):

| `display_tier` | Catalog Rows | `default_display` | Blind Hidden Accuracy (Strict, Two Hidden Lists) |
|---|---:|---|---|
| `TIER1_REVIEWED_GE30` | `151,957` | `true` | `0.795–0.818` |
| `TIER2_REVIEWED_15_30_WITH_NB` | `5,012` | `true` | `0.709–0.764` |
| `TIER2_CATALOG_GE15` (`PROFILE_LABEL_AGREEMENT_NOT_FOLD`) | `36,711` | `true` | Profile-label agreement (`>= 15%` id) |
| `TIER3_REVIEWED_15_30_NO_NB` | `347,701` | `true` | `0.637–0.640` |
| `EXPLORATORY_REVIEWED_LT15_WITH_NB` | `748` | `false` | `22/38` (small `n`) |
| `EXCLUDED_REVIEWED_LT15_NO_NB` | `190,394` | `false` | `0.256–0.306` (**NEVER offered as exact-activity**) |
| `EXPLORATORY_CATALOG_LT15` (`PROFILE_LABEL_AGREEMENT_NOT_FOLD`) | `14,032` | `false` | `18/23` and `22/26` (4-digit profile-label agreement, not fold) |

**Caveats:** `28,670` evaluation-banlist families appear unflagged as target rows (`0` banned families used as suppliers or anchors; not a leak); `148` rows (`0.020%`) overlap AntiFam entries (preserved unchanged from frozen Step 4E-1).

### 2.3 Layer B-3: Known Defence & Resistance Systems from Operons (`v96_layerB_systems_operon.parquet`)
Bit-for-bit identical to frozen Stage C Step C3 (`f366b038…`, Option B: exact frozen Step 4A `v2` non-banned anchors [`1,137,281`] and exact frozen Step 4A calibrator [`2e515961…`] unchanged after Step C3A dev testing showed zero gain from `gspa-v8.1/work/p1_dmnd_out/expert_*.tsv.gz`). Contains `181,539` rows across **`158,752`** distinct families (`158,039` Core + `713` RAK-PR; `0` AntiFam overlap; `0 / 115,902` banned anchor leaks; exact Step 4A blind regression match: `434/1,278` vs `54/5,000` at `>= 0.50`, `338/1,278` vs `16/5,000` at `>= 0.70`, `184/1,278` vs `3/5,000` at `>= 0.90`, max diff `0.0001`).

**Mandatory Wording & Interpretation Conditions (`score_requests/c3_systems_catalog/result.md` & `c_c3_systems_catalog/verdict.md`):**
1. **Shown rows restate existing profile hits (not newly discovered members):** Every row shown by default (`48,012` rows across `40,701` Core families, `raw_model_score_20pct_prior >= 0.70`) belongs to a family that **already has its own system profile hit (`HAS_OWN_PROFILE_HIT`)**. The shown statement therefore mostly restates what the sequence profile already says, corroborated by conserved operon context (`40,701 / 821,163 = 4.957%` vs `232 / 100,000 = 0.232%` on shuffled operon edges, `21.36×` enrichment; `49.82×` at `>= 0.90`). The `82.51%` `[82.14–82.88%]` top-1 match (`33,584 / 40,701`; `SAME_LABEL_NEIGHBOUR`: `84.13%`; `COOCCURRENCE_ONLY`: `79.69%`, Wilson 95% CIs) is **agreement with the family's own lenient profile label, not independent accuracy**. Do **not** describe shown rows as newly discovered system members.
2. **Potentially new members without a profile hit are hidden by default:** The table's potentially new information lies in the **`88,141`** distinct Core families without a profile hit (`NO_OWN_PROFILE_HIT`, plus `713` RAK-PR families across `209` with own hit and `504` without; note `c3_systems_catalog_audit.json` counted `1` Core no-hit family twice across shards as `88,142` / `158,040`). **All `NO_OWN_PROFILE_HIT` and RAK-PR rows are hidden (`default_display = false`, `precision_note = "precision not measured"`)** because real Core no-hit calls do **not** exceed catalog-scale expected false calls implied by Step 4A's decoy FPR at any threshold (`>= 0.50`: `88,141` real vs `74,486` shuffled vs `112,890` expected false; `>= 0.70`: `34,703` real vs `22,494` shuffled vs `33,449` expected false; `>= 0.90`: `5,216` real vs `3,219` shuffled vs `6,272` expected false; all intervals Wilson 95%).
3. **Display wording & precision limits:** Exact system type was right for only `0.56–0.58` of called hidden families across all cutoffs (`244/434 = 0.562` at `>= 0.50`, `197/338 = 0.583` at `>= 0.70`, `106/184 = 0.576` at `>= 0.90`). Keep `display_label = "likely member of a defence/resistance system, suggested type"` and `precision_note = "catalog precision not measured; detection rates from the blind test only"`. `raw_model_score_20pct_prior` is a 20%-prior model score, **not** a catalog posterior; never quote `0.89` or `0.96` for this table. The `0.70` display cutoff was chosen from the single earlier hidden score (`targets_systems.tsv`).
4. **Redacted evaluation rows & `Bakta_Expert` gap:** `2,433` called families belonging to the `115,902`-family evaluation banlist carry `own_profile_hit_status = 'REDACTED_EVAL_SET'`, `has_own_system_profile_hit = NULL`, `default_display = false` (own profile hits never read). `Bakta_Expert` systems are effectively uncovered (`0/134` on dev; `1/40` on hidden).

### 2.4 Layer B-4: Riboswitches & T-Boxes Across 207k DNA Genomes (`v96_layerB_riboswitch_207k.parquet`)
Built from frozen Stage C Step C1 (`52b9e92c…`) filtered strictly to `arm == 'real'` (`283,105` rows across `238,086` unique families; all 4 control arms excluded from the shipped table; `0` AntiFam; NO `go_id`; NO `tier` column).
- **Binding Step C1 blind verdict (`score_requests/c1_riboswitch_tiers/result.md`):** On the fresh hidden key excluding Stage B's first family-level proteins, only `70` unused families (`72` proteins) remained (`0/0` scorable pairs in Tier 1, `0/2` in Tier 2 — below the pre-registered `n >= 20` minimum). Both tiers are **INCONCLUSIVE** and treated as unvalidated (not evidence against the tiers; the fresh key was too small).
- **Shipped behaviour & unvalidated retained columns:** **100% (`283,105 / 283,105`) of rows ship strictly with `display_label = "element nearby, unverified"`, `default_display = false`, `c1_validation_status = "INCONCLUSIVE_UNVALIDATED_FRESH_KEY_N_LT_20"`, and NO tier labels.** Note explicitly that the retained columns **`score`, `passes_conservation_gate`, `median_rank`, and `n_lineages` are unvalidated** (the untested post-hoc tiers could be reconstructed from them, and `score` is a hand-set formula that did not separate right from wrong in Stage B). A non-blocking follow-up curated Swiss-Prot link table (`c1_members_vs_sprot.parquet`) is scheduled post-release for a potential future point release.

### 2.5 Family Summary Index (`v96_layerB_summary_by_family.parquet`)
Indexes all `1,562,414` unique families present in at least one Layer B table (`1,052,329` with at least one `default_display = true` call) using **boolean presence flags and integer pillar counts only** (`contains_blended_scores = false`).

---

## 3. Explicitly Excluded from GSPA v9.6 Release & Departures from Master Plan (`GSPA_v96_PLAN.md` Rev 4)

### 3.1 Excluded Pillars
1. **Multi-domain ESMFold EC3 fallback (`c4_domain_chop_60k`):** **NOT shipped in `release/`** per `score_requests/c4_domain_chop_60k/result.md`. Across the `50,412` newly segmented ESMFold structures (`19,221` unused `esmfold_ctrl`), `0 / 122` control families with a `>= 2`-domain fallback-only call had a hidden profile label (`0/0` real, `0/1` shuffled), so the mandatory blind check could not be performed (whole-protein accuracy on `105` well-characterised scorable control families was `101/105 = 0.962 [0.905–0.990]` vs `1/34` shuffled, an upper-end figure that does not generalize to the mostly short/low-pLDDT remaining structures). Kept frozen outside the release as a research side file at `/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c4_domain_chop_60k/` (`FROZEN.json` `8e5933d8…`, `c4_layerB_domain_chop_ec3_fallback.parquet` `65f18a4f…` [`1,250` rows, `1,030` families, `56` multi-class, `106` Step 3 families flagged for whole-protein 4-digit call overlap]).
2. **Lineage / envelope flags (`pilot3_taxon_flags`, `b4b_taxon_audit_v2`):** No truth key; Empty Quarter MAGs carry `>= 2` diderm markers at `72–88%` across all CheckM contamination bins including `< 1%`. Kept at `/project/.../stage_b_diagnostics/b4b_taxon_audit_v2/`.
3. **Structural veto score lowering (bidirectional GO table), riboswitch GO additions, 1-domain trimming & 4-digit domain chopping, predicted protein complexes (Step 4D, `9,957` pairs), ATB positional swaps, & live website (`planetary-web/`):** Excluded / untouched.

### 3.2 Explicit Departures from Master Plan (`GSPA_v96_PLAN.md` Rev 4)
1. **No integrated GO tables (neither additive nor score-lowering / bidirectional) built or scored in the release:** `v9.5.1` GO probabilities are left 100% untouched.
2. **No packaged code archive inside `release/`:** Exact reproducible code lives in git repository `/mnt/data2/leechuck/gspa` (`development/v3.0.0`), specifically commits `2bd66705`/`f2a01e90`/`64091d93` (Step C1), `e54de90d` (Step C2), `ed0bf064`/`be4922f6` (Step C3), `64091d93`/`9733ba65` (Step C4), and `e44332c7`/`6b814046` + the Stage C finalization commit (Step C5), alongside Stage B commits recorded in `GSPA_v96_STAGE_B_REPORT.md` (`5de0a638`).
3. **Release stored under `/project/k10018/gspa-v3/gspa-v9.6/release/`** (not `/scratch/`), per Robert's 2026-12-09 scratch-hygiene rule.
4. **Archived older releases (`v6.1`–`v9.5.1`, `25` tar archives under `/project/k10018/gspa-v3/scratch-archive-20261210/`):** Checked for presence and `.tar.sha256` sidecar readability only, **not** re-hashed end-to-end (zero whole archives unpacked; all `20` selectively extracted Stage C reference files were re-hashed against `.tar.index.tsv`).
5. **Other Stage C plan departures:** No catalog base-rate recalibration for Step C3 systems (`raw_model_score_20pct_prior` labelled explicitly + no-hit rows hidden); no blended concordance table (`v96_layerB_summary_by_family.parquet` is boolean flags only); RAK-PR & thermophile dossiers deferred; per-row error/GO metadata deferred (empirical per-band accuracy tables shipped here).

---

## 4. Verification, Compute, & Storage Hygiene
- **Verification & Checksums:** Complete SHA-256 manifest in `MANIFEST.sha256` and invariant verification in `v96_release_verification.json`.
- **Compute Accounting (`v96_compute_accounting.json`):** Live `sacct -S 2026-12-09` across all `v96_*` jobs (including failed/cancelled runs and the scorer's `6` `v96_sealed_*` key-building jobs = `0.221` node-hr): **`25.217` Shaheen `workq` node-hours**, `0.00` ORIX GPU-hours (`Stage A implementer: 1.996` + `Stage B implementer: 21.848` + `Stage C implementer: 1.153` + `Scorer sealed keys: 0.221` `workq` node-hr; exact `dtn` hours and total job count recorded in `v96_compute_accounting.json` at finalization time).
- **Scratch Hygiene (`v96_scratch_cleanup_audit.json`):** Implementer scratch under `/scratch/project/k10018/gspa-v3/gspa-v9.6/` holds only versioned scripts, `MOVED_TO.txt` pointers, and the finalization job log (`< 3 MiB` at finalization time; exact byte and file count recorded in `v96_scratch_cleanup_audit.json`); all prior Stage A/B/C logs are archived under `/project/k10018/gspa-v3/gspa-v9.6/logs/`; `eval/` and `eval_sealed/` untouched.
