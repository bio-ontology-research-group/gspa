# GSPA v9.6.1 Point Release Notes

**Release Date:** 2026-12-10
**Release Directory:** `/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/`
**Prior Release (Frozen & Untouched):** GSPA v9.6 (`/project/k10018/gspa-v3/gspa-v9.6/release/`, `MANIFEST.sha256` `eb26416b…`, dual-approved report `GSPA_v96_STAGE_C_REPORT.md` `9339f919…`)
**Basis for Point Release:** Robert Hoehndorf's 2026-12-10 decision (`STATUS_scorer.md`) following the independent second blind test of the frozen riboswitch tiers on curated Swiss-Prot annotation (`score_requests/c1_members_vs_sprot/result.md`; label-free hit table `c1_members_vs_sprot.parquet` `d6a74940…`), plus the label-honesty exclusion of the five weak ligand classes required after the first recount (`score_requests/v961_release/result.md`).

---

## 1. What Changed Between GSPA v9.6 and GSPA v9.6.1

GSPA v9.6 stays **100% frozen and untouched**. GSPA v9.6.1 is a narrow point release in a separate folder (`release_v9.6.1/`) that makes **only one scientific change**: showing the pre-registered `tier1` and `tier2` `arm == 'real'` riboswitch/T-box calls **outside the five weak ligand classes** by default under two distinct curated-annotation agreement labels (**`4,084` rows across `3,877` distinct families**: `956` `tier1` rows / `916` families, `3,128` `tier2` rows / `3,032` families, `71` overlap), while hiding the **`3,097` rows (`346` `tier1` + `2,751` `tier2`)** of the five weak classes (`cobalamin`, `c-di-GMP`, `guanidine`, `c-di-AMP`, `NiCo`) with their own per-class `K/N` labels, and updating the riboswitch display-dependent columns of the family index.

- **Layer A (`v9.5.1` main GO catalog):** 100% unchanged (`0` GO probabilities altered; read-only archive reference `gspa-v9.5.1.tar` `ce765e96…`).
- **Three Layer B tables carried over bit-for-bit unchanged from v9.6 (exact same SHA-256s):**
  - `v96_layerB_chemistry_class_ec3.parquet` (`6110854b…`)
  - `v96_layerB_exact_ec4_fold_only.parquet` (`dd9c1d0b…`)
  - `v96_layerB_systems_operon.parquet` (`f366b038…`)
- **Updated in v9.6.1:**
  - `v96_layerB_riboswitch_207k.parquet` (`1fb1f8e3…`): exact same `283,105` `arm == 'real'` rows (`20` frozen 4E-2 data columns bit-for-bit identical to v9.6; NO threshold, tier rule, or row changes; `display_tier` matches frozen `c1_riboswitch_tiers.parquet` row for row; NO `go_id`); only display flag, label, and status columns updated.
  - `v96_layerB_summary_by_family.parquet` (`4071492d…`): exact same `1,562,414` families and `8` unchanged non-riboswitch-display columns (bit-for-bit identical to v9.6); updated only `has_layerB_riboswitch_unverified` (`235,309` families with `>= 1` hidden riboswitch row), added `has_layerB_riboswitch_default_display` (`3,877` families with `>= 1` shown riboswitch row), and updated `n_layerB_pillars_default_display` (`1,054,869` families with `>= 1` default-display call vs `1,052,329` in v9.6 = `+2,540` newly shown families via riboswitch alone).

| Table (`release_v9.6.1/`) | Rows | Unique Families | Shown by Default (`default_display = true`) | SHA-256 Prefix | Change vs v9.6 |
|---|---:|---:|---:|---|---|
| **Layer A (`v9.5.1` main GO catalog)** | `140,259,504` catalog seqs (`477,050` genomes; `1.47B` proteins) | — | Unchanged (`0` GO probs altered) | `gspa-v9.5.1.tar` (`ce765e96…`) | Unchanged |
| `v96_layerB_chemistry_class_ec3.parquet` | `1,201,033` | `1,201,033` | `1,006,328` rows (`1,006,328` fams) | `6110854b…` | Bit-for-bit identical |
| `v96_layerB_exact_ec4_fold_only.parquet` | `746,555` | `746,555` | `541,381` rows (`541,381` fams) | `dd9c1d0b…` | Bit-for-bit identical |
| `v96_layerB_systems_operon.parquet` | `181,539` | `158,752` | `48,012` rows (`40,701` fams) | `f366b038…` | Bit-for-bit identical |
| `v96_layerB_riboswitch_207k.parquet` | `283,105` | `238,086` | **`4,084` rows (`3,877` fams)** (`tier1`: `956`/`916`; `tier2`: `3,128`/`3,032`) | `1fb1f8e3…` | Display flag & labels updated (`20` base cols identical) |
| `v96_layerB_summary_by_family.parquet` | `1,562,414` | `1,562,414` | **`1,054,869`** fams w/ `>= 1` default-display call (`+2,540` vs v9.6) | `4071492d…` | Riboswitch display flags updated (`8` other cols identical) |

---

## 2. Layer B-4 Update: Riboswitches & T-Boxes (`v96_layerB_riboswitch_207k.parquet`)

Built directly from frozen `c1_riboswitch_tiers.parquet` (`52b9e92c…`) filtered strictly to `arm == 'real'` (`283,105` rows across `238,086` unique families; all `4` control arms excluded; `0` AntiFam; NO `go_id`). All `20` frozen 4E-2 data columns are bit-for-bit identical to v9.6 (`28884952…`), and `display_tier` (`tier1`: `1,302` rows / `1,245` fams; `tier2`: `5,879` rows / `5,469` fams; `unverified`: `275,924` rows / `233,442` fams) is unchanged from frozen `c1_riboswitch_tiers.parquet`.

### 2.1 Shipped Display Tiers, Post-Hoc Weak-Class Exclusion, & Exact Label Wording
**Post-hoc weak-class exclusion (decided after seeing per-class results on the same blind key, towards showing less):** After the blind test showed that five weak ligand classes (`cobalamin 28/91`, `c-di-GMP 10/35`, `guanidine 8/23`, `c-di-AMP 9/21`, `NiCo 0/4`) had a **pooled** curated-annotation agreement of **`55/174 = 0.316`** (the pooled figure lies below both tier-wide chance marks `0.475` and `0.367`; note that no per-class chance baseline or confidence interval was computed, and `c-di-AMP` alone is `9/21 = 0.429`, above the Tier 2 tier-wide chance mark `0.367`) while accounting for `3,097 / 7,181` (`43.1%`) of `tier1` + `tier2` rows, all `3,097` rows in those five classes (`346` in `tier1` + `2,751` in `tier2`, `2,708` distinct families) were set to **`default_display = false`** with each class's own blind-test `K/N` label, leaving `display_tier` unchanged. The `c1_validation_status` value `"WEAK_CLASS_POSTHOC_HIDDEN_BELOW_CHANCE"` on those rows refers strictly to that **pooled** `55/174 = 0.316` figure, not to each individual class. All remaining `4,084` `tier1`/`tier2` rows keep the original tier-wide `0.842` / `0.679` labels **without recomputing a higher post-hoc figure** after removing the weak classes.

| Subset (`display_tier`) | Rows (`real`) | Distinct Families | `default_display` | Exact `display_label` |
|---|---:|---:|---|---|
| `tier1` (excluding 5 weak classes) | **`956`** | **`916`** | **`true`** | `"tier 1: ligand class agrees with curated annotation in blind test (353/419 pairs; 0.842 [0.804-0.876])"` |
| `tier2` (excluding 5 weak classes) | **`3,128`** | **`3,032`** | **`true`** | `"tier 2: ligand class agrees with curated annotation in blind test (444/654 pairs; 0.679 [0.642-0.715])"` |
| `tier1` + `tier2` in 5 weak classes (post-hoc hidden) | `3,097` (`346` T1 + `2,751` T2) | `2,708` | `false` | `"element nearby; ligand class agreed with curated annotation in only K/N blind-test families of this class"` (`K/N` per class below) |
| `unverified` | `275,924` | `233,442` | `false` | `"element nearby, unverified"` |

*(Overlap counts after weak-class exclusion: `71` families appear in both shown `tier1` and shown `tier2`, yielding **`4,084` shown rows across `3,877` distinct families**; `279,021` hidden rows span `235,309` distinct families; `1,100` families carry both a shown and a hidden row, while `2,777` families carry shown rows only; union = `238,086` unique families, identical to v9.6.)*

**Exact 16-model assignment for the five post-hoc hidden weak classes (matching the scorer's blind-evaluation map verbatim):**

| Weak Class | Blind `K/N` | Rfam Models (`rna_model`) | `tier1` Rows | `tier2` Rows | Total Hidden |
|---|---|---|---:|---:|---:|
| `cobalamin` | `28/91` | `RF00174` (`202` T1 / `1,270` T2), `RF01482` (`5` / `67`), `RF01689` (`2` / `54`) | `209` | `1,391` | `1,600` |
| `c-di-GMP` | `10/35` | `RF01051` (`20` / `576`), `RF01786` (`2` / `19`), `RF03167` (`5` / `240`), `RF03168` (`0` / `3`), `RF03169` (`2` / `21`), `RF03170` (`0` / `2`) | `29` | `861` | `890` |
| `c-di-AMP` | `9/21` | `RF00379` (`64` / `357`) | `64` | `357` | `421` |
| `guanidine` | `8/23` | `RF00442` (`15` / `44`), `RF01068` (`12` / `29`), `RF01763` (`4` / `19`), `RF01764` (`DETOX_EFFLUX:azaaromatic`, `8` / `24`) | `39` | `116` | `155` |
| `NiCo` | `0/4` | `RF02683` (`5` / `26`), `RF03164` (`0` / `0`) | `5` | `26` | `31` |
| **Total (5 weak classes)** | **`55/174 = 0.316`** | **`16` Rfam models** | **`346`** | **`2,751`** | **`3,097`** |

*(Model-map note: `RF01764` carries `rna_class = "DETOX_EFFLUX:azaaromatic"` in the 4E-2 table and is grouped into `guanidine` in the scorer's evaluation map, accounting for all `32` rows [`8` `tier1` + `24` `tier2`] between name-only matching [`3,065`] and the scorer's exact `16`-model map [`3,097`].)*

### 2.2 Independent Blind Test Results (`score_requests/c1_members_vs_sprot/result.md` & `score_requests/c1_riboswitch_tiers/result.md`)
1. **First blind test (experimental-only annotations) was INCONCLUSIVE:** In `score_requests/c1_riboswitch_tiers/result.md`, after excluding the `5,972` families and `6,765` proteins already used in Stage B's first family-level score, only `70` unused families (`72` proteins) remained, giving **`0/0` scorable pairs in Tier 1 and `0/2` in Tier 2 (`2` scorable tier pairs total**, below the pre-registered `n >= 20` minimum). Experimental-only confirmation therefore remains **inconclusive**.
2. **Second blind test (agreement with curated UniProtKB/Swiss-Prot 2026_04 annotation — `score_requests/c1_members_vs_sprot/result.md`):**
   - **Key construction:** Label-free hit table `c1_members_vs_sprot.parquet` (`d6a74940…`, `2,262,352` rows across `34,921` families, all `rep90` members + reps searched against reviewed `UniProtKB/Swiss-Prot Release 2026_04` Bacteria + Archaea at `>= 90%` identity and `>= 90%` coverage both ways). Excluding all `5,972` families / `6,765` proteins from Stage B's first score and all `70` / `72` from the first fresh key (`4,017` excluded families present in the hit table) left an independent second key of **`25,217` families and `156,306` reviewed Swiss-Prot proteins** (`518` in v9.5 training; `94,622` with any ligand class).
   - **Pre-registered result across ALL classes before post-hoc weak-class hiding (unit: `(family, ligand-class)` pair; exact two-sided 95% Clopper-Pearson intervals; `PRE_REGISTRATION.md` section 3 unchanged):**

| Tier | `real` | `gene before` (`upstream_gene`) | `far gene` (`far_gene`) | Chance (97.5th pct, 500 draws) | Pre-Registered Verdict |
|---|---|---|---|---|---|
| **Tier 1** | **`353/419 = 0.842 [0.804–0.876]`** | `45/188 = 0.239 [0.180–0.307]` | `14/149 = 0.094 [0.052–0.153]` | `0.475` | **PASS** |
| **Tier 2** | **`444/654 = 0.679 [0.642–0.715]`** | `226/1,196 = 0.189 [0.167–0.212]` | `292/2,088 = 0.140 [0.125–0.155]` | `0.367` | **PASS** |
| **`unverified`** | `3,256/15,004 = 0.217 [0.210–0.224]` | `1,731/19,704 = 0.088` | `3,579/53,254 = 0.067` | `0.299` | Below chance (stays hidden) |

   - **Two separated labels:** Tier 1's lower 95% bound (`0.804`) lies wholly above Tier 2's upper 95% bound (`0.715`), satisfying `PRE_REGISTRATION.md` section 3.2 for two distinct display labels (`tier1` above `tier2`).
   - **Subgroup breakdown (for information, not used for verdict):**
     - **Proteins not in v9.5 training:** Tier 1 `350/414 = 0.845`; Tier 2 `442/650 = 0.680` (training overlap does not drive the result).
     - **T-box only:** Tier 1 `127/134 = 0.948`; Tier 2 `127/148 = 0.858`.
     - **Without T-box:** Tier 1 `226/285 = 0.793`; Tier 2 `317/506 = 0.626` (controls without T-box: `0.218 / 0.049` for Tier 1 and `0.153 / 0.071` for Tier 2).
     - **Five weak ligand classes (post-hoc hidden in v9.6.1):** `cobalamin 28/91`, `c-di-GMP 10/35`, `guanidine 8/23`, `c-di-AMP 9/21`, `NiCo 0/4` (pooled `55/174 = 0.316`).
     - **Strong ligand classes in Tier 1 + Tier 2:** `T-box 249/277`, `SAM 110/144`, `fluoride 58/71`, `TPP 49/56`, `purine 48/56`, `Moco 21/22`, `THF 13/13`.

### 2.3 Mandatory Scope & Interpretation Caveats (Read Before Using Tier 1 / Tier 2)
1. **Agreement with curated annotation, NOT lab proof:** The second blind test measures agreement with curated UniProtKB/Swiss-Prot annotation (mostly assigned by sequence similarity or curation rules), **not** experimental confirmation and **not** a lab-proven biochemical function. The experimental-only key stayed inconclusive (`2` scorable pairs).
2. **Covers ONLY families with a `>= 90%`-identical reviewed Swiss-Prot relative (`1,094 / 3,877` shown families; `1,313 / 6,570` all `tier1 ∪ tier2`):** Every scored family in the second key has at least one `rep90` member `>= 90%` identical (and `>= 90%` coverage both ways) to a reviewed Swiss-Prot prokaryotic protein. Across the **`3,877` shown families after weak-class exclusion**, only **`1,094` (`28.2%`)** have a `>= 90%` reviewed Swiss-Prot relative (`tier1` shown: `497 / 916` [`54.3%`]; `tier2` shown: `644 / 3,032` [`21.2%`]; across all `6,570` `tier1 ∪ tier2` families before hiding the five weak classes: `1,313 / 6,570` = `567 / 1,245` `tier1` and `819 / 5,469` `tier2`). The quoted `0.842` and `0.679` agreement rates were **not measured on the other `2,783` shown families (`71.8%`)** without a `>= 90%` Swiss-Prot relative.
3. **Post-hoc class hiding does not inflate the quoted tier scores:** Hiding the five weak classes (`3,097` rows) was decided after seeing per-class results on the same key (post hoc, strictly towards showing less). The remaining `4,084` shown rows retain the original pre-registered tier-wide figures (`353/419 = 0.842` and `444/654 = 0.679`) rather than recomputing higher post-hoc percentages.
4. **Retained `score` column remains unvalidated:** The numeric `score` column is a hand-set formula that did not separate right from wrong in Stage B; display tiers rely strictly on `passes_conservation_gate`, `median_rank <= 1.0`, and `n_lineages`.

---

## 3. Unchanged Layer B Tables (Carried Over Bit-for-Bit from GSPA v9.6)

All rules, blind accuracy tables, and caveats from `release/RELEASE_NOTES.md` (`ef3040bd…`) apply identically to the three unchanged tables:

### 3.1 Layer B-1: Structure 3-Digit Enzyme Class (`v96_layerB_chemistry_class_ec3.parquet`, `6110854b…`)
- `1,201,033` rows (`1,006,328` shown by default; `194,705` `< 0.50` hidden; `68,926` `catalog_t1prok` tagged `PROFILE_LABEL_AGREEMENT_NOT_FOLD`).
- Quote blind accuracy **per score band only** (never pooled `0.84`): `>= 0.80` (`567,028` rows): `0.874–0.877` strict / `0.923` lenient (`>= 0.90`: `0.896–0.899 / 0.945–0.946`); `0.7–0.8`: `0.729 / 0.770`; `0.6–0.7`: `0.613 / 0.638`; `0.5–0.6`: `0.511 / 0.526`; `< 0.50`: `0.314–0.346` strict (hidden). `~1.13M` unlabelled rows have no measured error (`far_all` strict `0.42–0.72` vs `0.85` mean model score); `37,589` eval-banlist target families appear unflagged (`0` banned suppliers/anchors; not a leak); `237` AntiFam overlaps.

### 3.2 Layer B-2: Structure 4-Digit Exact Activity (`v96_layerB_exact_ec4_fold_only.parquet`, `dd9c1d0b…`)
- `746,555` rows (**NO probability or score column**; `541,381` shown across `TIER1`–`TIER3`; `190,394` reviewed `< 15%` no-nb hidden as `EXCLUDED_REVIEWED_LT15_NO_NB`, blind `0.256–0.306`).
- Blind strict accuracy across two hidden lists (chance `0.005`): `TIER1_REVIEWED_GE30` (`151,957`): `0.795–0.818`; `TIER2_REVIEWED_15_30_WITH_NB` (`5,012`): `0.709–0.764`; `TIER2_CATALOG_GE15` (`36,711`): profile-label agreement (`>= 15%` id); `TIER3_REVIEWED_15_30_NO_NB` (`347,701`): `0.637–0.640`; `EXPLORATORY_REVIEWED_LT15_WITH_NB` (`748`, hidden): `22/38`; `EXPLORATORY_CATALOG_LT15` (`14,032`, hidden): `18/23` and `22/26` (4-digit profile-label agreement, not fold). `28,670` eval-banlist target families appear unflagged (`0` banned suppliers/anchors; not a leak); `148` AntiFam overlaps.

### 3.3 Layer B-3: Known Defence & Resistance Systems from Operons (`v96_layerB_systems_operon.parquet`, `f366b038…`)
- `181,539` rows across `158,752` distinct families (`158,039` Core + `713` RAK-PR; `0` AntiFam; `0/115,902` banned anchor leaks).
- **Shown rows (`48,012` rows / `40,701` Core families at `>= 0.70`) restate existing profile hits (`HAS_OWN_PROFILE_HIT`)** corroborated by operon context (`21.36×` over shuffled operon edges; `82.51%` own-label agreement, not independent accuracy) — do **not** describe them as newly discovered system members. All `88,141` distinct Core `NO_OWN_PROFILE_HIT` families, `713` RAK-PR families, and `2,433` `REDACTED_EVAL_SET` families stay hidden (`default_display = false`). Exact type was `0.56–0.58` across cutoffs -> keep `"likely member of a defence/resistance system, suggested type"`; never quote `0.89` or `0.96`.

### 3.4 Family Summary Index (`v96_layerB_summary_by_family.parquet`, `4071492d…`)
- Indexes all `1,562,414` families across Layer B using boolean flags and integer pillar counts only (`contains_blended_scores = false`). All `8` non-riboswitch-display columns (`fam_id`, `ec3`/`ec4`/`systems` flags, `n_layerB_pillars_present`) are bit-for-bit identical to v9.6.
- Updated columns:
  - `has_layerB_riboswitch_default_display`: `true` on **`3,877`** families (`>= 1` shown non-weak `tier1`/`tier2` riboswitch row).
  - `has_layerB_riboswitch_unverified`: `true` on **`235,309`** families (`>= 1` hidden `default_display = false` riboswitch row, i.e. `unverified` tier or post-hoc hidden weak class; union `has_layerB_riboswitch_default_display | has_layerB_riboswitch_unverified` equals the exact `238,086` riboswitch families in v9.6).
  - `n_layerB_pillars_default_display`: `0: 507,545`, `1: 521,007`, `2: 530,309`, `3: 3,550`, `4: 3` -> **`1,054,869`** families with `>= 1` default-display call (`+2,540` newly shown via riboswitch alone over v9.6's `1,052,329`).

---

## 4. Excluded Pillars, Provenance, & Verification
- **Still excluded from release (unchanged from v9.6):** `c4_domain_chop_60k` (`0/122` new control fallback families scorable — kept as frozen research side file outside release at `/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c4_domain_chop_60k/`); lineage/envelope flags (`pilot3_taxon_flags`, `b4b_taxon_audit_v2`); bidirectional structural veto score lowering; riboswitch GO additions; 1-domain/4-digit domain chopping; protein complexes (Step 4D); live website / `planetary-web/`.
- **Verification & Checksums:** Complete SHA-256 manifest in `release_v9.6.1/MANIFEST.sha256` (self-verified against every file in `release_v9.6.1/` and referencing frozen v9.6 `release/MANIFEST.sha256` `eb26416b…` plus all `25` read-only archive sidecars) and programmatic verification in `release_v9.6.1/v961_release_verification.json`.
- **Reproducible code:** `/mnt/data2/leechuck/gspa` (`development/v3.0.0`), script `gspa-nesy/scripts/v96/v961_build_release.py` (commit `13cc0fd6` + release-notes r2 commit), executed strictly on Shaheen `dtn` with zero scratch intermediates (`v961_*` logs packed under `/project/k10018/gspa-v3/gspa-v9.6/logs/`).
