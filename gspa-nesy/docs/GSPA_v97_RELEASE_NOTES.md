# GSPA v9.7 Release Notes

**Release Date:** 2026-12-12
**Release Directory:** `/project/k10018/gspa-v3/gspa-v9.7/release/`
**Prior Frozen Releases (100% Untouched & Checksum-Verified):**
- GSPA v9.6.1 (`/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/`, `MANIFEST.sha256` `3dacbfe8…`)
- GSPA v9.6 (`/project/k10018/gspa-v3/gspa-v9.6/release/`, `MANIFEST.sha256` `eb26416b…`)
- Layer A (`v9.5.1` main GO catalog): 100% unchanged (`0` GO probabilities altered; read-only archive reference `gspa-v9.5.1.tar` `ce765e96…`).

**Scientific Basis:** Dual-approved Context Round Report (`gspa-nesy/docs/GSPA_CONTEXT_ROUND_REPORT.md`, commit `cd164591`, `final/APPROVED_scorer_ctx.md`) and blind scoring of Stream S2 (`score_requests/ctx_s2/result.md`, including the 2026-12-12 own-profile-module addendum). Website (`planetary-web/`) is out of scope and untouched.

---

## 1. What Changed Between GSPA v9.6.1 and GSPA v9.7

GSPA v9.6.1 stays **100% frozen and untouched**. GSPA v9.7 adds **one new Layer B table** — KEGG-module pathway calls inferred from conserved neighbouring genes (`v97_layerB_pathway_region_kegg.parquet`) — built strictly from frozen Stream S2 (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet`, SHA-256 `e5e1c948…`) without altering any threshold, score, or tier rule, and updates the family-level Layer B summary index (`v97_layerB_summary_by_family.parquet`).

- **Layer A (`v9.5.1` main GO catalog):** 100% unchanged (`0` GO probabilities altered).
- **Four Layer B tables carried over bit-for-bit unchanged from v9.6.1 (exact same SHA-256s as `release_v9.6.1/MANIFEST.sha256`):**
  - `v96_layerB_chemistry_class_ec3.parquet` (`6110854b…`)
  - `v96_layerB_exact_ec4_fold_only.parquet` (`dd9c1d0b…`)
  - `v96_layerB_systems_operon.parquet` (`f366b038…`)
  - `v96_layerB_riboswitch_207k.parquet` (`1fb1f8e3…`)
- **Added in v9.7:**
  - `v97_layerB_pathway_region_kegg.parquet` (`9ba494ab…`): `2,772,676` rows across `1,268,425` unique non-banned families (`arm == 'real'`, `statement_kind == 'KEGG_MODULE'` ONLY; `0` GO_BP rows; `0` control-arm rows; `0` rows from any of the `165,902` banned evaluation families — `92,030` redacted S2 rows excluded).
  - **`149,594` families shown by default (`default_display = true`):** `100,496` Tier 1 (all strata: `E 9,220`, `F 31,395`, `G 29,424`, `P 30,457`, `R 0`) + `49,098` Tier 2 outside stratum `F` (`E 4,788`, `G 16,903`, `P 27,407`, `R 0`). All `20,029` Tier-2 stratum-`F` rows, all secondary ranks (`rank_for_fam > 1`), and all `T3` / `T4` / `SINGLE_GENUS` rows (`2,603,053` rows) are present with **`default_display = false`**.
- **Updated in v9.7:**
  - `v97_layerB_summary_by_family.parquet` (`63a2b2d0…`): outer union of `v96_layerB_summary_by_family.parquet` (`1,562,414` families) and `v97_layerB_pathway_region_kegg.parquet` (`1,268,425` families) = **`2,590,358` unique families**. All `8` individual v9.6.1 pillar flags match v9.6.1 identically; adds `has_layerB_pathway_region` and `has_layerB_pathway_default_display`, updating `n_layerB_pillars_present` (`1..5`) and `n_layerB_pillars_default_display` (`0..5`). Families with `>= 1` default-display Layer B call increase from `1,054,869` (v9.6.1) to **`1,174,218`** (**`+119,349` newly shown families via pathway alone**; `30,245` of the `149,594` shown pathway families overlap a prior v9.6.1 default-display call).

| Table (`release/`) | Rows | Unique Families | Shown by Default (`default_display = true`) | SHA-256 Prefix | Change vs v9.6.1 |
|---|---:|---:|---:|---|---|
| **Layer A (`v9.5.1` main GO catalog)** | `140,259,504` seqs (`477,050` genomes; `1.47B` proteins) | — | Unchanged (`0` GO probs altered) | `gspa-v9.5.1.tar` (`ce765e96…`) | Unchanged |
| `v96_layerB_chemistry_class_ec3.parquet` | `1,201,033` | `1,201,033` | `1,006,328` rows (`1,006,328` fams) | `6110854b…` | Bit-for-bit identical |
| `v96_layerB_exact_ec4_fold_only.parquet` | `746,555` | `746,555` | `541,381` rows (`541,381` fams) | `dd9c1d0b…` | Bit-for-bit identical |
| `v96_layerB_systems_operon.parquet` | `181,539` | `158,752` | `48,012` rows (`40,701` fams) | `f366b038…` | Bit-for-bit identical |
| `v96_layerB_riboswitch_207k.parquet` | `283,105` | `238,086` | `4,084` rows (`3,877` fams) | `1fb1f8e3…` | Bit-for-bit identical |
| **`v97_layerB_pathway_region_kegg.parquet`** | **`2,772,676`** | **`1,268,425`** | **`149,594` rows (`149,594` fams)** (`tier1`: `100,496`; `tier2` excl. `F`: `49,098`) | **`9ba494ab…`** | **NEW (from frozen S2)** |
| **`v97_layerB_summary_by_family.parquet`** | **`2,590,358`** | **`2,590,358`** | **`1,174,218`** fams w/ `>= 1` shown call (`+119,349` vs v9.6.1) | **`63a2b2d0…`** | **Updated (5 pillars)** |

---

## 2. New Layer B-5 Pillar: Pathway from Genomic Region / Neighbourhood (`v97_layerB_pathway_region_kegg.parquet`)

### 2.1 Filtering, Display Rules & Exact Label Wording
Built directly from frozen Stream S2 (`s2_neighbours_process_predictions.parquet`, `e5e1c948…`), keeping strictly `arm == 'real'`, `statement_kind == 'KEGG_MODULE'`, and non-banned families (`fam_id NOT IN banlist_all_165902.parquet`, excluding all `92,030` redacted evaluation rows; `0` banned leaks; `0` GO_BP rows; `0` control-arm rows).

| `display_tier` | Inclusion Rule | Rows | Distinct Families | `default_display` | Exact `display_label` |
|---|---|---:|---:|---|---|
| `tier1` | `rank_for_fam == 1` & `T1_5PLUS_GE50PCT_GE3GEN` (all strata: `E, F, G, P, R`) | **`100,496`** | **`100,496`** | **`true`** | `"pathway from genomic region / neighbourhood; 265 of 318 hidden families right in blind test (agreement with curated annotation, not experimental confirmation)"` |
| `tier2` | `rank_for_fam == 1` & `T2_4PLUS_GE35PCT_GE2GEN` & `stratum != 'F'` (`E, G, P, R`) | **`49,098`** | **`49,098`** | **`true`** | `"pathway from genomic region / neighbourhood; 115 of 170 hidden families right in blind test (agreement with curated annotation, not experimental confirmation)"` |
| `tier2_stratum_F_hidden` | `rank_for_fam == 1` & `T2_4PLUS_GE35PCT_GE2GEN` & `stratum == 'F'` | `20,029` | `20,029` | `false` | `"pathway from genomic region / neighbourhood, weak (stratum F tier 2: 5 of 11 hidden families in blind test; hidden by default)"` |
| `weak_or_secondary_hidden` | `rank_for_fam > 1` OR `T3` / `T4` / `SINGLE_GENUS_EXCLUDED_FROM_HEADLINE` | `2,603,053` | `1,216,581` *(recounted from parquet)* | `false` | `"pathway from genomic region / neighbourhood, weak"` |

*(`module_name` completeness note: `kegg_list_module.tsv` lists `583` pathway modules whereas the calls span `849` KEGG module IDs, because `266` additional module IDs—including structural-complex/legacy IDs such as `M00178`, `M00179`, and `M00360`—originate from `eggnog_mod` and are absent from `kegg_list_module.tsv`. Consequently, `module_name` is empty `""` on `868,304 / 2,772,676` [`31.3%`] rows, including `55,229 / 149,594` [`36.9%`] default-display calls; the canonical `Mxxxxx` identifier in `statement` is populated on 100% of rows.)*

**Exact per-stratum breakdown of rank-1 calls (non-banned catalog, from `v97_release_verification.json`):**

| Tier (`rank_for_fam == 1`) | `E` | `F` | `G` | `P` | `R` | Total | Shown by Default? |
|---|---:|---:|---:|---:|---:|---:|---|
| `T1_5PLUS_GE50PCT_GE3GEN` | `9,220` | `31,395` | `29,424` | `30,457` | `0` | **`100,496`** | Yes (all strata) |
| `T2_4PLUS_GE35PCT_GE2GEN` | `4,788` | `20,029` *(hidden)* | `16,903` | `27,407` | `0` | **`69,127`** (`49,098` shown) | Yes for `E, G, P, R`; **No for `F`** |
| `T3_2TO3_GE2GEN` | `19,253` | `80,520` | `65,294` | `137,687` | `0` | `302,754` | No (`weak`) |
| `T4_LOW_2NEIGHBORS_GE2GEN` | `5,843` | `31,900` | `25,551` | `80,780` | `2` | `144,076` | No (`weak`) |
| `T4_SINGLE_NEIGHBOR_GE3GEN` | `31,916` | `120,926` | `91,491` | `267,501` | `11` | `511,845` | No (`weak`) |
| `SINGLE_GENUS_EXCLUDED_FROM_HEADLINE` | `1,875` | `14,689` | `9,506` | `114,048` | `9` | `140,127` | No (`weak`) |

### 2.2 Blind Validation Summary (`score_requests/ctx_s2/result.md`, Scored Once on `targets_ctx.tsv`)
Truth: KEGG modules of the hidden KO (`3,146` KOs have a module; `6,321` scorable hidden families: `5,525 P`, `461 G`, `335 F`; `384` distinct true modules, most common `2.8%`). **Stratum coverage of the blind test:** `targets_ctx.tsv` contained **no stratum-`E` and no stratum-`R` families** (`P`, `G`, and `F` only); accordingly, the `14,008` default-display stratum-`E` families (`9,220` Tier 1 and `4,788` Tier 2; `0` stratum-`R` families are shown by default) carry the `"265 of 318"` / `"115 of 170"` labels **untested for stratum `E`**. Top-ranked KEGG-module call per family; right = called module is one of the family's true modules.

- **Headline blind accuracy & calibration (Rule 9 met):**
  - **Tier 1 (`T1_5PLUS_GE50PCT_GE3GEN`):** **`265 / 318 (83.3%)`** right (`16.7%` observed error vs `17.3%` stated dev error; `82` distinct modules, most frequent `17%`; **`217 / 268 = 81%`** when no supporting neighbour shares a profile with the target; `228 / 280 = 81%` when no neighbour has the target's KO). Per stratum: **`P 156/188 (83.0%)`**, **`G 72/83 (86.7%)`**, **`F 37/47 (78.7%)`**. Reach: `318 / 6,321 (5.0%)` scorable hidden families (`500` incl. unscorable; `83` decoys).
  - **Tier 2 (`T2_4PLUS_GE35PCT_GE2GEN`):** **`115 / 170 (67.6%)`** right (`32.4%` observed error vs `32.6%` stated dev error; **`92 / 146 = 63%`** with no shared-profile neighbour; `100 / 154 = 65%` with no same-KO neighbour). Per stratum: **`P 85/123 (69.1%)`**, **`G 25/36 (69.4%)`**, **`F 5/11 (45.5%)`** — stratum `F` Tier 2 stays hidden by default (`default_display = false`) because its blind accuracy was `5/11`.
  - **Hidden weak tiers:** Tier 3 `302/538 (56.1%, 43.9% obs vs 39.5% stated)`, Tier 4 `328/757 (43.3%, 56.7% obs vs 59.5% stated)`, single-genus `97/173 (56.1%, 43.9% obs vs 42.2% stated)`.
- **Controls (Rule 4 — genomic region, NOT gene order):**
  - **Gene order shuffled within contig (`contig_scrambled`):** Tier 1 `73/82 (89%)`, Tier 2 `38/64 (59%)` on hidden families (`35%` of Tier-1 and `51%` of Tier-2 catalog calls retained). What drives accuracy is the set of genes on the same stretch of DNA (conserved adjacency mainly adds reach). All wording strictly uses **"pathway from genomic region / neighbourhood"** — never "conserved gene order" or "operon".
  - **Shuffled across genome (`genome_scrambled`):** **`0`** Tier-1 and **`0`** Tier-2 calls on hidden families (`1/112` T3, `1/80` T4; `387` T1 and `2,700` T2 across all S2 rows including hidden-list families, or **`364` T1 and `2,577` T2** excluding hidden-list families).
  - **Labels permuted (`label_permuted`):** **`0`** Tier-1 and **`0`** Tier-2 calls on hidden families (`0/49` T3, `5/1,047` T4; `0` T1 and `31` T2 across all S2 rows including hidden-list families, or **`0` T1 and `30` T2** excluding hidden-list families).

### 2.3 Novelty Beyond Own Profile Labels (`own_profile_module` Column, Exact Match to Scorer Addendum)
Every row carries `own_profile_module` (`none_no_orthology_label`, `none_label_without_module`, `same`, `different`) computed strictly on non-banned families from their own KO profile hits mapped through `kegg_link_ko_module.tsv` using rebuilt scratch table `fam_own_ko_modules_nonbanned.parquet` (SHA-256 `65aaae53bc30e7518a88d6982f991c73df203f83d2d683d955fb02481d598d31`, built by `p_sh01_rebuild_donors.py`, commit `70e2b947`; `0` banned families read), reproducing the scorer's independent addendum counts down to the single family:

| `own_profile_module` (Rank-1 Non-Banned Catalog) | Tier 1 (`default_display = true`) | Tier 2 All (`rank == 1`) | Tier 2 Shown (`stratum != 'F'`) |
|---|---:|---:|---:|
| `none_no_orthology_label` (no KO profile hit) | `63,748` | `46,705` | `30,136` |
| `none_label_without_module` (KO hit has no KEGG module) | `20,756` | `13,845` | `11,279` |
| **No KEGG module of their own (new information)** | **`84,504 (84.1%)`** | **`60,550 (87.6%)`** | **`41,415 (84.4%)`** |
| `same` (own KO module matches called module) | `14,000` | `6,697` | `6,151` |
| `different` (own KO module differs from called module) | `1,992` | `1,880` | `1,532` |
| **Total** | **`100,496`** | **`69,127`** | **`49,098`** |

*(Where a family has its own KO-mapped module, the genomic-region call agrees in `14,000 / 15,992 (87.5%)` at Tier 1 and `6,697 / 8,577 (78.1%)` at Tier 2. Of the `149,594` default-display pathway families, `125,919` [`84.2%`] have no KEGG module of their own.)*

### 2.4 Mandatory Scope & Interpretation Caveats
1. **Agreement with curated annotation, NOT experimental confirmation:** All blind-test numbers measure agreement with curated KEGG modules derived from orthology assignments, not lab confirmation.
2. **Genomic region / neighbourhood, NOT gene order or operon:** Because shuffling gene order within contigs keeps high accuracy (`73/82 = 89%` at Tier 1) while reducing reach to ~25–35%, do not describe these calls as "conserved gene order" or "operon".
3. **Small reach (`5.0%` of scorable hidden families at Tier 1; `7.7%` at Tier 1+2) & untested stratum `E`:** Neighbourhood pathway calls cover a compact fraction of catalog families where `>= 4–5` labelled neighbours co-occur across `>= 2–3` independent genera. Because `targets_ctx.tsv` held `P`, `G`, and `F` families only, accuracy was not measured on stratum `E` (`14,008` shown families: `9,220` Tier 1, `4,788` Tier 2) or stratum `R` (`0` shown).
4. **Incomplete `module_name` lookup (`31.3%` of all rows / `36.9%` of shown calls empty):** `kegg_list_module.tsv` covers `583` of the `849` KEGG module IDs occurring in `statement`; `266` module IDs (including `M00178`, `M00179`, `M00360`) have `module_name = ""`. Join externally on `statement` (`Mxxxxx`) if human-readable names are required for those `266` IDs.
5. **Excluded items:** Stream S2 `GO_BP` predictions were unscored on the hidden key and are **excluded** (`0` rows). Control arms (`contig_scrambled`, `genome_scrambled`, `label_permuted`) and all `165,902` banned evaluation families are **excluded** from `v97_layerB_pathway_region_kegg.parquet` (`0` rows; `0` AntiFam). *(In `v97_layerB_summary_by_family.parquet`, `47,117` eval-banlist families appear solely because they were carried over unchanged from v9.6.1's EC3/EC4/systems/riboswitch tables; `0` of them have any pathway flag.)* Context-round Streams S1 (negative), S3 (exact type unreliable), S4 (observed errors `32%`/`40%` failed Rule 9; *E. coli* only), S5 (habitat associations, not function; enzyme arm untestable), S6 (untestable), and S7 (unmeasurable benefit on held-out proteins) are **excluded** from v9.7.

---

## 3. Overlap with v9.6.1 Layer B & Updated Family Summary Index (`v97_layerB_summary_by_family.parquet`)

All four v9.6.1 Layer B tables (`v96_layerB_chemistry_class_ec3.parquet`, `v96_layerB_exact_ec4_fold_only.parquet`, `v96_layerB_systems_operon.parquet`, `v96_layerB_riboswitch_207k.parquet`) are carried over bit-for-bit identically; all scope caveats, score-band accuracy tables, and display rules from `release_v9.6.1/RELEASE_NOTES.md` remain in full force.

- **`v97_layerB_summary_by_family.parquet` (`63a2b2d0…`, `2,590,358` families, boolean/integer flags only — zero blended scores):**
  - **v9.6.1 families with `>= 1` default-display call:** `1,054,869`
  - **v9.7 families with `>= 1` default-display call:** **`1,174,218`** (**`+119,349` newly shown families via pathway alone**)
  - **Overlap of the `149,594` default-display pathway families with v9.6.1:** `41,226` appear anywhere in v9.6.1 Layer B; `30,245` (`20.2%`) already carry a v9.6.1 default-display call (`29,219` EC3, `20,791` EC4, `889` riboswitch, `308` systems); **`119,349` (`79.8%`) are brand-new to Layer B default display**.
  - **`n_layerB_pillars_present` distribution (`1..5`):** `1: 1,741,528`, `2: 694,481`, `3: 135,317`, `4: 18,750`, `5: 282`.
  - **`n_layerB_pillars_default_display` distribution (`0..5`):** `0: 1,416,140`, `1: 630,652`, `2: 519,891`, `3: 23,255`, `4: 418`, `5: 2`.

---

## 4. Provenance, Verification & Checksums
- **Verification JSON:** `/project/k10018/gspa-v3/gspa-v9.7/release/v97_release_verification.json`
- **Own-label input provenance:** Rebuilt non-banned profile table `fam_own_ko_modules_nonbanned.parquet` (`SHA-256 65aaae53bc30e7518a88d6982f991c73df203f83d2d683d955fb02481d598d31`, generated on Shaheen scratch by `p_sh01_rebuild_donors.py`, commit `70e2b947`, strictly anti-joined against `banlist_all_165902.parquet`, matching the scorer's independent counts on every cell).
- **SHA-256 Manifest & Log Packing:** Written and self-verified by `v97_build_release.py --finalize-notes` in `/project/k10018/gspa-v3/gspa-v9.7/release/MANIFEST.sha256` (referencing frozen `release_v9.6.1/MANIFEST.sha256` `3dacbfe8…`, frozen S2 `e5e1c948…`, and all read-only archive sidecars; `v97_w1_*` logs packed under `/project/k10018/gspa-v3/gspa-v9.7/logs/`).
- **Reproducible code:** `/mnt/data2/leechuck/gspa` (`development/v3.0.0`), script `gspa-nesy/scripts/v97_paper/v97_build_release.py` (build commit `083f58e2`, Shaheen `dtn` build job `16618742`, `110.7s`, zero scratch intermediates).
