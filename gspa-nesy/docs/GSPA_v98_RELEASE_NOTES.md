# GSPA v9.8 Release Candidate Notes

> **STATUS: RELEASE CANDIDATE ONLY — NOT THE PUBLIC RELEASE.**
> **GSPA v9.7 (`/project/k10018/gspa-v3/gspa-v9.7/release/`, `final/APPROVED_scorer_v97.md`) remains the approved release.**
> Building and freezing GSPA v9.8 as a **release candidate** for blind recount is authorised on file by the controller/scorer (`questions/paper_w1b_auth.answer.md`, 2026-12-12 22:10) on the strength of the Stream W3 blind score (`score_requests/paper_p3/result.md`). Making v9.8 the public release, switching `planetary-web/` to it, or citing its counts as "the release" in the manuscript is **not authorised** and remains Robert's open decision. Every reference below describes GSPA v9.8 strictly as a release candidate.

**Build Date:** 2026-12-12
**Release Candidate Directory:** `/project/k10018/gspa-v3/gspa-v9.8/release/`
**Prior Frozen Releases (100% Untouched & Checksum-Verified Before and After):**
- **GSPA v9.7 (current approved release):** `/project/k10018/gspa-v3/gspa-v9.7/release/` (`MANIFEST.sha256` `f5478eea…`)
- **GSPA v9.6.1:** `/project/k10018/gspa-v3/gspa-v9.6/release_v9.6.1/` (`MANIFEST.sha256` `3dacbfe8…`)
- **GSPA v9.6:** `/project/k10018/gspa-v3/gspa-v9.6/release/` (`MANIFEST.sha256` `eb26416b…`)
- **Layer A (`v9.5.1` main GO catalog):** 100% unchanged (`0` GO probabilities altered; read-only archive reference `gspa-v9.5.1.tar` `ce765e96…`).

**Scientific Basis:** Blind scoring of Stream W3 (`score_requests/paper_p3/result.md`), stream report (`results/paper_p3.md`), frozen Stream W3 archive (`/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder/p3_pass2_full_predictions.parquet`, SHA-256 `0686148d…`), and on-file controller authorization (`questions/paper_w1b_auth.answer.md`). Note that the v9.6 plan listed iterated propagation as a non-goal; this release candidate reverses that non-goal for the paper round only on the strength of the blind test, as foreseen by `PAPER_ROUND.md` Stream W3. Website (`planetary-web/`) is out of scope and untouched.

---

## 1. What Changed Between GSPA v9.7 (Approved Release) and GSPA v9.8 (Release Candidate)

GSPA v9.7 stays **100% frozen and untouched**. The GSPA v9.8 release candidate carries over **all five v9.7 Layer B data tables bit-for-bit identical** (including the first-pass pathway table `v97_layerB_pathway_region_kegg.parquet` — first-pass rows and counts stay 100% unchanged), adds **one new Layer B table** containing the blind-validated second-pass KEGG-module pathway calls strictly as **their own separate class** (`v98_layerB_pathway_region_kegg_pass2.parquet`), and updates the family summary index (`v98_layerB_summary_by_family.parquet`) by preserving all 13 v9.7 columns bit-for-bit identically and adding **6 new boolean flag columns only**.

- **Zero changes to any rule, threshold, score, or stated error** — and **zero refitting on the sealed result**.
- **Layer A (`v9.5.1` main GO catalog):** 100% unchanged (`0` GO probabilities altered).
- **Five Layer B data tables carried over bit-for-bit unchanged from v9.7 (exact same SHA-256s as `gspa-v9.7/release/MANIFEST.sha256`):**
  - `v96_layerB_chemistry_class_ec3.parquet` (`6110854b…`)
  - `v96_layerB_exact_ec4_fold_only.parquet` (`dd9c1d0b…`)
  - `v96_layerB_systems_operon.parquet` (`f366b038…`)
  - `v96_layerB_riboswitch_207k.parquet` (`1fb1f8e3…`)
  - `v97_layerB_pathway_region_kegg.parquet` (`9ba494ab…`) — **first-pass pathway counts unchanged!**
- **Added in the v9.8 release candidate:**
  - `v98_layerB_pathway_region_kegg_pass2.parquet` (`d3e06c92…`): **`378,054`** rows across **`378,054`** unique non-banned families (`arm == 'real'`, `statement_kind == 'KEGG_MODULE'`, `rank_for_fam == 1`, `pass2_transition IN ('pass2_only_new_to_T1T2', 'upgraded_T2_to_T1')`; `9,783` hidden-list/banned rows excluded; `0` banned leaks; `0` AntiFam leaks; `0` banned supporting neighbours; `0` duplicates; `463` distinct KEGG modules).
  - **`208,939` families shown by default (`default_display = true`):** `168,269` `pass2_new_tier1` + `40,670` `pass2_upgraded_tier2_to_tier1`. All **`169,115`** `pass2_new_tier2` rows are present with **`default_display = false`** (hidden by default because the unrefitted stated error in stratum `P` [`12.5%`] is contradicted by the blind result [`52 of 295 wrong`, `17.6%` observed error, 95% CI `13.7–22.4%`]).
- **Updated in the v9.8 release candidate:**
  - `v98_layerB_summary_by_family.parquet` (`970becbf…`): outer union of `v97_layerB_summary_by_family.parquet` (`2,590,358` families) and `v98_layerB_pathway_region_kegg_pass2.parquet` (`378,054` families) = **`2,676,743` unique families** (**`+86,385`** families brand-new to Layer B: `32,665` `pass2_new_tier1` + `53,720` `pass2_new_tier2`). All 13 v9.7 columns are verified **bit-for-bit identical** on all `2,590,358` v9.7 families (including `n_layerB_pillars_present` and `n_layerB_pillars_default_display`); adds 6 boolean second-pass flags only. Families with `has_any_layerB_default_display_incl_pass2 == true` total **`1,328,664`** (**`+154,446`** newly shown families over v9.7's `1,174,218`).

| Table (`gspa-v9.8/release/`) | Rows | Unique Families | Shown by Default (`default_display = true`) | SHA-256 Prefix | Change vs v9.7 |
|---|---:|---:|---:|---|---|
| **Layer A (`v9.5.1` main GO catalog)** | `140,259,504` seqs (`477,050` genomes; `1.47B` proteins) | — | Unchanged (`0` GO probs altered) | `gspa-v9.5.1.tar` (`ce765e96…`) | Unchanged |
| `v96_layerB_chemistry_class_ec3.parquet` | `1,201,033` | `1,201,033` | `1,006,328` rows (`1,006,328` fams) | `6110854b…` | Bit-for-bit identical |
| `v96_layerB_exact_ec4_fold_only.parquet` | `746,555` | `746,555` | `541,381` rows (`541,381` fams) | `dd9c1d0b…` | Bit-for-bit identical |
| `v96_layerB_systems_operon.parquet` | `181,539` | `158,752` | `48,012` rows (`40,701` fams) | `f366b038…` | Bit-for-bit identical |
| `v96_layerB_riboswitch_207k.parquet` | `283,105` | `238,086` | `4,084` rows (`3,877` fams) | `1fb1f8e3…` | Bit-for-bit identical |
| `v97_layerB_pathway_region_kegg.parquet` | `2,772,676` | `1,268,425` | `149,594` rows (`149,594` fams) | `9ba494ab…` | Bit-for-bit identical |
| **`v98_layerB_pathway_region_kegg_pass2.parquet`** | **`378,054`** | **`378,054`** | **`208,939` rows (`208,939` fams)** (`new_t1`: `168,269`; `upgraded`: `40,670`) | **`d3e06c92…`** | **NEW (from frozen W3)** |
| **`v98_layerB_summary_by_family.parquet`** | **`2,676,743`** | **`2,676,743`** | **`1,328,664`** fams (`has_any_layerB_default_display_incl_pass2`, `+154,446` vs v9.7) | **`970becbf…`** | **Updated (+6 bool flags only)** |

---

## 2. New Layer B Table: Second-Pass Pathway Calls (`v98_layerB_pathway_region_kegg_pass2.parquet`)

### 2.1 Filtering, Classes, Exact Stated Errors & Label Wording
Built directly from frozen Stream W3 (`p3_pass2_full_predictions.parquet`, `0686148d…`), where Pass 1's non-banned Tier-1 calls on unlabelled catalog families were combined with the non-banned curated KEGG-module donors and the exact frozen S2 neighbourhood rule was run once more without changing any rule or threshold. Filtered strictly to `arm == 'real'`, `statement_kind == 'KEGG_MODULE'`, `rank_for_fam == 1`, `fam_id NOT IN banlist_all_165902.parquet` (`9,783` hidden-list rows excluded; `0` banned leaks; `0` AntiFam; `0` banned supporting neighbours; `0` duplicates), and `pass2_transition IN ('pass2_only_new_to_T1T2', 'upgraded_T2_to_T1')`. Retained first-pass Tier 1/Tier 2 calls (`retained_T1_or_T2`) remain exclusively in `v97_layerB_pathway_region_kegg.parquet`.

| `pass2_class` | Inclusion Rule (from Frozen W3) | Rows (= Unique Fams) | Distinct Modules | `default_display` | Exact `display_label` |
|---|---|---:|---:|---|---|
| `pass2_new_tier1` | `pass2_transition == 'pass2_only_new_to_T1T2'` & `T1_5PLUS_GE50PCT_GE3GEN` | **`168,269`** | `413` | **`true`** | `"pathway from genomic region / neighbourhood (second pass, new tier 1); 344 of 389 hidden families right in blind test (agreement with curated annotation, not experimental confirmation)"` |
| `pass2_upgraded_tier2_to_tier1` | `pass2_transition == 'upgraded_T2_to_T1'` & `T1_5PLUS_GE50PCT_GE3GEN` | **`40,670`** | `426` | **`true`** | `"pathway from genomic region / neighbourhood (second pass, upgraded tier 2 to tier 1); 101 of 118 hidden families right in blind test (agreement with curated annotation, not experimental confirmation)"` |
| `pass2_new_tier2` | `pass2_transition == 'pass2_only_new_to_T1T2'` & `T2_4PLUS_GE35PCT_GE2GEN` | `169,115` | `454` | **`false`** | `"pathway from genomic region / neighbourhood (second pass, new tier 2; hidden by default: blind test 266 of 330 right, stated error in stratum P contradicted by blind result)"` |
| **Total** | — | **`378,054`** | **`463`** | **`208,939` shown / `169,115` hidden** | — |

**Exact per-stratum counts and frozen unrefitted `stated_error_dev` (from `v98_release_verification.json` — copied bit-for-bit from frozen `p3_pass2_full_predictions.parquet`):**

| `pass2_class` | `E` *(untested in blind set; pooled err)* | `F` | `G` | `P` | `R` *(untested; pooled err)* | Total | Shown by Default? |
|---|---:|---:|---:|---:|---:|---:|---|
| `pass2_new_tier1` | **`11,952`** (`0.1424`) | `39,909` (`0.1363`) | `30,446` (`0.1907`) | `85,962` (`0.0892`) | `0` | **`168,269`** | **Yes** |
| `pass2_upgraded_tier2_to_tier1` | **`3,222`** (`0.2070`) | **`11,113`** (`0.1844`) | `9,488` (`0.2438`) | `16,847` (`0.2097`) | `0` | **`40,670`** | **Yes** |
| `pass2_new_tier2` | `8,088` (`0.2627`) | `34,196` (`0.2643`) | `24,799` (`0.3779`) | `102,030` (`0.1250`*) | `2` (`0.2627`) | `169,115` | **No (hidden)** |

*\*In `pass2_new_tier2`, stratum `P` retains its unrefitted dev stated error `0.1250` (`12.5%`), which the blind test contradicts (`52 of 295 wrong`, `17.6%` observed error, 95% CI `13.7–22.4%`); all `169,115` `pass2_new_tier2` rows are hidden (`default_display = false`) and explicitly labelled. Stratum `E` has `11,952 + 3,222 = 15,174` shown families carrying pooled stated errors (`0.1424`, `0.2070`) that were **not in the blind test**. Stratum `R` has `0` shown rows (`2` hidden rows in `pass2_new_tier2`).*

*(`module_name` completeness & KEGG module scope note: `kegg_list_module.tsv` lists `583` pathway modules whereas the `463` modules in this table include structural-complex/legacy `Mxxxxx` IDs from `eggnog_mod` absent from `kegg_list_module.tsv`. Consequently, `module_name` is empty `""` on **`165,691 / 378,054` (`43.8%`)** rows — **`95,338 / 208,939` (`45.6%`)** default-display rows: `78,385 / 168,269` (`46.6%`) in `pass2_new_tier1`, `16,953 / 40,670` (`41.7%`) in `pass2_upgraded_tier2_to_tier1`, and `70,353 / 169,115` (`41.6%`) in `pass2_new_tier2`. The canonical `Mxxxxx` identifier in `statement` is populated on 100% of rows. The most frequent unnamed modules are structural/macromolecular complexes such as the bacterial ribosome (`M00178`, `26,094` rows) and transporter complexes; the generic `"pathway from genomic region / neighbourhood"` display label reflects KEGG module membership, which spans both pathways and structural complexes.)*

### 2.2 Overlap & Reconciliation with v9.7 First-Pass Pathway Calls (`pass1_statement`, `pass1_module_relation`, `pass1_default_display`)
Because `v97_layerB_pathway_region_kegg.parquet` stays bit-for-bit unchanged and second-pass calls live in their own separate table, **every row** of `v98_layerB_pathway_region_kegg_pass2.parquet` carries three explicit reconciliation columns joined read-only from `v97_layerB_pathway_region_kegg.parquet` (`rank_for_fam == 1`): `pass1_statement`, `pass1_module_relation` (`'none'`, `'same'`, `'different'`), and `pass1_default_display` (`bool`).

| `pass2_class` | Absent from v9.7 Pathway (`none`) | Hidden in v9.7, Same Module (`same`) | Hidden in v9.7, Different Module (`different`) | **Already Shown in v9.7, Same Module (`same`)** | **Already Shown in v9.7, Different Module (`different`)** | Total |
|---|---:|---:|---:|---:|---:|---:|
| `pass2_new_tier1` (`default_display = true`) | `37,614` | `108,035` | **`22,620`** | `0` | `0` | **`168,269`** |
| `pass2_upgraded_tier2_to_tier1` (`default_display = true`) | `0` | **`10,139`** *(stratum F)* | **`974`** *(stratum F)* | **`26,652`** *(E 2,877; G 8,427; P 15,348)* | **`2,905`** *(E 345; G 1,061; P 1,499)* | **`40,670`** |
| `pass2_new_tier2` (`default_display = false`) | `59,094` | `85,014` | `25,007` | `0` | `0` | `169,115` |

- **Dual-display overlap on `29,557` upgraded `E/G/P` families:** Of the `40,670` `pass2_upgraded_tier2_to_tier1` families, **`29,557`** (`E 3,222`, `G 9,488`, `P 16,847`) ALREADY have `default_display = true` as first-pass `tier2` (`"115 of 170"`, stated error `0.31–0.39`) in `v97_layerB_pathway_region_kegg.parquet`:
  - For **`26,652`** families (`pass1_default_display == true` & `pass1_module_relation == 'same'`), the **same KEGG module** appears in both tables with two distinct labels and two stated errors (first-pass tier 2 vs second-pass upgraded tier 1).
  - For **`2,905`** families (`pass1_default_display == true` & `pass1_module_relation == 'different'`), **two different KEGG modules** are shown across the two tables (`E 345`, `G 1,061`, `P 1,499`). Consumers must NOT silently merge these; use `pass1_statement`, `pass1_module_relation`, and `pass1_default_display` to reconcile or flag disagreements explicitly.
- **Stratum-`F` upgrades newly shown (`11,113` families):** The remaining **`11,113`** upgraded families are all in **stratum `F`** (`10,139` same module, `974` different module), where first-pass Tier 2 was **hidden in v9.7** (`tier2_stratum_F_hidden`, `pass1_default_display == false`) and **becomes shown** in the v9.8 release candidate. **Important:** the `118`-family blind test of upgrades (`101/118 = 85.6%`) has **no per-stratum figure**, so stratum-`F` upgrade accuracy was not separately measured in the blind test.
- **Hidden first-pass disagreements in `pass2_new_tier1`:** `0` `pass2_new_tier1` families were shown in v9.7's first-pass pathway table, but **`22,620`** (`E 1,740`, `F 6,240`, `G 5,258`, `P 9,382`) carried a different, hidden weak first-pass top module in v9.7.

### 2.3 Blind Validation Summary (`score_requests/paper_p3/result.md`, Scored Once on `targets_ctx.tsv`)
Truth: KEGG modules of the family's hidden orthology group (`6,321` scorable sealed families: `5,525 P`, `461 G`, `335 F`; **no stratum-`E` and no stratum-`R` families**). Top-ranked call per family; right = called module is one of the family's true modules. Intervals are 95% Wilson.

| Second-Pass Class (Full Labels, Real Arm) | Blind Right / Scored | Blind % (95% CI) | Stated Error (Dev) | Observed Blind Error | Release Candidate Display |
|---|---:|---:|---:|---:|---|
| **`new, tier 1`** (all strata; `F 24/29, G 27/31, P 293/329`) | **`344 / 389`** | **`88.4% (84.9–91.2%)`** | `10.1%` | `11.6%` | **`default_display = true`** |
| — `new, tier 1`, `0` curated neighbours (pure 2-hop; `n = 95`) | `92 / 95` | `96.8% (91.1–98.9%)` | `9.5%` | `3.2%` | *(subset of `pass2_new_tier1`)* |
| — **`new, tier 1`, `>= 1` curated neighbour** | **`252 / 294`** | **`85.7% (81.3–89.3%)`** | **`10.3%`** | **`14.3%`** (`42 of 294 wrong`; stated `10.3%` lies just below the interval `10.7–18.7%`) | *(subset of `pass2_new_tier1`)* |
| — `new, tier 1`, no shared profile with any supporting neighbour | `292 / 337` | `86.6% (82.6–89.9%)` | — | — | *(subset of `pass2_new_tier1`)* |
| **`upgraded tier 2 -> 1`** *(no per-stratum blind figure)* | **`101 / 118`** | **`85.6% (78.1–90.8%)`** | `21.5%` | `14.4%` (`17 of 118 wrong`) | **`default_display = true`** |
| **`new, tier 2`** (`F 8/12, G 15/23, P 243/295`) | `266 / 330` | `80.6% (76.0–84.5%)` | `14.8%` (`P`: `12.5%`) | `19.4%` (`P`: `52 of 295 wrong`, `17.6% [13.7–22.4%]`) | **`default_display = false` (hidden)** |
| `kept tier 1` *(remains in `v97_layerB_pathway_region_kegg.parquet`)* | `268 / 305` | `87.9% (83.7–91.1%)` | `14.2%` | `12.1%` | *(unchanged in v9.7 table)* |
| `kept tier 2` *(remains in `v97_layerB_pathway_region_kegg.parquet`)* | `33 / 58` | `56.9% (44.1–68.8%)` | `42.9%` | `43.1%` | *(unchanged in v9.7 table)* |

- **Module diversity & reach on sealed families:** Right `new, tier 1` calls span `107` distinct modules (most called module `18 / 389`; without it `327 / 371`). Sealed reach: `845` `new, tier 1` (vs `500` first-pass Tier 1), `208` `upgraded tier 2 -> 1`, `714` `new, tier 2`.
- **Controls (`new, tier 1`):**
  - **`contig_scrambled`:** reach `76` (`9%` of real), `32 / 39 (82%)` right — **as often right as the real arm**. That arm keeps each gene in its genome, so **it is not an empty control**: it measures what same-genome membership gives without position. Do not call it a null.
  - **`genome_scrambled`:** reach **`0`**.
  - **`label_permuted`:** reach **`0`**.
- **50%-thinning replication (`5` seeds pooled):** `new, tier 1` `2,111 / 2,381 = 88.7%` (per seed: `422/470`, `414/467`, `428/483`, `419/474`, `428/487`); `kept tier 1` `910 / 1,020 = 89.2%`; `new, tier 2` `1,337 / 1,631 = 82.0%`.

### 2.4 Novelty Beyond Own Profile Labels & Curated-Neighbour Support (`own_profile_module`, `n_curated_supporting_neighbors`)
Every row carries `own_profile_module` computed strictly on non-banned families from `fam_own_ko_modules_nonbanned.parquet` (rebuilt via frozen `p_sh01_rebuild_donors.py`, commit `70e2b947`, verified bit-identical SHA-256 `65aaae53…`, then removed cleanly from scratch) using the exact same KO -> module mapping as v9.7:

| `own_profile_module` (KO -> Module, Non-Banned Catalog) | `pass2_new_tier1` (Shown) | `pass2_upgraded_tier2_to_tier1` (Shown) | `pass2_new_tier2` (Hidden) | Combined Shown (`default_display = true`) |
|---|---:|---:|---:|---:|
| `none_no_orthology_label` (no KO profile hit) | `106,810` | `26,679` | `114,667` | `133,489` |
| `none_label_without_module` (KO hit has no KEGG module) | `43,373` | `8,939` | `38,448` | `52,312` |
| **No KEGG module from own KO profile** | **`150,183 (89.3%)`** | **`35,618 (87.6%)`** | **`153,115 (90.5%)`** | **`185,801 (88.9%)`** |
| `same` (own KO module matches called module) | `16,823` | `4,537` | `14,168` | `21,360` |
| `different` (own KO module differs from called module) | `1,263` | `515` | `1,832` | `1,778` |
| **Total** | **`168,269`** | **`40,670`** | **`169,115`** | **`208,939`** |

*(Including direct `eggnog_mod` hits alongside KO-mapped modules — matching `p3_audit.json`'s 3-way split — `145,206 / 168,269` [`86.3%`] of `pass2_new_tier1`, `33,890 / 40,670` [`83.3%`] of `pass2_upgraded_tier2_to_tier1`, and `150,736 / 169,115` [`89.1%`] of `pass2_new_tier2` carry no curated KEGG module of their own. Where a family already has its own KO-mapped module, the second-pass call agrees in `16,823 / 18,086 (93.0%)` for `pass2_new_tier1`, `4,537 / 5,052 (89.8%)` for `pass2_upgraded_tier2_to_tier1`, and `14,168 / 16,000 (88.6%)` for `pass2_new_tier2`.)*

**Curated vs Pass-1-T1 neighbour support (`n_curated_supporting_neighbors = n_agreeing_neighbors - n_pass1_t1_supporting_neighbors`):**
- `pass2_new_tier1`: **`30,831` (`18.3%`)** have `0` curated supporting neighbours (pure 2-hop via Pass-1 T1 neighbours), **`137,438` (`81.7%`)** have `>= 1` curated supporting neighbour.
- `pass2_upgraded_tier2_to_tier1`: **`309` (`0.8%`)** have `0` curated supporting neighbours, **`40,361` (`99.2%`)** have `>= 1` curated supporting neighbour.
- `pass2_new_tier2` (hidden): **`38,094` (`22.5%`)** have `0` curated supporting neighbours, **`131,021` (`77.5%`)** have `>= 1` curated supporting neighbour.

### 2.5 Mandatory Scope & Interpretation Caveats
1. **Release candidate only:** GSPA v9.8 is a release candidate pending Robert's decision; **GSPA v9.7 stays the approved release**. Do not cite v9.8 counts as "the release" or deploy to `planetary-web/` without Robert's explicit decision.
2. **Agreement with curated annotation, NOT experimental confirmation:** All blind-test figures measure agreement with curated KEGG modules derived from orthology assignments, not lab confirmation.
3. **Blind test scored only families that have a KEGG module; unlabelled families are unmeasured:** All `6,321` scorable sealed families carry a detectable orthology group that maps to a KEGG module; the blind test scored **only** families that have a true KEGG module. By contrast, `150,183 / 168,269` (`89.3%`) of `pass2_new_tier1` families lack a KO-mapped KEGG module of their own (`43,373` of those `150,183` have an orthology hit without a module, and **`106,810`** have no KO orthology hit at all; `145,206` lack a module even including direct `eggnog_mod` hits). Although the `"344 of 389"` label sits on every `pass2_new_tier1` row, accuracy on families lacking a KEGG module (and on the `106,810` families with no orthology hit / no known relative) was not measured in the blind test.
4. **Non-independence of second-pass supporting neighbours & `>= 1` curated-neighbour error:** Second-pass calls combine curated neighbours with inferred Pass-1 Tier-1 neighbours (which are not independent of the same genomic cluster) and must never be merged into first-pass counts. In the blind test, `new, tier 1` with `>= 1` curated neighbour had **`42 of 294 wrong` (`14.3%` observed error; `252 of 294 right`, 95% error interval `10.7–18.7%`), so the stated `10.3%` lies just below the interval `10.7–18.7%`** (per-stratum figures hold), while the `96.8%` (`92/95` right; `3 of 95 wrong`) figure for `0` curated neighbours rests on only `95` families.
5. **Untested strata & upgrades without per-stratum blind breakdown:** `targets_ctx.tsv` held `P`, `G`, and `F` families only; **`11,952` `pass2_new_tier1` and `3,222` `pass2_upgraded_tier2_to_tier1` stratum-`E` families (`15,174` shown total)** carry pooled stated errors (`0.1424`, `0.2070`) and were **not in the blind test**. Furthermore, **`11,113` upgraded stratum-`F` families** were hidden in v9.7 and become shown here, and **the `118`-family blind test of upgrades has no per-stratum figure**.
6. **Overlap with v9.7 first-pass display:** `29,557` upgraded families already show a first-pass tier-2 call in `v97_layerB_pathway_region_kegg.parquet` (`26,652` same module with two labels/errors; `2,905` different module showing two different pathways), and `22,620` `pass2_new_tier1` families have a different hidden weak first-pass top module in v9.7. Always inspect `pass1_statement`, `pass1_module_relation`, and `pass1_default_display`.
7. **Hidden `pass2_new_tier2` keeps its unrefitted stated error:** Stratum `P` `pass2_new_tier2` retains `stated_error_dev = 0.1250`, which the blind test contradicts (`52 of 295 wrong`, `17.6%` observed error, 95% CI `13.7–22.4%`); all `169,115` rows remain hidden (`default_display = false`) and explicitly labelled.
8. **Genomic region / neighbourhood, NOT gene order or operon; `contig_scrambled` is not an empty control:** `contig_scrambled` (`32/39 = 82%` right, `9%` of real reach) keeps each gene in its genome and measures what same-genome membership gives without position — never describe it as a null, and never describe calls as "conserved gene order" or "operon".
9. **Sealed families are spent for the second pass:** After `score_requests/paper_p3/result.md`, the sealed key is spent for second-pass pathway inference; any change to the rule, threshold, or error calibration requires a fresh hidden set.
10. **Incomplete `module_name` lookup:** `165,691 / 378,054 (43.8%)` rows (`95,338 / 208,939 = 45.6%` default-display) have `module_name = ""` for `eggnog_mod` module IDs absent from `kegg_list_module.tsv`; join externally on `statement` (`Mxxxxx`).
11. **Excluded items:** Stream W4 pathway x structure step calls were NOT better than structure alone where both made a call (`6/7` vs `6/7` on EC4; `57` sealed targets) and are **excluded** from v9.8 (no release). Control arms (`contig_scrambled`, `genome_scrambled`, `label_permuted`), secondary ranks (`rank_for_fam > 1`), `retained_T1_or_T2`, `weak_or_single_genus`, and all `165,902` banned evaluation families are **excluded** from `v98_layerB_pathway_region_kegg_pass2.parquet`.

---

## 3. Updated Family Summary Index (`v98_layerB_summary_by_family.parquet`)

All 13 columns from `v97_layerB_summary_by_family.parquet` (`fam_id`, all `10` v9.7 pillar flags, `n_layerB_pillars_present`, and `n_layerB_pillars_default_display`) are verified **100% bit-for-bit identical** on every one of the `2,590,358` v9.7 families (and set to `False`/`0` on the `86,385` families entering Layer B for the first time via Pass 2). Only **6 new boolean flag columns** are appended:
- `has_layerB_pathway_pass2_any`
- `has_layerB_pathway_pass2_new_t1`
- `has_layerB_pathway_pass2_upgraded_t2_to_t1`
- `has_layerB_pathway_pass2_new_t2_hidden`
- `has_layerB_pathway_pass2_default_display` (`new_t1 OR upgraded_t2_to_t1`)
- `has_any_layerB_default_display_incl_pass2` (`(n_layerB_pillars_default_display > 0) OR has_layerB_pathway_pass2_default_display`)

**Exact index counts (verified in `v98_release_verification.json`):**
- **v9.7 total index rows:** `2,590,358` (`1,174,218` with `>= 1` v9.7 default-display call).
- **Brand-new families added to index:** **`86,385`** (`32,665` `pass2_new_tier1` + `53,720` `pass2_new_tier2`; `0` `pass2_upgraded_tier2_to_tier1`).
- **v9.8 candidate total index rows:** **`2,676,743`**.
- **v9.8 candidate families with `has_any_layerB_default_display_incl_pass2 == true`:** **`1,328,664`** (**`+154,446`** newly shown families over v9.7: **`+147,246`** from `pass2_new_tier1` and **`+7,200`** from stratum-`F` `pass2_upgraded_tier2_to_tier1` that had no other v9.7 default-display pillar).
- **Overlap of the `208,939` Pass-2 default-display families with v9.7 default-display calls:** `54,493` (`26.1%`) already carried a v9.7 default-display call (`29,557` first-pass pathway, `27,385` EC3, `17,869` EC4, `484` systems, `386` riboswitch); **`154,446` (`73.9%`)** are newly shown in Layer B. *(As in v9.7, `47,117` eval-banlist families appear in the summary index solely because they were carried over unchanged from v9.6.1's EC3/EC4/systems/riboswitch tables; `0` of them have any first-pass or second-pass pathway flag.)*

---

## 4. Provenance, Verification & Checksums
- **On-file controller authorization:** `/mnt/data2/leechuck/tmp/gspa-v96-coord/questions/paper_w1b_auth.answer.md` (release candidate only; GSPA v9.7 stays the approved release).
- **Verification JSON:** `/project/k10018/gspa-v3/gspa-v9.8/release/v98_release_verification.json` (`scratch_shared_cleaned: true`; v9.6, v9.6.1, v9.7, and frozen `p3_ladder` verified 100% untouched before and after).
- **Own-label input provenance:** Temporarily rebuilt non-banned `fam_own_ko_modules_nonbanned.parquet` via frozen `p_sh01_rebuild_donors.py` (commit `70e2b947`, job `16630426`, `74s` on `workq`), verified bit-for-bit against v9.7 SHA-256 `65aaae53bc30e7518a88d6982f991c73df203f83d2d683d955fb02481d598d31`, joined strictly on non-banned families (`0` banned reads), and removed cleanly from scratch inside build job `16630445`.
- **SHA-256 Manifest & Log Packing:** Written and self-verified by `v98_build_release.py --finalize-notes` in `/project/k10018/gspa-v3/gspa-v9.8/release/MANIFEST.sha256` (referencing frozen `gspa-v9.7/release/MANIFEST.sha256` `f5478eea…`, frozen `p3_pass2_full_predictions.parquet` `0686148d…`, and all read-only archive sidecars; `v98_w1b_*` logs packed under `/project/k10018/gspa-v3/gspa-v9.8/logs/`).
- **Reproducible code:** `/mnt/data2/leechuck/gspa` (`development/v3.0.0`), script `gspa-nesy/scripts/v97_paper/v98_build_release.py` (parquet build commit `91974488`, Shaheen `dtn` build job `16630445`, `69.18s`; manifest/verification candidate-metadata finalize commit `ae31ec92`).
