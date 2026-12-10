# GSPA v9.6 Stage C Final Report & Release Summary

**Date:** 2026-12-10
**Role:** Implementer (`agy`)
**Release Location:** `/project/k10018/gspa-v3/gspa-v9.6/release/`
**Basis:** Dual-approved [GSPA_v96_STAGE_B_REPORT.md](file:///mnt/data2/leechuck/gspa/gspa-nesy/docs/GSPA_v96_STAGE_B_REPORT.md) (SHA-256 `94294b1b...`, commit `5de0a638`), Stage C Plan Rev 2 ([GSPA_v96_STAGE_C_PLAN.md](file:///mnt/data2/leechuck/gspa/gspa-nesy/docs/GSPA_v96_STAGE_C_PLAN.md), SHA-256 `0e2228e0...`, commit `f35bfdff`), scorer scope approval (`questions/04-stagec-scope-confirm.answer.md`), and blind Stage C evaluations (`score_requests/c1_riboswitch_tiers/result.md`, `score_requests/c3_systems_catalog/result.md`, `score_requests/c4_domain_chop_60k/result.md`).

---

## 1. Executive Summary (Plain Words)

GSPA v9.6 has been assembled, verified, and archived under `/project/k10018/gspa-v3/gspa-v9.6/release/` following every Stage B display rule and Stage C blind gate:

1. **Layer A (`v9.5.1` main GO catalog) is 100% unchanged** (`0` GO probabilities altered; referenced read-only via archived `gspa-v9.5.1.tar` without duplication).
2. **Four typed Layer B side tables ship in `release/`** (`1,562,414` unique families across any Layer B table; `1,052,329` with at least one default-display call), indexed by a pure boolean presence table (`v96_layerB_summary_by_family.parquet`, zero blended scores):
   - **Layer B-1 (`v96_layerB_chemistry_class_ec3.parquet`):** `1,201,033` rows (`1,006,328` shown by default; `194,705` `< 0.50` hidden; `68,926` `catalog_t1prok` rows tagged `PROFILE_LABEL_AGREEMENT_NOT_FOLD`). Accuracy is reported per score band only (never a pooled `0.84`).
   - **Layer B-2 (`v96_layerB_exact_ec4_fold_only.parquet`):** `746,555` rows (**no probability column**; `541,381` shown by default across `TIER1`–`TIER3`; `190,394` reviewed `< 15%` identity without neighbourhood support excluded from default display as `EXCLUDED_REVIEWED_LT15_NO_NB`).
   - **Layer B-3 (`v96_layerB_systems_operon.parquet`):** `181,539` rows across `158,752` unique families (`0` AntiFam; exact Step 4A regression match, max diff `0.0001`). Only the `40,701` Core families (`48,012` rows) that **already carry their own system profile hit** and score `>= 0.70` are shown by default — they restate and corroborate existing sequence profiles (`21.36×` over shuffled operon edges; `82.51%` own-label agreement, not independent accuracy) and are **not** newly discovered system members. All `88,142` Core no-hit families, `713` RAK-PR families, and `2,433` redacted evaluation-set families are hidden by default because real no-hit calls do not exceed Step 4A expected false calls.
   - **Layer B-4 (`v96_layerB_riboswitch_207k.parquet`):** `283,105` `real`-arm rows (`238,086` unique families; all 4 control arms removed; NO `go_id`). Because the independent Step C1 fresh key held only `70` unused families (`0/0` Tier 1, `0/2` Tier 2 -> both **INCONCLUSIVE** under the pre-registered `n >= 20` rule), **100% of shipped rows carry `display_label = "element nearby, unverified"` and `default_display = false`, with NO tier labels**.
3. **One Stage C candidate was intentionally held out of `release/` by its blind gate:** Step C4 (`c4_domain_chop_60k`, `60,412`-structure ESMFold `>= 2`-domain EC3 fallback) had `0 / 122` new unused control fallback families with a hidden profile label (`0/0` scorable -> mandatory blind check could not be made). Per `score_requests/c4_domain_chop_60k/result.md`, it is **excluded from `release/`** and preserved as a frozen research side file under `/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c4_domain_chop_60k/`.
4. **Total Stage C compute was `1.153` Shaheen `workq` node-hours** (`25.22` node-hours across all of Stages A + B + C combined, `0.00` ORIX GPU-hours), and implementer scratch stands at **`2.28 MiB`** (`183` files, `99.9%` scripts + `MOVED_TO.txt` pointers; zero whole tar archives unpacked).

---

## 2. Stage C Step-by-Step Results (Blind Scorer & Checkpoint Outcomes)

### 2.1 Step C1: Pre-Registered Independent Blind Test of Riboswitch Tiers (`c1_riboswitch_tiers`)
- **Deliverables frozen (`FROZEN.json` `45b57c92…`, `c_c1_riboswitch_tiers` `GO-WITH-CHANGES`, all 6 changes applied):**
  - `c1_riboswitch_tiers.parquet` (`856,903` rows, `52b9e92c…`): exact Stage B post-hoc tiers with zero rule drift (`median_rank <= 1.0` -> `real` `1,302` Tier 1, `5,879` Tier 2, `275,924` unverified; `upstream_gene` `533 / 5,539 / 205,543`; `far_gene` `464 / 6,488 / 355,083`).
  - `c1_riboswitch_4e2_member_seqs.parquet` (`2,407,979` rows, `46b880d1…`): `1–5` member protein sequences for **`573,991 / 573,991` (`100.00%`, `0` missing)** unique 4E-2 families across all 5 arms, streamed by byte offset directly from `gspa-v8.0.tar` & `gspa-v9.5.tar` (zero tar unpack; `225` Tier-2 non-rep `gene_uid`s resolved via `rep90_uid`).
  - `PRE_REGISTRATION.md` (`d65339f4…`): interval-only validation rule (zero fixed accuracy floors or percentage-point margins; `real` 95% exact Clopper-Pearson CI must sit wholly above each positional control and chance; `n < 20` inconclusive -> unvalidated).
- **Blind scorer verdict (`score_requests/c1_riboswitch_tiers/result.md`):**
  - After excluding the `5,972` families and `6,765` proteins already used in Stage B's first family-level evaluation, only **`70` unused families (`72` proteins)** linked at `>= 90%` identity & coverage to experimentally annotated proteins, yielding **`0/0` scorable pairs in `real` Tier 1** and **`0/2` in `real` Tier 2** (`unverified`: `5/29 = 0.172 [0.058–0.358]` vs `upstream_gene` `3/46 = 0.065 [0.014–0.179]` and `far_gene` `6/97 = 0.062 [0.023–0.130]`).
  - **Binding verdict:** **Tier 1 INCONCLUSIVE, Tier 2 INCONCLUSIVE** (not evidence against the tiers; fresh key too small). All `283,105` `real` rows ship in `v96_layerB_riboswitch_207k.parquet` as `"element nearby, unverified"` with `default_display = false` and NO tier labels.
  - **Non-blocking follow-up noted (`STATUS_scorer.md`):** After Stage C release completion, deliver label-free hit table `c1_members_vs_sprot.parquet` (all `rep90` members of every 4E-2 family vs reviewed Swiss-Prot bacteria+archaea at `>= 90%` identity & coverage) to support a larger curated-annotation test for a potential future point release.

### 2.2 Step C2: Stage C Plan & Selective Reference Extraction
- `gspa-nesy/docs/GSPA_v96_STAGE_C_PLAN.md` passed `c7-stage-c-plan` (`GO-WITH-CHANGES`, all 10 changes applied, commit `f35bfdff`, SHA `0e2228e0…`).
- Selective byte-offset extraction job `16566533` (`dtn`, `8s`, commit `e54de90d`) extracted exactly the **20 approved reference files (`1,023.41 MiB`)** into `/project/k10018/gspa-v3/gspa-v9.6/refs/`, 100% SHA-256-verified against `.tar.index.tsv` (`refs/EXTRACTED_FROM_ARCHIVE_MANIFEST.tsv`), with zero whole-archive unpacking.

### 2.3 Step C3: Catalog-Scale Known Defence & Resistance Systems (`c3_systems_catalog`)
- **Step C3A dev-only `Bakta_Expert` test (`16567057`, `16567068`, commit `ed0bf064`):** Streamed all 32 `gspa-v8.1/work/p1_dmnd_out/expert_00..31.tsv.gz` files (`176,988` rows -> `13` banned dropped first -> `176,975` non-banned rows, 100% `P*`, `0` new operon-graph anchors vs `v81_p_novel_profile_hmm_master`). Even after parsing Bakta's `"~~~"` `stitle` product field `parts[6][:20]` (`5,725` vocab-matched `P*` families), 5-fold CV on the `5,102` `dev` + `20,408` `bg_neg` families showed **zero gain** at `>= 0.50` (`OptB`: `1,702/5,102 = 0.3336 [0.3208–0.3467]`, `bg_fp = 216/20,408 = 0.0106`, `Bakta_Expert = 0/134`; `OptA1 vocab-only`: `1,698/5,102 = 0.3328`, `bg_fp = 218/20,408`; `OptA2 all`: `1,701/5,102 = 0.3334`, `bg_fp = 216/20,408`; `Bakta_Expert = 0/134` in all three).
- **Decision (Option B):** Kept exact frozen Step 4A `v2` non-banned anchors (`1,137,281` Core families, excluding the `190` `v72_specialist_defense_and_expert` rows present in C3A) and exact frozen Step 4A calibrator (`2e515961…`) unchanged; no fresh hidden systems list needed.
- **Step C3B catalog scaling (`16567476` + `16567477`, commit `be4922f6`; `c_c3_systems_catalog` `GO-WITH-CHANGES`, all 5 changes applied; `FROZEN.json` `57a6f3b2…`):**
  - Scored `11,376,963` Core + `57,711` RAK-PR operon-graph nodes -> `c3_layerB_systems_operon.parquet` (`181,539` rows, **`158,752` unique families** [recount correction from `158,753` in `c3_systems_catalog/request.md`], SHA `f366b038…`, `0` AntiFam, `0/115,902` banned anchor leaks).
  - **Scorer regression check (`score_requests/c3_systems_catalog/result.md`):** Identical to Step 4A on `targets_systems.tsv` `sealed` (`>= 0.50`: `434/1,278 = 0.340 [0.314–0.366]` vs `54/5,000 = 0.011 [0.008–0.014]`, exact type `244/434 = 0.562`; `>= 0.70`: `338/1,278 = 0.264 [0.240–0.290]` vs `16/5,000 = 0.003 [0.002–0.005]`, exact type `197/338 = 0.583`; `>= 0.90`: `184/1,278 = 0.144 [0.125–0.164]` vs `3/5,000 = 0.001 [0.000–0.002]`, exact type `106/184 = 0.576`; all `661` `>= 0.50` rows hidden as `REDACTED_EVAL_SET`, `max_diff = 0.0001`). **Approved to ship** with the two wording conditions enforced in `RELEASE_NOTES.md`.
  - **Catalog controls (all 95% Wilson CIs):**
    - Core `HAS_OWN_PROFILE_HIT` (`821,163` eligible; `40,701` fams / `48,012` rows shown at `>= 0.70`): `4.957% [4.910–5.004%]` vs `232/100,000 = 0.232% [0.204–0.264%]` shuffled (`21.36×`; `49.82×` at `>= 0.90`); own-label agreement (not accuracy) `33,584/40,701 = 82.51% [82.14–82.88%]` (`COOCCURRENCE_ONLY`: `11,785/14,789 = 79.69%`).
    - Core `NO_OWN_PROFILE_HIT` (`10,452,776` eligible — ALL hidden): `>= 0.50` `88,142 (0.843%)` vs `74,486` shuffled vs `112,890` Step 4A expected false; `>= 0.70` `34,703 (0.332%)` vs `22,494` shuffled vs `33,449` expected false; `>= 0.90` `5,216 (0.050%)` vs `3,219` shuffled vs `6,272` expected false.
    - RAK-PR 72K (`713` called fams / `829` rows — ALL hidden): `209` with own hit (`101` in `v951_eq_rakpr_72k_hmm_master` [`56` `>= 0.70`], `108` in `v81` masters), `504` no hit.

### 2.4 Step C4: `60,412`-Structure ESMFold Multi-Domain Fallback (`c4_domain_chop_60k`) — EXCLUDED From Release
- Processed all `50,412` remaining ESMFold structures (`19,221` unused `esmfold_ctrl`, `26,769` `esmfold_dark`, `4,422` `folding_novelfold`) via 6-shard Merizo `41d12fb` + Foldseek `fsdb_sprot217k` (`16567172_0..5` + `16567173`, `0` Merizo errors, `0` unmatched Foldseek qids; `0.754` total `workq` node-hr incl. failed `/dev/shm` `noexec` attempt `16567042`; `c_c4_domain_chop_60k` `GO-WITH-CHANGES`, all 5 changes applied in `16567354`; `FROZEN.json` `8e5933d8…`).
- Combined `60,412`-structure fallback table (`c4_layerB_domain_chop_ec3_fallback.parquet`, `65f18a4f…`, `1,250` rows / `1,030` unique fams: `608` control, `414` dark, `8` novelfold; `56` multi-class fams; `106` Step 3 fams / `125` rows flagged for whole-protein 4-digit call overlap incl. `23` disagreeing). Lower `>= 2`-domain share on the `50,412` new structures reflects shorter length (median `88` aa vs `272` aa), lower fold confidence (`56%` `< 0.70` pLDDT vs `15%`), lower equal-length share (`58%` vs `76%` at `250–400` aa), and `31%` zero-domain structures below `150` aa.
- **Scorer blind verdict (`score_requests/c4_domain_chop_60k/result.md`):** **`0 / 122`** new control families with a fallback-only call had a hidden profile label (`0/0` real, `0/1` shuffled; `whole_protein` on `105` scorable well-characterised new control families was `101/105 = 0.962 [0.905–0.990]` vs `1/34` shuffled). **NOT approved for `release/`** (kept frozen outside `release/` as a research side file).

---

## 3. Release Verification, Checksums, Compute, & Scratch Hygiene

### 3.1 Final GSPA v9.6 Release Files (`/project/k10018/gspa-v3/gspa-v9.6/release/`)
| File | Bytes | Rows | Unique Fams | SHA-256 |
|---|---:|---:|---:|---|
| `v96_layerB_chemistry_class_ec3.parquet` | `44,907,367` | `1,201,033` | `1,201,033` | `6110854b431c60f0d78d3973f422fd22dcbdd65fa34ab97d079d5b4015e20295` |
| `v96_layerB_exact_ec4_fold_only.parquet` | `27,185,668` | `746,555` | `746,555` | `dd9c1d0b8a73c26d0f54824b704f78270b82de42e438c0ad8e91c79edab67b69` |
| `v96_layerB_systems_operon.parquet` | `3,735,633` | `181,539` | `158,752` | `f366b03876075bd76d2246452b76b10ab8ff0f3e490af61bc8388122cee48529` |
| `v96_layerB_riboswitch_207k.parquet` | `3,303,478` | `283,105` | `238,086` | `288849525de714ae3f478419916813692c802f0b9327bbb793b0f558e06e4ebd` |
| `v96_layerB_summary_by_family.parquet` | `6,210,941` | `1,562,414` | `1,562,414` | `7bf4b10265e5bb2c6cd3fe86cf8ccbde6aa0b04b0e46e1e5534f0d6ff32ea92a` |
| `RELEASE_NOTES.md`, `v96_release_verification.json`, `v96_compute_accounting.json`, `v96_scratch_cleanup_audit.json`, `MANIFEST.sha256` *(written after `c8-v96-release`)* | — | — | — | Verified in `MANIFEST.sha256` |

### 3.2 Complete Verified Compute Accounting (`v96_compute_accounting.json`, Live `sacct -S 2026-12-09`)
| Stage | `workq` Jobs (Failed/Cancelled) | `workq` Node-Hours | `dtn` Hours | ORIX GPU-Hours |
|---|---:|---:|---:|---:|
| Stage A *(verified in Stage A report)* | `26` | `1.996` | `0.000` | `0.00` |
| Stage B *(incl. 7 helper jobs classified under default prefix in raw script)* | `118` | `22.068` | `0.018` | `0.00` |
| Stage C *(Steps C1 `0.350`, C2 `0.000`, C3 `0.049`, C4 `0.754`, C5 `0.000` `workq` + `0.026` `dtn`)* | `31` (`5`) | `1.153` | `0.026` | `0.00` |
| **Grand Total (All `176` `v96_*` Jobs, Live `sacct`)** | **`176`** | **`25.217`** | **`0.044`** | **`0.00`** |

### 3.3 Storage & Immutability Verification (`v96_release_verification.json` & `v96_scratch_cleanup_audit.json`)
- All `25` tar archives in `/project/k10018/gspa-v3/scratch-archive-20261210/` (incl. `gspa-v9.5.1.tar` & `gspa-v9.5.tar`) verified present with `.tar.sha256` sidecars (zero whole archives unpacked); all `20` selectively extracted Stage C reference files verified bit-for-bit against `.tar.index.tsv`.
- Implementer scratch under `/scratch/project/k10018/gspa-v3/gspa-v9.6/` stands at **`2.277 MiB`** (`183` files: `2.275 MiB` versioned `scripts/` + `MOVED_TO.txt` pointers + running `c5` log); all prior Stage A/B/C logs archived under `/project/k10018/gspa-v3/gspa-v9.6/logs/`; `eval/`, `eval_sealed/`, frozen releases `v7.2`–`v9.5.1`, and `planetary-web/` untouched.
- **Explicit departures from `GSPA_v96_PLAN.md` Rev 4:** (1) no catalog base-rate recalibration for Step C3 systems (`raw_model_score_20pct_prior` labelled explicitly + no-hit rows hidden); (2) no blended concordance table (`v96_layerB_summary_by_family.parquet` is boolean flags only); (3) RAK-PR/thermophile dossiers deferred; (4) per-row error/GO metadata deferred (empirical per-band accuracy tables in `RELEASE_NOTES.md`); (5) archived releases `v6.1`–`v9.5.1` verified via `.tar.sha256` sidecars & `.tar.index.tsv` without unpacking; (6) C4 fallback excluded from `release/` (`0/122` scorable) and C1 riboswitches shipped entirely unverified/hidden (`0/0` & `0/2` scorable).
