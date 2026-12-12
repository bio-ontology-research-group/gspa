# GSPA v9.7 Context Round — Comprehensive Evaluation of Seven Genomic-Context Methods

- **Date:** 2026-12-12
- **Status:** **COMPLETE FINAL REPORT — ALL 7/7 STREAMS BLIND-SCORED** — All seven streams (`s1..s7`) passed pre-freeze reviewer checkpoints, were archived & SHA-256-verified on `/project/k10018/gspa-v3/gspa-v9.7-context/frozen/`, and were blind-scored by the independent scorer (`score_requests/ctx_s1..s7/result.md`). All blind numbers and required wordings below are taken verbatim from the scorer's result files.
- **Scope & Protocol:** `CONTEXT_ROUND.md`, `README_PROTOCOL.md`, `LOOP_PROTOCOL.md` (incl. Scratch Clean-Up Rule), and `plans/REVIEW_scorer.md` (binding Changes A–D and stream-specific rules S1–S7).
- **Catalog Universe (Change D):** Full GSPA v9.5.1 catalog — `477,050` genome metadata rows (`477,049` gene-bearing genomes across `341,785` GTDB species lineages, `84,526` independent genera, `34,191` taxonomic families, and `260` phyla; `shared_refs/lineage_and_habitat_477k.parquet`), plus ALL `882` named AllTheBacteria species with `>= 20` HQ genomes (`81,083` selected HQ genomes, capped at `200` per mega-species) for Stream S6.
- **Strict Blindness:** Implementer NEVER opened, listed, or searched `/mnt/data2/leechuck/tmp/gspa-v96-sealed/`, `/scratch/project/k10018/gspa-v3/gspa-v9.6/eval_sealed/`, or `gspa-nesy/data/v921_holdout/`. All `165,902` unified banned families (`shared_refs/banlist_all_165902.parquet`; expanded to `232,412` uncapped *E. coli*-banned families in S4) were physically excluded from donor/anchor tables and redacted in sequence-comparison columns (`0` leaks verified across every stream). Frozen releases `v7.2`–`v9.6.1`, live website, and `planetary-web/` were untouched.

> **Mandatory Standing Caption (Applies to All Tables Below):** *Agreement with curated annotation is not experimental confirmation, and a blind-test rate measured on studied families is not the rate for unstudied ones. All headline counts and tiers are gated on independent genera (`n_genera`, Change A; single-genus calls excluded from headline) and reported per catalog stratum (`E, F, G, P` [and `WS` in S6], Change C; `P` is never pooled with `F/G`).*

---

## 1. Executive Summary & Cross-Stream Overview

| Stream | Method & Statement Type | Frozen Folder (`/project/.../frozen/`) | Checkpoint Verdict(s) | Headline Reach (`real`, `n_genera >= 2`) | Controls Summary (`contig_scr` / `genome_scr` / `label_perm`) | Blind Sealed Result (`score_requests/ctx_*/result.md`) |
|---|---|---|---|---|---|---|
| **S1** | Non-homologous same-position replacement (`EC4`, `KO`, `GO_MF`, `SUB`) | `s1_same_position/` | `ctx-s1` `GO-WITH-CHANGES` (6/6 applied) | `shares_none` `T1`: `1,396` EC4 / `2,161` KO; `T2`: `342,222` / `431,588` *(no release rec)* | `contig_scr` `12%` T2 / `5.2%` T3 EC (matches real `10%`/`6.2%`); `genome_scr` `0/2`; `label_perm` `4/1,779` | **SCORED (NO RELEASE REC):** No shared profile: EC **`0/5` T1, `87/872 (10.0%)` T2, `59/956 (6.2%)` T3**; KO **`0/2,716`** (Rule 9 met honestly; `GO_MF`/`SUB` unscored) |
| **S2** | Genomic region / neighbourhood -> pathway (`KEGG_MODULE`; `GO_BP` unscored) | `s2_neighbours_process/` | `ctx-s2` `GO-WITH-CHANGES` (5/5 applied) | `KEGG_MODULE` `T1`: `105,564` (`70,535` no `v9.5` proc, `29,961` not comp., `5,068` red.; `30,810` in `P`) / `T2`: `71,876` (`52,533`/`16,594`/`2,749`; `27,677` in `P`) *(own-profile KEGG overlap uncomputed; `5.0%`/`7.7%` hidden reach)* | **Region, not gene order:** `contig_scr` keeps `35%` T1 (`37,126`) / `51%` T2 (`37,013`) catalog (`89%` acc on `82` hidden T1); `genome_scr` `387`/`2,700` & `label_perm` `0`/`31` catalog (`0` T1–2 **hidden-set only**) | **SCORED (CONDITIONAL REC: T1 KEGG; T2 EXCL. STRATUM `F`):** **`265/318 (83.3%)`** T1 (**`81%`** no shared profile; **`F 37/47` = `21%` obs vs `15.8%` stated**), **`115/170 (67.6%)`** T2 (`P 85/123, G 25/36`, **`F 5/11` — do NOT rec T2 for `F`**); Rule 9 met overall (`16.7%/32.4%` vs `17.3%/32.6%`); `GO_BP` unscored; **rec conditional on own-profile KEGG count** |
| **S3** | Multi-anchor system-associated region (no own profile hit) | `s3_system_members/` | `ctx-s3` & `ctx-s3-r2` `GO-WITH-CHANGES` (all applied) | `T1`: `19,749` total (**`4,129` `NO_OWN_PROFILE_HIT` = reach only** vs `7,957.5` expected chance calls) | **Rule 4 NOT passed for gene order** (`contig_scr` keeps `38%` of hidden T1 calls, `25%` type); `genome_scr` `0`, `label_perm` `0` | **SCORED:** Detection `28.7%` (`367/1,278`) at `0.14%` decoys (`7/5,000`); **exact type unreliable (`30.5%`** vs old `v9.6` rules `56.2%`); `"system-associated region"` only |
| **S4** | Physical complexes (`overlap/<=10 nt` spacing + `9,957` Boltz pairs) | `s4_complex_subunits/` | `ctx-s4` `GO-WITH-CHANGES` (6/6 applied) | Arm 1 `T1`: `1,666,202` pairs (reach figure); `T2`: `129,450`; Arm 2 `T1/T2`: `649/475` | Arm 1 `T1/T2` `contig_scr` `3`/`0` scorable pairs (`0.12%/0.002%` catalog); `gap>50` `28%`; `T3/T4` `7–12%` | **SCORED:** Signal real: **`68%`** (`102/150`, **obs error `32%`**) T1, **`60%`** (`46/77`, **obs error `40%`**) T2 vs `28%` `gap>50`, `1.9%` base rate. **Rule 9 FAILED** (stated `21%/14%` replaced by observed `32%/40%`); Arm 2/3 untestable (`0/9,957`) |
| **S5** | Phylogeny- & source-controlled habitat & measured-trait CMH | `s5_habitat_traits/` | `ctx-s5` `GO-WITH-CHANGES` (6/6 applied) | `HABITAT_BIOME` `T1+T2`: `1,665` rows (`1,554` distinct fams; `"associated with"` only); **measured traits: `0` replicated (negative)** | Within-`(genus, source, comp_bin)` permutation `3` vs `1,665` (does not rule out within-genus same-study confounding) | **SCORED/RECOUNTED:** All counts reproduced; **enzyme-trait arm not testable** (`0` on hidden key, power-limited negative); habitat links are associations, not functions |
| **S6** | Within-species locus replacements & accessory units (`882` ATB species) | `s6_within_species/` | `ctx-s6` `GO-WITH-CHANGES` (7/7 applied) | Swaps: **`45` cross-genus unrelated pairs**; Accessory units (**reach only**): `102,611` multi-genus pairs | Swaps `moved_var_scr` `0` multi-genus; Accessory `contig_scr` `1.9–3.6%` multi-genus | **SCORED:** **Unrelated swaps not testable on hidden families** (`0` cross-genus scorable; `1/1` EC4, `1/5` KO single-sp). Related (homolog) swaps `~90%` (`21/23` EC4, `45/49` KO) — no context gain |
| **S7** | Sub-domain GO taxon & trait rules (`v1_combined` & `v2_split`) | `s7_lineage_rules/` | `ctx-s7` & `ctx-s7-r2` `GO-WITH-CHANGES` (confirmed) | Catalog lineage-consistency audit (NOT errors): `146` (`v1`) / `145` (`v2`) removal candidates, `~2,600` flags; `3` rules untested | Held-out shuffled organisms: `16/15` flagged (`6/6` true); catalog `wrong_lineage` `12.5–14.3×` (`565–646×` `>=0.70`); `label_perm` med `7,224–12,715` | **SCORED:** **Held-out test: `0` of `3,677` proteins affected; benefit not measurable** (`0` harm; all catalog counts & `0` mismatches reproduced) |

---

## 2. Shared Infrastructure & Compute Accounting

### 2.1 Shared Label-Free Builds (477,049 Gene-Bearing Genomes)
Built once under `/scratch/project/k10018/gspa-v3/gspa-v9.7-context/shared/` (reusable references archived SHA-256-verified to `/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/`):
- **Lineage & habitat table (`shared_refs/lineage_and_habitat_477k.parquet`):** `477,050` metadata rows (`477,049` gene-bearing genomes; `341,785` species lineages, `84,526` independent genera, `34,191` taxonomic families, `260` phyla).
- **3-arm conserved neighbour & flank-bracket graphs:** Built identically across `real`, `contig_scrambled` (within-contig gene-order shuffle), and `genome_scrambled` (cross-contig same-genome gene-order shuffle) (`365M / 391M / 361M` neighbour edges incl. `n_genera_overlap_le10`, `n_genera_overlap_neg`, `n_genera_gap_gt50`; `73.7M / 128.1M / 22.65M` flank-bracket records).
- **Clean non-banned donor & baseline tables:** Physically stripped all `165,902` banned families (`shared_refs/banlist_all_165902.parquet`) and all AntiFam hits (`shared_refs/antifam_all.parquet`) before building donor maps (`donor_labels_{clean,ec4_ko_sub_gomf,kegg_mod_gobp,complex_subunits}.parquet`) and the read-only non-banned sequence comparator (`shared_refs/v95_seq_baseline_nonbanned.parquet`).

### 2.2 Total Shaheen Compute (`sacct`, All Implementer Context-Round Jobs Incl. Failed/Cancelled/Freeze)
*(Source: `sacct -S 2026-12-11 -u hohndor`, complete through final S7 freeze `16617066` and shared cleanup `16617091`, including initial schema probe `16600566` [`ctx00_probe`, `104s`].)*

| Group | Jobs | `workq` Elapsed (`ok` / `fail+can`) | `workq` Node-hr | Physical Core-hr (`192c`) | Logical CPU-hr (`384 SMT`) | `dtn` Elapsed | GPU-hr |
|---|---:|---:|---:|---:|---:|---:|---:|
| `shared_and_probe` | `154` | `28,927s` (`19,878` / `9,049`) | `8.04` | `1,542.8` | `3,085.5` | `0s` | `0.00` |
| `s1_same_position` | `85` | `129,210s` (`118,806` / `10,404`) | `35.89` | `6,891.2` | `13,782.4` | `254s` | `0.00` |
| `s2_neighbours_process` | `6` | `3,701s` (`19` / `3,682`) | `1.03` | `197.4` | `394.8` | `11s` | `0.00` |
| `s3_system_members` | `10` | `5,000s` (`3,689` / `1,311`) | `1.39` | `266.7` | `533.3` | `19s` | `0.00` |
| `s4_complex_subunits` | `5` | `4,080s` (`4,080` / `0`) | `1.13` | `217.6` | `435.2` | `20s` | `0.00` |
| `s5_habitat_traits` | `4` | `1,854s` (`1,848` / `6`) | `0.52` | `98.9` | `197.8` | `7s` | `0.00` |
| `s6_within_species` | `72` | `39,492s` (`39,406` / `86`) | `10.97` | `2,106.2` | `4,212.5` | `43s` | `0.00` |
| `s7_lineage_rules` | `11` | `1,908s` (`128` / `1,780`) | `0.53` | `101.8` | `203.5` | `158s` | `0.00` |
| `cleanup` | `4` | `0s` | `0.00` | `0.0` | `0.0` | `3,415s` | `0.00` |
| **TOTAL (implementer)** | **`351`** | **`214,172s`** | **`59.49`** | **`11,422.5`** | **`22,845.0`** | **`3,927s`** | **`0.00`** |

*(Budget utilization: **`1.14%`** of the `1,000,000` core-hour budget. Note: the scorer's own jobs — about `0.4` node-hours — are not included in this table.)*

---

## 3. Stream S1 — Cross-Lineage Non-Homologous Same-Position Replacement (`s1_same_position`)

### 3.1 What Was Run, Homology Stripping & Profile Side-Door Audit
- **Frozen archive (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s1_same_position/`):**
  - `s1_partner_pairs.parquet` (`35,178,150` rows, SHA-256 `77387101…`), `s1_function_calls.parquet` (`39,480,886` rows, SHA-256 `e1509098…`), `s1_uncapped_sw_flips.parquet` (`264,859` flips, SHA-256 `ee98ba39…`), `s1_02_audit.json` (`15566ea1…`), `FROZEN.json` (`d00b20fd…`).
  - Zero leaks (`banned_top_donor_leaks = 0`, `banned_seq_or_prof_leaks = 0`, `banned_pair_prof_leaks = 0`).
- **Two-stage sequence + structure homology filter (`s1_02_audit.json`):**
  1. 16-shard `DIAMOND blastp --ultra-sensitive -e 1e-3` (capped at `1,000` hits/query across `5,604,064 / 5,604,064` candidate reps) + label-free Foldseek 3Di overlap (`e <= 1e-3`, limited to families with precomputed 3Di profiles) flagged `13,881,350` `real` directed rows.
  2. Uncapped exact unbanded BLOSUM62 Smith-Waterman (`mmseqs align -e 1e-3 --alignment-mode 3 --comp-bias-corr 1 --max-accept 2147483647`; `+25` aa shifted-diagonal self-test passed) over all `11,567,200` remaining undirected non-homologous pairs (`missing = 0`) caught **`264,859`** additional homologous pairs (`real` `T1`: `6,151/43,076` [`14.3%`]; `T2`: `236,546/4,293,722` [`5.5%`]; `T3`: `124,170`; `SINGLE_GENUS`: `117,718`; `contig_scrambled`: `18,592`; `genome_scrambled`: `0`). In total, `14,365,935 / 31,870,370` (`45.08%`) `real` directed rows are homologous and strictly excluded from headline.
- **Profile side door (`shares_kofam_or_pfam_profile`, Change 1):** Even after uncapped SW + Foldseek stripping, pairs where the target and a supporting partner hit the same KOfam or Pfam HMM carry nearly all reported dev accuracy (`KO` `shares_profile` `85.9–100%` vs **`shares_none` `0/12,012 = 0.0%`**; `EC4 T2` `85.0%` vs `9.58%`). The headline is strictly `shares_kofam_or_pfam_profile == False` (`shares_none`; `NULL` on banned targets so scorer fills it blindly).
- **Departures from `plans/s1_same_position.md`:** Hand-set thresholds and score weights (not fitted on dev); top-25 neighbours/fam, hub cap `250`, cosine `>= 0.20`, top-40 candidates/fam, top-15 partners and top-5 statements retained; operon exclusion `4` genes in code vs `5` in plan; actual cost `6,891.2` phys-core-hr vs `4,200` estimated; tier alignment revised after `dev_val` had been seen (`16605082 -> 16614776`).

### 3.2 Reach, Controls & Dev Findings (`s1_02_audit.json`, `shares_none` Headline)
- **Reach (`real` `shares_none` top-1 families, `E/F/G/P/R`):**
  - `EC4`: `T1` `1,396` (`103/384/187/722/0`, `951` `new`); `T2` `342,222` (`20,965/105,408/59,042/156,805/2`, `217,147` `new`).
  - `KO`: `T1` `2,161` (`170/527/245/1,219/0`); `T2` `431,588` (`24,503/115,966/66,010/225,105/4`).
  - `GO_MF`: `T1` `3,084` (`232/849/399/1,604/0`, `2,135` `new`, `50` `more_specific`); `T2` `676,483` (`39,894/188,581/104,554/343,449/5`, `474,365` `new`, `8,072` `more_specific`).
  - `TRANSPORTER_SUBSTRATE`: `T1` `908` (`75/258/137/438/0`); `T2` `167,555` (`10,359/55,151/31,750/70,294/1`).
- **Plain negative conclusions on dev (fit and validation parts pooled, with `dev_val` beside it) & Rule 4 controls:**
  - **`KO`:** **`0/33` (`T1`, `val 0/5`), `0/5,721` (`T2`, `val 0/1,148`), `0/6,258` (`T3`, `val 0/1,283`)** on `shares_none` (`100.0%` partner-ceiling miss rate across `F, G, P`) — **no result outside shared-profile pairs**.
  - **`GO_MF`:** **No context signal shown** (`T2` `shares_none` `real` `1,611/6,839 = 23.6%` [`val 311/1,374 = 22.6%`] is below `contig_scrambled` `shares_none` `402/1,372 = 29.3%` and barely above `label_permuted` `shares_none` `892/4,222 = 21.1%`).
  - **`TRANSPORTER_SUBSTRATE`:** **No context signal shown** (`T2` `shares_none` `real` `370/641 = 57.7%` [`val 58/117 = 49.6%`] is below `contig_scrambled` `shares_none` `115/164 = 70.1%`; `T1` `14/15` vs `6/6` `contig_scrambled`; dominated by `CHEBI:5584;hydron`).
  - **`T1` scrambled count retention:** `contig_scrambled` keeps `22.6%–39.0%` of `real` `T1` statement counts (`35.0%–44.3%` on `shares_none`); `genome_scrambled` is `0` on `T1` and `<= 17` on `T2`.
  - **`EC4` (`shares_none`):** `T2` `real` `338/3,527 = 9.58%` (`val 66/702 = 9.4%`) is below `contig_scrambled` `80/482 = 16.6%`. Only `EC4 T1` `shares_none` shows a small possible residual (`12/25 = 48.0%`, `11/23` `dev_train`, `1/2` `dev_val`, `3/8` `targets_ctx_dev` vs `2/9` `contig_scrambled` and `0/5` `label_permuted`).

### 3.3 Blind Sealed Scores & Value Added Over Sequence (`score_requests/ctx_s1/result.md`, `results/ctx_s1.md`)
Scored once on the hidden set (`25,000` families with a hidden KO, `20,000` of them with a hidden EC number [`21,927 P, 1,779 G, 1,294 F`]; all hashes verified; `215,153` rows on hidden/decoy families redacted; `0` banned top partners or supporting partners on the hidden set; `"shares a profile"` computed blindly by the scorer across all `23.1M` families with Pfam/KO profiles [`24,332/25,000` Pfam known]; top-ranked call per family and statement kind):

#### Headline: Partner Shares NO Profile With Target (`shares_none` — Context Evidence Only)
| Arm & Tier | Exact 4-Digit EC Right | Exact KO Right | Stated Error in File (EC / KO) | Observed Error (EC / KO) |
|---|---:|---:|---:|---:|
| **`real`, Tier 1** | **`0 / 5`** | **`0 / 11`** | `43%` / `73%` | `100%` / `100%` *(tiny `n`)* |
| **`real`, Tier 2** | **`87 / 872 (10.0%)`** | **`0 / 1,234 (0.0%)`** | `85%` / `95%` | **`90.0%`** / `100%` *(Rule 9 met)* |
| **`real`, Tier 3** | **`59 / 956 (6.2%)`** | **`0 / 1,471 (0.0%)`** | `91%` / `98%` | **`93.8%`** / `100%` *(Rule 9 met)* |
| `real`, single genus *(excl.)* | `9 / 147 (6.1%)` | `0 / 285 (0.0%)` | `89%` / `96%` | `93.9%` / `100%` |
| `real`, homologous-partner tier *(excl. — stream-flagged homology)* | `35 / 54 (65%)` | `0 / 28` | `5%` / `3%` | — |
| `contig_scrambled`, Tier 2 / Tier 3 | `10 / 83 (12%)` / `17 / 326 (5.2%)` | `0 / 116` / `0 / 520` | — | — |
| `genome_scrambled`, Tier 3 | `0 / 2` | `0 / 2` | — | — |
| `label_permuted`, Tier 2 / Tier 3 | `0 / 405` / `4 / 1,374` | `0 / 464` / `1 / 2,247` | — | — |

- **Per-stratum `real` EC (`shares_none`, top-1):** Tier 2 `P 77/687 (11%)`, `G 10/117 (8.5%)`, `F 0/68 (0.0%)`; Tier 3 `P 38/772 (4.9%)`, `G 10/107 (9.3%)`, `F 11/77 (14%)`. Any-rank (top-5): Tier 2 `90/885`, Tier 3 `98/1,334`.
- **Families `v9.6.1` gives no EC for (`shares_none`):** Tier 2 `83/772 (10.8%)`, Tier 3 `53/857 (6.2%)` (`146` right Tier 2/3 calls cover `58` distinct ECs; most frequent `16%`).
- **Contrast — partner DOES share a profile (`shares_profile` — sequence family, NOT context evidence; never presented as context evidence):** `real` homologous-partner tier EC `6,185/6,564 (94%)` / KO `7,282/7,486 (97%)`; Tier 2 EC `44/66 (67%)` / KO `68/80 (85%)`; Tier 3 EC `29/42 (69%)` / KO `32/45 (71%)`; `contig_scrambled` (`shares_profile`) retains EC `481/536 (90%)` and KO `574/594 (97%)` (`label_permuted` `19/4,308` EC, `4/6,464` KO).
- **Verified conclusions (mandatory wording):**
  - **Verbatim headline:** *"Conserved-neighbour transfer does not predict exact enzyme function (EC or KO) for families without a shared profile: 6-10 % right, same as with gene order shuffled inside the contig."*
  - **Honest negative (Rule 9 met):** Observed EC errors (`90%` T2, `94%` T3) match stated errors (`85%`, `91%`), and KO is `0 / 2,716` across Tiers 1–3 (noting scorer's reading that KO zero is partly by construction since a right KO implies sharing the target's KO profile, whereas EC does not have this problem and tells the same story). Tier 1 is almost empty on the hidden set (`0/5` EC, `0/11` KO).
  - **Not a gene-order signal:** Within-contig shuffling gives the same EC accuracy (`12%` T2, `5.2%` T3) on fewer calls (`83+326` vs `872+956`); above `label_permuted` (`4/1,779`), reflecting contig co-location rather than conserved adjacency.
  - **Unscored & release decision:** `GO_MF` and `TRANSPORTER_SUBSTRATE` were not scored on hidden families (no hidden key; already negative on dev controls). Top-1 EC reach on hidden families: `7,230` homologous, `1,123` T2, `1,213` T3 (`403 / 472 / 515` decoys). **No release recommendation for S1 function calls; partner pairs may be reported as label-free `"conserved neighbour"` statements only.**

---

## 4. Stream S2 — Genomic Region / Neighbourhood -> Pathway Module (`s2_neighbours_process`)

### 4.1 What Was Run, Definitions & Departures
- **Frozen archive (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/`):** `s2_neighbours_process_predictions.parquet` (`41,422,494` rows, SHA-256 `e5e1c948…`), `s2_audit.json` (`037b1b4b…`), `FROZEN.json`. Zero leaks (`0` banned donors, `0` banned seq leaks).
- **Method & exact definitions:** Votes `KEGG_MODULE` and `GO_BP` (`IA >= 2.0`) from non-banned conserved operon/same-strand neighbours (`1.5x` weight for `op60` vs `w3_ss`), retaining top `5` statements per `(fam_id, arm, statement_kind)`. `n_genera` is `MAX(n_genera)` across agreeing neighbour pairs (edges enter at `n_lineages >= 2`; tiers gate on `n_genera`: `T1` `>= 5` agreeing neighbours, `>= 50%` vote, `>= 3` genera; `T2` `>= 4`, `>= 35%`, `>= 2` genera; `SINGLE_GENUS` excluded). Per-stratum `stated_error_dev` fitted strictly on `dev_train` (`F, G, P` separate; `E, R` pooled fallback).
- **Departures from `plans/s2_neighbours_process.md`:** Fixed genus-gated tiers instead of agreement-bin x lineage grid; no GO IC `>= 2` vs `>= 4` split; `label_permuted` matched on genus-count decile only (not degree); `1.5x` `op60` weight; added non-headline `T4_SINGLE_NEIGHBOR_GE3GEN`; top-5 retention; `genome_scrambled` 4th arm; `not_comparable_kegg_vs_go` for KEGG vs `v9.5` GO_BP; `GO_BP` `contradicts` compares only against the single top `v9.5` term.

### 4.2 Reach, What Context Adds, Controls & Dev Calibration (`s2_audit.json`, Frozen Table)
- **Reach (`real` top-1 families, all families `E/F/G/P/R`):**
  - `KEGG_MODULE T1`: **`105,564`** (`9,376 / 33,646 / 31,732 / 30,810 / 0`); `T2`: **`71,876`** (`4,865 / 21,267 / 18,067 / 27,677 / 0`).
  - **What context adds vs `v9.5` process calls (`seq_comparison` split from frozen table):**
    - `KEGG_MODULE T1` (`105,564`): **`70,535`** have no `v9.5` GO_BP process call (`new`), **`29,961`** are `"not comparable"` (`not_comparable_kegg_vs_go`), and **`5,068`** are redacted (`REDACTED_EVAL_SET`).
    - `KEGG_MODULE T2` (`71,876`): **`52,533`** have no `v9.5` GO_BP process call (`new`), **`16,594`** are `"not comparable"`, and **`2,749`** are redacted.
    - **Critical caveat:** **`"new"` here compares only against `v9.5` GO_BP and does NOT mean `"no KEGG module from the family's own profile hit"`** — `30,810` Tier-1 and `27,677` Tier-2 families are in the profile-labelled stratum `P`, and how many called families lack an own-profile KEGG module (or overlap with `v9.6.1` pathway calls) was not computed.
  - `GO_BP T1` *(unscored)*: **`612,517`** (`45,413 / 195,092 / 144,297 / 227,715 / 0`); `T2`: **`518,233`** (`28,182 / 141,243 / 100,371 / 248,436 / 1`).
- **4-arm catalog control counts (both Tier 1 and Tier 2):**
  - `contig_scrambled`: retains **`35.2%`** of `real` KEGG T1 (**`37,126 / 105,564`**) and **`51.5%` (`51%`)** of `real` KEGG T2 (**`37,013 / 71,876`**), plus `31.1%` of `real` GO_BP T1 (`190,498 / 612,517`) and `58.9%` of `real` GO_BP T2 (`305,005 / 518,233`). Even on `n_genera_ge10contig >= 3`, `contig_scrambled` retains **`34.4%`** (`35,698 / 103,652`) KEGG T1 and **`29.4%`** (`174,239 / 592,156`) GO_BP T1, with dev accuracy matching `real` on T1.
  - `genome_scrambled` *(catalog; `0` T1–T2 is hidden-set only)*: **`387`** (`0.37%`) KEGG T1 and **`2,700`** (`3.76%`) KEGG T2 (`4,786` [`0.78%`] GO_BP T1, `80,444` GO_BP T2).
  - `label_permuted` *(catalog; `0` T1–T2 is hidden-set only)*: **`0`** KEGG T1 and **`31`** (`0.043%`) KEGG T2 (`25,168` [`4.1%`] GO_BP T1, `182,331` GO_BP T2; `13–21%` ancestor-match floor on GO_BP dev).
- **Per-stratum `stated_error_dev` (fitted on `dev_train`; `dev_clean_all` is `82%` `F/G` vs `targets_ctx.tsv` `88%` `P`):**
  - `KEGG_MODULE T1`: `F 0.1578`, `G 0.1645`, `P 0.1813` (`T2`: `0.2982 / 0.3921 / 0.3093`).
  - `GO_BP T1`: `F 0.2599`, `G 0.2829`, **`P 0.4249`** (`T2`: `0.4855 / 0.5387 / 0.5851`).

### 4.3 Blind Sealed Scores & Value Added Over Sequence (`score_requests/ctx_s2/result.md`, `results/ctx_s2.md`)
Scored once on the hidden set (truth = KEGG modules of the hidden KO [`3,146` KOs have a module]; `6,321` scorable hidden families [`5,525 P, 461 G, 335 F`], `384` distinct true modules, most common `2.8%`; all hashes verified; `169,155` rows on hidden/decoy families redacted; `0` banned donors supporting any hidden row; top-ranked KEGG-module call per family):

| Arm & Tier | Right (Top-1) | Error Stated in File | Observed Error (Rule 9) |
|---|---:|---:|---:|
| **`real`, Tier 1** | **`265 / 318 (83.3%)`** | `17.3%` | **`16.7%`** *(Rule 9 met overall; `F`: `21.3%` vs `15.8%`)* |
| **`real`, Tier 2** | **`115 / 170 (67.6%)`** | `32.6%` | **`32.4%`** *(Rule 9 met overall; `F`: `5/11` right)* |
| `real`, Tier 3 *(weak)* | `302 / 538 (56.1%)` | `39.5%` | `43.9%` |
| `real`, Tier 4 *(weak)* | `328 / 757 (43.3%)` | `59.5%` | `56.7%` |
| `real`, single genus *(not headline)* | `97 / 173 (56.1%)` | `42.2%` | `43.9%` |
| `contig_scrambled`, Tier 1 / 2 / 3 / 4 | `73/82 (89%)`, `38/64 (59%)`, `147/308 (48%)`, `162/447 (36%)` | — | — |
| `genome_scrambled`, Tier 1–2 *(hidden-set only)* / 3 / 4 | `0` *(catalog: `387` T1, `2,700` T2)* / `1/112` / `1/80` | — | — |
| `label_permuted`, Tier 1–2 *(hidden-set only)* / 3 / 4 | `0` *(catalog: `0` T1, `31` T2)* / `0/49` / `5/1,047` | — | — |

#### Strict Non-Homology & Per-Stratum Cuts (`real` Arm, KEGG Modules)
| Cut | Tier 1 | Tier 2 | Tier 3 | Tier 4 |
|---|---:|---:|---:|---:|
| **No neighbour shares a profile with target** | **`217 / 268 (81%)`** | **`92 / 146 (63%)`** | `244 / 471 (52%)` | `256 / 671 (38%)` |
| No neighbour has target's KO | `228 / 280 (81%)` | `100 / 154 (65%)` | `255 / 490 (52%)` | `267 / 694 (38%)` |
| A neighbour has target's KO | `37 / 38` | `15 / 16` | `47 / 48` | `61 / 63` |
| **Stratum `P` / `G` / `F`** | **`156/188` / `72/83` / `37/47`** | `85/123` / `25/36` / **`5/11`** | `242/436` / `36/64` / `24/38` | `264/619` / `39/85` / `25/53` |

- The `265` right Tier 1 calls cover `82` distinct modules (most frequent `17%`).
- **Verified conclusions (mandatory wording):**
  - **Verbatim headline:** *"For families with a tier-1 neighbourhood call, the KEGG module is right in 83 % of cases on hidden families (265/318; 81 % when no neighbour shares a profile). Calls exist for 5 % of scorable families."*
  - **Works, not carried by sequence family, and Rule 9 met overall (per-stratum caveats):** Overall Tier 1 (`83.3%`, obs error `16.7%` vs `17.3%` stated) and Tier 2 (`67.6%`, obs `32.4%` vs `32.6%` stated) far exceed most-common-module chance (`2.8%`), across-genome shuffle (`~1%` hidden; `0` hidden-set T1–2 calls, `387` T1 / `2,700` T2 catalog), and label-permuted (`~0.5%` hidden; `0` hidden-set T1–2 calls, `0` T1 / `31` T2 catalog), and remain strong with all shared-profile neighbours removed (`81%` T1, `63%` T2). **Per-stratum on families without profile labels (stratum `F`):** Tier 1 is **`37/47` (`78.7%`, a `21%` observed error against `15.8%` stated)**, whereas **Tier 2 rests on only `5/11` right (`45.5%`; `54.5%` observed error vs `29.8%` stated)** — **do NOT recommend Tier 2 for stratum `F` on this evidence** (`P`: `85/123 [69%]`, `G`: `25/36 [69%]`).
  - **Rule 4 call — region, NOT gene order:** Shuffling gene order within the contig preserves accuracy (`73/82 = 89%` T1) on about a quarter of hidden calls (`82` vs `318`; catalog keeps `35%` T1 [`37,126`] and `51%` T2 [`37,013`]). Predictive power comes from the set of genes on the same stretch of DNA, with conserved adjacency adding reach; wording MUST be **`"genomic region / neighbourhood"`**, NOT `"conserved gene order"` or `"operon"`.
  - **Reach, weak tiers, & unscored items:** Small reach on scorable hidden families (`318/6,321 = 5.0%` T1, `488/6,321 = 7.7%` T1+T2, `1,783/6,321 = 28%` any headline tier; incl. unscorable hidden families, top-1 reach is `500` T1 [`83` decoys] and `308` T2 [`67` decoys]). Tier 3 (`56%`) and Tier 4 (`43%`) are `"weak"` and need their own label. `GO_BP` (`131,706` of `169,155` hidden rows; no hidden key) is **unscored and NOT recommended for release**; how many called families lack an own-profile KEGG module (and overlap with `v9.6.1` pathway calls) was not computed.
  - **Release decision (conditional):** **S2 Tier 1 KEGG-module calls (noting stratum `F` `37/47`, `21%` observed error vs `15.8%` stated) and Tier 2 KEGG-module calls ONLY outside stratum `F` (do NOT recommend Tier 2 for stratum `F` on `5/11`) are fit for a release recommendation, conditional on computing the count of called families without an own-profile KEGG module** (agreement with KEGG modules is agreement with a curated annotation, not experimental confirmation).

---

## 5. Stream S3 — System-Associated Regions Without Own Profile Match (`s3_system_members`)

### 5.1 What Was Run, Masking & Mandatory Caveats
- **Frozen archive (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s3_system_members/`):** `s3_system_members_predictions.parquet` (`1,586,634` rows, SHA-256 `7963cec0…`), `s3_dev_oof_eval.parquet` (`e8557134…`), `s3_masked_anchors.parquet` (`e9002491…`), `s3_masked_anchors_perm.parquet` (`fad929f8…`), `s3_calibrator.json` (`1b2bc0e7…`), `s3_audit.json` (`7370b9cc…`), `FROZEN.json`.
- **Integrity:** `banned_anchor_leaks = 0`, `banned_seq_leaks = 0`, `same_fold_dev_anchor_leaks = 0`, `uncalibrated_serr_leaks = 0` (`stated_error_dev = NULL` on ALL `E`, `P`, `R`, and non-banned `NO_OWN_PROFILE_HIT` rows). Carried-over frozen Stage B `b4a_rules_*` arms were not rebuilt with the expanded `165,902` banlist (`36`, `33`, `5` cross-list anchors disclosed; `0` from `targets_systems.tsv` `sealed`).
- **Method:** Built `2,668,737` clean non-banned system-anchor families (`3,695,335` rows) from DefenseFinder/PADLOC/AMRFinder/Bakta_Expert, physically removing all `165,902` banned families (incl. `6,278` `targets_systems.tsv` sealed+decoys) and deleting each family's own profile hit during 5-fold fold-masked dev CV (best-of-5 selection rule matching frozen table). Evaluated `s3_lineage_synteny` across 4 arms alongside `b4a_rules`.
- **Mandatory captions:**
  - *Error rate (`F | T1: 0.1048`, `G | T1: 0.0731`) is inferred from masked members, which do have a profile match and may differ from families without a profile hit.*
  - *Only TPR and FPR transfer to the catalog base rate; 10:1 dev precision is not catalog precision.*
  - *Anchors are lenient single-profile hits (`PADLOC:mads` covers `328,246` anchor families and is the top `NO_OWN_PROFILE_HIT` `T1` headline statement with `296` families).*

### 5.2 Reach, Controls & Expected Chance Calls (`s3_audit.json`)
- **Headline Tier `T1_MULTI_ANCHOR_GE85_GE3GEN` (`s3_lineage_synteny_real`, top-1 families):** **`19,749`** total = **`4,129` `NO_OWN_PROFILE_HIT`** (`E=187, F=1,754, G=1,315, P=873`; `3,817` `new`, `310` `not_comparable_sys_vs_go_bp`, `2` `confirms`) + `14,760` `HAS_OWN_PROFILE_HIT` + `860` `REDACTED_EVAL_SET`.
- **Base-rate chance-call reality check (`NO_OWN_PROFILE_HIT` = REACH ONLY):** Across `4,089,552` non-banned `NO_OWN_PROFILE_HIT` families with any `op60` candidate, the best-of-5 fold-masked `dev_neg` `T1` FPR (`137/41,660 = 0.329%`; per-stratum `E 0.188%, F 0.433%, G 0.436%, P 0.111%`) implies **`7,957.5` expected chance calls** (`13,448.6` at pooled rate) vs **`4,129` observed `NO_OWN_PROFILE_HIT` families** (`E: 187 vs 241.3`, `F: 1,754 vs 2,545.6`, `G: 1,315 vs 1,900.5`, `P: 873 vs 3,270.1`). Therefore `NO_OWN_PROFILE_HIT` `T1` families are presented strictly as **reach only** (`stated_error_dev = NULL`).
- **4-arm controls:**
  - `contig_scrambled` retains **`39.1%`** of real dev recall at `>= 0.85` (`610/1,561`), **`32.7%`** of real `T1` dev recall (`408/1,247`), **`20.3%`** of catalog `T1` families (`4,016/19,749`), and **`10.2%`** of `NO_OWN_PROFILE_HIT` `T1` (`420/4,129`).
  - `genome_scrambled` yields `0` `T1` families (`0.00%`).
  - `label_permuted` yields `14` `T1` families (`12` `NO_OWN_PROFILE_HIT = 0.29%` — note two random families rarely share a system type in `T1`, making `contig_scrambled` the informative `T1` control), whereas single-anchor `T2` (`73.8%`) and `T3` (`58.0%`) fail `label_permuted` on `NO_OWN_PROFILE_HIT` and are strictly excluded from headline.

### 5.3 Blind Sealed Scores & Comparison to `b4a_rules` (`score_requests/ctx_s3/result.md`, `results/ctx_s3.md`)
Scored once on the hidden half of `targets_systems.tsv` (`1,278` hidden system families [`F 606, G 671, E 1`] + `5,000` decoys; all hashes verified; `0` anchor leaks, all `12,313` listed rows redacted):

| Arm & Cut | Hidden Called | Decoys Called | Exact Type Right (Top-1) | Any-of-5 Right |
|---|---:|---:|---:|---:|
| **`s3_lineage_synteny_real`, Tier 1** | **`367 / 1,278 (28.7%)`** | **`7 / 5,000 (0.14%)`** | **`112 / 367 (30.5%)`** | `157 / 367 (42.8%)` |
| `s3_lineage_synteny_real`, `score >= 0.85` | `448 (35.1%)` | `8` | `120 / 448 (26.8%)` | `185` |
| `s3_lineage_synteny_real`, `score >= 0.50` | `743 (58.1%)` | `54 (1.1%)` | `170 / 743 (22.9%)` | `317` |
| `contig_scrambled`, Tier 1 | `138` (`37.6%` of real) | `2` | `35 / 138 (25.4%)` | `49` |
| `genome_scrambled` / `label_permuted`, Tier 1 | `0` / `0` | `0` / `0` | — | — |
| `s3_lineage_synteny_real`, Tier 2 / Tier 3 *(excl.)* | `473` / `417` | `20` / `33` | `63 (13.3%)` / `53 (12.7%)` | `101` / `68` |
| `b4a_rules_real` (v9.6), `>= 0.85` / `>= 0.50` | `235 (18.4%)` / `434 (34.0%)` | `5` / `54` | **`132/235 (56.2%)`** / **`244/434 (56.2%)`** | `145` / `293` |
| `b4a_rules` (v9.6), both controls, any cut | `1–101` | `1–368` | `0` | `0` |

- **Per-stratum Tier 1:** `F` `163/606` called, `6/2,570` decoys, type `50/163`; `G` `204/671` called, `1/1,463` decoys, type `62/204` (`41` distinct right types, largest `12`).
- **Verified conclusions (mandatory wording):**
  - **Detection holds:** `29%` (`367/1,278`) of hidden system families at `0.14%` (`7/5,000`) decoys in Tier 1 (`genome_scrambled = 0`, `label_permuted = 0`). Stated detection error (`0.07–0.10`) is met at this list's `1 : 3.9` mix (`7/374`) but does not transfer to the catalog base rate.
  - **Exact type is NOT reliable (`30%` exact):** Top-1 exact type is `30.5%` vs `56.2%` for the old `v9.6` rules at lower reach (`120` vs `132` right types at `>= 0.85`). No `"stated error"` is given for exact type.
  - **Rule 4 (`contig_scrambled`) NOT passed for gene order:** Within-contig shuffling keeps `38%` (`138/367`) of Tier 1 calls at `25.4%` type accuracy. The evidence supports **`"system-associated region"`** (`"found in a genomic region with system X genes"`), NOT `"member of system X"` or `"new system members"`.
  - **Scope & limits:** Tier 2 and Tier 3 stay out of headline (`13%` type); `4,129` `NO_OWN_PROFILE_HIT` Tier 1 families remain **reach only** (every hidden family has a profile hit by construction); agreement with profile-based labels is not experimental confirmation; sequence similarity between a hidden family and its anchors was not checked by the scorer.

---

## 6. Stream S4 — Physical Complexes & Tightly Coupled Subunits (`s4_complex_subunits`)

### 6.1 What Was Run, Uncapped *E. coli* Mapping & Mandatory Caveats
- **Frozen archive (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s4_complex_subunits/`):** `s4_complex_pairs.parquet` (`50,719,217` rows, SHA-256 `c788c638…`), `s4_complex_subunits.parquet` (`4,627,014` rows, SHA-256 `b209cbe5…`), `s4_members_vs_sprot.parquet` (`8,574,534` rows, `924,753` families, 6 strictly label-free columns, SHA-256 `37eb371c…`), `s4_01_boltz_audit.json`, `s4_02_audit.json`, `s4_04_uncapped_audit.json`, `FROZEN.json`.
- **Uncapped *E. coli* search & complete banlist:** Re-searched `13,542,588 / 13,542,591` S4 reps with `DIAMOND --sensitive --id 50 --max-target-seqs 0` against `1,140/1,141` banned+dev *E. coli* Swiss-Prot accessions (`+72,266` recovered hits), expanding the S4 banlist to **`232,412`** families (`banned_donor_leaks_uncapped = 0`, `banned_seq_leaks_uncapped = 0`).
- **Three arms:**
  - **Arm 1 (`arm1_spacing`):** Conserved overlapping / `<= 10 nt` same-strand pairs gated on post-inspection `dir_consistency >= 0.90` (`T1_OVERLAP_NEG_GE5GEN`, `T2_TIGHT_LE10NT_GE10GEN`), plus `contig_scrambled`, `genome_scrambled`, and same-strand adjacent `gap > 50 nt` (`arm1_adj_gap_gt50_neg`). `T3` and `T4` failed scrambled-count controls (`60%–158%`) and are excluded from headline.
  - **Arm 2 (`arm2_boltz`):** All `9,957` existing Boltz-2 pair structures (`8,457` real + `1,500` `HARD_DECOY`). Disclosed: thresholds picked on the same `1,500` `HARD_DECOY` pairs (`n_paired_msa_median = 0` decoy vs `5–7` real); `0` Boltz pairs overlap `s4_dev_complexes.tsv` (`stated_error_dev = 0.50` uncalibrated); `RETRON_TRIPARTITE` `0/585` at `T1+T2`.
  - **Arm 3 (`arm3_combined`):** Overlap of Boltz contact with conserved spacing. Disclosed: `6,072/8,457` (`71.8%`) of real Boltz pairs carry conserved spacing by selection, while `0/1,500` `HARD_DECOY` pairs can pass the spacing gate by construction; on `HARD_DECOY` alone, Arm 3's contact thresholds hit `14/1,500` (`0.93%`) strong and `71/1,500` (`4.73%`) cumulative.
- **Departures & mandatory captions:** Renamed KEGG subunit statements to `KEGG_COMPLEX_KEYWORD_MODULE` (keyword-selected, not curated physical complexes); non-exact GO_CC matches vs `v9.5` marked `not_comparable_cc_vs_v95`. *Small single-organism E. coli K-12 key (`141` hidden complexes), wide intervals, says little about non-E. coli complexes; agreement with curated annotation is not experimental confirmation.*

### 6.2 Catalog Reach & Control Counts (`s4_04_uncapped_audit.json`)
*(Note: Dev error estimates stored in the file [`21%` T1, `14%` T2] failed Rule 9 on the blind key and are replaced everywhere by the observed blind error rates **`32%` (`25–40%`) for Tier 1** and **`40%` (`29–52%`) for Tier 2** in Section 6.3.)*
- **Arm 1 headline catalog reach (`s4_complex_pairs.parquet`):**
  - `T1_OVERLAP_NEG_GE5GEN`: **`1,666,202`** `real` pairs (`E=75,585, F=327,303, G=235,638, P=348,121, R=16` unique families — a reach figure) vs `2,046` `contig_scrambled` (`0.12%`) and `356` `genome_scrambled` (`0.02%`).
  - `T2_TIGHT_LE10NT_GE10GEN`: **`129,450`** `real` pairs (`E=9,148, F=62,316, G=43,437, P=37,314`) vs `3` `contig_scrambled` (`0.002%`) and `0` `genome_scrambled` (`420,321` `arm1_adj_gap_gt50_neg`).
- **Arm 2 & Arm 3 pairs (not testable on hidden key):** Arm 2 `T1` `649` real (`7.67%`) vs `2` `HARD_DECOY` (`0.13%`), `T2` `475` (`5.62%`) vs `18` (`1.20%`); Arm 3 `T1` `800` real, `T2` `621` real.
- **1-hop subunit transfer (`s4_complex_subunits.parquet`, unscored on hidden key):** `arm1_spacing_real` `GO_CC_COMPLEX` `T1` `172,358` rows (`97,501` fams) vs `306`/`87`/`148,127` controls; `T2` `13,721` rows (`10,710` fams) vs `1`/`0`/`11,833`. `KEGG_COMPLEX_KEYWORD_MODULE` `T1` `16,065` rows (`9,021` fams), `T2` `1,868` (`1,475` fams).

### 6.3 Blind Sealed Scores on 141 Held-Out *E. coli* Complexes (`score_requests/ctx_s4/result.md`, `results/ctx_s4.md`)
Scored once on the `141` held-out *E. coli* K-12 Complex Portal complexes (`374` proteins, `1,220` distinct protein pairs [`1,362` with multiplicity]; `353` proteins map to `5,892` catalog families at `>= 50%` id, `>= 70%` cov; all hashes verified):

| Arm & Tier | Distinct Pairs Right | 95% CI | Raw Family Pairs Right | Observed Error (Rule 9: Replaces Failed Dev Estimate) |
|---|---:|---|---:|---|
| **`real`, Tier 1** (overlapping, `>= 5` gen) | **`102 / 150 (68%)`** | `60–75%` | `1,109 / 1,825` | **Observed `32%` (`25–40%`)** *(failed dev estimate `21%`)* |
| **`real`, Tier 2** (`<= 10 nt`, `>= 10` gen) | **`46 / 77 (60%)`** | `48–71%` | `159 / 382` | **Observed `40%` (`29–52%`)** *(failed dev estimate `14%`)* |
| `real`, Tier 3 / Tier 4 *(excl. headline)* | `101 / 166 (61%)` / `95 / 169 (56%)` | `53–68%` / `48–64%` | `742/1,443` / `518/994` | Observed `39%` / `44%` *(dev `32%`/`33%`)* |
| `real`, single genus | `34 / 53 (64%)` | `50–77%` | `71 / 115` | — |
| `arm1_adj_gap_gt50_neg`, Tier 2 | `27 / 95 (28%)` | `20–39%` | `99 / 394` | — |
| `arm1_adj_gap_gt50_neg`, Tier 3 / 4 | `61 / 266 (23%)` / `74 / 370 (20%)` | — | — | — |
| `contig_scrambled`, Tier 3 / 4 *(T1 `3`, T2 `0`)* | `568 / 4,783 (12%)` / `506 / 4,799 (11%)` | — | — | — |
| `genome_scrambled`, Tier 3 / 4 *(T1 `1`, T2 `0`)* | `424 / 5,340 (8%)` / `475 / 7,286 (7%)` | — | — | — |
| Base rate (any two hidden-complex proteins) | `1,154 / 62,128 (1.9%)` | — | — | — |

- **Verified conclusions (mandatory wording):**
  - **Signal is real:** **`60–68%` of conserved overlapping or tightly spaced pairs fall in the same curated *E. coli* complex (hidden key, `141` complexes)**, against `28%` for adjacent pairs with a wider gap (`gap > 50 nt`), `7–12%` for shuffled gene order (`3` and `1` scorable shuffled pairs at T1, `0` at T2), and `1.9%` random base rate.
  - **Observed error rates (`32%` Tier 1, `40%` Tier 2; Rule 9 FAILED):** The dev estimates (`21%` T1, `14%` T2) were too optimistic and must NOT be used; the observed error rates are **`32%` (`25–40%`) for Tier 1** and **`40%` (`29–52%`) for Tier 2** (hidden-set observations on one organism, not calibrated values), and Tier 2 is NOT more reliable than Tier 1.
  - **Genus count & recall:** Tier 4 (`56%`) and single-genus (`64%`) sit inside the Tier 1/2 intervals (spacing itself drives the signal on this key). Recall on the hidden key is small (`103/1,220 = 8%` pairs across `74/141` complexes in T1+T2; `143` pairs / `82` complexes across all tiers).
  - **Untestable / unscored arms:** **Arm 2 & Arm 3 (Boltz pair structures) are NOT testable (`0 / 9,957` hit the hidden key)**; GO_CC subunit transfer was not scored (no hidden term key); *E. coli*-adjacent-only recall was not computed.
  - **Mandatory caveats:** One organism's biology, small key, wide intervals; says little about complexes without an *E. coli* counterpart; curated annotation, not experimental confirmation by us (`"wrong"` means not in the same curated complex, not proven non-binding); the `1.67M` Tier 1 catalog pairs are a reach figure.

---

## 7. Stream S5 — Phylogeny- & Source-Controlled Habitat & Measured-Trait Associations (`s5_habitat_traits`)

### 7.1 What Was Run, Controls & Departures
- **Frozen archive (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s5_habitat_traits/`):** `s5_habitat_traits_predictions.parquet` (`20,151,648` B, SHA-256 `97768688…`), `s5_02_cmh_audit.json` (`61fd398e…`), `FROZEN.json`.
- **Method:** Stratified Cochran–Mantel–Haenszel (CMH) over `(genus_id, source_db, comp_bin)` across `11,875,942` families (`n_genera >= 3`) against `35` habitat biomes (`253,053` habitat-labelled genomes; `7,189` clones collapsed), `7` habitat extremes (`38,139` genomes), and `155` BacDive/ProTraits measured assays (`2,324` BacDive + `499` ProTraits matched strains). Fixed pre-specified cut-offs requiring split-phylum replication (`z >= 2.576` in both phylum halves) AND `>= 2` independent source collections (`z >= 1.96`).
- **Controls & caveats:** `phylo_corrected_clade_permuted` permutes labels inside `(genus_id, source_db, comp_bin)` — it validates CMH calibration under the within-stratum null, **not** absence of confounding between related species of one genus sampled in one study. The second control (family-ID swap) has the same row count as real by construction and tests nothing here, so it is omitted from all tables. Uncorrected CMH hits are matched `91%–100%` by the within-stratum null (`s5_02_cmh_audit.json`). Absent columns (`seq_only_call`, `seq_comparison`, `score`, `stated_error_dev`) and departures (`>= 300` biome rep floor, `>= 3` genera, no tax-family strata, no 5-fold split, `ATB` `comp_bin = 'unassessed'`) are documented in `FROZEN.json`.

### 7.2 Reach & Power-Limited Negative on Measured Traits (`s5_02_cmh_audit.json`)
- **Habitat biomes (`HABITAT_BIOME`, wording strictly `"associated with habitat X after correcting for relatedness and data source"`, no function claim):**
  - Headline `T1 + T2`: **`1,665`** real rows (`604` `T1` + `1,061` `T2`) vs **`3`** `phylo_corrected_clade_permuted` (`1` `T1` + `2` `T2`). *(Caveat: within-genus label permutation does not rule out confounding between related species of one genus sampled in one study.)*
  - Distinct families: **`571` `T1`**, **`1,011` `T2`**, **`1,554` `T1 ∪ T2`** (unchanged whether or not nested `desert-arid` [`26`] and `chicken-gut` [`21`] subsets are excluded). Largest targets: human gut (`237`), engineered wastewater (`215`), cow rumen (`160`), freshwater (`133`), pig gut (`122`).
  - Per-stratum (`T1` / `T2` rows [distinct families]): `E 7/16 [6/16]`, `F 373/662 [348/624]`, `G 165/325 [158/313]`, `P 59/58 [59/58]`.
- **Habitat extremes (`HABITAT_EXTREME`):** `5` real (`1` `T1`, `4` `T2`, all `arid`) vs `0` clade-permuted.
- **Measured traits (`TRAIT_BACDIVE_ENZYME` & `TRAIT_PROTRAITS_CARBON`) — Power-Limited Negative:** Only `31` BacDive enzyme assays and `0` ProTraits carbon assays passed `>= 10+ / >= 10-` & `>= 2` discordant strata (`8/31` lack an EC number; `cytochrome oxidase` carries retired EC `1.9.3.1`). Result: **`0` replicated `T1+T2` hits**; `29` exploratory `T3_TRAIT_EXPLORATORY` rows (`1 E, 21 F, 7 G`) vs `10` clade-permuted.

### 7.3 Scorer Recount & Blind Check of Trait Arm (`score_requests/ctx_s5/result.md`, `results/ctx_s5.md`)
- **All counts reproduced identically** from frozen `s5_habitat_traits_predictions.parquet` (`97768688…`, `358,605` rows): `1,665` habitat headline rows (`604` strong, `1,061` second tier; `571` and `1,011` families) vs `3` in the within-`(genus, source, completeness)` permutation; every real headline row verified to satisfy all stated cuts (`>= 3` discordant genera, `>= 2` phyla, `>= 2` source collections, `q <= 0.01`, `OR >= 2.0`, both phylum halves, `0` single-genus).
- **Enzyme-trait blind check:** **Not testable** (`0` trait rows fall on a hidden family); with `0` replicated rows, the measured-trait arm is confirmed as a power-limited negative.
- **Mandatory reading:** Habitat associations are statistically sound against the within-stratum control and survive source-collection and completeness stratification, but they are **associations, not function statements** (nothing says what any of the `1,554` families does). Association statistics were recounted from the frozen table, not recomputed from genomes.

---

## 8. Stream S6 — Within-Species Locus Replacements & Accessory Units (`s6_within_species`)

### 8.1 What Was Run, Mandatory 200-Genome Cap & Departures
- **Frozen archive (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s6_within_species/`):** `s6_swaps_predictions.parquet` (`334,171` rows, SHA-256 `7ea22d46…`), `s6_accessory_units_predictions.parquet` (`2,541,487` rows, SHA-256 `48b0d1e2…`), `s6_01_select_audit.json`, `s6_03c_finalize_audit.json`, `s6_05_audit.json`, `FROZEN.json`. Zero leaks (`banned_donor_leaks = 0`, `banned_seq_leaks = 0`; held-out species accuracy never inspected).
- **Scope:** ALL `882` named AllTheBacteria species with `>= 20` HQ genomes (`17` phyla, `206` genera; `81,083` selected HQ genomes; `310,618,118` Pyrodigal ORFs). **Mandatory 200-genome cap disclosure:** every mega-species with `> 200` HQ genomes is deterministically stratified-sampled to `200` HQ genomes per species. Membership-only mapping (`>= 50%` id, `>= 80%` cov) mapped `78.5%` of ORFs to GSPA families and clustered the remaining `66.7M` ORFs into `2,480,062` `WS*` families. Authoritative scorer split (`public/s6_species_split.tsv`): `472` tuning species (`102` genera) vs `410` held-out species (`104` genera), `0` shared genera.
- **Homology filtering:** `DIAMOND blastp --ultra-sensitive -e 1e-3` covered `100%` (`57,803/57,803`) of swap families (`41,699` pairs); Foldseek covered the `2,278` (`3.94%`) with 3Di profiles (`431` pairs); all `41,695` homologous real pairs are flagged and excluded from headline.
- **Disclosures & departures:** `SINGLE_SPECIES_ONLY` contains `2` 2-species pairs (`cooccur > 0.10`) and `1,733` pairs strictly above `0.05` (up to `0.15`); top-3 alphabetical label cap per donor/kind; `EC4/KO/SUB` rows labelled `more_specific` against `v9.5` GO_MF are NOT comparable to GO_MF (only `new` is strict gain); `contig_scrambled` and `genome_scrambled` cannot generate swaps by construction (only `moved_var_scrambled` and `label_permuted` test swaps); `stated_error_dev` is uncalibrated wherever tuning-only dev has `0–2` pairs.

### 8.2 Reach & Controls (`s6_05_audit.json`)
- **Within-species locus replacements (`s6_swaps_predictions.parquet`) — Near-Negative at Cross-Genus Scale:**
  - Multi-genus non-homologous swaps (`n_genera >= 2`): ONLY **`44`** `T1` (`7` tuning, `8` heldout, `29` both) + **`1`** `T1B` = **`45`** pairs (`0` `moved_var_scrambled`), producing `27` directed function rows across `20` targets.
  - Single-genus non-homologous swaps (excluded from Change A headline): `1,159` `T2` + `45` `T3` multi-species (`0` `moved_var_scrambled`), plus `48` multi-slot (`4` control) and `59,188` `SINGLE_SPECIES_ONLY` (`31` `moved_var_scrambled`, `1,909×` drop). *(No accuracy figure is claimed for unrelated replacements; looser tuning-dev numbers are dropped per scorer instruction.)*
- **Within-species accessory units (`s6_accessory_units_predictions.parquet`) — Reach Only (No Accuracy Test):**
  - Multi-genus (`is_single_genus = False`): `T1` `61,350` real vs `2,169` `contig_scrambled` (`3.54%`) / `1` `moved_var` / `0` `genome_scrambled`; `T2` `37,636` vs `770` (`2.05%`); `T2B` `3,625` vs `131` (`3.61%`).
  - Single-genus: `T3` `231,796` (`1.89%` `contig_scr`), `T4` `51,237` (`2.06%`), `SINGLE_SPECIES_ONLY*` `1,990,532` (`7.59%`).

### 8.3 Blind Sealed Scores (`score_requests/ctx_s6/result.md`, `results/ctx_s6.md`)
Scored once on the hidden half of `targets_ctx.tsv` (hashes verified; `0` label-donor leaks across `1,566` pair rows; all `592` rows on listed families redacted):

| Category | `real` | `label_permuted` |
|---|---:|---:|
| Unrelated protein replacement, `n_genera >= 2` tiers | **`0` scorable** | `0` |
| Unrelated protein replacement (`SINGLE_SPECIES_ONLY`), `EC4` statements right | `1 / 1` | `0 / 1` |
| Unrelated protein replacement (`SINGLE_SPECIES_ONLY`), `KO` statements right | `1 / 5` (`1` of `4` fams) | `0 / 4` |
| Related protein replacement *(homologous, excluded from headline)*, `EC4` | `21 / 23` (`19` of `19` fams) | `0 / 8` |
| Related protein replacement *(homologous, excluded from headline)*, `KO` | `45 / 49` (`20` of `23` fams) | `0 / 40` |

- **Verified conclusions (mandatory wording):**
  - **`"Within-species replacement by unrelated proteins: 45 cross-genus pairs in 882 species; not testable on hidden families."`** Five families in the single-species tier (`1/1` EC4, `1/5` KO) are too few for any rate; no accuracy figure is reported for unrelated replacements.
  - **Locus logic works for homologs, not as a context gain:** Homologous replacements transfer labels at `~90%` (`21/23` EC4, `45/49` KO vs `0` permuted), but sequence search already finds these proteins.
  - **Accessory units:** Counts recounted, no accuracy test exists — **reach only**.

---

## 9. Stream S7 — Sub-Domain GO Taxon & Trait Rules on v9.5 (`s7_lineage_rules`)

### 9.1 What Was Run, External Provenance & Mandatory Scope Caveat
- **Frozen archive (`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s7_lineage_rules/`):** `s7_rules_table_v1_combined.tsv` (`7` rules / `56` GO rows, SHA-256 `ebb89e98…`), `s7_rules_table_v2_split.tsv` (`8` rules / `56` GO rows, SHA-256 `ec70ebfe…`), `s7_catalog_flags.parquet` (SHA-256 `190e5d45…`), `s7_apply_rules_to_predictions.py`, `s7_candidate_rules_provenance.md`, `test_s7_lineage_rules.py`, `s7_01_rules_audit.json`, `s7_02_catalog_audit.json`, `FROZEN.json`.
- **Strict blindness & disclosed initial run:** Implementer NEVER opened `gspa-nesy/data/v921_holdout/`. Because initial catalog run `16601650` (`a3c9805e`) ran before splitting monoderm outer-membrane vs LPS (exempting `o__Mycobacteriales` `NCBI:85007` mycomembrane and `c__Desulfitobacteriia` `NCBI:3118665`), **BOTH** `v1_combined` and `v2_split` are frozen as named arms for blind held-out evaluation by the scorer. Every NCBI TaxID was machine-verified against `names.dmp`; every literature DOI in `s7_candidate_rules_provenance.md` was verified against primary sources; `c__Dethiobacteria`, `c__Moorellia`, `c__Desulfitobacteriia`, and `c__UBA4882` are explicitly marked `"Precaution, no verified primary experimental source"`.
- **Mandatory scope caveat (Scorer Answer 07 Condition 4):** *The catalog audit below measures lineage consistency, NOT accuracy. Only the scorer's blind held-out run (`score_requests/ctx_s7/result.md`) can establish whether removed calls were wrong.*

### 9.2 Catalog Lineage-Consistency Audit & Controls (`s7_02_catalog_audit.json`)
- **Untested rules (0 hits in ALL arms incl. controls at `>= 0.50`):** `TRAIT_ENDOSPORE_BACILLOTA_ONLY`, `TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY`, and `OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117` have `0` rows everywhere because their terms are not called at `>= 0.50`; `"0 violations"` is NOT evidence that v9.5 respects those boundaries.
- **Consistent `"remove"` cut-off (`>= 0.80` official, `>= 0.90` + `>= 2` HQ low-contam genera trait; `n_action_tier_mismatch = 0`, `n_genera >= 2`):**
  - `v1_combined` real: **`146`** `remove` (`1` at `>= 0.70`) / `2,821` `flag` (`527` at `>= 0.70`) vs `165` at legacy `0.80` (`wrong_lineage_control`: `2,084` [`646` at `>= 0.70`] vs `2,644` legacy; 5-seed `label_permuted` range `1,823–173,279`, median `12,715`).
  - `v2_split` real: **`145`** `remove` (`1` at `>= 0.70`) / `2,591` `flag` (`450` at `>= 0.70`) vs `165` at legacy `0.80` (`wrong_lineage_control`: `1,811` [`565` at `>= 0.70`] vs `2,258` legacy; 5-seed `label_permuted` range `292–11,612`, median `7,224`).
- **Dropped single-genome / unmapped families per table:** `V951_RAKPR_72K` `209/218` dropped (`9` checked); `V95_CORE_16p7M` `1,496/105,762` dropped; `V95_TIER1_38p35M` `28,504/149,995` dropped; `V95_TIER2_85p14M` (`85.14M` singletons) excluded by definition.
- **Contamination distribution (`TRAIT_MONODERM_NO_OUTER_MEMBRANE`, `v2_split`, `real`, `>= 0.70`):**
  - `n_genera >= 2`: `345` (`<=1%`), `1,126` (`1–5%`), `416` (`>5%`), `495` (`unassessed`).
  - All genera (incl. single-genus): `710` (`<=1%`), `2,199` (`1–5%`), `778` (`>5%`), `963` (`unassessed`).
  - Baseline Bacillota + Actinomycetota genomes per bin: `49,247` (`<=1%`), `49,006` (`1–5%`), `8,796` (`>5%`), `31,083` (`unassessed`).

### 9.3 Blind Held-Out Run & Catalog Recount by Scorer (`score_requests/ctx_s7/result.md`, `results/ctx_s7.md`)
Run once per rule set by the scorer with frozen `s7_apply_rules_to_predictions.py` (`d5e086f8…`) and both frozen rule tables (`ebb89e98…`, `ec70ebfe…`) on frozen v9.5 predictions for `3,677` held-out proteins with predictions (of `3,686`: `3,423` bacterial, `263` archaeal, `1,307` organisms; NCBI lineages; experimental GO terms with ancestors):

| Rule Set & Arm | Calls Flagged (`>= 0.50`) | Experimentally Confirmed (Harm Count) |
|---|---:|---:|
| **`v1_combined`, real lineages** | **`0`** | — (`0` harm) |
| **`v2_split`, real lineages** | **`0`** | — (`0` harm) |
| `v1_combined` / `v2_split`, organisms shuffled across proteins | `16` / `15` | `6` / `6` |
| Both, permuted GO terms (5 seeds) | `1, 1, 1, 6, 6` | `0–2` |

- **Catalog flags recount (`s7_catalog_flags.parquet`, `190e5d45…`, `4,434,822` rows):** Scorer reproduced all catalog counts identically (`146` `v1` and `145` `v2` removal candidates on real lineages; `2,084` / `1,811` shuffled; `2,821` / `2,591` multi-genus flags; **`0` action/tier mismatches**; **`0` listed/banned families**).
- **Verified conclusions (mandatory wording):**
  - **Held-out test: `0` of `3,677` proteins affected; benefit not measurable.** All `50` rule-term calls at `>= 0.50` (`48` outer-membrane, `1` LPS, `1` photosynthesis) sit in permitted lineages (`5/7` `v1` and `5/8` `v2` rules have zero called terms on the held-out set). Shuffling organisms hits `15–16` calls (`6` experimentally confirmed), confirming lineage specificity and zero harm on real lineages.
  - **Honest headline:** *"v9.5 already respects these lineage boundaries on proteins with experimental annotation; in the catalog 145 calls are removal candidates and about 2,600 are flagged, out of the families checked."*
  - **Candidates, not proven errors:** Do NOT present the `145` removal candidates as `"errors found"`; genome contamination (`1–5%`, `>5%`, or unassessed MAGs) is the more likely explanation for flagged outer-membrane calls, and the held-out set consists mostly of well-studied organisms rather than uncultured MAGs. Three catalog rules remain untested (`0` called terms at `>= 0.50`).

---

## 10. Planned but Not Delivered / Negative & Partial Results

- **Stream S1 (Blind negative for exact function; `GO_MF` & `TRANSPORTER_SUBSTRATE` unscored):** Without a shared Pfam/KO profile, exact EC is `6–10%` right (`0/5` T1, `87/872` T2, `59/956` T3; same as within-contig shuffle `12%/5.2%`) and KO is `0/2,716`. `GO_MF` and `TRANSPORTER_SUBSTRATE` had no hidden key (already negative vs dev controls). **No release recommendation for S1 function calls.**
- **Stream S2 (`GO_BP` unscored; own-profile KEGG & `v9.6.1` pathway overlap not computed; Tier 2 excluded on stratum `F`):** `GO_BP` (`131,706` of `169,155` hidden rows; no hidden key) is unscored and excluded from release recommendations; how many called families lack an own-profile KEGG module (`30,810` T1 / `27,677` T2 sit in stratum `P`) and overlap with `v9.6.1` pathway calls were not computed; Tier 2 on stratum `F` (`5/11` right) is not recommended; Tier 3 (`56%`) and Tier 4 (`43%`) are `"weak"`.
- **Stream S3 (Exact type unreliable; Rule 4 not passed for gene order; `NO_OWN_PROFILE_HIT` reach only):** Exact top-1 type is `30.5%` (vs `56.2%` `v9.6` rules); within-contig shuffle retains `38%` of hidden Tier 1 calls -> hits are `"system-associated region"` only; `T2`/`T3` excluded (`13%` type; `73.8%/58.0%` `label_permuted`); `4,129` `NO_OWN_PROFILE_HIT` Tier 1 families remain reach only (`7,957.5` expected chance calls); anchor-to-target sequence similarity was not checked by the scorer.
- **Stream S4 (Rule 9 failed; Arm 2/3 & GO_CC untestable/unscored; no new Boltz GPU folding):** Dev errors (`21%/14%`) failed Rule 9 and are replaced by observed errors (`32%/40%`); Arm 2 & Arm 3 (all `9,957` existing Boltz structures) are **not testable** (`0/9,957` hit hidden key); no new GPU folding was run; `T3`/`T4` failed scrambled-count controls (`60–158%`); GO_CC subunit transfer was not scored; *E. coli*-adjacent-only recall was not computed.
- **Stream S5 (Enzyme-trait arm not testable / power-limited negative; no habitat truth key):** `0` replicated `T1+T2` hits across `155` BacDive/ProTraits assays and **`0` trait rows fall on a hidden family (not testable)**; no external habitat ground-truth key exists (`HABITAT_BIOME` is strictly `"associated with"`, not function).
- **Stream S6 (Unrelated swaps not testable; accessory units reach only):** Only `45` cross-genus unrelated replacement pairs across `882` species (`0` scorable on hidden families -> **not testable**); homolog swaps (`~90%`) duplicate sequence search; `s6_accessory_units` has no accuracy test (reach only); mega-species capped at `200` HQ genomes.
- **Stream S7 (`0` held-out effect; `3` catalog rules untested; Tier-2 singletons excluded):** `0` of `3,677` held-out proteins affected (benefit not measurable); `3` of `8` rules (`TRAIT_ENDOSPORE_BACILLOTA_ONLY`, `TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY`, `OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117`) had `0` v9.5 catalog hits at `>= 0.50` and remain untested; `85.14M` Tier-2 singletons excluded.

---

## 11. Scratch Clean-Up & `/project` Archival Accounting (`scratch_cleanup_audit_ctx.json`)

Executed on Shaheen `dtn` (`16617074`, `16617091`, commit `26b6fd42`; audit at `/project/k10018/gspa-v3/gspa-v9.7-context/scratch_cleanup_audit_ctx.json`), obeying Robert's Scratch Clean-Up Rule (`LOOP_PROTOCOL.md`):
- **Frozen archive integrity (read-only verification):** All **`34` frozen files across all `7/7` streams** under `/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s1..s7/` verified bit-for-bit identical against their `FROZEN.json` SHA-256 checksums (`16617074`; sizes re-checked in `16617091`).
- **Scratch size & file-count reduction (`gspa-v9.7-context/`):**
  - Before per-stream freezes & shared clean-up: **`> 1.45 TiB`** (`~1.4 TiB` orphaned S7 DuckDB spill `_tmp_ddb_s7_4072187` cleaned in `16617066` + stream `work/` dirs cleaned inside each freeze job + `50.837 GiB` across `949` files in `shared/`, `logs/`, `s5/refs`, `s6/ref_swap45_code` measured at start of `16617074`).
  - After clean-up (`16617091`): **`6,892,555` B (`6.57 MiB`) across `648` files** (`public/` `4.35 MiB` / `9` files; `scripts/` `2.03 MiB` / `184` files; `logs/` `0.20 MiB` / `447` files; `MOVED_TO.txt` pointers in `shared/` & `s1..s7/`). Well below the `< 1,000`-file cap; user `kuq` dropped from `7.692 TiB` to `5.879 TiB` (`511,243 / 1,024,000` files).
- **Moves & removals recorded (every old path carries `MOVED_TO.txt`):**
  - `shared/` reusable read-only references (`29` files incl. `refs_ctx/` `14` files, `1,156.5 MiB`) -> SHA-256 verified at `/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/` (`31` total files, `1,156,716,224` B incl. `s5_habitat_refs.tar.gz` [`169,502` B] & `s6_ref_swap45_code.tar.gz` [`21,534` B]).
  - `shared/` regenerable intermediates removed after all 7 streams froze (`15` items, **`49.75 GiB`**): `catalog_reps_multi.faa` (`14G`), `catalog_reps_md5_index.parquet` (`1.3G`), `mmseqs_catalog_db/` (`9.8G`), `neighbour_graph_3arm_{real,contig_scrambled,genome_scrambled}.parquet` (`18.9G`), `flank_brackets_3arm_*.parquet` (`1.2G`), `fam_genome_presence_s5.parquet` (`3.2G`), `fam_lineage_presence_ge2.parquet` (`2.5G`), `donor_labels_*.parquet` (`445M`). *(Process note: `donor_labels_clean.parquet` was deleted before S1/S2 scoring finished, so the scorer rebuilt its own `23.1M`-family Pfam+KO profile table cleanly for blind S1/S2 scoring.)*
  - `s1..s7` frozen folders -> `/project/k10018/gspa-v3/gspa-v9.7-context/frozen/<stream>/` (`work/` cleaned in each stream's `dtn` freeze job).
  - `logs/` -> `256` logs (`65,244` B) packed into SHA-256-verified `/project/k10018/gspa-v3/gspa-v9.7-context/logs/logs_ctx_round_s1_s7.tar.gz` (`8,573` B, SHA `46d561402a1c…`); `444` tiny logs (`0.20 MiB`) left in place after a 60s Lustre OST read timeout guard (all `< 1,000` files).

---

## 12. Ranked Release Recommendation

Ranked strictly on blind sealed results, stated-error calibration (Rule 9), controls (Rule 4), and independence from sequence homology (Rule 1):

1. **CONDITIONALLY RECOMMENDED FOR RELEASE — Stream S2 (`s2_neighbours_process`), Tier 1 `KEGG_MODULE` Calls (All Strata) & Tier 2 `KEGG_MODULE` Calls OUTSIDE Stratum `F` ONLY:**
   - The **only** stream in this round that clearly passes blind evaluation on pathway/process prediction, remains strong after removing all shared-profile neighbours (`81%` Tier 1 [`217/268`], `63%` Tier 2 [`92/146`]), and meets Rule 9 stated-error calibration overall (`83.3%` right [`265/318`], observed error `16.7%` vs `17.3%` stated in Tier 1; `67.6%` [`115/170`], observed `32.4%` vs `32.6%` stated in Tier 2; `0` hard-control T1–2 calls on the **hidden set only** — catalog hard controls are `genome_scrambled` `387` T1 / `2,700` T2 and `label_permuted` `0` T1 / `31` T2, while `contig_scrambled` retains `35%` [`37,126`] T1 and `51%` [`37,013`] T2).
   - **Per-stratum restriction (stratum `F` — families without profile labels):** Tier 1 on stratum `F` is **`37/47` (`78.7%`, a `21%` observed error against `15.8%` stated)**, while **Tier 2 on stratum `F` rests on only `5/11` right (`45.5%`) — do NOT recommend Tier 2 for stratum `F` on this evidence** (Tier 2 recommendation covers `P` [`85/123`] and `G` [`25/36`] only).
   - **Condition before shipping (what context adds):** Headline catalog reach (`105,564` T1, `71,876` T2) counts all families (`70,535` T1 and `52,533` T2 have no `v9.5` GO_BP process call, `29,961` and `16,594` are `"not comparable"`, `5,068` and `2,749` are redacted). Because `"new"` compares against `v9.5` GO_BP only and does **NOT** mean `"no KEGG module from the family's own profile hit"` (`30,810` T1 and `27,677` T2 families sit in the profile-labelled stratum `P`), **this release recommendation is conditional on computing the count of called families without an own-profile KEGG module (and overlap with `v9.6.1` pathway calls)**.
   - **Ship conditions:** Label strictly as **`"genomic region / neighbourhood"`** (NOT `"conserved gene order"` or `"operon"`), display Tier 1 (`5.0%` of scorable hidden families) above Tier 2 (excluding stratum `F`), keep Tier 3 (`56%`) and Tier 4 (`43%`) hidden or separately labelled `"weak"`, keep `GO_BP` **out** of the release (unscored), and carry the curated-annotation caption.
2. **SECONDARY / RESEARCH SIDE TABLE ONLY (OBSERVED ERRORS ONLY) — Stream S4 (`s4_complex_subunits`), Arm 1 Spacing Pairs (`T1` & `T2`):**
   - Genuine physical-complex signal on the `141`-complex *E. coli* hidden key (`68%` [`102/150`] T1, `60%` [`46/77`] T2 vs `28%` `gap > 50`, `7–12%` shuffled, `1.9%` base rate), **but** Rule 9 failed (dev estimates `21%/14%` were too optimistic and MUST be replaced by observed errors **`32%` [`25–40%`] for Tier 1** and **`40%` [`29–52%`] for Tier 2** — hidden-set observations on one organism, not calibrated values — with T2 NOT more reliable than T1), recall on the key is `8%`, the key covers one organism only, Arm 2/3 Boltz structures are **not testable** (`0/9,957`), and GO_CC subunit transfer is unscored. Fit only as a clearly labelled secondary `"conserved overlapping / tightly spaced gene pair"` side table (`1.67M` T1 catalog pairs = reach figure), NOT as high-confidence complex-subunit function calls.
3. **SECONDARY REGION FLAG ONLY (DO NOT REPLACE `v9.6` TYPE RULES) — Stream S3 (`s3_system_members`), Tier 1 Detection:**
   - Detection holds (`28.7%` [`367/1,278`] at `0.14%` [`7/5,000`] decoys), **but** exact type is **unreliable (`30.5%`** vs `56.2%` for `v9.6` rules at lower reach), Rule 4 is not passed for gene order (`38%` `contig_scrambled`), and the `4,129` `NO_OWN_PROFILE_HIT` Tier 1 families remain **reach only** (`7,957.5` expected chance calls). Keep `v9.6` rules for exact system type; if S3 Tier 1 is surfaced at all, restrict wording to **`"system-associated region"`** with no stated error for exact type and no headline count of `"new system members"`.
4. **ECOLOGICAL METADATA SIDE TABLE ONLY (NOT FUNCTION) — Stream S5 (`s5_habitat_traits`), `HABITAT_BIOME` `T1+T2`:**
   - `1,665` rows (`1,554` families) vs `3` within-stratum control surviving relatedness, source-collection, and completeness controls — strictly **`"associated with habitat X after correcting for relatedness and data source"`** (not function; within-genus same-study confounding not ruled out). **Enzyme-trait arm is not testable / power-limited negative** -> no functional release.
5. **DO NOT SHIP AS A v9.5 FILTER (OPTIONAL QC DIAGNOSTIC ONLY) — Stream S7 (`s7_lineage_rules`):**
   - **Held-out test: `0` of `3,677` proteins affected; benefit not measurable** (`0` harm; v9.5 already respects these boundaries on experimentally annotated proteins). The `145` catalog removal candidates and `~2,600` flags reflect lineage-consistency checks dominated by MAG contamination (`1–5%+`/unassessed bins), not proven errors; `3` rules untested.
6. **DO NOT SHIP (NOT TESTABLE) — Stream S6 (`s6_within_species`):**
   - **Unrelated replacements (`45` cross-genus pairs in `882` species) are not testable on hidden families** (`0` cross-genus scorable; `1/1` EC4, `1/5` KO single-species). Homologous swaps (`~90%`) duplicate sequence search; accessory units (`102,611` multi-genus pairs) are reach only with no accuracy test.
7. **NO RELEASE RECOMMENDATION — Stream S1 (`s1_same_position`) Function Calls:**
   - **No release recommendation for S1 function calls:** conserved-neighbour transfer does not predict exact enzyme function (EC or KO) without a shared profile (`6–10%` EC, `0/2,716` KO; same as within-contig gene-order shuffle `12%/5.2%`). Partner pairs may be retained only as label-free `"conserved neighbour"` statements.
