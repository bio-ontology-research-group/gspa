# GSPA v9.6 Stage B Final Report

**Date:** 2026-12-09
**Scope:** Autonomous Stage B execution (`LOOP_PROTOCOL.md`) following Stage A (`GSPA_v96_STAGE_A_REPORT.md`), covering Steps 1, 2, 3, 4B, 4C, 4A, 4E-1, and 4E-2, plus full scratch clean-up and `/project/` archival.
**Frozen releases untouched:** `v7.2`–`v9.5.1` and `planetary-web/` were never modified.
**Evaluation discipline:** All hidden-family accuracy, calibration, and control numbers come exclusively from the independent blind scorer (`score_requests/*/result.md`); no development-set numbers are presented as test results. Every frozen deliverable was verified against its `FROZEN.json` SHA-256 and archived to `/project/k10018/gspa-v3/gspa-v9.6/`.

---

## 1. Executive Summary & Stage C Recommendations

Stage B tested the open questions left by Stage A and produced four frozen, blind-evaluated catalog-scale or benchmarked Layer B deliverables (non-destructive typed side tables alongside unchanged `v9.5.1`), at a total Stage B compute cost of **21.85 Shaheen `workq` node-hours** (plus 66 seconds on `dtn`; 0.00 ORIX GPU-hours). Stage C integration and catalog release have not started; every recommendation below is a recommendation for Stage C, not an already-released change.

| Pillar / Step | Main Blind Result (Source) | Recommendation for Stage C |
|---|---|---|
| **Structure 3-digit enzyme class** (Steps 2 & 4E-1) | Recalibrated score cuts strict Brier `0.1327 -> 0.1238` (`-0.0089 [-0.0105, -0.0074]`) and lenient Brier `0.1002 -> 0.0889` on fresh hidden families (`score_requests/b2_chem_recal/result.md`). Catalog table (`1,201,033` rows) reproduces `0.836 / 0.841` strict (`0.883 / 0.885` lenient) across both hidden lists; `>= 0.80` gives `0.874–0.877` strict (`0.923` lenient); `< 0.50` (`194,705` rows) is `0.314–0.346` (`score_requests/b4e1_struct_ec_catalog/result.md`). | **Recommend for Stage C Layer B side table** (`b4e1_layerB_chemistry_class_ec3.parquet`) with explicit score cut-off (`>= 0.80` high confidence; `< 0.50` excluded from default display), separate label for `68,926` catalog-family-supplier rows (profile agreement, not fold evidence), and disclosure that about `1.13 million` unlabelled rows have no measured error and far-from-reference scores read high (`0.42–0.72` right vs `0.85` mean score). |
| **Structure 4-digit exact activity** (Steps 1 & 4E-1) | Fold hit alone (`fold_only_hi300`) reaches `9,370/12,674 = 0.739 [0.732–0.747]` on first list (`score_requests/b1_fold_only_ec4/result.md`) and `9,216/12,535 = 0.735` strict (`0.785` lenient) on never-before-scored fresh list (`score_requests/b4e1_struct_ec_catalog/result.md`). Stratified neighbourhood gain is modest (`0.809` vs `0.770` expected, `p = 0.04`, `+20` calls at `96%` reach loss; zero gain at `>= 30%` id, `bits >= 1,000`). In catalog table (`746,555` rows), `reviewed < 15%, no neighbourhood` (`190,394` rows) is only `0.256–0.306` strict. | **Recommend for Stage C Layer B side table, tiered and WITHOUT probability column** (`b4e1_layerB_exact_ec4_fold_only.parquet`). Exclude `reviewed < 15%, no neighbourhood` (`190,394` rows) from exact-activity display. Treat neighbourhood support as a secondary confidence boost specifically in the `15–30%` (`0.709–0.764` vs `0.637–0.640`) and `< 15%` (`22/38`) bands. |
| **Domain chopping (Merizo)** (Steps 3 & 4C) | On 10,000 ESMFold structures (`0.199` node-hr; `~6.9` node-hr projected for 350k), class-level chopping gains `48/67 = 0.716 [0.593–0.820]` strict (net `+29` right, `+13` wrong on `809` scorable controls), **only for `>= 2` domains** (`1`-domain trimming only loses: `0/3` gained, `4/5` lost); 4-digit is net negative (`-10` right) (`score_requests/b3_domain_chop_10k/result.md`). On the pre-specified 1,695-protein reviewed multi-domain crystal benchmark (`>= 30%` id removed), `union_ge2dom` gains `206/336 = 0.613 [0.560–0.664]` (`+30.1%` right calls, wrong calls `116 -> 246`, `+130`; `< 15%` id `14/38 = 0.368`) (`b4c_multidom_bench_calls.parquet`). | **Recommend optional `350k` Stage C run (`~6.9` node-hr) ONLY as a separately labelled class-level fallback for `>= 2`-domain structures with no full-chain call.** Never apply to `1`-domain structures and **never** use for 4-digit EC. Dark-structure accuracy remains unmeasured (dark half lost more class calls than it gained: `+385 / -456`). |
| **Known defence / resistance systems from operons** (Step 4A) | Blind score on `1,278` hidden system families + `5,000` decoys: at `>= 0.50`, `434/1,278 = 34.0%` hidden vs `54/5,000 = 1.08%` decoys (`>= 0.70`: `26.4%` vs `0.32%`); both controls at chance (`0/11`, `0/101`). Top-1 exact type `244/434 = 0.562 [0.514–0.609]` (`DefenseFinder` `166/194 = 85.6%`, `PADLOC` `209/379 = 55.1%` lower bound, `Bakta_Expert` `0/1`). Co-occurrence-only calls (`129` hidden, `32` decoys) achieve `69.8%` exact type (`74.7%` at `>= 0.70`) vs `50.5%` for same-label calls (`305` hidden, `22` decoys), though at a lower share on system families (`0.801` vs `0.933`) (`score_requests/b4a_systems/result.md`). | **Prototype validated; recommend scaling to Stage C catalog Layer B after fixing `Bakta_Expert` anchor gap and recalibrating for catalog base rate.** Never quote the `20%`-prior `0.889` ratio as catalog-wide precision; only TPR (`0.340`) and decoy FPR (`0.011`) transfer. |
| **Riboswitches & T-boxes across 207k DNA genomes** (Step 4E-2) | `207,342/207,343` DNA genomes scanned (`0` skips across all 5 arms; `669.15M` windows; `21.30` node-hr). On Stage A genes, `111/148 = 0.750` (no gain over `v9.5.1`; `>= 3` lineages no longer filters). New catalog family-level test (`5,972` scorable families, looser ligand-class lower bound): all `283,105` `real` rows only `0.108` right (chance `0.041`, controls `0.042–0.055`); passes conservation (`63,238` rows) only **`0.178`** (`0.050–0.072` controls); single-lineage (`193,669` rows) no better than the positional control (`0.058` vs `0.041`; chance `0.034`). Lineage count + first-gene position (not `score`) separates right from wrong (`score_requests/b4e2_riboswitch_207k/result.md`). | **Propose Layer B tiers for an independent test before displaying confidence levels in Stage C (do NOT present `283,105` or `63,238` rows as supported statements; NO main GO table):** Tier 1 (`passes_gate`, usually 1st gene, `>= 100` lineages: `1,302` rows, `0.64` real vs `0.15` controls at `>= 100` lineages); Tier 2 (`10–99` lineages: `5,879` rows, `57/160 = 0.356`); Tiers 1 + 2 combined (`>= 10` lineages: `7,181` rows, `145/298 = 0.487`, new pairs absent from Stage A `93/231 = 0.403`); label remaining `275,924` real rows `"element nearby, unverified"`. Tiers were chosen on the same proteins after seeing this score and are **proposed, not independently tested**. |
| **Lineage / envelope flags** (Step 4B diagnostic) | Per-cohort audit (`b4b_taxon_audit_v2`) shows pooled contamination trend was Simpson's paradox. Within single cohorts, `>= 2` diderm-core markers in `flagged_ge70` genomes do NOT rise with CheckM contamination; Empty Quarter MAGs sit at `72%–88%` (`66%–85%` excl. flag-triggering families) across ALL contamination bins including `< 1%`. Bacillota `c__UBA4882` (`28/28` GTDB, `21/21` SPIRE) is a candidate missing diderm exception clade. | **Keep OUT of Stage C shipped output.** Use internally to audit Empty Quarter MAG taxonomy/binning and review exception clades such as `c__UBA4882`. Zero precision claimed (no truth key). |

---

## 2. Detailed Step-by-Step Results

### 2.1 Step 1 — Fold-Only 4-Digit EC Baseline (`b1_fold_only_ec4`)
- **Deliverable:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b1_fold_only_ec4/b1_fold_only_ec4.parquet` (`141,562` rows, SHA-256 `aae9aee1...`; checkpoint `c_b1_fold_only_ec4` `GO-WITH-CHANGES`, all 9 changes applied).
- **Blind score source:** `score_requests/b1_fold_only_ec4/result.md` (scored on `20,000` hidden-EC families in `targets_pilot2.tsv`; exact 95% intervals).
- **Main rule (`fold_only_hi300` — fold hit alone, no neighbourhood filter):**
  - `real`: **`9,370 / 12,674 = 0.739 [0.732–0.747]`** (random fold hit chance: `63 / 12,031 = 0.005`; `1,288` calls on decoys; `752` calls on labelled families without a hidden EC).
  - Blank in `v9.5.1`: **`5,483 / 7,167 = 0.765`**.
  - Sequence distance to any same-EC reference: far by sequence `1,901 / 3,732 = 0.509`; no detectable similarity `399 / 1,637 = 0.244`.
  - By sequence identity between target and supplying protein: `>= 30%` `6,218 / 7,866 = 0.790`; `< 30%` `1,237 / 1,842 = 0.672`; no detectable similarity `491 / 1,249 = 0.393`; unknown (hit-list cap 200) `350 / 566 = 0.618`; unknown (non-reviewed catalog supplier) `1,074 / 1,151 = 0.933`.
- **Does Pilot 2 neighbourhood selection pick better calls?**
  - Selected by neighbourhood (`503` scorable calls = `4%` of fold-only reach): **`407 / 503 = 0.809 [0.772–0.843]`** vs unselected `8,963 / 12,171 = 0.736 [0.728–0.744]`.
  - Stratified by identity group and bit-score band, selected calls would be expected at `387.4 / 503 = 0.770` — a modest gain of **`+20` calls (`0.809` vs `0.770`, one-test binomial `p = 0.04`)**.
  - Where the gain sits: zero gain at `>= 30%` identity and `bits >= 1,000` (`177 / 230 = 0.770` vs `0.803` expected), whereas in the no-detectable-similarity stratum neighbourhood jumps accuracy from `0.38` expected to **`15 / 20 = 0.750` (`p = 0.002`, small `n`)**, at the cost of `96%` of reach.
- **Secondary rules & caveats:**
  - `fold_only_chem140`: `10,273 / 14,170 = 0.725` (no-sim-to-supplier `620 / 1,750 = 0.354`); `fold_only_cx120`: `10,349 / 14,317 = 0.723` (`626 / 1,767 = 0.354`); chance `0.005` in both.
  - The Pilot 2 `score` column is **not** a calibrated 4-digit probability (`< 0.85` -> `0.607`; `0.85–0.90` -> `0.730`; `0.90–0.93` -> `0.663`; `>= 0.93` -> `0.960`).
  - Disclosed leak overlap: `210` supplying families were later placed in `targets_stageB.tsv` (`sealed`), supplying `177` calls here (eliminated in Step 4E-1 via the combined 4-list ban).

---

### 2.2 Step 2 — Chemistry-Class (3-Digit EC) Score Recalibration (`b2_chem_recal`)
- **Deliverables:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b2_chem_recal/` (`b2_chem_recal_typed.parquet`, `69,240` rows, SHA `25f4ad55...`; `b2_chem_calibrator.json`, SHA `7387e52d...`; `b2_chem_recal_go_additive.parquet`, `4,411,438` rows, SHA `1d3b48dc...`; checkpoint `c_b2_chem_recal` `GO-WITH-CHANGES`, all 9 changes applied).
- **Blind score source:** `score_requests/b2_chem_recal/result.md` (scored on fresh `targets_stageB.tsv`, `20,000` hidden-EC families, `14,694` scorable calls + `2,400` decoy calls + `1,342` unscorable).
- **Main pre-specified comparison (`score` vs `score_old_pilot2`; strict = single EC per family, lenient = any direct or KO EC):**

| Truth rule | Right / scored (`real`) | Chance (`random`) | Brier new vs old | Difference `[95% bootstrap]` | Log-loss new / old | Calibration error (ECE) new / old |
|---|---:|---:|---:|---:|---:|---:|
| **Strict (main)** | `12,366 / 14,694 = 0.842` | `228 / 12,810 = 0.018` | `0.1238` vs `0.1327` | **`-0.0089 [-0.0105, -0.0074]`** | `0.419 / 0.434` | `0.050 / 0.041` |
| **Lenient** | `12,999 / 14,694 = 0.885` | `234 / 12,810 = 0.018` | `0.0889` vs `0.1002` | **`-0.0114 [-0.0129, -0.0098]`** | `0.307 / 0.349` | `0.009 / 0.004` |

- **Where the gain comes from & remaining calibration gaps:**
  - Mean score on the `2,400` decoy calls dropped from **`0.858 -> 0.630`**.
  - On Swiss-Prot suppliers by Foldseek identity bin (`n`; strict right; mean new vs old score): `lt12` (`201`; `0.348`; `0.442` vs `0.852`, Brier halved `0.475 -> 0.227`), `12_15` (`415`; `0.581`; `0.606` vs `0.867`), `15_20` (`1,351`; `0.717`; `0.746` vs `0.874`), `20_25` (`1,956`; `0.799`; `0.839` vs `0.879`), `25_30` (`2,016`; `0.854`; `0.896` vs `0.880`), `30_40` (`2,786`; `0.869`; `0.920` vs `0.876`), `ge40` (`4,921`; `0.884`; `0.957` vs `0.875`).
  - Under the **strict** rule, scores read `~5` points high above `30%` identity (`0.954` mean vs `0.899` strict in the `0.9–1.0` bin, `n=9,391`) because development training used lenient truth (under lenient truth, `0.9–1.0` is `0.945`, `ECE = 0.009`). Below `12%` identity the score still reads `9` points high (`0.442` vs `0.348`).
  - **Sequence distance strata:** For families far from any same-EC reference (`4,316` calls), accuracy is `0.639` strict / `0.786` lenient against mean score `0.850`; with no detectable similarity to any same-EC reference (`2,115` calls), accuracy is **`0.420` strict / `0.719` lenient against mean score `0.854`** (score is too high under either rule).
  - **Catalog-family suppliers (`1,048` scorable calls):** `0.987` right (mean score `0.987`); this reflects **same-profile label agreement**, not fold evidence, and must be reported separately.
  - **Cut-offs (strict):** `>= 0.80` keeps `12,580` calls at `0.878` right (old kept all `14,694` at `0.842`); `>= 0.90` keeps `9,391` at `0.899` (old `1,178` at `0.952`). Secondary calibrators (`score_logreg_iso` `0.1269`, `score_eb_fident` `0.1272`) trailed `score` (`0.1238`).
  - **Not scored:** `b2_chem_recal_go_additive.parquet` was left as a format check only (starts from `v9.5` core rather than `v9.5.1`). No refit on `targets_stageB.tsv` was performed.

---

### 2.3 Step 3 — 10,000-Structure ESMFold Domain-Chopping Trial (`b3_domain_chop_10k`)
- **Deliverables:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b3_domain_chop_10k/` (`b3_domain_chop_ec_calls.parquet` `26,266` rows, `b3_merizo_domains.parquet` `20,289` rows, `b3_sprot_best_hits.parquet` `12,814` rows, `b3_pdb100_hits.parquet` `16,723` rows; Merizo commit `41d12fb`; checkpoint `c_b3_domain_chop` `GO-WITH-CHANGES`, all 6 changes applied).
- **Trial design & cost:** `10,000` hidden ESMFold structures from `targets_b3.tsv` (`5,000` `esmfold_ctrl` + `5,000` `esmfold_dark`, agreed in `questions/01-stageb-donor-and-step3.answer.md`). `7,011 / 10,000` (`70.11%`) split into `>= 2` domains (`3,732` ctrl `74.64%`, `3,279` dark `65.58%`; `20,183` domains, `106` with none; `0` Merizo errors). Main 192-core job `16549644` took `715s` (`0.199` node-hr: Merizo `519.6s`, Foldseek `fsdb_sprot217k` `91.6s`, `pdb100` `68.5s`, extract+score `25.6s`) -> **`~6.9` Shaheen node-hours projected for `350,000` structures**.
- **Blind score source:** `score_requests/b3_domain_chop_10k/result.md` (`809` single-EC strict / `830` lenient scorable `esmfold_ctrl` families; dark half unscorable).
  - **Enzyme class (3-digit, strict):** `full_chain` **`469 / 517 = 0.907 [0.879–0.931]`**; `split` (top-scoring domain) `497 / 559 = 0.889 [0.860–0.914]` (`any domain` `498 / 559 = 0.891`, `per domain call` `842 / 934 = 0.901`); `union (full else split)` **`517 / 584 = 0.885`**; random fold hit `7 / 324 = 0.022` (full) / `9 / 367 = 0.025` (split).
  - **Paired gain & loss (strict):** `492` called by both (`450` full right vs `449` split right); **gained by splitting: `48 / 67 = 0.716 [0.593–0.820]`** (lenient `53 / 69 = 0.768`); lost: `25` (`19` had been right) -> **net `+29` right calls and `+13` wrong calls** (`+34` right lenient).
  - **Crucial domain-count split (strict; full | split | gained | lost-right/lost):**
    - `1` domain (`244` scorable): `138/150` | `134/148` | **`0/3` gained** | **`4/5` lost right** — **trimming single-domain structures only loses.**
    - `2` domains (`418`): `244/274` | `263/298` | `32/40` | `13/16`.
    - `3` domains (`79`): `45/47` | `51/56` | `7/11` | `1/2`.
    - `>= 4` domains (`67`): `41/45` | `49/57` | `9/13` | `0/1`.
    - Gain exists **only for `>= 2` domains** (`48 / 64` gained calls right, `14` right calls lost).
  - **Exact activity (4-digit, strict):** `full_chain` `394 / 532 = 0.741` vs `split` `384 / 521 = 0.737` (gained `24 / 44 = 0.545`, lost `34 / 55` right -> **net `-10` right calls**). **Domain splitting does not help 4-digit calls.**
- **Limits & caveats:**
  - `84%` of scorable full-chain control calls have structural identity `>= 0.30` (`406 / 433` right in `>= 0.30` vs `63 / 84` in `< 0.30`).
  - **Dark half is unscorable** and saw net negative raw class-call counts (`906` full -> `835` split: `+385` gained, `-456` lost; `1_dom` `+52/-89`, `2_dom` `+190/-221`, `3_dom` `+68/-74`, `>=4_dom` `+75/-72`; descriptive `pdb100` dark hits `e <= 1e-3`: `2,662` full vs `2,074` split, `+80/-668`).
  - Search differed from Pilot 2 (real 3D ESMFold queries and no `qcov >= 0.70` filter; `147` ctrl and `333` dark full-chain calls sit below `qcov 0.70`), and the frozen `b2` score with `is_foldseek_sprot = 1` read `3–7` points high (`0.991` mean vs `0.925` strict at `>= 0.90`; `0.86` vs `0.54` below `0.20` id). The banlist check was not applicable because `fsdb_sprot217k` contains Swiss-Prot proteins, not catalog families.

---

### 2.4 Step 4C — Reviewed-Protein Multi-Domain Enzyme Benchmark (`b4c_multidom_bench`)
- **Deliverables:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4c_multidom_bench/` (`b4c_multidom_bench_calls.parquet` `10,671` rows, `b4c_multidom_merizo_domains.parquet` `4,958` domains, `b4c_sensitivity_and_changes.json`; checkpoint `c_b4c_multidom_bench` `GO-WITH-CHANGES`, all 6 changes applied and every number recounted identically from raw parquets and Swiss-Prot truth by the independent reviewer).
- **Why this benchmark was run (and what it is NOT):** Step 3 suggested the rule *"full-chain call if any, otherwise split call, ONLY for structures with `>= 2` domains"* (`union_ge2dom`), but that rule was post-hoc and `84%` of Step 3 controls had close homologs (`>= 30%` id). Step 4C tested `union_ge2dom` pre-specified under strict homology masking (`mmseqs -s 7.5` removing all `>= 30%`-id [`165,455` pairs] or `>= 50%`-id [`41,969` pairs] homologs from `fsdb_sprot217k`; `0` self/mask leaks). **Important:** Queries are **`1,766` `< 30%`-id non-redundant RCSB experimental crystal structures of reviewed prokaryotic enzymes (`aa_len >= 250`), NOT hidden catalog families and NOT predicted structures of dark proteins** (`1,678 / 1,766 = 95.0%` have `>= 2` domains, likely seen in Merizo training). Real `scipy` (`jasapage-asm`) and `matplotlib` (`mapping`) were verified loaded (`real_scipy_loaded: true`; fallback shim never used).
- **Dropped structures disclosed:** `43` of `1,809` candidate structures could not be fetched/parsed (`41` single-EC3, median length `480` aa vs `397` for the `1,766` active proteins; `17 / 43` hydrolases vs `28%` overall).
- **Pre-specified main result (`>= 30%` sequence identity removed, `n = 1,695` single-EC3 proteins; `b4c_multidom_bench_calls.parquet` & `b4c_sensitivity_and_changes.json`):**

| Rule / Stratum (`>= 30%` id removed) | Right / Called | Precision `[95% Wilson CI]` | Wrong calls | Notes |
|---|---:|---:|---:|---|
| `full_chain` (3-digit EC) | `685 / 801` | **`0.8552 [0.8291–0.8779]`** | `116` | Chance control: `17 / 777 = 0.0219` |
| `split` (top domain, 3-digit EC) | `816 / 1,028` | `0.7938` | `212` | Lost `109` full-chain calls (`73` right) |
| **`union_ge2dom` (pre-specified)** | **`891 / 1,137`** | **`0.7836 [0.7588–0.8066]`** | **`246`** | `+30.07%` more right calls (`+206`), **wrong calls `116 -> 246 (+130)`** |
| **Gained by `union_ge2dom` (all `1,695`)** | **`206 / 336`** | **`0.6131 [0.5600–0.6636]`** | `130` | `2` dom `115/174`, `3` dom `29/57`, `>= 4` dom `62/105`; `1`-dom restriction NOT exercised (`0` 1-dom gains) |
| Gained by `best_fident`: `< 15%` | `14 / 38` | `0.3684 [0.2338–0.5272]` | `24` | Weak below `15%` structural identity |
| Gained by `best_fident`: `15–20%` | `36 / 71` | `0.5070 [0.3934–0.6199]` | `35` | — |
| Gained by `best_fident`: `20–25%` | `68 / 110` | `0.6182 [0.5249–0.7035]` | `42` | — |
| Gained by `best_fident`: `25–30%` | `88 / 117` | `0.7521 [0.6667–0.8215]` | `29` | — |
| **Sensitivity: drop near-cap `>= 1,800` pairs (`n = 1,683`)** | `204 / 334` | `0.6108 [0.5575–0.6615]` | `130` | `mmseqs` hit cap was `2,000` (`11` proteins `>= 1,900`); dropping `>= 1,500` (`n = 1,680`): `203 / 333 = 0.6096` |
| **Secondary: `>= 50%` id removed (`n = 1,695`)** | `277 / 344` gained | `0.8052` (full `859 / 919 = 0.9347`) | `60 -> 127` (`union` `1,136 / 1,263`) | Chance: `22 / 883 = 0.0249`; dropping `>= 1,500` near-cap: `275 / 342 = 0.8041` |
| **Single-EC4 (`>= 30%` id removed)** | `66 / 177` gained | `0.3729` (full `315 / 708 = 0.4449`) | — | At `>= 50%`: full `572 / 814`, gained `123 / 200` |

*(Footnote: On `>= 30%` id removed, the `c6-stage-b-report` reviewer counted `205`, not `206`, right gained calls under a different tie-break between equal-scoring domains.)*

- **Conclusion for 350k decision:** Domain chopping genuinely recovers ~`30%` more right 3-digit class calls on multi-domain enzymes at `< 30%` sequence identity, **but at lower precision (`0.613` vs `0.855` full-chain; `0.368` below `15%` id) and more than doubling wrong calls (`116 -> 246`)**. It must NEVER be blended silently into full-chain calls or used for 4-digit EC.

---

### 2.5 Step 4B — Lineage-Flag Diagnostic Audit (`b4b_taxon_audit_v2`, Diagnostic Only)
- **Deliverables:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_diagnostics/b4b_taxon_audit_v2/` (`b4b_contamination_denominators_v2.tsv`, `b4b_genome_diderm_marker_check_v2.tsv`, `b4b_hmm_marker_consistency_v2.tsv`, `b4b_top_classes_ge70_v2.tsv`; checkpoint `c_b4b_taxon_audit` `GO-WITH-CHANGES`, all 7 changes applied in v2 job `16550535` and documented in `checkpoints/c_b4b_taxon_audit/applied_v2.md`).
- **Disclosure of v1 timing correction:** `targets_systems.tsv` existed on Shaheen (`18:08:56`) before v1 job `16550258` was submitted (`18:14:11`), so v1 let `21` hidden system-list flagged families and `1` marker family enter aggregate counts. Reran cleanly in v2 (`16550535`) with all 4 banlists combined (`115,902` banned families, `0` leaks), changing `majority_non_exception` `p >= 0.70` family counts negligibly (`2,644 -> 2,638`; `124` banned families dropped in `MONODERM_OM_LPS` [`81` at `0.50–0.70`, `43` at `>= 0.70`] and `11` in `PEPTIDOGLYCAN_WALLESS`).
- **Per-cohort findings (pooled row dropped because it created a Simpson's paradox mixing effect; NO precision claimed, NO truth key):**

| Cohort (monoderm outside exception clades) | `p >= 0.70` rate `/ 1k` eligible (`<1% / 1–2% / 2–5% / >=5%` CheckM contam.) | `>= 2` diderm-core markers in `flagged_ge70` (`all` / `excl. flag fams`) | Interpretation |
|---|---|---|---|
| `gtdb_r232` | `8.67 / 15.21 / 20.36 / 28.50` | `5.4 / 9.2 / 6.5 / 6.3%` (`4.3–8.7%` excl. flag fams) | Rate rises with CheckM contam., but marker co-occurrence does NOT rise monotonically. |
| `mgnify18` | `11.56 / 14.96 / 20.92 / 0 (n=3)` | `2.8 / 0.0 / 7.3%` | Rate rises up to `2–5%`; tiny `>=5%` bin (`n=3`). |
| `spire_v1` | `5.27 / 13.49 / 12.88 / 17.84` | `11.1 / 12.5 / 5.5 / 6.0%` | **Non-monotone** rate; flat/falling marker co-occurrence. |
| `empty_quarter_mags` | **`67.62 / 86.52 / 102.58 / 86.71`** | **`87.9 / 84.6 / 72.3 / 79.8%`** (**`84.9 / 76.9 / 65.6 / 76.2%`** excl. flag fams) | **Non-monotone; sits near `80%` markers even at `< 1%` CheckM contamination (`29/33`, `28/33` excl. flag fams) — NOT explained by CheckM contamination.** |
| `atb_stratified` (isolates) | `4.88` (`99 / 20,272`) | `8.1% / 8.1%` | Low baseline flag rate. |
| `empty_quarter_cultures` | `0 / 138` (`0.00`) | — | Clean isolates, small `n`. |

*(Footnote: The small `empty_quarter_enrichment_bins` group is omitted from the table above; `3` of `255` eligible genomes are flagged at `p >= 0.70` in `b4b_contamination_denominators_v2.tsv`.)*

- **Additional diagnostic findings:**
  - Sequence-profile HMM markers (`25,148` all; `18,577` excluding all flag-triggering families at `p >= 0.50`) are **not** independent of `v9.5.1` sequence scores and are not a truth key; `1,057 / 2,638` flagged families (`1,778 / 5,999` genes) at `p >= 0.70` (`majority_non_exception`) have **no HMM profile at all**.
  - **Candidate missing diderm exception clade (`b4b_top_classes_ge70_v2.tsv`):** Bacillota class **`c__UBA4882`** accounts for **`28 / 28`** (`gtdb_r232`) and **`21 / 21`** (`spire_v1`) `flagged_ge70` genomes carrying `>= 2` non-flag diderm core markers.
- **Decision:** Lineage flags stay **out of shipped v9.6 output**.

---

### 2.6 Step 4A — Known Defence / Resistance Systems from Genomic Neighbourhood (`b4a_systems`)
- **Deliverables:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4a_systems/` (`b4a_systems_neighbourhood.parquet` `26,574` rows [`12,117` `real`, `12,244` `random_neighbour`, `2,213` `shuffled_operon_edges`], `b4a_systems_calibrator.json`; checkpoint `c_b4a_systems` `GO-WITH-CHANGES`, all 7 changes applied; `0 / 115,902` banned-family anchor leaks; `v2` frozen bit-for-bit after disclosing all 4 dev runs `v1`–`v4`, where `v3`/`v4` tested `v72_specialist_defense_and_expert` with 0 extra dev vocabulary matches).
- **Blind score source:** `score_requests/b4a_systems/result.md` (scored on `sealed` rows of `targets_systems.tsv`: `1,278` hidden system families + `5,000` decoys with no system hit; top-scoring statement per family; exact-string type match; exact 95% intervals).

| Real arm cut-off | Hidden system fams called (of `1,278`) | Decoys called (of `5,000`) | Share on a system fam *(at 20% test prior only!)* | Top-1 exact type among called hidden | Right type of all calls |
|---|---:|---:|---:|---:|---:|
| `score >= 0.05` | `774 (0.606)` | `488 (0.098)` | `0.613` | `372 / 774 = 0.481` | `0.295` |
| `score >= 0.20` | `611 (0.478)` | `165 (0.033)` | `0.787` | `323 / 611 = 0.529` | `0.416` |
| **`score >= 0.50`** | **`434 (0.340)`** | **`54 (0.011)`** | `0.889 [0.858–0.916]` | **`244 / 434 = 0.562 [0.514–0.609]`** | `0.500` |
| **`score >= 0.70`** | **`338 (0.264)`** | **`16 (0.003)`** | `0.955` | **`197 / 338 = 0.583`** | `0.556` |
| `score >= 0.90` | `184 (0.144)` | `3 (0.001)` | `0.984` | `106 / 184 = 0.576` | `0.567` |

- **Any-of-5 calls right (`score >= 0.50`):** **`293 / 434 = 0.675`**.
- **Controls (both at chance):** `shuffled_operon_edges` at `>= 0.50`: `11` hidden and `44` decoys (`0.009` each), type right `0 / 11` (`0 / 170` at `>= 0.05`); `random_neighbour` at `>= 0.50`: `0.079` hidden vs `0.074` decoys, type right `0 / 101` (`3 / 286 = 0.010` at `>= 0.05`).
- **Same-label neighbour vs co-occurrence-only (`score >= 0.50` and `>= 0.70`, no sequence filter between target and anchor):**
  - Neighbour carries the called label: `305` hidden / `22` decoys (`0.933`), type right **`154 / 305 = 0.505`** (`>= 0.70`: `251` hidden / `5` decoys, type `0.526`) — detects system membership well, but often names a sibling subunit rather than the target's exact member label.
  - **Co-occurrence only (no neighbour carries the called label):** `129` hidden / `32` decoys (`0.801` on a system family), type right **`90 / 129 = 0.698`** (**`0.747`** at `>= 0.70`: `87` hidden / `11` decoys) — shows cross-subunit type prediction from operon co-occurrence, though at more decoy hits (`32` vs `22`) and a lower share landing on system families (`0.801` vs `0.933`) than same-label calls.
- **By database of hidden label (`score >= 0.50`):** **`DefenseFinder` `166 / 194 = 0.856`** (`194/468` called); `PADLOC` `209 / 379 = 0.551` (`379/967` called — lower bound because exact-string matching counts a DefenseFinder name as wrong when truth is a PADLOC member name); `AMRFinder` `3 / 4` (`4/77`); `Bakta_Expert` `0 / 1` (`1/40`, disclosed anchor-table gap). Types with `>= 5` dev families: `210 / 354 = 0.593`; types absent from dev vocabulary: `6 / 11`.
- **Mandatory limits & plan departures:**
  - **Base-rate limit:** The test set has a `1:4` (`20%`) system prior (`1,278` vs `5,000`). In the real catalog, defence/resistance families are far rarer, so **`0.889` and `0.955` MUST NOT be quoted as catalog-wide precision**; only the two rates (`0.340` TPR and `0.011` decoy FPR at `>= 0.50`) transfer.
  - Score tracks *"member of some defence/resistance system"* at `20%` prior (`0.7–0.9` -> `0.92` system / `0.55` type; `0.9–1.0` -> `0.98` system / `0.57` type) and **overstates exact-type probability above `0.50`**.
  - Hidden labels are strict profile-based calls (not experiments); decoys are `"no hit of any kind"` (not proof of non-defence). No phylogeny correction; `n_lineages` holds genome counts; no GO table and no comparison with `v9.5.1`; full hit tables were scanned in DuckDB and anti-joined against the `115,902`-family banlist before any use.

---

### 2.7 Step 4E-1 — Catalog-Scale Non-Destructive Layer B Structure EC Tables (`b4e1_struct_ec_catalog`)
- **Deliverables:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e1_struct_ec_catalog/` (`b4e1_layerB_chemistry_class_ec3.parquet` `1,201,033` rows, SHA `321d087f...`; `b4e1_layerB_exact_ec4_fold_only.parquet` `746,555` rows, SHA `c19e23b4...`, **NO probability column**; checkpoint `c_b4e1_struct_ec_catalog` `GO-WITH-CHANGES`, all 7 changes applied; `0 / 115,902` banned-family leaks; `0.0` max score discrepancy vs frozen Step 2 weights across all `1,201,033` rows; superseded v1 folder deleted).
- **Blind consistency score source:** `score_requests/b4e1_struct_ec_catalog/result.md` (scored against BOTH hidden keys — neither list was used for fitting, so both are valid).

| Table / Tier | Catalog rows | First hidden list (strict / lenient) | Fresh hidden list (strict / lenient) | Notes |
|---|---:|---:|---:|---|
| **Class EC3 — all** | `1,201,033` | `12,333 / 14,749 = 0.836` (`0.883`) | `12,358 / 14,687 = 0.841` (`0.885`) | `1,132,107` reviewed + `68,926` catalog-fam; `194,705` rows `< 0.50` |
| Class EC3 — `score >= 0.80` | — | `0.874 / 0.923` (`n=12,615`) | `0.877 / 0.923` (`n=12,572`) | Recommended high-confidence cut-off |
| Class EC3 — `score >= 0.90` | — | `0.896 / 0.945` (`n=9,351`) | `0.899 / 0.946` (`n=9,381`) | — |
| Class EC3 — `score < 0.50` | `194,705` | `77 / 245 = 0.314` | `90 / 260 = 0.346` | Exclude from default display |
| Class EC3 — reviewed `< 15%` id | `~357,000` | `lt12` `0.320` (`0.448` sc), `12_15` `0.572` (`0.612`) | `lt12` `0.348` (`0.442`), `12_15` `0.582` (`0.607`) | Score reads `3–13` pts high strict |
| Class EC3 — catalog-family supplier | `68,926` (`20,530` `< 15%`) | `1,043 / 1,059` (`< 15%` `27/28`) | `1,017 / 1,030` (`< 15%` `26/27`) | **Profile-to-profile label agreement**, not fold evidence (`53/55` represents `20,530` rows) |
| **4-digit EC4 — all** | `746,555` | `9,305 / 12,620 = 0.737` (`0.787`) | **`9,216 / 12,535 = 0.735` (`0.785`)** | Reproduces Step 1 (`0.739`) on never-before-scored fresh list! |
| 4-digit — reviewed `>= 30%`, `nb_no` / `nb_yes` | — | `0.795` / `0.818` | `0.799` / `0.808` | Neighbourhood makes little difference at `>= 30%` |
| 4-digit — reviewed `15–30%`, `nb_no` / `nb_yes` | — | `0.637` / **`0.764`** | `0.640` / **`0.709`** | Neighbourhood support adds `+7` to `+13` pts here |
| **4-digit — reviewed `< 15%`, `nb_no`** | **`190,394`** | **`119 / 389 = 0.306`** | **`108 / 422 = 0.256`** | **MUST NOT be offered as an exact-activity call** |
| 4-digit — reviewed `< 15%`, `nb_yes` | — | `12 / 18` | `10 / 20` | Small `n` (`22 / 38` combined) |

- **Mandatory disclosures & caveats:**
  - **No accuracy claim for unlabelled families:** About `1.13 million` class rows lie outside both hidden lists (`score_requests/b4e1_struct_ec_catalog/result.md`; about `357,000` reviewed-protein rows and `20,530` catalog-family rows sit below `15%` identity); decoys get `2,491` and `2,400` class calls (mean score `0.63`) and cannot be judged right or wrong; no-sim-to-same-EC-ref 4-digit calls are `370 / 1,613 = 0.229` and `370 / 1,556 = 0.238` strict (`0.60–0.61` lenient).
  - **Gross differences vs frozen Steps 1 & 2 (due to expanded 4-list ban + deterministic tie-break):** Class vs Step 2 (fresh list, incl. decoys): `18,427` identical, `8` lost (`7` had been right), `1` new (wrong), `1` changed (`right -> wrong`), `34` score diffs `> 0.001` (max `0.358`); 4-digit vs Step 1 (first list, incl. decoys): `14,604` identical, `93` lost (`68` scorable, `64` right), `19` new (`14` scorable, `5` right), `17` changed (`14` scorable, `9 -> 3` right).
  - `13,400` 4-digit rows have no class row because they fail the class margin threshold; `11` class rows pass only when both suppliers combine; `n_lineages` stores genome counts; plan's Layer B columns (`null_rate`, single-blank precision, labelled/blank stratum, mapped GO terms) and catalog-scale random controls are absent and deferred.

---

### 2.8 Step 4E-2 — Catalog-Scale 207k-Genome Layer B Riboswitch & T-Box Scan (`b4e2_riboswitch_207k`)
- **Deliverables:** `/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e2_riboswitch_207k/` (`b4e2_layerB_riboswitch_207k.parquet` `856,903` rows, `20` columns, **NO `go_id`**, SHA `fe16af39...`; `b4e2_genome_manifest.parquet` `207,342` rows, SHA `edf47901...`; `b4e2_shards_hits_and_stats.tar.gz` preserving all 128 per-shard gene-level hit parquets & stats JSONs, SHA `c19314e0...`; `FROZEN.json` SHA `92ff114c...`; checkpoint `c_b4e2_riboswitch_207k` `GO-WITH-CHANGES`, all 8 changes applied).
- **Scale & execution quality (`58` curated Rfam models, frozen Stage A Pilot 1 rules, ALL 5 arms balanced):**
  - Scanned **`207,342 / 207,343`** DNA-backed genomes (`722` RAK-PR, `14,426` EQ, `107,006` SPIRE [`1` missing = known malformed SPIRE `alt_id`], `85,188` ATB) across **`669,152,295` upstream intergenic windows (`176,053.01 Mbp`)** with **`0` genomes skipped and `0` windows skipped across all 5 arms**.
  - Raw `cmscan --cut_ga` hits: **`2,088,325` `real`**, `34` `shuffled_genome` (`0.0016%`), `54` `reversed_upstream` (`0.0026%`). `365` AntiFam families excluded across all 4 catalog HMM tables (`0` remaining, `0` empty `fam_id`).
  - **Row-count erratum (corrected from `FROZEN.json` per scorer):** `b4e2_layerB_riboswitch_207k.parquet` has `283,105` `real` rows (`238,086` distinct families), of which **`63,238` rows pass the conservation gate** (`54,979` distinct families: `8,591` TM `>= 4` + `54,647` soluble pairs) and **`219,867` rows fail** (fixing `"228,126"` in `FROZEN.json`, which subtracted conserved families from total rows). Only `arm == "real"` rows are statements; the other 4 arms (`upstream_gene` `211,615` rows, `far_gene` `362,035`, `shuffled_genome` `73`, `reversed_upstream` `75`) are controls stored in the same file (`upstream_gene` carries scores up to `0.96`).
- **Shard 16 disclosure, code versions, & giant-megabin caveat:**
  - Shards `0..15` and `17..63` (`63` shards) ran under commit `7ce3b9cc` (worker SHA `3df40710...`). Earlier Shard 16 attempts timed out on `nid00215` and `nid00027` due to input size (correcting an earlier "slow node" hypothesis): SPIRE megabin **`spire_v1_095_000325879`** (`525.3 Mbp`, `752,950` genes, `48,513` contigs — `~200x` a normal genome, plus `spire_v1_095_000330199` [`27,111` genes] and `spire_v1_095_000330200` [`35,362` genes]) had been placed on 1 CPU core.
  - Shard 16 (`16553782_16`, `13m56s`) ran under commit `ca0cc49a` (worker SHA `f5190a6b...`, fanning `> 15,000`-gene megabins across 192 cores in `75.8s / 8.5s / 9.2s` and scanning the other `3,240` genomes per-genome with `0` skips). Stage 3 aggregate (`16554007`, commit `62fb252b`, worker byte-identical to `ca0cc49a`) verified 100% identical hit sets (`[1,096, 1,096, 1,096]` real, `[0, 0, 0]` rev) across all 3 scheduling paths on `200` Shard 16 genomes (testing the final code's copy of `_scan_direct_worker`, not the `7ce3b9cc` file directly).
  - **Giant-megabin caveat (unverified):** All 3 giant SPIRE megabins (`d__Bacteria` in metadata, empty `species_gtdb`) yielded **`0` riboswitch hits across `815,423` windows** (vs `~2,500` expected at the `~0.31%` catalog rate); scan time per window was normal and DNA was `40–45%` GC with `~1.4` genes/kbp (possibly non-bacterial DNA, **unverified**).
  - **Unnamed-species sensitivity (`species_gtdb == ""` definition):** In `b4e2_genome_manifest.parquet`, **`101,095`** genomes have an empty `species_gtdb` string (`""`: `78,976` SPIRE, `20,000` ATB, `2,119` Empty Quarter, `0` RAK-PR) and trigger the `genome_id` fallback (each counted as its own lineage). An additional **`125`** Empty Quarter genomes store the literal placeholder `"s__"` (giving **`101,220`** genomes total without a species epithet: `2,244` Empty Quarter), which `NULLIF(species_gtdb, '')` did not null out so those `125` collapsed into one shared literal `"s__"` lineage. Under the empty-string fallback rule, distinct `real`-arm conserved families are **`54,979`** as built, **`39,489`** with non-empty `species_gtdb` only, and **`54,267`** if the `20,000` unnamed ATB genomes count as one lineage.
  - **Pilot 1 coverage overlap (coverage only, all 3 positional arms):** `real` `639/688 = 92.9%` (`454/688` in Stage A Pilot 1B); `upstream_gene` `174/207 = 84.1%`; `far_gene` `257/424 = 60.6%`.

- **Blind score source:** `score_requests/b4e2_riboswitch_207k/result.md` (experimental GO key):
  - **Part A — Stage A gene-level table filtered by the new 207k conservation rule:** `real` `111 / 148 = 0.750 [0.672–0.817]` any term (`84 / 148 = 0.568` all leaf; first gene downstream `42 / 61 = 0.689`; not in `v9.5` training `4 / 20`; `upstream_gene` `0 / 16`; `far_gene` `2 / 28`; chance `8.4 / 148`). Scaling to 207k genomes recovered all 10 right genes dropped by the 2,722-genome filter (`111` vs `101`), **only because `>= 3` lineages / `>= 2` phyla no longer filters model-organism genes (`148 / 149` pass)**. Paired with `v9.5.1` unchanged: `v9.5.1` right on `133`, this table `111`, right only here `3` (**no gain over `v9.5.1` on studied genes**).
  - **Part B — New catalog-wide family-level test (`5,972` families containing `6,765` experimentally annotated model-organism proteins; looser ligand-class match — lower bound per pair, read against controls and chance):**

| Selection (`real` arm unless noted; `b4e2_layerB_riboswitch_207k.parquet`) | Catalog rows | Right / scorable pairs | Chance | Controls (`upstream` / `far`) |
|---|---:|---:|---:|---:|
| **All `real` rows** | `283,105` | `549 / 5,082 = 0.108 [0.100–0.117]` | `0.041` | `0.055` (`452/8,179`) / `0.042` (`901/21,555`) |
| **Passes conservation rule (`>= 3` lin or `>= 2` phy)** | **`63,238`** | **`403 / 2,258 = 0.178 [0.163–0.195]`** | `0.047` | `0.072` (`243/3,357`) / `0.050` (`450/8,961`) |
| Fails conservation rule | `219,867` | `167 / 2,981 = 0.056` | `0.036` | — |
| Seen in 1 lineage only | `193,669` | `142 / 2,454 = 0.058` | `0.034` | `0.041` (gene before) |
| `3–9` / `10–99` / `100–999` / `>= 1,000` lineages | — / — / — / `432` | `0.096` / `0.231` / `0.397` / `0.633 [0.543–0.716]` | `0.039–0.083` | `>= 100` lin: `0.151` (`14/93`) / `0.145` (`23/159`) |
| Hand-set `score >= 0.90` alone (`0.7–0.9` / `0.5–0.7`) | — | `72 / 219 = 0.329` (`0.119` / `0.082`) | `0.031` (`0.035` / `0.049`) | `score` column poorly separates right from wrong |
| Passes rule + usually first gene | `23,703` | `160 / 444 = 0.360 [0.316–0.407]` | `0.054` | — |
| **PROPOSED Tier 1:** passes rule + usually first gene + **`>= 100` lineages** | **`1,302`** | **`88 / 138 = 0.638 [0.552–0.718]`** | `0.072` | **`0.15` controls** (`0.151` upstream / `0.145` far at `>= 100` lin) |
| **PROPOSED Tier 2:** passes rule + usually first gene + **`10–99` lineages** | **`5,879`** | **`57 / 160 = 0.356`** (`>= 10` lin Tiers 1+2 combined: `7,181` rows, `145/298 = 0.487`) | `0.061` | — |
| New pairs (Tiers 1+2 combined: `passes` + 1st gene + `>= 10` lin, **NOT in Stage A**) | — | **`93 / 231 = 0.403 [0.339–0.469]`** | `0.060` | **First measured gain beyond Stage A organisms** |
| Shuffled / reversed DNA controls | `73` / `75` | `0 / 10`, `0 / 4` | — | — |

  - **Critical interpretation & caveats:**
    1. **Do NOT present `283,105` real rows or `63,238` rule-passing rows as riboswitch-supported substrate statements.** Most of the table (`193,669` single-lineage rows) is no better than the positional control (`0.058` vs `0.041`; chance `0.034`), and the `>= 3`-lineage / `>= 2`-phyla rule is far too weak (`0.178`).
    2. **Post-hoc tier caveat:** The Tier 1 (`1,302` rows: **`0.64` real vs `0.15` controls at `>= 100` lineages**) and Tier 2 (`5,879` rows: `57 / 160 = 0.356`) cut-offs were **chosen after seeing this score on these same proteins**; treat them as **proposed, not independently tested** — they require an independent test before being shown as confidence levels in Stage C. All remaining `275,924` real rows must be labelled `"element nearby, unverified"`.
    3. **Scope of the rate:** `"Right"` is a lower bound on a looser ligand-class measure covering `1,895` of `238,086` `real` families that contain a studied model-organism protein (not a rate for unstudied families; proteins not in `v9.5` training: `126 / 1,772 = 0.071` overall; `7,193` rows from 2 RNA models have no scorer ligand class). Controls also rise with lineage count (`0.15` at `>= 100` lineages: `14/93 = 0.151` upstream, `23/159 = 0.145` far) because widely conserved operon neighbours share pathway terms, giving a clear real-minus-control gap (`0.64` vs `0.15` at `>= 100` lineages).
    4. **Lineage-count caveat:** All lineage bins above inherit the empty-string fallback (`101,095` genomes with `species_gtdb == ""` each counted as one lineage; `125` Empty Quarter `"s__"` genomes collapsed into one literal lineage).
    5. **Not measured:** Membrane proteins separately at the proposed tiers (`456` pairs overall, `0.136`), named-species-only sensitivity on the experimental key, the 3 giant megabins, and GO terms (table has none).

---

## 3. Planned in GSPA v9.6 Plan (Rev 4) but Not Delivered / Deferred

To keep the record exact, the following items from `GSPA_v96_PLAN.md` (Rev 4) were intentionally deferred or excluded from Stage B (per `questions/03-step4-proposals.answer.md` and blind evaluation outcomes):

1. **Step 4D — Predicted Protein Complexes (`9,957` pair structures):** Deferred out of Stage B; not scored or delivered.
2. **Full `350,000`-Structure ESMFold Domain-Chopping Run:** Deferred pending Robert's go/no-go after Steps 3 and 4C. Measured cost is `~6.9` Shaheen node-hours; recommended only as a separately labelled class-level fallback for `>= 2`-domain structures with no full-chain call (never 4-digit, dark accuracy unmeasured).
3. **Catalog-Scale Defence/Resistance Systems Table:** Step 4A delivered and blind-scored the prototype on `targets_systems.tsv` (`11,380` families); full catalog scaling awaits adding `Bakta_Expert` anchors and recalibrating for the real catalog base rate.
4. **Structural Veto Score Lowering (Bidirectional Main GO Table):** Deferred after Stage A Pilot 2 showed only `42` of `834` vetoed hidden-family terms were scorable (`792` unknown harm); no scores in `v9.5.1` were lowered.
5. **Lineage / Envelope Flags as Shipped Output:** Held out of shipped output after Stage A Pilot 3 and Step 4B diagnostic audit showed no truth key, high `0.50` flag rates, non-monotone slopes, and Empty Quarter marker co-occurrence unexplained by CheckM contamination.
6. **Riboswitch / T-Box Terms in Main GO Table:** Explicitly excluded; `b4e2_layerB_riboswitch_207k.parquet` is typed Layer B only (`ChEBI` statements, no `go_id`), with no gain over `v9.5.1` on studied genes.
7. **Positional Replacement / Within-Species ATB Swaps:** Deferred (not executed in Stage A or Stage B).
8. **Deferred Layer B Metadata Columns & Catalog-Scale Random Controls (Step 4E-1):** `null_rate`, measured precision on single-blank families, labelled/blank stratum, mapped GO terms, and catalog-scale random fold-hit controls were omitted from Step 4E-1 and deferred.
9. **GO Scoring of Step 2 (`b2_chem_recal_go_additive.parquet`) & Step 4A:** Step 2's additive GO table started from `v9.5` core rather than `v9.5.1` and was left as a format check only; Step 4A produced typed system statements only (no GO table, no comparison with `v9.5.1`).
10. **Operon Gene-Overlap (`<= 10 bp`) Test:** Not tested in Stage A or Stage B.
11. **Shared-Ancestry / Phylogeny Correction & Scoring of Empty Quarter and Culture Genomes for Systems (Step 4A):** Not implemented in the Step 4A prototype (`n_lineages` counts genomes without phylogenetic correction, and Empty Quarter MAGs and culture genomes were not separately scored for systems).
12. **Stage C Integration & Release:** Stage C catalog integration, release assembly, and website/SQLite updates have **not** started; all recommendations in Section 1 are recommendations for Stage C only.

---

## 4. Scratch Clean-Up & `/project/` Archival Accounting (Robert's 2026-12-09 20:30 Rule)

All scratch clean-up and archival ran inside `dtn` Slurm jobs (`16554420` `43s` and `16554457` `23s`; zero login-node `rm -rf`). Every frozen prediction folder, the Step 4B v2 diagnostic folder, shared references, and packed log archives were copied to `/project/k10018/gspa-v3/gspa-v9.6/` and **100% SHA-256-verified (including against every embedded SHA-256 in every `FROZEN.json`) BEFORE deleting their scratch copies**, leaving a one-line `MOVED_TO.txt` at every moved folder. Four non-frozen development/first-run work folders (`stage_b_b4a_systems`, `_v3`, `_v4` and `stage_b_b4b_taxon_audit`) were removed by job `16554457` (`22:05`) with no archived copy, although the scorer had asked for an archive first. `eval_sealed/` and `eval/` were never touched (`scratch_cleanup_audit.json`; note `b4e2_freeze_cleanup_audit.json` was written immediately after `FROZEN.json` by `16554420`). All sizes below use **binary units (`1 MiB = 1,048,576 B`, `1 GiB = 1,073,741,824 B`)**.

### 4.1 Implementer Scratch Size & File Count Before and After (`gspa-v9.6/{work,stage_a_predictions,stage_b_predictions,tools,logs,scripts}`)

| Directory | Before 4E-2 Cleanup (`scratch_baseline_before_4e2_cleanup.json`) | After Final Cleanup (`16554457`, `scratch_cleanup_audit.json`) | Change |
|---|---:|---:|---:|
| `work/` | `1,969,800,437 B` (`1,878.55 MiB`, `216` files) | `181 B` (`3` `MOVED_TO.txt` files) | `-1,878.55 MiB`, `-213` files |
| `stage_a_predictions/` | `119,286,115 B` (`113.76 MiB`, `21` files) | `222 B` (`3` `MOVED_TO.txt` files) | `-113.76 MiB`, `-18` files |
| `stage_b_predictions/` | `110,109,833 B` (`105.01 MiB`, `29` files) | `503 B` (`7` `MOVED_TO.txt` files) | `-105.01 MiB`, `-22` files |
| `tools/` *(note: `25,697` files / `~5.7 GiB` packed to `1` tar earlier in Step 3)* | `433,821,792 B` (`413.72 MiB`, `1` file) | `40 B` (`1` `MOVED_TO.txt` file) | `-413.72 MiB`, `0` files |
| `logs/` | `412,023 B` (`0.39 MiB`, `274` files) | `4,966 B` (`3` files: `MOVED_TO.txt` + job `16554457` logs) | `-0.39 MiB`, `-271` files |
| `scripts/` | `1,723,781 B` (`1.64 MiB`, `118` files) | `1,723,781 B` (`1.64 MiB`, `118` files) | `0` (commit-versioned scripts retained) |
| **TOTAL IMPLEMENTER DIRS** | **`2,635,153,981 B` (`2.454 GiB`, `659` files)** | **`1,729,693 B` (`1.65 MiB`, `135` files)** | **`-2.453 GiB (-99.93%)`, `-524` files** |

### 4.2 Summary of What Moved Where and What Was Removed (Binary `MiB` / `GiB`)

| Category | What Was Moved / Removed | Destination on `/project/k10018/gspa-v3/gspa-v9.6/` (SHA-256 Verified) |
|---|---|---|
| **Stage A frozen folders (3)** | `pilot1_riboswitch` (`7` files, `62.42 MiB`), `pilot2_struct_neighbor` (`7` files, `51.12 MiB`), `pilot3_taxon_flags` (`7` files, `0.22 MiB`) | `stage_a_predictions/{pilot1_riboswitch,pilot2_struct_neighbor,pilot3_taxon_flags}/` |
| **Stage B frozen folders (7)** | `b1_fold_only_ec4` (`2.56 MiB`), `b2_chem_recal` (`15.60 MiB`), `b3_domain_chop_10k` (`2.21 MiB`), `b4a_systems` (`0.49 MiB`), `b4c_multidom_bench` (`3.51 MiB`), `b4e1_struct_ec_catalog` (`80.63 MiB`), `b4e2_riboswitch_207k` (`8` files incl. `30.31 MiB` packed `b4e2_shards_hits_and_stats.tar.gz`) | `stage_b_predictions/{b1_fold_only_ec4,b2_chem_recal,b3_domain_chop_10k,b4a_systems,b4c_multidom_bench,b4e1_struct_ec_catalog,b4e2_riboswitch_207k}/` |
| **Diagnostics & references** | `work/stage_b_b4b_taxon_audit_v2` (`11` files, `1.60 MiB`, including `_tmp_b4b_v2_1796829867/` [`6` files incl. the SQL]); `work/a01_crosswalk` (`5` files, `1,485.44 MiB`); `work/a02_go_and_rfam` (`9` files, `9.59 MiB`); `tools/merizo_41d12fb_bundle.tar.gz` (`413.72 MiB`); `b4c_rcsb_nr30_pdbs.tar.gz` (`114.59 MiB`); `b3_pdb_manifest.parquet` (`3.01 MiB`) | `stage_b_diagnostics/b4b_taxon_audit_v2/` (with `_tmp_b4b_v2_1796829867/` archived inside), `refs/{a01_crosswalk,a02_go_and_rfam,b4c_rcsb_nr30_pdbs.tar.gz,b3_pdb_manifest.parquet}`, `tools/merizo_41d12fb_bundle.tar.gz` |
| **Packed logs (274 loose logs)** | `146` Step 4E-2 logs (`16554420`) + `128` Stage A & Steps 1–4 logs (`16554457`) | `logs/logs_b4e2_riboswitch_207k.tar.gz` (`c940a3be...`), `logs/logs_v96_stage_ab_20261209_190540.tar.gz` (`d7ccb395...`) |
| **Removed work folders** | `work/stage_b_b4e2_riboswitch_207k/{shards_genes,shards_hits}` (`128` shard files preserved in archive first) + `work/stage_b_b4e2_riboswitch_207k` + `13` Stage A/B `work/` dirs (`57` files, `231,311,700 B` = `220.60 MiB`): `9` work copies of frozen results (same file count and size as their verified `/project/` frozen folders), plus `4` non-frozen folders removed with **no copy anywhere** — systems dev runs `stage_b_b4a_systems`, `stage_b_b4a_systems_v3`, `stage_b_b4a_systems_v4` (`3` files each) and first lineage audit `stage_b_b4b_taxon_audit` (`5` files), removed in job `16554457` (`22:05`) although the scorer had asked for an archive first | Frozen final tables preserved bit-for-bit on `/project/`; the `4` non-frozen dev/v1 work folders have no archived copy |

---

## 5. Complete Stage B Compute Accounting (`sacct`, All Implementer Jobs)

Source: Shaheen `sacct -S 2026-12-09T13:00:00` (all `v96_*` implementer jobs, excluding scorer's `v96_sealed*` jobs; zero ORIX GPU-hours used).

| Step | Slurm Jobs (`workq` / `dtn`) | Failed / Cancelled Jobs | Total `workq` Wall Seconds | Total `workq` Node-Hours | Failed / Cancelled Node-Hours | `dtn` Wall Seconds (`16` CPUs) |
|---|---:|---:|---:|---:|---:|---:|
| Step 1 (`b1_fold_only_ec4`) | `1 / 0` | `0` | `13` | `0.004` | `0.000` | `0` |
| Step 2 (`b2_chem_recal`) | `3 / 0` | `0` | `56` | `0.016` | `0.000` | `0` |
| Step 3 (`b3_domain_chop_10k`) | `10 / 0` | `3` | `1,224` | `0.340` | `0.026` | `0` |
| Step 4B (`b4b_taxon_audit`) | `3 / 0` | `1` | `59` | `0.016` | `0.006` | `0` |
| Step 4C (`b4c_multidom_bench`)* | `8 / 0` | `4` | `392` | `0.109` | `0.011` | `0` |
| Step 4A (`b4a_systems`) | `7 / 0` | `1` | `152` | `0.042` | `0.000` | `0` |
| Step 4E-1 (`b4e1_struct_ec_catalog`) | `5 / 0` | `2` | `91` | `0.025` | `0.002` | `0` |
| Step 4E-2 (`b4e2_riboswitch_207k`)** | `73 / 1` | `6` | `76,664` | `21.296` | `1.788` | `43` |
| Full scratch clean-up & archive (`16554457`) | `0 / 1` | `0` | `0` | `0.000` | `0.000` | `23` |
| **Stage B Total** | **`110 / 2`** | **`17`** | **`78,651`** | **`21.848`** | **`1.833`** | **`66`** (`0.018` job-hr) |
| *(For reference: Stage A Total)* | `26 / 0` | `1` | `7,184` | `1.996` | `1.131` | `0` |
| **Combined v9.6 (Stage A + Stage B)** | **`136 / 2`** | **`18`** | **`85,835`** | **`23.844`** | **`2.964`** | **`66`** |

- **Scorer Shaheen compute (separate from implementer totals above):** `4` sealed key-building jobs (`v96_sealed*`, `0.184` `workq` node-hours) and `2` scratch inventory jobs of under one minute each.

*\*Includes shared `4s` prep job `16550449` (`v96_b4_prep`) used by both 4A and 4C.*
*\*\*Before freeze: `72` `workq` jobs = `21.295` node-hr (`1.787` failed/cancelled); `1` failed `2s` `workq` freeze attempt (`16554256`, read-only `/project` mount) + `1` successful `43s` `dtn` freeze (`16554420`). Successful 64-shard scan worker time only = `19.158` node-hr.*
