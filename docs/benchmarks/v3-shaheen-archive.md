# Shaheen `/scratch` to `/project` Output Archive (`v3-shaheen-archive`)

Status: complete (2026-11-06). All 36 completed GSPA v3 analysis output folders (`71` `.tar.zst` archives, `191,853` archived files totaling `5,575,721,658,893` B / `5.576 TB` uncompressed) were archived from `/scratch/project/k10018/gspa-v3/out/` to `/project/k10018/gspa-v3/out-archive/` (`447,570,938,622` B / `447.571 GB` compressed), verified on Shaheen `dtn` nodes, and removed from `/scratch`, freeing **`5,600,784,279,459` bytes (`5.601 TB` / `5.094 TiB`)**.

## 1. Storage and Archiving Convention

1. **Separation of inputs, active scratch outputs, and completed archives**:
   - **Inputs (`/project/k10018/gspa-v3/`)**: Read-only on compute nodes; holds reference databases, model bundles, cohort layouts, and staged live inputs (`/project/k10018/gspa-v3/live-inputs/`).
   - **Active outputs (`/scratch/project/k10018/gspa-v3/out/`)**: Compute jobs write run outputs to `/scratch` (subject to a 60-day purge policy and a 10 TB capacity-tier / 11 TB total quota for user `hohndor`).
   - **Completed archives (`/project/k10018/gspa-v3/out-archive/<name>/`)**: Finished analysis outputs are archived back to `/project` via the `dtn` data-transfer partition (verified writable in Slurm test job `15834280` on `dtn1`).
2. **Inode preservation via `zstd` tar archives**:
   - Because `/project` enforces a `1,000,000`-file limit for user `hohndor` (`813,902` files used before archiving), completed directories are never copied as raw file trees.
   - Folders under ~400 GB are stored as a single archive (`<name>.tar.zst`) alongside `<name>.tar.zst.sha256`, `MANIFEST.tsv` (relative path, byte size, and SHA-256 of every file computed on `/scratch` prior to archiving), and `README.md` (4 files per folder).
   - Folders exceeding ~400 GB (`price-stage2b-rc1`, `price-taxon-rc2`, `price-production-rc1`, `price-context-v1`) are split into one archive per top-level subfolder (`<name>__<sub>.tar.zst`) so no single archive exceeds ~500 GB.
3. **Three-step verification gate before `/scratch` deletion**:
   - **Step 1 (Archive checksum)**: Recompute SHA-256 of `<archive>.tar.zst` on `dtn` and match against `<archive>.tar.zst.sha256`.
   - **Step 2 (Member count)**: Stream `zstd -dc <archive>.tar.zst | tar -tf - | wc -l` and verify exact equality with the line count of `MANIFEST.tsv`.
   - **Step 3 (Random sample extraction)**: Extract 25 random regular files (or all regular files when fewer than 25 exist) from `<archive>.tar.zst` into temporary work space and verify that both byte size and SHA-256 match `MANIFEST.tsv`.
   - Only after all three checks pass is the corresponding `/scratch` directory (or archived subset) deleted (`rm -rf`).

## 2. Quota and Usage (`kuq`) Before and After

| Filesystem / Tier | Before (`2026-11-06T14:42+03:00`) Used | Before Files | After (`2026-11-06T17:05+03:00`) Used | After Files | Quota / Limit | Net Change |
|---|---:|---:|---:|---:|---|---|
| `/scratch` (total) | `10.05 T` (`10.04 T` at spec snapshot) | `446,964` | **`6.453 T`** | **`311,653`** | `11 T` / `1,024,000` files | **`-3.60 T` net (`-135,311` files)** |
| `/scratch` (`capacity` tier) | `10.00 T*` (`9.99 T` at spec snapshot) | `446,964` | **`5.812 T`** | **`311,653`** | `10 T` | **`-4.19 T` net** |
| `/scratch` (`bandwidth` tier) | `54.57 G` | — | `649.4 G` | — | `1 T` | `+594.8 G` (concurrent active jobs) |
| `/scratch` (`iops` tier) | `264.8 M` | — | `7.332 G` | — | `50 G` | `+7.07 G` (concurrent active jobs) |
| `/project` (user `hohndor`) | `12.75 T` (`12.74 T` at spec snapshot) | `813,902` | **`13.21 T`** | **`832,746`** | `80 T` project / `1,000,000` files | **`+0.46 T` (`+18,844` files incl. `live-inputs/`)** |

> Note: While archiving ran between 14:42 and 17:05 AST, concurrent compute jobs (`ctx-*-v1`, `offgrowth-determinism-v1`, `stage1-conflict-ranking-v1`) wrote ~1.4 TB of new outputs to `/scratch`. Direct `du -sb` measurement across the 36 archived folders recorded **`5,612,249,948,269` B (`5.612 TB` / `5.104 TiB`)** before archiving, **`11,465,668,810` B (`11.47 GB` / `10.68 GiB`)** kept on `/scratch` as live inputs in the 8 split folders, and **`5,600,784,279,459` B (`5.601 TB` / `5.094 TiB`)** directly freed from `/scratch`.

## 3. Summary of All 36 Archived Folders

| Batch | Folder Name | Mode / Archives | `/scratch` Size Before (`du -sb`) | Uncompressed Archived Bytes | Archive Size (`.tar.zst`) | Archived Files | Verification Result (Slurm Job / Node) | `/scratch` Freed (`du -sb`) | Report & Plan/Commit |
|---:|---|---|---:|---:|---:|---:|---|---:|---|
| 1 | `price-stage2b-rc1` | full (14 archives) | 1,329,471,796,147 | 1,329,467,102,131 | 146,085,709,767 | 6,681 | PASS (`15834371` on `dtn1`: all 14 sub-archives sha256 OK, `tar -tf` 6,681/6,681, 25/25 sample OK each) | 1,329,471,796,147 | `docs/benchmarks/v3-price-stage2b.md, docs/benchmarks/v3-price-rc-evaluation.md` (`155683fb (tag v3.0.1)`) |
| 1 | `price-taxon-rc2` | full (10 archives) | 1,152,888,318,129 | 1,152,884,451,505 | 94,840,546,499 | 6,046 | PASS (`15835515` on `dtn2`: all 10 sub-archives sha256 OK, `tar -tf` 6,046/6,046, 25/25 sample OK each) | 1,152,888,318,129 | `docs/benchmarks/v3-price-taxon-fix.md` (`155683fb (tag v3.0.1, RC2 JAR ade3ec60)`) |
| 1 | `price-taxon-rc2-attempt1-ledger-size` | full (1 archive) | 3,602,145,672 | 3,600,261,512 | 457,373,102 | 1,994 | PASS (`15834373` on `dtn3`: sha256 OK, `tar -tf` 1,994/1,994, 25/25 sample OK) | 3,602,145,672 | `docs/benchmarks/v3-price-taxon-fix.md` (`155683fb (tag v3.0.1, RC2 JAR ade3ec60)`) |
| 2 | `row11-ec-go-agent-v1` | full (1 archive) | 96,939,398,471 | 96,938,530,119 | 7,132,739,647 | 2,361 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 2,361/2,361, 25/25 sample OK) | 96,939,398,471 | `docs/benchmarks/v3-row11-ec-go-agent.md` (`e3ea594f / aca4c64d`) |
| 2 | `role-genome-arm-v1` | full (1 archive) | 115,285,438,836 | 115,282,223,456 | 1,721,452,552 | 6,088 | PASS (`15834446` on `dtn3`: sha256 OK, `tar -tf` 6,088/6,088, 25/25 sample OK) | 115,285,438,836 | `docs/benchmarks/v3-roles-agent-closure.md, docs/benchmarks/v3-role-truth-benchmark.md` (`benchmark/v3/results/roles-agent-closure-v1/plan_frozen.md (aca4c64d)`) |
| 2 | `rolefence-arm-v1` | full (1 archive) | 23,447,849,078 | 23,446,976,630 | 203,941,960 | 1,700 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 1,700/1,700, 25/25 sample OK) | 23,447,849,078 | `docs/benchmarks/v3-role-truth-benchmark.md` (`498560f3 (tag v3.0.0)`) |
| 2 | `pu-learning-v1` | full (1 archive) | 20,605,380,965 | 20,604,148,069 | 649,335,499 | 1,720 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 1,720/1,720, 25/25 sample OK) | 20,605,380,965 | `docs/benchmarks/v3-row4-pu-learning.md` (`e3ea594f / aca4c64d`) |
| 2 | `offgrowth-v1` | full (1 archive) | 15,207,382,134 | 15,207,312,502 | 245,491,337 | 265 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 265/265, 25/25 sample OK) | 15,207,382,134 | `docs/benchmarks/v3-offgrowth-discovery.md, docs/benchmarks/v3-offgrowth-improvement-exploration.md` (`155683fb (tag v3.0.1)`) |
| 2 | `offgrowth-full-v1` | full (1 archive) | 9,313,028,086 | 9,312,937,974 | 248,230,960 | 528 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 528/528, 25/25 sample OK) | 9,313,028,086 | `docs/benchmarks/v3-offgrowth-full-panel.md` (`benchmark/v3/results/offgrowth-full-v1/plan_frozen.md (aca4c64d)`) |
| 2 | `offgrowth2-v1` | full (1 archive) | 924,201,912 | 924,152,760 | 471,470,399 | 276 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 276/276, 25/25 sample OK) | 924,201,912 | `docs/benchmarks/v3-offgrowth-improvement.md, docs/benchmarks/v3-transporter-pairing-replay.md` (`e3ea594f`) |
| 2 | `stage2b-followups-v1` | full (1 archive) | 7,902,917,956 | 7,902,659,908 | 1,575,203,817 | 2,492 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 2,492/2,492, 25/25 sample OK) | 7,902,917,956 | `docs/benchmarks/v3-stage2b-followups.md` (`155683fb (tag v3.0.1)`) |
| 2 | `price-reference-rc1` | full (1 archive) | 524,610,772 | 524,504,276 | 102,084,004 | 350 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 350/350, 25/25 sample OK) | 524,610,772 | `docs/benchmarks/v3-price-rc-evaluation.md, docs/benchmarks/v3-price-reference-evaluation.md` (`155683fb (tag v3.0.1)`) |
| 2 | `biology-rc1` | full (1 archive) | 109,055,757 | 108,990,221 | 31,031,652 | 311 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 311/311, 25/25 sample OK) | 109,055,757 | `docs/benchmarks/v3-biology-checks.md` (`155683fb (tag v3.0.1)`) |
| 2 | `absence-crossfeeding-v1` | full (1 archive) | 221,878,283 | 209,631,243 | 24,267,258 | 8,694 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 8,694/8,694, 25/25 sample OK) | 221,878,283 | `docs/benchmarks/v3-absence-crossfeeding-closure.md` (`aca4c64d`) |
| 2 | `wp5-recovery-v1` | full (1 archive) | 1,196,131,234 | 1,194,435,490 | 144,915,607 | 4,123 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 4,123/4,123, 25/25 sample OK) | 1,196,131,234 | `docs/benchmarks/v3-wp5-masked-recovery.md` (`aca4c64d`) |
| 3 | `wp4-pilot-v1` | diff (1 archive) | 55,713,621,999 | 55,219,821,606 | 858,505,682 | 3,268 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 3,268/3,268, 25/25 sample OK) | 55,713,621,999 | `docs/benchmarks/v3-wp4-cohort-recurrence.md` (`498560f3 / aca4c64d`) |
| 3 | `wp4-full-v1` | diff (1 archive) | 20,569,750,250 | 11,896,578 | 444,168 | 8,401 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 8,401/8,401, 25/25 sample OK) | 20,569,750,250 | `docs/benchmarks/v3-wp4-cohort-recurrence.md` (`498560f3 / aca4c64d`) |
| 3 | `wp4-full-v1-out` | full (1 archive) | 54,712,696,104 | 54,700,313,896 | 6,093,778,155 | 4,888 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 4,888/4,888, 25/25 sample OK) | 54,712,696,104 | `docs/benchmarks/v3-wp4-cohort-recurrence.md` (`498560f3 / aca4c64d`) |
| 3 | `wp4-search-v1` | diff (1 archive) | 45,446,337,071 | 44,776,945,441 | 11,518,510,997 | 9,079 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 9,079/9,079, 25/25 sample OK) | 45,446,337,071 | `docs/benchmarks/v3-wp4-cohort-recurrence.md` (`498560f3 / aca4c64d`) |
| 3 | `wp4-fenced-reference-v1` | diff (1 archive) | 3,264,073,138 | 6,895 | 2,490 | 20 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 20/20, 20/20 sample OK) | 3,264,073,138 | `docs/benchmarks/v3-wp4-cohort-recurrence.md` (`498560f3 / aca4c64d`) |
| 4 | `gapfix-regression-v1` | full (1 archive) | 28,263,122,324 | 28,257,899,924 | 499,238,533 | 7,238 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 7,238/7,238, 25/25 sample OK) | 28,263,122,324 | `docs/benchmarks/v3-gapfix-regression.md` (`584f9d86`) |
| 4 | `gapfix-speed-v1` | full (1 archive) | 6,502,682,022 | 6,499,470,758 | 330,917,293 | 4,146 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 4,146/4,146, 25/25 sample OK) | 6,502,682,022 | `docs/benchmarks/v3-gapfix-speed.md` (`7fdc83cc / 0c07c16b`) |
| 4 | `gapfix-default-on-v1` | full (1 archive) | 10,368,942,622 | 10,368,889,374 | 328,677,186 | 54 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 54/54, 25/25 sample OK) | 10,368,942,622 | `docs/benchmarks/v3-gapfix-go-boost.md` (`7b070f26 / 2aa14f81`) |
| 4 | `operon-ec-prior-v1` | full (1 archive) | 14,567,378,045 | 14,565,379,197 | 1,637,389,320 | 8,425 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 8,425/8,425, 25/25 sample OK) | 14,567,378,045 | `docs/benchmarks/v3-operon-ec-prior.md` (`benchmark/v3/results/operon-ec-prior-v1/plan_frozen.md (9f79662e / b2eaf0a8)`) |
| 4 | `operon-ec-prior-v2` | full (1 archive) | 13,912,944,582 | 13,910,941,638 | 1,601,519,114 | 11,300 | PASS (`15835626` on `dtn3`: sha256 OK, `tar -tf` 11,300/11,300, 25/25 sample OK) | 13,912,944,582 | `docs/benchmarks/v3-operon-ec-prior-v2.md` (`benchmark/v3/results/operon-ec-prior-v2/plan_frozen.md (14a5254d / 331da0d3)`) |
| 4 | `operon-ec-prior-v3` | full (1 archive) | 13,260,233,826 | 13,258,656,866 | 1,582,187,445 | 2,224 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 2,224/2,224, 25/25 sample OK) | 13,260,233,826 | `docs/benchmarks/v3-operon-ec-prior-v3.md` (`benchmark/v3/results/operon-ec-prior-v3/plan_frozen.md (c69d0a03 / a872faf4)`) |
| 4 | `operon-default-on-v1` | full (1 archive) | 113,268,484 | 113,211,140 | 45,559,996 | 56 | PASS (`15834469` on `dtn4`: sha256 OK, `tar -tf` 56/56, 25/25 sample OK) | 113,268,484 | `docs/benchmarks/v3-operon-regression.md` (`dbbca093 / 47d1172c`) |
| 4 | `sparse-cuts-replay-v1` | full (1 archive) | 505,257,246 | 505,240,862 | 115,239,826 | 138 | PASS (`15834470` on `dtn4`: sha256 OK, `tar -tf` 138/138, 25/25 sample OK) | 505,257,246 | `docs/benchmarks/v3-sparse-cuts-replay.md` (`benchmark/v3/results/sparse-cuts-replay-v1/PLAN.md (e3ea594f)`) |
| 5 | `price-production-rc1` | split (6 archives) | 1,142,091,500,739 | 1,142,086,474,992 | 94,145,126,447 | 5,023 | PASS (`15835626` on `dtn3`: all 6 sub-archives sha256 OK, `tar -tf` 5,023/5,023, 25/25 sample OK each) | 1,142,089,981,168 | `docs/benchmarks/v3-price-rc-evaluation.md, docs/benchmarks/v3-price-production-collection.md` (`155683fb (tag v3.0.1)`) |
| 5 | `price-context-v1` | split (9 archives) | 953,494,285,948 | 952,566,304,863 | 48,294,221,669 | 5,925 | PASS (`15835626` on `dtn3`: all 9 sub-archives sha256 OK, `tar -tf` 5,925/5,925, 25/25 sample OK each) | 952,568,209,503 | `docs/benchmarks/v3-price-calibration-context.md` (`498560f3 (tag v3.0.0)`) |
| 5 | `row5-masked-context-v1` | split (1 archive) | 353,992,831,523 | 344,642,797,202 | 23,227,502,088 | 57,270 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 57,270/57,270, 25/25 sample OK) | 344,642,956,946 | `docs/benchmarks/v3-row5-masked-context.md, docs/benchmarks/v3-options-contig-context.md` (`e3ea594f / aca4c64d`) |
| 5 | `price-contract-learned-v1` | split (1 archive) | 44,573,256,077 | 43,588,249,211 | 1,953,742,623 | 4,382 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 4,382/4,382, 25/25 sample OK) | 43,589,887,611 | `docs/benchmarks/v3-price-contract-learned.md` (`498560f3 (tag v3.0.0)`) |
| 5 | `routes-learned-v1` | split (1 archive) | 5,465,643,178 | 5,418,203,575 | 183,327,578 | 291 | PASS (`15836032` on `dtn2`: sha256 OK, `tar -tf` 291/291, 25/25 sample OK) | 5,418,613,175 | `docs/benchmarks/v3-routes-learned-cohort.md` (`498560f3 (tag v3.0.0)`) |
| 5 | `routes-closure-v1` | split (1 archive) | 12,256,915,152 | 12,256,130,428 | 188,568,910 | 644 | PASS (`15836032` on `dtn2`: sha256 OK, `tar -tf` 644/644, 25/25 sample OK) | 12,256,834,940 | `docs/benchmarks/v3-routes-reporting-closure.md` (`498560f3 (tag v3.0.0)`) |
| 5 | `operon-regression-v1` | split (1 archive) | 28,151,264,921 | 27,989,744,863 | 570,073,038 | 9,422 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 9,422/9,422, 25/25 sample OK) | 27,997,293,791 | `docs/benchmarks/v3-operon-regression.md` (`71442859 / 2f11ffcd`) |
| 5 | `gapfix-go-boost-v1` | split (1 archive) | 27,384,409,586 | 27,376,761,788 | 462,612,004 | 6,030 | PASS (`15835627` on `dtn4`: sha256 OK, `tar -tf` 6,030/6,030, 25/25 sample OK) | 27,380,661,180 | `docs/benchmarks/v3-gapfix-go-boost.md` (`e4b4493f / d35403d8`) |
| **Total** | **36 folders** | **71 `.tar.zst` archives** | **5,612,249,948,269** | **5,575,721,658,893** | **447,570,938,622** | **191,853** | **All 71 archives verified (100% PASS)** | **5,600,784,279,459** | — |

### 3.1 Individual `.tar.zst` Archives for Multi-Part Folders (> ~400 GB)

| Parent Folder | Sub-Archive File | Uncompressed Bytes | Archive Size (`.tar.zst`) | File Count | SHA-256 | Verification |
|---|---|---:|---:|---:|---|---|
| `price-stage2b-rc1` | `price-stage2b-rc1__attempt1-spool-path.tar.zst` | 124,843 | 40,092 | 18 | `6386468f5494ae3de5f4b29b6c62b820dc0b489750063a3829c8f14ef25c9470` | sha256 OK, `tar -tf` 18/18, 18/18 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__attempt2-test-layout.tar.zst` | 47,187,230 | 41,770,681 | 31 | `791d32ac2d2472a8dee5ab7b448d71def1a795fcdb6d9d4a9d0b389698cffbb9` | sha256 OK, `tar -tf` 31/31, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__code.tar.zst` | 371,277 | 97,783 | 20 | `7cbca5333f5e33d775c518d77e26ee7491d885ac91e9f568f0bc8cadb62be6a6` | sha256 OK, `tar -tf` 20/20, 20/20 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__collection.tar.zst` | 1,281,827,699,042 | 128,706,704,988 | 3,963 | `4eca85696088483970bd8d227aa573e271df0409b024f99314588af1f3df233a` | sha256 OK, `tar -tf` 3,963/3,963, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__evaluation-15724205.tar.zst` | 105,922,481 | 22,154,536 | 127 | `9a36b61e0df2c901a494bdcd7fe8957ea5f0e54fae2e718096d0ba7c18a29a82` | sha256 OK, `tar -tf` 127/127, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__evaluation-15729831.tar.zst` | 253,510,775 | 52,051,145 | 77 | `43fca2e5581c0df948a268c22b204e27978324e833ab70d838cdb21f59f2debb` | sha256 OK, `tar -tf` 77/77, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__evaluation-failed-15722054-missing-bind.tar.zst` | 8,979,510 | 1,885,971 | 83 | `f827f7f19848bac8cbe4542cfc3796b5026b017ae56e6e0a73dc58a11defdd32` | sha256 OK, `tar -tf` 83/83, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__evaluation-failed-15723075-missing-jvm-bind.tar.zst` | 14,955,300 | 3,185,555 | 87 | `48d64d93966f4359980bddad0c5d3b118c4288f1ac1fc51f1066ad4513170033` | sha256 OK, `tar -tf` 87/87, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__fba_data.tar.zst` | 7,364,284 | 894,922 | 8 | `bb823c6e85e99f549efc2ad480c0a419b6eaa95f2e7c2698586aa6527d5caccb` | sha256 OK, `tar -tf` 8/8, 8/8 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__jobs.tar.zst` | 3,156,839 | 260,125 | 1,383 | `e33a6358a0ac988520f632ab980cf27811025a089d7cb7e6cf06cde01cfdad7b` | sha256 OK, `tar -tf` 1,383/1,383, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__local-executions.tar.zst` | 70,023,897 | 1,069,349 | 264 | `47692340707bb490ae9c5c7da8475b65adcca99e018912c5dd0ea071a223a105` | sha256 OK, `tar -tf` 264/264, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__root.tar.zst` | 46,787,390 | 41,662,370 | 2 | `4ebc11f156f60cc05b902808a0c8416587bce666ddfd4067e04d1583d6a233b3` | sha256 OK, `tar -tf` 2/2, 2/2 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__slurm.tar.zst` | 19,354 | 3,242 | 58 | `0999cc192b2f37d46ec03f95b7bf0a8e016a22c0f1798f6a9866ca3caf81c3e8` | sha256 OK, `tar -tf` 58/58, 25/25 sample OK |
| `price-stage2b-rc1` | `price-stage2b-rc1__smoke.tar.zst` | 47,080,999,909 | 17,213,929,008 | 560 | `180284a7c30c38d3a40759d0d7888b99a7d438d217d4e24171bff82bf61620bc` | sha256 OK, `tar -tf` 560/560, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__biology.tar.zst` | 121,935,331 | 10,325,582 | 267 | `3efa96ab8f68ff9a4f9ef05dc3c442bc3f0dbe55827782fa30a66856a8c70739` | sha256 OK, `tar -tf` 267/267, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__biology-failed-missing-constraints.tar.zst` | 114,607,148 | 9,983,072 | 267 | `2d45f8b6c2245c820b1ba5a45e36105921a851dab20bd1c0e127c8ea928f71a0` | sha256 OK, `tar -tf` 267/267, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__code.tar.zst` | 393,870 | 96,611 | 22 | `d2d33b05fb80bfefdf70311149973c490090b6dbc79e1033d4888d8828659c2b` | sha256 OK, `tar -tf` 22/22, 22/22 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__collection.tar.zst` | 1,144,511,009,763 | 94,207,480,013 | 3,303 | `f991e41ffc701ac9867cb5856858800399fd0bfea784117381a3311c2aaa7751` | sha256 OK, `tar -tf` 3,303/3,303, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__evaluation.tar.zst` | 260,712,662 | 52,870,006 | 144 | `c74f688d39eaed8c35260b7293ae8b9d9de596415d8b1163685920150d3e1c35` | sha256 OK, `tar -tf` 144/144, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__jobs.tar.zst` | 3,476,096 | 246,162 | 1,532 | `9d7575b9f4ba394db3e09750fd3afd9382ca88b0a817f1e75715d6f5ab92d475` | sha256 OK, `tar -tf` 1,532/1,532, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__local-executions.tar.zst` | 74,252,895 | 1,066,554 | 280 | `b66f552eccb079adc38f2576d43a707b6b8153bcc1886233e3025490c7abb84f` | sha256 OK, `tar -tf` 280/280, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__publication-staging.tar.zst` | 7,751,066,326 | 516,629,310 | 164 | `b14c50d34e738ab53fdc0d7da948cb76adcccff72ad8d13652082531f81c2c36` | sha256 OK, `tar -tf` 164/164, 25/25 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__root.tar.zst` | 46,976,543 | 41,845,425 | 2 | `a78b64a99412261c76d87a9ba2b0b53682a4afb4685be3da012b3a10008e0afd` | sha256 OK, `tar -tf` 2/2, 2/2 sample OK |
| `price-taxon-rc2` | `price-taxon-rc2__slurm.tar.zst` | 20,871 | 3,764 | 65 | `aafda990cc2cec58d30736a2d4ff6c54607d95be0baaf6c47f15bbb6472b4f72` | sha256 OK, `tar -tf` 65/65, 25/25 sample OK |
| `price-production-rc1` | `price-production-rc1__code.tar.zst` | 138,262 | 40,614 | 12 | `06ea345abc2573b3c034a680b5b58802a60b9eb4d6bf15a71dcc2f0cc23129dd` | sha256 OK, `tar -tf` 12/12, 12/12 sample OK |
| `price-production-rc1` | `price-production-rc1__collection.tar.zst` | 1,141,966,651,956 | 94,102,091,450 | 3,300 | `9fa8273df412f24be710a0d7c2adc3cce3dd3c9cdb3f332803e82d29d8babc28` | sha256 OK, `tar -tf` 3,300/3,300, 25/25 sample OK |
| `price-production-rc1` | `price-production-rc1__jobs.tar.zst` | 2,878,433 | 262,288 | 1,391 | `9687993dfc514eb1d946a1588194ca64095e148ba91789ebe8077d36c40d7b89` | sha256 OK, `tar -tf` 1,391/1,391, 25/25 sample OK |
| `price-production-rc1` | `price-production-rc1__local-executions.tar.zst` | 69,999,477 | 1,066,269 | 264 | `02c9d2062f93c84a34dbf5e4f0c133f4faa79e7494b8806a9ee66fa58a775da4` | sha256 OK, `tar -tf` 264/264, 25/25 sample OK |
| `price-production-rc1` | `price-production-rc1__root.tar.zst` | 46,787,804 | 41,662,716 | 2 | `7106d21b5c190cde3456c2e38254f539d7c021bf63681681f3a084d3f2b276ce` | sha256 OK, `tar -tf` 2/2, 2/2 sample OK |
| `price-production-rc1` | `price-production-rc1__slurm.tar.zst` | 19,060 | 3,110 | 54 | `e4d80bfc178f79ab69f3568f530f2e266a00cb26beed0713974f699e67af005c` | sha256 OK, `tar -tf` 54/54, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__cells.tar.zst` | 914,875,436,086 | 46,760,252,421 | 4,158 | `c43a0ec770a770bb148126c93aa86d2940202d77f5f2b50b415e2394016bf55d` | sha256 OK, `tar -tf` 4,158/4,158, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__cells-failed-24g.tar.zst` | 4,401,975,467 | 313,290,248 | 360 | `82cddbd19d390a3b33f66899d3e6c353db0ef50046380537abc3e61a4ca07e55` | sha256 OK, `tar -tf` 360/360, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__cells-pilot.tar.zst` | 32,935,121,808 | 1,197,353,278 | 34 | `ce70c79e181418d0dc578edd374f8e2ef1d30156fa07dbf8705b4da46136cb7e` | sha256 OK, `tar -tf` 34/34, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__code.tar.zst` | 6,124,166 | 972,114 | 187 | `a3221682d780512c10a44a13ae01b5cc56520151722ef132696d90f9ccc433e7` | sha256 OK, `tar -tf` 187/187, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__evaluation-15751702.tar.zst` | 363,058 | 15,199 | 26 | `865a2f6966282d2559b31ea2c23e7b858efbad265ac2da4157a034bb5aa9f2ad` | sha256 OK, `tar -tf` 26/26, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__inputs-models.tar.zst` | 339,218,647 | 20,377,152 | 88 | `5bd678e748f3acbdf78f8d40d6e0d16860dfe5ce9063ec16037108fd6c226861` | sha256 OK, `tar -tf` 88/88, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__jobs.tar.zst` | 867,040 | 45,687 | 1,001 | `eabcd711daf65d7146c611e15125391132f13a4fc4df2c7a117b24e05ac1d26c` | sha256 OK, `tar -tf` 1,001/1,001, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__slurm.tar.zst` | 29,658 | 5,033 | 66 | `28f8b2997db962b81bbe3739e3366b457b64bdaa92161187336bcc5432ea5266` | sha256 OK, `tar -tf` 66/66, 25/25 sample OK |
| `price-context-v1` | `price-context-v1__stage.tar.zst` | 7,168,933 | 1,910,537 | 5 | `b6a018b4ee5ff3349581b45ddc39e939c472976aec382344c08a2e813685df8e` | sha256 OK, `tar -tf` 5/5, 5/5 sample OK |

### 3.2 WP4 `/project` vs `/scratch` Comparison Details (Batch 3)

Before archiving the five `wp4-*` folders on `/scratch`, each was compared against the existing `/project/k10018/gspa-v3/wp4-*` folder by relative path, byte size, and 25-file random sample SHA-256:

| Folder | Already in `/project/k10018/gspa-v3/<name>` | Sample Check on Common Files | Scratch-Only Difference Archived to `out-archive/<name>/` | Scratch Folder Action |
|---|---|---|---|---|
| `wp4-pilot-v1` | `179` files (`492,010,402` B) | 25/25 SHA-256 matched | `3,268` files (`55,219,821,606` B -> `858,505,682` B `.tar.zst`) | Full `/scratch` folder deleted (`55,713,621,999` B freed) |
| `wp4-full-v1` | `6,441` files (`20,547,298,240` B) | 25/25 SHA-256 matched | `8,401` files (`11,896,578` B `runs-v1-seedbug/` logs -> `444,168` B `.tar.zst`) | Full `/scratch` folder deleted (`20,569,750,250` B freed) |
| `wp4-full-v1-out` | `0` files (empty directory) | N/A (empty) | All `4,888` files (`54,700,313,896` B -> `6,093,778,155` B `.tar.zst`) | Full `/scratch` folder deleted (`54,712,696,104` B freed) |
| `wp4-search-v1` | `829` files (`662,260,494` B) | 25/25 SHA-256 matched | `9,079` files (`44,776,945,441` B -> `11,518,510,997` B `.tar.zst`) | Full `/scratch` folder deleted (`45,446,337,071` B freed) |
| `wp4-fenced-reference-v1` | `87,857` files (`3,257,598,659` B) | 25/25 SHA-256 matched | `20` files (`6,895` B `jobs/` logs -> `2,490` B `.tar.zst`) | Full `/scratch` folder deleted (`3,264,073,138` B freed) |

## 4. Split-Folder Live Inputs Table (Batch 5)

For the 8 split folders still read by `.sbatch` harness wrappers or running context experiments, the live-input subset was copied as a plain file tree to `/project/k10018/gspa-v3/live-inputs/<name>/<same relative paths>`, verified by SHA-256 for every file, and **retained on `/scratch/project/k10018/gspa-v3/out/<name>/`** while only the completed result subfolders were archived and deleted from `/scratch`:

| Folder Name | What Stayed on `/scratch/project/k10018/gspa-v3/out/<name>/` | Staged `/project` Copy (`/project/k10018/gspa-v3/live-inputs/<name>/`) | Live Input Files | Live Input Bytes | What Was Archived to `out-archive/<name>/` & Deleted from `/scratch` |
|---|---|---|---:|---:|---|
| `price-production-rc1` | `collection/{plan.json,registration.json,collection-verification.json}` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/` (SHA-256 verified) | 3 | 1,511,379 | `code/`, `collection/cells/` (`3,300` files), `jobs/`, `local-executions/`, `slurm/`, root logs (`5,023` files, `1.142 TB` -> `94.15 GB` in 6 sub-archives) |
| `price-context-v1` | `inputs/`, `price-cohort/`, `cells/<index>/{*.gaps.jsonl,receipt.json}` | `/project/k10018/gspa-v3/live-inputs/price-context-v1/` (SHA-256 verified) | 755 | 924,147,229 | All other `cells/` outputs, `calibration/`, `evaluation/`, `jobs/`, `logs/`, `plan/`, `smoke/`, `work/`, root files (`5,925` files, `952.57 GB` -> `48.29 GB` in 9 sub-archives) |
| `row5-masked-context-v1` | `inputs/`, `inputs-models/`, `registry/`, `claims-filtered/`, `claims-diamond-price/`, `claims-diamond-cohort/`, `engine/`, root receipts/configs | `/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1/` (SHA-256 verified) | 8,680 | 9,319,277,457 | `cells-main/` and `cells/` (`57,270` files, `344.64 GB` -> `23.23 GB`) |
| `price-contract-learned-v1` | `plan/`, `parts/`, `models/`, `cells/*/receipt.json`, root `receipts.json` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/` (SHA-256 verified) | 69 | 983,163,666 | `cells/` execution outputs, `evaluation/`, `logs/`, `smoke/` (`4,382` files, `43.59 GB` -> `1.95 GB`) |
| `routes-learned-v1` | `engine/gspa-3.0.0.jar`, `model_logistic.json` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/` (SHA-256 verified) | 2 | 47,021,811 | `cohort/` and `price/` execution trees (`291` files, `5.42 GB` -> `183.3 MB`) |
| `routes-closure-v1` | `cohort18/direct.json` and root/cohort18 JSON configs | `/project/k10018/gspa-v3/live-inputs/routes-closure-v1/` (SHA-256 verified) | 8 | 55,574 | `cohort18/web/`, `cohort18/cli/`, `price/`, `logs/` (`644` files, `12.26 GB` -> `188.6 MB`) |
| `operon-regression-v1` | `main/cohort/observations/`, `main/cohort/gaps/`, root `receipts.json` | `/project/k10018/gspa-v3/live-inputs/operon-regression-v1/` (SHA-256 verified) | 37 | 153,950,650 | `main/cells/`, `main/price/`, `pilot/`, `logs/` (`9,422` files, `27.99 GB` -> `570.1 MB`) |
| `gapfix-go-boost-v1` | `receipts.json`, `cells/*/receipt.json`, `*.sha256`, `identity*` | `/project/k10018/gspa-v3/live-inputs/gapfix-go-boost-v1/` (SHA-256 verified) | 161 | 3,056,182 | All cell execution outputs, `logs/`, `evaluation/` (`6,030` files, `27.38 GB` -> `462.6 MB`) |
| **Total (8 Split Folders)** | **Retained on `/scratch` & staged in `live-inputs/`** | **`/project/k10018/gspa-v3/live-inputs/`** | **9,715** | **11,432,183,948** | **`88,987` files archived (`2,555,924,666,922` B -> `169,025,174,357` B)** |

## 5. What Was Deliberately Not Touched and Why

| Path under `/scratch/project/k10018/gspa-v3/` | Approx. Size | Status / Disposition | Reason Not Touched |
|---|---:|---|---|
| `out/ctx-fitness-v1`, `out/ctx-neighbourhoods-v1`, `out/ctx-phenotypes-v1`, `out/ctx-profiles-v1`, `out/ctx-regulons-v1`, `out/ctx-structures-v1` | ~1.3 TB (growing) | **Do not touch (active)** | Active 2026-11-06 context experiments currently running on Shaheen compute nodes. |
| `out/offgrowth-determinism-v1` | ~31 GB (growing) | **Do not touch (active)** | Active off-growth determinism experiment currently running on Shaheen. |
| `out/sparse-cuts-resim-v1` | `2.5 GB` | **Archive after `offgrowth-determinism-v1` completes** | Read by the running `offgrowth-determinism-v1` task; must remain on `/scratch` until `offgrowth-determinism-v1` finishes. |
| `out/acting-agent-v1` | `11 GB` | **Keep** | Contains ProstT5 tar archives used as inputs for the structure context experiment (`ctx-structures-v1`). |
| `eq-models-v1/` | `356 GB` | **Do not touch (report for Robert)** | Empty Quarter metabolic models under `/scratch/project/k10018/gspa-v3/eq-models-v1` — not part of the GSPA v3 benchmark outputs; listed here for Robert's review. |
| `shared/` | `30 GB` | **Keep** | Staged arm packages and shared runtime dependencies read by running Slurm jobs. |
| `benchmark-models-v1/` and `tierc-models-v1/` | `1.8 GB` + `140 MB` | **Keep for now** | Input metabolic model collections read by benchmark tasks. |
| `work/`, `jobs/`, `logs/`, `code/` | — | **Keep** | Active Nextflow/Slurm work directories, job scripts, logs, and staged code checkouts. |
| `out/stage1-conflict-ranking-v1`, `out/arm-logs`, `out/offgrowth2-pilot*`, `out/price-production-rc1-attempt1-lustre-blksize`, `out/project-inodes`, `out/stage-verify`, `out/wp4-diag` | ~2.5 GB total | **Do not touch** | Active experiment (`stage1-conflict-ranking-v1`) and small diagnostic/pilot directories outside the approved archive list. |

## 6. Follow-Up: Switching `.sbatch` Wrapper Input Paths to `/project/k10018/gspa-v3/live-inputs/`

Once the currently running context (`ctx-*-v1`, `stage1-conflict-ranking-v1`) and determinism (`offgrowth-determinism-v1`) experiments complete:

1. **Update `.sbatch` wrappers and submission scripts** in `benchmark/v3/shaheen/` (`operon-regression.sbatch`, `row5-masked-context.sbatch`, `gapfix-regression.sbatch`, and related context wrappers) so their Singularity `--bind` mounts and input flags read from `/project/k10018/gspa-v3/live-inputs/<name>/` instead of `/scratch/project/k10018/gspa-v3/out/<name>/`:
   - `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` -> `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json`
   - `/scratch/project/k10018/gspa-v3/out/price-context-v1/{inputs,price-cohort,cells}` -> `/project/k10018/gspa-v3/live-inputs/price-context-v1/{inputs,price-cohort,cells}`
   - `/scratch/project/k10018/gspa-v3/out/row5-masked-context-v1/{inputs,inputs-models,registry,claims-*,engine}` -> `/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1/{inputs,inputs-models,registry,claims-*,engine}`
   - `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/{plan,parts,models}` -> `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/{plan,parts,models}`
   - `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/{engine,model_logistic.json}` -> `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/{engine,model_logistic.json}`
   - `/scratch/project/k10018/gspa-v3/out/routes-closure-v1/cohort18/direct.json` -> `/project/k10018/gspa-v3/live-inputs/routes-closure-v1/cohort18/direct.json`
   - `/scratch/project/k10018/gspa-v3/out/operon-regression-v1/main/cohort/{observations,gaps}` -> `/project/k10018/gspa-v3/live-inputs/operon-regression-v1/main/cohort/{observations,gaps}`
   - `/scratch/project/k10018/gspa-v3/out/gapfix-go-boost-v1/` (receipts/identity hashes) -> `/project/k10018/gspa-v3/live-inputs/gapfix-go-boost-v1/`
2. **Delete the remaining `/scratch` copies of the 8 split folders** (`11.47 GB`, `9,715` files) once no running or queued jobs reference `/scratch/project/k10018/gspa-v3/out/<split-folder>/`.
3. **Archive `sparse-cuts-resim-v1`, `offgrowth-determinism-v1`, and `ctx-*-v1`** to `/project/k10018/gspa-v3/out-archive/` using the same `dtn` manifest + `tar -I 'zstd -T24 -3'` + 3-step verification workflow.

## 7. `/project` file count: SquashFS images and the deletion rounds

The user file-count quota on `/project` (1,000,000 files for user `hohndor`) was the second storage constraint. The inventory, the nine SquashFS images and the deletion rounds are documented below (from `~/tmp/gspa-v3-agy/project-inodes/{report.md,section.md}` on ws; build and verification jobs 15834511, 15834764, 15835352).

### `/project` file count

### `kuq` quota snapshot (2026-11-06)

```text
-------------------------------------------------------------------------------------------
Filesystem quota limits for user hohndor
Tier             Filesystem    used   quota   limit   grace   files   quota   limit   grace
-------------------------------------------------------------------------------------------
scratch            /scratch  10.08T      0k     11T       -  497417       0 1024000       -
  capacity         /scratch     10T*     0k     10T       -  497417       0       0       -
  bandwidth        /scratch  71.56G      0k      1T       -  497418       0       0       -
  iops             /scratch    6.8G      0k     50G       -  497418       0       0       -
project            /project  12.96T      0k      0k       -  814672       0 1000000       -
-------------------------------------------------------------------------------------------
```

Baseline at task start (2026-11-06 14:48 AST): `/project` had `814,591` files (`813,894` when `spec.md` was drafted) against the `1,000,000` file limit (`12.79T` used). Nine SquashFS images (`8.53 GiB` / `9,156,820,992` bytes total) have been built into `/project/k10018/sw/sqsh/*.sqsh`, verified in `debug` job `15834764` and real cell job `15835352`, and wired into all 27 containerized `.sbatch` wrappers in `benchmark/v3/shaheen/`.

### File-count reduction table (`/project/k10018`)

| folder | files now | what it is | action | files after |
|---|---:|---|---|---:|
| `/project/k10018/sw/envs/gapseq` | 106,192 | Conda env for gapseq (includes 82,667 FASTAs in `share/gapseq/dat/seq` + 1,163 `__pycache__`/`*.pyc`) | Packed into `/project/k10018/sw/sqsh/gapseq.sqsh` (`1.50 GiB`, sha256 `10a80a4d...`); empty directory kept as Singularity mountpoint after runs finish | 1 |
| `/project/k10018/sw/envs/gspa-v3` | 23,903 | Conda env: Python 3.12 + COBRApy, SciPy, scikit-learn, libSBML (includes 8,432 `__pycache__`/`*.pyc`) | Packed into `/project/k10018/sw/sqsh/gspa-v3.sqsh` (`208.7 MiB`, sha256 `5a59a654...`); bound via `:image-src=/`; empty directory kept as mountpoint after runs finish | 1 |
| `/project/k10018/sw/envs/gspa-tools` | 8,384 | Conda env: DIAMOND 2.1.16, HMMER 3.3.2, pyrodigal, MMseqs2, Python 3.12, rsync, zstd | Packed into `/project/k10018/sw/sqsh/gspa-tools.sqsh` (`262.1 MiB`, sha256 `fb48d835...`); bound via `:image-src=/` in 23 wrappers; empty directory kept as mountpoint | 1 |
| `/project/k10018/sw/envs/{nf-core,mapping,diamond-2.0.15,eggnog,onnx,diamond-2.1.11}` | 89,244 | Other conda envs (`nf-core` 27,832; `mapping` 23,591; `diamond-2.0.15` 14,711; `eggnog` 12,698; `onnx` 10,389; `diamond-2.1.11` 23) | Keep for Empty Quarter / mapping runs (optional `__pycache__` prune removes 18,102 `.pyc` files) | 71,142 |
| `/project/k10018/sw/db/gapseq_seq` | 82,667 | Unpacked gapseq reaction/EC protein FASTA tree (`Archaea/`, `Bacteria/`, `16S_db/`, `hmm/`, `tcdb.fasta`) | Packed into `/project/k10018/sw/sqsh/db-gapseq_seq.sqsh` (`720.9 MiB`, sha256 `c55b5a37...`); empty directory kept as mountpoint | 1 |
| `/project/k10018/sw/db/interproscan-5.61-93.0-ibex` | 4,700 | InterProScan 5.61-93.0 distribution + data tree staged from IBEX | Packed into `/project/k10018/sw/sqsh/db-interproscan-5.61-93.0-ibex.sqsh` (`3.10 GiB`, sha256 `db8c67b6...`); empty directory kept as mountpoint | 1 |
| `/project/k10018/sw/db/{checkv,colabfold,genomad,hh-suite,eq-c2,antifam,pfam-ibex,eggnog-2.1.12,virushostdb}` | 231 | Remaining 9 reference databases (`968.5 GiB` total, large flat DB files) | Keep as-is | 231 |
| `/project/k10018/sw/miniforge3` | 20,852 | Base Miniforge3 installation (`pkgs/` cache has 10,956 files; `__pycache__` has 3,229 files) | Prune `pkgs/*` conda cache and `__pycache__` (`-14,185` files) | 6,667 |
| `/project/k10018/sw/{images,jdk,gapsmith-eq-ibex,logs,src,bin}` | 4,752 | Apptainer sandbox `debian-trixie` (4,450 files) + `.sif` images, OpenJDK 17, gapsmith binary | Keep as-is | 4,752 |
| `/project/k10018/gspa-v3/wp4-fenced-reference-v1` | 87,858 | WP4 fenced reference FASTA trees (`archaea/` 46,490 + `bacteria/` 41,367 + 1 manifest) | Packed into `wp4-fenced-reference-v1-archaea.sqsh` (`59.1 MiB`, sha256 `3793c572...`) and `wp4-fenced-reference-v1-bacteria.sqsh` (`1.53 GiB`, sha256 `71b71c6c...`); keep top-level manifest + 2 mountpoint dirs | 3 |
| `/project/k10018/gspa-v3/archaea-reference-v1/reference` | 46,477 | Archaea gapsmith per-reaction FASTA reference tree + tables | Packed into `/project/k10018/sw/sqsh/archaea-reference-v1.sqsh` (`33.6 MiB`, sha256 `55bea974...`); empty `reference/` kept as mountpoint (plus 4 top-level metadata files in parent) | 5 |
| `/project/k10018/gspa-v3/gapsmith-reference-bacteria-v1/reference` | 41,356 | Bacteria gapsmith per-reaction FASTA reference tree (`seq/` 41,302 files) + 54 top-level TSV/CSV tables (`seed_reactions.tsv`, aliases, etc.) | Packed into `/project/k10018/sw/sqsh/gapsmith-reference-bacteria-v1.sqsh` (`1.15 GiB`, sha256 `a18972f0...`); bound via `:image-src=/` in 26 wrappers; keep 54 top-level TSVs for host scripts and delete `reference/seq/` (`-41,302` files) or empty whole dir (`-41,356` files) | 59 |
| `/project/k10018/gspa-v3/source-context-full-v1` | 11,737 | Frozen unimatrix job 10406 (`124.19 GiB`) | **Do not touch** | 11,737 |
| `/project/k10018/gspa-v3/{wp4-full-v1,role-genome-arm-v1,other}` | 22,572 | Live bundles (`wp4-full-v1` 10,964; `role-genome-arm-v1` 3,190; training-cohort, price-full-matrix-v2, etc.) | Keep as-is | 22,572 |
| `/project/k10018/code/gapsmith` | 42,257 | Rust `gapsmith` checkout; includes duplicate `data/seq/Bacteria` (`41,509` files) and `.git/` (`593` files) | Delete `data/` and `.git/`, keeping 155 Rust source files (`crates/`, `docs/`, `tools/`) | 155 |
| `/project/k10018/code/gspa-v3` | 38,275 | Live GSPA worktree synced from `ws`; includes `benchmark/v3/results/` (`25,108` files), `deepgo-plusplus/.venv` (`6,960`), non-v3 `benchmark/` (`1,820`), `.git/` (`1,016`), `resources/` (`983`), `work/` (`306`), `.nextflow/` (`81`) | Prune `.git/`, `deepgo-plusplus/.venv`, `work/`, `.nextflow/`, caches, and non-input `benchmark/v3/results/*`; update `ws` sync command to exclude them | 550 |
| `/project/k10018/code/gspa` | 3,429 | Superseded Oct 28 laptop checkout (unreferenced by any wrapper) | Delete after runs finish | 0 |
| `/project/k10018/code/gspa-v3-offgrowth-det-v1` | 1,785 | Clean code slice for running `offgrowth2` determinism jobs | Keep while `gspa-og2-*` jobs run (delete or archive later) | 1,785 |
| `/project/k10018/code/{empty-quarter,data-paper,ecology}` | 10,891 | Empty Quarter repositories (`empty-quarter` 8,431; `data-paper` 1,432; `ecology` 1,028) | **Do not touch** (other project) | 10,891 |
| `/project/k10018/empty-quarter` | 95,729 | Empty Quarter project data tree | **Do not touch** (other project) | 95,729 |
| `/project/k10018/work/eq-annot-20261030` | 19,768 | Empty Quarter annotation pipeline outputs & scripts (`103.38 GiB`) | Keep (Empty Quarter project) | 19,768 |
| Other `/project` files (`hohndor` outside the dirs above) | ~49,532 | Other project/shared files under `hohndor` quota | Unchanged | ~49,532 |
| **Total (`hohndor` on `/project`)** | **814,591** | **81.5% of 1,000,000 limit** | **9 `.sqsh` images built + code/cache prune (`-519,008` files)** | **~295,583 (29.6%)** |

### Round 1 executed (2026-11-06 17:23 +03, login4, by the main session with Robert's approval)

Deleted on `/project/k10018`: `code/gapsmith/data` and `code/gapsmith/.git` (duplicate FASTA tree, 42,356 files), `code/gspa` (superseded 28 Oct checkout, 4,060 files), `sw/miniforge3/pkgs/*` and `__pycache__` in the Miniforge base (13,993 + pyc), and inside the synced code slice `code/gspa-v3`: `.git`, `.nextflow`, `.pytest_cache`, `.ruff_cache`, `work`, `deepgo-plusplus/.venv`, `build`, `__pycache__` (about 9,600 files).
Checked before deleting: no running Slurm job script and no wrapper in `benchmark/v3/shaheen` references these paths; the gapsmith binary is a standalone file in `sw/bin`; running jobs that use `REPO_ROOT=/project/k10018/code/gspa-v3` (ctx-fitness, ctx-phenotypes-sim, offgrowth determinism) read only `benchmark/v3/**` sources and data tables, which were left untouched.
Result (`kuq`, 20 s after the last rm): `/project` 832,748 → 768,772 files (−63,976; fewer than the file count because conda package-cache files are hard links into the environments).
Not done in round 1: `__pycache__` in the other project's environments (`nf-core`, `mapping`, `eggnog`, `onnx`, `diamond-*`; optional step A4); the replacement rsync of `code/gspa-v3` (results folders, 25k files), postponed until the jobs reading the slice finish; round 2 (emptying the imaged directories) likewise.
Log: `~/tmp/gspa-v3-agy/project-inodes/round1.log` on ws.

### Canonical ws → Shaheen code sync (use this, not a bare `rsync -a`)

The code slice `/project/k10018/code/gspa-v3` is read by wrappers and harness scripts only under `benchmark/`, `gspa-nf/` and a few top-level files; result folders, `.git`, virtualenvs, build output and caches must not be uploaded. Sync with:

```bash
# Sync gspa-v3 from ws to shaheen:/project/k10018/code/gspa-v3/ (~550 files instead of 38,275)
rsync -a --delete-excluded --max-size=50M \
  --exclude '.git/' \
  --exclude '.gradle/' \
  --exclude '.nextflow*' \
  --exclude '.pytest_cache/' \
  --exclude '.ruff_cache/' \
  --exclude '.venv/' \
  --exclude '*/.venv/' \
  --exclude '__pycache__/' \
  --exclude '*.pyc' \
  --exclude '*/build/' \
  --exclude 'build/' \
  --exclude 'work/' \
  --exclude 'site/' \
  --exclude 'test-data/' \
  --exclude 'deepgo-plusplus/' \
  --exclude 'benchmark/neural/' \
  --exclude 'benchmark/whole_genome_cafa/' \
  --include 'benchmark/v3/results/operon-ec-prior-v1/***' \
  --include 'benchmark/v3/results/training-cohort/***' \
  --include 'benchmark/v3/results/context-modes-v1/inputs/final/***' \
  --include 'benchmark/v3/results/peer-selection-v1/***' \
  --include 'benchmark/v3/results/price-production-checkpoint-v1/collection/***' \
  --include 'benchmark/v3/results/price-contract-learned-v1/shaheen/***' \
  --include 'benchmark/v3/results/price-reference-full-launch-v1/***' \
  --exclude 'benchmark/v3/results/*/' \
  /mnt/data2/leechuck/gspa/ shaheen:/project/k10018/code/gspa-v3/
```

The first run with `--delete-excluded` removes the 25k result files already on `/project`; run it only when no Slurm job has `REPO_ROOT=/project/k10018/code/gspa-v3` (check `squeue -u hohndor -o %o` and grep the listed scripts), because Python sources would be replaced under running jobs.

## 8. Wrapper input paths switched to live-inputs (2026-11-06)

Across `benchmark/v3/shaheen/*.sbatch` and `benchmark/v3/shaheen/*.sh`, all 81 grep occurrences of `/scratch/project/k10018/gspa-v3/out/<name>` (for the 8 split folders `price-production-rc1`, `price-context-v1`, `row5-masked-context-v1`, `price-contract-learned-v1`, `routes-learned-v1`, `routes-closure-v1`, `operon-regression-v1`, `gapfix-go-boost-v1`) were audited against `/project/k10018/gspa-v3/live-inputs/<name>` on Shaheen.

In total, **48 direct `INPUT` occurrences** and **4 mixed `OUTPUT ROOT` + `INPUT` roots** (via a dedicated `LIVE_INPUTS=${LIVE_INPUTS:-/project/k10018/gspa-v3/live-inputs/<name>}` variable + read-only Singularity bind, leaving `OUT_ROOT` / `ROOT` on `/scratch`) were switched across **18 wrapper files** (`14` `.sbatch` files and `4` `.sh` submit scripts):

| file | line | old path | new path | verified on Shaheen (yes/no, how) | class |
|---|---:|---|---|---|---|
| `benchmark/v3/shaheen/gapfix-default-on-check.sbatch` | 22 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` | `/project/k10018/gspa-v3/live-inputs/price-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225 incl. `LIVE_INPUTS_MANIFEST.tsv`; subdirs `inputs`=162, `price-cohort`=4, `cells`=1057 match) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-default-on-check.sbatch` | 23 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` | yes (`test -e`; `find \| wc -l`: scratch=119, live=120 incl. `LIVE_INPUTS_MANIFEST.tsv`; subdirs `plan`=2, `models`=3, `parts`=68, `cells`=45 match) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression-routes.sbatch` | 23 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1` (`:ro` bind) | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` (`:ro` bind) | yes (`test -e`; `find \| wc -l`: scratch=119, live=120) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression-routes.sbatch` | 24 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` (`:ro` bind) | `/project/k10018/gspa-v3/live-inputs/price-context-v1` (`:ro` bind) | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression.sbatch` | 30 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` | `/project/k10018/gspa-v3/live-inputs/price-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression.sbatch` | 31 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` | yes (`test -e`; `find \| wc -l`: scratch=119, live=120) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression.sbatch` | 32 | `/scratch/project/k10018/gspa-v3/out/row5-masked-context-v1` | `/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=16134, live=16135 incl. `LIVE_INPUTS_MANIFEST.tsv`; `inputs`=657, `inputs-models`=202, `registry`=6, `claims-diamond-cohort`=20 match) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression.sbatch` | 33 | `/scratch/project/k10018/gspa-v3/out/routes-closure-v1/cohort18` | `/project/k10018/gspa-v3/live-inputs/routes-closure-v1/cohort18` | yes (`test -e`; `find \| wc -l`: scratch=14 [incl. 5 empty `work/` dirs], live=9 [all 8 files + dir]; `direct.json` verified) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression.sbatch` | 36 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file; parent `collection` `find \| wc -l`: 4 vs 4) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression.sbatch` | 43 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/engine/gspa-3.0.0.jar` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/engine/gspa-3.0.0.jar` | yes (`test -e` file; parent `engine` `find \| wc -l`: 2 vs 2) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression.sbatch` | 46 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/model_logistic.json` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/model_logistic.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/operon-default-on-check.sbatch` | 33 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` | `/project/k10018/gspa-v3/live-inputs/price-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225) | `INPUT` |
| `benchmark/v3/shaheen/operon-default-on-check.sbatch` | 34 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` | yes (`test -e`; `find \| wc -l`: scratch=119, live=120) | `INPUT` |
| `benchmark/v3/shaheen/operon-ec-prior.sbatch` | 21 | `/scratch/project/k10018/gspa-v3/out/row5-masked-context-v1` | `/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=16134, live=16135) | `INPUT` |
| `benchmark/v3/shaheen/operon-ec-prior.sbatch` | 29 | `/scratch/project/k10018/gspa-v3/out/price-context-v1/price-cohort` | `/project/k10018/gspa-v3/live-inputs/price-context-v1/price-cohort` | yes (`test -e`; `find \| wc -l`: scratch=4, live=4) | `INPUT` |
| `benchmark/v3/shaheen/operon-ec-prior-v2.sbatch` | 22 | `/scratch/project/k10018/gspa-v3/out/row5-masked-context-v1` | `/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=16134, live=16135) | `INPUT` |
| `benchmark/v3/shaheen/operon-ec-prior-v2.sbatch` | 31 | `/scratch/project/k10018/gspa-v3/out/price-context-v1/price-cohort` | `/project/k10018/gspa-v3/live-inputs/price-context-v1/price-cohort` | yes (`test -e`; `find \| wc -l`: scratch=4, live=4) | `INPUT` |
| `benchmark/v3/shaheen/operon-ec-prior-v3.sbatch` | 22 | `/scratch/project/k10018/gspa-v3/out/row5-masked-context-v1` | `/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=16134, live=16135) | `INPUT` |
| `benchmark/v3/shaheen/operon-ec-prior-v3.sbatch` | 31 | `/scratch/project/k10018/gspa-v3/out/price-context-v1/price-cohort` | `/project/k10018/gspa-v3/live-inputs/price-context-v1/price-cohort` | yes (`test -e`; `find \| wc -l`: scratch=4, live=4) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression-routes.sbatch` | 31 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1` (`:ro` bind) | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` (`:ro` bind) | yes (`test -e`; `find \| wc -l`: scratch=119, live=120) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression-routes.sbatch` | 32 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` (`:ro` bind) | `/project/k10018/gspa-v3/live-inputs/price-context-v1` (`:ro` bind) | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression.sbatch` | 33 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` | `/project/k10018/gspa-v3/live-inputs/price-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression.sbatch` | 34 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` | yes (`test -e`; `find \| wc -l`: scratch=119, live=120) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression.sbatch` | 35 | `/scratch/project/k10018/gspa-v3/out/row5-masked-context-v1` | `/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=16134, live=16135) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression.sbatch` | 36 | `/scratch/project/k10018/gspa-v3/out/routes-closure-v1/cohort18` | `/project/k10018/gspa-v3/live-inputs/routes-closure-v1/cohort18` | yes (`test -e`; `find \| wc -l`: scratch=14, live=9; `direct.json` verified) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression.sbatch` | 37 | `/scratch/project/k10018/gspa-v3/out/gapfix-go-boost-v1/main/cells` | `/project/k10018/gspa-v3/live-inputs/gapfix-go-boost-v1/main/cells` | yes (`test -e`; `find \| wc -l`: scratch=309, live=309; `*/receipt.json` verified) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression.sbatch` | 40 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression.sbatch` | 50 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/model_logistic.json` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/model_logistic.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/price-context-cells.sbatch` | 26 (36, 121, 144) | `OUT_ROOT=/scratch/.../price-context-v1` (reads `$OUT_ROOT/{price-cohort,inputs}`) | `OUT_ROOT` kept on `/scratch`; `LIVE_INPUTS=/project/k10018/gspa-v3/live-inputs/price-context-v1` for `$LIVE_INPUTS/{price-cohort,inputs}` + `:ro` bind | yes (`test -e`; `price-cohort` `find \| wc -l`: 4 vs 4; `inputs`: 162 vs 162) | `OUTPUT ROOT` + `INPUT` |
| `benchmark/v3/shaheen/price-context-cells.sbatch` | 27 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/price-context-cells.sbatch` | 30 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/engine/gspa-3.0.0.jar` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/engine/gspa-3.0.0.jar` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/price-context-cells.sbatch` | 32 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/model_logistic.json` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/model_logistic.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/price-contract-learned.sbatch` | 25 (27, 32, 33, 100, 102) | `OUT_ROOT=/scratch/.../price-contract-learned-v1` (reads `$OUT_ROOT/{plan,models,parts}`) | `OUT_ROOT` kept on `/scratch`; `LIVE_INPUTS=/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` for `$LIVE_INPUTS/{plan,models,parts}` + `:ro` bind | yes (`test -e`; `plan` `find \| wc -l`: 2 vs 2; `models`: 3 vs 3; `parts`: 68 vs 68) | `OUTPUT ROOT` + `INPUT` |
| `benchmark/v3/shaheen/price-contract-learned.sbatch` | 26 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` | `/project/k10018/gspa-v3/live-inputs/price-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225) | `INPUT` |
| `benchmark/v3/shaheen/price-contract-learned.sbatch` | 30 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/engine/gspa-3.0.0.jar` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/engine/gspa-3.0.0.jar` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/routes-learned-cohort3.sbatch` | 17 (22, 31) | `ROOT=/scratch/.../routes-learned-v1` (reads `$ROOT/engine/gspa-3.0.0.jar`, `$ROOT/model_logistic.json`) | `ROOT` kept on `/scratch` (for `JOB` and missing `INPUTS`); `LIVE_INPUTS=/project/k10018/gspa-v3/live-inputs/routes-learned-v1` for `JAR` and `MODEL` | yes (`test -e` files; `engine` `find \| wc -l`: 2 vs 2) | `OUTPUT ROOT` + `INPUT` |
| `benchmark/v3/shaheen/row11-ec-go-agent.sbatch` | 32 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1` | yes (`test -e`; `find \| wc -l`: scratch=119, live=120) | `INPUT` |
| `benchmark/v3/shaheen/row11-ec-go-agent.sbatch` | 33 | `/scratch/project/k10018/gspa-v3/out/price-context-v1` | `/project/k10018/gspa-v3/live-inputs/price-context-v1` | yes (`test -e`; `find \| wc -l`: scratch=1224, live=1225) | `INPUT` |
| `benchmark/v3/shaheen/row5-masked-context.sbatch` | 28 (43, 49, 240, 281, 315, 318, 319) | `OUT_ROOT=/scratch/.../row5-masked-context-v1` (reads `$OUT_ROOT/{claims-diamond-cohort,engine,registry,inputs}`) | `OUT_ROOT` kept on `/scratch`; `LIVE_INPUTS=/project/k10018/gspa-v3/live-inputs/row5-masked-context-v1` for input reads + `:ro` bind | yes (`test -e`; `claims-diamond-cohort` `find \| wc -l`: 20 vs 20; `registry`: 6 vs 6; `inputs`: 657 vs 657; `engine/gspa-3.1.0-dev.jar` file) | `OUTPUT ROOT` + `INPUT` |
| `benchmark/v3/shaheen/row5-masked-context.sbatch` | 29 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/row5-masked-context.sbatch` | 41 | `/scratch/project/k10018/gspa-v3/out/price-context-v1/price-cohort` | `/project/k10018/gspa-v3/live-inputs/price-context-v1/price-cohort` | yes (`test -e`; `find \| wc -l`: scratch=4, live=4) | `INPUT` |
| `benchmark/v3/shaheen/row5-masked-context.sbatch` | 47 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/engine/gspa-3.0.0.jar` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/engine/gspa-3.0.0.jar` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/row5-masked-context.sbatch` | 51 | `/scratch/project/k10018/gspa-v3/out/routes-learned-v1/model_logistic.json` | `/project/k10018/gspa-v3/live-inputs/routes-learned-v1/model_logistic.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-go-boost-submit.sh` | 25 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-go-boost-submit.sh` | 48 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/plan/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/plan/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression-submit.sh` | 18 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-regression-submit.sh` | 19 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/plan/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/plan/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/gapfix-speed-submit.sh` | 22 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression-submit.sh` | 37 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression-submit.sh` | 38 | `/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-production-rc1/collection/plan.json` | yes (`test -e` file) | `INPUT` |
| `benchmark/v3/shaheen/operon-regression-submit.sh` | 77 | `/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/plan/plan.json` | `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/plan/plan.json` | yes (`test -e` file) | `INPUT` |

### Occurrences Deliberately Left on `/scratch` and Why

1. **`INPUT` occurrences whose required files/directories are missing from `/project/k10018/gspa-v3/live-inputs/` (9 occurrences):**
   - `biology-extract.sbatch:31`, `offgrowth-candidates.sbatch:30`, `offgrowth-genome.sbatch:38` (`COLLECTION` / `RC1_COLLECTION=/scratch/project/k10018/gspa-v3/out/price-production-rc1/collection`): these wrappers stream `<assembly>.integrated.tsv` predictions from `collection/cells/*/attempts/*/production/stage{0,1}/` (or `collection/attempts/`), which were archived (`1.142 TB`) to `/project/k10018/gspa-v3/out-archive/price-production-rc1/price-production-rc1__collection.tar.zst` and are not in `live-inputs/price-production-rc1/collection/` (only the 3 JSON metadata files `plan.json`, `registration.json`, `collection-verification.json` were staged).
   - `gapfix-default-on-check.sbatch:19` (`SRC=/scratch/project/k10018/gspa-v3/out/gapfix-go-boost-v1/main/cells/$CELL`): reads `$SRC/on/manifest.tsv` (line 31), which was archived to `out-archive/gapfix-go-boost-v1.tar.zst` (`live-inputs/gapfix-go-boost-v1/main/cells/$CELL` contains only `receipt.json`).
   - `operon-default-on-check.sbatch:29` (`OPREG_ROOT=/scratch/project/k10018/gspa-v3/out/operon-regression-v1`): reads `SRC=$OPREG_ROOT/main/cells/$CELL` (`$SRC/on/manifest.tsv` and `$SRC/receipt.json`), and `/project/k10018/gspa-v3/live-inputs/operon-regression-v1/main/cells` does not exist in `live-inputs` (`test -e` = no).
   - `operon-ec-prior.sbatch:30`, `operon-ec-prior-v2.sbatch:32`, `operon-ec-prior-v3.sbatch:32`, `row5-masked-context.sbatch:42` (`PRICE_DIAMOND_DIR=/scratch/project/k10018/gspa-v3/out/price-contract-learned-v1/claims`): `/project/k10018/gspa-v3/live-inputs/price-contract-learned-v1/claims` does not exist (`test -e` = no; `price-contract-learned-v1` stores baseline claims under `parts/swissprot_diamond_baseline`).
2. **`OUTPUT ROOT` occurrences (22 occurrences, including the 4 mixed roots where `OUT_ROOT` / `ROOT` remains on `/scratch` for outputs):**
   - `#SBATCH --output=/scratch/project/k10018/gspa-v3/out/<name>/slurm/...`: `operon-regression-routes.sbatch:9`, `operon-regression.sbatch:9`, `price-context-cells.sbatch:9`, `price-contract-learned.sbatch:9`, `price-rc-cells.sbatch:9`, `price-rc-register.sbatch:9`, `routes-cohort18.sbatch:9`, `routes-learned-cohort3.sbatch:9`, `row5-masked-context.sbatch:9`.
   - Campaign `OUT_ROOT` / `OUT` / `JOB` / `ROOT` variables where the wrapper writes its own cells, work, logs, or evaluation outputs: `operon-regression-routes.sbatch:13`, `operon-regression.sbatch:32`, `price-context-cells.sbatch:26`, `price-contract-learned.sbatch:25`, `price-rc-cells.sbatch:26`, `price-rc-evaluate.sbatch:46`, `price-rc-register.sbatch:22`, `routes-cohort18.sbatch:15` (also missing `$JOB/observations.json` in `live-inputs`), `routes-learned-cohort3.sbatch:17` (also missing `$ROOT/inputs` in `live-inputs`), `row5-masked-context.sbatch:28`, `gapfix-go-boost-submit.sh:21`, `operon-regression-submit.sh:26`, `price-rc-submit.sh:18`, `row5-masked-context-submit.sh:18`.
3. **`OTHER` comment occurrences (2 occurrences):**
   - `offgrowth-candidates.sbatch:15` (`# from /scratch/project/k10018/gspa-v3/out/price-production-rc1/collection`) and `price-rc-evaluate.sbatch:31` (`#   OUT_ROOT       - Root of collection output (default: /scratch/project/k10018/gspa-v3/out/price-production-rc1)`).


### 8.1 Before the `/scratch` copies of the eight split folders are deleted

Three things still point at `/scratch/project/k10018/gspa-v3/out/<name>` and must be handled first (found by the path-switch run, 2026-11-06):

- Staged JSON manifests carry absolute `/scratch/.../out/<name>/...` strings inside them (`live-inputs/price-contract-learned-v1/plan/plan.json`, `live-inputs/row5-masked-context-v1/registry/{loci.json,claim_sets.json}`, `live-inputs/routes-closure-v1/cohort18/{direct.json,manifest-direct.tsv}`, the `receipt.json` files under `live-inputs/gapfix-go-boost-v1/main/cells/*/`). Either rewrite those prefixes when staging, or bind `live-inputs/<name>` over `/scratch/project/k10018/gspa-v3/out/<name>` read-only inside the container for wrappers that consume them.
- `benchmark/v3/operon_regression/routes_check.py` defaults to `/scratch/.../out/price-contract-learned-v1/cells/<cell>/gaps/manifest.tsv`, which is archived (`out-archive/price-contract-learned-v1`), not staged.
- Nine wrapper inputs were left on `/scratch` because their data were archived rather than staged (section 8 lists them: the production collection cells read by `biology-extract`, `offgrowth-candidates`, `offgrowth-genome`; the `main/cells` trees read by the two default-on checks; and a `claims` directory that exists nowhere). Re-running those wrappers means extracting the archive to `/scratch` first.

The unit test `benchmark/v3/tests/test_operon_regression.py` was updated to the new `live-inputs` path (9 tests pass; `test_gapfix_regression*` 10 pass).
