# Default-on identity check of the Stage 1 multi-predictor EC conflict ranking fix

Date: 2026-11-06.
Engine commit: `f0f34968` (`f0f349683b56db93e80004eaf976a5589f5587c5`, branch `agent/stage1-default-on`).
Shadow JAR: `gspa-3.1.0-dev.jar`, SHA-256 `9abb732e72c27ddae426ce11fd9a7c924f544382feaa0a82756ccf969810ab2a` (`jar.sha256`).
Regression JAR (`stage1-conflict-ranking-v1`): `88646be9814c1538d7e3977a67d9b39db923fc98983065bd8d68c557c0009115`.
Wrapper: `benchmark/v3/shaheen/stage1-default-on-check.sbatch`.
Shaheen output folder: `/scratch/project/k10018/gspa-v3/out/stage1-default-on-v1/` (`lfs setstripe -p bandwidth`).
Shaheen jobs: `15839398` (`gspa-s1don-ec6-12`), `15839399` (`gspa-s1don-ec6-0`), `15839400` (`gspa-s1don-ec6-9`), `15839401` (`gspa-s1don-ctx-22`).

Each cell reruns the `stage1-conflict-ranking-v1` `on`-arm command with the default-on jar:
- `default`: no stage1 conflict flags (uses the new engine defaults `stage1ConflictRankingFix = true`, `stage1ConflictStructureWeight = 0.60`, `stage1ConflictSecondOpinionBonus = 0.05`).
- `no`: adds `--no-stage1-conflict-ranking-fix`.

## SHA-256 identity comparison table

| Cell | Genome | Predictor | Split | Job ID | Variant | Output `.integrated.tsv` SHA-256 | Expected arm (`stage1-conflict-ranking-v1`) | Expected `.integrated.tsv` SHA-256 | Table match | Sidecars match (5/5) | Stage ledger match | Wall | Max RSS (GB) |
|---|---|---|---|---:|---|---|---|---|---|---|---|---:|---:|
| `ec6-12` | `GCF_000327065.1` | `ec6` | `selection` | `15839398` | `default` | `2b848d383bfb1c6b90705ba3ec46e14e8d1514cb18b1f2e57b69a25e1adbc4be` | `on` | `2b848d383bfb1c6b90705ba3ec46e14e8d1514cb18b1f2e57b69a25e1adbc4be` | `yes` | `yes` | `yes` | `1:03.87` | `10.8` |
| `ec6-12` | `GCF_000327065.1` | `ec6` | `selection` | `15839398` | `no` (`--no-stage1-conflict-ranking-fix`) | `96345c2ef5aa2ba9906c496e5bf5323609432f65d846339d9ba7bac0e7bd0d63` | `off` | `96345c2ef5aa2ba9906c496e5bf5323609432f65d846339d9ba7bac0e7bd0d63` | `yes` | `yes` | `yes` | `0:47.98` | `8.7` |
| `ec6-0` | `GCA_000006965.1` | `ec6` | `held_out` | `15839399` | `default` | `5495f69f891f545e760a13c19562d726be5842d7ad396213d8979c46962abab0` | `on` | `5495f69f891f545e760a13c19562d726be5842d7ad396213d8979c46962abab0` | `yes` | `yes` | `yes` | `1:32.93` | `9.7` |
| `ec6-0` | `GCA_000006965.1` | `ec6` | `held_out` | `15839399` | `no` (`--no-stage1-conflict-ranking-fix`) | `7afbf8a43f2bc6c8dbd4edfeb2acaf6a253b57ea6569f5dfc64d6f21c3dd2945` | `off` | `7afbf8a43f2bc6c8dbd4edfeb2acaf6a253b57ea6569f5dfc64d6f21c3dd2945` | `yes` | `yes` | `yes` | `1:12.44` | `9.1` |
| `ec6-9` | `GCF_000203935.1` | `ec6` | `held_out` | `15839400` | `default` | `8c3593623411b3f9361f22b91f71528be9daddc0b808097952e948db8f85320f` | `on` | `8c3593623411b3f9361f22b91f71528be9daddc0b808097952e948db8f85320f` | `yes` | `yes` | `yes` | `0:55.66` | `8.2` |
| `ec6-9` | `GCF_000203935.1` | `ec6` | `held_out` | `15839400` | `no` (`--no-stage1-conflict-ranking-fix`) | `6a399bb9203d2c373e7edbda1ace8ba1ecd9a8d7a4c088cb5c9c4a709f21d949` | `off` | `6a399bb9203d2c373e7edbda1ace8ba1ecd9a8d7a4c088cb5c9c4a709f21d949` | `yes` | `yes` | `yes` | `0:42.60` | `10.0` |
| `22` | `GCF_000015245.1` | `mapred` | `held_out` | `15839401` | `default` | `359c034194ff1e3ab1519380b6cb936b3030c374f734925c3f130d4d15a17b67` | `on` | `359c034194ff1e3ab1519380b6cb936b3030c374f734925c3f130d4d15a17b67` | `yes` | `yes` | `yes` | `0:42.02` | `7.1` |
| `22` | `GCF_000015245.1` | `mapred` | `held_out` | `15839401` | `no` (`--no-stage1-conflict-ranking-fix`) | `359c034194ff1e3ab1519380b6cb936b3030c374f734925c3f130d4d15a17b67` | `off` | `359c034194ff1e3ab1519380b6cb936b3030c374f734925c3f130d4d15a17b67` | `yes` | `yes` | `yes` | `0:31.76` | `8.3` |

Per-cell receipts with sidecar SHA-256 hashes (`.gap-context.json`, `.gaps.jsonl`, `.operon-ec-prior.json`, `.quality.json`, `.suggestions.tsv`) are in `cells/<cell>/receipt.json`.
