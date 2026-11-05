# Default-on check of the gap-prior repair

Jar `gspa-3.1.0-dev.jar`, SHA-256 `65f8bb20eba0b4094fc2e7ab2c46313fd29281be964ce805fb601babd31f4654`, built from
commit 7b070f26 (branch `agent/gapfix-default-on`). Shaheen jobs 15827586 (contract-5) and 15827587 (context-85),
script `benchmark/v3/shaheen/gapfix-default-on-check.sbatch`, outputs under
`/scratch/project/k10018/gspa-v3/out/gapfix-default-on-v1/`. Each cell reruns the GO-boost run's on-arm command with
the new jar. The `default` variant has no gap-prior flag; the `no` variant adds `--no-gap-prior-ec-namespace-fix`.
The expected hashes come from `benchmark/v3/results/gapfix-go-boost-v1/cells/<cell>/receipt.json`: the on arm, and
the off arm, which is `release_identical`. All four integrated tables match (`check.tsv`).
