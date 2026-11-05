## Contrasts on test genomes (primary: Fitness Browser reannotations fb_test)

| Contrast | Arms | fb_test improved | fb_test harmed | fb_test net | p (improve) | p (harm) | Swiss-Prot imp/harm | Price-148 imp/harm | Bootstrap net 95 % | Verdict |
|---|---|---:|---:|---:|---:|---:|---|---|---|---|
| T1 | `a → x_bp5k_1.5_minf` | 30 | 8 | 22 | 0.00024 | 1 | 1/1 | 5/1 | [4, 41] | inconsistent |
| T0 | `a → x_bp5k_1.5_minf` | 30 | 8 | 22 | 0.00024 | 1 | 1/1 | 5/1 | [4, 41] | inconsistent |
| T2 | `x_bp5k_1.5_minf → x_bp5k_1.5_minf` | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | not applicable |
| S | `ashuf → xshuf_bp5k_1.5_minf` | 1 | 11 | -10 | 1 | 0.0032 | 0/0 | 0/0 | [-18, -3] | harm |
| R | `a → xrand_bp5k_1.5_minf` | 0 | 11 | -11 | 1 | 0.00049 | 0/0 | 0/1 | [-19, -5] | harm |
| N | `a → noopx` | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |
| I | `a → ashuf` | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |

## Cost on test genomes (summed over cells)

| Contrast | Cells | Identical outputs | Changed scores | New calls | Lost calls | New EC calls | Unconfirmed new calls on labelled proteins | Negatives gaining a call | Boosted keys |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T1 | 105 | 0 | 8385 | 583 | 0 | 583 | 2 | 0 | 6000 |
| T0 | 105 | 0 | 8385 | 583 | 0 | 583 | 2 | 0 | 6000 |
| T2 | 105 | 105 | 8385 | 583 | 0 | 583 | 2 | 0 | 6000 |
| S | 105 | 7 | 9953 | 314 | 0 | 314 | 5 | 0 | 5563 |
| R | 105 | 9 | 6633 | 276 | 0 | 276 | 1 | 0 | 5364 |
| N | 105 | 105 | 0 | 0 | 0 | 0 | 0 | 0 | 12823 |
| I | 105 | 105 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## Harm forms on fb_test loci

| Contrast | fb_test harmed | Lost call | Lost protein top-1 | Lost gene-for-EC | Harmed & boosted in y |
|---|---:|---:|---:|---:|---:|
| T1 | 8 | 0 | 1 | 7 | 0 |
| T0 | 8 | 0 | 1 | 7 | 0 |
| T2 | 0 | 0 | 0 | 0 | 0 |
| S | 11 | 0 | 1 | 10 | 0 |
| R | 11 | 0 | 0 | 11 | 0 |
| N | 0 | 0 | 0 | 0 | 0 |
| I | 0 | 0 | 0 | 0 | 0 |

## T1 claim-set slices on fb_test

| Claim set | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |
|---|---:|---:|---:|---:|---:|---:|
| clean | 324 | 3 | 1 | 2 | 0.31 | 18 |
| diamond | 324 | 5 | 1 | 4 | 0.11 | 6 |
| dpz | 324 | 5 | 3 | 2 | 0.36 | 23 |
| enzbert | 324 | 1 | 2 | -1 | 0.88 | 12 |
| graphec | 324 | 5 | 0 | 5 | 0.031 | 5 |
| mapred | 324 | 7 | 1 | 6 | 0.035 | 21 |
| topec | 324 | 4 | 0 | 4 | 0.062 | 13 |

Consistency failures: primary claim_set=enzbert
Genomes with discordant fb_test loci: 10; improved > harmed in 7, harmed > improved in 2

## Controls and decision

| Chosen margin | Chosen arm | T1 verdict | T2 verdict | T2 better than inf | Controls pass | Decision |
|---|---|---|---|---|---|---|
| inf | `x_bp5k_1.5_minf` | inconsistent | not applicable | False | True | not kept |
