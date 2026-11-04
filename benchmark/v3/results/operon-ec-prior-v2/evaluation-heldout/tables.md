## Contrasts (held-out primary: Fitness Browser reannotations not in Price-148)

| Contrast | Arms | alpha | Primary improved | Harmed | Net | p (improve) | p (harm) | Secondary imp/harm | Price-148 (seen) imp/harm | Bootstrap net 95 % | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---|---|---|---|
| P-x exclusive vs current GSPA | `a → x_bp5k_1.5_minf` | 0.025 | 60 | 10 | 50 | 4e-10 | 1 | 1/1 | 10/5 | [28, 71] | inconsistent |
| P-r relative vs current GSPA | `a → r_bp5k_1.5_minf` | 0.025 | 36 | 10 | 26 | 7.8e-05 | 1 | 1/1 | 9/5 | [10, 40] | inconsistent |
| V-x exclusive vs round-1 branch | `b_bp5k_1.5 → x_bp5k_1.5_minf` | 0.05 | 63 | 182 | -119 | 1 | 7e-15 | 9/3 | 17/46 | [-178, -63] | harm |
| V-r relative vs round-1 branch | `b_bp5k_1.5 → r_bp5k_1.5_minf` | 0.05 | 63 | 210 | -147 | 1 | 6e-20 | 9/3 | 17/48 | [-213, -85] | harm |
| REF round-1 branch | `a → b_bp5k_1.5` | 0.05 | 242 | 72 | 170 | 6e-23 | 1 | 4/10 | 56/21 | [101, 241] | inconsistent |
| S-x | `ashuf → xshuf_bp5k_1.5_minf` | 0.05 | 2 | 15 | -13 | 1 | 0.0012 | 0/0 | 0/0 | [-22, -5] | harm |
| R-x | `a → xrand_bp5k_1.5_minf` | 0.05 | 1 | 18 | -17 | 1 | 3.8e-05 | 0/0 | 0/1 | [-26, -9] | harm |
| S-r | `ashuf → rshuf_bp5k_1.5_minf` | 0.05 | 2 | 15 | -13 | 1 | 0.0012 | 0/0 | 0/0 | [-22, -5] | harm |
| R-r | `a → rrand_bp5k_1.5_minf` | 0.05 | 1 | 18 | -17 | 1 | 3.8e-05 | 0/0 | 0/1 | [-26, -9] | harm |
| S-v1 | `ashuf → bshuf_bp5k_1.5` | 0.05 | 10 | 72 | -62 | 1 | 5.1e-13 | 0/4 | 6/25 | [-82, -43] | harm |
| R-v1 | `a → brand_bp5k_1.5` | 0.05 | 4 | 72 | -68 | 1 | 1.8e-17 | 0/1 | 2/16 | [-95, -41] | harm |
| N-x | `a → noopx` | 0.05 | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |
| N-r | `a → noopr` | 0.05 | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |
| N-v1 | `a → noop` | 0.05 | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |
| I | `a → ashuf` | 0.05 | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |
| sensitivity x_op_1.0_m1 | `a → x_op_1.0_m1` | 0.05 | 117 | 21 | 96 | 1.2e-17 | 1 | 2/0 | 8/9 | [52, 142] | systematic improvement |
| sensitivity x_op_1.0_minf | `a → x_op_1.0_minf` | 0.05 | 51 | 11 | 40 | 1.4e-07 | 1 | 1/0 | 4/6 | [19, 61] | inconsistent |
| sensitivity x_op_1.5_m1 | `a → x_op_1.5_m1` | 0.05 | 127 | 25 | 102 | 6.1e-18 | 1 | 2/1 | 11/9 | [55, 151] | systematic improvement |
| sensitivity x_op_1.5_minf | `a → x_op_1.5_minf` | 0.05 | 53 | 13 | 40 | 3.6e-07 | 1 | 1/1 | 7/6 | [19, 61] | inconsistent |
| sensitivity x_bp5k_1.0_m1 | `a → x_bp5k_1.0_m1` | 0.05 | 133 | 23 | 110 | 2.6e-20 | 1 | 2/1 | 11/10 | [64, 156] | systematic improvement |
| sensitivity x_bp5k_1.0_minf | `a → x_bp5k_1.0_minf` | 0.05 | 57 | 9 | 48 | 5.9e-10 | 1 | 1/0 | 7/4 | [25, 69] | inconsistent |
| sensitivity x_bp5k_1.5_m1 | `a → x_bp5k_1.5_m1` | 0.05 | 147 | 26 | 121 | 5.4e-22 | 1 | 2/2 | 14/11 | [72, 170] | systematic improvement |
| sensitivity r_op_1.0_m1 | `a → r_op_1.0_m1` | 0.05 | 79 | 21 | 58 | 2.2e-09 | 1 | 2/0 | 6/9 | [24, 95] | systematic improvement |
| sensitivity r_op_1.0_minf | `a → r_op_1.0_minf` | 0.05 | 32 | 11 | 21 | 0.00096 | 1 | 1/0 | 4/6 | [7, 34] | inconsistent |
| sensitivity r_op_1.5_m1 | `a → r_op_1.5_m1` | 0.05 | 85 | 26 | 59 | 8.5e-09 | 1 | 2/1 | 8/9 | [24, 98] | systematic improvement |
| sensitivity r_op_1.5_minf | `a → r_op_1.5_minf` | 0.05 | 32 | 13 | 19 | 0.0033 | 1 | 1/1 | 6/6 | [4, 33] | inconsistent |
| sensitivity r_bp5k_1.0_m1 | `a → r_bp5k_1.0_m1` | 0.05 | 83 | 23 | 60 | 1.9e-09 | 1 | 2/1 | 9/10 | [28, 94] | systematic improvement |
| sensitivity r_bp5k_1.0_minf | `a → r_bp5k_1.0_minf` | 0.05 | 34 | 9 | 25 | 8.5e-05 | 1 | 1/0 | 7/4 | [10, 38] | inconsistent |
| sensitivity r_bp5k_1.5_m1 | `a → r_bp5k_1.5_m1` | 0.05 | 91 | 27 | 64 | 1.3e-09 | 1 | 2/2 | 11/11 | [32, 98] | systematic improvement |

## Cost on held-out genomes (summed over cells)

| Contrast | Cells | Identical outputs | Changed scores | New calls | Lost calls | New EC calls | Unconfirmed new calls on labelled proteins | Negatives gaining a call | Boosted keys |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| P-x exclusive vs current GSPA | 160 | 4 | 11858 | 961 | 0 | 961 | 11 | 0 | 9417 |
| P-r relative vs current GSPA | 160 | 5 | 6759 | 475 | 0 | 475 | 7 | 0 | 5748 |
| V-x exclusive vs round-1 branch | 160 | 4 | 11858 | 961 | 0 | 961 | 11 | 0 | 9417 |
| V-r relative vs round-1 branch | 160 | 4 | 6759 | 475 | 0 | 475 | 7 | 0 | 5748 |
| REF round-1 branch | 160 | 4 | 173629 | 12616 | 0 | 12616 | 256 | 0 | 161078 |
| S-x | 160 | 14 | 12901 | 446 | 0 | 446 | 9 | 0 | 8434 |
| R-x | 160 | 16 | 9392 | 409 | 0 | 409 | 4 | 0 | 8084 |
| S-r | 160 | 18 | 10590 | 389 | 0 | 389 | 7 | 0 | 8211 |
| R-r | 160 | 17 | 9088 | 357 | 0 | 357 | 3 | 0 | 7851 |
| S-v1 | 160 | 11 | 117971 | 4424 | 0 | 4424 | 37 | 0 | 112308 |
| R-v1 | 160 | 13 | 98600 | 3793 | 0 | 3793 | 33 | 0 | 92940 |
| N-x | 160 | 160 | 0 | 0 | 0 | 0 | 0 | 0 | 20205 |
| N-r | 160 | 160 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| N-v1 | 160 | 160 | 0 | 0 | 0 | 0 | 0 | 0 | 115758 |
| I | 160 | 160 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| sensitivity x_op_1.0_m1 | 160 | 4 | 24567 | 1639 | 0 | 1639 | 21 | 0 | 20205 |
| sensitivity x_op_1.0_minf | 160 | 4 | 9591 | 663 | 0 | 663 | 8 | 0 | 8641 |
| sensitivity x_op_1.5_m1 | 160 | 4 | 24624 | 2273 | 0 | 2273 | 37 | 0 | 20205 |
| sensitivity x_op_1.5_minf | 160 | 4 | 11070 | 873 | 0 | 873 | 11 | 0 | 8641 |
| sensitivity x_bp5k_1.0_m1 | 160 | 4 | 26910 | 1868 | 0 | 1868 | 25 | 0 | 22533 |
| sensitivity x_bp5k_1.0_minf | 160 | 4 | 10385 | 703 | 0 | 703 | 7 | 0 | 9417 |
| sensitivity x_bp5k_1.5_m1 | 160 | 4 | 26927 | 2617 | 0 | 2617 | 43 | 0 | 22533 |
| sensitivity r_op_1.0_m1 | 160 | 5 | 10604 | 779 | 0 | 779 | 14 | 0 | 9027 |
| sensitivity r_op_1.0_minf | 160 | 5 | 5824 | 323 | 0 | 323 | 7 | 0 | 4614 |
| sensitivity r_op_1.5_m1 | 160 | 5 | 10250 | 1164 | 0 | 1164 | 24 | 0 | 9027 |
| sensitivity r_op_1.5_minf | 160 | 5 | 5604 | 418 | 0 | 418 | 10 | 0 | 4614 |
| sensitivity r_bp5k_1.0_m1 | 160 | 4 | 12206 | 917 | 0 | 917 | 16 | 0 | 10633 |
| sensitivity r_bp5k_1.0_minf | 160 | 5 | 7018 | 349 | 0 | 349 | 4 | 0 | 5748 |
| sensitivity r_bp5k_1.5_m1 | 160 | 4 | 11829 | 1370 | 0 | 1370 | 25 | 0 | 10633 |

## Harm forms on held-out primary loci

| Contrast | Primary harmed | Lost call | Lost protein top-1 | Lost gene-for-EC | Harmed & boosted in y |
|---|---:|---:|---:|---:|---:|
| P-x exclusive vs current GSPA | 10 | 0 | 1 | 9 | 0 |
| P-r relative vs current GSPA | 10 | 0 | 1 | 9 | 0 |
| V-x exclusive vs round-1 branch | 182 | 117 | 25 | 56 | 0 |
| V-r relative vs round-1 branch | 210 | 145 | 25 | 56 | 4 |
| REF round-1 branch | 72 | 0 | 22 | 51 | 0 |
| S-x | 15 | 0 | 2 | 13 | 0 |
| R-x | 18 | 0 | 0 | 18 | 0 |
| S-r | 15 | 0 | 2 | 13 | 0 |
| R-r | 18 | 0 | 0 | 18 | 0 |
| S-v1 | 72 | 0 | 11 | 65 | 0 |
| R-v1 | 72 | 0 | 13 | 61 | 0 |
| N-x | 0 | 0 | 0 | 0 | 0 |
| N-r | 0 | 0 | 0 | 0 | 0 |
| N-v1 | 0 | 0 | 0 | 0 | 0 |
| I | 0 | 0 | 0 | 0 | 0 |
| sensitivity x_op_1.0_m1 | 21 | 0 | 0 | 21 | 0 |
| sensitivity x_op_1.0_minf | 11 | 0 | 0 | 11 | 0 |
| sensitivity x_op_1.5_m1 | 25 | 0 | 1 | 24 | 0 |
| sensitivity x_op_1.5_minf | 13 | 0 | 1 | 12 | 0 |
| sensitivity x_bp5k_1.0_m1 | 23 | 0 | 1 | 22 | 0 |
| sensitivity x_bp5k_1.0_minf | 9 | 0 | 0 | 9 | 0 |
| sensitivity x_bp5k_1.5_m1 | 26 | 0 | 3 | 23 | 0 |
| sensitivity r_op_1.0_m1 | 21 | 0 | 0 | 21 | 0 |
| sensitivity r_op_1.0_minf | 11 | 0 | 0 | 11 | 0 |
| sensitivity r_op_1.5_m1 | 26 | 0 | 2 | 24 | 0 |
| sensitivity r_op_1.5_minf | 13 | 0 | 1 | 12 | 0 |
| sensitivity r_bp5k_1.0_m1 | 23 | 0 | 1 | 22 | 0 |
| sensitivity r_bp5k_1.0_minf | 9 | 0 | 0 | 9 | 0 |
| sensitivity r_bp5k_1.5_m1 | 27 | 0 | 4 | 23 | 0 |

## V-* cost difference against round-1 branch (cost(y) - cost(b_bp5k_1.5))

| Contrast | Changed scores Δ | New calls Δ | Lost calls Δ | New EC calls Δ | Unconfirmed new calls Δ | Negatives gaining a call Δ | Boosted keys Δ |
|---|---:|---:|---:|---:|---:|---:|---:|
| V-x exclusive vs round-1 branch | -161771 | -11655 | 0 | -11655 | -245 | 0 | -151661 |
| V-r relative vs round-1 branch | -166870 | -12141 | 0 | -12141 | -249 | 0 | -155330 |

## P-x exclusive vs current GSPA: slices (held-out primary + secondary; claim sets on primary)

| Slice | Value | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |
|---|---|---:|---:|---:|---:|---:|---:|
| claim set (primary) | clean | 643 | 7 | 1 | 6 | 0.035 | 40 |
| claim set (primary) | diamond | 643 | 7 | 1 | 6 | 0.035 | 8 |
| claim set (primary) | dpz | 643 | 12 | 5 | 7 | 0.072 | 62 |
| claim set (primary) | enzbert | 643 | 1 | 2 | -1 | 0.88 | 25 |
| claim set (primary) | graphec | 643 | 13 | 0 | 13 | 0.00012 | 19 |
| claim set (primary) | mapred | 643 | 15 | 1 | 14 | 0.00026 | 50 |
| claim set (primary) | topec | 643 | 5 | 0 | 5 | 0.031 | 37 |
| label_set | cohort_swissprot | 103 | 0 | 0 | 0 | 1 | 0 |
| label_set | fb_new | 4501 | 60 | 10 | 50 | 4e-10 | 241 |
| label_set | price_swissprot | 245 | 1 | 1 | 0 | 0.75 | 4 |
| organism_group | cohort:archaea | 49 | 0 | 0 | 0 | 1 | 0 |
| organism_group | cohort:bacteria | 54 | 0 | 0 | 0 | 1 | 0 |
| organism_group | price:Pseudomonas | 2233 | 30 | 2 | 28 | 1.2e-07 | 143 |
| organism_group | price:other genera | 2513 | 31 | 9 | 22 | 0.00034 | 102 |

Consistency failures: primary claim_set=enzbert
Genomes with discordant primary loci: 17; improved > harmed in 14, harmed > improved in 2

## P-r relative vs current GSPA: slices (held-out primary + secondary; claim sets on primary)

| Slice | Value | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |
|---|---|---:|---:|---:|---:|---:|---:|
| claim set (primary) | clean | 643 | 5 | 1 | 4 | 0.11 | 8 |
| claim set (primary) | diamond | 643 | 3 | 1 | 2 | 0.31 | 3 |
| claim set (primary) | dpz | 643 | 7 | 5 | 2 | 0.39 | 8 |
| claim set (primary) | enzbert | 643 | 1 | 2 | -1 | 0.88 | 2 |
| claim set (primary) | graphec | 643 | 3 | 0 | 3 | 0.12 | 3 |
| claim set (primary) | mapred | 643 | 13 | 1 | 12 | 0.00092 | 13 |
| claim set (primary) | topec | 643 | 4 | 0 | 4 | 0.062 | 4 |
| label_set | cohort_swissprot | 103 | 0 | 0 | 0 | 1 | 0 |
| label_set | fb_new | 4501 | 36 | 10 | 26 | 7.8e-05 | 41 |
| label_set | price_swissprot | 245 | 1 | 1 | 0 | 0.75 | 1 |
| organism_group | cohort:archaea | 49 | 0 | 0 | 0 | 1 | 0 |
| organism_group | cohort:bacteria | 54 | 0 | 0 | 0 | 1 | 0 |
| organism_group | price:Pseudomonas | 2233 | 19 | 2 | 17 | 0.00011 | 20 |
| organism_group | price:other genera | 2513 | 18 | 9 | 9 | 0.061 | 22 |

Consistency failures: primary claim_set=enzbert
Genomes with discordant primary loci: 17; improved > harmed in 13, harmed > improved in 2

## Controls and decisions

| Variant | Chosen arm | Primary verdict | Controls pass | Decision |
|---|---|---|---|---|
| x | `x_bp5k_1.5_minf` | inconsistent | True | not kept |
| r | `r_bp5k_1.5_minf` | inconsistent | True | not kept |
