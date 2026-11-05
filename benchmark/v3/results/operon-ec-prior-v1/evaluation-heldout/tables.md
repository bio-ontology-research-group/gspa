## Contrasts (held-out primary: Fitness Browser reannotations not in Price-148)

| Contrast | Arms | Primary improved | Harmed | Net | p (improve) | p (harm) | Secondary imp/harm | Price-148 (seen) imp/harm | Bootstrap net 95 % | Verdict |
|---|---|---:|---:|---:|---:|---:|---|---|---|---|
| C1 operon EC branch | `a → b_bp5k_1.5` | 242 | 72 | 170 | 6e-23 | 1 | 4/10 | 56/21 | [101, 241] | inconsistent |
| C2 gap-restricted branch | `a → bgap_bp5k_1.5` | 1 | 4 | -3 | 0.97 | 0.19 | 0/4 | 1/8 | [-6, 0] | no detectable effect |
| S1 shuffled layout control | `ashuf → bshuf_bp5k_1.5` | 10 | 72 | -62 | 1 | 5.1e-13 | 0/4 | 6/25 | [-82, -43] | harm |
| R1 random-anchor control | `a → brand_bp5k_1.5` | 4 | 72 | -68 | 1 | 1.8e-17 | 0/1 | 2/16 | [-95, -41] | harm |
| N1 no-op control (weight 0) | `a → noop` | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |
| I1 baseline on shuffled layout | `a → ashuf` | 0 | 0 | 0 | 1 | 1 | 0/0 | 0/0 | [0, 0] | no detectable effect |
| sensitivity b_op_0.5 | `a → b_op_0.5` | 149 | 53 | 96 | 4.7e-12 | 1 | 3/5 | 30/14 | [45, 151] | inconsistent |
| sensitivity b_op_1.0 | `a → b_op_1.0` | 197 | 65 | 132 | 6.3e-17 | 1 | 4/5 | 34/18 | [71, 195] | inconsistent |
| sensitivity b_op_1.5 | `a → b_op_1.5` | 216 | 77 | 139 | 1e-16 | 1 | 4/8 | 39/20 | [73, 211] | inconsistent |
| sensitivity b_g3_0.5 | `a → b_g3_0.5` | 167 | 53 | 114 | 3.1e-15 | 1 | 3/6 | 40/15 | [56, 176] | inconsistent |
| sensitivity b_g3_1.0 | `a → b_g3_1.0` | 212 | 66 | 146 | 2.5e-19 | 1 | 4/6 | 46/18 | [80, 214] | inconsistent |
| sensitivity b_g3_1.5 | `a → b_g3_1.5` | 233 | 76 | 157 | 5.4e-20 | 1 | 4/8 | 53/19 | [88, 230] | inconsistent |
| sensitivity b_bp5k_0.5 | `a → b_bp5k_0.5` | 170 | 50 | 120 | 8.6e-17 | 1 | 3/6 | 43/17 | [63, 181] | inconsistent |
| sensitivity b_bp5k_1.0 | `a → b_bp5k_1.0` | 219 | 63 | 156 | 1.2e-21 | 1 | 4/6 | 49/20 | [92, 224] | inconsistent |

## Cost on held-out genomes (summed over cells)

| Contrast | Cells | Identical outputs | Changed scores | New calls | Lost calls | New EC calls | Unconfirmed new calls on labelled proteins | Negatives gaining a call | Boosted keys |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| C1 operon EC branch | 160 | 4 | 173629 | 12616 | 0 | 12616 | 256 | 0 | 161078 |
| C2 gap-restricted branch | 160 | 20 | 10199 | 927 | 0 | 927 | 22 | 0 | 5976 |
| S1 shuffled layout control | 160 | 11 | 117971 | 4424 | 0 | 4424 | 37 | 0 | 112308 |
| R1 random-anchor control | 160 | 13 | 98600 | 3793 | 0 | 3793 | 33 | 0 | 92940 |
| N1 no-op control (weight 0) | 160 | 160 | 0 | 0 | 0 | 0 | 0 | 0 | 115758 |
| I1 baseline on shuffled layout | 160 | 160 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| sensitivity b_op_0.5 | 160 | 4 | 121518 | 3603 | 0 | 3603 | 90 | 0 | 115758 |
| sensitivity b_op_1.0 | 160 | 4 | 128345 | 6655 | 0 | 6655 | 145 | 0 | 115758 |
| sensitivity b_op_1.5 | 160 | 4 | 128325 | 10401 | 0 | 10401 | 235 | 0 | 115758 |
| sensitivity b_g3_0.5 | 160 | 4 | 140613 | 3878 | 0 | 3878 | 97 | 0 | 134849 |
| sensitivity b_g3_1.0 | 160 | 4 | 147460 | 7110 | 0 | 7110 | 157 | 0 | 134849 |
| sensitivity b_g3_1.5 | 160 | 4 | 147420 | 11211 | 0 | 11211 | 244 | 0 | 134849 |
| sensitivity b_bp5k_0.5 | 160 | 4 | 166850 | 4221 | 0 | 4221 | 98 | 0 | 161078 |
| sensitivity b_bp5k_1.0 | 160 | 4 | 173655 | 7909 | 0 | 7909 | 162 | 0 | 161078 |

## C1 operon EC branch: slices (held-out primary + secondary; claim sets on primary)

| Slice | Value | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |
|---|---|---:|---:|---:|---:|---:|---:|
| claim set (primary) | clean | 643 | 33 | 9 | 24 | 0.00014 | 221 |
| claim set (primary) | diamond | 643 | 12 | 1 | 11 | 0.0017 | 16 |
| claim set (primary) | dpz | 643 | 65 | 16 | 49 | 1.8e-08 | 255 |
| claim set (primary) | enzbert | 643 | 14 | 11 | 3 | 0.35 | 230 |
| claim set (primary) | graphec | 643 | 47 | 19 | 28 | 0.00038 | 97 |
| claim set (primary) | mapred | 643 | 65 | 14 | 51 | 2.6e-09 | 246 |
| claim set (primary) | topec | 643 | 6 | 2 | 4 | 0.14 | 40 |
| label_set | cohort_swissprot | 103 | 0 | 0 | 0 | 1 | 0 |
| label_set | fb_new | 4501 | 242 | 72 | 170 | 6e-23 | 1105 |
| label_set | price_swissprot | 245 | 4 | 10 | -6 | 0.97 | 24 |
| organism_group | cohort:archaea | 49 | 0 | 0 | 0 | 1 | 0 |
| organism_group | cohort:bacteria | 54 | 0 | 0 | 0 | 1 | 0 |
| organism_group | price:Pseudomonas | 2233 | 133 | 30 | 103 | 5.6e-17 | 644 |
| organism_group | price:other genera | 2513 | 113 | 52 | 61 | 1.2e-06 | 485 |

Consistency failures: label_set=price_swissprot
Genomes with discordant primary loci: 21; improved > harmed in 17, harmed > improved in 4

## C2 gap-restricted branch: slices (held-out primary + secondary; claim sets on primary)

| Slice | Value | Loci × claim set | Improved | Harmed | Net | p (improve) | Boosted |
|---|---|---:|---:|---:|---:|---:|---:|
| claim set (primary) | clean | 643 | 1 | 1 | 0 | 0.75 | 3 |
| claim set (primary) | diamond | 643 | 0 | 0 | 0 | 1 | 0 |
| claim set (primary) | dpz | 643 | 0 | 0 | 0 | 1 | 3 |
| claim set (primary) | enzbert | 643 | 0 | 0 | 0 | 1 | 3 |
| claim set (primary) | graphec | 643 | 0 | 0 | 0 | 1 | 2 |
| claim set (primary) | mapred | 643 | 0 | 3 | -3 | 1 | 2 |
| claim set (primary) | topec | 643 | 0 | 0 | 0 | 1 | 0 |
| label_set | cohort_swissprot | 103 | 0 | 0 | 0 | 1 | 0 |
| label_set | fb_new | 4501 | 1 | 4 | -3 | 0.97 | 13 |
| label_set | price_swissprot | 245 | 0 | 4 | -4 | 1 | 0 |
| organism_group | cohort:archaea | 49 | 0 | 0 | 0 | 1 | 0 |
| organism_group | cohort:bacteria | 54 | 0 | 0 | 0 | 1 | 0 |
| organism_group | price:Pseudomonas | 2233 | 0 | 1 | -1 | 1 | 10 |
| organism_group | price:other genera | 2513 | 1 | 7 | -6 | 1 | 3 |

Consistency failures: primary claim_set=mapred, label_set=fb_new, label_set=price_swissprot, organism_group=price:other genera
Genomes with discordant primary loci: 4; improved > harmed in 0, harmed > improved in 3

Controls pass: True
