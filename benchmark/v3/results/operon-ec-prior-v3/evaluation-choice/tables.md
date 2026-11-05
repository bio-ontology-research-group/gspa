## Margin selection on selection genomes (calibration split; fb_new + price148)

| Margin | Arm | Loci × claim set | Improved | Harmed | Net | Harm rate | p (improve) | Eligible |
|---|---|---:|---:|---:|---:|---:|---:|---|
| 0.25 | `x_bp5k_1.5_m0.25` | 2779 | 124 | 32 | 92 | 0.2051 | 2.8e-14 | False |
| 0.5 | `x_bp5k_1.5_m0.5` | 2779 | 109 | 22 | 87 | 0.1679 | 2.4e-15 | False |
| 1 | `x_bp5k_1.5_m1` | 2779 | 89 | 18 | 71 | 0.1682 | 8.9e-13 | False |
| 2 | `x_bp5k_1.5_m2` | 2779 | 65 | 13 | 52 | 0.1667 | 9e-10 | False |
| 4 | `x_bp5k_1.5_m4` | 2779 | 35 | 6 | 29 | 0.1463 | 2.4e-06 | True |
| inf | `x_bp5k_1.5_minf` | 2779 | 35 | 6 | 29 | 0.1463 | 2.4e-06 | True |

Rule: eligible = margins with harm_rate <= harm_rate(inf) (+1e-12) (inf always eligible); choose eligible margin with largest net (improved - harmed); ties -> larger margin (inf largest).
Chosen margin: inf (`x_bp5k_1.5_minf`)
