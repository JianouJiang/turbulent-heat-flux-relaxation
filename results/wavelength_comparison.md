# Figure 10 closure comparisons: per closure against the heating wavelength

38 modulated cases (25 at Re_tau = 180, 13 at 395, full average); one wall unit = 0.050 mm (air, u_tau = 0.3 m/s).

## Streamwise amplitude, closure over DNS: range per wavelength band

| band | n | lambda+ | mm | QUAD | ALG | GGDH-PUB | EDD-PRT | REL-CONV | REL-CONST |
|---|---|---|---|---|---|---|---|---|---|
| lambda+ >= 4000 | 16 | 4524-18096 | 226.2-904.8 | 0.97-2.18 | 0.97-1.67 | 0.30-0.69 | 0.00-0.04 | 0.86-1.32 | 0.87-1.32 |
| 1000 <= lambda+ < 4000 | 15 | 1131-2482 | 56.5-124.1 | 1.62-4.06 | 1.36-3.61 | 0.49-1.29 | 0.01-0.19 | 0.78-1.35 | 0.82-1.31 |
| lambda+ < 1000 | 7 | 191-620 | 9.5-31.0 | 2.97-6.07 | 1.75-6.08 | 0.87-2.27 | 0.01-0.45 | 0.85-1.03 | 0.81-1.02 |
| short waves, lambda+ <= 1508.5 | 20 | 191-1508 | 9.5-75.4 | 2.10-6.07 | 1.52-6.08 | 0.62-2.27 | 0.01-0.45 | 0.78-1.23 | 0.81-1.19 |

| uniform control | QUAD | ALG | GGDH-PUB | EDD-PRT | REL-CONV | REL-CONST |
|---|---|---|---|---|---|---|
| long_waves | 0.98 | 1.10 | 0.29 | 0.00 | 1.10 | 1.04 |
| re_tau_395 | 0.98 | 1.09 | 0.30 | 0.00 | 1.09 | 1.08 |

## Relative profile error of the streamwise flux: range per band

| band | QUAD | ALG | GGDH-PUB | EDD-PRT | REL-CONV | REL-CONST |
|---|---|---|---|---|---|---|
| lambda+ >= 4000 | 0.23-1.44 | 0.20-1.15 | 0.54-0.73 | 0.98-1.01 | 0.12-0.35 | 0.06-0.33 |
| 1000 <= lambda+ < 4000 | 0.86-3.57 | 0.65-3.38 | 0.61-1.15 | 0.87-1.01 | 0.10-0.36 | 0.08-0.32 |
| lambda+ < 1000 | 2.33-5.90 | 1.28-5.98 | 0.69-2.20 | 0.87-1.01 | 0.12-0.17 | 0.11-0.20 |
| short waves, lambda+ <= 1508.5 | 1.41-5.90 | 0.93-5.98 | 0.61-2.20 | 0.87-1.01 | 0.10-0.32 | 0.08-0.26 |

## Relative profile error of the wall-normal flux: range per band

| band | QUAD | ALG | GGDH-PUB | EDD-PRT | REL-CONV | REL-CONST |
|---|---|---|---|---|---|---|
| lambda+ >= 4000 | 0.25-0.97 | 0.14-0.71 | 0.20-0.75 | 0.26-0.99 | 0.13-0.47 | 0.05-0.46 |
| 1000 <= lambda+ < 4000 | 0.57-2.62 | 0.25-1.20 | 0.64-1.56 | 0.22-1.69 | 0.18-0.44 | 0.18-0.41 |
| lambda+ < 1000 | 1.09-4.15 | 0.45-2.20 | 0.92-2.49 | 0.22-2.53 | 0.24-0.34 | 0.23-0.34 |
| short waves, lambda+ <= 1508.5 | 0.72-4.15 | 0.32-2.20 | 0.73-2.49 | 0.22-2.53 | 0.24-0.44 | 0.20-0.41 |

## Two rate constants against the rate profiles r0(y): lower error in 34 of 38 (streamwise) and 35 of 38 (wall-normal); ties {'x': 0, 'y': 0}

| run | case | kh | lambda+ | mm | error x, two constants | error x, rate profiles | closer |
|---|---|---|---|---|---|---|---|
| long_waves | wall_dev_k0p0625 | 0.0625 | 18096 | 904.8 | 0.078 | 0.137 | two rate constants |
| long_waves | wall_dev_k0p125 | 0.125 | 9048 | 452.4 | 0.083 | 0.144 | two rate constants |
| re_tau_395 | wall_dev_k0p5 | 0.5 | 4964 | 248.2 | 0.115 | 0.171 | two rate constants |
| long_waves | wall_dev_k0p25 | 0.25 | 4524 | 226.2 | 0.086 | 0.146 | two rate constants |
| re_tau_395 | wall_dev_k1 | 1 | 2482 | 124.1 | 0.110 | 0.165 | two rate constants |
| re_tau_395 | wall_dev_k2 | 2 | 1241 | 62.0 | 0.123 | 0.160 | two rate constants |
| re_tau_395 | wall_dev_k4 | 4 | 620 | 31.0 | 0.155 | 0.166 | two rate constants |
| re_tau_395 | wall_dev_k9 | 9 | 276 | 13.8 | 0.192 | 0.172 | rate profiles r0(y) |
| re_tau_395 | wall_dev_k13 | 13 | 191 | 9.5 | 0.201 | 0.171 | rate profiles r0(y) |

Consistency with the printed macros (same selection): {"nCcShortLam": [190.91216894891818, 1507.9644737231006], "nCcQuadAmpShort": [2.1010252633341393, 6.0705995874146375], "nCcConstAmpShort": [0.8139886753585962, 1.1856889532916246]}
