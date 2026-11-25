# re_tau_395_blocks_1_16: DNS against the predictions recorded beforehand

Prediction files: npz d22022333dea9af2…, json be0f6620d897cb60… (SHA-256 as recorded in data/dns_moments_manifest.json). Band 5 <= y+ <= 60.

Recorded statements that held: 8 of 14.

## Checks

| statement | met | found | outside |
|---|---|---|---|
| band rate over conventional, streamwise, prescribed profiles | yes | 0.951–1.034 (interval 0.76–1.15, n = 5) |  |
| each prescribed-profile case between its own uniform member and 1.13, within 0.03 | yes | n = 5 |  |
| wall-unit collapse of rate_over_conventional_x with the Re_tau = 180 runs at the same k+, within 0.05 | **no** | 0.01–0.08 (n = 13) | {'wall_dev_k13': (0.757, 0.677), 'wall_dev_k9': (0.937, 0.87)} |
| wall-unit collapse of rate_over_conventional_y with the Re_tau = 180 runs at the same k+, within 0.05 | yes | 0.00–0.03 (n = 13) |  |
| wall-unit collapse of gain_x with the Re_tau = 180 runs at the same k+, within 0.08 | yes | 0.00–0.04 (n = 13) |  |
| wall-unit collapse of lag_x with the Re_tau = 180 runs at the same k+, within 8.0 | yes | 0.12–4.11 (n = 13) |  |
| band rate over conventional, streamwise, volumetric source | yes | 1.029–1.062 (interval 0.96–1.16, n = 2) |  |
| flux rebuilt from the measured drive, streamwise error, kh >= 1 | **no** | 0.053–0.236 (interval 0.02–0.18, n = 11) | {'wall_dev_k1': 0.181, 'wall_dev_k9': 0.215, 'wall_dev_k13': 0.236, 'dev1_k1': 0.219} |
| flux rebuilt from the measured drive, streamwise error, kh < 1 | yes | 0.164–0.217 (interval 0.03–0.30, n = 2) |  |
| wall heat flux from the coupled relaxation closure within 5% and 3 degrees | yes | n = 6 |  |
| the solution without turbulent flux departs from the DNS as the wave lengthens | **no** | {'wall_dev_k0p5': 0.087, 'wall_dev_k1': 0.025, 'wall_dev_k2': 0.011, 'wall_dev_k4': 0.024, 'wall_dev_k9': 0.021, 'wall_dev_k13': 0.019} |  |
| REL-CONV has the smallest error of the five closures at kh >= 0.25 | **no** | 21 of 26 rows outside | {'wall_dev_k0p5|x': 'REL-CONST', 'wall_dev_k0p5|y': 'REL-CONST', 'wall_dev_k1|x': 'REL-CONST', 'wall_dev_k1|y': 'REL-CONST', 'wall_dev_k2|x': 'REL-CONST', 'wall_dev_k4|x': 'REL-CONST', 'wall_dev_k9|y': 'REL-CONST', 'wall_dev_k13|y': 'REL-CONST', 'dev1_k0p5|y': 'REL-CONST', 'dev1_k1|x': 'REL-CONST', 'dev1_k1|y': 'REL-CONST', 'dev1_k2|x': 'REL-CONST', 'dev1_k2|y': 'REL-CONST', 'dev1_k4|x': 'REL-CONST', 'dev1_k4|y': 'REL-CONST', 'dev2_k4|x': 'REL-CONST', 'dev2_k4|y': 'REL-CONST', 'src_k2|x': 'REL-CONST', 'src_k2|y': 'REL-CONST', 'src_k4|x': 'REL-CONST', 'src_k4|y': 'EDD-PRT'} |
| not recorded, for information: one of the two relaxation closures has the smallest error at kh >= 0.25 | **no** | 1 of 26 rows outside | {'src_k4|y': 'EDD-PRT'} |
| without advection the error is at least twice as large, kh >= 1 | **no** | 1.33–35.68 (n = 22) | {'wall_dev_k1|y': 1.33, 'wall_dev_k2|y': 1.34, 'wall_dev_k4|y': 1.48, 'wall_dev_k9|y': 1.82} |
| error of REL-CONV between its error on the uniform member and 0.35 | **no** | 1 of 26 rows outside | {'src_k2|x': (0.095, 0.1179)} |

## Collapse in wall units: found (predicted from Re_tau = 180 at the same k+)

| case | kh | k+ | rate/conventional x | y | gain x | lag x (deg) | k+ inside the Re_tau = 180 range |
|---|---|---|---|---|---|---|---|
| heated wall | 0.5 | 0.00127 | 1.090 (1.065) | 1.078 (1.083) | 0.819 (0.840) | 22.7 (23.1) | yes |
| heated wall | 1.0 | 0.00253 | 1.130 (1.104) | 1.072 (1.077) | 0.690 (0.698) | 33.4 (34.8) | yes |
| heated wall | 2.0 | 0.00506 | 1.162 (1.129) | 0.983 (0.978) | 0.530 (0.527) | 45.9 (48.0) | yes |
| heated wall | 4.0 | 0.01013 | 1.140 (1.097) | 0.811 (0.800) | 0.375 (0.365) | 58.9 (61.2) | yes |
| heated wall | 9.0 | 0.02278 | 0.937 (0.870) | 0.563 (0.539) | 0.236 (0.226) | 73.2 (75.1) | yes |
| heated wall | 13.0 | 0.03291 | 0.757 (0.677) | 0.447 (0.419) | 0.191 (0.182) | 78.8 (80.4) | yes |
| prescribed profile m = 1 | 0.5 | 0.00127 | 0.951 (0.963) | 1.058 (1.051) | 0.824 (0.859) | 37.1 (33.0) | yes |
| prescribed profile m = 1 | 1.0 | 0.00253 | 0.999 (1.015) | 1.143 (1.131) | 0.601 (0.637) | 51.8 (48.5) | yes |
| prescribed profile m = 1 | 2.0 | 0.00506 | 1.034 (1.056) | 1.123 (1.116) | 0.389 (0.419) | 65.3 (62.9) | yes |
| prescribed profile m = 1 | 4.0 | 0.01013 | 1.027 (1.057) | 1.014 (1.015) | 0.227 (0.242) | 75.9 (74.6) | yes |
| prescribed profile m = 2 | 4.0 | 0.01013 | 1.027 (1.061) | 1.018 (1.046) | 0.228 (0.246) | 75.8 (74.3) | yes |
| volumetric source | 2.0 | 0.00506 | 1.029 (1.049) | 1.080 (1.085) | 0.477 (0.483) | 58.5 (57.6) | yes |
| volumetric source | 4.0 | 0.01013 | 1.062 (1.069) | 0.991 (0.990) | 0.309 (0.312) | 68.9 (68.8) | yes |

## Rate under modulation against the conventional rate, and the flux rebuilt from its drive

| case | kh | rate/conventional x (±) | y (±) | local ratio x, range | rebuilt error x | y | gain x | lag x (deg) |
|---|---|---|---|---|---|---|---|---|
| heated wall | 0.5 | 1.090 (0.013) | 1.078 (0.006) | 0.99–1.20 | 0.164 | 0.166 | 0.819 | 22.7 |
| heated wall | 1.0 | 1.130 (0.011) | 1.072 (0.007) | 0.97–1.33 | 0.181 | 0.178 | 0.690 | 33.4 |
| heated wall | 2.0 | 1.162 (0.010) | 0.983 (0.007) | 0.94–1.49 | 0.164 | 0.207 | 0.530 | 45.9 |
| heated wall | 4.0 | 1.140 (0.008) | 0.811 (0.006) | 0.87–1.67 | 0.160 | 0.300 | 0.375 | 58.9 |
| heated wall | 9.0 | 0.937 (0.007) | 0.563 (0.005) | 0.64–1.93 | 0.215 | 0.401 | 0.236 | 73.2 |
| heated wall | 13.0 | 0.757 (0.008) | 0.447 (0.004) | 0.48–2.03 | 0.236 | 0.428 | 0.191 | 78.8 |
| prescribed profile m = 1 | 0.5 | 0.951 (0.024) | 1.058 (0.010) | 0.89–1.06 | 0.217 | 0.128 | 0.824 | 37.1 |
| prescribed profile m = 1 | 1.0 | 0.999 (0.024) | 1.143 (0.016) | 0.95–1.05 | 0.219 | 0.154 | 0.601 | 51.8 |
| prescribed profile m = 1 | 2.0 | 1.034 (0.025) | 1.123 (0.015) | 1.01–1.06 | 0.153 | 0.173 | 0.389 | 65.3 |
| prescribed profile m = 1 | 4.0 | 1.027 (0.023) | 1.014 (0.013) | 0.96–1.08 | 0.061 | 0.153 | 0.227 | 75.9 |
| prescribed profile m = 2 | 4.0 | 1.027 (0.023) | 1.018 (0.012) | 0.96–1.07 | 0.061 | 0.153 | 0.228 | 75.8 |
| volumetric source | 2.0 | 1.029 (0.014) | 1.080 (0.007) | 0.94–1.18 | 0.106 | 0.148 | 0.477 | 58.5 |
| volumetric source | 4.0 | 1.062 (0.012) | 0.991 (0.007) | 0.94–1.22 | 0.053 | 0.187 | 0.309 | 68.9 |

## Closures given the mean temperature: relative error, streamwise / wall-normal

| case | kh | REL-CONV | REL-CONST | ALG | GGDH-PUB | EDD-PRT |
|---|---|---|---|---|---|---|
| heated wall | 0.5 | 0.16 / 0.16 | 0.11 / 0.11 | 0.44 / 0.20 | 0.63 / 0.57 | 1.00 / 0.33 |
| heated wall | 1.0 | 0.16 / 0.19 | 0.11 / 0.18 | 0.64 / 0.25 | 0.61 / 0.64 | 1.00 / 0.34 |
| heated wall | 2.0 | 0.16 / 0.24 | 0.12 / 0.25 | 0.92 / 0.33 | 0.61 / 0.73 | 1.00 / 0.35 |
| heated wall | 4.0 | 0.17 / 0.30 | 0.16 / 0.31 | 1.27 / 0.45 | 0.69 / 0.91 | 1.00 / 0.41 |
| heated wall | 9.0 | 0.17 / 0.34 | 0.19 / 0.34 | 1.75 / 0.62 | 1.01 / 1.37 | 0.99 / 0.66 |
| heated wall | 13.0 | 0.17 / 0.34 | 0.20 / 0.34 | 1.97 / 0.72 | 1.25 / 1.68 | 0.99 / 0.83 |
| prescribed profile m = 1 | 0.5 | 0.33 / 0.23 | 0.33 / 0.17 | 1.11 / 0.51 | 0.73 / 0.66 | 0.98 / 0.64 |
| prescribed profile m = 1 | 1.0 | 0.34 / 0.26 | 0.31 / 0.20 | 1.90 / 0.75 | 0.80 / 0.95 | 0.94 / 0.96 |
| prescribed profile m = 1 | 2.0 | 0.27 / 0.26 | 0.24 / 0.22 | 3.27 / 1.18 | 1.15 / 1.44 | 0.87 / 1.51 |
| prescribed profile m = 1 | 4.0 | 0.16 / 0.24 | 0.16 / 0.23 | 5.78 / 2.16 | 2.20 / 2.49 | 0.87 / 2.52 |
| prescribed profile m = 2 | 4.0 | 0.16 / 0.25 | 0.15 / 0.23 | 5.36 / 1.96 | 2.18 / 2.45 | 0.87 / 2.48 |
| volumetric source | 2.0 | 0.10 / 0.24 | 0.08 / 0.21 | 1.49 / 0.70 | 0.84 / 0.95 | 0.99 / 0.22 |
| volumetric source | 4.0 | 0.12 / 0.26 | 0.11 / 0.24 | 2.53 / 1.26 | 1.28 / 1.46 | 1.01 / 0.21 |

## Heated wall: wall heat flux predicted from the boundary condition, over DNS (amplitude ratio, phase difference in degrees)

| kh | DNS amplitude, phase | REL-CONV | REL-CONST | ALG | EDD-PRT | LAM | Leveque |
|---|---|---|---|---|---|---|---|
| 0.5 | 0.1045, 21.6 | 1.009, -2.3 | 1.000, -0.4 | 1.031, -2.3 | 1.061, -0.9 | 0.913, +11.2 | 0.949, +8.4 |
| 1.0 | 0.1252, 24.5 | 0.986, -1.1 | 1.000, +0.2 | 1.007, -1.9 | 1.054, -0.7 | 0.975, +7.4 | 0.997, +5.5 |
| 2.0 | 0.1537, 26.9 | 0.990, +0.1 | 1.007, +0.3 | 0.997, -1.3 | 1.051, -0.8 | 1.011, +4.4 | 1.024, +3.1 |
| 4.0 | 0.1924, 28.7 | 1.001, +0.2 | 1.011, +0.0 | 0.994, -1.2 | 1.043, -1.1 | 1.024, +2.0 | 1.030, +1.3 |
| 9.0 | 0.2542, 29.5 | 1.002, -0.2 | 1.007, -0.2 | 0.987, -1.4 | 1.028, -1.0 | 1.021, +0.6 | 1.022, +0.5 |
| 13.0 | 0.2887, 29.5 | 1.000, -0.2 | 1.006, -0.1 | 0.984, -1.6 | 1.024, -0.8 | 1.019, +0.4 | 1.017, +0.5 |

Coupled solutions: error of the temperature / streamwise flux / wall-normal flux

| kh | REL-CONV | REL-CONST | ALG | EDD-PRT | LAM |
|---|---|---|---|---|---|
| 0.5 | 0.03 / 0.16 / 0.14 | 0.04 / 0.15 / 0.09 | 0.05 / 0.42 / 0.16 | 0.05 / 1.00 / 0.18 | 0.29 / 1.00 / 1.00 |
| 1.0 | 0.04 / 0.17 / 0.19 | 0.04 / 0.15 / 0.17 | 0.05 / 0.63 / 0.24 | 0.05 / 1.00 / 0.20 | 0.21 / 1.00 / 1.00 |
| 2.0 | 0.04 / 0.18 / 0.27 | 0.04 / 0.15 / 0.27 | 0.06 / 0.90 / 0.38 | 0.05 / 1.00 / 0.20 | 0.15 / 1.00 / 1.00 |
| 4.0 | 0.03 / 0.18 / 0.34 | 0.03 / 0.18 / 0.34 | 0.06 / 1.25 / 0.56 | 0.05 / 1.00 / 0.26 | 0.11 / 1.00 / 1.00 |
| 9.0 | 0.02 / 0.19 / 0.38 | 0.02 / 0.21 / 0.37 | 0.07 / 1.70 / 0.75 | 0.04 / 0.99 / 0.50 | 0.07 / 1.00 / 1.00 |
| 13.0 | 0.01 / 0.19 / 0.38 | 0.02 / 0.22 / 0.37 | 0.07 / 1.88 / 0.82 | 0.03 / 0.99 / 0.67 | 0.06 / 1.00 / 1.00 |
