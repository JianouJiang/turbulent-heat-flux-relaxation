# re_tau_395: DNS against the predictions recorded beforehand

Prediction files: npz 0cc51d3553c41a34…, json 4596e316d47459b2… (SHA-256 as recorded in data/dns_moments_manifest.json). Band 5 <= y+ <= 60.

Recorded statements that held: 8 of 14.

## Checks

| statement | met | found | outside |
|---|---|---|---|
| band rate over conventional, streamwise, prescribed profiles | yes | 0.964–1.051 (interval 0.77–1.15, n = 5) |  |
| each prescribed-profile case between its own uniform member and 1.13, within 0.03 | yes | n = 5 |  |
| wall-unit collapse of rate_over_conventional_x with the Re_tau = 180 runs at the same k+, within 0.05 | **no** | 0.00–0.08 (n = 13) | {'wall_dev_k13': (0.757, 0.677), 'wall_dev_k4': (1.147, 1.097), 'wall_dev_k9': (0.94, 0.87)} |
| wall-unit collapse of rate_over_conventional_y with the Re_tau = 180 runs at the same k+, within 0.05 | yes | 0.00–0.03 (n = 13) |  |
| wall-unit collapse of gain_x with the Re_tau = 180 runs at the same k+, within 0.08 | yes | 0.00–0.05 (n = 13) |  |
| wall-unit collapse of lag_x with the Re_tau = 180 runs at the same k+, within 8.0 | yes | 0.23–4.45 (n = 13) |  |
| band rate over conventional, streamwise, volumetric source | yes | 1.039–1.070 (interval 0.96–1.16, n = 2) |  |
| flux rebuilt from the measured drive, streamwise error, kh >= 1 | **no** | 0.054–0.237 (interval 0.02–0.18, n = 11) | {'wall_dev_k1': 0.188, 'wall_dev_k9': 0.216, 'wall_dev_k13': 0.237, 'dev1_k1': 0.223} |
| flux rebuilt from the measured drive, streamwise error, kh < 1 | yes | 0.173–0.222 (interval 0.03–0.30, n = 2) |  |
| wall heat flux from the coupled relaxation closure within 5% and 3 degrees | yes | n = 6 |  |
| the solution without turbulent flux departs from the DNS as the wave lengthens | **no** | {'wall_dev_k0p5': 0.086, 'wall_dev_k1': 0.024, 'wall_dev_k2': 0.012, 'wall_dev_k4': 0.024, 'wall_dev_k9': 0.021, 'wall_dev_k13': 0.019} |  |
| REL-CONV has the smallest error of the five closures at kh >= 0.25 | **no** | 22 of 26 rows outside | {'wall_dev_k0p5|x': 'REL-CONST', 'wall_dev_k0p5|y': 'REL-CONST', 'wall_dev_k1|x': 'REL-CONST', 'wall_dev_k1|y': 'REL-CONST', 'wall_dev_k2|x': 'REL-CONST', 'wall_dev_k4|x': 'REL-CONST', 'wall_dev_k9|y': 'REL-CONST', 'wall_dev_k13|y': 'REL-CONST', 'dev1_k0p5|x': 'REL-CONST', 'dev1_k0p5|y': 'REL-CONST', 'dev1_k1|x': 'REL-CONST', 'dev1_k1|y': 'REL-CONST', 'dev1_k2|x': 'REL-CONST', 'dev1_k2|y': 'REL-CONST', 'dev1_k4|x': 'REL-CONST', 'dev1_k4|y': 'REL-CONST', 'dev2_k4|x': 'REL-CONST', 'dev2_k4|y': 'REL-CONST', 'src_k2|x': 'REL-CONST', 'src_k2|y': 'REL-CONST', 'src_k4|x': 'REL-CONST', 'src_k4|y': 'EDD-PRT'} |
| not recorded, for information: one of the two relaxation closures has the smallest error at kh >= 0.25 | **no** | 1 of 26 rows outside | {'src_k4|y': 'EDD-PRT'} |
| without advection the error is at least twice as large, kh >= 1 | **no** | 1.36–35.73 (n = 22) | {'wall_dev_k1|y': 1.36, 'wall_dev_k2|y': 1.38, 'wall_dev_k4|y': 1.51, 'wall_dev_k9|y': 1.83} |
| error of REL-CONV between its error on the uniform member and 0.35 | **no** | 2 of 26 rows outside | {'dev1_k1|x': (0.3614, 0.0874), 'src_k2|x': (0.0979, 0.117)} |

## Collapse in wall units: found (predicted from Re_tau = 180 at the same k+)

| case | kh | k+ | rate/conventional x | y | gain x | lag x (deg) | k+ inside the Re_tau = 180 range |
|---|---|---|---|---|---|---|---|
| heated wall | 0.5 | 0.00127 | 1.102 (1.065) | 1.081 (1.083) | 0.809 (0.840) | 22.7 (23.1) | yes |
| heated wall | 1.0 | 0.00253 | 1.141 (1.104) | 1.074 (1.077) | 0.681 (0.698) | 33.5 (34.8) | yes |
| heated wall | 2.0 | 0.00506 | 1.171 (1.129) | 0.984 (0.978) | 0.524 (0.527) | 46.0 (48.0) | yes |
| heated wall | 4.0 | 0.01013 | 1.147 (1.097) | 0.811 (0.800) | 0.370 (0.365) | 59.0 (61.2) | yes |
| heated wall | 9.0 | 0.02278 | 0.940 (0.870) | 0.563 (0.539) | 0.233 (0.226) | 73.3 (75.1) | yes |
| heated wall | 13.0 | 0.03291 | 0.757 (0.677) | 0.448 (0.419) | 0.189 (0.182) | 78.9 (80.4) | yes |
| prescribed profile m = 1 | 0.5 | 0.00127 | 0.964 (0.963) | 1.063 (1.051) | 0.808 (0.859) | 37.5 (33.0) | yes |
| prescribed profile m = 1 | 1.0 | 0.00253 | 1.016 (1.015) | 1.151 (1.131) | 0.588 (0.637) | 51.9 (48.5) | yes |
| prescribed profile m = 1 | 2.0 | 0.00506 | 1.051 (1.056) | 1.132 (1.116) | 0.381 (0.419) | 65.3 (62.9) | yes |
| prescribed profile m = 1 | 4.0 | 0.01013 | 1.044 (1.057) | 1.022 (1.015) | 0.222 (0.242) | 75.9 (74.6) | yes |
| prescribed profile m = 2 | 4.0 | 0.01013 | 1.043 (1.061) | 1.027 (1.046) | 0.223 (0.246) | 75.9 (74.3) | yes |
| volumetric source | 2.0 | 0.00506 | 1.039 (1.049) | 1.082 (1.085) | 0.470 (0.483) | 58.7 (57.6) | yes |
| volumetric source | 4.0 | 0.01013 | 1.070 (1.069) | 0.992 (0.990) | 0.304 (0.312) | 69.0 (68.8) | yes |

## Rate under modulation against the conventional rate, and the flux rebuilt from its drive

| case | kh | rate/conventional x (±) | y (±) | local ratio x, range | rebuilt error x | y | gain x | lag x (deg) |
|---|---|---|---|---|---|---|---|---|
| heated wall | 0.5 | 1.102 (0.011) | 1.081 (0.004) | 0.99–1.23 | 0.173 | 0.171 | 0.809 | 22.7 |
| heated wall | 1.0 | 1.141 (0.010) | 1.074 (0.005) | 0.97–1.36 | 0.188 | 0.182 | 0.681 | 33.5 |
| heated wall | 2.0 | 1.171 (0.008) | 0.984 (0.004) | 0.95–1.53 | 0.167 | 0.209 | 0.524 | 46.0 |
| heated wall | 4.0 | 1.147 (0.007) | 0.811 (0.004) | 0.87–1.72 | 0.162 | 0.301 | 0.370 | 59.0 |
| heated wall | 9.0 | 0.940 (0.005) | 0.563 (0.003) | 0.64–1.98 | 0.216 | 0.401 | 0.233 | 73.3 |
| heated wall | 13.0 | 0.757 (0.006) | 0.448 (0.003) | 0.48–2.07 | 0.237 | 0.428 | 0.189 | 78.9 |
| prescribed profile m = 1 | 0.5 | 0.964 (0.019) | 1.063 (0.010) | 0.90–1.06 | 0.222 | 0.130 | 0.808 | 37.5 |
| prescribed profile m = 1 | 1.0 | 1.016 (0.018) | 1.151 (0.011) | 0.96–1.07 | 0.223 | 0.157 | 0.588 | 51.9 |
| prescribed profile m = 1 | 2.0 | 1.051 (0.018) | 1.132 (0.009) | 1.02–1.07 | 0.155 | 0.173 | 0.381 | 65.3 |
| prescribed profile m = 1 | 4.0 | 1.044 (0.017) | 1.022 (0.008) | 0.98–1.08 | 0.062 | 0.153 | 0.222 | 75.9 |
| prescribed profile m = 2 | 4.0 | 1.043 (0.017) | 1.027 (0.008) | 0.98–1.08 | 0.062 | 0.153 | 0.223 | 75.9 |
| volumetric source | 2.0 | 1.039 (0.012) | 1.082 (0.005) | 0.94–1.21 | 0.108 | 0.148 | 0.470 | 58.7 |
| volumetric source | 4.0 | 1.070 (0.009) | 0.992 (0.005) | 0.94–1.23 | 0.054 | 0.187 | 0.304 | 69.0 |

## Closures given the mean temperature: relative error, streamwise / wall-normal

| case | kh | REL-CONV | REL-CONST | ALG | GGDH-PUB | EDD-PRT |
|---|---|---|---|---|---|---|
| heated wall | 0.5 | 0.17 / 0.15 | 0.11 / 0.11 | 0.45 / 0.20 | 0.63 / 0.57 | 1.00 / 0.33 |
| heated wall | 1.0 | 0.17 / 0.18 | 0.11 / 0.18 | 0.65 / 0.25 | 0.61 / 0.64 | 1.00 / 0.35 |
| heated wall | 2.0 | 0.16 / 0.24 | 0.12 / 0.25 | 0.93 / 0.33 | 0.61 / 0.73 | 1.00 / 0.35 |
| heated wall | 4.0 | 0.17 / 0.30 | 0.16 / 0.31 | 1.28 / 0.45 | 0.69 / 0.92 | 1.00 / 0.42 |
| heated wall | 9.0 | 0.17 / 0.34 | 0.19 / 0.33 | 1.76 / 0.62 | 1.01 / 1.38 | 0.99 / 0.66 |
| heated wall | 13.0 | 0.17 / 0.34 | 0.20 / 0.34 | 1.98 / 0.72 | 1.25 / 1.69 | 0.99 / 0.84 |
| prescribed profile m = 1 | 0.5 | 0.35 / 0.24 | 0.33 / 0.17 | 1.15 / 0.52 | 0.73 / 0.66 | 0.98 / 0.64 |
| prescribed profile m = 1 | 1.0 | 0.36 / 0.26 | 0.32 / 0.20 | 1.97 / 0.76 | 0.80 / 0.95 | 0.94 / 0.97 |
| prescribed profile m = 1 | 2.0 | 0.28 / 0.26 | 0.24 / 0.22 | 3.38 / 1.20 | 1.15 / 1.44 | 0.87 / 1.52 |
| prescribed profile m = 1 | 4.0 | 0.17 / 0.25 | 0.16 / 0.23 | 5.98 / 2.20 | 2.20 / 2.49 | 0.87 / 2.53 |
| prescribed profile m = 2 | 4.0 | 0.16 / 0.25 | 0.15 / 0.23 | 5.52 / 1.97 | 2.18 / 2.46 | 0.87 / 2.50 |
| volumetric source | 2.0 | 0.10 / 0.24 | 0.08 / 0.21 | 1.52 / 0.71 | 0.84 / 0.95 | 0.99 / 0.22 |
| volumetric source | 4.0 | 0.12 / 0.25 | 0.11 / 0.24 | 2.57 / 1.28 | 1.28 / 1.46 | 1.01 / 0.22 |

## Heated wall: wall heat flux predicted from the boundary condition, over DNS (amplitude ratio, phase difference in degrees)

| kh | DNS amplitude, phase | REL-CONV | REL-CONST | ALG | EDD-PRT | LAM | Leveque |
|---|---|---|---|---|---|---|---|
| 0.5 | 0.1044, 21.6 | 1.008, -2.3 | 1.000, -0.4 | 1.030, -2.3 | 1.062, -0.9 | 0.914, +11.2 | 0.949, +8.4 |
| 1.0 | 0.1252, 24.5 | 0.986, -1.1 | 1.000, +0.2 | 1.007, -1.9 | 1.055, -0.7 | 0.976, +7.4 | 0.997, +5.5 |
| 2.0 | 0.1537, 26.9 | 0.990, +0.2 | 1.007, +0.3 | 0.997, -1.3 | 1.051, -0.8 | 1.012, +4.3 | 1.023, +3.1 |
| 4.0 | 0.1925, 28.7 | 1.001, +0.2 | 1.011, +0.0 | 0.994, -1.2 | 1.043, -1.1 | 1.024, +2.0 | 1.030, +1.3 |
| 9.0 | 0.2542, 29.5 | 1.002, -0.2 | 1.007, -0.2 | 0.986, -1.5 | 1.028, -1.0 | 1.021, +0.6 | 1.022, +0.5 |
| 13.0 | 0.2887, 29.5 | 1.000, -0.2 | 1.006, -0.1 | 0.984, -1.6 | 1.024, -0.8 | 1.019, +0.4 | 1.017, +0.5 |

Coupled solutions: error of the temperature / streamwise flux / wall-normal flux

| kh | REL-CONV | REL-CONST | ALG | EDD-PRT | LAM |
|---|---|---|---|---|---|
| 0.5 | 0.03 / 0.17 / 0.14 | 0.04 / 0.16 / 0.09 | 0.05 / 0.43 / 0.16 | 0.05 / 1.00 / 0.18 | 0.29 / 1.00 / 1.00 |
| 1.0 | 0.04 / 0.18 / 0.18 | 0.04 / 0.15 / 0.17 | 0.05 / 0.64 / 0.24 | 0.05 / 1.00 / 0.20 | 0.21 / 1.00 / 1.00 |
| 2.0 | 0.04 / 0.18 / 0.26 | 0.04 / 0.15 / 0.27 | 0.06 / 0.91 / 0.39 | 0.05 / 1.00 / 0.21 | 0.15 / 1.00 / 1.00 |
| 4.0 | 0.03 / 0.18 / 0.34 | 0.03 / 0.18 / 0.34 | 0.06 / 1.26 / 0.57 | 0.05 / 1.00 / 0.27 | 0.11 / 1.00 / 1.00 |
| 9.0 | 0.02 / 0.19 / 0.37 | 0.02 / 0.21 / 0.37 | 0.07 / 1.71 / 0.76 | 0.04 / 0.99 / 0.50 | 0.07 / 1.00 / 1.00 |
| 13.0 | 0.01 / 0.19 / 0.37 | 0.02 / 0.22 / 0.37 | 0.07 / 1.89 / 0.83 | 0.03 / 0.99 / 0.68 | 0.06 / 1.00 / 1.00 |
