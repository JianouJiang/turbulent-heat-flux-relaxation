# long_waves: DNS against the predictions recorded beforehand

Prediction files: npz d2f5b6c9054c0356…, json 896145807459b615… (SHA-256 as recorded in data/dns_moments_manifest.json). Band 5 <= y+ <= 60.

Recorded statements that held: 7 of 11.

## Checks

| statement | met | found | outside |
|---|---|---|---|
| band rate over conventional, streamwise, prescribed profiles | yes | 0.906–1.104 (interval 0.80–1.15, n = 19) |  |
| each prescribed-profile case between its own uniform member and 1.13, within 0.03 | yes | n = 19 |  |
| band rate over conventional, streamwise, heated wall | yes | 1.022–1.069 (interval 0.95–1.16, n = 3) |  |
| band rate over conventional, streamwise, volumetric source | yes | 0.979–1.072 (interval 0.96–1.16, n = 3) |  |
| flux rebuilt from the measured drive, streamwise error, kh >= 1 | yes | 0.051–0.129 (interval 0.02–0.18, n = 10) |  |
| flux rebuilt from the measured drive, streamwise error, kh < 1 | yes | 0.068–0.224 (interval 0.03–0.30, n = 15) |  |
| wall heat flux from the coupled relaxation closure within 5% and 3 degrees | **no** | n = 3 | {'wall_dev_k0p0625': (1.058, -1.4)} |
| the solution without turbulent flux departs from the DNS as the wave lengthens | yes | {'wall_dev_k0p0625': 0.245, 'wall_dev_k0p125': 0.143, 'wall_dev_k0p25': 0.062} |  |
| REL-CONV has the smallest error of the five closures at kh >= 0.25 | **no** | 39 of 42 rows outside | {'wall_dev_k0p25|x': 'REL-CONST', 'wall_dev_k0p25|y': 'REL-CONST', 'dev1_k0p25|x': 'REL-CONST', 'dev1_k0p25|y': 'REL-CONST', 'dev1_k0p75|x': 'REL-CONST', 'dev1_k0p75|y': 'REL-CONST', 'dev1_k1|x': 'REL-CONST', 'dev1_k1|y': 'REL-CONST', 'dev2_k0p25|x': 'REL-CONST', 'dev2_k0p25|y': 'REL-CONST', 'dev2_k1|x': 'REL-CONST', 'dev2_k1|y': 'REL-CONST', 'dev3_k0p25|x': 'REL-CONST', 'dev3_k0p25|y': 'REL-CONST', 'dev3_k1|x': 'REL-CONST', 'dev3_k1|y': 'REL-CONST', 'dev4_k0p25|y': 'REL-CONST', 'dev4_k1|x': 'REL-CONST', 'dev4_k1|y': 'REL-CONST', 'dev5_k0p25|x': 'REL-CONST', 'dev5_k0p25|y': 'REL-CONST', 'dev5_k1|y': 'REL-CONST', 'dev6_k0p25|x': 'REL-CONST', 'dev6_k0p25|y': 'REL-CONST', 'dev6_k1|x': 'REL-CONST', 'dev6_k1|y': 'REL-CONST', 'dev7_k0p25|x': 'REL-CONST', 'dev7_k0p25|y': 'REL-CONST', 'dev7_k1|x': 'REL-CONST', 'dev7_k1|y': 'REL-CONST', 'dev8_k0p25|x': 'REL-CONST', 'dev8_k0p25|y': 'REL-CONST', 'dev8_k1|x': 'REL-CONST', 'dev8_k1|y': 'REL-CONST', 'src_k0p25|x': 'REL-CONST', 'src_k0p25|y': 'REL-CONST', 'src_k1|x': 'REL-CONST', 'src_k1|y': 'EDD-PRT', 'src_k2|x': 'REL-CONST'} |
| not recorded, for information: one of the two relaxation closures has the smallest error at kh >= 0.25 | **no** | 1 of 42 rows outside | {'src_k1|y': 'EDD-PRT'} |
| without advection the error is at least twice as large, kh >= 1 | **no** | 0.96–19.45 (n = 20) | {'dev3_k1|y': 0.96, 'dev7_k1|y': 1.93, 'dev8_k1|y': 1.52} |
| error of REL-CONV between its error on the uniform member and 0.35 | **no** | 9 of 42 rows outside | {'dev3_k0p25|x': (0.1501, 0.1502), 'dev3_k0p25|y': (0.3649, 0.2927), 'dev4_k0p25|y': (0.4712, 0.3149), 'dev4_k1|y': (0.4405, 0.3149), 'dev5_k1|x': (0.1944, 0.1952), 'dev7_k1|y': (0.3544, 0.3192), 'dev8_k0p25|y': (0.3589, 0.343), 'dev8_k1|y': (0.4005, 0.343), 'src_k0p25|x': (0.1207, 0.1261)} |

## Rate under modulation against the conventional rate, and the flux rebuilt from its drive

| case | kh | rate/conventional x (±) | y (±) | local ratio x, range | rebuilt error x | y | gain x | lag x (deg) |
|---|---|---|---|---|---|---|---|---|
| heated wall | 0.0625 | 1.022 (0.001) | 1.023 (0.001) | 1.00–1.04 | 0.068 | 0.092 | 0.963 | 8.8 |
| heated wall | 0.125 | 1.041 (0.002) | 1.054 (0.002) | 0.99–1.09 | 0.100 | 0.135 | 0.917 | 15.0 |
| heated wall | 0.25 | 1.069 (0.002) | 1.088 (0.004) | 0.98–1.17 | 0.135 | 0.167 | 0.828 | 24.3 |
| prescribed profile m = 1 | 0.0625 | 0.906 (0.004) | 0.909 (0.004) | 0.87–1.05 | 0.116 | 0.128 | 1.076 | 12.2 |
| prescribed profile m = 1 | 0.125 | 0.930 (0.004) | 0.960 (0.004) | 0.89–1.05 | 0.124 | 0.123 | 0.995 | 21.5 |
| prescribed profile m = 1 | 0.25 | 0.968 (0.005) | 1.065 (0.010) | 0.92–1.05 | 0.140 | 0.135 | 0.837 | 34.8 |
| prescribed profile m = 1 | 0.75 | 1.045 (0.005) | 1.132 (0.009) | 1.01–1.07 | 0.110 | 0.194 | 0.480 | 58.9 |
| prescribed profile m = 1 | 1.0 | 1.060 (0.005) | 1.107 (0.011) | 1.02–1.08 | 0.085 | 0.192 | 0.392 | 64.6 |
| prescribed profile m = 2 | 0.25 | 0.988 (0.004) | 1.082 (0.007) | 0.93–1.09 | 0.124 | 0.132 | 0.841 | 32.6 |
| prescribed profile m = 2 | 1.0 | 1.062 (0.004) | 1.131 (0.012) | 1.02–1.08 | 0.087 | 0.196 | 0.398 | 64.1 |
| prescribed profile m = 3 | 0.25 | 1.021 (0.005) | 1.113 (0.007) | 0.95–1.64 | 0.130 | 0.199 | 0.841 | 29.2 |
| prescribed profile m = 3 | 1.0 | 1.069 (0.003) | 1.181 (0.014) | 1.02–1.09 | 0.091 | 0.205 | 0.408 | 63.2 |
| prescribed profile m = 4 | 0.25 | 1.023 (0.004) | 0.898 (0.009) | -2.03–12.95 | 0.188 | 0.270 | 0.848 | 27.1 |
| prescribed profile m = 4 | 1.0 | 1.082 (0.003) | 1.113 (0.011) | 1.01–1.21 | 0.102 | 0.180 | 0.417 | 62.1 |
| prescribed profile m = 5 | 0.25 | 0.940 (0.005) | 0.837 (0.007) | -1.20–2.96 | 0.224 | 0.186 | 0.862 | 32.7 |
| prescribed profile m = 5 | 1.0 | 1.100 (0.003) | 0.905 (0.005) | 1.00–1.26 | 0.119 | 0.126 | 0.412 | 61.6 |
| prescribed profile m = 6 | 0.25 | 0.913 (0.006) | 0.862 (0.006) | -0.99–2.57 | 0.201 | 0.154 | 0.861 | 36.2 |
| prescribed profile m = 6 | 1.0 | 1.104 (0.004) | 0.883 (0.007) | 0.99–1.22 | 0.129 | 0.129 | 0.389 | 63.1 |
| prescribed profile m = 7 | 0.25 | 0.927 (0.006) | 0.888 (0.005) | -0.88–2.47 | 0.183 | 0.146 | 0.857 | 35.7 |
| prescribed profile m = 7 | 1.0 | 1.085 (0.005) | 0.891 (0.008) | 0.91–1.19 | 0.125 | 0.138 | 0.372 | 65.1 |
| prescribed profile m = 8 | 0.25 | 0.941 (0.006) | 0.915 (0.005) | -1.01–2.29 | 0.181 | 0.151 | 0.858 | 34.4 |
| prescribed profile m = 8 | 1.0 | 1.061 (0.006) | 0.907 (0.008) | 0.74–1.19 | 0.114 | 0.150 | 0.370 | 66.1 |
| volumetric source | 0.25 | 0.979 (0.002) | 1.047 (0.002) | 0.96–1.02 | 0.175 | 0.172 | 0.839 | 33.1 |
| volumetric source | 1.0 | 1.054 (0.002) | 1.088 (0.004) | 0.96–1.23 | 0.083 | 0.152 | 0.457 | 59.4 |
| volumetric source | 2.0 | 1.072 (0.002) | 0.975 (0.003) | 0.95–1.23 | 0.051 | 0.179 | 0.289 | 70.3 |

## Closures given the mean temperature: relative error, streamwise / wall-normal

| case | kh | REL-CONV | REL-CONST | ALG | GGDH-PUB | EDD-PRT |
|---|---|---|---|---|---|---|
| heated wall | 0.0625 | 0.14 / 0.13 | 0.08 / 0.05 | 0.20 / 0.14 | 0.70 / 0.23 | 1.00 / 0.26 |
| heated wall | 0.125 | 0.14 / 0.13 | 0.08 / 0.08 | 0.29 / 0.16 | 0.68 / 0.28 | 1.00 / 0.29 |
| heated wall | 0.25 | 0.15 / 0.15 | 0.09 / 0.13 | 0.43 / 0.20 | 0.66 / 0.34 | 1.00 / 0.31 |
| prescribed profile m = 1 | 0.0625 | 0.18 / 0.17 | 0.12 / 0.07 | 0.30 / 0.20 | 0.72 / 0.20 | 1.00 / 0.34 |
| prescribed profile m = 1 | 0.125 | 0.22 / 0.19 | 0.16 / 0.09 | 0.51 / 0.27 | 0.71 / 0.29 | 1.00 / 0.45 |
| prescribed profile m = 1 | 0.25 | 0.28 / 0.21 | 0.20 / 0.13 | 0.90 / 0.40 | 0.71 / 0.46 | 0.98 / 0.65 |
| prescribed profile m = 1 | 0.75 | 0.26 / 0.26 | 0.19 / 0.20 | 2.16 / 0.79 | 0.85 / 0.93 | 0.91 / 1.25 |
| prescribed profile m = 1 | 1.0 | 0.23 / 0.26 | 0.17 / 0.22 | 2.72 / 1.00 | 1.01 / 1.17 | 0.89 / 1.55 |
| prescribed profile m = 2 | 0.25 | 0.19 / 0.20 | 0.10 / 0.10 | 0.64 / 0.26 | 0.68 / 0.43 | 0.98 / 0.62 |
| prescribed profile m = 2 | 1.0 | 0.20 / 0.27 | 0.14 / 0.22 | 2.22 / 0.69 | 0.96 / 1.08 | 0.89 / 1.47 |
| prescribed profile m = 3 | 0.25 | 0.15 / 0.36 | 0.12 / 0.31 | 0.36 / 0.43 | 0.64 / 0.49 | 0.99 / 0.62 |
| prescribed profile m = 3 | 1.0 | 0.17 / 0.34 | 0.12 / 0.29 | 1.63 / 0.32 | 0.88 / 0.93 | 0.91 / 1.27 |
| prescribed profile m = 4 | 0.25 | 0.25 / 0.47 | 0.29 / 0.46 | 0.50 / 0.71 | 0.64 / 0.68 | 1.00 / 0.71 |
| prescribed profile m = 4 | 1.0 | 0.16 / 0.44 | 0.15 / 0.41 | 1.22 / 1.01 | 0.84 / 1.26 | 0.94 / 1.31 |
| prescribed profile m = 5 | 0.25 | 0.30 / 0.30 | 0.30 / 0.25 | 0.75 / 0.45 | 0.65 / 0.61 | 1.01 / 0.75 |
| prescribed profile m = 5 | 1.0 | 0.19 / 0.32 | 0.20 / 0.29 | 1.24 / 1.06 | 0.91 / 1.56 | 0.98 / 1.69 |
| prescribed profile m = 6 | 0.25 | 0.28 / 0.30 | 0.21 / 0.20 | 0.68 / 0.37 | 0.60 / 0.63 | 1.01 / 0.82 |
| prescribed profile m = 6 | 1.0 | 0.23 / 0.31 | 0.21 / 0.24 | 1.46 / 0.82 | 1.05 / 1.46 | 1.01 / 1.67 |
| prescribed profile m = 7 | 0.25 | 0.27 / 0.33 | 0.19 / 0.23 | 0.59 / 0.36 | 0.56 / 0.69 | 1.00 / 0.91 |
| prescribed profile m = 7 | 1.0 | 0.27 / 0.35 | 0.23 / 0.27 | 1.53 / 0.68 | 1.09 / 1.35 | 1.00 / 1.59 |
| prescribed profile m = 8 | 0.25 | 0.27 / 0.36 | 0.20 / 0.27 | 0.52 / 0.37 | 0.54 / 0.75 | 1.00 / 0.99 |
| prescribed profile m = 8 | 1.0 | 0.32 / 0.40 | 0.26 / 0.32 | 1.48 / 0.61 | 1.03 / 1.25 | 0.99 / 1.50 |
| volumetric source | 0.25 | 0.12 / 0.20 | 0.06 / 0.14 | 0.53 / 0.28 | 0.61 / 0.42 | 0.98 / 0.26 |
| volumetric source | 1.0 | 0.13 / 0.24 | 0.10 / 0.22 | 1.49 / 0.71 | 0.82 / 0.75 | 0.99 / 0.22 |
| volumetric source | 2.0 | 0.13 / 0.24 | 0.12 / 0.24 | 2.58 / 1.33 | 1.24 / 1.36 | 1.01 / 0.24 |

## Heated wall: wall heat flux predicted from the boundary condition, over DNS (amplitude ratio, phase difference in degrees)

| kh | DNS amplitude, phase | REL-CONV | REL-CONST | ALG | EDD-PRT | LAM | Leveque |
|---|---|---|---|---|---|---|---|
| 0.0625 | 0.0785, 18.0 | 1.058, -1.4 | 1.019, -0.5 | 1.070, -1.0 | 1.076, -0.3 | 0.755, +16.6 | 0.821, +12.0 |
| 0.125 | 0.0897, 20.2 | 1.030, -2.4 | 1.007, -0.7 | 1.049, -2.1 | 1.067, -0.8 | 0.857, +13.3 | 0.905, +9.8 |
| 0.25 | 0.1054, 22.9 | 0.996, -2.0 | 0.999, -0.2 | 1.021, -2.2 | 1.057, -0.8 | 0.938, +9.6 | 0.970, +7.1 |

Coupled solutions: error of the temperature / streamwise flux / wall-normal flux

| kh | REL-CONV | REL-CONST | ALG | EDD-PRT | LAM |
|---|---|---|---|---|---|
| 0.0625 | 0.04 / 0.12 / 0.11 | 0.02 / 0.10 / 0.04 | 0.04 / 0.19 / 0.12 | 0.05 / 1.00 / 0.14 | 0.41 / 1.00 / 1.00 |
| 0.125 | 0.03 / 0.14 / 0.12 | 0.03 / 0.11 / 0.06 | 0.04 / 0.28 / 0.13 | 0.05 / 1.00 / 0.16 | 0.33 / 1.00 / 1.00 |
| 0.25 | 0.03 / 0.15 / 0.14 | 0.04 / 0.12 / 0.11 | 0.04 / 0.42 / 0.17 | 0.05 / 1.00 / 0.19 | 0.25 / 1.00 / 1.00 |
