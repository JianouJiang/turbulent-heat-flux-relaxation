# Validation of the two shorter runs (refined grid, small box)

Differences of profiles are the largest difference over 1 <= y+ <= 170 divided by the peak of the reference. "Scatter" is the sampling scatter of the two runs combined (block bootstrap, 95% half-width for scalars, rms for profiles).

## 1. Runs

| run | grid | box (h) | averaging (h/u_tau) | blocks | CFL max | divergence max | bulk velocity | wall shear |
|---|---|---|---|---|---|---|---|---|
| refined grid | 256x288x192 | 12.57 x 6.28 | 30 | 6 | 2.68 | 7.9e-07 | 15.588 | 0.9950 |
| production grid, same cases | 192x216x160 | 12.57 x 6.28 | 80 | 16 | 2.01 | 4.8e-07 | 15.488 | 0.9992 |
| small box | 96x216x80 | 6.28 x 3.14 | 80 | 16 | 1.87 | 5.1e-07 | 15.530 | 1.0013 |
| production box sweep | 192x216x160 | 12.57 x 6.28 | 80 | 16 | 2.23 | 4.8e-07 | 15.471 | 1.0009 |

## 2. Uniform heating: velocity statistics and the uniform-heat-flux scalar

| comparison | U | uu | vv | ww | uv | T | qx | qy |
|---|---|---|---|---|---|---|---|---|
| six production runs (mean) against Kawamura | 2.3% | 9.0% | 6.3% | 12.6% | 3.5% | 0.9% | 7.5% | 1.8% |
| one production run against the mean of six (range) | 0.1-0.2% | 0.2-0.8% | 0.2-0.7% | 0.5-1.3% | 0.1-0.5% | 0.1-0.2% | 0.4-0.7% | 0.2-0.4% |
| refined grid against Kawamura | 1.6% | 6.3% | 6.1% | 9.6% | 1.3% | 11.6% | 16.5% | 14.5% |
| refined grid against the mean of six | 0.8% | 3.0% | 2.3% | 3.5% | 2.3% | 11.8% | 9.7% | 13.0% |
| production grid, same cases against Kawamura | 2.1% | 8.8% | 6.5% | 12.2% | 3.4% | 1.0% | 7.4% | 2.2% |
| production grid, same cases against the mean of six | 0.2% | 0.3% | 0.4% | 0.5% | 0.4% | 0.1% | 0.3% | 0.4% |
| small box against Kawamura | 2.2% | 6.1% | 4.5% | 9.5% | 3.0% | 0.7% | 4.9% | 1.7% |
| small box against the mean of six | 0.4% | 3.1% | 1.8% | 3.1% | 0.5% | 0.2% | 2.8% | 0.5% |
| production box sweep against Kawamura | 2.4% | 8.9% | 6.2% | 13.2% | 3.5% | 0.9% | 7.4% | 1.7% |
| production box sweep against the mean of six | 0.1% | 0.2% | 0.4% | 0.8% | 0.1% | 0.0% | 0.3% | 0.1% |
| refined grid against production grid | 0.8% | 2.7% | 2.1% | 3.2% | 2.2% | 11.9% | 9.8% | 12.6% |

| run | against Lee & Moser: uu | vv | ww | dissipation rate (source) | uniform-heat-flux scalar, first block over last | r_x<uu>/eps, 5<=y+<=30 | band rate x, y | budget residual / removal, F1 (x, y) |
|---|---|---|---|---|---|---|---|---|
| refined grid | 2.5% | 2.9% | 1.9% | 0.9% (own) | 0.763 | 2.165-2.332 | 6.544, 11.603 | 0.38%, 0.19% |
| production grid, same cases | 5.0% | 2.2% | 3.1% | 0.0% (Lee & Moser (2015), Re_tau = 180) | 0.957 | 2.230-2.325 | 6.756, 11.901 | 0.67%, 0.35% |
| small box | 2.3% | 2.0% | 1.4% | 1.9% (own) | 0.958 | 2.176-2.330 | 6.568, 11.546 | 0.67%, 0.35% |
| production box sweep | 5.1% | 2.3% | 3.7% | 0.0% (Lee & Moser (2015), Re_tau = 180) | 0.961 | 2.231-2.330 | 6.756, 11.868 | 0.67%, 0.35% |

## 3. The heated wall at twelve wavenumbers, refined grid against production grid

Uniform wall heat flux, refined over production: 0.9893.

| kh | wall heat flux amplitude ratio (scatter) | phase difference, deg (scatter) | <u theta> difference (scatter) | <v theta> difference (scatter) | rate/conventional x: fine, base (scatter) | y: fine, base (scatter) | budget residual fine x, y |
|---|---|---|---|---|---|---|---|
| 0.5 | 0.9961 (0.0028) | +0.20 (0.11) | 0.018 (0.008) | 0.027 (0.012) | 1.104, 1.110 (0.009) | 1.072, 1.074 (0.011) | 0.53%, 0.26% |
| 1.0 | 0.9978 (0.0024) | +0.16 (0.06) | 0.017 (0.007) | 0.036 (0.013) | 1.127, 1.133 (0.007) | 0.949, 0.962 (0.011) | 0.70%, 0.37% |
| 1.5 | 0.9986 (0.0023) | +0.12 (0.04) | 0.017 (0.007) | 0.044 (0.013) | 1.111, 1.119 (0.005) | 0.837, 0.857 (0.010) | 0.90%, 0.48% |
| 2.0 | 0.9990 (0.0023) | +0.09 (0.03) | 0.018 (0.007) | 0.051 (0.014) | 1.075, 1.086 (0.005) | 0.747, 0.771 (0.010) | 1.14%, 0.61% |
| 2.5 | 0.9992 (0.0023) | +0.06 (0.02) | 0.018 (0.007) | 0.057 (0.013) | 1.027, 1.041 (0.005) | 0.675, 0.700 (0.009) | 1.41%, 0.74% |
| 3.0 | 0.9992 (0.0023) | +0.05 (0.01) | 0.018 (0.007) | 0.061 (0.013) | 0.974, 0.990 (0.005) | 0.616, 0.641 (0.008) | 1.70%, 0.88% |
| 3.5 | 0.9992 (0.0023) | +0.03 (0.01) | 0.018 (0.007) | 0.065 (0.014) | 0.919, 0.936 (0.006) | 0.566, 0.591 (0.007) | 2.00%, 1.02% |
| 4.0 | 0.9991 (0.0023) | +0.02 (0.01) | 0.018 (0.007) | 0.067 (0.013) | 0.862, 0.880 (0.008) | 0.523, 0.547 (0.007) | 2.31%, 1.15% |
| 4.5 | 0.9991 (0.0023) | +0.02 (0.01) | 0.017 (0.007) | 0.069 (0.013) | 0.806, 0.826 (0.009) | 0.485, 0.509 (0.007) | 2.61%, 1.28% |
| 5.0 | 0.9991 (0.0024) | +0.01 (0.00) | 0.017 (0.007) | 0.071 (0.014) | 0.752, 0.772 (0.010) | 0.451, 0.474 (0.007) | 2.91%, 1.41% |
| 5.5 | 0.9990 (0.0024) | +0.01 (0.00) | 0.016 (0.007) | 0.072 (0.014) | 0.698, 0.720 (0.011) | 0.421, 0.443 (0.006) | 3.21%, 1.53% |
| 6.0 | 0.9990 (0.0024) | +0.00 (0.00) | 0.016 (0.007) | 0.073 (0.014) | 0.647, 0.670 (0.011) | 0.393, 0.414 (0.006) | 3.49%, 1.65% |

Removal rates themselves (not divided by the conventional rate), refined over production grid: kh 0.5: x 0.949, y 0.973; kh 1.0: x 0.945, y 0.960; kh 1.5: x 0.941, y 0.951; kh 2.0: x 0.937, y 0.944; kh 2.5: x 0.933, y 0.940; kh 3.0: x 0.930, y 0.936; kh 3.5: x 0.927, y 0.934; kh 4.0: x 0.925, y 0.933; kh 4.5: x 0.921, y 0.932; kh 5.0: x 0.918, y 0.931; kh 5.5: x 0.915, y 0.929; kh 6.0: x 0.911, y 0.928.

Uniform-heat-flux scalar of the refined run: its mean was still rising during the averaging (15 h/u_tau of spin-up; first block over last 0.763). Against the stationary scalar of the earlier refined-grid run (T, <u theta>, <v theta>): mean of the run 12.9%, 13.2%, 13.8%; last block 4.4%, 3.7%, 5.1%; extrapolated with one decay time (fitted 12.0 h/u_tau) 1.1%, 2.1%, 2.0%. Its removal rate is not affected: band rate x, y 6.544, 11.603 against 6.541, 11.516 in the stationary run on the same grid (production grid: 6.745, 11.688).

## 4. Small box against production box

Uniform members, small box against production box (difference, amplitude ratio): F1_A: <u theta> 0.022, 1.021; <v theta> 0.002, 1.000; ref1: <u theta> 0.009, 1.007; <v theta> 0.009, 1.008; ref6: <u theta> 0.011, 1.010; <v theta> 0.003, 1.002; wall_ref: <u theta> 0.022, 1.019; <v theta> 0.006, 1.006.

| case | kh | wavelength / small box | <u theta> difference (scatter) | amplitude, phase | <v theta> difference (scatter) | amplitude, phase | rate/conventional x: small, large (scatter) | y: small, large (scatter) | rebuilt error x: small, large | y: small, large |
|---|---|---|---|---|---|---|---|---|---|---|
| dev1 | 0.5 | 2.0 | 0.010 (0.018) | 1.006, -0.2 | 0.008 (0.014) | 0.999, -0.4 | 1.038, 1.023 (0.020) | 1.154, 1.141 (0.021) | 0.139, 0.140 | 0.184, 0.181 |
| dev1 | 1.0 | 1.0 | 0.014 (0.015) | 1.011, -0.4 | 0.007 (0.013) | 0.999, -0.3 | 1.080, 1.062 (0.015) | 1.124, 1.109 (0.019) | 0.088, 0.088 | 0.195, 0.191 |
| dev1 | 2.0 | 0.5 | 0.021 (0.012) | 1.018, -0.5 | 0.013 (0.013) | 0.998, -0.7 | 1.067, 1.056 (0.010) | 1.003, 1.000 (0.017) | 0.032, 0.032 | 0.157, 0.156 |
| dev6 | 0.5 | 2.0 | 0.022 (0.014) | 0.996, -0.2 | 0.008 (0.012) | 0.999, -0.4 | 1.023, 1.009 (0.018) | 0.906, 0.897 (0.015) | 0.175, 0.174 | 0.124, 0.132 |
| dev6 | 1.0 | 1.0 | 0.032 (0.015) | 1.020, -0.3 | 0.007 (0.011) | 0.998, -0.1 | 1.111, 1.103 (0.012) | 0.897, 0.882 (0.013) | 0.130, 0.133 | 0.128, 0.130 |
| dev6 | 2.0 | 0.5 | 0.028 (0.013) | 1.024, -0.6 | 0.009 (0.012) | 0.998, -0.3 | 1.124, 1.120 (0.009) | 0.758, 0.759 (0.010) | 0.056, 0.057 | 0.126, 0.125 |
| wall_dev | 0.5 | 2.0 | 0.019 (0.011) | 1.018, -0.0 | 0.007 (0.012) | 0.995, -0.1 | 1.112, 1.109 (0.007) | 1.077, 1.077 (0.007) | 0.150, 0.154 | 0.174, 0.177 |
| wall_dev | 1.0 | 1.0 | 0.019 (0.010) | 1.017, -0.1 | 0.011 (0.014) | 0.996, -0.3 | 1.131, 1.132 (0.008) | 0.960, 0.964 (0.006) | 0.143, 0.145 | 0.223, 0.220 |
| wall_dev | 2.0 | 0.5 | 0.017 (0.010) | 1.015, -0.1 | 0.021 (0.016) | 0.990, -0.8 | 1.076, 1.086 (0.006) | 0.763, 0.773 (0.005) | 0.172, 0.168 | 0.319, 0.317 |

Heated wall, wall heat flux, small box over production box:

| kh | amplitude ratio (scatter) | phase difference, deg (scatter) |
|---|---|---|
| 0.5 | 0.9986 (0.0033) | +0.03 (0.11) |
| 1.0 | 0.9991 (0.0022) | +0.06 (0.09) |
| 2.0 | 0.9999 (0.0019) | +0.05 (0.04) |

Spread over the six production realizations at kh = 2 (same quantities):

| case | rate/conventional x | y | rebuilt error x | y | <u theta> pairwise difference (min, median, max) | <v theta> pairwise | small box against each R: <u theta> | <v theta> | production-box sweep against each R: <u theta> | <v theta> |
|---|---|---|---|---|---|---|---|---|---|---|
| dev1_k2 | 1.054-1.059 | 0.995-1.009 | 0.031-0.032 | 0.155-0.157 | 0.002, 0.007, 0.014 | 0.003, 0.008, 0.014 | 0.016-0.029 | 0.009-0.016 | 0.001-0.009 | 0.004-0.009 |
| dev6_k2 | 1.119-1.122 | 0.758-0.766 | 0.056-0.057 | 0.124-0.127 | 0.003, 0.008, 0.017 | 0.002, 0.007, 0.012 | 0.020-0.036 | 0.006-0.011 | 0.003-0.009 | 0.004-0.008 |
| wall_dev_k2 | 1.083-1.086 | 0.768-0.776 | 0.167-0.170 | 0.315-0.317 | 0.003, 0.005, 0.010 | 0.004, 0.011, 0.024 | 0.014-0.022 | 0.014-0.031 | 0.002-0.006 | 0.006-0.014 |

Budget residual over removal (x, y), small box: F1_A 0.67%, 0.35%; wall_ref 0.65%, 0.34%; dev1_k0p5 0.57%, 0.31%; dev1_k1 0.65%, 0.35%; dev1_k2 0.70%, 0.38%; dev6_k0p5 0.52%, 0.51%; dev6_k1 0.57%, 0.57%; dev6_k2 0.57%, 0.71%; wall_dev_k0p5 0.94%, 0.47%; wall_dev_k1 1.23%, 0.65%; wall_dev_k2 1.99%, 1.08%
