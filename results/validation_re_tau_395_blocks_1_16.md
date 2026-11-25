# Validation of re_tau_395_blocks_1_16 (Re_tau = 395), uniform members

Grid 216 x 360 x 180; 800 samples in 16 blocks, 36.0 h/u_tau; bulk velocity 17.381, centreline 19.94, wall shear 0.9982.

## 1. Velocity: largest difference over 1 <= y+ <= 0.95 Re_tau, divided by the peak of the reference

| comparison | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present against Moser et al. (1999) | 1.2% | 5.2% | 3.0% | 3.3% | 1.6% |
| present against Kawamura | 2.2% | 6.4% | 4.7% | 3.3% | 1.4% |
| Kawamura against Moser et al. (1999) | 1.3% | 2.6% | 5.7% | 2.0% | 2.3% |

Dissipation rate of k (own) against Kawamura: 1.9% of the peak.

| peak | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present | 19.941 | 7.131 | 0.979 | 1.711 | 0.830 |
| moser1999 | 20.133 | 7.502 | 0.995 | 1.662 | 0.837 |
| kawamura | 20.393 | 7.622 | 1.014 | 1.677 | 0.829 |

## 2. Uniform-heat-flux scalar against Kawamura (Pr = 0.71)

Bulk temperature by block: 8.68, 9.52, 10.26, 10.90, 11.43, 11.89, 12.29, 12.63, 12.93, 13.21, 13.45, 13.58, 13.77, 13.91, 14.06, 14.15 (first over last 0.613); fitted decay time 16.2 h/u_tau.

| estimate | T | qx | qy | peaks |
|---|---|---|---|---|
| run mean | 17.4% | 21.2% | 17.3% | 14.23, 4.84, 0.70 |
| last block | 4.6% | 9.3% | 5.6% | 16.44, 5.58, 0.81 |
| stationary state from the fit | 1.4% | 4.9% | 1.3% | 17.38, 5.85, 0.85 |
| Kawamura | | | | 17.22, 6.14, 0.85 |

Stationary fit over Kawamura at y+ = 5, 10, 15, 20, 30, 40, 60, 100, 150:

- T: 1.007, 1.003, 1.003, 1.004, 1.009, 1.013, 1.015, 1.016, 1.015
- qx: 0.974, 0.953, 0.952, 0.960, 0.981, 0.995, 1.001, 1.005, 0.983
- qy: 1.067, 1.026, 1.005, 0.998, 0.998, 1.002, 1.008, 1.012, 1.015

## 3. Removal rates of the uniform-heat-flux scalar (dissipation rate: own)

| y+ | 5 | 10 | 15 | 20 | 30 | 40 | 60 | 100 | 150 |
|---|---|---|---|---|---|---|---|---|---|
| r_x <uu>/eps, present | 2.27 | 2.21 | 2.26 | 2.32 | 2.46 | 2.61 | 2.89 | 3.32 | 3.52 |
| first half of the blocks | 2.27 | 2.21 | 2.26 | 2.33 | 2.48 | 2.64 | 2.91 | 3.26 | 3.34 |
| second half | 2.27 | 2.20 | 2.23 | 2.28 | 2.40 | 2.53 | 2.77 | 3.12 | 3.42 |
| Kawamura, Re_tau = 395 | 2.28 | 2.17 | 2.20 | 2.26 | 2.41 | 2.57 | 2.84 | 3.10 | 3.21 |
| Re_tau = 180, six runs | 2.32–2.33 | 2.24–2.27 | 2.21–2.24 | 2.22–2.24 | 2.28–2.29 | 2.36–2.38 | 2.55–2.58 | 2.78–2.81 | 2.41–2.48 |
| r_y nu_t/<vv>, present | 2.51 | 0.95 | 0.71 | 0.68 | 0.80 | 0.93 | 1.04 | 0.96 | 0.88 |
| first half of the blocks | 2.51 | 0.96 | 0.72 | 0.69 | 0.79 | 0.93 | 1.01 | 0.93 | 0.90 |
| second half | 2.50 | 0.95 | 0.71 | 0.68 | 0.80 | 0.93 | 1.05 | 0.96 | 0.86 |
| Kawamura, Re_tau = 395 | 2.49 | 0.91 | 0.67 | 0.65 | 0.79 | 0.95 | 1.02 | 0.88 | 0.77 |
| Re_tau = 180, six runs | 2.69–2.73 | 0.97–0.98 | 0.70–0.70 | 0.65–0.66 | 0.77–0.78 | 0.92–0.93 | 1.07–1.08 | 1.01–1.04 | 0.98–1.04 |

## 4. Uniform members: stationarity (|mean|, first block over last; min over max) and budget residual over removal (x, y)

F1: 0.613, 0.613; ref1_2: 1.000, 1.000; wall_ref: 1.002, 0.990

F1_A: 0.46%, 0.22%; F1_B: 0.46%, 0.22%; ref1: 0.28%, 0.21%; ref2: 0.29%, 0.21%; wall_ref: 0.45%, 0.22%
