# Validation of re_tau_395_blocks_25_28 (Re_tau = 395), uniform members

Grid 216 x 360 x 180; 200 samples in 4 blocks, 9.0 h/u_tau; bulk velocity 17.382, centreline 19.92, wall shear 0.9951.

## 1. Velocity: largest difference over 1 <= y+ <= 0.95 Re_tau, divided by the peak of the reference

| comparison | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present against Moser et al. (1999) | 1.4% | 5.3% | 3.0% | 3.8% | 1.6% |
| present against Kawamura | 2.4% | 6.6% | 5.0% | 2.2% | 1.2% |
| Kawamura against Moser et al. (1999) | 1.3% | 2.6% | 5.7% | 2.0% | 2.3% |

Dissipation rate of k (own) against Kawamura: 2.2% of the peak.

| peak | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present | 19.923 | 7.118 | 0.964 | 1.666 | 0.827 |
| moser1999 | 20.133 | 7.502 | 0.995 | 1.662 | 0.837 |
| kawamura | 20.393 | 7.622 | 1.014 | 1.677 | 0.829 |

## 2. Uniform-heat-flux scalar against Kawamura (Pr = 0.71)

Bulk temperature by block: 14.57, 14.61, 14.65, 14.66 (first over last 0.994); fitted decay time 39.8 h/u_tau.

| estimate | T | qx | qy | peaks |
|---|---|---|---|---|
| run mean | 1.6% | 5.1% | 1.9% | 16.94, 5.84, 0.84 |
| last block | 2.0% | 4.5% | 3.4% | 16.87, 6.04, 0.83 |
| stationary state from the fit | 5.5% | 39.4% | 13.6% | 16.92, 7.34, 0.80 |
| Kawamura | | | | 17.22, 6.14, 0.85 |

Stationary fit over Kawamura at y+ = 5, 10, 15, 20, 30, 40, 60, 100, 150:

- T: 1.004, 1.016, 1.026, 1.030, 1.037, 1.046, 1.061, 1.065, 1.058
- qx: 0.989, 1.060, 1.140, 1.253, 1.493, 1.648, 1.747, 2.151, 2.673
- qy: 0.840, 0.915, 0.955, 0.967, 0.949, 0.940, 0.895, 0.855, 0.823

## 3. Removal rates of the uniform-heat-flux scalar (dissipation rate: own)

| y+ | 5 | 10 | 15 | 20 | 30 | 40 | 60 | 100 | 150 |
|---|---|---|---|---|---|---|---|---|---|
| r_x <uu>/eps, present | 2.27 | 2.20 | 2.23 | 2.29 | 2.40 | 2.53 | 2.76 | 3.09 | 3.27 |
| first half of the blocks | 2.27 | 2.20 | 2.23 | 2.29 | 2.41 | 2.54 | 2.79 | 3.23 | 3.51 |
| second half | 2.27 | 2.20 | 2.23 | 2.29 | 2.40 | 2.53 | 2.73 | 2.98 | 3.07 |
| Kawamura, Re_tau = 395 | 2.28 | 2.17 | 2.20 | 2.26 | 2.41 | 2.57 | 2.84 | 3.10 | 3.21 |
| Re_tau = 180, six runs | 2.32–2.33 | 2.24–2.27 | 2.21–2.24 | 2.22–2.24 | 2.28–2.29 | 2.36–2.38 | 2.55–2.58 | 2.78–2.81 | 2.41–2.48 |
| r_y nu_t/<vv>, present | 2.53 | 0.97 | 0.72 | 0.69 | 0.80 | 0.93 | 1.03 | 0.92 | 0.88 |
| first half of the blocks | 2.51 | 0.96 | 0.71 | 0.69 | 0.80 | 0.93 | 1.05 | 0.92 | 0.85 |
| second half | 2.54 | 0.98 | 0.72 | 0.70 | 0.81 | 0.93 | 1.01 | 0.93 | 0.91 |
| Kawamura, Re_tau = 395 | 2.49 | 0.91 | 0.67 | 0.65 | 0.79 | 0.95 | 1.02 | 0.88 | 0.77 |
| Re_tau = 180, six runs | 2.69–2.73 | 0.97–0.98 | 0.70–0.70 | 0.65–0.66 | 0.77–0.78 | 0.92–0.93 | 1.07–1.08 | 1.01–1.04 | 0.98–1.04 |

## 4. Uniform members: stationarity (|mean|, first block over last; min over max) and budget residual over removal (x, y)

F1: 0.994, 0.994; ref1_2: 1.000, 1.000; wall_ref: 1.005, 0.989

F1_A: 0.46%, 0.22%; F1_B: 0.46%, 0.22%; ref1: 0.28%, 0.21%; ref2: 0.29%, 0.21%; wall_ref: 0.45%, 0.22%
