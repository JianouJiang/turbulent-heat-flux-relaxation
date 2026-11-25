# Validation of re_tau_395 (Re_tau = 395), uniform members

Grid 216 x 360 x 180; 1600 samples in 32 blocks, 72.0 h/u_tau; bulk velocity 17.380, centreline 19.95, wall shear 0.9987.

## 1. Velocity: largest difference over 1 <= y+ <= 0.95 Re_tau, divided by the peak of the reference

| comparison | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present against Moser et al. (1999) | 1.3% | 4.7% | 2.8% | 3.3% | 1.6% |
| present against Kawamura | 2.2% | 5.9% | 4.8% | 2.5% | 1.5% |
| Kawamura against Moser et al. (1999) | 1.3% | 2.6% | 5.7% | 2.0% | 2.3% |

Dissipation rate of k (own) against Kawamura: 2.0% of the peak.

| peak | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present | 19.953 | 7.168 | 0.976 | 1.699 | 0.831 |
| moser1999 | 20.133 | 7.502 | 0.995 | 1.662 | 0.837 |
| kawamura | 20.393 | 7.622 | 1.014 | 1.677 | 0.829 |

## 2. Uniform-heat-flux scalar against Kawamura (Pr = 0.71)

Bulk temperature by block: 8.68, 9.52, 10.26, 10.90, 11.43, 11.89, 12.29, 12.63, 12.93, 13.21, 13.45, 13.58, 13.77, 13.91, 14.06, 14.15, 14.25, 14.36, 14.44, 14.50, 14.51, 14.54, 14.64, 14.63, 14.57, 14.61, 14.65, 14.66, 14.68, 14.69, 14.73, 14.77 (first over last 0.587); fitted decay time 16.5 h/u_tau.

| estimate | T | qx | qy | peaks |
|---|---|---|---|---|
| run mean | 9.7% | 12.8% | 9.6% | 15.55, 5.36, 0.77 |
| last block | 0.6% | 5.1% | 3.9% | 17.18, 5.83, 0.85 |
| stationary state from the fit | 1.1% | 3.2% | 1.2% | 17.27, 5.95, 0.85 |
| Kawamura | | | | 17.22, 6.14, 0.85 |

Stationary fit over Kawamura at y+ = 5, 10, 15, 20, 30, 40, 60, 100, 150:

- T: 1.007, 1.003, 1.002, 1.004, 1.008, 1.010, 1.012, 1.013, 1.011
- qx: 0.991, 0.970, 0.969, 0.977, 0.999, 1.015, 1.030, 1.050, 1.062
- qy: 1.064, 1.025, 1.004, 0.998, 0.999, 1.002, 1.007, 1.011, 1.015

## 3. Removal rates of the uniform-heat-flux scalar (dissipation rate: own)

| y+ | 5 | 10 | 15 | 20 | 30 | 40 | 60 | 100 | 150 |
|---|---|---|---|---|---|---|---|---|---|
| r_x <uu>/eps, present | 2.27 | 2.20 | 2.24 | 2.30 | 2.42 | 2.56 | 2.81 | 3.18 | 3.42 |
| first half of the blocks | 2.27 | 2.21 | 2.26 | 2.32 | 2.46 | 2.61 | 2.89 | 3.32 | 3.52 |
| second half | 2.27 | 2.20 | 2.23 | 2.28 | 2.40 | 2.53 | 2.76 | 3.08 | 3.34 |
| Kawamura, Re_tau = 395 | 2.28 | 2.17 | 2.20 | 2.26 | 2.41 | 2.57 | 2.84 | 3.10 | 3.21 |
| Re_tau = 180, six runs | 2.32–2.33 | 2.24–2.27 | 2.21–2.24 | 2.22–2.24 | 2.28–2.29 | 2.36–2.38 | 2.55–2.58 | 2.78–2.81 | 2.41–2.48 |
| r_y nu_t/<vv>, present | 2.51 | 0.96 | 0.71 | 0.68 | 0.80 | 0.93 | 1.03 | 0.95 | 0.88 |
| first half of the blocks | 2.51 | 0.95 | 0.71 | 0.68 | 0.80 | 0.93 | 1.04 | 0.96 | 0.88 |
| second half | 2.52 | 0.96 | 0.72 | 0.69 | 0.80 | 0.93 | 1.03 | 0.94 | 0.90 |
| Kawamura, Re_tau = 395 | 2.49 | 0.91 | 0.67 | 0.65 | 0.79 | 0.95 | 1.02 | 0.88 | 0.77 |
| Re_tau = 180, six runs | 2.69–2.73 | 0.97–0.98 | 0.70–0.70 | 0.65–0.66 | 0.77–0.78 | 0.92–0.93 | 1.07–1.08 | 1.01–1.04 | 0.98–1.04 |

## 4. Uniform members: stationarity (|mean|, first block over last; min over max) and budget residual over removal (x, y)

F1: 0.588, 0.588; ref1_2: 1.000, 1.000; wall_ref: 0.993, 0.986

F1_A: 0.46%, 0.22%; F1_B: 0.47%, 0.22%; ref1: 0.28%, 0.21%; ref2: 0.29%, 0.21%; wall_ref: 0.45%, 0.22%
