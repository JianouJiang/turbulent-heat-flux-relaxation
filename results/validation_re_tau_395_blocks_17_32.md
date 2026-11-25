# Validation of re_tau_395_blocks_17_32 (Re_tau = 395), uniform members

Grid 216 x 360 x 180; 800 samples in 16 blocks, 36.0 h/u_tau; bulk velocity 17.380, centreline 19.96, wall shear 0.9992.

## 1. Velocity: largest difference over 1 <= y+ <= 0.95 Re_tau, divided by the peak of the reference

| comparison | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present against Moser et al. (1999) | 1.3% | 4.3% | 2.7% | 3.3% | 1.6% |
| present against Kawamura | 2.1% | 5.4% | 4.9% | 2.0% | 1.6% |
| Kawamura against Moser et al. (1999) | 1.3% | 2.6% | 5.7% | 2.0% | 2.3% |

Dissipation rate of k (own) against Kawamura: 2.0% of the peak.

| peak | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present | 19.965 | 7.206 | 0.974 | 1.686 | 0.832 |
| moser1999 | 20.133 | 7.502 | 0.995 | 1.662 | 0.837 |
| kawamura | 20.393 | 7.622 | 1.014 | 1.677 | 0.829 |

## 2. Uniform-heat-flux scalar against Kawamura (Pr = 0.71)

Bulk temperature by block: 14.25, 14.36, 14.44, 14.50, 14.51, 14.54, 14.64, 14.63, 14.57, 14.61, 14.65, 14.66, 14.68, 14.69, 14.73, 14.77 (first over last 0.965); fitted decay time 4.0 h/u_tau.

| estimate | T | qx | qy | peaks |
|---|---|---|---|---|
| run mean | 2.0% | 4.6% | 2.0% | 16.88, 5.87, 0.84 |
| last block | 0.6% | 5.1% | 3.9% | 17.18, 5.83, 0.85 |
| stationary state from the fit | 1.6% | 4.2% | 1.9% | 16.95, 5.89, 0.84 |
| Kawamura | | | | 17.22, 6.14, 0.85 |

Stationary fit over Kawamura at y+ = 5, 10, 15, 20, 30, 40, 60, 100, 150:

- T: 0.989, 0.985, 0.985, 0.987, 0.991, 0.994, 0.996, 0.997, 0.994
- qx: 0.978, 0.958, 0.959, 0.968, 0.991, 1.007, 1.025, 1.046, 1.063
- qy: 1.041, 1.003, 0.984, 0.978, 0.981, 0.984, 0.988, 0.992, 0.996

## 3. Removal rates of the uniform-heat-flux scalar (dissipation rate: own)

| y+ | 5 | 10 | 15 | 20 | 30 | 40 | 60 | 100 | 150 |
|---|---|---|---|---|---|---|---|---|---|
| r_x <uu>/eps, present | 2.27 | 2.20 | 2.23 | 2.28 | 2.40 | 2.53 | 2.76 | 3.08 | 3.34 |
| first half of the blocks | 2.28 | 2.20 | 2.23 | 2.29 | 2.41 | 2.53 | 2.76 | 3.09 | 3.36 |
| second half | 2.27 | 2.20 | 2.23 | 2.28 | 2.39 | 2.52 | 2.75 | 3.07 | 3.29 |
| Kawamura, Re_tau = 395 | 2.28 | 2.17 | 2.20 | 2.26 | 2.41 | 2.57 | 2.84 | 3.10 | 3.21 |
| Re_tau = 180, six runs | 2.32–2.33 | 2.24–2.27 | 2.21–2.24 | 2.22–2.24 | 2.28–2.29 | 2.36–2.38 | 2.55–2.58 | 2.78–2.81 | 2.41–2.48 |
| r_y nu_t/<vv>, present | 2.52 | 0.96 | 0.72 | 0.69 | 0.80 | 0.93 | 1.03 | 0.94 | 0.90 |
| first half of the blocks | 2.50 | 0.95 | 0.71 | 0.68 | 0.80 | 0.94 | 1.03 | 0.95 | 0.90 |
| second half | 2.54 | 0.97 | 0.72 | 0.69 | 0.80 | 0.93 | 1.03 | 0.93 | 0.90 |
| Kawamura, Re_tau = 395 | 2.49 | 0.91 | 0.67 | 0.65 | 0.79 | 0.95 | 1.02 | 0.88 | 0.77 |
| Re_tau = 180, six runs | 2.69–2.73 | 0.97–0.98 | 0.70–0.70 | 0.65–0.66 | 0.77–0.78 | 0.92–0.93 | 1.07–1.08 | 1.01–1.04 | 0.98–1.04 |

## 4. Uniform members: stationarity (|mean|, first block over last; min over max) and budget residual over removal (x, y)

F1: 0.965, 0.965; ref1_2: 1.000, 1.000; wall_ref: 0.994, 0.986

F1_A: 0.46%, 0.22%; F1_B: 0.47%, 0.22%; ref1: 0.28%, 0.21%; ref2: 0.29%, 0.21%; wall_ref: 0.45%, 0.22%
