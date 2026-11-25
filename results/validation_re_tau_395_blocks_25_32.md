# Validation of re_tau_395_blocks_25_32 (Re_tau = 395), uniform members

Grid 216 x 360 x 180; 400 samples in 8 blocks, 18.0 h/u_tau; bulk velocity 17.372, centreline 19.94, wall shear 0.9962.

## 1. Velocity: largest difference over 1 <= y+ <= 0.95 Re_tau, divided by the peak of the reference

| comparison | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present against Moser et al. (1999) | 1.4% | 5.0% | 3.3% | 4.8% | 1.4% |
| present against Kawamura | 2.3% | 6.2% | 5.4% | 3.1% | 1.4% |
| Kawamura against Moser et al. (1999) | 1.3% | 2.6% | 5.7% | 2.0% | 2.3% |

Dissipation rate of k (own) against Kawamura: 2.0% of the peak.

| peak | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present | 19.937 | 7.147 | 0.962 | 1.679 | 0.829 |
| moser1999 | 20.133 | 7.502 | 0.995 | 1.662 | 0.837 |
| kawamura | 20.393 | 7.622 | 1.014 | 1.677 | 0.829 |

## 2. Uniform-heat-flux scalar against Kawamura (Pr = 0.71)

Bulk temperature by block: 14.57, 14.61, 14.65, 14.66, 14.68, 14.69, 14.73, 14.77 (first over last 0.987); fitted decay time 4.0 h/u_tau.

| estimate | T | qx | qy | peaks |
|---|---|---|---|---|
| run mean | 1.3% | 4.5% | 1.6% | 17.00, 5.88, 0.84 |
| last block | 0.6% | 5.1% | 3.9% | 17.18, 5.83, 0.85 |
| stationary state from the fit | 1.0% | 3.8% | 1.5% | 17.05, 5.92, 0.84 |
| Kawamura | | | | 17.22, 6.14, 0.85 |

Stationary fit over Kawamura at y+ = 5, 10, 15, 20, 30, 40, 60, 100, 150:

- T: 0.993, 0.990, 0.990, 0.992, 0.995, 0.998, 1.001, 1.002, 0.999
- qx: 0.985, 0.964, 0.963, 0.974, 1.004, 1.028, 1.060, 1.103, 1.133
- qy: 1.043, 1.006, 0.988, 0.983, 0.985, 0.988, 0.991, 0.995, 0.999

## 3. Removal rates of the uniform-heat-flux scalar (dissipation rate: own)

| y+ | 5 | 10 | 15 | 20 | 30 | 40 | 60 | 100 | 150 |
|---|---|---|---|---|---|---|---|---|---|
| r_x <uu>/eps, present | 2.27 | 2.20 | 2.23 | 2.28 | 2.39 | 2.52 | 2.75 | 3.07 | 3.29 |
| first half of the blocks | 2.27 | 2.20 | 2.23 | 2.29 | 2.40 | 2.53 | 2.76 | 3.09 | 3.27 |
| second half | 2.27 | 2.20 | 2.23 | 2.28 | 2.38 | 2.51 | 2.74 | 3.05 | 3.32 |
| Kawamura, Re_tau = 395 | 2.28 | 2.17 | 2.20 | 2.26 | 2.41 | 2.57 | 2.84 | 3.10 | 3.21 |
| Re_tau = 180, six runs | 2.32–2.33 | 2.24–2.27 | 2.21–2.24 | 2.22–2.24 | 2.28–2.29 | 2.36–2.38 | 2.55–2.58 | 2.78–2.81 | 2.41–2.48 |
| r_y nu_t/<vv>, present | 2.54 | 0.97 | 0.72 | 0.69 | 0.80 | 0.93 | 1.03 | 0.93 | 0.90 |
| first half of the blocks | 2.53 | 0.97 | 0.72 | 0.69 | 0.80 | 0.93 | 1.03 | 0.92 | 0.88 |
| second half | 2.55 | 0.97 | 0.72 | 0.69 | 0.79 | 0.93 | 1.03 | 0.94 | 0.92 |
| Kawamura, Re_tau = 395 | 2.49 | 0.91 | 0.67 | 0.65 | 0.79 | 0.95 | 1.02 | 0.88 | 0.77 |
| Re_tau = 180, six runs | 2.69–2.73 | 0.97–0.98 | 0.70–0.70 | 0.65–0.66 | 0.77–0.78 | 0.92–0.93 | 1.07–1.08 | 1.01–1.04 | 0.98–1.04 |

## 4. Uniform members: stationarity (|mean|, first block over last; min over max) and budget residual over removal (x, y)

F1: 0.987, 0.987; ref1_2: 1.000, 1.000; wall_ref: 0.992, 0.986

F1_A: 0.46%, 0.22%; F1_B: 0.46%, 0.22%; ref1: 0.29%, 0.21%; ref2: 0.29%, 0.21%; wall_ref: 0.45%, 0.22%
