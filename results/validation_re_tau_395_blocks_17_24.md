# Validation of re_tau_395_blocks_17_24 (Re_tau = 395), uniform members

Grid 216 x 360 x 180; 400 samples in 8 blocks, 18.0 h/u_tau; bulk velocity 17.388, centreline 19.99, wall shear 1.0022.

## 1. Velocity: largest difference over 1 <= y+ <= 0.95 Re_tau, divided by the peak of the reference

| comparison | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present against Moser et al. (1999) | 1.2% | 3.6% | 2.7% | 3.9% | 1.7% |
| present against Kawamura | 2.0% | 4.7% | 5.2% | 2.8% | 1.7% |
| Kawamura against Moser et al. (1999) | 1.3% | 2.6% | 5.7% | 2.0% | 2.3% |

Dissipation rate of k (own) against Kawamura: 2.0% of the peak.

| peak | U | uu | vv | ww | uv |
|---|---|---|---|---|---|
| present | 19.992 | 7.264 | 0.985 | 1.692 | 0.835 |
| moser1999 | 20.133 | 7.502 | 0.995 | 1.662 | 0.837 |
| kawamura | 20.393 | 7.622 | 1.014 | 1.677 | 0.829 |

## 2. Uniform-heat-flux scalar against Kawamura (Pr = 0.71)

Bulk temperature by block: 14.25, 14.36, 14.44, 14.50, 14.51, 14.54, 14.64, 14.63 (first over last 0.974); fitted decay time 4.0 h/u_tau.

| estimate | T | qx | qy | peaks |
|---|---|---|---|---|
| run mean | 2.6% | 4.6% | 2.5% | 16.76, 5.87, 0.83 |
| last block | 1.5% | 6.3% | 4.7% | 16.95, 5.76, 0.83 |
| stationary state from the fit | 2.1% | 3.9% | 2.5% | 16.85, 5.92, 0.83 |
| Kawamura | | | | 17.22, 6.14, 0.85 |

Stationary fit over Kawamura at y+ = 5, 10, 15, 20, 30, 40, 60, 100, 150:

- T: 0.984, 0.981, 0.982, 0.984, 0.989, 0.992, 0.993, 0.993, 0.991
- qx: 0.975, 0.960, 0.963, 0.974, 0.994, 1.006, 1.015, 1.022, 1.023
- qy: 1.029, 0.994, 0.976, 0.971, 0.975, 0.979, 0.984, 0.987, 0.989

## 3. Removal rates of the uniform-heat-flux scalar (dissipation rate: own)

| y+ | 5 | 10 | 15 | 20 | 30 | 40 | 60 | 100 | 150 |
|---|---|---|---|---|---|---|---|---|---|
| r_x <uu>/eps, present | 2.28 | 2.20 | 2.23 | 2.29 | 2.41 | 2.53 | 2.76 | 3.09 | 3.36 |
| first half of the blocks | 2.28 | 2.20 | 2.23 | 2.28 | 2.39 | 2.51 | 2.73 | 3.04 | 3.29 |
| second half | 2.28 | 2.20 | 2.23 | 2.29 | 2.41 | 2.54 | 2.78 | 3.12 | 3.43 |
| Kawamura, Re_tau = 395 | 2.28 | 2.17 | 2.20 | 2.26 | 2.41 | 2.57 | 2.84 | 3.10 | 3.21 |
| Re_tau = 180, six runs | 2.32–2.33 | 2.24–2.27 | 2.21–2.24 | 2.22–2.24 | 2.28–2.29 | 2.36–2.38 | 2.55–2.58 | 2.78–2.81 | 2.41–2.48 |
| r_y nu_t/<vv>, present | 2.50 | 0.95 | 0.71 | 0.68 | 0.80 | 0.94 | 1.03 | 0.95 | 0.90 |
| first half of the blocks | 2.48 | 0.94 | 0.71 | 0.68 | 0.80 | 0.94 | 1.02 | 0.95 | 0.96 |
| second half | 2.52 | 0.96 | 0.71 | 0.69 | 0.80 | 0.94 | 1.03 | 0.94 | 0.85 |
| Kawamura, Re_tau = 395 | 2.49 | 0.91 | 0.67 | 0.65 | 0.79 | 0.95 | 1.02 | 0.88 | 0.77 |
| Re_tau = 180, six runs | 2.69–2.73 | 0.97–0.98 | 0.70–0.70 | 0.65–0.66 | 0.77–0.78 | 0.92–0.93 | 1.07–1.08 | 1.01–1.04 | 0.98–1.04 |

## 4. Uniform members: stationarity (|mean|, first block over last; min over max) and budget residual over removal (x, y)

F1: 0.974, 0.974; ref1_2: 1.000, 1.000; wall_ref: 0.995, 0.992

F1_A: 0.46%, 0.22%; F1_B: 0.47%, 0.22%; ref1: 0.28%, 0.21%; ref2: 0.29%, 0.21%; wall_ref: 0.46%, 0.22%
