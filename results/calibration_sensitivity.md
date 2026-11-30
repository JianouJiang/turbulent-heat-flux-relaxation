# Sensitivity of the closure with two rate constants (one variant at a time)

Baseline identity: sweeps exact True (max 0.0e+00); targets, unmodified function exact True; targets, injected constants within 1e-12 True (max 0.0e+00). Null controls (c_x, sigma_x leave the wall-normal flux and the mean temperature unchanged): True.

| variant | c_x (sweeps / targets) | c_y (sweeps / targets) | sigma_x | Fig. 10(a) amplitude, 38 cases | short waves | uniform | Fig. 7(c) peak error | Fig. 7(d) Nusselt error |
|---|---|---|---|---|---|---|---|---|
| baseline | 2.256 / 2.2562 | 0.968 / 0.9681 | 0.825 | 0.81-1.32 (max change +0.000, long_waves/dev1_k0p0625) | 0.81-1.19 | 1.04-1.08 | +2.9 to +7.0 % (max change +0.0) | -2.9 to -0.2 % (max change +0.00) |
| c_x over 5-20 | 2.255 / 2.2555 | 0.968 / 0.9681 | 0.825 | 0.81-1.32 (max change +0.000, long_waves/dev1_k0p0625) | 0.81-1.19 | 1.04-1.08 | +3.0 to +7.0 % (max change +0.0) | -2.9 to -0.2 % (max change +0.00) |
| c_x over 10-30 | 2.246 / 2.2457 | 0.968 / 0.9681 | 0.825 | 0.81-1.33 (max change +0.004, long_waves/dev1_k0p0625) | 0.81-1.19 | 1.05-1.08 | +3.3 to +7.4 % (max change +0.4) | -2.9 to -0.2 % (max change +0.00) |
| c_x over 5-40 | 2.278 / 2.2776 | 0.968 / 0.9681 | 0.825 | 0.81-1.32 (max change -0.009, long_waves/dev1_k0p0625) | 0.81-1.18 | 1.04-1.07 | +2.2 to +6.2 % (max change -0.8) | -2.9 to -0.2 % (max change +0.00) |
| c_y over 10-90 | 2.256 / 2.2562 | 0.944 / 0.9440 | 0.825 | 0.81-1.34 (max change +0.016, re_tau_395/dev1_k0p5) | 0.81-1.19 | 1.06-1.09 | +2.7 to +6.6 % (max change -0.4) | -1.3 to +1.2 % (max change +1.62) |
| c_y over 30-90 | 2.256 / 2.2562 | 1.013 / 1.0133 | 0.825 | 0.81-1.30 (max change -0.028, re_tau_395/dev1_k0p5) | 0.81-1.17 | 1.02-1.06 | +3.3 to +7.7 % (max change +0.7) | -5.8 to -2.4 % (max change -2.89) |
| c_y over 20-60 | 2.256 / 2.2562 | 0.900 / 0.8995 | 0.825 | 0.81-1.37 (max change +0.046, re_tau_395/dev1_k0p5) | 0.81-1.20 | 1.08-1.12 | +2.2 to +5.8 % (max change -1.1) | +1.5 to +3.8 % (max change +4.80) |
| sigma_x x 0.8 | 2.256 / 2.2562 | 0.968 / 0.9681 | 0.660 | 0.77-1.30 (max change -0.064, long_waves/dev6_k0p25) | 0.77-1.17 | 1.02-1.06 | -0.3 to +4.1 % (max change -3.7) | -2.9 to -0.2 % (max change +0.00) |
| sigma_x x 1.2 | 2.256 / 2.2562 | 0.968 / 0.9681 | 0.990 | 0.82-1.34 (max change +0.051, long_waves/dev6_k0p25) | 0.82-1.20 | 1.06-1.10 | +5.4 to +9.2 % (max change +2.8) | -2.9 to -0.2 % (max change +0.00) |

## Table V, two-constant cells: amplitude / phase (deg) / error of the streamwise flux

| variant | long_waves/uniform heating | re_tau_395/uniform heating | long_waves/dev1_k0p0625 | re_tau_395/dev1_k4 | re_tau_395/wall_dev_k13 |
|---|---|---|---|---|---|
| baseline | 1.04 / +0 / 0.05 | 1.08 / +0 / 0.09 | 1.10 / +3 / 0.12 | 1.02 / -9 / 0.16 | 0.81 / -5 / 0.20 |
| c_x over 5-20 | 1.04 / +0 / 0.06 | 1.08 / +0 / 0.09 | 1.10 / +3 / 0.12 | 1.02 / -9 / 0.16 | 0.81 / -5 / 0.20 |
| c_x over 10-30 | 1.05 / +0 / 0.06 | 1.08 / +0 / 0.09 | 1.10 / +3 / 0.12 | 1.02 / -9 / 0.16 | 0.81 / -5 / 0.20 |
| c_x over 5-40 | 1.04 / +0 / 0.05 | 1.07 / +0 / 0.08 | 1.09 / +3 / 0.11 | 1.02 / -8 / 0.15 | 0.81 / -5 / 0.20 |
| c_y over 10-90 | 1.06 / +0 / 0.07 | 1.09 / +0 / 0.10 | 1.11 / +3 / 0.13 | 1.02 / -9 / 0.16 | 0.81 / -5 / 0.20 |
| c_y over 30-90 | 1.02 / +0 / 0.04 | 1.06 / +0 / 0.07 | 1.07 / +3 / 0.09 | 1.02 / -8 / 0.15 | 0.81 / -5 / 0.20 |
| c_y over 20-60 | 1.08 / +0 / 0.09 | 1.12 / +0 / 0.13 | 1.14 / +3 / 0.16 | 1.02 / -9 / 0.17 | 0.81 / -5 / 0.20 |
| sigma_x x 0.8 | 1.02 / +0 / 0.05 | 1.06 / +0 / 0.08 | 1.08 / +3 / 0.10 | 1.01 / -9 / 0.15 | 0.80 / -3 / 0.21 |
| sigma_x x 1.2 | 1.06 / +0 / 0.07 | 1.10 / +0 / 0.10 | 1.11 / +3 / 0.13 | 1.02 / -9 / 0.16 | 0.82 / -6 / 0.20 |
