# Gap rule and streamwise phase statistics: checks

Written by `python3 src/response_profile_checks.py`.

## Gap rule

- Profiles checked (case x reference, every displayed set): 380; mask unchanged by a common phase factor exp(i phi), phi = 0.5236, 1.0472, 1.5708, 1.0000, 2.5000, 3.1416: 380 of 380.
- Masks equal to those stored in response_profiles.npz and long_run_profiles_<run>.npz: 245 of 245 compared (at kh = 2 the stored mask of each case is the one shown in all six realizations: 27 of them).

## Long-wave run, profile m = 4 (long_waves)

- kh = 0.25: segment y+ = 44.60-46.20, closest point 0.527% of the band maximum of |q_x| at t* = 0.193; |q_x| at its ends 1.39% and 5.39%; left out: 44.60 (small), 46.20 (near zero between samples); band ratio 1.02332.
- kh = 1: y+ = 56.627 and 58.509, |q_x| 44.47% and 44.31% of its band maximum, local ratio 1.185 and 1.213; shown [True, True]; closest point of the segment between them 44.31%.

## Heated wall, wavenumber sweep: share of the band left out

- kh = 2: cell width 0.2870, flux weight w|q_x|^2 0.00127
- kh = 4: cell width 0.5171, flux weight w|q_x|^2 0.00142

## Heated wall, kh = 2: phase of the drive relative to the flux (deg; median and range over R1-R6)

- mean of the wrapped local phases, weight w|q_x||p_S| (shear-production chain): 59.1413 [58.9830, 59.3838]
- mean of the wrapped local phases, weight w|q_x||drive| (total-production chain): 62.6720 [62.5045, 62.9002]
- argument of sum w conj(q_x) drive (response lag): 62.9147 [62.7425, 63.1458]
- band norm of the finite-sample storage over that of the drive: 0.0008 [0.0007, 0.0008]
- equal to the medians of lag_two_term_closure.json and conventional_rate.json (all nine pairs) to 1.4e-14

## Finite-sample storage of the streamwise budget, band norm over that of the drive (largest per set)

- kh2 0.084%; wavenumber_sweep 0.123%; wall_twelve_wavenumbers 0.090%; long_waves 0.148%; re_tau_395_blocks_1_16 0.130%; re_tau_395 0.138%; overall 0.148%

| pair (kh = 2) | mean local, weight w|q_x||p_S| | mean local, weight w|q_x||drive| | argument of the inner product |
|---|---|---|---|
| dev1 | 74.726 | 76.023 | 76.036 |
| dev2 | 74.335 | 75.772 | 75.786 |
| dev3 | 73.677 | 75.335 | 75.350 |
| dev4 | 72.954 | 74.733 | 74.749 |
| dev5 | 72.461 | 74.121 | 74.139 |
| dev6 | 72.473 | 73.825 | 73.844 |
| dev7 | 73.162 | 74.067 | 74.087 |
| dev8 | 74.115 | 74.681 | 74.700 |
| wall_dev | 59.141 | 62.672 | 62.915 |

## Rapid pressure of the streamwise flux, m = 6, kh = 2 (profiles of removal_relaxation.npz, mean [range] over R1-R6)

- y+ = 12.721: relative to minus the shear production +33.77 [+33.22, +34.18]; relative to minus the flux +100.20 [+99.60, +100.73]
- band (removal_relaxation.json, median): relative to minus the shear production +9.62, relative to minus the flux +20.50
