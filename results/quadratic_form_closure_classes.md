# The quadratic algebraic form of Abe & Suga (2001) on the cases of closure_classes.py (kh = 2, Re_tau = 180)

Written by `python3 src/quadratic_form_closure_classes.py`. One coefficient per realization, least squares on both components of its uniform-heat-flux scalar F1_A over 5 <= y+ <= 60; mean temperature of each modulated case; Reynolds stresses of the realization; dissipation rate of Lee & Moser (2015) at Re_tau = 180. Scored with the scorer of closure_classes.py; median [min, max] over R2-R6.

Check against quadratic_form.json (long_waves, dev1_k1): largest absolute difference 0.0e+00 (coefficient).

| realization | C | error on F1_A, streamwise | wall-normal |
|---|---|---|---|
| R1 (not a test realization) | 0.6132 | 0.156 | 0.153 |
| R2 | 0.6150 | 0.157 | 0.151 |
| R3 | 0.6132 | 0.156 | 0.158 |
| R4 | 0.6184 | 0.157 | 0.151 |
| R5 | 0.6151 | 0.158 | 0.155 |
| R6 | 0.6140 | 0.155 | 0.154 |

| case | streamwise error | wall-normal error | streamwise amplitude | streamwise phase (deg) | variance production over DNS | rank x / y / production among nine |
|---|---|---|---|---|---|---|
| dev1 | 5.36 [5.36, 5.45] | 3.54 [3.52, 3.59] | 5.54 [5.53, 5.62] | +74.4 | 9.69 [9.65, 9.92] | 9 / 9 / 9 |
| dev2 | 5.20 [5.20, 5.29] | 3.73 [3.71, 3.79] | 5.40 [5.39, 5.48] | +73.0 | 9.59 [9.55, 9.83] | 9 / 9 / 9 |
| dev3 | 4.98 [4.97, 5.07] | 4.22 [4.19, 4.29] | 5.21 [5.20, 5.29] | +70.7 | 9.42 [9.37, 9.67] | 9 / 9 / 9 |
| dev4 | 4.78 [4.77, 4.87] | 4.88 [4.86, 4.96] | 5.06 [5.05, 5.14] | +67.7 | 9.09 [9.03, 9.34] | 9 / 9 / 9 |
| dev5 | 4.75 [4.74, 4.83] | 4.40 [4.38, 4.45] | 5.07 [5.06, 5.15] | +64.9 | 8.39 [8.33, 8.60] | 8 / 9 / 9 |
| dev6 | 4.92 [4.91, 4.99] | 3.55 [3.54, 3.58] | 5.27 [5.27, 5.34] | +63.4 | 7.41 [7.37, 7.55] | 9 / 9 / 9 |
| dev7 | 5.15 [5.15, 5.21] | 3.02 [3.01, 3.04] | 5.50 [5.50, 5.57] | +63.4 | 6.45 [6.42, 6.54] | 9 / 9 / 9 |
| dev8 | 5.23 [5.22, 5.29] | 2.64 [2.64, 2.66] | 5.59 [5.58, 5.64] | +63.5 | 5.61 [5.58, 5.67] | 9 / 9 / 9 |
| wall_dev | 2.69 [2.68, 2.73] | 1.28 [1.28, 1.31] | 3.30 [3.30, 3.35] | +43.8 | 3.14 [3.14, 3.19] | 9 / 9 / 9 |

Classes the quadratic form beats (medians of closure_classes.json), by case:

- error_x: dev5: GGDH
- error_y: none
- variance_production_ratio: none

Holding the coefficient of R1 for R2-R6 changes a median by at most 0.26% (relative).

