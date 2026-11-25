# The ninth budget database (Kasagi, Tomita & Kuroda 1992, Re_tau = 150) and the rate profiles of Fig. 3

Written by `python3 -I src/kasagi_database.py --parse` (THTLAB files, isolated interpreter) and `python3 src/kasagi_database.py`. Definitions of stress_budget_similarity.py; the ninth database uses its own dissipation rate and velocity budgets.

| y+ | 5 | 10 | 15 | 20 | 30 |
|---|---|---|---|---|---|
| c_x (ninth) | 2.300 | 2.165 | 2.144 | 2.167 | 2.239 |
| expression s_x2 (ninth) | 2.274 | 2.307 | 2.335 | 2.360 | 2.407 |
| ratio_y (ninth) | 1.239 | 1.048 | 0.959 | 0.939 | 0.997 |

- c_x over 5 <= y+ <= 30: nine databases 2.144-2.408 (factor 1.123); eight 2.150-2.408 (factor 1.120).
- measured over expression: eight 0.9331-1.0395; ninth 0.9181-1.0113; nine 0.9181-1.0395.
- residual of the <u theta> budget over removal, ninth, 5 <= y+ <= 30: 0.1675-0.2781% (interior points 0.2041-0.2781%).
- spread between databases at one height, y+ = 20: nine 8.4%, eight 5.2%.
- eight recomputed against stress_budget_similarity.json: largest difference 0.00e+00.
- reader checks: {"uu_production_over_minus_2uv_dUdy": [0.9938754515698666, 0.9526364081626862], "half_trace_of_dissipation_over_k_dissipation": [0.999998771373418, 0.9999954705578478], "budget_sign_uT": 1, "budget_sign_vT": 1, "pressure_convention": "full_correlation"}
