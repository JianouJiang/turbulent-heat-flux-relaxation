# Closure of the budgets of the nine databases, and the precision of a departure from the expression

Written by `python3 -I src/database_budget_closure.py --parse` (third-party tables) and `python3 src/database_budget_closure.py`. Residual over removal = |sum of all terms of the <u theta> budget| / |pressure terms + dissipation|; departure = c_x / rate from the <uu> budget - 1 (kasagi_database.json), signed. "Exceeds" below means only that the departure is larger than the <u theta>-budget residual at its height; it does not make the departure a property of the flow (sections 2 and 3 of the definition).

## 1. Residual of the <u theta> budget and the departure at the five heights of Table II

| Database | Re_tau | velocity budgets | residual 5<=y+<=30 (%) | max 5<=y+<=60 (%) | y+=5: departure / residual (%) | y+=10: departure / residual (%) | y+=15: departure / residual (%) | y+=20: departure / residual (%) | y+=30: departure / residual (%) |
|---|---|---|---|---|---|---|---|---|---|
| Kasagi150 | 150 | own | 0.17-0.28 | 0.28 | +1.1 / 0.16 | -6.2 / 0.28 | -8.2 / 0.24 | -8.2 / 0.22 | -7.0 / 0.21 |
| K180 | 180 | own | 0.05-0.27 | 0.27 | +3.9 / 0.04 | -1.0 / 0.13 | -1.2 / 0.24 | -0.5 / 0.27 | -0.7 / 0.23 |
| present | 180 | borrowed | 0.46-1.07 | 1.07 | +2.6 / 0.55 | -2.1 / 1.00 | -4.8 / 0.67 | -5.9 / 0.51 | -5.8 / 0.47 |
| K395 | 395 | own | 0.78-2.29 | 2.40 | +1.9 / 0.70 | -5.9 / 1.77 | -6.2 / 2.06 | -4.7 / 2.18 | -0.3 / 2.29 (within the residual) |
| H500 | 497 | borrowed | 0.23-3.42 | 14.07 | +0.2 / 0.13 | -6.1 / 0.94 | -6.4 / 0.65 | -5.1 / 0.54 | -1.6 / 3.55 (within the residual) |
| K640 | 640 | own | 0.35-3.41 | 4.48 | +1.0 / 0.30 | -6.3 / 1.27 | -6.7 / 1.83 | -5.5 / 2.42 | -2.2 / 3.59 (within the residual) |
| H1000 | 1016 | borrowed | 0.07-1.18 | 5.90 | +1.7 / 0.09 | -4.9 / 0.54 | -5.2 / 0.44 | -3.8 / 0.08 | +0.0 / 1.37 (within the residual) |
| H2000 | 1981 | borrowed | 0.06-0.67 | 3.25 | +1.2 / 0.08 | -4.9 / 0.29 | -5.1 / 0.21 | -3.5 / 0.08 | +0.5 / 0.84 (within the residual) |
| H5000 | 5043 | borrowed | 0.00-0.06 | 0.14 | +1.8 / 0.01 | -4.7 / 0.05 | -4.9 / 0.06 | -3.5 / 0.04 | +0.4 / 0.02 |

Departure larger than the <u theta>-budget residual at its height: 40 of 45 database-height pairs; within it: K395 at y+ = 30, H500 at y+ = 30, K640 at y+ = 30, H1000 at y+ = 30, H2000 at y+ = 30.
Published residual columns against the sum of the published terms: at most 1.2e-06 (Kawamura et al., <u theta>) and 2.0e-08 (Hoyas group), in wall units.

## 2. The same comparison on the denominator of the departure (per cent of the expression rate)

Columns at each height: signed departure; <u theta> residual as the change of the ratio, rho_s c_x/s_x2 (exact); <uu> residual as the finite change of the ratio when it is assigned to the dissipation, R/(1 + W rho_u) - R with R = c_x/s_x2 and W = (1 + 1/Pr)/2, signed (own velocity budgets only; its linear part |rho_u| W R is in the JSON).

| Database | y+=5 | y+=10 | y+=15 | y+=20 | y+=30 |
|---|---|---|---|---|---|
| Kasagi150 | +1.1 / -0.16 / +0.04 (exceeds both) | -6.2 / -0.26 / +0.15 (exceeds both) | -8.2 / -0.22 / +0.16 (exceeds both) | -8.2 / -0.20 / +0.20 (exceeds both) | -7.0 / -0.19 / +0.25 (exceeds both) |
| K180 | +3.9 / -0.05 / +0.01 (exceeds both) | -1.0 / -0.13 / -0.09 (exceeds both) | -1.2 / -0.24 / -0.11 (exceeds both) | -0.5 / -0.27 / -0.10 (exceeds both) | -0.7 / -0.22 / -0.07 (exceeds both) |
| present | +2.6 / +0.57 / -- | -2.1 / +0.98 / -- | -4.8 / +0.63 / -- | -5.9 / +0.48 / -- | -5.8 / +0.44 / -- |
| K395 | +1.9 / +0.72 / -0.02 (exceeds both) | -5.9 / +1.66 / -0.22 (exceeds both) | -6.2 / +1.93 / -0.26 (exceeds both) | -4.7 / +2.08 / -0.30 (exceeds both) | -0.3 / +2.29 / -0.39 (within) |
| H500 | +0.2 / -0.13 / -- | -6.1 / -0.88 / -- | -6.4 / -0.61 / -- | -5.1 / +0.51 / -- | -1.6 / +3.49 / -- |
| K640 | +1.0 / +0.30 / +0.06 (exceeds both) | -6.3 / +1.19 / -0.42 (exceeds both) | -6.7 / +1.70 / -0.32 (exceeds both) | -5.5 / +2.28 / -0.41 (exceeds both) | -2.2 / +3.51 / -0.78 (within) |
| H1000 | +1.7 / -0.09 / -- | -4.9 / -0.51 / -- | -5.2 / -0.42 / -- | -3.8 / -0.08 / -- | +0.0 / +1.37 / -- |
| H2000 | +1.2 / -0.08 / -- | -4.9 / -0.28 / -- | -5.1 / -0.19 / -- | -3.5 / +0.08 / -- | +0.5 / +0.84 / -- |
| H5000 | +1.8 / -0.01 / -- | -4.7 / -0.05 / -- | -4.9 / -0.05 / -- | -3.5 / -0.04 / -- | +0.4 / +0.02 / -- |

Own velocity budgets (Kasagi150, K180, K395, K640): the departure exceeds both residuals in 18 of 20 pairs with the finite change (18 with its linear part); the <uu> residual is at most 0.67% of the weighted stress removal. Borrowed velocity budgets (Lee & Moser 2015): present, H500, H1000, H2000, H5000 (25 pairs), whose stress side cannot be checked against the same flow.

## 3. The same flow from three Kawamura data sets (signed departure, per cent; fourth-order D is the primary set)

| Re_tau | data set | y+=5 | y+=10 | y+=15 | y+=20 | y+=30 | <u theta> residual 5<=y+<=30 (%) |
|---|---|---|---|---|---|---|---|
| 180 | second-order A | +0.86 | -5.70 | -6.70 | -5.94 | -3.71 | 0.05-1.90 |
| 180 | fourth-order C | +0.82 | -6.52 | -8.11 | -7.84 | -6.54 | 0.36-3.60 |
| 180 | fourth-order D | +3.95 | -0.99 | -1.22 | -0.51 | -0.69 | 0.05-0.27 |
| 395 | second-order A | -0.21 | -6.96 | -6.96 | -5.38 | -1.24 | 0.32-3.46 |
| 395 | fourth-order C | +0.52 | -6.71 | -7.15 | -6.02 | -2.88 | 0.61-4.92 |
| 395 | fourth-order D | +1.92 | -5.87 | -6.21 | -4.69 | -0.26 | 0.78-2.29 |
| 180 | spread (largest - smallest) | 3.13 | 5.52 | 6.89 | 7.32 | 5.85 | |
| 395 | spread (largest - smallest) | 2.13 | 1.09 | 0.93 | 1.33 | 2.62 | |

Spread of the three data sets at least as large as the primary departure: 6 of 10 pairs (Kawamura 180: 4 of 5; 395: 2 of 5). Pairs exceeding both residuals and the scheme spread: K180 at y+ = 5 (+3.9% against a spread of 3.1%), K395 at y+ = 10 (-5.9% against a spread of 1.1%), K395 at y+ = 15 (-6.2% against a spread of 0.9%), K395 at y+ = 20 (-4.7% against a spread of 1.3%).
Measured over expression in the two other data sets: 0.92-1.01 (180), 0.93-1.01 (395).

Reading: the measured-over-expression agreement is an envelope over databases and heights; an individual departure is not interpreted: where three Kawamura data sets of one flow can be compared, their spread is at least the departure of the primary set in 6 of 10 pairs, and 5 of the 9 databases borrow the velocity budgets.
