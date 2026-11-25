# Signed balance of both heat-flux components (R1, Re_tau = 180, kh = 2)

c(X) = <q_i, X>_w / N_i over 5 <= y+ <= 60 (lower wall, cell-width weights), N_i = -Re <q_i, D_i>_w; Re c(removal) = -1. Left: storage + advection; right: the other rows. Force form of the pressure term.

| term | dev1 x (Re, Im) | dev1 y (Re, Im) | wall_dev x (Re, Im) | wall_dev y (Re, Im) |
|---|---|---|---|---|
| storage | +0.0022, -0.0015 | +0.0018, +0.0037 | -0.0014, -0.0003 | -0.0021, -0.0002 |
| advection | +0.0000, +3.9549 | +0.0000, +2.6632 | -0.0000, +2.0855 | -0.0000, +1.4917 |
| production_gradient | +1.0457, +3.1168 | +1.2518, +2.0853 | +1.4995, +1.5041 | +1.9980, +0.6909 |
| production_velocity | +0.3967, +0.6933 | +0.0000, +0.0000 | +1.0145, +0.1385 | -0.0000, -0.0000 |
| transport_turbulent | -0.3658, +0.2448 | -0.2208, +0.2068 | -0.6237, +0.1871 | -0.6261, +0.3329 |
| transport_molecular | -0.0626, -0.0089 | -0.0257, -0.0110 | -0.8764, +0.1249 | -0.3668, +0.0523 |
| source | -0.0051, -0.0063 | -0.0000, -0.0000 | +0.0000, +0.0000 | +0.0000, +0.0000 |
| rapid | -0.0483, -0.1461 | -0.0796, -0.0961 | -0.0752, -0.0136 | +0.0464, +0.0187 |
| slow | -0.2202, +0.0041 | -0.5252, +0.7951 | -0.0988, -0.0090 | -0.7314, +0.3066 |
| harmonic | -0.0012, -0.0011 | -0.0139, +0.0108 | -0.0084, -0.0006 | -0.1117, -0.0001 |
| dissipation | -0.7303, +0.0551 | -0.3813, -0.3248 | -0.8176, +0.1520 | -0.2033, +0.0924 |
| imbalance | -0.0068, +0.0018 | -0.0035, +0.0007 | -0.0153, +0.0018 | -0.0072, -0.0023 |

| case | band rate (u_tau/h) | ||e||/||D|| force | ||res||/||D|| stored | R1-R6 range, force | R1-R6 range, stored |
|---|---|---|---|---|---|
| dev1|x | 6.7679 | 0.007031 | 0.007031 | 0.007000-0.007045 | 0.007000-0.007045 |
| dev1|y | 10.8413 | 0.003235 | 0.003808 | 0.003221-0.003251 | 0.003788-0.003818 |
| wall_dev|x | 8.8665 | 0.019401 | 0.019401 | 0.019253-0.019505 | 0.019253-0.019505 |
| wall_dev|y | 14.4280 | 0.008292 | 0.010573 | 0.008254-0.008329 | 0.010518-0.010594 |

## Sign fractions (removal_relaxation.signs), recomputed with the mask and weights written out

Mask: lower half, 0.5 < y+ < 0.98 Re_tau; opposes: Re(conj(q_i) X) < 0. 360 statistics (median, min, max over R1-R6 of the dy and dy|q|^2 fractions) agree with removal_relaxation.json to 1e-12; removal_relaxation.signs gives the same numbers on every case.

| case, part, component | dy: min-max | dy|q|: min | dy|q|^2: min |
|---|---|---|---|
| wall_dev, rapid, y | 0.055338-0.272187 | 0.163178 | 0.169173 |
| wall_dev, harmonic, y | 0.838219-1.000000 | 0.999812 | 1.000000 |
| ref8, total, y | 0.905421-0.905421 | 0.977515 | 0.993497 |
| dev1, rapid, y | 0.455284-0.546867 | 0.578902 | 0.678079 |
