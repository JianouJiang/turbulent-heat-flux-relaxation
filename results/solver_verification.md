# Verification of the solver (29 November 2026) and of the closure code

13 records (10 on the CPU, 3 on an NVIDIA A100); all passed: True.

| Suite | What it checks | Checks | Where it ran: passed |
|---|---|---|---|
| dns_channel_response | spatial operators and the step of the velocity solver: second-order accuracy of the wall-normal second-derivative operators (interior truncation and solution), the tridiagonal solve, the laminar Poiseuille fixed point, a discretely divergence-free velocity after the fractional step, the exact shift of the complex envelope of a streamwise-periodic scalar, closure of the mean scalar balance, conservation of kinetic energy by the convective operator, and the initial condition | 12 | production solver, CPU, double: 12/12; export solver, CPU, double: 12/12 |
| multiscalar | the scalar solver: the velocity is unchanged by the scalars it carries, packing of several scalars, equal scalars stay equal, conduction and uniform-source profiles against their exact solutions, the wall conditions, the volume mean under a flux condition, and the designed set of scalars | 10 | production solver, CPU, double: 10/10; export solver, CPU, double: 10/10; production solver, GPU (NVIDIA A100), double: 10/10 |
| pressure_split | the decomposition of the pressure into rapid, slow and harmonic (Stokes) parts: the parts add to the pressure of the solver, the rapid part vanishes without mean shear and is linear in it, the harmonic part satisfies Laplace's equation and carries the wall condition, second-order convergence of the Neumann Laplacian, and agreement of the tridiagonal and dense solves | 15 | production solver, CPU, double: 15/15; export solver, CPU, double: 15/15 |
| controlled_step_double | the step used by every production run (with the control source of the prescribed profiles): with the control off it equals the base step in all seven fields; with it on, the plane mean of the controlled scalar stays at its prescribed profile and the six other fields are unchanged; double precision | 3 | production solver, CPU, double: 3/3; export solver, CPU, double: 3/3; production solver, GPU (NVIDIA A100), double: 3/3 |
| controlled_step_single | the same three checks in single precision | 3 | production solver, CPU, single: 3/3; export solver, CPU, single: 3/3; production solver, GPU (NVIDIA A100), single: 3/3 |

| Quantity (production solver, CPU) | Value | Limit |
|---|---|---|
| observed order of the solution error | observed order 2.00 (max solution error 4.03e-04 -> 1.01e-04) | None |
| largest residual of the tridiagonal solve | max residual 4.475e-16 | None |
| largest relative error of the laminar fixed point | max rel err 2.644e-04 (U_c 3.9975 vs 3.9964) | None |
| |div u|/|u| after a step | |div u|/|u| = 0.000e+00 | None |
| rapid plus slow part against the pressure of the solver | 2.738355910879867e-16 | < 1e-12 |
| Laplacian of the harmonic part | 5.332368259441734e-15 | < 1e-11 |
| observed order of the Neumann Laplacian | 1.9989676332089055 | order in (1.7, 2.3) |
| velocity with scalars minus velocity without, after 12 steps | 0.0 | 0.0 |
| conduction profile against its exact solution | 1.2656542480726785e-14 | 0.002 |
| control off: largest difference from the base step, 7 fields, 20 steps | 0.0 | 0.0 |

Closure code: pointwise flux reconstruction from DNS velocity statistics and mean temperature, measured complex local rates, measured turbulent and molecular transport, and measured wall-normal flux in streamwise shear production (-S q_y): relative profile error over 5 <= y+ <= 60, kh = 2, medians over R2-R6, nine cases. Streamwise error 0.0027-0.0115, wall-normal 0.0022-0.0064 (9 cases). With both DNS fluxes the maximum relative temperature error over the dense wall set is 2.14e-04.

## Wall-normal operator convergence

| Quantity (production solver, CPU) | Value |
|---|---|
| observed order of the interior truncation error of the cell-centre second-derivative operator | observed order 2.00 (interior max rel err 8.36e-04 -> 2.09e-04) |
| truncation error of the cell-centre second-derivative operator in the row next to the wall, against the interior | boundary max rel err 9.77e-02 vs interior 8.36e-04; the solution error is nevertheless second order |
| parsed from 'centre_lap interior truncation order >= 1.9' | order = 2, error_coarse = 0.000836, error_fine = 0.000209 |
| parsed from 'centre_lap SOLUTION order >= 1.9 (supraconvergence)' | order = 2, error_coarse = 0.000403, error_fine = 0.000101 |
| parsed from 'centre_lap truncation in the wall-adjacent row is first order, and is reported' | wall_row = 0.0977, interior = 0.000836 |

Distinct checks 43; executions 102 (on the GPU 16).

- dns_channel_response: production|CPU|double 12/12; export|CPU|double 12/12
- multiscalar: production|CPU|double 10/10; export|CPU|double 10/10; production|GPU|double 10/10
- pressure_split: production|CPU|double 15/15; export|CPU|double 15/15
- controlled_step_double: production|CPU|double 3/3; export|CPU|double 3/3; production|GPU|double 3/3
- controlled_step_single: production|CPU|single 3/3; export|CPU|single 3/3; production|GPU|single 3/3

- rerun: multiscalar, export, CPU: Rerun after fixing a test import. The first attempt exited before measuring any checks.
- rerun: controlled_step_double, export, CPU: Rerun after fixing a test import. The first attempt exited before measuring any checks.
- rerun: controlled_step_single, export, CPU: Rerun after fixing a test import. The first attempt exited before measuring any checks.
