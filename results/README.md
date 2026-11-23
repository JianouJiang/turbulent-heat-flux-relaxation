# Derived records

Every file here is written by a module of `src/` and was regenerated from this repository (REPRODUCING.md). The
`.md` file of a record is the readable summary, the `.json` file holds every number with the definitions used
(key `definition`), and the `.npz` file holds the profiles behind it.

| record | written by | content |
|---|---|---|
| `removal_relaxation.{json,md,npz}` | `src/removal_relaxation.py` | rate and phase of the removal of each heat-flux component by pressure and dissipation, by part, for the nine pairs at `kh = 2`, the wavenumber sweep and the heated wall at twelve wavenumbers |
| `lag_decomposition.{json,md,npz}` | `src/lag_decomposition.py` | the lag of each flux component behind its production, split into the parts due to production, transport and the relaxation-advection factor |
| `calibration_identifiability.{json,md,npz}` | `src/calibration_identifiability.py` | what one-term and two-term regressions of the removal term identify from uniform heating alone and with one modulated wavenumber added |
| `closure_classes.{json,md}` | `src/closure_classes.py` | relaxation, algebraic, gradient-diffusion and eddy-diffusivity closures calibrated on uniform heating and tested under streamwise-periodic heating |
| `wall_heat_flux.{json,md}`, `wall_heat_flux_strip_gaussian.npz`, `wall_heat_flux_strip_raised_cosine.npz` | `src/wall_heat_flux.py` | wall heat flux under a streamwise-varying wall temperature, its numerical sensitivity, the coupled test of the closures and a localized heating by superposition |
| `rate_laws_and_prediction.{json,md,npz}` | `src/rate_laws_and_prediction.py` | removal rates in seven public DNS and the present DNS in several scalings, and the heat transfer of twelve public DNS predicted from their velocity statistics |
| `stress_budget_similarity.{json,md,npz}` | `src/stress_budget_similarity.py` | the removal rates against the budgets of `<uu>` and `<uv>` |
| `conventional_rate.{json,md}` | `src/conventional_rate.py` | the rate under streamwise-periodic heating against the rate under conventional heating, and the flux rebuilt as a first-order response |

Names in the tables. `ref1` ... `ref8` and `wall_ref` are the uniform members of the nine pairs, `dev1` ... `dev8`
and `wall_dev` the modulated members; `F1_A` is uniform wall heat flux and `F1_B` uniform volumetric heating.
`R1` ... `R6` are the six velocity realizations and `R7` the realization advanced in double precision. `K`, `H`
and `R` followed by a Reynolds number are the Kawamura, Hoyas-group and Sapienza DNS, and `present` is the DNS of
this study. `data/README.md` describes the runs.

The `.npz` files of `rate_laws_and_prediction` and `stress_budget_similarity` hold quantities computed here on the
grids of the public DNS (predicted profiles, rate coefficients); they do not hold the public profiles themselves.
