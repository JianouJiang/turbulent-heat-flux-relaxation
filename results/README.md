# Derived records

The scripts in `src/` regenerate these records using the DNS moments, public databases and tracked measurements
described in [data/README.md](../data/README.md). The Figure 1 velocity slice is a tracked input. The `.md`
file of a record is the readable summary, the `.json` file holds every number with the definitions used (key
`definition`, the docstring of the script that wrote it), and the `.npz` file holds the profiles behind it.
`numbers.json` and `numbers.tex` hold every number printed in the paper and its supplemental material.

## Analyses at `Re_tau = 180` and of the public databases

| record | written by | content |
|---|---|---|
| `engineering_inputs.json` | `src/engineering_inputs.py` | heater geometry, matched DNS amplitudes and solver floors |
| `equation_replay.json` | `src/equation_replay.py` | two-component closure and coupled temperature from the printed coefficients |
| `calibration_validation.json` | `src/calibration_validation.py` | paired calibration, wall-distance selection and DNS profile differences |
| `reconstruction_checks.json` | `src/reconstruction_checks.py` | measured-drive reconstruction, short-wave selection and wall coordinates |
| `removal_relaxation.{json,md,npz}` | `src/removal_relaxation.py` | rate and phase of the removal of each heat-flux component by pressure and dissipation, by part, for the nine pairs at `kh = 2`, the wavenumber sweep and the heated wall at twelve wavenumbers |
| `signed_balance.{json,md}` | `src/signed_balance.py` | the signed balance of both flux components, term by term, reduced with one functional over the band, and the sign fractions of each part of the removal |
| `lag_decomposition.{json,md,npz}` | `src/lag_decomposition.py` | the lag of each flux component behind its production, split into the parts due to production, transport and the relaxation-advection factor |
| `lag_two_term_closure.json` | `src/lag_two_term_closure.py` | the lag splits of each realization at `kh = 2` and the closure of the two-term chain behind total production |
| `calibration_identifiability.{json,md,npz}` | `src/calibration_identifiability.py` | what one-term and two-term regressions of the removal term identify from uniform heating alone and with one modulated wavenumber added |
| `calibration_long_waves.{json,md}` | `src/calibration_long_waves.py` | the same calibrations tested on every modulated case of the long-wave run |
| `closure_classes.{json,md}` | `src/closure_classes.py` | relaxation, algebraic, gradient-diffusion and eddy-diffusivity closures calibrated on uniform heating and tested under streamwise-periodic heating |
| `quadratic_form.{json,md}` | `src/quadratic_form.py` | the algebraic flux of Abe & Suga (2001) built on quadratic products of the Reynolds stresses: its coefficient, its scores on the long runs and its coefficient in the public databases |
| `quadratic_form_closure_classes.{json,md}` | `src/quadratic_form_closure_classes.py` | the same form scored on the cases and with the scorer of `closure_classes.py` |
| `wall_heat_flux.{json,md}`, `wall_heat_flux_strip_gaussian.npz`, `wall_heat_flux_strip_raised_cosine.npz` | `src/wall_heat_flux.py` | wall heat flux under a streamwise-varying wall temperature, its numerical sensitivity, the coupled test of the closures and a localized heating by superposition |
| `conventional_rate.{json,md}` | `src/conventional_rate.py` | the rate under streamwise-periodic heating against the rate under conventional heating, and the flux rebuilt as a first-order response |
| `response_profiles.{json,npz}` | `src/response_profiles.py` | wall-normal profiles of the local removal rate over the conventional rate, with the heights near a zero of the flux left out, and the flux rebuilt from production and transport |
| `response_profile_checks.{json,md}` | `src/response_profile_checks.py` | checks of the rule that leaves those heights out, and of the streamwise phase statistics the figures print |
| `removal_time_scales.json` | `src/removal_time_scales.py` | local two-term models of the streamwise removal term with a mechanical, a mixed and a thermal time scale, calibrated on the uniform members of R1 (Table S13) |
| `partner_rate_checks.json` | `src/partner_rate_checks.py` | which rate of a pair's own uniform member gives which reconstruction error |
| `conventional_rate_checks.json` | `src/conventional_rate_checks.py` | where the bound of the conventional rate profile acts in each run, and the populations behind four printed statements |
| `rate_laws_and_prediction.{json,md,npz}` | `src/rate_laws_and_prediction.py` | removal rates in seven public DNS and the present DNS in several scalings, and the heat transfer of twelve public DNS predicted from their velocity statistics |
| `prediction_baselines.{json,md,npz}` | `src/prediction_baselines.py` | baselines and variants of that prediction: a measured turbulent Prandtl number profile, the quadratic form, rounded constants, the band of the robustness test |
| `stress_budget_similarity.{json,md,npz}` | `src/stress_budget_similarity.py` | the removal rates against the budgets of `<uu>` and `<uv>` |
| `kasagi_database.{json,md,npz}` | `src/kasagi_database.py` | the ninth budget database (Kasagi, Tomita & Kuroda 1992) and the rate profiles of all nine databases |
| `database_budget_closure.{json,md}` | `src/database_budget_closure.py` | closure of the budgets behind the rate comparison, and how precisely they fix a departure of the measured rate from the rate of the `<uu>` budget |
| `rate_spreads.{json,npz}` | `src/rate_spreads.py` | spread between the nine databases of the two removal rates on their local scales and in wall units |
| `closure_constants_recipe.json` | `src/closure_constants_recipe.py` | how the four constants of the recommended closure are obtained, with the samples, heights and weights |
| `closure_input_checks.json` | `src/closure_input_checks.py` | the transport fit as printed, the sensitivity to the wall-normal transport coefficient, the eddy viscosity of the external targets, correlation of the calibration inputs, the rate-law change, the outer coefficient, residual ceilings and the breaches of a recorded interval |
| `sign_and_ranking_checks.json` | `src/sign_and_ranking_checks.py` | the sign of the departure of every bulk-heated band rate ratio with its uncertainty, local extrema, where the slow pressure supplies flux, the short-wave sample of Figure 10, the ranking of the closures and the budget pairs |

## The run at `Re_tau = 395`, the long waves and the short runs

| record | written by | content |
|---|---|---|
| `validation_<run>.{json,md}` | `src/re_tau_395_validation.py` | validation of the run at `Re_tau = 395` (all 32 blocks, blocks 1-16, and the late ranges 17-32, 17-24, 25-32, 25-28, 29-32) on its uniform members |
| `late_stationarity_re_tau_395.json` | `src/late_stationarity.py` | stationarity test of the uniform-heat-flux scalar over the late blocks |
| `short_run_validation.{json,md}` | `src/short_run_validation.py` | the fine-grid run and the small-box run against the production runs |
| `own_dissipation_rates.{json,npz}` | `src/own_dissipation_rates.py` | removal-rate coefficients of the runs that accumulated their own dissipation rate |
| `prediction_scores_<run>.{json,md}` | `src/prediction_scores.py` | the long-wave run, blocks 1-16 and blocks 1-32 of the run at `Re_tau = 395` compared with the predictions recorded for them |
| `prediction_statements_<run>.{json,md}` | `src/prediction_statements.py` | each recorded statement scored as worded on all its eligible rows, with the first scoring beside it |
| `long_run_profiles_<run>.{json,npz}` | `src/long_run_profiles.py` | per-case profiles and band quantities of the two long runs that the scores do not store |
| `wall_flux_phase.{json,md}` | `src/wall_flux_phase.py` | wall heat flux of the heated wall in every run that Figure 8 draws, with the uncertainty of its phase |

## Closure comparisons and verification

| Record | How it is produced |
|---|---|
| `wavelength_comparison.{json,md}` | `src/wavelength_comparison.py` compares all 38 modulated cases and the uniform controls used in Figure 10. |
| `closure_classes_extended.{json,md}` and `closure_regression.json` | `src/closure_classes.py` adds the two-constant closure at matched conditions. `src/closure_regression.py` verifies all 6,698 earlier numerical entries and independently recomputes the heated-wall case. |
| `calibration_sensitivity.{json,md}` | `src/calibration_sensitivity.py` compares the baseline and eight changes to its calibration on the same sweeps and twelve independent targets (Table S15). |
| `published_closures.{json,md}` | `src/published_closures.py` compares the fitted quadratic coefficient with readings of Abe and Suga's Fig. 8 and evaluates the published gradient-diffusion form. |
| `target_profile_errors.{json,md}` | `src/target_profile_errors.py` tabulates the inner-layer error, peak flux error and Nusselt error for Figure 7 and Table S14. |
| `solver_verification.{json,md}` | `src/solver_verification.py` recounts archived CPU and GPU measurements and evaluates flux recovery using measured terms (Table S1). |
| `rate_imbalance.json` | `src/figures/rate_imbalance.py` gives the range of changes across the points of Figure 6(a) when budget imbalance counts as removal. |

## Figures, tables and numbers

| record | written by | content |
|---|---|---|
| `fig01_waveforms.{json,npz}` | `src/figures/fig01_data.py` | the profiles of Figure 1(b,c) |
| `fig01_slice.{npz,json}` | (tracked record) | the instantaneous streamwise velocity fluctuation of Figure 1(a): a plane extracted from the final flow state of realization 1, which is not distributed |
| `fig02_validation_profiles.{json,npz}` | `src/figures/fig02_data.py` | the profiles of the present DNS behind the validation of Figure 2 (the reference profiles are read from the public databases when the figure is drawn) |
| `tab1_simulations.json` ... `tab4_closures.json` | `src/tables/tab1_simulations.py` ... `tab4_closures.py` | the cells of Tables I, II, III and V, each with its unrounded value, format and source |
| `supplement_tables.json` | `src/tables/supplement_tables.py` | the cells of the tables and numbers of the supplemental material |
| `design_values.json`, `text_constants.json` | `src/design_values.py`, `src/text_constants.py` | design values of the simulations read from the run records, and the presentation constants of the text, each with its source |
| `numbers.json`, `numbers.tex` | `src/numbers/write_numbers.py` | every number of the paper: value, printed text, the results file and key it comes from and the SHA-256 of that file; `numbers.tex` defines each as a LaTeX macro under the name the manuscript uses |

## Names in the tables

`ref1` ... `ref8` and `wall_ref` are the uniform members of the nine pairs, `dev1` ... `dev8` and `wall_dev` the
modulated members (`_k0p5` and the like give the heating wavenumber `kh`, `wall_k<n>` the heated wall at
`kh = 0.5 n`, `src_k<kh>` the modulated volumetric source); `F1_A` is uniform wall heat flux and `F1_B` uniform
volumetric heating. `R1` ... `R6` are the six velocity realizations and `R7` the realization advanced in double
precision. `K`, `H`, `R` followed by a Reynolds number are the Kawamura, Hoyas-group and Sapienza DNS, `Kasagi150` the DNS of Kasagi,
Tomita & Kuroda, and `present` the DNS of this study. The closures: `REL-CONV`
relaxation with the rate profiles r₀(y) of the uniform-heat-flux scalar of the same run, `REL-CONST` relaxation with the two rate constants,
`ALG` the same without advection, `GGDH-PUB` gradient diffusion with `C_theta = 0.3`, `EDD-PRT` an eddy diffusivity
with `Pr_t = 0.85`, `QUAD` the quadratic form of Abe & Suga, `LAM` the solution without turbulent flux. Run names
are those of `data/README.md`.

The `.npz` files of `rate_laws_and_prediction`, `prediction_baselines`, `stress_budget_similarity`,
`kasagi_database`, `rate_spreads` and `fig02_validation_profiles` hold quantities computed here (predicted
profiles, rate coefficients, the profiles of the present DNS); they do not hold the public profiles themselves.
