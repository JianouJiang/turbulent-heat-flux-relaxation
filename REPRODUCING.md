# Reproducing the results

## Checking the reported equations and data

After retrieving the run moments and reference profiles, run the following commands from the repository root.
The tracked results include the inputs and coefficient values.

| Command | Comparison |
|---|---|
| `python3 src/engineering_inputs.py` | Heater pitch and height, matched DNS amplitudes and solver denominator floors. |
| `python3 src/equation_replay.py` | Two-component transport equations, five archived flux and temperature profiles, twelve uniform-heating targets, measured drive and phase averages. |
| `python3 src/calibration_validation.py` | Paired calibration inputs, wall-distance cutoff and validation profiles against their original DNS references. |
| `python3 src/reconstruction_checks.py` | The drive-reconstruction bound, the runs in the short-wave comparison and the wall-coordinate convention. |

The four commands are also part of `src/run_all.py`. Figure 1 uses the same measured midspan velocity plane in all three channel sketches.

## What is here and what is not

| | in this repository | |
|---|---|---|
| the closure and the five-minute example | yes, `closure/`, `examples/` | run from a fresh clone, no staging needed |
| analysis code, figures, tables, number writer | yes, `src/`, `src/figures/`, `src/tables/`, `src/numbers/` | NumPy, SciPy and Matplotlib only |
| the DNS solver, driver and verification suites | yes, `src/solver/` and `tests/solver/` | PyTorch |
| derived records behind every number | yes, `results/` | regenerated from this repository |
| the numbers of the paper as LaTeX macros | yes, `results/numbers.tex`, `results/numbers.json` | regenerated from `results/` |
| the figures and table fragments of the paper | written to `output/` (not tracked) | `python3 src/run_all.py` |
| public DNS statistics of six databases | **no** | third-party data; `data/fetch_public_data.py` downloads and verifies them |
| accumulated moments of the simulations and the recorded predictions | **no** (2.2 GB, 21 runs) | release `data-v1` of this repository: `python3 -I data/fetch_dns_moments.py` |
| the manuscript | **no** | |

Everything is run from the repository root. The scripts were run with Python 3.10, NumPy 2.2, SciPy 1.15 and
Matplotlib 3.10, and the parse stages in isolated mode (`-I`, which leaves out the user's site directory) with the
system's NumPy 1.21; the closure, the example and the figure of this page also with NumPy 1.21 and Matplotlib 3.5;
the solver with PyTorch 2.10 (CPU build). `src/figures/check_figures.py`, the last step of
`run_all.py`, also needs `pdfinfo`, `pdffonts`, `pdfimages` and `pdftotext` (poppler-utils).

## 1. The closure and the example

```bash
python3 closure/heat_flux_closure.py     # reference table for an analytic test input; no data needed
python3 examples/quickstart.py           # one public DNS at Re_tau = 1000; downloads 2.6 MB
```

## 2. Public DNS statistics

```bash
python3 -I data/fetch_public_data.py              # 68 files, about 8 MB, into reference_data/, each checked against its SHA-256
python3 -I src/public_databases.py                # parse them once into reference_data/databases_cache.npz
python3 -I src/kasagi_database.py --parse         # the Kasagi database -> reference_data/kasagi_cache.npz
python3 -I src/database_budget_closure.py --parse # the budget tables -> reference_data/budget_tables_cache.npz
```

`-I` runs Python in isolated mode, so that files that came from the network are opened by an interpreter that
loads nothing from the current directory or the user's site directory; the analyses then read the caches (and the
validation scripts read the plain tables of Lee & Moser at `Re_tau = 180` and of Moser, Kim & Mansour with
`numpy.loadtxt`). If your NumPy lives in the user's site directory, drop the `-I` of the parse commands. A provider
that cannot be reached is reported with the address of each file, where to put it and its digest; `--check`
verifies files staged by hand. `data/README.md` lists the databases and the references they ask to be cited. Every
file comes from its provider's public address; none has to be obtained another way.

## 3. Moments of the simulations

```bash
python3 -I data/fetch_dns_moments.py               # all runs and the recorded predictions, 2.2 GB, checked against SHA-256
python3 -I data/fetch_dns_moments.py realization_1 # or only the runs a module needs
python3 src/block_subset.py --all                  # the six block ranges of re_tau_395 -> data/derived_moments/ (1 min, 0.7 GB)
```

Or place the run directories under `data/dns_moments/` (or point `HEATFLUX_DNS_MOMENTS` at them), named as in
`data/README.md`. Each holds `raw_moments.npz` and `result.json`. The loader refuses a run that is not complete, so
a partial copy fails loudly. `block_subset.py` writes `re_tau_395_blocks_1_16` (the first 36 `h/u_tau`, the sample
of the first comparison with the recorded predictions) and the five late ranges of the stationarity test.

## 4. Everything else

```bash
python3 src/run_all.py --list     # the steps, in order, with the command and the files each writes
python3 src/run_all.py            # all of them: results/, results/numbers.{json,tex}, output/tables/, output/figures/
python3 src/run_all.py --from numbers                # or from one step on; --to <step>, --only <step>
```

`run_all.py` runs each command below in turn, stops at the first failure and appends the time and peak memory of
each step to `output/run_all.log`. Each command can also be run on its own once its inputs exist.

| step | command | reads | writes | time | peak memory |
|---|---|---|---|---|---|
| parse_databases | `python3 -I src/public_databases.py` | the downloaded public files | `reference_data/databases_cache.npz` | 1 s | 36 MB |
| parse_kasagi | `python3 -I src/kasagi_database.py --parse` | reference_data/kasagi_thtlab/ | `reference_data/kasagi_cache.npz` | 0 s | 34 MB |
| stress_budget_similarity | `python3 src/stress_budget_similarity.py` | databases cache, realizations 1-6 | `results/stress_budget_similarity.*` | 9 s | 272 MB |
| rate_laws_and_prediction | `python3 src/rate_laws_and_prediction.py` | databases cache, realizations 1-6 | `results/rate_laws_and_prediction.*` | 17 s | 278 MB |
| conventional_rate | `python3 src/conventional_rate.py` | realizations 1-6, wavenumber_sweep, wall_twelve_wavenumbers | `results/conventional_rate.*` | 12 s | 286 MB |
| closure_classes | `python3 src/closure_classes.py` | realizations 1-6, the two wavenumber runs, Lee & Moser | `results/closure_classes.*, closure_classes_extended.*` | 15 s | 409 MB |
| calibration_identifiability | `python3 src/calibration_identifiability.py` | realizations 1-6, the two wavenumber runs | `results/calibration_identifiability.*` | 27 s | 413 MB |
| wall_heat_flux | `python3 src/wall_heat_flux.py` | realizations 1-7, wall_twelve_wavenumbers, the seven grid, time-step and precision runs | `results/wall_heat_flux*` | 21 s | 571 MB |
| removal_relaxation | `python3 src/removal_relaxation.py` | realizations 1-7, the two wavenumber runs | `results/removal_relaxation.*` | 118 s | 320 MB |
| lag_decomposition | `python3 src/lag_decomposition.py` | realizations 1-7, the two wavenumber runs | `results/lag_decomposition.*` | 102 s | 423 MB |
| lag_two_term_closure | `python3 src/lag_two_term_closure.py` | realizations 1-7, lag_decomposition.json | `results/lag_two_term_closure.json` | 11 s | 284 MB |
| signed_balance | `python3 src/signed_balance.py` | realizations 1-6, removal_relaxation.json | `results/signed_balance.*` | 10 s | 276 MB |
| response_profiles | `python3 src/response_profiles.py` | realizations 1-6, the two wavenumber runs | `results/response_profiles.*` | 12 s | 287 MB |
| kasagi_database | `python3 src/kasagi_database.py` | kasagi cache, databases cache, realizations 1-6, stress_budget_similarity.json | `results/kasagi_database.*` | 10 s | 272 MB |
| short_run_validation | `python3 src/short_run_validation.py` | wall_twelve_wavenumbers(_fine_grid), small_box, wavenumber_sweep, realizations 1-6, timestep runs, databases cache | `results/short_run_validation.*` | 49 s | 1367 MB |
| validation_re_tau_395 | `python3 src/re_tau_395_validation.py re_tau_395 12` | re_tau_395, Moser-Kim-Mansour, databases cache | `results/validation_re_tau_395.*` | 13 s | 733 MB |
| validation_re_tau_395_blocks_1_16 | `python3 src/re_tau_395_validation.py re_tau_395_blocks_1_16 12` | re_tau_395_blocks_1_16, Moser-Kim-Mansour, databases cache | `results/validation_re_tau_395_blocks_1_16.*` | 11 s | 527 MB |
| validation_re_tau_395_blocks_17_32 | `python3 src/re_tau_395_validation.py re_tau_395_blocks_17_32 48` | re_tau_395_blocks_17_32, Moser-Kim-Mansour, databases cache | `results/validation_re_tau_395_blocks_17_32.*` | 11 s | 527 MB |
| validation_re_tau_395_blocks_17_24 | `python3 src/re_tau_395_validation.py re_tau_395_blocks_17_24 48` | re_tau_395_blocks_17_24, Moser-Kim-Mansour, databases cache | `results/validation_re_tau_395_blocks_17_24.*` | 10 s | 423 MB |
| validation_re_tau_395_blocks_25_32 | `python3 src/re_tau_395_validation.py re_tau_395_blocks_25_32 66` | re_tau_395_blocks_25_32, Moser-Kim-Mansour, databases cache | `results/validation_re_tau_395_blocks_25_32.*` | 10 s | 424 MB |
| validation_re_tau_395_blocks_25_28 | `python3 src/re_tau_395_validation.py re_tau_395_blocks_25_28 66` | re_tau_395_blocks_25_28, Moser-Kim-Mansour, databases cache | `results/validation_re_tau_395_blocks_25_28.*` | 9 s | 372 MB |
| validation_re_tau_395_blocks_29_32 | `python3 src/re_tau_395_validation.py re_tau_395_blocks_29_32 75` | re_tau_395_blocks_29_32, Moser-Kim-Mansour, databases cache | `results/validation_re_tau_395_blocks_29_32.*` | 9 s | 372 MB |
| late_stationarity | `python3 src/late_stationarity.py` | validation_re_tau_395_blocks_*.json, databases cache | `results/late_stationarity_re_tau_395.json` | 6 s | 295 MB |
| fig02_data | `python3 src/figures/fig02_data.py` | realizations 1-6, wall_twelve_wavenumbers(_fine_grid), re_tau_395 and its late ranges, validation records, late_stationarity | `results/fig02_validation_profiles.*` | 25 s | 731 MB |
| parse_budget_tables | `python3 -I src/database_budget_closure.py --parse` | reference_data/ (Kawamura, Hoyas, Lee & Moser), kasagi cache | `reference_data/budget_tables_cache.npz` | 0 s | 35 MB |
| database_budget_closure | `python3 src/database_budget_closure.py` | budget-tables cache, kasagi_database.json, stress_budget_similarity.json, fig02_validation_profiles.npz | `results/database_budget_closure.*` | 0 s | 29 MB |
| rate_spreads | `python3 src/rate_spreads.py` | kasagi_database.*, rate_laws_and_prediction.json, stress_budget_similarity.json | `results/rate_spreads.*` | 5 s | 28 MB |
| own_dissipation_rates | `python3 src/own_dissipation_rates.py` | long_waves, wall_twelve_wavenumbers_fine_grid, small_box, re_tau_395 (and blocks 1-16), validation records | `results/own_dissipation_rates.*` | 12 s | 710 MB |
| prediction_scores_long_waves | `python3 src/prediction_scores.py long_waves` | long_waves, its recorded predictions, wall_heat_flux.json | `results/prediction_scores_long_waves.*` | 16 s | 358 MB |
| prediction_scores_re_tau_395 | `python3 src/prediction_scores.py re_tau_395` | re_tau_395, its recorded predictions, wall_heat_flux.json | `results/prediction_scores_re_tau_395.*` | 13 s | 508 MB |
| prediction_scores_re_tau_395_blocks_1_16 | `python3 src/prediction_scores.py re_tau_395_blocks_1_16` | re_tau_395_blocks_1_16, its recorded predictions, wall_heat_flux.json | `results/prediction_scores_re_tau_395_blocks_1_16.*` | 12 s | 301 MB |
| prediction_statements | `python3 src/prediction_statements.py` | recorded predictions, prediction_scores_*.json, data/first_scoring/ | `results/prediction_statements_*` | 0 s | 33 MB |
| long_run_profiles | `python3 src/long_run_profiles.py long_waves re_tau_395 re_tau_395_blocks_1_16` | the two long runs, recorded predictions, prediction_scores_*.json | `results/long_run_profiles_*` | 25 s | 900 MB |
| response_profile_checks | `python3 src/response_profile_checks.py` | response_profiles.*, long_run_profiles_*, removal_relaxation.*, lag_two_term_closure.json, conventional_rate.json | `results/response_profile_checks.*` | 24 s | 687 MB |
| calibration_long_waves | `python3 src/calibration_long_waves.py` | realization_1, long_waves | `results/calibration_long_waves.*` | 7 s | 438 MB |
| quadratic_form | `python3 src/quadratic_form.py` | the two long runs, recorded predictions, prediction_scores_*.json, stress_budget_similarity.json, databases cache | `results/quadratic_form.*` | 11 s | 505 MB |
| quadratic_form_closure_classes | `python3 src/quadratic_form_closure_classes.py` | realizations 1-6, quadratic_form.json, closure_classes.json | `results/quadratic_form_closure_classes.*` | 13 s | 303 MB |
| prediction_baselines | `python3 src/prediction_baselines.py` | databases cache, realizations 1-6, rate_laws_and_prediction.json, quadratic_form.json | `results/prediction_baselines.*` | 21 s | 393 MB |
| wall_flux_phase | `python3 src/wall_flux_phase.py` | every run with a heated wall, wall_heat_flux.json, short_run_validation.json, prediction_scores_*.json | `results/wall_flux_phase.*` | 15 s | 712 MB |
| partner_rate_checks | `python3 src/partner_rate_checks.py` | realizations 1-6, re_tau_395 (and blocks 1-16), conventional_rate.json | `results/partner_rate_checks.json` | 16 s | 679 MB |
| closure_input_checks | `python3 src/closure_input_checks.py` | realization_1, the long runs, most records above | `results/closure_input_checks.json` | 40 s | 789 MB |
| closure_constants_recipe | `python3 src/closure_constants_recipe.py` | realizations 1-6, removal_relaxation.json, lag_two_term_closure.json, prediction_baselines.json | `results/closure_constants_recipe.json` | 10 s | 430 MB |
| sign_and_ranking_checks | `python3 src/sign_and_ranking_checks.py` | every run of Table I, most records above | `results/sign_and_ranking_checks.json` | 62 s | 610 MB |
| conventional_rate_checks | `python3 src/conventional_rate_checks.py` | every run of Table I, most records above | `results/conventional_rate_checks.json` | 31 s | 618 MB |
| fig01_data | `python3 src/figures/fig01_data.py` | realizations 1-6 | `results/fig01_waveforms.*` | 9 s | 271 MB |
| tab1_simulations | `python3 src/tables/tab1_simulations.py` | the run records (result.json) | `results/tab1_simulations.json, output/tables/tab1_simulations.tex` | 0 s | 32 MB |
| design_values | `python3 src/design_values.py` | run records, tab1_simulations.json and several records | `results/design_values.json` | 0 s | 29 MB |
| text_constants | `python3 src/text_constants.py` | conventional_rate.json, wall_flux_phase.json, prediction_scores_*.json | `results/text_constants.json` | 0 s | 27 MB |
| tab2_databases | `python3 src/tables/tab2_databases.py` | kasagi_database.json, database_budget_closure.json | `results/tab2_databases.json, output/tables/tab2_databases.tex` | 0 s | 28 MB |
| tab3_response | `python3 src/tables/tab3_response.py` | records of the response analyses and the recorded predictions | `results/tab3_response.json, output/tables/tab3_response.tex` | 0 s | 35 MB |
| tab4_closures | `python3 src/tables/tab4_closures.py` | prediction_scores_*.json, quadratic_form.json, design_values.json | `results/tab4_closures.json, output/tables/tab4_closures.tex, output/tables/tab_closuredefs.tex` | 0 s | 28 MB |
| removal_time_scales | `python3 src/removal_time_scales.py` | realizations 1-6 | `results/removal_time_scales.json` | 13 s | 760 MB |
| wavelength_comparison | `python3 src/wavelength_comparison.py` | prediction scores and fitted quadratic coefficients | `results/wavelength_comparison.*` | 0 s | 31 MB |
| closure_regression | `python3 src/closure_regression.py` | baseline and extended classes, calibration recipe and R2–R6 | `results/closure_regression.json` | 7 s | 309 MB |
| calibration_sensitivity | `python3 src/calibration_sensitivity.py` | uniform-heating calibration sample, wavelength sweeps and the twelve targets | `results/calibration_sensitivity.*` | 20 s | 772 MB |
| published_closures | `python3 src/published_closures.py` | quadratic coefficients, target predictions and the digitized numerical readings | `results/published_closures.*` | 0 s | 32 MB |
| solver_verification | `python3 src/solver_verification.py` | dated test records, run-source hashes, closure recovery and wall flux | `results/solver_verification.*` | 0 s | 31 MB |
| target_profile_errors | `python3 src/target_profile_errors.py` | uniform-target prediction scores | `results/target_profile_errors.*` | 0 s | 30 MB |
| rate_imbalance | `python3 src/figures/rate_imbalance.py` | the Figure 6 panel data | `results/rate_imbalance.json` | 1 s | 60 MB |
| supplement_tables | `python3 src/tables/supplement_tables.py` | the records of every analysis, databases cache | `results/supplement_tables.json, output/tables/supp_*.tex` | 0 s | 41 MB |
| numbers | `python3 src/numbers/write_numbers.py` | every results file, the recorded predictions, data/first_scoring/ | `results/numbers.json, results/numbers.tex` | 5 s | 60 MB |
| fig01_overview | `python3 src/figures/fig01_overview.py` | records of `results/` (README.md) | `output/figures/fig01_overview.pdf` | 27 s | 220 MB |
| fig02_validation | `python3 src/figures/fig02_validation.py` | records of `results/` (README.md) | `output/figures/fig02_validation.pdf` | 8 s | 143 MB |
| fig03_rates | `python3 src/figures/fig03_rates.py` | records of `results/` (README.md) | `output/figures/fig03_rates.pdf` | 9 s | 144 MB |
| fig04_phases | `python3 src/figures/fig04_phases.py` | records of `results/` (README.md) | `output/figures/fig04_phases.pdf` | 4 s | 128 MB |
| fig05_response | `python3 src/figures/fig05_response.py` | records of `results/` (README.md) | `output/figures/fig05_response.pdf` | 7 s | 132 MB |
| fig06_second_re | `python3 src/figures/fig06_second_re.py` | records of `results/` (README.md) | `output/figures/fig06_second_re.pdf` | 5 s | 136 MB |
| fig07_closures | `python3 src/figures/fig07_closures.py` | records of `results/` (README.md) | `output/figures/fig07_closures.pdf` | 12 s | 164 MB |
| fig08_wall_heat_flux | `python3 src/figures/fig08_wall_heat_flux.py` | records of `results/` (README.md) | `output/figures/fig08_wall_heat_flux.pdf` | 8 s | 145 MB |
| fig09_calibration | `python3 src/figures/fig09_calibration.py` | records of `results/` (README.md) | `output/figures/fig09_calibration.pdf` | 7 s | 128 MB |
| fig10_higher_re | `python3 src/figures/fig10_higher_re.py` | records of `results/` (README.md) | `output/figures/fig10_higher_re.pdf` | 6 s | 128 MB |
| check_figures | `python3 src/figures/check_figures.py` | the ten figures and their records | `output/figures/figure_checks.{json,md}` | 3 s | 66 MB |

Times and peak resident memory are representative workstation measurements. `output/run_all.log` records each
step on the current machine. The bootstrap stages take the most time.

Figure filenames retain the analysis numbering. `fig10_higher_re.pdf` is printed Figure 7 and
`fig07_closures.pdf` is printed Figure 10. Table IV is `tab_closuredefs.tex` and Table V is `tab4_closures.tex`.
The 16 supplemental table fragments below are in `output/tables/`.

| Printed table | Fragment | Printed table | Fragment |
|---|---|---|---|
| S1 | `supp_s1_verification.tex` | S9 | `supp_s5_prandtl.tex` |
| S2 | `supp_s1_sensitivity.tex` | S10 | `supp_s5_datasets.tex` |
| S3 | `supp_s1_refined.tex` | S11 | `supp_s6_box.tex` |
| S4 | `supp_s2_validation.tex` | S12 | `supp_s6_statements.tex` |
| S5 | `supp_s3_signs.tex` | S13 | `supp_s7_timescales.tex` |
| S6 | `supp_s3_balance.tex` | S14 | `supp_s7_targets.tex` |
| S7 | `supp_s4_pairs.tex` | S15 | `supp_s7_rcsens.tex` |
| S8 | `supp_s4_cases.tex` | S16 | `supp_s8_strip.tex` |

Shared code: `channel_moments.py` (loading of the moments, the heat-flux budget, band averages, resampling, the
locations of data and results), `public_databases.py`, `kawamura_format.py` and `kasagi_format.py` (readers of the
public files). Uncertainty is given as the range over the six realizations and as the 95% half-width under
resampling of the blocks of a run. The resampling uses fixed seeds, so a rerun gives the same numbers.

Locations can be changed with environment variables: `HEATFLUX_REFERENCE_DATA` (public data), `HEATFLUX_DNS_MOMENTS`
(runs), `HEATFLUX_DERIVED_MOMENTS` (block ranges), `HEATFLUX_RESULTS` (derived records, numbers) and
`HEATFLUX_OUTPUT` (figures, tables, `run_all.log`).

## 5. The recorded predictions

The predictions for the modulated cases of `long_waves`, of the first 16 blocks of `re_tau_395` and of all its 32
blocks were written before those cases were analysed, from the uniform members only; they are in the release, with
the SHA-256 digests recorded at the time (data/README.md).

```bash
python3 src/prediction_scores.py long_waves               # checks the digests of the recorded files, then scores them
python3 src/prediction_scores.py re_tau_395_blocks_1_16   # the first comparison, on the first 36 h/u_tau
python3 src/prediction_scores.py re_tau_395               # the same realization averaged over 72 h/u_tau
python3 src/prediction_statements.py                      # every recorded statement as worded, beside the first scoring
python3 src/predictions.py long_waves                     # writes the predictions again, to output/predictions/
```

`prediction_scores.py` reads only the recorded files. `predictions.py` writes the predictions again from the same
inputs, to `output/predictions/`, so that they can be compared with the recorded ones; it never writes over them.
The first comparison of `long_waves` and of the first 16 blocks was scored with an earlier version of the scorer,
whose output is kept in `data/first_scoring/` (data/README.md); `prediction_statements.py` reads both.

## 6. What was checked

- **Rebuild from released inputs.** Starting with the Figure 1 velocity slice, the verified inputs and
  empty results and output directories, the pipeline regenerates the paper. The 82 JSON/NPZ records
  agree with the repository within relative tolerance 1e-9 and absolute tolerance 1e-12. All ten figure
  pages match the numbered manuscript archive pixel for pixel at 144 dpi.
- **Manuscript comparison.** The number registry contains 3,594 definitions. Their names and rendered
  values were compared with the PRF manuscript and supplement. After building the analyses, run
  `python3 src/numbers/write_numbers.py --check` to verify the two registry files.
- **Figures and tables.** The comparison covers ten rendered figure pages and all 21 LaTeX table fragments
  (five main and sixteen supplemental). PDF rendering metadata and TeX generator comments are excluded.
- **The 36-unit average at `Re_tau = 395`.** The release extracts the first 16 blocks from the
  completed 32-block run. The original first-scoring record was made when 16 blocks were available.
  The two source-status fields describe that difference. The blocks and scored values agree.
- **Baseline closure.** The original closure result and table retain their release digests. The regression
  checks all 6,698 numerical leaves against the expanded comparison and recomputes the heated-wall case.
- **Dated measurements.** The tests and the comparison with digitized literature data are documented in
  [data/README.md](data/README.md). The tests use small grids. The supplied numerical readings permit
  regeneration of the published closure comparison without redistributing the article.
- **Recorded predictions.** `src/prediction_scores.py` reproduces the recorded scores of the three comparisons,
  including the first comparison on the first 36 `h/u_tau` of `re_tau_395`, and its case rows equal those of the
  first scoring in `data/first_scoring/`; the digests of the recorded files are unchanged before and after.
  `src/predictions.py` writes the same predictions again from the same inputs: the `.npz` files are identical byte
  for byte to the recorded ones and the `.json` files agree in every number (the text of `definition` differs).
- **Reproducibility of the files.** A rerun gives the same numbers. With another number of threads of the
  linear-algebra library the last digits of some resampled quantities change (relative difference below 1e-13),
  and so do entries that are zero up to round-off (for example `closure_of_split` in `lag_decomposition.json`, of
  order 1e-14 degrees). After regenerating, compare values, not checksums.
- **Public data.** `data/fetch_public_data.py` downloaded each of the 68 files and verified its digest in a fresh
  copy of the repository; the three caches parsed there are identical to those the records were computed from.
- **Closure and example.** `closure/heat_flux_closure.py` and `examples/quickstart.py` were run in a fresh clone,
  without simulation data, and print the output shown in README.md. With its three-decimal constants the closure
  returns the predictions recorded in `results/rate_laws_and_prediction.json` (form CONST) for the twelve public
  cases to within 0.01 percentage point (checked when the closure was added; neither has changed since).
- **Solver.** See the next section: the files were checked on small grids on a CPU, and the installation test
  below was run again with the files of this repository. The following command runs the five small-grid CPU suites on the repository solver. Install PyTorch for the
active Python environment first. The runner writes a JSON for each suite in `output/verification/` and
exits with an error if a suite fails. Expected counts are 12 operator and velocity checks, 10 multiscalar
checks, 15 pressure-split checks, and 3 controlled-step checks in each precision.

```bash
python3 tests/solver/run_checks.py
```

The measurements used in Table S1 are dated 29 November 2026. The five suites ran on each CPU solver
build (43 checks per build). The production solver ran the multiscalar and two controlled-step suites
on an NVIDIA A100 (16 executions). In total the 13 records contain 102 check executions.
The packaged solver also has the small-grid restart comparisons above.

The four
later runs (`long_waves`, `wall_twelve_wavenumbers_fine_grid`, `small_box`, `re_tau_395`) were made with an extended
version of the driver (other Reynolds numbers and boxes, sampling interval in time units, waves longer than the box
carried as envelopes); that driver is not yet part of this repository.

## Units and conventions

Lengths are in channel half-heights `h`, velocities in the friction velocity `u_tau`, times in `h/u_tau`.
Distances from the wall written `y+`, and everything in `closure/` and in the database readers, are in wall
units. Statistics of a scalar heated periodically along the flow are complex amplitudes of `exp(ikx)`; `kh` is
the heating wavenumber times `h`. The averaging band of most scores is `5 <= y+ <= 60`. The docstring of
`src/channel_moments.py` gives the definitions of the removal term, its parts and the rates.
