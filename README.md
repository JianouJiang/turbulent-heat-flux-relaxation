# Turbulent heat-flux relaxation in a plane channel under streamwise-periodic heating and data-driven closure calibration

Companion code and derived records for the manuscript by **Jianou Jiang** and **Budimir Rosic**
(Department of Engineering Science, University of Oxford), in preparation for *Physical Review Fluids*.

## What the study does

Direct numerical simulation of plane channel flow of air (`Pr = 0.71`) at `Re_tau = 180` and `Re_tau = 395`, in
which passive scalars share one velocity field and differ only in a streamwise-periodic variation of their
heating. Because the scalars see the same turbulence, any difference between the two members of a pair is caused by
that variation alone. For every scalar the budget of the turbulent heat flux is measured term by term; the rate at
which pressure and dissipation remove each flux component under uniform heating is compared with nine DNS
databases up to `Re_tau = 5000`; and closures calibrated on uniform heating are tested under streamwise-periodic
heating, at both Reynolds numbers, against predictions recorded before the comparison.

## Try it in five minutes

```bash
git clone https://github.com/JianouJiang/turbulent-heat-flux-relaxation.git
cd turbulent-heat-flux-relaxation
python3 -m pip install -r requirements.txt     # NumPy, SciPy, Matplotlib
python3 examples/quickstart.py
```

The example downloads two public data sets (about 2.6 MB, checksum verified), gives the closure
below the velocity statistics of a channel flow at `Re_tau = 1000` and compares the predicted
heat transfer with the DNS of that flow. Nothing is fitted in the example: the constants of the
closure come from the simulation at `Re_tau = 180`.

```
                                            DNS           closure          baseline
Nusselt number                           83.175    81.742 ( -1.7%)    87.438 ( +5.1%)
peak streamwise heat flux <u theta>+      6.556     6.822 ( +4.1%)     2.059 (-68.6%)
centreline temperature T+                19.291    19.908 ( +3.2%)    18.546 ( -3.9%)
```

![Mean temperature and streamwise heat flux at Re_tau = 1000: DNS, closure and baseline](figures/closure_at_re1000.png)

*Output of the example. Dots: DNS of the Hoyas group. Blue: the closure, given the velocity
statistics only. Orange: turbulent Prandtl number 0.85 with the gradient-diffusion hypothesis for
the streamwise flux.* See [examples/README.md](examples/README.md) for what is downloaded and
how to run it offline.

## The closure

For a plane channel heated uniformly along the flow, given the mean velocity `U`, the Reynolds
stresses `<uu>`, `<vv>`, `<uv>` and the dissipation rate `eps` in wall units:

```
removal rates    r_x = c_x eps/<uu>,       c_x = 2.26          streamwise flux  F_x = <u theta>
                 r_y = c_y <vv>/nu_t,      c_y = 0.97          wall-normal flux F_y = <v theta>
                 nu_t = -<uv>/(dU/dy)
transport        D_i = nu_t/sigma_i + (1 + 1/Pr)/2,            sigma = (0.83, 0.76)

heat balance     (1/Pr) dT/dy - F_y = Q(y)
wall-normal      r_y F_y - d/dy(D_y dF_y/dy) = -<vv> dT/dy
streamwise       r_x F_x - d/dy(D_x dF_x/dy) = -<uv> dT/dy - F_y dU/dy
```

`Q(y)` is the total heat flux fixed by the heating, for a uniform wall heat flux or for uniform
volumetric heating. The code keeps one more digit of each constant (2.256, 0.968; 0.825, 0.755).
The coefficients are constant. The removal rates vary with the local velocity statistics.
For a streamwise Fourier mode, the flux operator includes mean advection $ikU$, molecular diffusion
$\alpha k^2$ and wall-normal diffusion. The streamwise equation also contains shear production
$-U'q_y$. The reconstruction and coupled prediction can be repeated with
`python3 src/equation_replay.py`. [Two-component equations](closure/transport_equations.tex)

```python
from closure.heat_flux_closure import predict, gradient_diffusion_baseline, first_order_response

# profiles over half the channel in wall units, from the first point off the wall to the centreline
out = predict(y, U, uu, vv, uv, eps, re_tau=1000.0, heating='flux')     # or heating='source'
out['T'], out['flux_x'], out['flux_y'], out['nusselt']

base = gradient_diffusion_baseline(y, U, uv, k, eps, re_tau=1000.0)     # Pr_t = 0.85, -0.3 (k/eps) <uv> dT/dy
q = first_order_response(drive, k, U, rate)                             # q = drive/(i k U + r)
```

`closure/heat_flux_closure.py` needs NumPy only; `python3 closure/heat_flux_closure.py` prints a
small reference table for an analytic test input. The closure was calibrated and tested at
`Pr = 0.71`.

## What the records show

1. Under uniform heating, pressure and dissipation remove the streamwise heat flux at about
   `2.3 eps/<uu>` through the buffer layer: the coefficient `c_x = r_x <uu>/eps` is 2.14–2.41 at
   `y+ = 5, 10, 15, 20` and 30 in nine databases from `Re_tau = 150` to 5043 (written on `eps/k`, the same
   rate varies by 43%). In each database the measured rate is 0.92–1.04 times the rate formed
   from the budget of `<uu>`, `[(1 + 1/Pr)/2 eps_11 − phi_11]/<uu>`, which has no adjustable coefficient.
2. When the heating prescribed in the bulk varies periodically along the stream, the band-averaged streamwise
   removal rate stays within 13% of its uniform-heating value, at `Re_tau = 180` and 395; at a heated wall
   it departs from it as the waves shorten.
3. Given the drive measured from the DNS flux budget, the flux is the first-order response of a relaxation at that
   rate carried by the mean flow, alike at both Reynolds numbers at equal wavenumber in wall units.
4. Fitted to uniform heating, the quadratic algebraic form of Abe & Suga gives two to six times the
   streamwise band amplitude at wavelengths of 191–1508 wall units across the long-wave run at `Re_tau = 180`
   and the 32-block run at `Re_tau = 395`; the transported relaxation closure with the two rate constants is within a fifth of the DNS
   amplitude. Across all 38 modulated cases, the two-constant closure has lower profile error than the closure
   with the uniform-heating rate profiles in 34 cases for the streamwise flux and 35 for the wall-normal flux.
5. Regressions of the total removal on uniform heating return coefficients far from those measured; fits to the
   rapid pressure and to the remaining removal do not.
6. With its two rate coefficients and two transport coefficients, and no fitted function of wall distance, the closure gives
   twelve uniformly heated public DNS up to `Re_tau = 5000` a peak streamwise flux +2.9 to
   +7.0% and a Nusselt number −2.9 to −0.2% from the DNS, given each case's
   velocity statistics. Beyond `y+ = 100` the measured coefficient rises above its buffer-layer values, to
   2.73–3.52. Using coefficient profiles from the calibration DNS improves both the streamwise peak and the
   inner-layer profile error over the two-constant closure on all twelve targets. [Target errors](results/target_profile_errors.md)
7. Of the statements recorded before the comparisons, 7 of 12
   held as worded for the long waves at `Re_tau = 180`, and 8 of
   15 at `Re_tau = 395`, on the first 36 `h/u_tau` of averaging as on all 72
   (8 of 15); every statement and its outcome is in
   `results/prediction_statements_<run>.md`.

![Streamwise removal rate in units of eps/<uu> in eight DNS, measured and from the budget of <uu>](figures/rate_law.png)

*Left: the measured rate times `<uu>/eps` in the present DNS at `Re_tau = 180` and in seven public DNS. Right: the
expression from the budget of `<uu>`. Each case is drawn up to half its channel; the tables are in
[results/stress_budget_similarity.md](results/stress_budget_similarity.md). Figure 3 of the paper adds the Kasagi
database at `Re_tau = 150` and the present DNS at `Re_tau = 395`.*

Every number of the paper is one entry of [results/numbers.json](results/numbers.json), with the results file and
key it was read from and the SHA-256 of that file; [results/numbers.tex](results/numbers.tex) defines the same
numbers as LaTeX macros under the names the manuscript uses (for example `\nClBulkPct` is the 13% above).

## The paper, figure by figure

The scripts regenerate the numerical tables, figures, and number definitions from the data release and the public
databases. Table IV is the authored description of the closures. The table below uses the manuscript's printed
numbers. Script and output filenames retain the identifiers used in the analysis. The commands below assume that the data are in place and
that the steps before them have run; `python3 src/run_all.py` runs everything in order (REPRODUCING.md gives the
inputs, the order, the run times and the memory of each step).

| item of the paper | command | writes | reads (in `results/`) |
|---|---|---|---|
| Figure 1 | `python3 src/figures/fig01_overview.py` | `output/figures/fig01_overview.pdf` | fig01_slice.npz (tracked), fig01_waveforms.* (`src/figures/fig01_data.py`) |
| Figure 2 | `python3 src/figures/fig02_validation.py` | `output/figures/fig02_validation.pdf` | fig02_validation_profiles.* (`src/figures/fig02_data.py`), the public databases |
| Figure 3 | `python3 src/figures/fig03_rates.py` | `output/figures/fig03_rates.pdf` | kasagi_database.*, rate_spreads.npz, own_dissipation_rates.npz |
| Figure 4 | `python3 src/figures/fig04_phases.py` | `output/figures/fig04_phases.pdf` | removal_relaxation.npz, response_profiles.npz |
| Figure 5 | `python3 src/figures/fig05_response.py` | `output/figures/fig05_response.pdf` | conventional_rate.json, response_profiles.*, lag_two_term_closure.json, long_run_profiles_long_waves.*, prediction_scores_long_waves.json |
| Figure 6 | `python3 src/figures/fig06_second_re.py` | `output/figures/fig06_second_re.pdf` | conventional_rate.json, response_profiles.json, long_run_profiles_*, prediction_scores_*, the recorded predictions |
| Figure 7 | `python3 src/figures/fig10_higher_re.py` | `output/figures/fig10_higher_re.pdf` | rate_laws_and_prediction.*, prediction_baselines.*, the public databases |
| Figure 8 | `python3 src/figures/fig08_wall_heat_flux.py` | `output/figures/fig08_wall_heat_flux.pdf` | wall_heat_flux.json, wall_heat_flux_strip_gaussian.npz, short_run_validation.json, wall_flux_phase.json |
| Figure 9 | `python3 src/figures/fig09_calibration.py` | `output/figures/fig09_calibration.pdf` | calibration_identifiability.* |
| Figure 10 | `python3 src/figures/fig07_closures.py` | `output/figures/fig07_closures.pdf` | closure_classes_extended.json, wavelength_comparison.json, quadratic_form*.json, prediction_scores_* |
| Table I | `python3 src/tables/tab1_simulations.py` | `output/tables/tab1_simulations.tex`, `results/tab1_simulations.json` | the run records (`result.json`) of every run |
| Table II | `python3 src/tables/tab2_databases.py` | `output/tables/tab2_databases.tex`, `results/tab2_databases.json` | kasagi_database.json, database_budget_closure.json |
| Table III | `python3 src/tables/tab3_response.py` | `output/tables/tab3_response.tex`, `results/tab3_response.json` | conventional_rate.json, response_profiles.json, short_run_validation.json, long_run_profiles_*, prediction_scores_*, design_values.json, text_constants.json, tab1_simulations.json, the recorded predictions |
| Table IV, closure definitions | `python3 src/tables/tab4_closures.py` | `output/tables/tab_closuredefs.tex` | `src/tables/tab_closuredefs.tex`, with references to the paper's number definitions |
| Table V, matched cases | `python3 src/tables/tab4_closures.py` | `output/tables/tab4_closures.tex`, `results/tab4_closures.json` | prediction_scores_*, quadratic_form.json, design_values.json, tab1_simulations.json |
| Tables S1–S16 and the numbers of the supplemental material | `python3 src/tables/supplement_tables.py` | `output/tables/supp_s*.tex`, `results/supplement_tables.json` | the records of every analysis |
| every number of the text, the captions and the tables | `python3 src/numbers/write_numbers.py` | `results/numbers.json`, `results/numbers.tex` | every results file, the recorded predictions, `data/first_scoring/` |

The tables and the supplement print each numeral as a macro of `numbers.tex`, so a fragment is complete once the
number writer has run. `python3 src/figures/check_figures.py` checks the ten figures (printed width, fonts, text
inside the panels, no overlaps); with `--captions <folder> --captions-final` it checks the manuscript captions too.

In the supplement, Tables S1–S4 cover solver verification, restart sensitivity, grid refinement and DNS validation.
S5–S8 give the signs, balance, paired comparisons and per-case results. S9–S12 cover the Prandtl-number
comparison, databases, box size and recorded statements. S13–S16 give removal time scales, independent targets,
calibration sensitivity and reconstructed strip heating. The exact filenames are in [REPRODUCING.md](REPRODUCING.md).

### Names used in the code and the paper

| Code or recorded key | Meaning in the paper |
|---|---|
| `REL-CONST`, or `CONST` for the twelve targets | Relaxation with two rate constants and two transport coefficients fitted on uniform heating at `Re_tau = 180` |
| `REL-CONV`, `REL-ONE` | Relaxation with rate profiles `r₀(y)` of the uniform-heat-flux scalar. The sweeps use their own run. The comparison on R2–R6 uses R1. |
| `REL` in the paired tests | Relaxation with the rates of the uniform member of each pair |
| `SHEAR` in the target records, `COEF-PROF` in the figure style | Relaxation with coefficient profiles `cₓ(y⁺), cᵧ(y⁺)` from `Re_tau = 180`, held beyond `y⁺ = 90` |
| `BUDGET` in the target records | Relaxation with rates inferred from the target velocity budgets |
| `ALG`, `QUAD` | Relaxation without advection, and the quadratic algebraic form of Abe and Suga, respectively |
| `GGDH-PUB`, `EDD-PRT` | Gradient diffusion with `Cθ = 0.3`, and eddy diffusivity with `Prₜ = 0.85`, respectively |

The conventional rate `r₀(y)` is a measured property of the scalar under uniform wall heat flux. It enters the
closure listed as “relaxation, rate profiles `r₀(y)`” in the legends.

## Layout

```
closure/heat_flux_closure.py   the closure, NumPy only
examples/quickstart.py         the five-minute example
data/fetch_public_data.py      downloads and verifies the public DNS statistics (six databases)
data/fetch_dns_moments.py      downloads and verifies the moments of the simulations (release data-v1)
data/first_scoring/            the score files of the first comparison with the recorded predictions
data/README.md                 what data the code needs and how the simulation output is organised
src/                           one module per analysis, the shared module, the database readers, run_all.py
src/figures/                   the ten figures of the paper and the data files they draw
src/tables/                    Tables I–V and the tables of the supplemental material
src/numbers/                   the number writer and its registries (numbers.json, numbers.tex)
src/solver/                    the DNS solver, the accumulation of moments, the driver, an example job script
tests/solver/                  reproducible small-grid verification suites (PyTorch)
results/                       derived records (JSON, Markdown, NPZ) written by the modules in src/
figures/                       the two figures of this page
output/                        (not tracked) figures and table fragments of the paper, written by the scripts
```

## Reproducing

[REPRODUCING.md](REPRODUCING.md) gives the commands, what each module needs and writes, the run times, and what
was run to check this repository.

## Data

The public DNS statistics are not redistributed here. `data/fetch_public_data.py` downloads the
files the code reads from their providers and verifies them; please cite the providers when you
use their data:

- Kawamura laboratory, Tokyo University of Science: H. Kawamura, K. Ohsaka, H. Abe & K. Yamamoto
  (1998), *Int. J. Heat Fluid Flow* 19, 482–491; H. Abe, H. Kawamura & Y. Matsuo (2004),
  *Int. J. Heat Fluid Flow* 25, 404–419; and the references listed in each file.
- Kasagi laboratory, University of Tokyo: N. Kasagi, Y. Tomita & A. Kuroda (1992), *ASME J. Heat Transfer* 114,
  598–606; and the references listed in each file.
- Hoyas group, Universitat Politècnica de València: F. Alcántara-Ávila, S. Hoyas &
  M. J. Pérez-Quiles (2018), *Int. J. Heat Mass Transfer* 127, 349–361; (2021), *J. Fluid Mech.*
  916, A29.
- Sapienza University of Rome: S. Pirozzoli, M. Bernardini & P. Orlandi (2016), *J. Fluid Mech.*
  788, 614–639.
- University of Texas at Austin: M. Lee & R. D. Moser (2015), *J. Fluid Mech.* 774, 395–415;
  R. D. Moser, J. Kim & N. N. Mansour (1999), *Phys. Fluids* 11, 943–945.

The accumulated DNS moments of all 21 runs, 2.2 GB, and the predictions recorded before the comparisons are the
assets of the release `data-v1` of this repository; `python3 -I data/fetch_dns_moments.py` downloads and verifies
them. The release provides the data used by this version of the analyses. [Data and checksums](data/README.md)

## Citation

Jianou Jiang and Budimir Rosic, *Turbulent heat-flux relaxation in a plane channel under streamwise-periodic heating and data-driven closure calibration (data and code)*, version 1.0 (data-v1), 2026. [Zenodo archive](https://doi.org/10.5281/zenodo.24539809) · [Citation metadata](CITATION.cff)

## Acknowledgements and licence

The Python GPU solver used in this study implements the numerical design of DIABLO. The transport equations
of the closure code follow the structure of the code_saturne differential turbulent heat-flux model. The equations
include production and modelled removal for each flux component, and the flux divergence enters the coupled mean-temperature
equation. [Acknowledgements and references](NOTICE)

The repository code is distributed under the [MIT licence](LICENSE). The authors’ deposited simulation data use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The third-party DNS statistics are fetched from their original providers under those providers’ terms.
