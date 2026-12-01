# Data

The code reads two kinds of data, the public DNS statistics and the moments of the simulations of this study.
Neither is stored in this repository.

| | where the code looks | how to get it |
|---|---|---|
| public DNS statistics of six databases | `reference_data/`, or the directory named by `HEATFLUX_REFERENCE_DATA` | `python3 -I data/fetch_public_data.py` |
| accumulated moments of the simulations of this study | `data/dns_moments/<run>/`, or the directory named by `HEATFLUX_DNS_MOMENTS` | `python3 -I data/fetch_dns_moments.py` (release `data-v1` of this repository, below) |
| ranges of blocks of the run at `Re_tau = 395` | `data/derived_moments/<run>/`, or the directory named by `HEATFLUX_DERIVED_MOMENTS` | `python3 src/block_subset.py --all` (from the release, 1 minute, 0.7 GB) |

These locations are ignored by git. They may be directories or symbolic links. The tracked inputs also include the first-scoring records, the Figure 1 velocity slice in `results/`,
the numerical readings of Abe and Suga's Fig. 8 in `abe_suga_2001_fig8.json`, and the dated solver-test
measurements in `verification/`. The plot data contain the calibrated numerical traces, their pixel resolution
and the source PDF digest. `src/published_closures.py --source-pdf FILE` repeats the extraction with a
reader-supplied copy, Pillow and `pdftoppm`. [Abe and Suga (2001)](https://doi.org/10.1016/S0142-727X(00)00062-X)

The 29 November verification records distinguish the production and repository solver builds, CPU and A100,
and precision. The 13 individual JSON records retain check names, measured values and tolerances.
`SUMMARY.json` identifies their scope and the production source digests. `src/solver_verification.py` recounts
the checks and compares those digests with the four published campaign records.

## Public DNS statistics

`fetch_public_data.py` downloads only the files the code reads (68 files, about 8 MB), checks each against a
recorded SHA-256 digest and prints the references each provider asks to be cited. A file with another digest is
not kept, and a database that cannot be reached is reported with instructions for staging its files by hand;
the script then ends with a non-zero status.

| name | provider and page | files | used for |
|---|---|---|---|
| `kawamura` | Kawamura laboratory, Tokyo University of Science, http://www.rs.tus.ac.jp/~t2lab/db/poi/poi.html | 34 text files in `kawamura_poiseuille/` | uniform wall heat flux at `Re_tau` = 180, 395, 640 (heat-flux and velocity budgets) and 1020 (profiles); Prandtl numbers 0.025 to 10 at `Re_tau` = 180 and 395; three data sets of the same flow from different schemes and grids |
| `hoyas` | Hoyas group, Universitat Politècnica de València, https://personales.upv.es/serhocal/turbdata/poiseuille/ | `hoyas_thermal_channel/Database.zip` (the whole database, 2.4 MB) | uniform mean wall heat flux at `Re_tau` = 500, 1000, 2000, 5000, `Pr` = 0.71: profiles and heat-flux budgets |
| `rome` | Sapienza University of Rome, http://newton.dma.uniroma1.it/scalars/ | 8 files in `rome_scalars/RE550` ... `RE4000` | uniform volumetric heating at `Re_tau` = 550, 1000, 2000, 4000, `Pr` = 0.71: profiles |
| `lee_moser` | University of Texas at Austin, https://turbulence.oden.utexas.edu/channel2015/data/ | 21 files in `lee_moser_2015/` | dissipation rate of turbulent kinetic energy and budgets of `<uu>` and `<uv>` at `Re_tau` = 180 to 5200; mean velocity and Reynolds stresses at 180 (validation, Figure 2) |
| `kasagi` | Kasagi laboratory (THTLAB), University of Tokyo, https://thtlab.jp/DNS/dns_database.html | 2 files in `kasagi_thtlab/` | uniform wall heat flux at `Re_tau` = 150, `Pr` = 0.71 (`CH122_PG.WL1`) and its velocity field (`CH12__PG.WL1`): profiles, budgets of the heat flux and of the Reynolds stresses; the ninth budget database |
| `moser_kim_mansour` | University of Texas at Austin, https://turbulence.oden.utexas.edu/data/MKM/chan395/ | 2 files in `moser_kim_mansour_1999/` | mean velocity and Reynolds stresses at `Re_tau` = 395 (validation of the run at 395) |

Please cite:

- Kawamura laboratory. Every file lists the references of its case in its section 2; they include
  H. Kawamura, K. Ohsaka, H. Abe & K. Yamamoto (1998), *Int. J. Heat Fluid Flow* 19, 482–491;
  H. Kawamura, H. Abe & K. Shingai (2000), in *Turbulence, Heat and Mass Transfer 3*, pp. 15–32;
  H. Abe, H. Kawamura & Y. Matsuo (2001), *ASME J. Fluids Eng.* 123, 382–393;
  H. Abe, H. Kawamura & Y. Matsuo (2004), *Int. J. Heat Fluid Flow* 25, 404–419;
  Y. Seki, K. Iwamoto & H. Kawamura (2006), in *Turbulence, Heat and Mass Transfer 5*, pp. 301–304;
  M. Kozuka, Y. Seki & H. Kawamura (2008), in *Proc. 7th Int. Symp. on Engineering Turbulence Modelling and
  Measurements*, vol. 1, pp. 163–168.
- Hoyas group. F. Alcántara-Ávila, S. Hoyas & M. J. Pérez-Quiles (2018), *Int. J. Heat Mass Transfer* 127,
  349–361; F. Alcántara-Ávila, S. Hoyas & M. J. Pérez-Quiles (2021), *J. Fluid Mech.* 916, A29;
  F. Alcántara-Ávila & S. Hoyas (2021), *Int. J. Heat Mass Transfer* 176;
  F. Lluesma-Rodríguez, S. Hoyas & M. J. Pérez-Quiles (2018), *Int. J. Heat Mass Transfer* 122, 983–992;
  F. Lluesma-Rodríguez, F. Alcántara-Ávila, M. J. Pérez-Quiles & S. Hoyas (2021), *Mathematics* 9, 756.
- Sapienza University of Rome. S. Pirozzoli, M. Bernardini & P. Orlandi (2016), *J. Fluid Mech.* 788, 614–639.
- University of Texas at Austin. M. Lee & R. D. Moser (2015), *J. Fluid Mech.* 774, 395–415;
  R. D. Moser, J. Kim & N. N. Mansour (1999), *Phys. Fluids* 11, 943–945.
- Kasagi laboratory. N. Kasagi, Y. Tomita & A. Kuroda (1992), *ASME J. Heat Transfer* 114, 598–606; and the
  references listed at the end of each file.

The analyses do not open the downloaded files. `python3 -I src/public_databases.py` parses them once and writes
plain arrays to `reference_data/databases_cache.npz`, which the analyses read; `python3 -I src/kasagi_database.py
--parse` and `python3 -I src/database_budget_closure.py --parse` do the same for the files of the Kasagi laboratory
and for the budget tables (`reference_data/kasagi_cache.npz`, `reference_data/budget_tables_cache.npz`). The caches
are third-party data in another container and are not tracked either. Every file of the six databases is
downloaded from the provider's own public address; none has to be obtained another way.

## Accumulated moments of the simulations

The simulations store no flow fields for analysis. At every sampling time they add to running sums the plane
averages of the products from which the budget of the turbulent heat flux is formed, and it is these sums that
the analyses read. One run is one directory with two files, `raw_moments.npz` and `result.json`.

The moments of the 21 runs below, 2.2 GB, are the assets of the release `data-v1` of this repository, one tar file
per run. `python3 -I data/fetch_dns_moments.py` downloads them (all, or the runs named on its command line), checks
every file against `data/dns_moments_manifest.json` and unpacks them here; `--list` shows the sizes and `--check`
verifies a copy already in place. The same data files and code snapshot are archived on Zenodo. [Data and code](https://doi.org/10.5281/zenodo.24539809)
`src/solver/` produces moments in the same format (REPRODUCING.md).

The moments are unchanged from the runs. In `result.json` only paths on the authors' machines were replaced: the
entries that named a restart or terminal state now say which run's state it was (those states, 0.4 to 4.7 GB each,
are kept by the authors and not distributed), and the keys of `hashes` are file names without directories.

### Runs

All runs are at `Pr = 0.71` and, except `re_tau_395`, at `Re_tau = 180` in a box `4 pi x 2 x 2 pi` (in half-heights `h`), on a grid
`192 x 216 x 160` unless stated, with time step 0.001 `h/u_tau`, single-precision time advancement unless stated
and double-precision statistics. `experiment` is the argument of `src/solver/run_paired_scalars.py` that
carries the same scalars.

| directory | what it is | experiment | sampling |
|---|---|---|---|
| `realization_1` ... `realization_6` | six independent velocity realizations (seeds 707101 to 707106), each carrying the nine pairs at `kh = 2` | `pairs` | 60 + 40 `h/u_tau` of development, then 80 `h/u_tau`: 800 samples in 16 blocks |
| `realization_7_double` | a seventh realization (seed 707107) advanced in double precision | `pairs --precision double` | as above |
| `wavenumber_sweep` | the profiles m = 1 and 6 and the heated wall at `kh` = 0.5, 1, 2, 4, on the velocity field of realization 6 continued | `wavenumber_sweep --restart-from` | 40 + 80 `h/u_tau`: 800 samples in 16 blocks |
| `wall_twelve_wavenumbers` | the heated wall at `kh` = 0.5, 1, ... 6, on the velocity field of realization 1 continued | `wall_wavenumbers --restart-from` | as above |
| `grid_coarse`, `grid_base`, `grid_fine` | the nine pairs restarted from the end of realization 1, fields interpolated to grids `144 x 162 x 120`, `192 x 216 x 160`, `256 x 288 x 192` | `pairs --restart-from --transfer-scalars` | 10 + 30 `h/u_tau`: 300 samples in 6 blocks |
| `timestep_base`, `timestep_fine_grid`, `timestep_half` | the same restart on the base grid, on the fine grid, and on the base grid with half the time step | as above (`--dt 0.0005` for the last) | as above |
| `precision_double` | the same restart on the base grid, advanced in double precision | as above with `--precision double` | as above |
| `variance_budget` | the same restart on the base grid, with the moments of the temperature-variance budget | as above | 300 samples in 6 blocks |
| `long_waves` | realization 1 continued, 31 scalar fields: the eight profiles at `kh` = 0.25 and 1, m = 1 also at `kh` = 0.0625, 0.125, 0.75, the heated wall at `kh` = 0.0625, 0.125, 0.25, and the volumetric source at `kh` = 0.25, 1, 2 | extended driver of the solver (not yet in this repository) | 40 + 80 `h/u_tau`: 800 samples in 16 blocks |
| `wall_twelve_wavenumbers_fine_grid` | `wall_twelve_wavenumbers` on the grid `256 x 288 x 192`, realization 1 continued | extended driver | 15 + 30 `h/u_tau`: 300 samples in 6 blocks |
| `small_box` | a new realization in a box `2 pi x 2 x pi` (`96 x 216 x 80`): m = 1, m = 6 and the heated wall at `kh` = 0.5 (a wave twice the box length, carried as an envelope), 1 and 2 | extended driver | 60 + 40 + 80 `h/u_tau`: 800 samples in 16 blocks |
| `re_tau_395` | a new realization at `Re_tau = 395` in a box `2 pi x 2 x pi`, grid `216 x 360 x 180` (stretching 2.0), time step 0.00045: m = 1 at `kh` = 0.5, 1, 2, 4, m = 2 at `kh` = 4, the heated wall at `kh` = 0.5, 1, 2, 4, 9, 13, the volumetric source at `kh` = 2, 4 | extended driver | 25 + 12 + 72 `h/u_tau`: 1600 samples in 32 blocks of 2.25 `h/u_tau`; blocks 1 to 16 are the first 36 `h/u_tau` |

### `result.json`

The analyses read `run_complete` (a directory with `false` is refused), `Re_tau`, `grid` (`nx`, `ny`, `nz`,
`lx`, `lz`, `stretch`) and `specs`, the list of scalar fields with their `name` and streamwise wavenumber `kf`.
The other entries record the configuration, a monitor of the bulk velocity, wall shear and CFL number, the
sampling times and the largest divergence and pressure-identity residuals.

### Scalar fields

A scalar field is complex. A field with `kf = 0` packs two real scalars, one in its real and one in its
imaginary part; a field with `kf != 0` is the complex amplitude of `exp(i kf x)` of one scalar heated
periodically along the flow.

| field | members | what it is |
|---|---|---|
| `ref1_2`, `ref3_4`, `ref5_6`, `ref7_8` (also `ref1_6`) | `ref1` ... `ref8` | uniform members of the prescribed-profile pairs: the mean temperature profile `sin(m pi (y + 1)/2)` is imposed, m = 1 to 8 |
| `dev1` ... `dev8` (`kh = 2`); `dev1_k0p5`, `dev6_k4`, ... (other wavenumbers) | the same name | modulated members: the same profile times `cos(kx)` |
| `wall_ref` | `wall_ref` | uniform member of the heated wall: lower wall at temperature 1, upper wall at 0 |
| `wall_dev` (`kh = 2`); `wall_dev_k0p5` ...; `wall_k1` ... `wall_k12` (`kh = 0.5 n`) | the same name | modulated member: the lower wall temperature varies as `cos(kx)` |
| `F1` | `F1_A`, `F1_B` | conventional heating: `F1_A` uniform wall heat flux, `F1_B` uniform volumetric heating |
| `src_k0p25`, `src_k1`, `src_k2`, `src_k4` | the same name | volumetric source modulated as `cos(kx)`, both walls at zero, mean temperature free (not prescribed) |

`ref` and `dev` are the names in the files and cannot change: read them as "uniform member" and "modulated
member". Velocities are in `u_tau`, lengths in `h`, times in `h/u_tau`; prescribed profiles and wall temperatures
have unit amplitude, and `F1_A` and `F1_B` are in units of the friction temperature.

### `raw_moments.npz`

| array | shape | content |
|---|---|---|
| `y`, `hc` | (ny,) | wall-normal coordinate of the cell centres, from -1 to 1, and the cell heights |
| `times` | (samples,) | sampling times since the start of averaging |
| `block_counts` | (blocks,) | samples in each block (equal) |
| `mean__<field>__<moment>` | see below | average over all samples |
| `block__<field>__<moment>` | (blocks, ...) | average over each block; resampling the blocks gives the uncertainty within a run |
| `tap__<field>__<name>`, `tap_indices` | (samples, ..., 7) | budget terms of every sample at seven heights (`y+` near 5, 10, 15, 20, 30, 45, 60); not used by the analyses |
| `spec__...`, `kx`, `kz` | | velocity and temperature spectra, in `grid_coarse`, `grid_base`, `grid_fine` only; not used by the analyses |

Moments. Angle brackets are averages over a wall-parallel plane and over the samples. Index `i` runs over the
velocity components (streamwise, wall-normal, spanwise) and `j` over the directions of a derivative (x, y, z);
arrays with both have shape (3, 3, ny), first index `i`. `theta` is the complex scalar field and `s` its heating.

| moment | content |
|---|---|
| `u`, `uu`, `grad_u` | `<u_i>`, `<u_i u_k>`, `<d_j u_i>` |
| `theta`, `grad_theta` | `<theta>`, `<d_j theta>` |
| `u_theta`, `uu_theta` | `<u_i theta>`, `<u_i u_k theta>` |
| `u_grad_theta`, `theta_grad_u`, `grad_u_grad_theta` | `<u_i d_j theta>`, `<theta d_j u_i>`, `<d_j u_i d_j theta>` (not summed over `j`) |
| `ut`, `thetat`, `ut_theta`, `u_thetat` | time derivatives `<d_t u_i>`, `<d_t theta>` and the two parts of `d_t <u_i theta>` |
| `source`, `u_source` | `<s>`, `<u_i s>`: the heating, including the heating that holds a prescribed mean profile |
| `rk_source`, `rk_u_source` | the same heating as applied by the time stepping, and its product with the plane-mean velocity |
| `scalar_second_real`, `_imag`, `_cross` | `<(Re theta)^2>`, `<(Im theta)^2>`, `<Re theta Im theta>` |
| `scalar_gradient_real_square`, `_imag_square`, `_cross` | the same for the gradient of `theta`, summed over directions |
| `X_p`, `X_grad_p`, `X_p_theta`, `X_p_grad_theta`, `X_theta_grad_p` | for each part `X` of the pressure: `<p>`, `<d_j p>`, `<p theta>`, `<p d_j theta>`, `<theta d_j p>` |
| `u_scalar_second_*`, `scalar_thetat_*`, `scalar_source_*` | moments for the budget of the temperature variance; in `realization_7_double`, `wall_twelve_wavenumbers` and the three `grid_` runs only; not used by the analyses |
| `grad_u_square` | `<(d_j u_i)^2>`, for the dissipation rate of turbulent kinetic energy; present in `long_waves`, `wall_twelve_wavenumbers_fine_grid`, `small_box` and `re_tau_395`; absent from the sixteen earlier runs (the analyses then take that rate from Lee & Moser 2015) |

The parts `X` of the pressure: `v` the free-space (volume) solution of the Poisson equation, `w` its wall
reflection, `h` the harmonic part set by the wall condition, and the other split of the same field, `r` rapid
and `s` slow (`r + s = v + w`).

`src/channel_moments.py` turns these moments into the terms of the heat-flux budget (`heat_flux_budget`) and
documents the conventions.

## Recorded predictions

`recorded_predictions/` (fetched with the runs) holds the predictions written for the modulated cases of
`long_waves` and `re_tau_395` before those cases were analysed: what each closure gives for both fluxes and the wall
heat flux, and the intervals each statistic was expected to fall in. They read only the shared velocity statistics,
the mean temperatures and the uniform members. The files are unchanged, so their SHA-256 digests (in the manifest)
are the ones recorded at the times below; the comparison with the simulations followed each recording. The
predictions for the first 16 blocks of `re_tau_395` were compared with those blocks before the averaging of the run
was continued to 32 blocks, and the predictions for all 32 blocks were written afterwards from the uniform members of
the full sample.

| files | run | digests recorded (UTC) |
|---|---|---|
| `predictions_long_waves.{npz,json}` | `long_waves` | 24 November 2026, 03:44 |
| `predictions_re_tau_395_blocks_1_16.{npz,json}` | `re_tau_395_blocks_1_16` (blocks 1 to 16, 36 `h/u_tau`) | 24 November 2026, 06:28 |
| `predictions_re_tau_395.{npz,json}` | `re_tau_395` (blocks 1 to 32, 72 `h/u_tau`) | 24 November 2026, 21:02 |

The files are stored in the release under the working names that the runs had when they were written; the fetcher
gives them the names above, identifying each file by its digest. The same working names appear inside the files
(the field `run`, and the text of `definition`, which is the description of the script that wrote them); they could
not be changed without changing the recorded digests. `src/predictions.py` writes the same predictions again to
`output/predictions/` from the same inputs, so that they can be compared with the recorded files
(REPRODUCING.md); `src/prediction_scores.py` reads only the recorded files and checks their digests first.

## First scoring of the recorded predictions

`first_scoring/prediction_scores_long_waves.first_scoring.json` and
`first_scoring/prediction_scores_re_tau_395_blocks_1_16.first_scoring.json` are the score files written when the
recorded predictions of `long_waves` and of the first 16 blocks of `re_tau_395` were first compared with the
simulations, by a version of `src/prediction_scores.py` that was corrected afterwards (the version is identified by
the first 12 hexadecimal digits of its SHA-256, 8f8abb46e739; its source was not kept). The correction changed how
three of the recorded statements are checked and nothing else: the case rows of the two files are identical to those
that `src/prediction_scores.py` writes now (`src/prediction_statements.py` checks this). The statements and their
three readings are in `results/prediction_statements_<run>.{json,md}`. The files are as written except for the field
`run`, which held the working name of the run; the SHA-256 of the files as written were
`4b95311f229a80608b48eb82a4ed535b63d413b367fc1408e93835c9d63efc95` (long waves) and
`fa6810d11e74d7ea6256bb8f895335d7a17e45eee29a9467da0c37bb22d3d83f` (first 16 blocks at `Re_tau = 395`).
