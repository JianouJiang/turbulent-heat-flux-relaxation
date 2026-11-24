# Reproducing the results

## What is here and what is not

| | in this repository | |
|---|---|---|
| the closure and the five-minute example | yes, `closure/`, `examples/` | run from a fresh clone, no staging needed |
| analysis code | yes, `src/` | NumPy and SciPy only |
| the DNS solver and its driver | yes, `src/solver/` | PyTorch |
| derived records behind every number | yes, `results/` | regenerated from this repository |
| public DNS statistics of four groups | **no** | third-party data; `data/fetch_public_data.py` downloads and verifies them |
| accumulated moments of the simulations | **no** (2.2 GB, 21 runs) | release `data-v1` of this repository: `python3 -I data/fetch_dns_moments.py` |

Everything is run from the repository root. The analyses were run with Python 3.10, NumPy 2.2 and SciPy 1.15;
the closure, the example, the database readers and the figure script also with NumPy 1.21 and Matplotlib 3.5;
the solver with PyTorch 2.10 (CPU build).

## 1. The closure and the example

```bash
python3 closure/heat_flux_closure.py     # reference table for an analytic test input; no data needed
python3 examples/quickstart.py           # one public DNS at Re_tau = 1000; downloads 2.6 MB
```

## 2. Public DNS statistics

```bash
python3 -I data/fetch_public_data.py     # 63 files, about 8 MB, into reference_data/, each checked against its SHA-256
python3 -I src/public_databases.py       # parse them once into reference_data/databases_cache.npz
```

`-I` runs Python in isolated mode, so that files that came from the network are opened by an interpreter that
loads nothing from the current directory or the user's site directory; the analyses then read only the cache. If
your NumPy lives in the user's site directory, drop the `-I` of the second command. A provider that cannot be
reached is reported with the address of each file, where to put it and its digest; `--check` verifies files
staged by hand. `data/README.md` lists the databases and the references they ask to be cited.

## 3. Moments of the simulations

```bash
python3 -I data/fetch_dns_moments.py            # all runs, 2.2 GB, each file checked against its SHA-256
python3 -I data/fetch_dns_moments.py realization_1 # or only the runs a module needs
```

Or place the run directories under `data/dns_moments/` (or point `HEATFLUX_DNS_MOMENTS` at them), named as in
`data/README.md`: `realization_1` ... `realization_6`, `realization_7_double`, `wavenumber_sweep`,
`wall_twelve_wavenumbers`, `grid_coarse`, `grid_base`, `grid_fine`, `timestep_base`, `timestep_fine_grid`,
`timestep_half`, `precision_double`. Each holds `raw_moments.npz` and `result.json`. The loader refuses a run
that is not complete, so a partial copy fails loudly.

## 4. The analyses

```bash
python3 src/stress_budget_similarity.py
python3 src/rate_laws_and_prediction.py
python3 src/conventional_rate.py
python3 src/closure_classes.py
python3 src/calibration_identifiability.py
python3 src/wall_heat_flux.py
python3 src/removal_relaxation.py
python3 src/lag_decomposition.py
python3 src/figure_rate_law.py            # figures/rate_law.png, from results/stress_budget_similarity.*
python3 examples/quickstart.py --figure figures/closure_at_re1000.png
```

Each module writes `results/<module>.json`, `.md` and, where profiles are kept, `.npz`, and prints the `.md`
summary. The modules do not read each other's output, so the order is free; only `figure_rate_law.py` needs a
record.

| module | reads | writes | time |
|---|---|---|---|
| `stress_budget_similarity.py` | databases, realizations 1–6 | `stress_budget_similarity.{json,md,npz}` | 20 s |
| `rate_laws_and_prediction.py` | databases, realizations 1–6 | `rate_laws_and_prediction.{json,md,npz}` | 40 s |
| `conventional_rate.py` | realizations 1–6, the two wavenumber runs, Lee & Moser | `conventional_rate.{json,md}` | 30 s |
| `closure_classes.py` | realizations 1–6, the two wavenumber runs, Lee & Moser | `closure_classes.{json,md}` | 40 s |
| `calibration_identifiability.py` | realizations 1–6, the two wavenumber runs | `calibration_identifiability.{json,md,npz}` | 2 min |
| `wall_heat_flux.py` | realizations 1–7, heated wall at twelve wavenumbers, the seven grid, time-step and precision runs | `wall_heat_flux.{json,md}`, two `wall_heat_flux_strip_*.npz` | 2 min |
| `removal_relaxation.py` | realizations 1–7, the two wavenumber runs | `removal_relaxation.{json,md,npz}` | 17 min |
| `lag_decomposition.py` | realizations 1–7, the two wavenumber runs | `lag_decomposition.{json,md,npz}` | 17 min |

"The two wavenumber runs" are `wavenumber_sweep` and `wall_twelve_wavenumbers`. Times are wall-clock times
measured on a 10-core workstation with three threads per process (`export OMP_NUM_THREADS=3`) and several
modules running at once. Most of the time of the last four goes into resampling, which gains nothing from more
threads: with the thread count left unset on a busy machine they took several times longer.

Shared code: `channel_moments.py` (loading of the moments, the heat-flux budget, band averages, resampling),
`public_databases.py` and `kawamura_format.py` (readers of the public files).

Uncertainty is given as the range over the six realizations and as the 95% half-width under resampling of the
blocks of a run. The resampling uses fixed seeds, so a rerun gives the same numbers.

## 5. What was checked

What was run for this repository, and what was not:

- **Analyses.** Every module of `src/` was run end to end, and each file in `results/` is the output of the
  module named in `results/README.md`. All eight were run in a fresh clone with only `requirements.txt`
  installed (NumPy 2.2.6, SciPy 1.15.3) and the data locations given by the two environment variables.
- **Reproducibility of the files.** A rerun gives the same numbers. With another number of threads of the
  linear-algebra library the last digits of some resampled quantities change (relative difference below 1e-13),
  and so do entries that are zero up to round-off (`closure_of_split` in `lag_decomposition.json`, of order
  1e-14 degrees). After regenerating, compare values, not checksums.
- **Public data.** `data/fetch_public_data.py` downloaded each of the 63 files and verified its digest (62 in one
  run in a fresh clone, the archive of the Hoyas group in a second run). The cache built in the fresh clone is
  identical to the one the records were computed from, and the two modules that read the databases wrote the
  same records from it.
- **Closure and example.** `closure/heat_flux_closure.py` and `examples/quickstart.py` were run in a fresh clone
  with only `requirements.txt` installed and no simulation data. With its three-decimal constants the closure
  returns the predictions recorded in `results/rate_laws_and_prediction.json` (form CONST) for the twelve public
  cases to within 0.01 percentage point.
- **Solver.** See the next section: the files were checked on small grids on a CPU. The production grids were
  not rerun with the files of this repository.
- **Checksums.** `SHA256SUMS.txt` holds the SHA-256 digest of every tracked file; `sha256sum -c SHA256SUMS.txt`
  verifies a copy of the repository.

## 6. The simulations

`src/solver/run_paired_scalars.py` is the driver; its docstring lists the experiments and the arguments, and
`src/solver/example_job.slurm` is a job script for a resumable run. PyTorch is the only extra requirement
(install the build for your device from pytorch.org).

```bash
# a test of the installation: a few steps on a small grid on the CPU, a minute or two
python3 src/solver/run_paired_scalars.py --experiment pairs --seed 1 --mode short --tag test \
    --seconds 3000 --nx 16 --ny 32 --nz 16 --dt 0.0005 --device cpu
python3 -c "import sys; sys.path.insert(0, 'src'); import channel_moments as C; print(sorted(C.Run('runs/test').cases()))"
```

The second command loads the moments just written with the module the analyses use. A production run of the
nine pairs (`192 x 216 x 160`, 180 `h/u_tau`) needs a GPU: about 27 GiB of memory in single precision and
about 12 hours in the study.

The runs of `data/README.md` were made before the solver files were renamed and gathered here, so the files of
this repository were compared with the version that made the runs, on a `16 x 32 x 16` grid on a CPU:

- a short run of a new realization, a complete run in production mode with its final checkpoint, and a
  continuation of that checkpoint on a `20 x 40 x 16` grid give moments that are identical bit for bit in the two
  versions;
- a run interrupted twice and resumed gives the moments of the uninterrupted run bit for bit;
- the scalar sets of the six experiments are identical in the two versions;
- the nine pairs were run in short mode and in production mode, and restarted on another grid with their scalar
  fields (`--transfer-scalars`); the moments load with `src/channel_moments.py`.

The production grids were not rerun with the files of this repository, and no GPU run was made with them.

## Units and conventions

Lengths are in channel half-heights `h`, velocities in the friction velocity `u_tau`, times in `h/u_tau`.
Distances from the wall written `y+`, and everything in `closure/` and in the database readers, are in wall
units. Statistics of a scalar heated periodically along the flow are complex amplitudes of `exp(ikx)`; `kh` is
the heating wavenumber times `h`. The averaging band of most scores is `5 <= y+ <= 60`. The docstring of
`src/channel_moments.py` gives the definitions of the removal term, its parts and the rates.
