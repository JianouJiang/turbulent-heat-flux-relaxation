# Turbulent heat-flux relaxation in a plane channel under streamwise-periodic heating and data-driven closure calibration

Code and derived records for the manuscript of this title by **Jianou Jiang** (Department of
Engineering Science, University of Oxford), in preparation (2026). Citation details will be added
on publication.

## What the study does

Direct numerical simulation of plane channel flow at `Re_tau = 180`, `Pr = 0.71`, in which passive
scalars share one velocity field and differ only in a streamwise-periodic variation of their
heating. Because the scalars see the same turbulence, any difference between the two members of a
pair is caused by that variation alone. For every scalar the budget of the turbulent heat flux is
measured term by term, and the rates found under uniform heating are compared with public DNS
databases up to `Re_tau = 5000`.

## Try it in five minutes

```bash
git clone <address of this repository>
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

1. Under uniform heating the rate at which pressure and dissipation remove the streamwise heat
   flux is 2.15–2.41 times `eps/<uu>` for `5 <= y+ <= 30` in eight DNS from `Re_tau = 180` to
   5000 (spread 7%, against 36% in wall units).
2. The measured rate is 0.93–1.04 times the expression `[(1 + 1/Pr)/2 eps_11 - phi_11]/<uu>`,
   which is built from the budget of `<uu>` with no adjustable coefficient.
3. The wall-normal rate is 0.88–1.16 of the rate at which pressure and dissipation remove the
   Reynolds shear stress for `10 <= y+ <= 60`.
4. Under streamwise-periodic heating prescribed in the bulk the streamwise rate stays within
   0.99–1.13 of its uniform-heating value, and the flux rebuilt as a first-order response of its
   production and transport carried by the mean flow has a relative error of 0.03–0.07 at
   `kh = 2` and 0.14–0.17 at `kh = 0.5`. For a periodically heated wall this holds only for the
   band-averaged rate at long wavelengths.
5. With the two constants above, twelve public DNS up to `Re_tau = 5000` are reproduced with a
   Nusselt number within −2.9 to −0.2% and a peak streamwise heat flux within +2.9 to +7.0%,
   given each case's velocity statistics, where the gradient-diffusion baseline gives about a
   third of the peak flux.

![Streamwise removal rate in units of eps/<uu> in eight DNS, measured and from the budget of <uu>](figures/rate_law.png)

*Items 1 and 2. Left: the measured rate times `<uu>/eps` in the present DNS and in seven public
DNS. Right: the expression from the budget of `<uu>`. Each case is drawn up to half its channel;
the tables are in [results/stress_budget_similarity.md](results/stress_budget_similarity.md).*

Where each number comes from: items 1 and 5 `results/rate_laws_and_prediction.md`, items 2 and 3
`results/stress_budget_similarity.md`, item 4 `results/conventional_rate.md`.

## Layout

```
closure/heat_flux_closure.py   the closure, NumPy only
examples/quickstart.py         the five-minute example
data/fetch_public_data.py      downloads and verifies the public DNS statistics
data/README.md                 what data the code needs and how the simulation output is organised
src/                           one module per analysis, the shared module and the database readers
src/solver/                    the DNS solver, the accumulation of moments, the driver, an example job script
results/                       derived records (JSON, Markdown, NPZ) written by the modules in src/
figures/                       the two figures of this page
```

## Reproducing

[REPRODUCING.md](REPRODUCING.md) gives the commands, what each module needs and writes, and what
was run to check this repository.

## Data

The public DNS statistics are not redistributed here. `data/fetch_public_data.py` downloads the
files the code reads from their providers and verifies them; please cite the providers when you
use their data:

- Kawamura laboratory, Tokyo University of Science: H. Kawamura, K. Ohsaka, H. Abe & K. Yamamoto
  (1998), *Int. J. Heat Fluid Flow* 19, 482–491; H. Abe, H. Kawamura & Y. Matsuo (2004),
  *Int. J. Heat Fluid Flow* 25, 404–419; and the references listed in each file.
- Hoyas group, Universitat Politècnica de València: F. Alcántara-Ávila, S. Hoyas &
  M. J. Pérez-Quiles (2018), *Int. J. Heat Mass Transfer* 127, 349–361; (2021), *J. Fluid Mech.*
  916, A29.
- Sapienza University of Rome: S. Pirozzoli, M. Bernardini & P. Orlandi (2016), *J. Fluid Mech.*
  788, 614–639.
- University of Texas at Austin: M. Lee & R. D. Moser (2015), *J. Fluid Mech.* 774, 395–415.

The accumulated DNS moments of all 21 runs, 2.2 GB, are the assets of the release `data-v1` of this
repository; `python3 -I data/fetch_dns_moments.py` downloads and verifies them (data/README.md). A copy will
be deposited with a DOI when the article is submitted.

The moments at the second Reynolds number (`Re_tau = 395`) and of the long-wave, fine-grid and small-box runs are in
the same release; the analyses of these runs will be added to `src/` with the article.

## Citation

Manuscript in preparation (2026); citation details will be added on publication. Until then
please cite this repository ([CITATION.cff](CITATION.cff)).

## Licence

The code is released under the [MIT licence](LICENSE). The public DNS data remain subject to the
terms of their providers.
