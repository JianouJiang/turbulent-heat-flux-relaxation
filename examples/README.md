# Five-minute example

`quickstart.py` applies the closure of `closure/heat_flux_closure.py` to one channel flow that took no part in
its calibration and compares the result with the DNS of that flow. No simulation and no fitting are involved.

```bash
python3 -m pip install -r requirements.txt     # NumPy, SciPy, Matplotlib
python3 examples/quickstart.py
```

## What it does

1. Downloads, through `data/fetch_public_data.py`, the thermal channel database of the Hoyas group (one archive
   of 2.4 MB) and three tables of the Lee & Moser channel at `Re_tau = 1000` (about 60 kB each), and verifies
   their SHA-256 digests. A file that is already present and verified is not downloaded again.
2. Reads the case `Re_tau = 1000` (actual value 1016), `Pr = 0.71`, uniform wall heat flux.
3. Gives the closure the velocity statistics of that case only: the mean velocity and the Reynolds stresses
   `<uu>`, `<vv>`, `<uv>` of the same DNS, and the dissipation rate of turbulent kinetic energy. The thermal
   database does not hold the dissipation rate; it is taken from Lee & Moser at `Re_tau = 1000`, with inner
   scaling near the wall and outer scaling beyond `y/h = 0.2`.
4. Prints the Nusselt number, the peak streamwise heat flux and the centreline temperature of the DNS, of the
   closure and of a baseline (turbulent Prandtl number 0.85 for the wall-normal flux, gradient-diffusion
   hypothesis `-0.3 (k/eps) <uv> dT/dy` for the streamwise flux), and saves `examples/output/quickstart.png`.

Expected output:

```
                                            DNS           closure          baseline
Nusselt number                           83.175    81.742 ( -1.7%)    87.438 ( +5.1%)
peak streamwise heat flux <u theta>+      6.556     6.822 ( +4.1%)     2.059 (-68.6%)
centreline temperature T+                19.291    19.908 ( +3.2%)    18.546 ( -3.9%)
```

The same case is the row `H1000` of the tables in `results/rate_laws_and_prediction.md` (form CONST), where the
other eleven public cases are listed.

## What to keep in mind

- The constants of the closure were calibrated on one DNS at `Re_tau = 180`, `Pr = 0.71`. The example is at the
  same Prandtl number; other Prandtl numbers have not been tested.
- The closure is given DNS velocity statistics. The example says nothing about its behaviour inside a flow
  solver that computes those statistics itself.
- The streamwise flux is reproduced near its peak; further from the wall the closure overestimates it, as the
  figure shows.

## Options and offline use

```bash
python3 examples/quickstart.py --figure my_figure.png
python3 examples/quickstart.py --directory /path/to/reference_data
```

The data are kept in `reference_data/` in the repository (ignored by git), or in the directory given by
`--directory` or by the environment variable `HEATFLUX_REFERENCE_DATA`. With the four files in place the example
runs without network access. If a download fails, or a file does not have the recorded digest, the example
stops and prints the address of the file, where to put it and its expected digest; it never continues with
unverified data.

The data belong to their authors and are not relicensed by this repository. Please cite them:
F. Alcántara-Ávila, S. Hoyas & M. J. Pérez-Quiles (2018), *Int. J. Heat Mass Transfer* 127, 349–361 (the case
used here), and M. Lee & R. D. Moser (2015), *J. Fluid Mech.* 774, 395–415. The full list is in `data/README.md`.
