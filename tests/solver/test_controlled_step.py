"""Verification of the production time step, ControlledScalarDNS.step (written 29 November 2026).

The controlled-scalar solver advances the channel velocity and multiple scalar fields. It adds the
control that holds a prescribed plane-mean scalar profile to the base solver's time step.
Three checks, each of which can fail on its own:

 S1  without a control, the production step reproduces the base step: the velocity and every scalar member after
     the given number of steps from the same turbulent state agree bit for bit in double precision (limit 0) and
     to 1e-6 of the field's largest value in single precision;
 S2  with a control on one scalar, the plane mean of that scalar equals the prescribed profile after every step,
     to 1e-12 (double) or 1e-5 (single) of the profile's largest value, and one controller record is written for
     every stage;
 S3  the control acts on its own scalar only: the velocity and the uncontrolled scalars stay as in the base run,
     with the limits of S1 (the scalars are passive), while the controlled scalar does change.

The limits were fixed before the first run. Options: --device cpu|cuda, --precision double|single, --steps N,
--out FILE writes the JSON record.

Run:  python3 tests/solver/test_controlled_step.py --device cpu --precision double --out /path/record.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
SOLVER = HERE.parents[1] / "src" / "solver"

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
ap.add_argument("--precision", default="double", choices=("double", "single"))
ap.add_argument("--steps", type=int, default=20)
ap.add_argument("--out")
A = ap.parse_args() if __name__ == "__main__" else ap.parse_args([])
sys.path.insert(0, str(SOLVER))

from channel_response import Grid                                   # noqa: E402
from channel_dns import MultiScalarChannelDNS, ScalarSpec   # noqa: E402
from controlled_scalar import ControlledScalarDNS                  # noqa: E402

DOUBLE = A.precision == "double"
LIM_SAME = 0.0 if DOUBLE else 1e-6
LIM_MEAN = 1e-12 if DOUBLE else 1e-5
RESULTS = []


def record(name, ok, value, limit, note=""):
    RESULTS.append(dict(check=name, passed=bool(ok), value=value, limit=limit, note=note))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {value!r} (limit {limit}) {note}")
    return ok


def grid():
    return Grid(8, 32, 8, 2.0 * np.pi, np.pi, 1.2)


def specs(g):
    m = g.build()
    yc, hc = m["yc"], m["hc"]
    ones = np.ones(yc.shape[0])
    bump = np.exp(-(1.0 - np.abs(yc)) * 180.0 / 30.0)
    bump = bump / (0.5 * float(np.sum(bump * hc)))
    return [ScalarSpec("P", ("A", "B"), wall="dirichlet", src_u=1.0, src_u_gamma=True,
                       src_y=(1j * ones).astype(np.complex128)),
            ScalarSpec("Q", ("C", "E"), wall="dirichlet", wall_lo=-3.0, wall_hi=3.0,
                       src_y=(1j * bump).astype(np.complex128)),
            ScalarSpec("W", ("W",), kf=2.0, wall="dirichlet", wall_lo=1.0, wall_hi=0.0),
            ScalarSpec("R", ("D", "F"), wall="neumann", src_u=1.0, src_u_gamma=True, src_u_minus_mean=True,
                       src_y=(1j * (-2.0 * yc)).astype(np.complex128))]


def build(cls, g):
    s = cls(g, 180.0, 0.002, 0.71, specs(g), device=A.device, precision=A.precision, seed=11)
    s.init_turbulent()
    s.refresh_gamma()
    return s


def advance(s, n):
    for i in range(n):
        s.step(prime=(i == 0))
        s.refresh_gamma()


def rel_diff(x, y):
    scale = max(float(y.abs().max()), 1e-300)
    return float((x - y).abs().max()) / scale


def fields(s):
    out = dict(u=s.u, v=s.v, w=s.w)
    out.update({f"phi_{k}": s.phi[k] for k in s.scalar_keys})
    return out


def control_profile(s):
    yc = torch.as_tensor(s.np_grid["yc"], device=s.device, dtype=s.rdt)
    return ((1.0 - yc ** 2) + 0.5j * (1.0 - yc ** 4)).to(s.cdt)


def main():
    g = grid()
    base = build(MultiScalarChannelDNS, g)
    prod = build(ControlledScalarDNS, g)
    advance(base, A.steps)
    advance(prod, A.steps)
    fb, fp = fields(base), fields(prod)
    diffs = {k: rel_diff(fp[k], fb[k]) for k in fb}
    worst = max(diffs.values())
    ok = record("S1_production_step_equals_base_step", worst <= LIM_SAME, worst, LIM_SAME,
                f"{A.steps} steps, {len(fb)} fields: " + json.dumps({k: f"{v:.1e}" for k, v in diffs.items()}))

    ctrl = build(ControlledScalarDNS, g)
    target = control_profile(ctrl)
    ctrl.set_control({"Q": target})
    worst_mean = 0.0
    for i in range(A.steps):
        ctrl.step(prime=(i == 0))
        ctrl.refresh_gamma()
        mean = ctrl.phi["Q"][0, 0] / ctrl.nxz
        worst_mean = max(worst_mean, rel_diff(mean, target))
    nrec = len(ctrl.controller_records)
    ok &= record("S2_control_holds_prescribed_mean", worst_mean <= LIM_MEAN and nrec == 3 * A.steps,
                 dict(mean_error=worst_mean, records=nrec), dict(mean_error=LIM_MEAN, records=3 * A.steps),
                 "plane mean of the controlled scalar after every step, relative to the profile's largest value")

    fc = fields(ctrl)
    others = {k: rel_diff(fc[k], fb[k]) for k in fb if k != "phi_Q"}
    moved = rel_diff(fc["phi_Q"], fb["phi_Q"])
    worst_other = max(others.values())
    ok &= record("S3_control_acts_on_its_own_scalar_only", worst_other <= LIM_SAME and moved > 1e-3,
                 dict(others=worst_other, controlled_scalar_changed_by=moved),
                 dict(others=LIM_SAME, controlled_scalar_changed_by="> 1e-3"),
                 json.dumps({k: f"{v:.1e}" for k, v in others.items()}))

    mods = {}
    for n in ("channel_response", "channel_dns", "controlled_scalar"):
        m = sys.modules.get(n)
        f = getattr(m, "__file__", None) if m is not None else None
        if f:
            mods[n] = dict(file=Path(f).name, sha256=hashlib.sha256(open(f, "rb").read()).hexdigest())
    rec = dict(passed=int(sum(r["passed"] for r in RESULTS)), total=len(RESULTS), all_passed=bool(ok),
               device=A.device, precision=A.precision, steps=A.steps, torch=torch.__version__,
               gpu=torch.cuda.get_device_name(0) if A.device.startswith("cuda") else None,
               modules=mods, checks=RESULTS)
    if A.out:
        Path(A.out).parent.mkdir(parents=True, exist_ok=True)
        json.dump(rec, open(A.out, "w"), indent=1)
    print(f"\n{rec['passed']}/{rec['total']} checks passed" + (f" -> {A.out}" if A.out else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
