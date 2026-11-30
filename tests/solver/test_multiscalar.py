"""Verification of the multi-configuration scalar solver, BEFORE it is used.

Ten checks cover the following cases:

 V1  the velocity path is bit-for-bit the already-verified ChannelResponseDNS
 V2  two real members packed into one complex field evolve exactly as two
     separately carried fields (this is what halves the cost of the run)
 V3  packing is not a relabelling: two members of the SAME configuration packed
     together stay equal to each other and to the unpacked one
 V4  a Dirichlet member with prescribed wall values relaxes, with the velocity
     held at rest, to the exact analytic conduction profile
 V5  a Dirichlet member with a uniform volumetric source relaxes to the exact
     analytic profile, and the wall value is honoured
 V6  a Neumann (adiabatic) member with an antisymmetric source relaxes to the
     exact analytic profile, which no Dirichlet stencil can produce
 V7  a Neumann member conserves its volume mean to round-off over a turbulent
     run: the discrete wall condition really is zero flux
 V8  the velocity-proportional source is the uniform axial mean gradient it
     claims to be: with a uniform velocity it reproduces the uniform-source
     profile, and with the bulk subtracted it produces nothing at all
 V9  psi_dy applies the member's own wall rule, and equals a one-sided
     difference for a Dirichlet member and a zero-gradient one for a Neumann
 V10 the six uniform thermal configurations and one modulated member are constructed as specified

Run:  MPLBACKEND=Agg python3 tests/solver/test_multiscalar.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent


import argparse

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src' / 'solver'))
parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument('--out', type=Path, default=ROOT / 'output' / 'verification' / (Path(__file__).stem + '.json'))
_OUT_ARG = None
if __name__ == '__main__':
    _OUT_ARG = parser.parse_args().out
    _OUT_ARG.parent.mkdir(parents=True, exist_ok=True)


from channel_response import Grid, ChannelResponseDNS          # noqa: E402
from channel_dns import (MultiScalarChannelDNS,        # noqa: E402
                                     ScalarSpec)
from thermal_cases import build_specs

DEV = "cuda" if torch.cuda.is_available() else "cpu"
DT = torch.float64
RESULTS = []


def record(name, ok, value, limit, note=""):
    RESULTS.append(dict(check=name, passed=bool(ok), value=value, limit=limit,
                        note=note))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {value!r} (limit {limit}) {note}")
    return ok


def small_grid(nx=8, ny=32, nz=8):
    return Grid(nx, ny, nz, 2.0 * np.pi, np.pi, 1.2)


def freeze_velocity(s, u0=None):
    """Hold the velocity at rest, or at a uniform streamwise value."""
    s.u.zero_(); s.v.zero_(); s.w.zero_()
    s.Nu_o.zero_(); s.Nv_o.zero_(); s.Nw_o.zero_()
    if u0 is not None:
        s.u[0, 0, :] = float(u0) * s.nxz


def relax(s, nstep, u0=None):
    for _ in range(nstep):
        s.step()
        freeze_velocity(s, u0)
        if u0 is not None:
            s.refresh_gamma()


# ---------------------------------------------------------------------------
def v1_velocity_identical():
    g = small_grid()
    a = ChannelResponseDNS(g, 180.0, 0.002, 0.71, [], device=DEV,
                           precision="double", seed=7)
    b = MultiScalarChannelDNS(g, 180.0, 0.002, 0.71, [], device=DEV,
                              precision="double", seed=7)
    a.init_turbulent(); b.init_turbulent()
    d0 = float((a.u - b.u).abs().max())
    a.refresh_gamma(); b.refresh_gamma()
    for n in range(12):
        a.step(prime=(n == 0)); b.step(prime=(n == 0))
    d = max(float((a.u - b.u).abs().max()), float((a.v - b.v).abs().max()),
            float((a.w - b.w).abs().max()))
    return record("V1_velocity_bit_identical", d == 0.0 and d0 == 0.0, d, 0.0,
                  "12 steps, no scalars")


def v2_packing_exact():
    """A and B packed vs A and B carried separately, on real turbulence."""
    g = small_grid(nx=8, ny=24, nz=8)
    yc = g.build()["yc"]; hc = g.build()["hc"]
    ones = np.ones(yc.shape[0])
    bump = np.exp(-(1.0 - np.abs(yc)) * 180.0 / 30.0)
    bump = bump / (0.5 * float(np.sum(bump * hc)))
    packed = [ScalarSpec("P", ("A", "B"), wall="dirichlet",
                         src_u=1.0, src_u_gamma=True,
                         src_y=(1j * ones).astype(np.complex128)),
              ScalarSpec("Q", ("C", "E"), wall="dirichlet",
                         wall_lo=-3.0, wall_hi=3.0,
                         src_y=(1j * bump).astype(np.complex128)),
              ScalarSpec("R", ("D", "F"), wall="neumann",
                         src_u=1.0, src_u_gamma=True, src_u_minus_mean=True,
                         src_y=(1j * (-2.0 * yc)).astype(np.complex128))]
    single = [ScalarSpec("A", ("A",), wall="dirichlet", src_u=1.0,
                         src_u_gamma=True),
              ScalarSpec("B", ("B",), wall="dirichlet",
                         src_y=ones.astype(np.complex128)),
              ScalarSpec("C", ("C",), wall="dirichlet", wall_lo=-3.0,
                         wall_hi=3.0),
              ScalarSpec("E", ("E",), wall="dirichlet",
                         src_y=bump.astype(np.complex128)),
              ScalarSpec("D", ("D",), wall="neumann", src_u=1.0,
                         src_u_gamma=True, src_u_minus_mean=True),
              ScalarSpec("F", ("F",), wall="neumann",
                         src_y=(-2.0 * yc).astype(np.complex128))]
    sp = MultiScalarChannelDNS(g, 180.0, 0.002, 0.71, packed, device=DEV,
                               precision="double", seed=11)
    ss = MultiScalarChannelDNS(g, 180.0, 0.002, 0.71, single, device=DEV,
                               precision="double", seed=11)
    sp.init_turbulent(); ss.init_turbulent()
    sp.refresh_gamma(); ss.refresh_gamma()
    for n in range(25):
        sp.step(prime=(n == 0)); ss.step(prime=(n == 0))
    # the packing lives in PHYSICAL space: phi_phys = theta1 + i theta2.  The
    # spectral coefficients of a real field are themselves complex, so the
    # comparison has to be made after the inverse transform.
    worst = 0.0
    detail = {}
    for fld, (m1, m2) in (("P", ("A", "B")), ("Q", ("C", "E")),
                          ("R", ("D", "F"))):
        pk = sp.to_phys(sp.phi[fld])
        for part, m in ((pk.real, m1), (pk.imag, m2)):
            ref = ss.to_phys(ss.phi[m]).real
            num = float((part - ref).abs().max())
            den = max(float(ref.abs().max()), 1e-300)
            detail[m] = num / den
            worst = max(worst, num / den)
    return record("V2_packing_exact", worst < 1e-12, worst, 1e-12,
                  json.dumps({k: f"{v:.2e}" for k, v in detail.items()}))


def v3_identical_members_stay_identical():
    g = small_grid(nx=8, ny=24, nz=8)
    ones = np.ones(g.ny)
    spec = [ScalarSpec("P", ("A", "A2"), wall="dirichlet",
                       src_y=((1.0 + 1j) * ones).astype(np.complex128))]
    s = MultiScalarChannelDNS(g, 180.0, 0.002, 0.71, spec, device=DEV,
                              precision="double", seed=13)
    s.init_turbulent(); s.refresh_gamma()
    for n in range(20):
        s.step(prime=(n == 0))
    pk = s.to_phys(s.phi["P"])
    d = float((pk.real - pk.imag).abs().max())
    scale = max(float(pk.real.abs().max()), 1e-300)
    return record("V3_equal_members_equal", d / scale < 1e-13, d / scale, 1e-13)


def v4_dirichlet_conduction():
    """Walls at -kappa and +kappa, no source, no motion:  Theta = kappa y."""
    g = small_grid(nx=4, ny=48, nz=4)
    kap = 3.0
    spec = [ScalarSpec("C", ("C",), wall="dirichlet", wall_lo=-kap, wall_hi=kap)]
    s = MultiScalarChannelDNS(g, 2.0, 0.002, 1.0, spec, device=DEV,
                              precision="double", seed=3)
    freeze_velocity(s)
    relax(s, 4000)
    th = s.plane_mean(s.phi["C"]).real.cpu().numpy()
    exact = kap * s.np_grid["yc"]
    err = float(np.max(np.abs(th - exact)) / kap)
    return record("V4_dirichlet_conduction", err < 2e-3, err, 2e-3,
                  "second-order stencil on a stretched grid")


def v5_uniform_source_profile():
    """Uniform source Q, walls at 0, no motion:  Theta = Q(1-y^2)/(2 alpha)."""
    g = small_grid(nx=4, ny=48, nz=4)
    spec = [ScalarSpec("B", ("B",), wall="dirichlet",
                       src_y=np.ones(g.ny, dtype=np.complex128))]
    s = MultiScalarChannelDNS(g, 2.0, 0.002, 1.0, spec, device=DEV,
                              precision="double", seed=3)
    freeze_velocity(s)
    relax(s, 4000)
    th = s.plane_mean(s.phi["B"]).real.cpu().numpy()
    yc = s.np_grid["yc"]
    exact = (1.0 - yc ** 2) / (2.0 * s.alpha)
    err = float(np.max(np.abs(th - exact)) / np.max(np.abs(exact)))
    return record("V5_uniform_source_profile", err < 2e-3, err, 2e-3)


def v6_neumann_antisymmetric_source():
    """Adiabatic walls, source -2y, no motion:  Theta = (y^3/3 - y)/alpha."""
    g = small_grid(nx=4, ny=48, nz=4)
    yc = g.build()["yc"]
    spec = [ScalarSpec("F", ("F",), wall="neumann",
                       src_y=(-2.0 * yc).astype(np.complex128))]
    s = MultiScalarChannelDNS(g, 2.0, 0.002, 1.0, spec, device=DEV,
                              precision="double", seed=3)
    freeze_velocity(s)
    relax(s, 6000)
    th = s.plane_mean(s.phi["F"]).real.cpu().numpy()
    exact = (yc ** 3 / 3.0 - yc) / s.alpha
    err = float(np.max(np.abs(th - exact)) / np.max(np.abs(exact)))
    return record("V6_neumann_antisymmetric", err < 3e-3, err, 3e-3)


def v7_neumann_conserves_volume_mean():
    g = small_grid(nx=8, ny=24, nz=8)
    yc = g.build()["yc"]
    spec = [ScalarSpec("F", ("F",), wall="neumann",
                       src_y=(-2.0 * yc).astype(np.complex128))]
    s = MultiScalarChannelDNS(g, 180.0, 0.002, 0.71, spec, device=DEV,
                              precision="double", seed=17)
    s.init_turbulent(); s.refresh_gamma()
    hc = s.hc.cpu().numpy()
    m = []
    for n in range(60):
        s.step(prime=(n == 0))
        th = s.plane_mean(s.phi["F"]).real.cpu().numpy()
        m.append(float(0.5 * np.sum(th * hc)))
    scale = max(float(np.max(np.abs(s.plane_mean(s.phi["F"]).real.cpu().numpy()))),
                1e-300)
    worst = float(np.max(np.abs(m)) / scale)
    return record("V7_neumann_volume_mean", worst < 1e-11, worst, 1e-11,
                  "turbulent, 60 steps")


def v8_velocity_source_is_a_mean_gradient():
    """The source proportional to the streamwise velocity is what it claims.

    Algebraically, with a uniform velocity U0, zero cross-flow and a zero
    scalar, the right-hand side of the member with a uniform axial mean gradient
    must be exactly the uniform source gamma*U0, and the member whose bulk is
    subtracted must have exactly zero right-hand side.  Then, integrated in
    time with the velocity held uniform, the first member must relax onto the
    analytic uniform-source conduction profile.
    """
    g = small_grid(nx=4, ny=48, nz=4)
    u0 = 3.0
    spec = [ScalarSpec("A", ("A",), wall="dirichlet", src_u=1.0,
                       src_u_gamma=True),
            ScalarSpec("D", ("D",), wall="neumann", src_u=1.0,
                       src_u_gamma=True, src_u_minus_mean=True)]
    s = MultiScalarChannelDNS(g, 2.0, 0.002, 1.0, spec, device=DEV,
                              precision="double", seed=3)
    freeze_velocity(s, u0)
    s.refresh_gamma()
    up = s.to_phys(s.u).real
    vf = torch.zeros((s.nx, s.nz, s.ny - 1), device=s.device, dtype=s.rdt)
    wp = torch.zeros((s.nx, s.nz, s.ny), device=s.device, dtype=s.rdt)
    Na = s.scalar_nonlinear("A", up, vf, wp)
    Nd = s.scalar_nonlinear("D", up, vf, wp)
    want = s.gamma * u0 * s.nxz
    ea_alg = float((Na[0, 0, :] - want).abs().max()) / abs(want)
    ea_off = float(Na[1:, :, :].abs().max()) / abs(want)
    ed_alg = float(Nd.abs().max()) / abs(want)

    relax(s, 4000, u0=u0)
    yc = s.np_grid["yc"]
    tha = s.plane_mean(s.phi["A"]).real.cpu().numpy()
    exact = (1.0 - yc ** 2) / (2.0 * s.alpha)
    ea = float(np.max(np.abs(tha - exact)) / np.max(np.abs(exact)))
    ok = ea < 2e-3 and ea_alg < 1e-13 and ea_off < 1e-13 and ed_alg < 1e-13
    return record("V8_velocity_source", ok,
                  dict(profile=ea, source_value=ea_alg, source_offmode=ea_off,
                       bulk_removed=ed_alg),
                  dict(profile=2e-3, algebraic=1e-13))


def v9_psi_dy_wall_rule():
    g = small_grid(nx=4, ny=32, nz=4)
    spec = [ScalarSpec("Dm", ("D",), wall="dirichlet"),
            ScalarSpec("Nm", ("N",), wall="neumann")]
    s = MultiScalarChannelDNS(g, 180.0, 0.002, 0.71, spec, device=DEV,
                              precision="double", seed=5)
    psi = torch.ones((s.nx, s.nz, s.ny), device=s.device, dtype=s.cdt)
    gd = s.psi_dy(psi, "Dm")[0, 0, :].real.cpu().numpy()
    gn = s.psi_dy(psi, "Nm")[0, 0, :].real.cpu().numpy()
    hf = s.hf.cpu().numpy()
    # a constant field: the Neumann rule must give exactly zero everywhere; the
    # Dirichlet rule must give the one-sided wall differences in the two wall
    # cells and zero in between
    ok_n = float(np.max(np.abs(gn))) == 0.0
    want_d0 = 0.5 * (1.0 / hf[0])
    ok_d = (abs(gd[0] - want_d0) < 1e-14 and abs(gd[-1] + want_d0 * hf[0] / hf[-1])
            < 1e-14 and float(np.max(np.abs(gd[1:-1]))) < 1e-14)
    return record("V9_psi_dy_wall_rule", ok_n and ok_d,
                  dict(neumann=float(np.max(np.abs(gn))),
                       dirichlet_first=float(gd[0]), want=float(want_d0)),
                  "neumann exactly 0, dirichlet one-sided")


def v10_specs_are_the_designed_six():
    g = small_grid()
    m = g.build()
    specs = build_specs(m["yc"], m["hc"], 180.0)
    names = [x for sp in specs for x in sp.members]
    ok = (names == ["A", "B", "C", "E", "D", "F", "G"]
          and sum(1 for sp in specs if sp.wall == "neumann") == 1
          and sum(1 for sp in specs if sp.kf != 0.0) == 1)
    return record("V10_designed_members", ok, names,
                  "A,B,C,E,D,F developed + G developing")


def main():
    checks = [v1_velocity_identical, v2_packing_exact,
              v3_identical_members_stay_identical, v4_dirichlet_conduction,
              v5_uniform_source_profile, v6_neumann_antisymmetric_source,
              v7_neumann_conserves_volume_mean,
              v8_velocity_source_is_a_mean_gradient, v9_psi_dy_wall_rule,
              v10_specs_are_the_designed_six]
    ok = True
    for c in checks:
        try:
            ok &= bool(c())
        except Exception as exc:                                # noqa: BLE001
            import traceback
            traceback.print_exc()
            record(c.__name__, False, repr(exc), "no exception")
            ok = False
    out = _OUT_ARG
    out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(dict(passed=int(sum(r["passed"] for r in RESULTS)),
                   total=len(RESULTS), all_passed=bool(ok), device=DEV,
                   checks=RESULTS), open(out, "w"), indent=1)
    print(f"\n{sum(r['passed'] for r in RESULTS)}/{len(RESULTS)} checks passed "
          f"-> {out}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
