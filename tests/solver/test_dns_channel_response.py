"""Correctness tests for src/solver/channel_response.py.

These run on the CPU in double precision on tiny grids.  They test the parts a
wrong answer would hide in: the discrete operators, the projection, the laminar
fixed point, the exactness of the complex-envelope trick that the paired-scalar
design rests on, and the exact mean-scalar balance.

Run:  MPLBACKEND=Agg python3 tests/solver/test_dns_channel_response.py
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np
import torch



from pathlib import Path
import argparse

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src' / 'solver'))
parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument('--out', type=Path, default=ROOT / 'output' / 'verification' / (Path(__file__).stem + '.json'))
_OUT_ARG = None
if __name__ == '__main__':
    _OUT_ARG = parser.parse_args().out
    _OUT_ARG.parent.mkdir(parents=True, exist_ok=True)

from channel_response import (Grid, ChannelResponseDNS, centre_lap, face_lap,
                                  thomas_factor, thomas_solve)

torch.set_default_dtype(torch.float64)
RESULTS = []


def check(name, ok, detail):
    RESULTS.append(dict(name=name, pass_=bool(ok), detail=detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    return ok


def _centre_lap_error(ny):
    g = Grid(nx=4, ny=ny, nz=4, lx=1.0, lz=1.0, stretch=2.0)
    m = g.build()
    yc, hc, hf = m["yc"], m["hc"], m["hf"]
    T = lambda a: torch.tensor(a)
    fv = T(np.cos(2.0 * yc))
    a, b, c = centre_lap(T(hc), T(hf), torch.zeros(1), "dirichlet")
    lap = a * torch.roll(fv, 1, -1) + b * fv + c * torch.roll(fv, -1, -1)
    src = torch.zeros_like(fv)
    src[0] = np.cos(2.0) / (hf[0] * hc[0])
    src[-1] = np.cos(2.0) / (hf[-1] * hc[-1])
    lap = lap + src
    exact = T(-4.0 * np.cos(2.0 * yc))
    e = (lap - exact).abs() / exact.abs().max()

    # SOLUTION error: solve  (d2/dy2 - 1) f = g  with the manufactured g and the
    # exact Dirichlet data, and measure how the solution converges.  On a
    # stretched finite-volume grid the TRUNCATION error in the wall-adjacent row is only
    # first order while the SOLUTION error is second order (supraconvergence);
    # it is the solution error that the fractional-step method inherits.
    k2 = torch.ones(1)
    a, b, c = centre_lap(T(hc), T(hf), k2, "dirichlet")
    g_rhs = T((-4.0 - 1.0) * np.cos(2.0 * yc)) - src
    fac = thomas_factor(a.to(torch.complex128), b.to(torch.complex128),
                        c.to(torch.complex128))
    sol = thomas_solve(fac, g_rhs.to(torch.complex128)).real
    es = float((sol - T(np.cos(2.0 * yc))).abs().max())
    return float(e.max()), float(e[2:-2].max()), es


def t1_operator_consistency():
    """The finite-volume wall-normal Laplacian: pointwise inside, L2 globally.

    On a stretched grid the boundary cell of a finite-volume Laplacian is only
    first-order POINTWISE; the scheme is second order in the cell-height-weighted
    L2 norm, which is the norm the fractional-step method converges in.  Both
    facts are recorded rather than hidden, and the order is measured by
    refinement instead of asserted.
    """
    e_all_1, e_in_1, es_1 = _centre_lap_error(128)
    e_all_2, e_in_2, es_2 = _centre_lap_error(256)
    p_in = math.log2(e_in_1 / e_in_2)
    p_sol = math.log2(es_1 / es_2)
    ok = check("centre_lap interior truncation order >= 1.9",
               p_in > 1.9, f"observed order {p_in:.2f} "
                           f"(interior max rel err {e_in_1:.2e} -> {e_in_2:.2e})")
    ok &= check("centre_lap SOLUTION order >= 1.9 (supraconvergence)",
                p_sol > 1.9, f"observed order {p_sol:.2f} "
                             f"(max solution error {es_1:.2e} -> {es_2:.2e})")
    ok &= check("centre_lap truncation in the wall-adjacent row is first order, and is reported",
                e_all_1 > 10 * e_in_1,
                f"boundary max rel err {e_all_1:.2e} vs interior {e_in_1:.2e}; "
                f"the solution error is nevertheless second order")

    g = Grid(nx=4, ny=128, nz=4, lx=1.0, lz=1.0, stretch=2.0)
    m = g.build()
    T = lambda a: torch.tensor(a)
    hc, hf = T(m["hc"]), T(m["hf"])
    yfi = m["yf"][1:-1]
    fvv = T(np.sin(3.0 * yfi))
    a2, b2, c2 = face_lap(hc, hf, torch.zeros(1))
    lap2 = a2 * torch.roll(fvv, 1, -1) + b2 * fvv + c2 * torch.roll(fvv, -1, -1)
    ex2 = T(-9.0 * np.sin(3.0 * yfi))
    err2 = float((lap2[2:-2] - ex2[2:-2]).abs().max() / ex2.abs().max())
    ok &= check("face_lap second-order accurate (interior)", err2 < 5e-3,
                f"max rel err {err2:.3e}")
    return ok


def t2_thomas():
    n = 40
    rng = np.random.default_rng(0)
    a = torch.tensor(rng.standard_normal((3, n)) * 0.1)
    b = torch.tensor(2.0 + rng.random((3, n)))
    c = torch.tensor(rng.standard_normal((3, n)) * 0.1)
    a[:, 0] = 0.0
    c[:, -1] = 0.0
    d = torch.tensor(rng.standard_normal((3, n)) + 1j * rng.standard_normal((3, n)))
    fac = thomas_factor(a, b, c)
    x = thomas_solve(fac, d)
    res = a * torch.roll(x, 1, -1) + b * x + c * torch.roll(x, -1, -1) - d
    err = float(res.abs().max())
    return check("batched Thomas solve", err < 1e-12, f"max residual {err:.3e}")


def t3_laminar():
    """With no perturbation the code must reach exact laminar Poiseuille."""
    re = 8.0
    g = Grid(nx=4, ny=48, nz=4, lx=2.0, lz=2.0, stretch=1.2)
    s = ChannelResponseDNS(g, re_tau=re, dt=0.004, pr=1.0, kmodes=[],
                           device="cpu", precision="double")
    for n in range(6000):
        s.step(prime=(n == 0))
    U = (s.u[0, 0, :] / s.nxz).real.numpy()
    yc = s.np_grid["yc"]
    exact = 0.5 * re * (1.0 - yc ** 2)
    err = np.abs(U - exact).max() / exact.max()
    ok = check("laminar Poiseuille fixed point", err < 2e-3,
               f"max rel err {err:.3e} (U_c {U.max():.4f} vs {exact.max():.4f})")
    ok &= check("discrete divergence free", s.divergence_norm() < 1e-10,
                f"|div u|/|u| = {s.divergence_norm():.3e}")
    return ok


def t4_envelope_shift_exactness():
    """The complex-envelope trick must be EXACT.

    The envelope solved at forcing wavenumber k0 with its wall value in the
    (0,0) plane mode must equal, coefficient for coefficient, an ordinary
    (k=0) scalar whose wall value sits at the streamwise Fourier mode k0.
    This is the identity the complex-envelope formulation rests on.

    Two things have to be arranged before the identity can be seen at round-off,
    and both were found by measurement rather than assumed.

    (1) The VELOCITY keeps its 2/3 rule.  Removing it was tried first and is not
    admissible: the momentum equation is then aliasing-unstable on this small box
    and goes non-finite by step 150 at every initial amplitude tried (u_rms 0.3,
    0.6 and 1.5 all blow up).  That is a property of the untruncated momentum
    equation, not of the identity; both scalars ride the SAME velocity field
    whatever it does.

    (2) The SCALAR truncation is taken in the PHYSICAL wavenumber kx + k rather
    than in the envelope's own index.  Production uses the envelope-centred band,
    which is the correct dealiasing of the envelope equation -- it resolves the
    sidebands symmetrically about the forced mode -- but it is a DIFFERENT set of
    physical modes from the one a direct simulation retains, so the two are not
    coefficient-identical under it.  Removing the scalar truncation entirely does
    not fix that either, because the aliasing fold is taken modulo the grid index
    and is therefore not shift-equivariant: measured, the two formulations then
    differ by 4.2e-06, which is the aliasing error and not round-off.  With the
    physical-band mask the two retain the identical set of physical modes,
    products within it are alias free, and the identity must hold exactly.

    The comparison is over the WHOLE retained band, not the forced mode alone:
    physical mode kx + k0 of the envelope is streamwise mode kx + k0 of the
    direct field, so the envelope array rolled by the forced mode's index must
    equal the direct array coefficient for coefficient.

    The test asserts the fields are finite and non-trivial before it compares
    them, so neither a blow-up nor a dead scalar can be reported as agreement.
    """
    g = Grid(nx=8, ny=32, nz=8, lx=2.0 * np.pi, lz=np.pi, stretch=1.2)
    s = ChannelResponseDNS(g, re_tau=40.0, dt=0.002, pr=0.71, kmodes=[2.0],
                           device="cpu", precision="double",
                           dealias=True, dealias_scalar="physical")
    s.init_turbulent(u_rms=1.5, v_rms=0.5)
    ik = int(np.argmin(np.abs(s.np_grid["kx"] - 2.0)))
    assert abs(s.np_grid["kx"][ik] - 2.0) < 1e-12, s.np_grid["kx"]
    # The forced mode must survive the velocity 2/3 mask, or the direct
    # formulation would be truncating the very mode it carries.
    assert float(s.mask[ik, 0, 0]) == 1.0, "forced mode is outside the retained band"
    # and the two scalar masks must select the same PHYSICAL modes
    m_dir = s.mask_s[0.0][:, 0, 0].numpy()
    m_env = s.mask_s[2.0][:, 0, 0].numpy()
    assert np.array_equal(m_dir, np.roll(m_env, ik)), (m_dir, m_env)
    # move the k=0 scalar's wall source to the kx = k0 Fourier mode and remove
    # its uniform-heat-flux volumetric source
    src = torch.zeros_like(s.sc[0.0]["wall_src"])
    src[ik, 0, :] = s.sc[2.0]["wall_src"][0, 0, :]
    s.sc[0.0]["wall_src"] = src

    def patched(kf, up, vf, wp):        # same as the solver, minus the k=0 source
        d = s.sc[kf]
        pp = s.to_phys(s.phi[kf])
        pf = s.c2f(pp)
        return -(1j * d["kxs"] * s.to_spec_s(up * pp, kf)
                 + 1j * s.KZ * s.to_spec_s(wp * pp, kf)
                 + s.dy_f2c(s.to_spec_s(vf * pf, kf)))
    s.scalar_nonlinear = patched

    for n in range(400):
        s.step(prime=(n == 0))
    finite = bool(torch.isfinite(s.u).all() and torch.isfinite(s.phi[0.0]).all()
                  and torch.isfinite(s.phi[2.0]).all())
    if not finite:
        return check("complex-envelope shift identity is exact", False,
                     "the run went non-finite; the identity was never evaluated")
    direct = s.phi[0.0]                          # (nx, nz, ny), physical modes
    env = torch.roll(s.phi[2.0], shifts=ik, dims=0)   # same physical modes
    den = max(float(direct.abs().max()), 1e-30)
    assert den > 1e-8, f"the direct scalar is numerically zero ({den:.3e}); nothing was tested"
    nmode = int((direct.abs().amax(dim=(1, 2)) > 1e-10 * den).sum())
    assert nmode >= 3, f"only {nmode} streamwise modes are alive; the band is not exercised"
    err = float((direct - env).abs().max() / den)
    err0 = float((direct[ik] - s.phi[2.0][0]).abs().max() / den)
    return check("complex-envelope shift identity is exact", err < 1e-10,
                 f"max over the whole band |direct - envelope| / max|direct| = {err:.3e} "
                 f"({nmode} live streamwise modes; forced mode alone {err0:.3e}; "
                 f"|direct| max {den:.3e})")


def t5_mean_scalar_balance():
    """Exact mean balance of the k-mode envelope:
        i k U Phi + d q_v/dy + i k q_u = alpha (Phi'' - k^2 Phi)
    evaluated on a short turbulent run and time-averaged.
    """
    k0 = 2.0
    g = Grid(nx=16, ny=48, nz=16, lx=2.0 * np.pi, lz=np.pi, stretch=1.6)
    s = ChannelResponseDNS(g, re_tau=60.0, dt=0.0025, pr=0.71, kmodes=[k0],
                           device="cpu", precision="double")
    s.init_turbulent(u_rms=1.5, v_rms=0.5)
    for n in range(600):
        s.step(prime=(n == 0))
    acc = dict(U=0.0, Phi=0.0, qu=0.0, qv=0.0, n=0)
    for n in range(1500):
        s.step()
        if n % 5:
            continue
        up = s.to_phys(s.u).real
        vf = s.to_phys(s.v).real
        ph = s.to_phys(s.phi[k0])
        U = up.mean(dim=(0, 1))
        Phi = ph.mean(dim=(0, 1))
        vc = s.f2c(vf)
        acc["U"] = acc["U"] + U
        acc["Phi"] = acc["Phi"] + Phi
        acc["qu"] = acc["qu"] + ((up - U) * ph).mean(dim=(0, 1)) - 0.0 * Phi
        acc["qv"] = acc["qv"] + (vc * ph).mean(dim=(0, 1))
        acc["n"] += 1
    n = acc["n"]
    U = acc["U"] / n
    Phi = acc["Phi"] / n
    qu = acc["qu"] / n - 0.0
    qv = acc["qv"] / n
    # subtract the mean-product part: <u' psi> = <u phi> - U Phi
    qu = qu - 0.0                                  # already fluctuation-based
    qv = qv - U * 0.0
    hc, hf = s.hc, s.hf
    dqv = (torch.nn.functional.pad(s.c2f(qv), (1, 1))[1:]
           - torch.nn.functional.pad(s.c2f(qv), (1, 1))[:-1]) / hc
    a, b, c = centre_lap(hc, hf, torch.tensor([k0 ** 2]), "dirichlet")
    lap = (a * torch.roll(Phi, 1, -1) + b * Phi + c * torch.roll(Phi, -1, -1))
    wall = torch.zeros_like(Phi)
    wall[0] = 1.0 / (hf[0] * hc[0])
    wall[-1] = wall[-1] + 1.0 / (hf[-1] * hc[-1])
    lap = lap + wall
    lhs = 1j * k0 * U * Phi + dqv + 1j * k0 * qu
    rhs = s.alpha * lap
    scale = float(rhs.abs().max())
    err = float((lhs - rhs).abs().max() / scale)
    return check("mean k-mode scalar balance closes", err < 0.10,
                 f"max |imbalance| / max|alpha lap Phi| = {err:.3e} "
                 f"(statistical, short sample)")


def t6_convective_energy_conservation():
    """The convective operator must not create or destroy kinetic energy.

    The laminar test exercises the viscous, pressure and forcing terms but NOT
    the convective term, because laminar Poiseuille flow is unidirectional and
    its convective term vanishes identically.  This is the test that a sign or
    interpolation error in the staggered convective operator would fail -- and
    such an error would also quietly prevent turbulence from ever sustaining.
    """
    g = Grid(nx=64, ny=65, nz=48, lx=4.0 * np.pi, lz=4.0 * np.pi / 3.0, stretch=1.6)
    s = ChannelResponseDNS(g, re_tau=180.0, dt=0.0025, pr=0.71, kmodes=[],
                           device="cpu", precision="double")
    s.init_turbulent()
    Nu, Nv, Nw, _, _, _ = s.nonlinear()
    hc, hf = s.hc, s.hf
    e = ((torch.real(torch.conj(s.u) * Nu).sum(dim=(0, 1)) * hc).sum()
         + (torch.real(torch.conj(s.w) * Nw).sum(dim=(0, 1)) * hc).sum()
         + (torch.real(torch.conj(s.v) * Nv).sum(dim=(0, 1)) * hf[1:s.ny]).sum())
    sc = ((torch.abs(torch.conj(s.u) * Nu).sum(dim=(0, 1)) * hc).sum()
          + (torch.abs(torch.conj(s.w) * Nw).sum(dim=(0, 1)) * hc).sum()
          + (torch.abs(torch.conj(s.v) * Nv).sum(dim=(0, 1)) * hf[1:s.ny]).sum())
    r = float(abs(e / sc))
    ok = check("convective operator conserves kinetic energy", r < 1e-3,
               f"sum(u.N)/sum|u.N| = {r:.3e}")
    ok &= check("initial condition is discretely divergence free",
                s.divergence_norm() < 1e-10, f"|div u|/|u| = {s.divergence_norm():.2e}")
    up = s.to_phys(s.u).real
    ufl = up - up.mean(dim=(0, 1))
    yp = (1.0 - np.abs(s.np_grid["yc"])) * 180.0
    i = int(np.argmin(np.abs(yp - 20.0)))
    urms = float(ufl[:, :, i].std())
    ok &= check("initial perturbation reaches a turbulence-like amplitude",
                1.5 < urms < 4.0,
                f"u_rms = {urms:.2f} at y+ = {yp[i]:.1f} (a filtered field that is "
                f"not renormalised gives 0.8 and the channel relaminarises)")
    return ok


if __name__ == "__main__":
    ok = True
    ok &= t1_operator_consistency()
    ok &= t2_thomas()
    ok &= t3_laminar()
    ok &= t4_envelope_shift_exactness()
    ok &= t5_mean_scalar_balance()
    ok &= t6_convective_energy_conservation()
    json.dump(RESULTS, open(_OUT_ARG, "w"), indent=1)
    print("\nALL PASS" if ok else "\nSOME TESTS FAILED")
    sys.exit(0 if ok else 1)
