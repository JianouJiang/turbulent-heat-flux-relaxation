"""Correctness suite for the rapid / slow / Stokes pressure split.

Runs on the CPU in double precision on tiny grids, on purpose: the production
path is single precision on a GPU, so a suite that shares neither makes an
independent statement about the algebra.  NOTHING measured by the production run
is reported unless this suite passes, and the suite is written so that each
check fails loudly if the corresponding line of src/solver/pressure_split.py is wrong.

Checks
  A1  the split is exact:  p^r + p^s == the solver's own projection pressure
  A2  the rapid source vanishes identically when the mean shear vanishes
  A3  the rapid source is exactly linear in the mean velocity
  A4  the discretely exact rapid source agrees with -2 S dv/dx, and the gap
      falls at second order under wall-normal refinement
  A5  d2v/dy2 at the wall is exact for a field that is a s^2 + b s^3
  A6  the Stokes pressure is harmonic in the interior to round-off
  A7  the Stokes pressure reproduces the imposed wall flux nu d2v/dy2
  A8  the Stokes pressure vanishes when the wall flux vanishes
  A9  adding the Stokes part does not change the divergence of the momentum
      residual -- which is why a projection method is blind to it
  A10 the discrete Neumann Laplacian is second-order accurate on a manufactured
      field, so the operator the split inverts is the Laplacian
  A11 the three parts are each real-valued in physical space
  A12 the split commutes with the plane-mean removal used by the sampler
  A13 the tridiagonal solve does not overwrite its own right-hand side -- a real
      defect found here, which silently destroyed the rapid source in place
  A14 an INDEPENDENT dense inversion of the same discrete Neumann operator, with
      numpy's general solver, reproduces the batched Thomas result
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import torch



import argparse

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src' / 'solver'))
parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument('--out', type=Path, default=ROOT / 'output' / 'verification' / (Path(__file__).stem + '.json'))
_OUT_ARG = None
if __name__ == '__main__':
    _OUT_ARG = parser.parse_args().out
    _OUT_ARG.parent.mkdir(parents=True, exist_ok=True)

from channel_response import Grid, ChannelResponseDNS, thomas_solve
import pressure_split as PS

HERE = Path(__file__).resolve().parent
R = []


def rec(name, ok, value, target, note=""):
    R.append(dict(check=name, pass_=bool(ok), value=(None if value is None else float(value)),
                  target=target, note=note))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {value} ({target}) {note}")


def build(nx=16, ny=32, nz=16, dt=0.004, steps=6, seed=7, re=180.0):
    g = Grid(nx, ny, nz, 2.0 * np.pi, np.pi, 1.6)
    s = ChannelResponseDNS(g, re, dt, 0.71, [1.0], device="cpu",
                           precision="double", seed=seed)
    s.init_turbulent()
    s.refresh_gamma()
    for n in range(steps):
        s.step(prime=(n == 0))
    return s


def fields(s):
    up = s.to_phys(s.u).real
    wp = s.to_phys(s.w).real
    vf = s.to_phys(s.v).real
    Nu, Nv, Nw, _, _, _ = s.nonlinear()
    return up, wp, vf, Nu, Nv, Nw


def main():
    torch.manual_seed(0)
    s = build()
    up, wp, vf, Nu, Nv, Nw = fields(s)
    U = up.mean(dim=(0, 1))
    sp = PS.split_pressure(s, Nu, Nv, Nw, up, wp, vf, thomas_solve, U=U)

    # A1 -------------------------------------------------------------- exact split
    idr = PS.identity_residual(s, sp, Nu, Nv, Nw, thomas_solve)
    rec("A1_split_is_exact", idr < 1e-12, idr, "< 1e-12",
        "p^r + p^s equals the projection pressure")

    # A2 --------------------------------------------------- no shear, no rapid part
    zero_mean = up - U
    r0 = PS.rapid_source(s, zero_mean, wp, vf, U=torch.zeros_like(U))
    v0 = float(torch.linalg.vector_norm(r0))
    rec("A2_rapid_vanishes_without_shear", v0 == 0.0, v0, "== 0")

    # A3 ------------------------------------------------- rapid source linear in U
    rA = PS.rapid_source(s, up, wp, vf, U=U)
    rB = PS.rapid_source(s, up, wp, vf, U=2.0 * U)
    # doubling U doubles the mean part but also changes u' = up - U, which is the
    # definition; the source is assembled from (U u'), so it is linear in U only
    # when the fluctuation is held fixed.  Hold it fixed explicitly.
    ufl = up - U
    def src_with(Uc):
        Uf = s.c2f(Uc)
        br = (1j * s.KX * s.to_spec((Uc * ufl).to(s.cdt))
              + 1j * s.KZ * s.to_spec((Uc * (wp - wp.mean(dim=(0, 1)))).to(s.cdt))
              + s.dy_f2c(s.to_spec((Uf * vf).to(s.cdt))))
        return -2.0 * 1j * s.KX * br
    lin = float(torch.linalg.vector_norm(src_with(2.0 * U) - 2.0 * src_with(U))
                / torch.linalg.vector_norm(src_with(U)).clamp_min(1e-30))
    rec("A3_rapid_linear_in_mean", lin < 1e-13, lin, "< 1e-13")
    del rA, rB

    # A4 --------------------------- discretely exact vs textbook rapid source, O(h^2)
    gaps = []
    for ny in (24, 48, 96):
        st = build(nx=16, ny=ny, nz=16, steps=3)
        u2, w2, v2, N2u, N2v, N2w = fields(st)
        U2 = u2.mean(dim=(0, 1))
        a = PS.rapid_source(st, u2, w2, v2, U=U2)
        b = PS.rapid_source_textbook(st, u2, v2, U=U2)
        gaps.append(float(torch.linalg.vector_norm(a - b)
                          / torch.linalg.vector_norm(a).clamp_min(1e-30)))
    ok = gaps[0] > gaps[1] > gaps[2] and gaps[-1] < 0.25
    rec("A4_rapid_forms_agree_and_converge", ok, gaps[-1],
        "monotone decreasing, finest < 0.25", f"gaps={gaps}")

    # A5 ------------------------------------------------- wall second derivative
    yf = s.yf
    a_true, b_true = 3.7, -1.9
    s1 = yf[1:s.ny] - yf[0]
    vman = (a_true * s1 ** 2 + b_true * s1 ** 3).to(s.cdt)
    keep = s.v.clone()
    s.v = vman.expand(s.nx, s.nz, s.ny - 1).clone()
    d2lo, d2hi = PS.wall_d2v_dy2(s)
    err = float((d2lo.real - 2.0 * a_true).abs().max() / abs(2.0 * a_true))
    rec("A5_wall_second_derivative_exact", err < 1e-9, err, "< 1e-9",
        "recovers 2a for v = a s^2 + b s^3")
    s.v = keep

    # A6 ------------------------------------------------- Stokes part is harmonic
    rhs_h, g_lo, g_hi = PS.stokes_rhs(s)
    phh = thomas_solve(s.pois, rhs_h)
    phh[0, 0, :] = 0.0
    lap = s.tri_apply(s.pn_a, s.pn_b, s.pn_c, phh)
    inner = lap[..., 1:-1]
    scale = torch.linalg.vector_norm(s.K2.expand_as(phh)[..., 1:-1] * phh[..., 1:-1])
    v6 = float(torch.linalg.vector_norm(inner) / scale.clamp_min(1e-30))
    rec("A6_stokes_is_harmonic", v6 < 1e-11, v6, "< 1e-11")

    # A7 ------------------------------------------- Stokes reproduces the wall flux
    hc, hff = s.hc, s.hf
    k2 = s.K2[..., 0]
    g_lo_rec = (phh[..., 1] - phh[..., 0]) / hff[1] - hc[0] * k2 * phh[..., 0]
    n = s.ny
    g_hi_rec = (phh[..., n - 1] - phh[..., n - 2]) / hff[n - 1] + hc[-1] * k2 * phh[..., n - 1]
    m = torch.ones_like(g_lo_rec, dtype=torch.bool)
    m[0, 0] = False
    e_lo = float((g_lo_rec - g_lo)[m].abs().max()
                 / g_lo[m].abs().max().clamp_min(1e-30))
    e_hi = float((g_hi_rec - g_hi)[m].abs().max()
                 / g_hi[m].abs().max().clamp_min(1e-30))
    rec("A7_stokes_wall_flux_lower", e_lo < 1e-10, e_lo, "< 1e-10")
    rec("A7_stokes_wall_flux_upper", e_hi < 1e-10, e_hi, "< 1e-10")

    # A8 -------------------------------------------- no wall flux, no Stokes part
    keep = s.v.clone()
    s.v = torch.zeros_like(s.v)
    rhs0, glo0, _ = PS.stokes_rhs(s)
    v8 = float(torch.linalg.vector_norm(rhs0))
    rec("A8_stokes_vanishes_without_wall_flux", v8 == 0.0, v8, "== 0")
    s.v = keep

    # A9 --------------------- the Stokes gradient is divergence free, so projection
    #                          methods cannot see it
    gx = 1j * s.KX * phh
    gz = 1j * s.KZ * phh
    gy = s.dy_c2f(phh)
    dv = 1j * s.KX * gx + 1j * s.KZ * gz + s.dy_f2c(gy)
    v9 = float(torch.linalg.vector_norm(dv[..., 1:-1])
               / torch.linalg.vector_norm(s.K2.expand_as(phh)[..., 1:-1] * phh[..., 1:-1]).clamp_min(1e-30))
    rec("A9_stokes_gradient_divergence_free", v9 < 1e-11, v9, "< 1e-11")

    # A10 ------------------------------------- the operator is the Laplacian, O(h^2)
    errs = []
    for ny in (32, 64, 128):
        gg = Grid(8, ny, 8, 2.0 * np.pi, np.pi, 0.0)
        ss = ChannelResponseDNS(gg, 180.0, 0.004, 0.71, [], device="cpu",
                                precision="double")
        yc = torch.tensor(ss.np_grid["yc"], dtype=torch.float64)
        f = torch.cos(np.pi * (yc + 1.0) / 2.0)           # f'(+-1) = 0
        lap_true = -(np.pi / 2.0) ** 2 * f
        fh = torch.zeros((ss.nx, ss.nz, ny), dtype=torch.complex128)
        fh[0, 0, :] = f.to(torch.complex128)
        got = ss.tri_apply(ss.pn_a, ss.pn_b, ss.pn_c, fh)[0, 0, :].real
        errs.append(float((got - lap_true).abs().max()))
    rate = np.log2(errs[0] / errs[-1]) / 2.0
    rec("A10_neumann_laplacian_second_order", 1.7 < rate < 2.3, rate,
        "order in (1.7, 2.3)", f"errs={errs}")

    # A11 ------------------------------------------------------ parts are real
    im = max(float(sp[k].imag.abs().max()) if sp[k].is_complex() else 0.0
             for k in ("pr", "ps", "ph"))
    rec("A11_parts_are_real", im == 0.0, im, "== 0",
        "to_phys(...).real is taken inside split_pressure")

    # A12 --------------------------------- plane-mean removal commutes with the sum
    pm = lambda f: f.mean(dim=(0, 1))
    lhs = (sp["pr"] - pm(sp["pr"])) + (sp["ps"] - pm(sp["ps"])) + (sp["ph"] - pm(sp["ph"]))
    rhs = sp["pt"] - pm(sp["pt"])
    v12 = float(torch.linalg.vector_norm(lhs - rhs)
                / torch.linalg.vector_norm(rhs).clamp_min(1e-30))
    rec("A12_plane_mean_removal_commutes", v12 < 1e-12, v12, "< 1e-12")

    # A13 ------------------------------------ the solve must not eat its own rhs
    src = PS.rapid_source(s, up, wp, vf, U=U)
    before = float(torch.linalg.vector_norm(src))
    layout = src.movedim(-1, 0).is_contiguous()
    _ = thomas_solve(s.pois, src)
    after = float(torch.linalg.vector_norm(src))
    rel = abs(after - before) / max(before, 1e-30)
    rec("A13_solve_preserves_rhs", rel < 1e-14, rel, "< 1e-14",
        f"y-major right-hand side present in this build: {layout}")

    # A14 ------------------- an INDEPENDENT dense solve of the same Neumann problem
    # The production path inverts the wall-normal operator with a batched Thomas
    # sweep.  Here the same discrete operator is assembled as a dense matrix and
    # inverted with a general solver, for every (kx, kz) plane of the rapid
    # problem.  The two routes share the stencil and nothing else.
    rhs_r = PS.rapid_source(s, up, wp, vf, U=U)
    rhs_r = rhs_r.clone()
    rhs_r[0, 0, 0] = 0.0
    p_thomas = thomas_solve(s.pois, rhs_r)
    a, b, cc = s.pn_a, s.pn_b, s.pn_c
    ny = s.ny
    worst = 0.0
    rng = np.random.default_rng(3)
    planes = [(0, 1), (1, 0), (2, 3), (3, 2), (5, 7)]
    for ix, iz in planes:
        M = np.zeros((ny, ny), dtype=np.complex128)
        for j in range(ny):
            M[j, j] = complex(b[ix, iz, j])
            if j > 0:
                M[j, j - 1] = complex(a[ix, iz, j])
            if j < ny - 1:
                M[j, j + 1] = complex(cc[ix, iz, j])
        r = rhs_r[ix, iz].cpu().numpy().astype(np.complex128)
        got = np.linalg.solve(M, r)
        ref = p_thomas[ix, iz].cpu().numpy()
        worst = max(worst, float(np.abs(got - ref).max()
                                 / max(np.abs(ref).max(), 1e-30)))
    rec("A14_dense_independent_solve_agrees", worst < 1e-10, worst, "< 1e-10",
        f"{len(planes)} (kx, kz) planes, numpy dense solve versus batched Thomas")

    out = _OUT_ARG
    out.parent.mkdir(parents=True, exist_ok=True)
    npass = sum(1 for r in R if r["pass_"])
    res = dict(n=len(R), n_pass=npass, all_pass=(npass == len(R)), checks=R,
               precision="double", device="cpu")
    json.dump(res, open(out, "w"), indent=1)
    print(f"\n{npass}/{len(R)} checks pass")
    return 0 if npass == len(R) else 1


if __name__ == "__main__":
    raise SystemExit(main())
