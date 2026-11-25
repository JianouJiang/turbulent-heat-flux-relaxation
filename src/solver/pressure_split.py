"""Rapid, slow and harmonic (Stokes) parts of the fluctuating pressure in a channel.

The pressure obeys a Poisson equation with two source terms, and the wall adds a third piece:

    lap p  =  -2 S(y) dv/dx                                  (rapid, source)
             - d2/dx_i dx_j ( u_i' u_j' - <u_i' u_j'> )      (slow, source)
    dp/dy|_wall = nu d2v/dy2|_wall                           (Stokes, boundary)

so  p = p^r + p^s + p^h  exactly, with

    lap p^r = rapid source,      dp^r/dy|_w = 0
    lap p^s = slow source,       dp^s/dy|_w = 0
    lap p^h = 0,                 dp^h/dy|_w = nu d2v/dy2|_w .

This split is standard for the pressure fluctuation itself and for the
pressure-strain correlation (Kim, J. Fluid Mech. 205, 421 (1989)).  Here it is
applied to the correlations of pressure and temperature in the heat-flux budget.

THE PROJECTION PRESSURE
-----------------------
A fractional-step solver's pressure satisfies the HOMOGENEOUS Neumann problem by
construction, so it is p^r + p^s and it is missing p^h entirely.  Since
lap p^h = 0, adding p^h does not change the divergence of the momentum residual,
which is exactly why a projection method never notices it.  It does change the
budget: p^h is the only part that carries the wall's own signature.  This module
computes all three, and the harmonic part is reported separately.

DISCRETE EXACTNESS
------------------
The rapid source is assembled from the SAME discrete derivatives the solver uses
for the nonlinear term, so that

    rapid_source + slow_source == div N   to round-off,

where div N is the exact right-hand side the solver's own pressure solve uses.
`rapid_source_textbook` returns the analytic form -2 S dv/dx instead; the two
agree to the discretisation order.  Only the mean STREAMWISE velocity is treated
as mean; the plane means of v and w are not removed from the rapid source, so
the (very small) rapid contribution they would carry is counted as slow.
"""
from __future__ import annotations

import torch


# ---------------------------------------------------------------------------
# sources
# ---------------------------------------------------------------------------
def rapid_source(s, up, wp, vf, U=None):
    """Discretely exact rapid part of  div N,  assembled like the solver's N.

    The mean-fluctuation cross terms of the solver's own nonlinear term sum
    to

        -2 i kx * [ i kx F(U u') + i kz F(U w') + d/dy|_f2c F(U_f v_f) ]
      = -2 i kx * div( U u_j' )   =   -2 i kx F( v' dU/dy )   in the continuum,

    because div u' = 0 discretely to round-off after the projection.  Assembling
    it this way, rather than from S(y) directly, is what makes the split exact
    in the discrete equations.

    up, wp: (nx, nz, ny) real physical streamwise/spanwise velocity
    vf    : (nx, nz, ny-1) real physical wall-normal velocity on interior faces
    U     : (ny,) plane-mean streamwise velocity; computed here when omitted
    """
    if U is None:
        U = up.mean(dim=(0, 1))
    W = wp.mean(dim=(0, 1))
    ufl = up - U
    wfl = wp - W
    Uf = s.c2f(U)
    br = (1j * s.KX * s.to_spec((U * ufl).to(s.cdt))
          + 1j * s.KZ * s.to_spec((U * wfl).to(s.cdt))
          + s.dy_f2c(s.to_spec((Uf * vf).to(s.cdt))))
    return -2.0 * 1j * s.KX * br


def rapid_source_textbook(s, up, vf, U=None):
    """The analytic rapid source  -2 S(y) dv/dx,  S = dU/dy at cell centres.

    Present only to bound the discretisation error of `rapid_source`; it is
    never used to build a reported pressure field.
    """
    if U is None:
        U = up.mean(dim=(0, 1))
    S = _ddy_from_walls(U, s.hf)
    vc = s.f2c(vf)
    return -2.0 * (S * (1j * s.KX * s.to_spec(vc.to(s.cdt))))


def _ddy_from_walls(U, hf):
    """dU/dy at cell centres with U = 0 at both walls (no-slip)."""
    ny = U.shape[-1]
    g = torch.zeros(U.shape[:-1] + (ny + 1,), dtype=U.dtype, device=U.device)
    g[..., 0] = U[..., 0] / hf[0]
    g[..., 1:ny] = (U[..., 1:] - U[..., :-1]) / hf[1:ny]
    g[..., ny] = -U[..., -1] / hf[ny]
    return 0.5 * (g[..., :-1] + g[..., 1:])


def total_source(s, Nu, Nv, Nw):
    """div N, the right-hand side of the solver's own pressure Poisson problem."""
    rhs = 1j * s.KX * Nu + 1j * s.KZ * Nw + s.dy_f2c(Nv)
    return rhs


# ---------------------------------------------------------------------------
# the wall condition and the Stokes part
# ---------------------------------------------------------------------------
def wall_d2v_dy2(s):
    """d2v/dy2 at both walls, in (kx, kz) space, from the interior faces.

    On a no-slip wall u = v = w = 0 over the whole plane, so continuity gives
    dv/dy = -(du/dx + dw/dz) = 0 there as well.  v therefore behaves as
    a s^2 + b s^3 in the wall distance s, and a is fixed by the two nearest
    interior faces.  d2v/dy2|_wall = 2a.  The cubic term is retained because
    the first two faces are not equally spaced under the tanh stretching.
    """
    yf = s.yf
    v = s.v                                   # (nx, nz, ny-1), faces 1 .. ny-1
    s1 = yf[1] - yf[0]
    s2 = yf[2] - yf[0]
    den_lo = s1 ** 2 * s2 ** 3 - s2 ** 2 * s1 ** 3
    a_lo = (v[..., 0] * s2 ** 3 - v[..., 1] * s1 ** 3) / den_lo
    n = s.ny
    t1 = yf[n] - yf[n - 1]
    t2 = yf[n] - yf[n - 2]
    den_hi = t1 ** 2 * t2 ** 3 - t2 ** 2 * t1 ** 3
    a_hi = (v[..., n - 2] * t2 ** 3 - v[..., n - 3] * t1 ** 3) / den_hi
    return 2.0 * a_lo, 2.0 * a_hi


def stokes_rhs(s):
    """Right-hand side that imposes  dp/dy|_wall = nu d2v/dy2|_wall  with lap p = 0.

    The solver's Neumann Laplacian at the first cell is
        (p_1 - p_0)/(hf_1 hc_0) - k2 p_0 ,
    i.e. it has already set the lower-face flux to zero.  Prescribing a flux
    g_lo there means the Laplacian must equal  rhs - g_lo/hc_0, so the
    homogeneous problem is driven by +g_lo/hc_0.  The upper wall carries the
    opposite sign because its flux leaves the last cell.
    """
    d2lo, d2hi = wall_d2v_dy2(s)
    g_lo = s.nu * d2lo
    g_hi = s.nu * d2hi
    rhs = torch.zeros((s.nx, s.nz, s.ny), device=s.device, dtype=s.cdt)
    rhs[..., 0] = g_lo / s.hc[0]
    rhs[..., -1] = -g_hi / s.hc[-1]
    rhs[0, 0, :] = 0.0                        # plane mean carries no fluctuation
    return rhs, g_lo, g_hi


# ---------------------------------------------------------------------------
# the three pressures
# ---------------------------------------------------------------------------
def split_pressure(s, Nu, Nv, Nw, up, wp, vf, thomas_solve, U=None):
    """Return the three physical-space fluctuating pressures and diagnostics.

    Every field has its plane mean removed: the plane mean of p correlates with
    nothing that has zero plane mean, and the (0,0) mode of a Neumann problem is
    only defined up to a constant anyway.
    """
    rhs_t = total_source(s, Nu, Nv, Nw)
    rhs_r = rapid_source(s, up, wp, vf, U=U)
    rhs_s = rhs_t - rhs_r
    rhs_h, g_lo, g_hi = stokes_rhs(s)
    for r in (rhs_t, rhs_r, rhs_s):
        r[0, 0, 0] = 0.0

    pr = thomas_solve(s.pois, rhs_r)
    ps = thomas_solve(s.pois, rhs_s)
    ph = thomas_solve(s.pois, rhs_h)
    for p in (pr, ps, ph):
        p[0, 0, :] = 0.0

    to_r = lambda f: s.to_phys(f).real
    out = dict(pr=to_r(pr), ps=to_r(ps), ph=to_r(ph))
    out["pt"] = out["pr"] + out["ps"] + out["ph"]
    out["g_lo"], out["g_hi"] = g_lo, g_hi
    out["rhs_r"], out["rhs_s"], out["rhs_t"] = rhs_r, rhs_s, rhs_t
    return out


def identity_residual(s, out, Nu, Nv, Nw, thomas_solve):
    """|| (p^r + p^s) - p_projection || / || p_projection ||.

    p_projection is the solver's own homogeneous-Neumann pressure.  The split is
    constructed to make this round-off, so a non-round-off value is a bug, not a
    physical statement.  Cheap enough to evaluate periodically during a run.
    """
    rhs = total_source(s, Nu, Nv, Nw)
    rhs[0, 0, 0] = 0.0
    ph_p = thomas_solve(s.pois, rhs)
    ph_p[0, 0, :] = 0.0
    p_proj = s.to_phys(ph_p).real
    num = torch.linalg.vector_norm(out["pr"] + out["ps"] - p_proj)
    den = torch.linalg.vector_norm(p_proj).clamp_min(1e-30)
    return float(num / den)
