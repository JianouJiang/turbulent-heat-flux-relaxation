"""Turbulent channel DNS with passive scalars carried as complex envelopes: grid, tridiagonal solver, base class.

The passive-scalar equation is linear in the scalar, so a heating modulated along the flow as Re{exp(ikx)}
produces exactly

    theta(x, y, z, t) = Re{ phi(x, y, z, t) exp(ikx) }

with a complex envelope phi that is periodic in the same box as the velocity and obeys

    d phi/dt + u_j d_j^(k) phi = alpha d_j^(k) d_j^(k) phi ,      d_1^(k) = d/dx + ik .

In the streamwise Fourier direction this is the ordinary scalar equation with kx replaced by kx + k. One complex
field per heating wavenumber therefore gives the complete linear response of the thermal field at any real k, in
the same velocity field as every other scalar. A member with k = 0 is an ordinary scalar.

NUMERICS
--------
The GPU code implements the numerical design of DIABLO (Taylor 2008, chapter VI).
The x and z directions use a Fourier expansion with two-thirds dealiasing.
The y direction uses second-order finite differences on a staggered grid with
hyperbolic-tangent stretching (u, w, p and scalars at cell centres, v at faces).  Semi-implicit
low-storage Runge-Kutta 3 (Spalart, Moser & Rogers 1991, J. Comput. Phys. 96,
297): explicit convection, Crank-Nicolson viscous/diffusive.  Fractional-step
projection with the discretely compatible Poisson matrix L = D G, so the
discrete divergence is zero to round-off.  Constant mean pressure gradient, so
Re_tau is exact by construction.  All tridiagonal systems of a substep are
stacked into one batch, so the y sweep costs 2*Ny kernel launches per substep.

Written for a GPU (PyTorch with CUDA); it also runs on a CPU, which is practical for small grids only.
The thermal configurations of the study are defined on top of this class in channel_dns.py.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import torch


# ----------------------------------------------------------------------------
# grid
# ----------------------------------------------------------------------------
@dataclass
class Grid:
    nx: int
    ny: int          # number of cells
    nz: int
    lx: float
    lz: float
    stretch: float   # tanh stretching parameter; 0 => uniform

    def build(self):
        n = self.ny
        j = np.arange(n + 1, dtype=np.float64)
        if self.stretch > 0:
            s = np.tanh(self.stretch * (2.0 * j / n - 1.0)) / np.tanh(self.stretch)
        else:
            s = 2.0 * j / n - 1.0
        yf = s.copy()
        yf[0], yf[-1] = -1.0, 1.0
        yc = 0.5 * (yf[:-1] + yf[1:])
        hc = yf[1:] - yf[:-1]
        hf = np.empty(n + 1, dtype=np.float64)
        hf[0] = yc[0] - yf[0]
        hf[1:n] = yc[1:] - yc[:-1]
        hf[n] = yf[n] - yc[n - 1]
        kx = 2.0 * np.pi * np.fft.fftfreq(self.nx, d=self.lx / self.nx)
        kz = 2.0 * np.pi * np.fft.fftfreq(self.nz, d=self.lz / self.nz)
        return dict(yf=yf, yc=yc, hc=hc, hf=hf, kx=kx, kz=kz)


# ----------------------------------------------------------------------------
# batched Thomas algorithm
# ----------------------------------------------------------------------------
def thomas_factor(a, b, c):
    """Pre-factor tridiagonal systems given as (..., n) diagonals.

    The factors are returned with the wall-normal index FIRST and contiguous.
    The Thomas sweep is inherently sequential in y, so it costs 2n kernel
    launches; with y as the last axis each launch touches a stride-n gather,
    and that traffic dominates the cost of a time step on a GPU.
    With y first every launch is one contiguous block of (batch) elements.
    """
    n = a.shape[-1]
    bp = torch.empty_like(b)
    m = torch.zeros_like(a)
    bp[..., 0] = b[..., 0]
    for j in range(1, n):
        m[..., j] = a[..., j] / bp[..., j - 1]
        bp[..., j] = b[..., j] - m[..., j] * c[..., j - 1]
    inv_bp = 1.0 / bp
    cob = c * inv_bp                       # c_j / b'_j, so the back sweep fuses
    mv = lambda t: t.movedim(-1, 0).contiguous()
    return mv(m), mv(inv_bp), mv(cob)


def thomas_solve(fac, d):
    """Solve the pre-factored systems for RHS d (..., n).

    The sweep is sequential in y, so its cost is kernel launches, not flops.
    Each row is ONE fused addcmul: the forward elimination is
    x_j <- x_j - m_j x_{j-1}, then the whole array is scaled by 1/b'_j in a
    single call, and the back substitution is x_j <- x_j - (c_j/b'_j) x_{j+1}.
    That is 2n launches instead of about 6n.
    """
    m, inv_bp, cob = fac                    # (n, ...) contiguous
    # `.contiguous()` alone is NOT safe here.  The forward sweep writes into x in
    # place, so x must never alias d.  Some right-hand sides come out of the
    # broadcasting arithmetic with a y-major layout, for which d.movedim(-1, 0)
    # is ALREADY contiguous and `.contiguous()` returns d itself -- the solve
    # would then destroy the caller's array, which the pressure split still
    # needs afterwards.  Cost is unchanged: the non-contiguous branch copies
    # anyway.
    xv = d.movedim(-1, 0)                   # (n, ...)
    x = xv.clone() if xv.is_contiguous() else xv.contiguous()
    n = x.shape[0]
    for j in range(1, n):
        x[j] = torch.addcmul(x[j], m[j], x[j - 1], value=-1)
    x.mul_(inv_bp)
    for j in range(n - 2, -1, -1):
        x[j] = torch.addcmul(x[j], cob[j], x[j + 1], value=-1)
    return x.movedim(0, -1).contiguous()


# ----------------------------------------------------------------------------
# tridiagonal stencils
# ----------------------------------------------------------------------------
def centre_lap(hc, hf, k2, wall):
    """Discrete d2/dy2 - k2 for a centre variable.

    wall='dirichlet': the (known) wall value is a source handled by the caller.
    wall='neumann'  : zero wall-normal flux at the wall.
    hc: (ny,), hf: (ny+1,), k2: broadcastable to (..., 1) or (..., ny).
    """
    ny = hc.shape[0]
    lo = 1.0 / (hf[:ny] * hc)
    up = 1.0 / (hf[1:] * hc)
    diag = -(lo + up)
    a = lo.clone()
    c = up.clone()
    if wall == "neumann":
        diag = diag.clone()
        diag[0] = diag[0] + lo[0]
        diag[-1] = diag[-1] + up[-1]
    a[0] = 0.0
    c[-1] = 0.0
    shape = torch.broadcast_shapes(k2.shape, (ny,))
    return (a.expand(shape).clone(), (diag - k2).expand(shape).clone(),
            c.expand(shape).clone())


def face_lap(hc, hf, k2):
    """Discrete d2/dy2 - k2 for v on interior faces 1..ny-1 (v = 0 at walls)."""
    ny = hc.shape[0]
    lo = 1.0 / (hc[:ny - 1] * hf[1:ny])
    up = 1.0 / (hc[1:ny] * hf[1:ny])
    diag = -(lo + up)
    a = lo.clone(); a[0] = 0.0
    c = up.clone(); c[-1] = 0.0
    shape = torch.broadcast_shapes(k2.shape, (ny - 1,))
    return (a.expand(shape).clone(), (diag - k2).expand(shape).clone(),
            c.expand(shape).clone())


# ----------------------------------------------------------------------------
# solver
# ----------------------------------------------------------------------------
class ChannelResponseDNS:
    RK_G = (8.0 / 15.0, 5.0 / 12.0, 3.0 / 4.0)
    RK_Z = (0.0, -17.0 / 60.0, -5.0 / 12.0)

    def __init__(self, grid: Grid, re_tau: float, dt: float, pr: float,
                 kmodes, device="cuda", precision="single", seed=20260904,
                 dealias=True, dealias_scalar=None):
        self.g = grid
        self.re = float(re_tau)
        self.dt = float(dt)
        self.pr = float(pr)
        self.kmodes = [float(k) for k in kmodes]
        self.device = torch.device(device)
        self.rdt = torch.float32 if precision == "single" else torch.float64
        self.cdt = torch.complex64 if precision == "single" else torch.complex128
        self.precision = precision
        torch.manual_seed(seed)
        self.rng = np.random.default_rng(seed)

        m = grid.build()
        self.np_grid = m
        t = lambda a: torch.tensor(a, device=self.device, dtype=self.rdt)
        self.yf, self.yc = t(m["yf"]), t(m["yc"])
        self.hc, self.hf = t(m["hc"]), t(m["hf"])
        self.kx, self.kz = t(m["kx"]), t(m["kz"])

        nx, ny, nz = grid.nx, grid.ny, grid.nz
        self.nx, self.ny, self.nz = nx, ny, nz
        self.nxz = nx * nz
        self.KX = self.kx.view(nx, 1, 1)
        self.KZ = self.kz.view(1, nz, 1)
        self.K2 = self.KX ** 2 + self.KZ ** 2

        # 2/3 dealiasing.  For an envelope at forcing wavenumber k the retained
        # band is centred on k in physical wavenumber space, which is the correct
        # dealiasing of the ENVELOPE equation and resolves exactly the sidebands
        # the turbulence generates about the forced mode.  It is not identical to
        # truncating a direct simulation about kx = 0, so the envelope-vs-direct
        # identity is exact only when the SCALAR truncation is removed.
        #
        # dealias_scalar exists for exactly one purpose: the envelope-vs-direct
        # identity test, which needs the two formulations to retain the SAME
        # PHYSICAL band.  Three settings:
        #   None / True  production: the scalar mask is the velocity mask, i.e.
        #                a band centred on the forced wavenumber, resolving the
        #                sidebands the turbulence generates about it symmetrically
        #   False        no scalar truncation.  NOT exact either: the aliasing
        #                fold is taken modulo the grid index and is therefore not
        #                shift-equivariant, so the two formulations differ at the
        #                aliasing error (measured 4.2e-06 here, not round-off)
        #   "physical"   the 2/3 band in the PHYSICAL wavenumber kx + k.  The two
        #                formulations then retain the identical set of physical
        #                modes, products are alias free within it, and the
        #                identity must hold to round-off
        # The VELOCITY always keeps its own 2/3 rule.  Removing it was tried and
        # is not admissible: the momentum equation is aliasing-unstable on the
        # test box and goes non-finite by step 150 at every initial amplitude
        # tried (u_rms 0.3, 0.6, 1.5).  That is a property of the untruncated
        # momentum equation, not of the identity, and both scalars ride the same
        # velocity field whatever it does.
        ones = torch.ones((nx, nz, 1), device=self.device, dtype=self.rdt)
        kxmax = float(torch.abs(self.kx).max())
        kzmax = float(torch.abs(self.kz).max())
        mz = (torch.abs(self.kz) <= (2.0 / 3.0) * kzmax + 1e-12).view(1, nz, 1)
        if dealias:
            mx = (torch.abs(self.kx) <= (2.0 / 3.0) * kxmax + 1e-12).view(nx, 1, 1)
            self.mask = (mx & mz).to(self.rdt)
        else:
            self.mask = ones
        if dealias_scalar is None:
            dealias_scalar = dealias
        self.dealias = bool(dealias)
        self.dealias_scalar = dealias_scalar
        self.mask_s = {}
        for kf in [0.0] + [float(k) for k in kmodes]:
            if dealias_scalar == "physical":
                mxp = (torch.abs(self.kx + kf) <= (2.0 / 3.0) * kxmax + 1e-12).view(nx, 1, 1)
                self.mask_s[kf] = (mxp & mz).to(self.rdt)
            elif dealias_scalar:
                self.mask_s[kf] = self.mask
            else:
                self.mask_s[kf] = ones

        self.nu = 1.0 / self.re
        self.alpha = 1.0 / (self.re * self.pr)
        self.scalar_keys = [0.0] + self.kmodes
        self.nsc = len(self.scalar_keys)
        self.gamma = 0.0

        self._stencils()
        self._factors()
        self._allocate()

    # ---------------- stencils ----------------
    def _stencils(self):
        self.lc_a, self.lc_b, self.lc_c = centre_lap(self.hc, self.hf, self.K2, "dirichlet")
        self.lf_a, self.lf_b, self.lf_c = face_lap(self.hc, self.hf, self.K2)
        self.pn_a, self.pn_b, self.pn_c = centre_lap(self.hc, self.hf, self.K2, "neumann")
        self.sc = {}
        for kf in self.scalar_keys:
            kxs = self.KX + kf
            k2s = kxs ** 2 + self.KZ ** 2
            a, b, c = centre_lap(self.hc, self.hf, k2s, "dirichlet")
            wall = torch.zeros(self.ny, device=self.device, dtype=self.rdt)
            if kf != 0.0:
                wall[0] = 1.0 / (self.hf[0] * self.hc[0])
                wall[-1] = wall[-1] + 1.0 / (self.hf[self.ny] * self.hc[-1])
            # wall value 1 at both walls, present only in the (0,0) plane mode
            ws = torch.zeros((self.nx, self.nz, self.ny), device=self.device, dtype=self.cdt)
            ws[0, 0, :] = wall.to(self.cdt) * self.nxz
            self.sc[kf] = dict(kxs=kxs, a=a, b=b, c=c, wall_src=ws)

    def _factors(self):
        """Stacked Crank-Nicolson factors: row 0 u, 1 w, 2 v(padded), 3.. scalars."""
        S = 3 + self.nsc
        self.S = S
        self.visc = []
        for ks in range(3):
            ck = 0.5 * (self.RK_G[ks] + self.RK_Z[ks]) * self.dt
            A = torch.zeros((S, self.nx, self.nz, self.ny), device=self.device, dtype=self.rdt)
            B = torch.ones_like(A)
            C = torch.zeros_like(A)
            for r in (0, 1):
                A[r] = -ck * self.nu * self.lc_a
                B[r] = 1.0 - ck * self.nu * self.lc_b
                C[r] = -ck * self.nu * self.lc_c
            A[2, :, :, :self.ny - 1] = -ck * self.nu * self.lf_a
            B[2, :, :, :self.ny - 1] = 1.0 - ck * self.nu * self.lf_b
            C[2, :, :, :self.ny - 1] = -ck * self.nu * self.lf_c
            for i, kf in enumerate(self.scalar_keys):
                d = self.sc[kf]
                A[3 + i] = -ck * self.alpha * d["a"]
                B[3 + i] = 1.0 - ck * self.alpha * d["b"]
                C[3 + i] = -ck * self.alpha * d["c"]
            self.visc.append(thomas_factor(A, B, C))
        pa, pb, pc = self.pn_a.clone(), self.pn_b.clone(), self.pn_c.clone()
        pb[0, 0, 0] = 1.0
        pc[0, 0, 0] = 0.0
        self.pois = thomas_factor(pa, pb, pc)

    def _allocate(self):
        nx, ny, nz = self.nx, self.ny, self.nz
        z = lambda n: torch.zeros((nx, nz, n), device=self.device, dtype=self.cdt)
        self.u, self.w, self.v = z(ny), z(ny), z(ny - 1)
        self.Nu_o, self.Nw_o, self.Nv_o = z(ny), z(ny), z(ny - 1)
        self.phi = {kf: z(ny) for kf in self.scalar_keys}
        self.Nphi_o = {kf: z(ny) for kf in self.scalar_keys}
        self.p_last = z(ny)

    # ---------------- transforms and interpolation ----------------
    def to_phys(self, fh):
        return torch.fft.ifft2(fh, dim=(0, 1))

    def to_spec(self, f):
        return torch.fft.fft2(f, dim=(0, 1)) * self.mask

    def to_spec_s(self, f, kf):
        """Forward transform for the SCALAR nonlinear term at forcing wavenumber
        kf.  Identical to to_spec unless dealias_scalar was set separately for
        the shift-identity test."""
        return torch.fft.fft2(f, dim=(0, 1)) * self.mask_s[kf]

    def c2f(self, fc):
        w0 = self.hc[1:] / (self.hc[:-1] + self.hc[1:])
        return w0 * fc[..., :-1] + (1.0 - w0) * fc[..., 1:]

    def f2c(self, ff):
        pad = torch.nn.functional.pad(ff, (1, 1))
        return 0.5 * (pad[..., :-1] + pad[..., 1:])

    def dy_c2f(self, fc):
        return (fc[..., 1:] - fc[..., :-1]) / self.hf[1:self.ny]

    def dy_f2c(self, ff):
        pad = torch.nn.functional.pad(ff, (1, 1))
        return (pad[..., 1:] - pad[..., :-1]) / self.hc

    def tri_apply(self, a, b, c, f):
        return (a * torch.roll(f, 1, dims=-1) + b * f + c * torch.roll(f, -1, dims=-1))

    # ---------------- right-hand sides ----------------
    def nonlinear(self):
        up = self.to_phys(self.u).real
        wp = self.to_phys(self.w).real
        vf = self.to_phys(self.v).real
        vc = self.f2c(vf)
        uf = self.c2f(up)
        wf = self.c2f(wp)
        Nu = -(1j * self.KX * self.to_spec(up * up) + 1j * self.KZ * self.to_spec(up * wp)
               + self.dy_f2c(self.to_spec(uf * vf)))
        Nw = -(1j * self.KX * self.to_spec(up * wp) + 1j * self.KZ * self.to_spec(wp * wp)
               + self.dy_f2c(self.to_spec(wf * vf)))
        Nv = -(1j * self.KX * self.to_spec(uf * vf) + 1j * self.KZ * self.to_spec(wf * vf)
               + self.dy_c2f(self.to_spec(vc * vc)))
        return Nu, Nv, Nw, up, vf, wp

    def scalar_nonlinear(self, kf, up, vf, wp):
        """Conservative (divergence) form of  -u_j d_j^{(k)} phi.

        d_j^{(k)}(u_j phi) = u_j d_j^{(k)} phi because the discrete velocity is
        divergence free to round-off after the projection, so the divergence form
        is used: it costs one inverse transform instead of three.
        """
        d = self.sc[kf]
        pp = self.to_phys(self.phi[kf])
        pf = self.c2f(pp)
        N = -(1j * d["kxs"] * self.to_spec_s(up * pp, kf)
              + 1j * self.KZ * self.to_spec_s(wp * pp, kf)
              + self.dy_f2c(self.to_spec_s(vf * pf, kf)))
        if kf == 0.0:
            N = N + self.gamma * self.to_spec_s(up.to(self.cdt), kf)
        return N

    def bulk_velocity(self):
        Um = (self.u[0, 0, :] / self.nxz).real
        return float((Um * self.hc).sum() * 0.5)

    def refresh_gamma(self):
        """Uniform-wall-heat-flux source strength, gamma = dTheta_bulk/dx = 1/U_b.

        Updated outside the substep loop so the device is not synchronised three
        times per step.
        """
        self.gamma = 1.0 / max(self.bulk_velocity(), 1e-6)
        return self.gamma

    # ---------------- one RK3 step ----------------
    def step(self, prime=False):
        for ks in range(3):
            g, z = self.RK_G[ks], self.RK_Z[ks]
            ak = g + z
            ck = 0.5 * ak * self.dt
            Nu, Nv, Nw, up, vf, wp = self.nonlinear()
            Nphi = {kf: self.scalar_nonlinear(kf, up, vf, wp) for kf in self.scalar_keys}
            if prime and ks == 0:
                self.Nu_o, self.Nv_o, self.Nw_o = Nu.clone(), Nv.clone(), Nw.clone()
                self.Nphi_o = {k: v.clone() for k, v in Nphi.items()}

            rhs = torch.zeros((self.S, self.nx, self.nz, self.ny),
                              device=self.device, dtype=self.cdt)
            rhs[0] = (self.u + ck * self.nu * self.tri_apply(self.lc_a, self.lc_b, self.lc_c, self.u)
                      + self.dt * (g * Nu + z * self.Nu_o))
            rhs[0, 0, 0, :] += ak * self.dt * self.nxz          # mean pressure gradient
            rhs[1] = (self.w + ck * self.nu * self.tri_apply(self.lc_a, self.lc_b, self.lc_c, self.w)
                      + self.dt * (g * Nw + z * self.Nw_o))
            rhs[2, :, :, :self.ny - 1] = (
                self.v + ck * self.nu * self.tri_apply(self.lf_a, self.lf_b, self.lf_c, self.v)
                + self.dt * (g * Nv + z * self.Nv_o))
            for i, kf in enumerate(self.scalar_keys):
                d = self.sc[kf]
                lap = self.tri_apply(d["a"], d["b"], d["c"], self.phi[kf])
                rhs[3 + i] = (self.phi[kf] + ck * self.alpha * lap
                              + 2.0 * ck * self.alpha * d["wall_src"]
                              + self.dt * (g * Nphi[kf] + z * self.Nphi_o[kf]))

            sol = thomas_solve(self.visc[ks], rhs)
            us, ws = sol[0], sol[1]
            vs = sol[2, :, :, :self.ny - 1]

            div = (1j * self.KX * us + 1j * self.KZ * ws + self.dy_f2c(vs)) / (ak * self.dt)
            div[0, 0, 0] = 0.0
            p = thomas_solve(self.pois, div)
            self.u = us - ak * self.dt * (1j * self.KX * p)
            self.w = ws - ak * self.dt * (1j * self.KZ * p)
            self.v = vs - ak * self.dt * self.dy_c2f(p)
            self.p_last = p
            self.Nu_o, self.Nv_o, self.Nw_o = Nu, Nv, Nw
            for i, kf in enumerate(self.scalar_keys):
                self.phi[kf] = sol[3 + i]
                self.Nphi_o[kf] = Nphi[kf]

    # ---------------- diagnostics ----------------
    def divergence_norm(self):
        d = 1j * self.KX * self.u + 1j * self.KZ * self.w + self.dy_f2c(self.v)
        return float(torch.linalg.vector_norm(d) / max(float(torch.linalg.vector_norm(self.u)), 1e-30))

    def cfl(self):
        up = self.to_phys(self.u).real
        vf = self.to_phys(self.v).real
        wp = self.to_phys(self.w).real
        dx = self.g.lx / self.nx
        dz = self.g.lz / self.nz
        c = (float(up.abs().max()) / dx + float(wp.abs().max()) / dz
             + float((vf.abs().max(dim=0).values.max(dim=0).values
                      / self.hf[1:self.ny]).max()))
        return c * self.dt

    # ---------------- initial condition ----------------
    def init_turbulent(self, u_rms=2.6, v_rms=0.9, vortex=0.9, lam_z_plus=110.0):
        """Reichardt mean profile plus a perturbation that actually sustains.

        White noise does NOT work: its energy sits at the grid scale, viscosity
        removes it within a few time units and the channel relaminarises (this
        was measured -- the bulk velocity climbed 15.5 -> 20.5 towards the
        laminar value of 60).  The perturbation here has two parts, both at the
        scales that sustain the near-wall cycle:

          * a low-pass filtered random solenoidal field, cut off near a 300 wall
            unit wavelength, so the energy starts where the streaks live;
          * an explicit pair of counter-rotating streamwise vortices at a 110
            wall unit spanwise spacing, with a streamwise-modulated streak,
            which is the standard trigger for the self-sustaining cycle.

        Both are projected onto the discretely divergence-free space.
        """
        yc = self.np_grid["yc"]
        yf = self.np_grid["yf"]
        yp = (1.0 - np.abs(yc)) * self.re
        U = (1.0 / 0.41) * np.log(1.0 + 0.41 * yp) + 7.8 * (
            1.0 - np.exp(-yp / 11.0) - (yp / 11.0) * np.exp(-yp / 3.0))
        self.u.zero_(); self.v.zero_(); self.w.zero_()
        self.u[0, 0, :] = torch.tensor(U, device=self.device,
                                       dtype=self.rdt).to(self.cdt) * self.nxz

        nx, ny, nz = self.nx, self.ny, self.nz
        T = lambda a: torch.tensor(np.ascontiguousarray(a), device=self.device,
                                   dtype=self.rdt)
        # y envelope: peaks in the buffer layer where the self-sustaining cycle
        # lives, with a floor so the core is not dead.  A (1 - y^2) envelope was
        # tried first and is wrong: it vanishes exactly where the perturbation is
        # needed, leaving u_rms of 0.8 instead of 2.6 at y+ = 15.
        def env(yy):
            yp_ = (1.0 - np.abs(yy)) * self.re
            return T(np.maximum((yp_ / 25.0) * np.exp(1.0 - yp_ / 25.0), 0.25)
                     * (1.0 - yy ** 2) ** 0.25)
        ec, ef = env(yc), env(yf[1:ny])
        rn = lambda n: T(self.rng.standard_normal((nx, nz, n)))

        # Low-pass filter to about a 300 wall unit wavelength, then RENORMALISE.
        # Filtering white noise removes almost all of its variance (the retained
        # band holds about one per cent of the modes), so a filtered field
        # that is not renormalised carries a perturbation an order of magnitude
        # weaker than requested.  That was the first reason the channel
        # relaminarised.
        kc = 2.0 * np.pi / (300.0 / self.re)
        lp = torch.exp(-(self.K2 / kc ** 2))

        def band_noise(n, amp):
            f = torch.fft.ifft2(torch.fft.fft2(rn(n).to(self.cdt), dim=(0, 1)) * lp,
                                dim=(0, 1)).real
            s = f.std(dim=(0, 1), keepdim=True).clamp_min(1e-12)
            return (f / s) * amp                 # unit variance in every y plane

        # The SECOND reason was amplitude: what matters is the rms AFTER the
        # divergence-free projection, so the whole perturbation is rescaled by a
        # single global factor at the end (a global factor preserves the
        # divergence-free property; a y-dependent one would not).
        R_uv = -0.45
        xi_u, xi_v = band_noise(ny, 1.0), band_noise(ny, 1.0)
        xi_w = band_noise(ny, 1.0)
        u_pert = u_rms * ec * (R_uv * xi_v + np.sqrt(1.0 - R_uv ** 2) * xi_u)
        du = torch.fft.fft2(u_pert.to(self.cdt), dim=(0, 1))
        dw = torch.fft.fft2((0.5 * u_rms * ec * xi_w).to(self.cdt), dim=(0, 1))
        dv = torch.fft.fft2((v_rms * ef * self.c2f(xi_v)).to(self.cdt), dim=(0, 1))

        # explicit streamwise vortices + streak, at the near-wall cycle's scales
        beta = 2.0 * np.pi / (lam_z_plus / self.re)
        nb = max(1, int(round(beta / (2.0 * np.pi / self.g.lz))))
        na = max(1, int(round((2.0 * np.pi / (1000.0 / self.re))
                              / (2.0 * np.pi / self.g.lx))))
        zc = np.arange(nz) * self.g.lz / nz
        xc = np.arange(nx) * self.g.lx / nx
        bz = 2.0 * np.pi * nb / self.g.lz
        ax = 2.0 * np.pi * na / self.g.lx
        gyp_f = (1.0 - np.abs(yf[1:ny])) * self.re
        gyp_c = (1.0 - np.abs(yc)) * self.re
        gy_f = (gyp_f / 30.0) * np.exp(1.0 - gyp_f / 30.0) * np.sign(yf[1:ny])
        gy_c = (gyp_c / 30.0) * np.exp(1.0 - gyp_c / 30.0)
        vv = vortex * gy_f[None, None, :] * np.sin(bz * zc)[None, :, None] \
            * (1.0 + 0.4 * np.cos(ax * xc))[:, None, None]
        uu = 4.0 * vortex * gy_c[None, None, :] * np.cos(bz * zc)[None, :, None] \
            * (1.0 + 0.4 * np.sin(ax * xc))[:, None, None]
        dv = dv + torch.fft.fft2(T(vv).to(self.cdt), dim=(0, 1))
        du = du + torch.fft.fft2(T(uu).to(self.cdt), dim=(0, 1))

        for a in (du, dw, dv):
            a[0, 0, :] = 0.0                 # perturbations carry no plane mean
        dv[..., 0] = 0.0
        dv[..., -1] = 0.0
        d = 1j * self.KX * du + 1j * self.KZ * dw + self.dy_f2c(dv)
        d[0, 0, 0] = 0.0
        p = thomas_solve(self.pois, d)
        pu = (du - 1j * self.KX * p) * self.mask
        pw = (dw - 1j * self.KZ * p) * self.mask
        pv = (dv - self.dy_c2f(p)) * self.mask
        # rescale globally so the realised peak streamwise rms hits the target
        upp = self.to_phys(pu).real
        peak = float((upp - upp.mean(dim=(0, 1))).std(dim=(0, 1)).max())
        f = (u_rms / peak) if peak > 1e-12 else 1.0
        self.u = self.u + f * pu
        self.w = f * pw
        self.v = f * pv
        self.init_scale = f

    # ---------------- plane means ----------------
    def plane_mean(self, fh):
        return fh[0, 0, :] / self.nxz
