"""Turbulent channel DNS carrying several thermal configurations in one velocity field.

The passive-scalar equation is linear, and the velocity field does not depend on the scalars. Several scalars
carried at once by one velocity realization therefore see exactly the same turbulence and differ only in their
thermal boundary conditions and heating: any difference between two of them is caused by that difference alone.
This is how the pairs of the study are built. The two members of a pair share the velocity field and differ only
in a streamwise-periodic variation of their heating: in a prescribed-profile pair the same wall-normal mean
temperature profile is imposed on both members, in the heated-wall pair the same amplitude of the wall temperature.

Each thermal configuration (`ScalarSpec`) has
  * its own wall condition: fixed wall values (possibly different at the two walls) or zero wall flux;
  * its own heating: a wall-normal profile, and/or a term proportional to the instantaneous streamwise velocity,
    which is how a uniform mean temperature gradient along the flow enters a periodic box;
  * its own streamwise wavenumber, so that scalars heated periodically along the flow ride the same velocity
    field as uniformly heated ones (channel_response.py describes the envelope formulation).

TWO REAL SCALARS PER COMPLEX FIELD, EXACTLY
-------------------------------------------
The scalar equation is linear with REAL coefficients in physical space, so two
real scalars packed as  phi = theta^(1) + i theta^(2)  evolve without any
interaction: multiplication by the real velocity, spectral differentiation
followed by an inverse transform, the real tridiagonal Crank-Nicolson solve and
the real dealiasing mask are all C-linear with real coefficients and therefore
commute with taking the real and imaginary parts of the PHYSICAL field.  Every
correlation of a real quantity with phi likewise splits: <u' phi> has
<u' theta^(1)> as its real part and <u' theta^(2)> as its imaginary part.
Packing therefore costs nothing in accuracy and halves the cost of the members
heated uniformly along the flow (k = 0).  A member with k != 0 is a complex
envelope and occupies one complex field.

The velocity algorithm is that of ChannelResponseDNS, unchanged.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np
import torch

from channel_response import ChannelResponseDNS, Grid, centre_lap, face_lap  # noqa: F401


# ---------------------------------------------------------------------------
# a thermal configuration
# ---------------------------------------------------------------------------
@dataclass
class ScalarSpec:
    """One complex scalar field, carrying one or two real thermal members.

    name        identifier used as the dictionary key and as the npz prefix
    members     ("A", "B") -> real part is member A, imaginary part is member B;
                a one-element tuple means the field is genuinely complex
    kf          streamwise wavenumber of the heating (0 for uniform heating along the flow)
    wall        "dirichlet" or "neumann"
    wall_lo     wall value at y = -1 (complex; real part for member 1)
    wall_hi     wall value at y = +1
    src_u       complex coefficient c in a source  c * u(x,t)
    src_u_gamma if True the coefficient is c / U_b(t), refreshed with gamma
    src_u_minus_mean  if True the source is c * (u - U_b), which has zero volume
                mean and therefore leaves the plane mean of an adiabatic member
                stationary
    src_y       (ny,) complex volumetric source profile, added to the plane mean
    """
    name: str
    members: tuple
    kf: float = 0.0
    wall: str = "dirichlet"
    wall_lo: complex = 0.0
    wall_hi: complex = 0.0
    src_u: complex = 0.0
    src_u_gamma: bool = False
    src_u_minus_mean: bool = False
    src_y: Optional[np.ndarray] = None
    note: str = ""

    def describe(self):
        d = dict(name=self.name, members=list(self.members), kf=self.kf,
                 wall=self.wall,
                 wall_lo=[float(np.real(self.wall_lo)), float(np.imag(self.wall_lo))],
                 wall_hi=[float(np.real(self.wall_hi)), float(np.imag(self.wall_hi))],
                 src_u=[float(np.real(self.src_u)), float(np.imag(self.src_u))],
                 src_u_gamma=bool(self.src_u_gamma),
                 src_u_minus_mean=bool(self.src_u_minus_mean),
                 src_y=None if self.src_y is None else "profile",
                 note=self.note)
        return d


class MultiScalarChannelDNS(ChannelResponseDNS):
    """ChannelResponseDNS with an arbitrary list of thermal configurations.

    The base class builds its scalar bookkeeping inside `_stencils`, which is
    called from `__init__` before `_factors` and `_allocate`.  Overriding
    `_stencils` is therefore the single hook that redirects every downstream
    structure (the stacked Crank-Nicolson factors, the field allocation and the
    time step) onto this list, and nothing in the velocity path is touched.
    """

    def __init__(self, grid: Grid, re_tau: float, dt: float, pr: float,
                 specs, **kw):
        self._specs = list(specs)
        names = [s.name for s in self._specs]
        if len(set(names)) != len(names):
            raise ValueError(f"duplicate scalar spec names: {names}")
        super().__init__(grid, re_tau, dt, pr, kmodes=[], **kw)
        self.ub = 1.0            # replaced by refresh_gamma before the first step

    # ---------------- scalar bookkeeping ----------------
    def _stencils(self):
        # velocity stencils, exactly as the base class builds them
        self.lc_a, self.lc_b, self.lc_c = centre_lap(self.hc, self.hf, self.K2,
                                                     "dirichlet")
        self.lf_a, self.lf_b, self.lf_c = face_lap(self.hc, self.hf, self.K2)
        self.pn_a, self.pn_b, self.pn_c = centre_lap(self.hc, self.hf, self.K2,
                                                     "neumann")

        # the base class set scalar_keys/nsc/mask_s from `kmodes`; replace them
        self.scalar_keys = [s.name for s in self._specs]
        self.nsc = len(self.scalar_keys)
        self.spec = {s.name: s for s in self._specs}
        self.mask_s = {s.name: self.mask for s in self._specs}

        self.sc = {}
        for sp in self._specs:
            kxs = self.KX + sp.kf
            k2s = kxs ** 2 + self.KZ ** 2
            if sp.wall not in ("dirichlet", "neumann"):
                raise ValueError(f"unknown wall condition {sp.wall!r}")
            a, b, c = centre_lap(self.hc, self.hf, k2s, sp.wall)
            ws = torch.zeros((self.nx, self.nz, self.ny), device=self.device,
                             dtype=self.cdt)
            if sp.wall == "dirichlet":
                # the prescribed wall value enters the discrete Laplacian of the
                # first and last cell as a source, w / (hf hc); it lives in the
                # plane-mean mode only, with the unnormalised-FFT factor nx*nz
                lo = complex(sp.wall_lo) / float(self.hf[0] * self.hc[0])
                hi = complex(sp.wall_hi) / float(self.hf[self.ny] * self.hc[-1])
                ws[0, 0, 0] += torch.tensor(lo, device=self.device,
                                            dtype=self.cdt) * self.nxz
                ws[0, 0, -1] += torch.tensor(hi, device=self.device,
                                             dtype=self.cdt) * self.nxz
            elif complex(sp.wall_lo) != 0 or complex(sp.wall_hi) != 0:
                raise ValueError("a neumann member cannot carry a wall value")
            sy = None
            if sp.src_y is not None:
                arr = np.asarray(sp.src_y)
                if arr.shape != (self.ny,):
                    raise ValueError(f"src_y must have shape ({self.ny},)")
                sy = torch.tensor(arr, device=self.device,
                                  dtype=self.cdt) * self.nxz
            self.sc[sp.name] = dict(kxs=kxs, a=a, b=b, c=c, wall_src=ws,
                                    src_y=sy, spec=sp)

    # ---------------- scalar right-hand side ----------------
    def scalar_nonlinear(self, key, up, vf, wp):
        """-u_j d_j^{(k)} phi in divergence form, plus this member's sources."""
        d = self.sc[key]
        sp = d["spec"]
        pp = self.to_phys(self.phi[key])
        pf = self.c2f(pp)
        N = -(1j * d["kxs"] * self.to_spec_s(up * pp, key)
              + 1j * self.KZ * self.to_spec_s(wp * pp, key)
              + self.dy_f2c(self.to_spec_s(vf * pf, key)))
        if sp.src_u != 0.0:
            c = complex(sp.src_u)
            if sp.src_u_gamma:
                c = c * self.gamma
            cc = torch.tensor(c, device=self.device, dtype=self.cdt)
            N = N + cc * self.to_spec_s(up.to(self.cdt), key)
            if sp.src_u_minus_mean:
                # subtract the bulk velocity, a constant, so the volume mean of
                # the source vanishes and an adiabatic member's plane mean is
                # stationary.  A constant has no gradient, so the FLUCTUATION
                # equation, and therefore every flux budget term, is unchanged.
                # `self.ub` is refreshed by refresh_gamma, outside the substep
                # loop, so this costs no device synchronisation.
                N[0, 0, :] = N[0, 0, :] - cc * self.ub * self.nxz
        if d["src_y"] is not None:
            N[0, 0, :] = N[0, 0, :] + d["src_y"]
        return N

    def refresh_gamma(self):
        """As the base class, and additionally caches U_b for the source terms."""
        self.ub = max(self.bulk_velocity(), 1e-6)
        self.gamma = 1.0 / self.ub
        return self.gamma

    # ---------------- helpers used by the run script ----------------
    def psi_dy(self, psi, key):
        """d/dy of the fluctuation at cell centres, with THIS member's wall rule.

        Dirichlet: the fluctuation vanishes at the wall, because the wall value
        is deterministic and therefore entirely in the plane mean.
        Neumann  : the FULL field has zero wall-normal derivative at the wall for
        every (kx, kz), so the fluctuation does too.
        """
        ny = psi.shape[-1]
        g = torch.zeros(psi.shape[:-1] + (ny + 1,), dtype=psi.dtype,
                        device=psi.device)
        g[..., 1:ny] = (psi[..., 1:] - psi[..., :-1]) / self.hf[1:ny]
        if self.sc[key]["spec"].wall == "dirichlet":
            g[..., 0] = psi[..., 0] / self.hf[0]
            g[..., ny] = -psi[..., -1] / self.hf[ny]
        return 0.5 * (g[..., :-1] + g[..., 1:])

    def describe_specs(self):
        return [s.describe() for s in self._specs]


# ---------------------------------------------------------------------------
# conventional heating
# ---------------------------------------------------------------------------
def conventional_heating(ny):
    """Conventional heating: two real scalars packed in the complex field `F1`, both walls at zero.

    Real part `A`: uniform wall heat flux.  The mean temperature then rises
    linearly along the flow, which enters the periodic box as the source
    u / U_b.  Imaginary part `B`: uniform volumetric heating.
    """
    return ScalarSpec(name="F1", members=("A", "B"), wall="dirichlet",
                      wall_lo=0.0, wall_hi=0.0, src_u=1.0, src_u_gamma=True,
                      src_y=(1j * np.ones(ny)).astype(np.complex128),
                      note="real part A: uniform wall heat flux (gamma u, walls 0). "
                           "imag part B: uniform volumetric heating, walls 0.")
