"""Shared machinery of the analyses: accumulated DNS moments, heat-flux budgets, band averages, uncertainty.

A run directory holds `raw_moments.npz`, the time-averaged products accumulated during one simulation, and
`result.json`, its parameters (data/README.md describes both). `Run` loads one directory and `Run.cases()` returns,
for every thermal case of the run, the terms of the budget of the turbulent heat flux, formed by `heat_flux_budget`.
The Reynolds number is read from each run, so nothing here assumes Re_tau = 180.

Thermal cases (the names are the keys of the moment files): `ref1` ... `ref8` and `wall_ref` are the uniform members
of the nine pairs, `dev1` ... `dev8` and `wall_dev` their modulated members (prescribed-profile pairs m = 1 to 8 and
the heated wall); `F1_A` is uniform wall heat flux and `F1_B` uniform volumetric heating (conventional heating).

Conventions
  * every statistic that is linear in the scalar is the complex amplitude of exp(ikx); members with k = 0 are real;
  * the removal term D_i of flux component i is the pressure force -<theta d_i p>, summed over the volume,
    wall-reflection and harmonic pressures, minus the dissipation eps_i ("force form"); the "scrambling form" uses
    <p d_i theta> and leaves the pressure diffusion with the transport;
  * rapid and slow pressures are the two parts of the Poisson solution; rapid + slow = volume + wall reflection;
  * drive_i = (storage + advection)_i - D_i, that is production + transport + source covariance + budget residual,
    so that (ikU + r_c) q_i = drive_i holds exactly with the complex rate r_c = -D_i/q_i;
  * bands are in wall units of the run, lower wall unless stated, with cell-volume weights.

Uncertainty: `bootstrap` resamples the equal-duration blocks of one run with weights shared by every scalar;
`summarize` gives the median and range over realizations.
"""
from pathlib import Path
import json
import os
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import public_databases  # noqa: E402

DATA = Path(os.environ.get('HEATFLUX_DNS_MOMENTS', ROOT / 'data' / 'dns_moments'))   # one directory per run
DERIVED = Path(os.environ.get('HEATFLUX_DERIVED_MOMENTS', ROOT / 'data' / 'derived_moments'))   # block subsets of runs
OUT = Path(os.environ.get('HEATFLUX_RESULTS', ROOT / 'results'))           # derived records
OUTPUT = Path(os.environ.get('HEATFLUX_OUTPUT', ROOT / 'output'))            # figures and table fragments
RECORDED = DATA / 'recorded_predictions'                                      # predictions recorded before analysis
PR = 0.71
REALIZATIONS = (1, 2, 3, 4, 5, 6)
SEEDS = (707101, 707102, 707103, 707104, 707105, 707106)     # random seeds of realizations 1-6 (data/README.md)


class RunDirectories:
    """`RUNS / name` is the directory of the run `name`: data/dns_moments/<name> for a run of the data release,
    data/derived_moments/<name> for a range of blocks of a run written by block_subset.py."""

    def __truediv__(self, name):
        for base in (DATA, DERIVED):
            if (base / name).is_dir():
                return base / name
        return DATA / name


RUNS = RunDirectories()
PROFILES = tuple(range(1, 9))
UNIFORM = tuple(f'ref{m}' for m in PROFILES) + ('wall_ref',)
MODULATED = tuple(f'dev{m}' for m in PROFILES) + ('wall_dev',)
PARTNER = dict(zip(MODULATED, UNIFORM))
PARTS = ('rapid', 'slow', 'harmonic', 'dissipation')
LINEAR = ('q', 'T', 'G', 'gradient_production', 'mean_velocity_production_other', 'epsilon', 'D_t', 'D_m', 'F',
          'storage_advection', 'budget_residual', 'p_s')
DEG = 180.0 / np.pi


def plain(x):
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, np.ndarray):
        if np.iscomplexobj(x):
            return dict(real=plain(x.real), imag=plain(x.imag))
        return plain(x.tolist())
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, complex):
        return dict(real=x.real, imag=x.imag)
    return x


def dump(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(plain(value), indent=1) + '\n')


def gradient(a, y):
    return np.gradient(a, y, axis=-1, edge_order=2)


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


def inner(w, a, b):
    """Real inner product over the band."""
    return float(np.real(np.sum(w * np.conj(a) * b)))


def cinner(w, a, b):
    """Complex inner product sum w conj(a) b."""
    return complex(np.sum(w * np.conj(a) * b))


def norm(w, a):
    return float(np.sqrt(np.sum(w * np.abs(a) ** 2)))


def rel(w, pred, target):
    return norm(w, pred - target) / norm(w, target)


def phase(w, a, b):
    """Amplitude-weighted phase of a relative to b over the band, degrees."""
    return float(np.angle(np.sum(w * np.conj(b) * a)) * DEG)


def mean_phase(W, a, b):
    """Mean over the band of the local phase difference arg a - arg b with a fixed weight W; additive along a chain."""
    return float(np.sum(W * wrap(np.angle(a) - np.angle(b))) / np.sum(W) * DEG)


def heat_flux_budget(m, k, dy, nu, alpha):
    """Terms of the heat-flux budget of one thermal case, from its accumulated moments.

    m: moments of the case (`Run.moments`); k: heating wavenumber; dy: wall-normal derivative of a profile;
    nu, alpha: molecular diffusivities. Moments that are linear in the scalar are amplitudes of exp(ikx) and are
    differentiated along the flow with ik; means of the velocity alone do not vary along the flow.

    Returns the flux `q` (three components), the Reynolds stresses `R`, the mean scalar `T` and its gradient `G`,
    production by the scalar gradient (`gradient_production`) and by the mean shear (`p_s`, streamwise component
    only; other mean-velocity gradients in `mean_velocity_production_other`), the dissipation `epsilon`, turbulent
    and molecular transport `D_t`, `D_m`, the covariance of velocity and heating `F`, storage plus advection, and
    for each pressure part (`v` volume, `w` wall reflection, `h` harmonic; `r` rapid, `s` slow) the pressure term in
    its scrambling form `Pi` with the pressure diffusion `Dp`, and in its force form `force`. `budget_residual` is
    storage plus advection minus the sum of all terms.
    """
    U, T = m['u'], m['theta']
    R = m['uu']-U[:, None]*U[None, :]
    q = m['u_theta']-U*T
    G = np.stack([1j*k*T, dy(T), np.zeros_like(T)])
    PG = -np.einsum('ijy,jy->iy', R, G)
    production = -q[1]*dy(U)
    ps = production[0]
    other = production.copy()
    other[0] -= ps
    eps = (nu+alpha)*np.sum(m['grad_u_grad_theta']-m['grad_u']*m['grad_theta'][None], axis=1)
    C = (m['ut_theta']+m['u_thetat']-m['ut']*T-U*m['thetat']
         +U[0]*(1j*k*q)+U[1]*dy(q))
    triple = (m['uu_theta']-U[:, None]*m['u_theta'][None]
              -U[None]*m['u_theta'][:, None]-m['uu']*T
              +2*U[:, None]*U[None]*T)
    Dt = -1j*k*triple[:, 0]-dy(triple[:, 1])
    mt = nu*(m['theta_grad_u']-T*m['grad_u'])+alpha*(m['u_grad_theta']-U[:, None]*m['grad_theta'][None])
    Dm = 1j*k*mt[:, 0]+dy(mt[:, 1])
    F = m['u_source']-U*m['source']
    parts = {}
    for name in ('v', 'w', 'h', 'r', 's'):
        pi = m[name+'_p_grad_theta']-m[name+'_p']*m['grad_theta']
        pt = m[name+'_p_theta']-m[name+'_p']*T
        dp = -np.stack([1j*k*pt, dy(pt), np.zeros_like(pt)])
        force = -(m[name+'_theta_grad_p']-T*m[name+'_grad_p'])
        parts[name] = dict(Pi=pi, Dp=dp, force=force, product_residual=pi+dp-force)
    balance = PG+production-eps+Dt+Dm+F
    for name in ('v','w','h'):
        balance += parts[name]['Pi']+parts[name]['Dp']
    variance = np.stack([m['scalar_second_real']-T.real**2,
                         m['scalar_second_imag']-T.imag**2])
    dissipation = alpha*np.stack([
        m['scalar_gradient_real_square']-np.sum(m['grad_theta'].real**2, axis=0),
        m['scalar_gradient_imag_square']-np.sum(m['grad_theta'].imag**2, axis=0)])
    return dict(q=q, R=R, T=T, G=G, p_s=ps, gradient_production=PG,
                mean_velocity_production_other=other, epsilon=eps, D_t=Dt, D_m=Dm,
                F=F, F_RK=m['rk_u_source']-U*m['rk_source'], storage_advection=C, pressure=parts, budget_residual=C-balance,
                scalar_variance=variance, scalar_dissipation=dissipation)


class Run:
    """Accumulated moments of one completed run at any Reynolds number."""

    def __init__(self, directory):
        self.directory = Path(directory)
        if not (self.directory / 'result.json').is_file():
            raise FileNotFoundError(f'{self.directory}: no result.json. The accumulated moments of the simulations '
                                    'are not part of the repository; data/README.md says where they go.')
        self.metadata = json.loads((self.directory / 'result.json').read_text())
        if not self.metadata.get('run_complete'):
            raise ValueError(f'{directory}: run not complete')
        self.re = float(self.metadata.get('Re_tau', 180.0))
        self.nu, self.alpha = 1.0 / self.re, 1.0 / (self.re * PR)
        self.data = dict(np.load(self.directory / 'raw_moments.npz', allow_pickle=False))
        self.y, self.hc = self.data['y'], self.data['hc']
        self.lower = self.y < 0
        self.yp = np.where(self.lower, (self.y + 1) * self.re, (1 - self.y) * self.re)   # wall units from the nearer wall
        self.keys = sorted({k.split('__')[1] for k in self.data if k.startswith('mean__')})
        self.nblock = len(self.data['block_counts'])
        self.k = {s['name']: float(s['kf']) for s in self.metadata['specs']}
        self.specs = {s['name']: s for s in self.metadata['specs']}
        if np.any(self.data['block_counts'] != self.data['block_counts'][0]):
            raise ValueError('equal-duration blocks required')

    # ---- primitive moments -------------------------------------------------------------------------------------
    def moments(self, key, weights=None):
        if weights is None:
            pre = 'mean__' + key + '__'
            return {n[len(pre):]: v for n, v in self.data.items() if n.startswith(pre)}
        weights = np.asarray(weights, float)
        pre = 'block__' + key + '__'
        return {n[len(pre):]: np.tensordot(weights, v, axes=(0, 0)) for n, v in self.data.items() if n.startswith(pre)}

    def members(self, key):
        """(name, picker) for the one or two thermal members carried by a stored complex scalar."""
        if key.startswith('ref') and '_' in key:
            a, b = key[3:].split('_')
            return [(f'ref{a}', np.real), (f'ref{b}', np.imag)]
        if key == 'F1':
            return [('F1_A', np.real), ('F1_B', np.imag)]
        return [(key, np.asarray)]

    # ---- budgets ----------------------------------------------------------------------------------------------
    def cases(self, weights=None, keys=None, extras=False):
        out = {}
        y = self.y
        for key in self.keys:
            mem = self.members(key)
            if keys is not None and not any(n in keys for n, _ in mem):
                continue
            m = self.moments(key, weights)
            k = self.k[key]
            b = heat_flux_budget(m, k, lambda a: gradient(a, y), self.nu, self.alpha)
            for j, (name, pick) in enumerate(mem):
                if keys is not None and name not in keys:
                    continue
                f = dict(k=k, name=name, packed=len(mem) > 1)
                for term in LINEAR:
                    f[term] = pick(b[term])
                f['R'] = b['R']
                f['U'] = m['u'][0]
                f['pressure'] = {n: {t: pick(v) for t, v in d.items()} for n, d in b['pressure'].items()}
                if 'grad_u_square' in m:                       # only if the run accumulated these moments
                    f['eps_k'] = self.nu * np.sum(m['grad_u_square'] - m['grad_u'] ** 2, axis=(0, 1))
                if extras:
                    U, T = m['u'], m['theta']
                    vr = m['scalar_second_real'] - T.real ** 2
                    vi = m['scalar_second_imag'] - T.imag ** 2
                    gt = m['grad_theta']
                    gr = m['scalar_gradient_real_square'] - np.sum(gt.real ** 2, axis=0)
                    gi = m['scalar_gradient_imag_square'] - np.sum(gt.imag ** 2, axis=0)
                    if len(mem) > 1:                           # packed real pair: member j is the real or imaginary part
                        th2, g2 = (vr, gr) if j == 0 else (vi, gi)
                    elif k == 0:
                        th2, g2 = vr, gr
                    else:                                      # envelope: streamwise-constant part of <theta'^2>
                        th2, g2 = (vr + vi) / 2, (gr + gi) / 2
                    f['k_theta'] = th2 / 2
                    f['eps_theta'] = self.alpha * g2
                    with np.errstate(divide='ignore', invalid='ignore'):
                        f['thermal_rate'] = np.where(f['k_theta'] > 0, f['eps_theta'] / f['k_theta'], np.nan)
                out[name] = f
        return out

    # ---- bands ------------------------------------------------------------------------------------------------
    def band(self, lo=5.0, hi=60.0, upper=False):
        half = ~self.lower if upper else self.lower
        mask = half & (self.yp >= lo) & (self.yp <= hi)
        w = self.hc * mask
        return w / w.sum()

    def at(self, yplus, a, upper=False):
        """Interpolate a profile to a distance from the wall given in wall units."""
        half = ~self.lower if upper else self.lower
        yp, v = self.yp[half], np.asarray(a)[..., half]
        order = np.argsort(yp)
        if np.iscomplexobj(v):
            return np.interp(yplus, yp[order], v.real[..., order]) + 1j * np.interp(yplus, yp[order], v.imag[..., order])
        return np.interp(yplus, yp[order], v[..., order])


# ---------------------------------------------------------------------------------------------------------------
# derived budget quantities
# ---------------------------------------------------------------------------------------------------------------
def removal_parts(f, i, form='force'):
    """The removal term of flux component i split into rapid, slow and harmonic pressure and dissipation."""
    P = f['pressure']
    return dict(rapid=P['r'][form][i], slow=P['s'][form][i], harmonic=P['h'][form][i], dissipation=-f['epsilon'][i])


def removal(f, i, form='force'):
    """Removal term D_i of flux component i: pressure terms (volume, wall reflection, harmonic) minus dissipation."""
    P = f['pressure']
    return sum(P[n][form][i] for n in ('v', 'w', 'h')) - f['epsilon'][i]


def production(f, i):
    """Total production of flux component i by the mean temperature and velocity gradients."""
    p = f['gradient_production'][i] + f['mean_velocity_production_other'][i]
    return p + f['p_s'] if i == 0 else p


def transport(f, i):
    return f['D_t'][i] + f['D_m'][i]


def drive(f, i, form='force'):
    """(storage + advection) - removal term: production + transport + source covariance + budget residual."""
    return f['storage_advection'][i] - removal(f, i, form)


def local_rate(f, i, form='force'):
    """Complex local rate r_c(y) = -D_i/q_i (NaN where the flux vanishes)."""
    q = f['q'][i]
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(np.abs(q) > 0, -removal(f, i, form) / q, np.nan)


def band_rate(w, f, i, form='force'):
    """Complex band rate -<q, D>/<q, q>; its real part is the rate at which ||q||^2 is removed."""
    q = f['q'][i]
    return -cinner(w, q, removal(f, i, form)) / inner(w, q, q)


# ---------------------------------------------------------------------------------------------------------------
# runs and uncertainty
# ---------------------------------------------------------------------------------------------------------------
def realization(number):
    """One of the independent velocity realizations R1 ... R6 (single precision), given by its number 1-6 or by its
    random seed 707101-707106."""
    if number in SEEDS:
        number = SEEDS.index(number) + 1
    return Run(DATA / f'realization_{number}')


def realizations(include_double=False):
    for number in REALIZATIONS:
        yield f'R{number}', realization(number)
    if include_double:
        yield 'R7', Run(DATA / 'realization_7_double')


def block_weights(run, rng):
    idx = rng.integers(0, run.nblock, run.nblock)
    return np.bincount(idx, minlength=run.nblock) / run.nblock


def bootstrap(run, statistic, repetitions=200, seed=20261123, keys=None, extras=False):
    """95% half-widths of every scalar returned by statistic(cases) under resampling of the run's blocks."""
    rng = np.random.default_rng(seed)
    rows = [statistic(run.cases(block_weights(run, rng), keys=keys, extras=extras)) for _ in range(repetitions)]
    out = {}
    for key in rows[0]:
        v = np.array([r[key] for r in rows], float)
        lo, hi = np.nanpercentile(v, [2.5, 97.5])
        out[key] = 0.5 * (hi - lo)
    return out


def summarize(values):
    """Median and range of a list of scalars (one per realization)."""
    v = np.array([x for x in values if x is not None and np.isfinite(x)], float)
    if v.size == 0:
        return None
    return dict(median=float(np.median(v)), min=float(v.min()), max=float(v.max()), n=int(v.size))


def collect(rows):
    """rows: list of {key: scalar} (one dict per realization) -> {key: summarize([...])}."""
    return {key: summarize([r[key] for r in rows]) for key in rows[0]}


def fmt(s, digits=2, scale=1.0):
    """'median [min, max]' for a summarize() result."""
    if s is None:
        return 'n/a'
    return f"{scale * s['median']:.{digits}f} [{scale * s['min']:.{digits}f}, {scale * s['max']:.{digits}f}]"


# ---------------------------------------------------------------------------------------------------------------
# reference dissipation rate of turbulent kinetic energy (for runs that did not accumulate it)
# ---------------------------------------------------------------------------------------------------------------
def lee_moser(tag):
    """Lee & Moser (2015) channel statistics in wall units: y, k, eps, uu, vv (tag: '0180', '0550', '1000', ...).
    Read from the cache written by `python3 -I src/public_databases.py`."""
    return public_databases.lee_moser_cached(tag)


def epsilon_of(run, f):
    """TKE dissipation rate in the run's units (u_tau^3/h) on the run's grid.

    Uses the run's own accumulated moment when present; otherwise, for Re_tau = 180 only, the profile of
    Lee & Moser (2015) interpolated in wall units (the runs analysed here did not accumulate it).
    Returns (epsilon, source).
    """
    if 'eps_k' in f:
        return f['eps_k'], 'own'
    if abs(run.re - 180.0) > 1e-9:
        raise ValueError('no dissipation rate available for this run')
    lm = lee_moser('0180')
    return np.interp(run.yp, lm['y'], lm['eps']) * run.re, 'Lee & Moser (2015), Re_tau = 180'
