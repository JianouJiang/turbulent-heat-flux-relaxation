"""Readers of public DNS databases of uniformly heated turbulent channel flow (Pr = 0.71), in wall units.

The databases are third-party data and are not part of this repository: `data/fetch_public_data.py` downloads the
files and verifies their checksums. Nothing here computes more than sign orientation, interpolation and the
definitions of k and of the removal rates.

  kawamura(re)   Tokyo University of Science database, uniform wall heat flux; Re_tau = 180, 395, 640 (with budgets
                 of both heat fluxes) and 1020 (profiles and k budget only).
  hoyas(re)      UPV database (Alcantara-Avila, Hoyas & Perez-Quiles 2018, 2021), mixed boundary condition (uniform
                 mean wall heat flux); Re_tau = 500, 1000, 2000, 5000, with budgets of both heat fluxes; the
                 dissipation rate of k is taken from Lee & Moser (2015) at the nearest Reynolds number.
  rome(re)       Sapienza database (Pirozzoli, Bernardini & Orlandi 2016), uniform volumetric heating; Re_tau = 550,
                 1000, 2000, 4000; profiles only; dissipation rate from Lee & Moser (2015).

Every reader returns a dict over the half channel with, in wall units: y (distance from the wall), U, uu, vv, ww, uv
(negative), k, eps (> 0), T (mean temperature difference from the wall, increasing), qx = <u theta> (> 0),
qy = <v theta> (< 0); where budgets exist also Dx, Dy (pressure terms plus dissipation, opposing the flux), Px, Py
(production) and Tx (turbulent diffusion of <u theta>). heating is 'flux' (uniform wall heat flux) or 'source'.

The analyses do not open the downloaded files. `python3 -I src/public_databases.py` parses them once, in an isolated
interpreter, and writes plain arrays to `databases_cache.npz` beside the downloaded files; the analyses read that
cache. The cache holds third-party data and is not tracked.
"""
from pathlib import Path
import os
import re as _re
import sys
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import kawamura_format  # noqa: E402

REFERENCE = Path(os.environ.get('HEATFLUX_REFERENCE_DATA', ROOT / 'reference_data'))   # see data/README.md
KAWAMURA = REFERENCE / 'kawamura_poiseuille'
KAWAMURA_FILES = {180: ('Poi180_4th_D_uhf071.dat', 'Poi180_4th_D.dat'), 395: ('Poi395_4th_D_uhf071.dat', 'Poi395_4th_D.dat'),
                  640: ('Poi640_4th_B_uhf071.dat', 'Poi640_4th_B.dat'), 1020: ('Poi1020_4th_A_uhf071.dat', 'Poi1020_4th_A_ver2.dat')}
HOYAS_ZIP = REFERENCE / 'hoyas_thermal_channel' / 'Database.zip'
HOYAS_FILES = {500: ('Re500/profiles/heatMBC_21pi_500P07.txt', 'Re500/balances/heatMBC_21pi_500P07', '0550', 497.0),
               1000: ('Re1000/profiles/heatMBC_21pi_1000P0700.txt', 'Re1000/balances/heatMBC_21pi_1000P07', '1000', 1016.0),
               2000: ('Re2000/profiles/heatMBC_21pi_2000P0700.txt', 'Re2000/balances/heatMBC_21pi_2000P0710', '2000', 1981.0),
               5000: ('Re5000/profiles/heatMBC_21pi_5000R00P07B00.txt', 'Re5000/balances/heatMBC_21pi_5000P07', '5200', 5043.0)}
ROME = REFERENCE / 'rome_scalars'
ROME_FILES = {550: ('RE550', '0550', 548.0), 1000: ('RE1000', '1000', 995.0), 2000: ('RE2000', '2000', 2017.0), 4000: ('RE4000', '5200', 4088.0)}
LEE_MOSER = REFERENCE / 'lee_moser_2015'
KASAGI = REFERENCE / 'kasagi_thtlab'                 # Kasagi, Tomita & Kuroda (1992), THTLAB database
MOSER_KIM_MANSOUR = REFERENCE / 'moser_kim_mansour_1999'
LEE_MOSER_RE = {'0180': 182.088, '0550': 543.496, '1000': 1000.512, '2000': 1994.756, '5200': 5185.897}


def _numeric_table(text):
    rows = []
    for line in text.splitlines():
        t = line.split()
        if not t or t[0][0] in '%*#':
            continue
        try:
            rows.append([float(x) for x in t])
        except ValueError:
            continue
    width = max(len(r) for r in rows)
    return np.array([r for r in rows if len(r) == width])


def lee_moser(tag):
    b = _numeric_table((LEE_MOSER / f'LM_Channel_{tag}_RSTE_k_prof.dat').read_text())
    return dict(y=b[:, 1], eta=b[:, 0], eps=np.abs(b[:, 7]), re=LEE_MOSER_RE[tag])


def epsilon_from_lee_moser(tag, y, re):
    """Dissipation of k at wall distance y (wall units) of a case at Re_tau = re: inner scaling near the wall, outer
    scaling (eps h/u_tau^3 as a function of y/h) beyond y/h = 0.2, blended linearly between y/h = 0.1 and 0.2."""
    lm = lee_moser(tag)
    inner = np.interp(y, lm['y'], lm['eps'])
    outer = np.interp(y / re, lm['eta'], lm['eps']) * lm['re'] / re
    s = np.clip((y / re - 0.1) / 0.1, 0.0, 1.0)
    return (1 - s) * inner + s * outer


BUDGET_KEYS = ('uu_diss', 'uu_pres', 'uv_prod', 'uv_pres', 'uv_diss')


def velocity_budgets_from_lee_moser(tag, y, re):
    """Budget terms of <uu> and -<uv> at wall distance y (wall units) of a case at Re_tau = re, with the same
    inner/outer blend as epsilon_from_lee_moser."""
    b = lee_moser_budgets(tag)
    s = np.clip((y / re - 0.1) / 0.1, 0.0, 1.0)
    return {key: (1 - s) * np.interp(y, b['y'], b[key]) + s * np.interp(y / re, b['eta'], b[key]) * b['re'] / re for key in BUDGET_KEYS}


def _table(t, prefix):
    for name, (cols, arr) in t.items():
        if name.startswith(prefix):
            return cols, arr
    raise KeyError(prefix)


def kawamura(re):
    d = kawamura_files(*KAWAMURA_FILES[re], re, 0.71)
    if 'uu_diss' not in d:
        d.update(velocity_budgets_from_lee_moser('1000', d['y'], d['re']))
        d['budget_source'] = 'Lee & Moser (2015) 1000'
    else:
        d['budget_source'] = 'own velocity budgets'
    return d


def kawamura_files(thermal, velocity, re, pr):
    th, ve = (kawamura_format.parse(KAWAMURA / f) for f in (thermal, velocity))
    c, a = _table(th, 'stats:j,y+,t_mean+'); y = a[:, c.index('y+')]
    g = lambda cols, arr, name: np.interp(y, arr[:, cols.index('y+')], arr[:, cols.index(name)])
    c2, arr2 = _table(th, 'stats:j,y+,-vt+'); cv, av = _table(ve, 'stats:j,y+,u_mean'); cw, aw = _table(ve, 'stats:j,y+,vv+')
    ck, ak = _table(ve, 'budget:k')
    d = dict(re=float(re), pr=float(pr), y=y, T=a[:, c.index('t_mean+')], qx=a[:, c.index('ut+')], qy=-g(c2, arr2, '-vt+'),
             U=g(cv, av, 'u_mean'), uu=g(cv, av, 'uu+'), ww=g(cv, av, 'ww+'), vv=g(cw, aw, 'vv+'), uv=-g(cw, aw, '-uv+'),
             eps=np.abs(g(ck, ak, 'Diss')), heating='flux', source='Kawamura database', eps_source='own k budget')
    d['k'] = 0.5 * (d['uu'] + d['vv'] + d['ww'])
    text = (KAWAMURA / thermal).read_text(errors='replace')
    m = _re.search(r'\n\s*Nu\s*=\s*([0-9.]+)', text)
    d['Nu_listed'] = float(m.group(1)) if m else None
    try:                                             # budgets of <uu> and of -<uv>, terms as they appear in the budget
        cu, au = _table(ve, 'budget:uu+'); cs, as_ = _table(ve, 'budget:-uv+')
        sg = 1.0 if g(cs, as_, 'Prod')[int(np.argmax(np.abs(g(cs, as_, 'Prod'))))] > 0 else -1.0
        d.update(uu_diss=g(cu, au, 'Diss'), uu_pres=g(cu, au, 'vel_p_grad'), uv_prod=sg * g(cs, as_, 'Prod'),
                 uv_diss=sg * g(cs, as_, 'Diss'), uv_pres=sg * g(cs, as_, 'vel_p_grad'))
    except KeyError:
        pass
    try:
        cb, ab = _table(th, 'budget:ut+')
        bx = {n: g(cb, ab, n) for n in ('Prod', 'Diss', 'Temp_p_grad', 'Turb_Diff', 'Mole_Diff')}
        try:
            cy, ay = _table(th, 'budget:-vt+')
        except KeyError:
            cy, ay = _table(th, 'budget:vt+')
        by = {n: g(cy, ay, n) for n in ('Prod', 'Diss', 'Temp_p_grad', 'Turb_Diff', 'Mole_Diff')}
        j = int(np.argmax(np.abs(by['Prod'])))
        if by['Prod'][j] > 0:                       # orient the wall-normal budget for <v theta> < 0
            by = {n: -v for n, v in by.items()}
        d.update(Px=bx['Prod'], Dx=bx['Diss'] + bx['Temp_p_grad'], Dxd=bx['Diss'], Dxp=bx['Temp_p_grad'], Tx=bx['Turb_Diff'],
                 Py=by['Prod'], Dy=by['Diss'] + by['Temp_p_grad'], Dyd=by['Diss'], Dyp=by['Temp_p_grad'], Ty=by['Turb_Diff'])
    except KeyError:
        pass
    return d


def lee_moser_budgets(tag):
    """Terms of the <uu> and -<uv> budgets of Lee & Moser (2015) as they appear in the budget, on their y+."""
    uu = _numeric_table((LEE_MOSER / f'LM_Channel_{tag}_RSTE_uu_prof.dat').read_text())
    uv = _numeric_table((LEE_MOSER / f'LM_Channel_{tag}_RSTE_uv_prof.dat').read_text())
    return dict(y=uu[:, 1], eta=uu[:, 0], re=LEE_MOSER_RE[tag], uu_diss=-uu[:, 7], uu_pres=uu[:, 5], uv_prod=-np.interp(uu[:, 1], uv[:, 1], uv[:, 2]),
                uv_pres=-np.interp(uu[:, 1], uv[:, 1], uv[:, 5] + uv[:, 6]), uv_diss=np.interp(uu[:, 1], uv[:, 1], uv[:, 7]))


def hoyas(re):
    prof, bal, lm, re_true = HOYAS_FILES[re]
    z = zipfile.ZipFile(HOYAS_ZIP)
    p = _numeric_table(z.read(prof).decode('latin-1')); p = p[(p[:, 0] <= 1.0 + 1e-9) & (p[:, 1] > 0.05)]
    y = p[:, 1]
    d = dict(re=re_true, y=y, U=p[:, 2], T=np.abs(p[:, 3]), uu=p[:, 4] ** 2, vv=p[:, 5] ** 2, ww=p[:, 6] ** 2, uv=-np.abs(p[:, 8]),
             qx=np.abs(p[:, 9]), qy=-np.abs(p[:, 10]), heating='flux', source='Hoyas-group database',
             eps_source=f'Lee & Moser (2015) {lm}')
    d['k'] = 0.5 * (d['uu'] + d['vv'] + d['ww'])
    d['eps'] = epsilon_from_lee_moser(lm, y, re_true)
    for tag, ext, q in (('x', '.ut', d['qx']), ('y', '.vt', d['qy'])):
        b = _numeric_table(z.read(bal + ext).decode('latin-1')); b = b[b[:, 0] <= 1.0 + 1e-9]
        g = lambda j: np.interp(y, b[:, 1], b[:, j])
        prod, removal, tdiff = g(2), g(5) + g(6) + g(7), g(3)
        s = 1.0 if np.sum(prod * q) > 0 else -1.0     # orient so that production has the sign of the flux
        d['P' + tag], d['D' + tag], d['T' + tag] = s * prod, s * removal, s * tdiff
        d['D' + tag + 'd'], d['D' + tag + 'p'] = s * g(7), s * (g(5) + g(6))
    d.update(velocity_budgets_from_lee_moser(lm, y, re_true))
    d['pr'] = 0.71
    d['budget_source'] = f'Lee & Moser (2015) {lm}'
    return d


def rome(re):
    folder, lm, re_true = ROME_FILES[re]
    f = _numeric_table((ROME / folder / 'profiles_fluid.dat').read_text())
    s = _numeric_table((ROME / folder / 'profiles_scalar_B.dat').read_text())      # scalar B: Pr = 0.71
    half = f[:, 0] <= 1.0 + 1e-9
    f, s = f[half], s[half]
    y = f[:, 1]
    d = dict(re=re_true, y=y, U=f[:, 2], uu=f[:, 3] ** 2, vv=f[:, 4] ** 2, ww=f[:, 5] ** 2, uv=-np.abs(f[:, 6]),
             T=s[:, 2], qx=np.abs(s[:, 4]), qy=-np.abs(s[:, 5]), heating='source', source='Sapienza database',
             eps_source=f'Lee & Moser (2015) {lm}')
    d['k'] = 0.5 * (d['uu'] + d['vv'] + d['ww'])
    d['eps'] = epsilon_from_lee_moser(lm, y, re_true)
    d.update(velocity_budgets_from_lee_moser(lm, y, re_true))
    d['pr'] = 0.71
    d['budget_source'] = f'Lee & Moser (2015) {lm}'
    return d


def rates(d):
    """Removal rates in wall units where the budgets exist."""
    with np.errstate(divide='ignore', invalid='ignore'):
        return -d['Dx'] / d['qx'], -d['Dy'] / d['qy']


ALL = [('K180', kawamura, 180), ('K395', kawamura, 395), ('K640', kawamura, 640), ('K1020', kawamura, 1020),
       ('H500', hoyas, 500), ('H1000', hoyas, 1000), ('H2000', hoyas, 2000), ('H5000', hoyas, 5000),
       ('R550', rome, 550), ('R1000', rome, 1000), ('R2000', rome, 2000), ('R4000', rome, 4000)]
PRANDTL_SERIES = [('Poi180_2nd_A_uhf0025.dat', 'Poi180_2nd_A.dat', 180, 0.025), ('Poi180_2nd_A_uhf005.dat', 'Poi180_2nd_A.dat', 180, 0.05),
                  ('Poi180_2nd_A_uhf01.dat', 'Poi180_2nd_A.dat', 180, 0.1), ('Poi180_2nd_A_uhf02.dat', 'Poi180_2nd_A.dat', 180, 0.2),
                  ('Poi180_2nd_A_uhf04.dat', 'Poi180_2nd_A.dat', 180, 0.4), ('Poi180_2nd_A_uhf06.dat', 'Poi180_2nd_A.dat', 180, 0.6),
                  ('Poi180_4th_D_uhf071.dat', 'Poi180_4th_D.dat', 180, 0.71), ('Poi180_4th_D_uhf1.dat', 'Poi180_4th_D.dat', 180, 1.0),
                  ('Poi180_4th_D_uhf2.dat', 'Poi180_4th_D.dat', 180, 2.0), ('Poi180_2nd_B_uhf5.dat', 'Poi180_2nd_B.dat', 180, 5.0),
                  ('Poi180_4th_E_uhf7.dat', 'Poi180_4th_E.dat', 180, 7.0), ('Poi180_4th_E_uhf10.dat', 'Poi180_4th_E.dat', 180, 10.0),
                  ('Poi395_4th_D_uhf071.dat', 'Poi395_4th_D.dat', 395, 0.71), ('Poi395_4th_D_uhf1.dat', 'Poi395_4th_D.dat', 395, 1.0),
                  ('Poi395_4th_D_uhf2.dat', 'Poi395_4th_D.dat', 395, 2.0), ('Poi395_4th_D_uhf5.dat', 'Poi395_4th_D.dat', 395, 5.0),
                  ('Poi395_4th_D_uhf7.dat', 'Poi395_4th_D.dat', 395, 7.0), ('Poi395_4th_D_uhf10.dat', 'Poi395_4th_D.dat', 395, 10.0)]
ALTERNATIVE_SETS = [('Poi180_2nd_A_uhf071.dat', 'Poi180_2nd_A.dat', 180, 'second-order A'), ('Poi180_4th_C_uhf071.dat', 'Poi180_4th_C.dat', 180, 'fourth-order C'),
                    ('Poi180_4th_D_uhf071.dat', 'Poi180_4th_D.dat', 180, 'fourth-order D'), ('Poi395_2nd_A_uhf071.dat', 'Poi395_2nd_A.dat', 395, 'second-order A'),
                    ('Poi395_4th_C_uhf071.dat', 'Poi395_4th_C.dat', 395, 'fourth-order C'), ('Poi395_4th_D_uhf071.dat', 'Poi395_4th_D.dat', 395, 'fourth-order D')]
CACHE = REFERENCE / 'databases_cache.npz'
_STRINGS = ('heating', 'source', 'eps_source', 'budget_source')


def required_files():
    """Every downloaded file the readers open."""
    files = {KAWAMURA / f for pair in KAWAMURA_FILES.values() for f in pair}
    files |= {KAWAMURA / f for row in PRANDTL_SERIES + ALTERNATIVE_SETS for f in row[:2]}
    files.add(HOYAS_ZIP)
    files |= {ROME / folder / f for folder, _, _ in ROME_FILES.values() for f in ('profiles_fluid.dat', 'profiles_scalar_B.dat')}
    files |= {LEE_MOSER / f'LM_Channel_{tag}_{kind}_prof.dat' for tag in LEE_MOSER_RE
              for kind in ('RSTE_k', 'RSTE_uu', 'RSTE_uv', 'vel_fluc')}
    return sorted(files)


def build_cache():
    """Parse every third-party file once and store plain arrays. Run with `python3 -I src/public_databases.py`, so
    that the downloaded files are only ever opened by an isolated interpreter; the analyses read the cache."""
    missing = [str(p) for p in required_files() if not p.is_file()]
    if missing:
        raise FileNotFoundError('public DNS files are missing (run `python3 -I data/fetch_public_data.py` first):\n  '
                                + '\n  '.join(missing))
    arrays = {}
    for name, fn, re in ALL:
        d = fn(re)
        for key, v in d.items():
            if v is None:
                continue
            arrays[f'{name}__{key}'] = np.array(v) if key not in _STRINGS else np.array(str(v))
    for thermal, velocity, re, pr in PRANDTL_SERIES:
        d = kawamura_files(thermal, velocity, re, pr)
        for key, v in d.items():
            if v is not None:
                arrays[f'PR{re}_{pr}__{key}'] = np.array(v) if key not in _STRINGS else np.array(str(v))
    for j, (thermal, velocity, re, label) in enumerate(ALTERNATIVE_SETS):
        d = kawamura_files(thermal, velocity, re, 0.71)
        for key, v in d.items():
            if v is not None:
                arrays[f'ALT{j}__{key}'] = np.array(v) if key not in _STRINGS else np.array(str(v))
    for tag in LEE_MOSER_RE:
        for key, v in lee_moser_budgets(tag).items():
            arrays[f'LMB{tag}__{key}'] = np.array(v)
        b = _numeric_table((LEE_MOSER / f'LM_Channel_{tag}_RSTE_k_prof.dat').read_text())
        f = _numeric_table((LEE_MOSER / f'LM_Channel_{tag}_vel_fluc_prof.dat').read_text())
        arrays[f'LM{tag}__y'] = b[:, 1]; arrays[f'LM{tag}__eps'] = np.abs(b[:, 7])
        for j, key in ((2, 'uu'), (3, 'vv'), (4, 'ww'), (8, 'k')):
            arrays[f'LM{tag}__{key}'] = np.interp(b[:, 1], f[:, 1], f[:, j])
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE, **arrays)
    return sorted({k.split('__')[0] for k in arrays})


def _cache():
    if not CACHE.exists():
        raise FileNotFoundError(f'{CACHE} is missing. Download the public databases and parse them once:\n'
                                '    python3 -I data/fetch_public_data.py\n    python3 -I src/public_databases.py')
    return np.load(CACHE, allow_pickle=False)


def load_all():
    z = _cache(); out = {}
    for name, _, _ in ALL:
        pre = name + '__'
        d = {k[len(pre):]: z[k] for k in z.files if k.startswith(pre)}
        for key in _STRINGS:
            d[key] = str(d[key])
        for key in ('re', 'pr', 'Nu_listed'):
            if key in d:
                d[key] = float(d[key])
        out[name] = d
    return out


def _group(z, prefix):
    d = {k[len(prefix):]: z[k] for k in z.files if k.startswith(prefix)}
    for key in _STRINGS:
        if key in d:
            d[key] = str(d[key])
    for key in ('re', 'pr', 'Nu_listed'):
        if key in d:
            d[key] = float(d[key])
    return d


def load_prandtl():
    """Kawamura cases at other Prandtl numbers: {(Re_tau, Pr): case}."""
    z = _cache()
    return {(re, pr): _group(z, f'PR{re}_{pr}__') for _, _, re, pr in PRANDTL_SERIES if f'PR{re}_{pr}__y' in z.files}


def load_alternatives():
    """Kawamura data sets of the same flow from different schemes and grids: [(Re_tau, label, case)]."""
    z = _cache()
    return [(re, label, _group(z, f'ALT{j}__')) for j, (_, _, re, label) in enumerate(ALTERNATIVE_SETS) if f'ALT{j}__y' in z.files]


def lee_moser_budgets_cached(tag):
    return _group(_cache(), f'LMB{tag}__')


def lee_moser_cached(tag):
    z = _cache(); pre = f'LM{tag}__'
    return {k[len(pre):]: z[k] for k in z.files if k.startswith(pre)}


if __name__ == '__main__':
    print('cached:', build_cache())
