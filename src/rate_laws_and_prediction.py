"""Rate laws for the removal of the heat flux in independent DNS, and predictions at higher Reynolds number from
velocity statistics alone.

Rate laws. Removal rates r_i = -(pressure terms + dissipation)_i / <u_i theta> under uniform heating in the
    Kawamura (Re_tau = 180, 395, 640) and Hoyas-group (500, 1000, 2000, 5000) databases and in the present DNS
    (Re_tau = 180, six realizations), each in a wall-distance form (wall units) and in local-parameter forms:
        streamwise    wall units | k/eps | <uu>/eps
        wall-normal   wall units | <vv>/eps | nu_t/<vv> = -<uv>/(<vv> dU/dy) | <uv>^2/(eps <vv>)
    The last two are the time scale of the Reynolds shear stress (its production over itself), with the measured
    shear and with production of k equal to dissipation. Spread across databases in three layers.
    The same without budgets, from profiles alone (twelve cases, three laboratories): production over flux,
    P_x/<u theta> in units of eps/<uu>, and the turbulent Prandtl number, which is P_y/<v theta> over the
    shear-stress rate.

Prediction. Uniformly heated channel predicted from the velocity statistics of the target case alone (U, Reynolds
    stresses, eps), with the relaxation closure at k = 0 for both fluxes and gradient-diffusion transport:
        (1/Pr) dT/dy - F_y = Q(y),      Q the total heat flux fixed by the heating,
        r_y F_y - d/dy(D_y dF_y/dy) = -<vv> dT/dy,
        r_x F_x - d/dy(D_x dF_x/dy) = -<uv> dT/dy - F_y dU/dy,          D_i = nu_t/sigma_i + (1 + 1/Pr)/2,
    r_x = c_x(y+) eps/<uu>, and these forms of the wall-normal rate:
        WALL    r_y+(y+) of the calibration case to y+ = 60, then c eps/<vv> matched there
        SHEAR   r_y = c_y(y+) <vv>/nu_t
        SHEAR-E r_y = c_y(y+) eps <vv>/<uv>^2
        CONST   two constants, no function of wall distance: r_x = c_x eps/<uu>, r_y = c_y <vv>/nu_t
                (the closure implemented in closure/heat_flux_closure.py)
        BUDGET  no heat-flux datum in the rates: r_x = [(1 + 1/Pr)/2 eps_11 - phi_11]/<uu> from the budget of <uu>,
                r_y = the rate at which pressure and dissipation remove -<uv>, both from the target's velocity
                budgets (own for Kawamura 180-640, Lee & Moser 2015 at the nearest Reynolds number otherwise)
    Coefficient profiles are held constant beyond half the calibration channel. Two calibrations: 'present180'
    from the present Re_tau = 180 DNS (uniform-heat-flux scalar, six realizations), and 'K395' from the Kawamura
    budgets at Re_tau = 395, an independent second calibration.
    Targets: twelve database cases. Baseline: turbulent Prandtl number 0.85 for the temperature and the
    wall-normal flux, with the gradient-diffusion hypothesis -0.3 (k/eps) <uv> dT/dy for the streamwise flux.
    Scores: Nusselt number, centreline temperature, temperature profile, peak and profile of <u theta>,
    profile of <v theta>.

Outputs: results/rate_laws_and_prediction.{json,md,npz}. The .npz holds the predicted profiles on each target's
grid; the DNS profiles themselves are third-party data and are not written.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402
from closure_classes import Calibration  # noqa: E402

PR = C.PR
PTS = (5, 10, 15, 20, 30, 40, 60, 100, 150, 300, 500, 1000)
BUDGET_CASES = ('K180', 'K395', 'K640', 'H500', 'H1000', 'H2000', 'H5000')
YMATCH = 60.0
trapezoid = getattr(np, 'trapezoid', None) or np.trapz        # name of the rule in NumPy 2 and 1


# ---------------------------------------------------------------------------------------------------------------
# rate laws
# ---------------------------------------------------------------------------------------------------------------
def eddy_viscosity(d):
    S = np.gradient(d['U'], d['y'])
    nut = np.clip(-d['uv'] / np.maximum(S, 1e-8), 0, None)
    return np.minimum(nut, nut[d['y'] <= 0.8 * d['re']].max())


def scalings(d):
    rx, ry = DB.rates(d)
    nut = eddy_viscosity(d)
    with np.errstate(divide='ignore', invalid='ignore'):
        return {'x wall units (x1e3)': rx * 1e3, 'x k/eps': rx * d['k'] / d['eps'], 'x <uu>/eps': rx * d['uu'] / d['eps'],
                'y wall units (x1e3)': ry * 1e3, 'y <vv>/eps': ry * d['vv'] / d['eps'],
                'y nu_t/<vv>': ry * nut / d['vv'], 'y <uv>^2/(eps <vv>)': ry * d['uv'] ** 2 / (d['eps'] * d['vv'])}


def profile_only(d):
    """Quantities that need no budgets: production over flux in local units, and the turbulent Prandtl number."""
    y = d['y']; Tp = np.gradient(d['T'], y); S = np.gradient(d['U'], y)
    with np.errstate(divide='ignore', invalid='ignore'):
        return {'P_x/<u theta> times <uu>/eps': (-d['uv'] * Tp - S * d['qy']) / d['qx'] * d['uu'] / d['eps'],
                'turbulent Prandtl number': eddy_viscosity(d) / (-d['qy'] / Tp)}


LAYERS = (('5-30', 5, 30), ('20-60', 20, 60), ('100-0.3Re', 100, None))


def spread_of(cases, fn, lo, hi):
    out = []
    for p in np.geomspace(lo, hi or 1500, 25):
        v = [np.interp(p, d['y'], fn(d)) for d in cases if p < (0.3 * d['re'] if hi is None else 0.5 * d['re'])]
        if len(v) >= 3:
            out.append(max(v) / min(v) - 1)
    return float(np.max(out)) if out else None


def own_dns():
    """The present Re_tau = 180 runs as database-like dictionaries in wall units, one per thermal case (mean over R1-R6)."""
    acc = {}
    lm = C.lee_moser('0180')
    for _, run in C.realizations():
        cases = run.cases()
        m = run.lower
        y = run.yp[m]
        for name in C.UNIFORM + ('F1_A', 'F1_B'):
            f = cases[name]; R = f['R']
            sgn = 1.0 if np.sum(run.hc[m] * f['q'][0][m].real) > 0 else -1.0     # orient: <u theta> > 0
            d = dict(y=y, U=f['U'][m], uu=R[0, 0][m], vv=R[1, 1][m], ww=R[2, 2][m], uv=R[0, 1][m],
                     qx=sgn * f['q'][0][m].real, qy=sgn * f['q'][1][m].real,
                     Dx=sgn * C.removal(f, 0)[m].real / run.re, Dy=sgn * C.removal(f, 1)[m].real / run.re,
                     Tx=sgn * f['D_t'][0][m].real / run.re, Ty=sgn * f['D_t'][1][m].real / run.re)
            acc.setdefault(name, []).append(d)
    out = {}
    for name, lst in acc.items():
        d = {k: np.mean([x[k] for x in lst], axis=0) for k in lst[0]}
        d['k'] = 0.5 * (d['uu'] + d['vv'] + d['ww']); d['eps'] = np.interp(d['y'], lm['y'], lm['eps'])
        d.update(re=180.0, heating='flux', source='present DNS', eps_source='Lee & Moser (2015) 0180')
        out[name] = d
    return out


def rate_laws(D, own):
    tables, spread = {}, {}
    cases = {n: D[n] for n in BUDGET_CASES}
    cases['present'] = own['F1_A']
    for title in scalings(D['K395']):
        tables[title] = {n: [float(np.interp(p, d['y'], scalings(d)[title])) if p < 0.5 * d['re'] else None for p in PTS] for n, d in cases.items()}
        for layer, lo, hi in LAYERS:
            for group, names in (('all', list(cases)), ('Re_tau >= 395', BUDGET_CASES[1:])):
                spread[f'{title}|{layer}|{group}'] = spread_of([cases[n] for n in names], lambda d: scalings(d)[title], lo, hi)
    ptables, pspread = {}, {}
    for title in profile_only(D['K395']):
        ptables[title] = {n: [float(np.interp(p, d['y'], profile_only(d)[title])) if p < 0.5 * d['re'] else None for p in PTS] for n, d in D.items()}
        for layer, lo, hi in LAYERS:
            for group, names in (('all', list(D)), ('Re_tau >= 395', [n for n in D if D[n]['re'] > 300])):
                pspread[f'{title}|{layer}|{group}'] = spread_of([D[n] for n in names], lambda d: profile_only(d)[title], lo, hi)
    trend = {}
    for p in (10, 15, 20, 30, 40, 60, 100):
        names = [n for n in BUDGET_CASES[1:] if p < 0.3 * D[n]['re']]
        x = np.log([D[n]['re'] for n in names]); yv = np.log([np.interp(p, D[n]['y'], DB.rates(D[n])[1]) for n in names])
        trend[str(p)] = float(np.polyfit(x, yv, 1)[0])
    own_table = {n: [float(np.interp(p, d['y'], scalings(d)['x <uu>/eps'])) for p in (5, 10, 15, 20, 30, 40, 60)] for n, d in own.items()}
    return dict(tables=tables, spread=spread, profile_tables=ptables, profile_spread=pspread,
                wall_normal_reynolds_exponent=trend, present_dns_streamwise=own_table)


# ---------------------------------------------------------------------------------------------------------------
# prediction from velocity statistics
# ---------------------------------------------------------------------------------------------------------------
def diffusion(y, D, top):
    """d/dy(D d/dy .) on the grid points y (wall at 0 excluded, value zero there); top: 'zero' or 'symmetric'."""
    n = len(y)
    yy = np.r_[0.0, y]
    Dh = np.r_[D[0], 0.5 * (D[1:] + D[:-1])]                  # diffusivity on the interval below each grid point
    L = np.zeros((n, n))
    for j in range(n - 1):
        hm, hp = yy[j + 1] - yy[j], yy[j + 2] - yy[j + 1]
        c = 0.5 * (hm + hp)
        L[j, j] = -(Dh[j] / hm + Dh[j + 1] / hp) / c
        if j > 0:
            L[j, j - 1] = Dh[j] / hm / c
        L[j, j + 1] = Dh[j + 1] / hp / c
    hm = yy[n] - yy[n - 1]
    if top == 'symmetric':
        L[n - 1, n - 1] = -2 * Dh[n - 1] / hm ** 2; L[n - 1, n - 2] = 2 * Dh[n - 1] / hm ** 2
    return L


def total_flux(d):
    y = d['y']; yy = np.r_[0.0, y]; UU = np.r_[0.0, d['U']]
    if d['heating'] == 'source':
        return 1.0 - y / d['re']
    cum = np.cumsum(0.5 * (UU[1:] + UU[:-1]) * np.diff(yy))
    return 1.0 - cum / cum[-1]


def calibration_from(d, sigma=None):
    """Coefficient profiles of one budget case: c_x, the wall-normal rate in three forms, transport coefficients."""
    rx, ry = DB.rates(d)
    y = d['y']; top = 0.5 * d['re']
    nut = eddy_viscosity(d)
    if sigma is None:
        sigma = []
        m = (y >= 5) & (y <= min(100.0, top))
        for q, T in ((d['qx'], d['Tx']), (d['qy'], d['Ty'])):
            model = diffusion(y, nut, 'symmetric') @ q
            sigma.append(float(np.clip(np.sum(model[m] ** 2) / np.sum(model[m] * T[m]), 0.2, 5.0)))
    with np.errstate(divide='ignore', invalid='ignore'):
        return dict(y=y, cx=rx * d['uu'] / d['eps'], ry=ry, cyS=ry * nut / d['vv'], cyE=ry * d['uv'] ** 2 / (d['eps'] * d['vv']),
                    sigma=sigma, cperp=float(np.interp(YMATCH, y, ry * d['vv'] / d['eps'])), top=top, re=d['re'])


def predict(d, cal, form='SHEAR'):
    y = d['y']; n = len(y)
    S = np.gradient(d['U'], y)
    nut = eddy_viscosity(d)
    Q = total_flux(d)
    yy = np.r_[0.0, y]
    if form == 'PRT':
        dT = PR * Q / (1.0 + PR * nut / 0.85)
        Fy = -(nut / 0.85) * dT
        Fx = -0.3 * d['k'] / d['eps'] * d['uv'] * dT                       # gradient-diffusion hypothesis
    else:
        yc = np.minimum(y, cal['top'])
        rx = np.interp(yc, cal['y'], cal['cx']) * d['eps'] / d['uu']
        if form == 'WALL':
            with np.errstate(divide='ignore', invalid='ignore'):       # eps/<vv> is not used where <vv> = 0
                ry = np.where(y <= YMATCH, np.interp(np.minimum(y, YMATCH), cal['y'], cal['ry']), cal['cperp'] * d['eps'] / d['vv'])
        elif form == 'CONST':                      # two constants, no function of wall distance
            sel = lambda lo, hi, key: float(np.mean(np.interp(np.linspace(lo, hi, 40), cal['y'], cal[key])))
            rx = sel(5.0, 30.0, 'cx') * d['eps'] / d['uu']
            ry = sel(20.0, min(90.0, cal['top']), 'cyS') * d['vv'] / np.maximum(nut, 1e-12)
        elif form == 'BUDGET':                     # no heat-flux datum in the rates: both from the velocity budgets
            rx = (0.5 * (1 + 1 / PR) * (-d['uu_diss']) - d['uu_pres']) / d['uu']
            ruv = (-d['uv_pres'] - d['uv_diss']) / np.maximum(-d['uv'], 1e-12)
            top = y <= 0.8 * d['re']
            ry = np.where(top, ruv, d['vv'] / np.maximum(nut, 1e-12))
        elif form == 'SHEAR':
            ry = np.interp(yc, cal['y'], cal['cyS']) * d['vv'] / np.maximum(nut, 1e-12)
        else:
            ry = np.interp(yc, cal['y'], cal['cyE']) * d['eps'] * d['vv'] / np.maximum(d['uv'] ** 2, 1e-12)
        mol = 0.5 * (1.0 + 1.0 / PR)
        Ay = np.diag(ry + PR * d['vv']) - diffusion(y, nut / cal['sigma'][1] + mol, 'zero')
        Ay[-1, :] = 0.0; Ay[-1, -1] = 1.0
        rhs = -PR * d['vv'] * Q; rhs[-1] = 0.0
        Fy = np.linalg.solve(Ay, rhs)
        dT = PR * (Q + Fy)
        Ax = np.diag(rx) - diffusion(y, nut / cal['sigma'][0] + mol, 'symmetric')
        Fx = np.linalg.solve(Ax, -d['uv'] * dT - Fy * S)
    dTT = np.r_[PR, dT]                                       # wall value: (1/Pr) dT/dy = 1
    T = np.cumsum(0.5 * (dTT[1:] + dTT[:-1]) * np.diff(yy))
    return T, Fx, Fy


def heat_balance_residual(d):
    """Residual of the mean heat balance of a database with the total flux assumed here,
    (1/Pr) dT/dy - <v theta> - Q, in units of the wall heat flux, over 5 <= y+ <= 0.9 Re_tau."""
    y = d['y']
    res = np.gradient(d['T'], y) / PR - d['qy'] - total_flux(d)
    m = (y >= 5) & (y <= 0.9 * d['re'])
    return dict(rms=float(np.sqrt(np.mean(res[m] ** 2))), max=float(np.max(np.abs(res[m]))))


def nusselt(d, T):
    y = d['y']
    return 2 * d['re'] * PR / (trapezoid(d['U'] * T, y) / trapezoid(d['U'], y))


def score(d, T, Fx, Fy):
    y = d['y']; w = np.gradient(y)
    def rel(a, b, lo, hi):
        m = (y >= lo) & (y <= hi)
        return float(np.sqrt(np.sum(w[m] * (a - b)[m] ** 2) / np.sum(w[m] * b[m] ** 2)))
    out = dict(nusselt_dns=float(nusselt(d, d['T'])), nusselt=float(nusselt(d, T)), centreline_T=float(T[-1] / d['T'][-1] - 1),
               T_profile=rel(T, d['T'], 5, d['re']), qy=rel(Fy, d['qy'], 5, 100))
    out['nusselt_error'] = out['nusselt'] / out['nusselt_dns'] - 1
    if np.all(np.isfinite(Fx)):
        out.update(qx_peak=float(Fx.max() / d['qx'].max() - 1), qx_inner=rel(Fx, d['qx'], 5, 100), qx_half=rel(Fx, d['qx'], 5, 0.5 * d['re']))
    return out


FORMS = ('WALL', 'SHEAR', 'SHEAR-E', 'BUDGET', 'CONST')


def prediction(D, own):
    r1 = C.realization(C.REALIZATIONS[0]); sig = Calibration(r1, r1.cases(keys=['F1_A'])['F1_A']).sigma
    cals = {'present180': calibration_from(own['F1_A'], sigma=sig), 'K395': calibration_from(D['K395'])}
    table, profiles = {}, {}
    for name, d in D.items():
        for cname, cal in cals.items():
            for form in FORMS:
                T, Fx, Fy = predict(d, cal, form)
                table[f'{name}|{cname}|{form}'] = score(d, T, Fx, Fy)
                if form == 'SHEAR':
                    profiles[f'{name}__{cname}__T'], profiles[f'{name}__{cname}__qx'], profiles[f'{name}__{cname}__qy'] = T, Fx, Fy
        T, Fx, Fy = predict(d, None, 'PRT')
        table[f'{name}|PRT'] = score(d, T, Fx, Fy)
        profiles[f'{name}__PRT__T'], profiles[f'{name}__PRT__qx'] = T, Fx
        profiles[f'{name}__y'] = d['y']              # the grid only: the DNS profiles are third-party data
    grid = (5, 10, 15, 20, 30, 40, 60, 90, 150)
    describe = lambda v, key, scale=1.0: {str(p): float(scale * np.interp(p, v['y'], v[key])) for p in grid if p <= v['top'] * 1.01}
    return dict(consistency_check={name: heat_balance_residual(d) for name, d in D.items()},
                calibrations={k: dict(sigma=v['sigma'], cperp=v['cperp'], top=v['top'], cx=describe(v, 'cx'), cy_shear=describe(v, 'cyS'),
                                     cy_shear_e=describe(v, 'cyE'), ry_x1e3=describe(v, 'ry', 1e3)) for k, v in cals.items()}, table=table), profiles


def robustness(D, own, sig):
    """Every budget case in turn as the calibration, and three heights beyond which the coefficients are held."""
    sources = {'present': (own['F1_A'], sig)}
    sources.update({n: (D[n], None) for n in BUDGET_CASES})
    out = {}
    for form in ('SHEAR', 'SHEAR-E'):
        for hold in (40, 60, 90):
            for cname, (base, sg) in sources.items():
                cal = calibration_from(base, sigma=sg); cal['top'] = min(hold, cal['top'])
                sc = [score(d, *predict(d, cal, form)) for d in D.values()]
                rng = lambda k: [float(100 * min(x[k] for x in sc)), float(100 * max(x[k] for x in sc))]
                out[f'{form}|{hold}|{cname}'] = dict(sigma=cal['sigma'], nusselt=rng('nusselt_error'), centreline=rng('centreline_T'), peak=rng('qx_peak'))
    return out


def main():
    D = DB.load_all(); own = own_dns()
    laws = rate_laws(D, own)
    pred, profiles = prediction(D, own)
    r1 = C.realization(C.REALIZATIONS[0])
    rob = robustness(D, own, Calibration(r1, r1.cases(keys=['F1_A'])['F1_A']).sigma)
    C.dump(C.OUT / 'rate_laws_and_prediction.json', dict(definition=__doc__, rate_laws=laws, prediction=pred, robustness=rob))
    np.savez_compressed(C.OUT / 'rate_laws_and_prediction.npz', **profiles)
    cell = lambda v: 'n/a' if v is None else f'{100 * v:.0f}%'

    L = ['# Rate laws for the removal of the heat flux in independent DNS (uniform heating, Pr = 0.71)', '',
         'K: Kawamura database; H: Hoyas-group database; R: Sapienza database (dissipation of k from Lee & Moser 2015 for H, R',
         'and the present DNS); present: the Re_tau = 180 DNS of this study, uniform-heat-flux scalar, mean of six realizations.', '']

    def block(title, rows):
        names = list(rows)
        out = [f'## {title}', '', '| y+ | ' + ' | '.join(names) + ' |', '|---|' + '---|' * len(names)]
        for j, p in enumerate(PTS):
            if all(rows[n][j] is None for n in names):
                continue
            out.append(f'| {p} | ' + ' | '.join('' if rows[n][j] is None else f'{rows[n][j]:.2f}' for n in names) + ' |')
        return out + ['']

    for title, rows in laws['tables'].items():
        L += block('Measured rate: ' + title, rows)
    head = '| scaling | ' + ' | '.join(f'{layer}, {group}' for layer, _, _ in LAYERS for group in ('all', 'Re_tau >= 395')) + ' |'
    L += ['## Largest spread (max/min - 1) across the seven databases and the present DNS, by layer', '', head, '|---|' + '---|' * 6]
    for title in laws['tables']:
        L.append(f'| {title} | ' + ' | '.join(cell(laws['spread'][f'{title}|{layer}|{group}']) for layer, _, _ in LAYERS for group in ('all', 'Re_tau >= 395')) + ' |')
    L += ['', 'Exponent n of the wall-normal rate in wall units, r_y+ ~ Re_tau^n at fixed y+ (Re_tau >= 395): ' +
          ', '.join(f'y+ = {p}: {v:+.3f}' for p, v in laws['wall_normal_reynolds_exponent'].items()), '']
    for title, rows in laws['profile_tables'].items():
        L += block('From profiles alone, twelve cases: ' + title, rows)
    L += [head, '|---|' + '---|' * 6]
    for title in laws['profile_tables']:
        L.append(f'| {title} | ' + ' | '.join(cell(laws['profile_spread'][f'{title}|{layer}|{group}']) for layer, _, _ in LAYERS for group in ('all', 'Re_tau >= 395')) + ' |')
    L += ['', '## Present DNS: streamwise rate times <uu>/eps for each uniformly heated thermal case (y+ = 5, 10, 15, 20, 30, 40, 60)', '']
    for n, v in laws['present_dns_streamwise'].items():
        L.append(f'- {n}: ' + ', '.join(f'{x:.2f}' for x in v))

    L += ['', '# Uniformly heated channel predicted from velocity statistics alone', '']
    for cname, c in pred['calibrations'].items():
        f = lambda dct: ', '.join(f'{k}: {v:.2f}' for k, v in dct.items())
        L += [f"- calibration {cname} (profiles held beyond y+ = {c['top']:.0f}): transport coefficients {c['sigma'][0]:.2f}, {c['sigma'][1]:.2f}",
              f"  - c_x = r_x <uu>/eps: {f(c['cx'])}", f"  - c_y = r_y nu_t/<vv>: {f(c['cy_shear'])}",
              f"  - r_y <uv>^2/(eps <vv>): {f(c['cy_shear_e'])}", f"  - r_y+ x 1e3: {f(c['ry_x1e3'])}; r_y <vv>/eps at y+ = 60: {c['cperp']:.2f}"]
    L += ['', 'Residual of the mean heat balance of each database with the total heat flux assumed here, in units of the wall heat flux (rms, largest; 5 <= y+ <= 0.9 Re_tau): ' +
          '; '.join(f"{n} {100 * v['rms']:.2f}%, {100 * v['max']:.2f}%" for n, v in pred['consistency_check'].items())]
    t = lambda name, key, k: pred['table'][f'{name}|{key}'][k]
    pc = lambda v: f'{100 * v:+.1f}'
    L += ['', '## Nusselt number: error (%) for each form of the wall-normal rate', '',
          '| target | Re_tau | heating | Nu (DNS) | ' + ' | '.join(f'{c} {f}' for c in ('present180', 'K395') for f in FORMS) + ' | Pr_t = 0.85 |',
          '|---|---|---|---|' + '---|' * (2 * len(FORMS) + 1)]
    for name, d in D.items():
        L.append(f"| {name} | {d['re']:.0f} | {d['heating']} | {t(name, 'PRT', 'nusselt_dns'):.1f} | " +
                 ' | '.join(pc(t(name, f'{c}|{f}', 'nusselt_error')) for c in ('present180', 'K395') for f in FORMS) + f" | {pc(t(name, 'PRT', 'nusselt_error'))} |")
    for form, title in (('SHEAR', 'Calibration on the present Re_tau = 180 DNS, wall-normal rate on the shear-stress time scale (SHEAR), against the baseline'),
                        ('BUDGET', 'Rates taken from the velocity budgets of each target, no heat-flux datum in them (BUDGET); transport coefficients of the present DNS'),
                        ('CONST', 'Two constant coefficients from the present Re_tau = 180 DNS, no function of wall distance (CONST): c_x averaged over 5 <= y+ <= 30, c_y over 20 <= y+ <= 90')):
        L += ['', f'## {title}', '',
              '| target | Re_tau | centreline T error (%) | baseline | T profile error (%) | baseline | peak <u theta> error (%) | baseline | <u theta> profile, 5-100 (%) | baseline | <u theta> profile, 5-0.5Re (%) | <v theta> profile, 5-100 (%) | baseline |',
              '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
        for name, d in D.items():
            a, b = f'{name}|present180|{form}', f'{name}|PRT'
            g = lambda key, k: pred['table'][key][k]
            L.append(f"| {name} | {d['re']:.0f} | {pc(g(a, 'centreline_T'))} | {pc(g(b, 'centreline_T'))} | {100 * g(a, 'T_profile'):.1f} | {100 * g(b, 'T_profile'):.1f} | "
                     f"{pc(g(a, 'qx_peak'))} | {pc(g(b, 'qx_peak'))} | {100 * g(a, 'qx_inner'):.1f} | {100 * g(b, 'qx_inner'):.1f} | {100 * g(a, 'qx_half'):.1f} | "
                     f"{100 * g(a, 'qy'):.1f} | {100 * g(b, 'qy'):.1f} |")
    L += ['', '## Robustness: each budget case as the calibration, coefficients held beyond three heights (range over the twelve targets, %)', '']
    for form in ('SHEAR', 'SHEAR-E'):
        L += [f'### {form}', '', '| calibration | held beyond y+ = 40: Nu | centreline T | peak <u theta> | 60: Nu | centreline T | peak <u theta> | 90: Nu | centreline T | peak <u theta> |',
              '|---|---|---|---|---|---|---|---|---|---|']
        names = ['present'] + list(BUDGET_CASES)
        for cname in names:
            r = lambda hold, k: '{:+.1f} to {:+.1f}'.format(*rob[f'{form}|{hold}|{cname}'][k])
            L.append(f'| {cname} | ' + ' | '.join(r(hold, k) for hold in (40, 60, 90) for k in ('nusselt', 'centreline', 'peak')) + ' |')
        allv = lambda k: [v for key, d in rob.items() if key.startswith(form + '|') for v in d[k]]
        L += ['', f"All 24 variants: Nusselt number {min(allv('nusselt')):+.1f} to {max(allv('nusselt')):+.1f}%, centreline temperature {min(allv('centreline')):+.1f} to {max(allv('centreline')):+.1f}%, "
              f"peak streamwise flux {min(allv('peak')):+.1f} to {max(allv('peak')):+.1f}%.", '']
    text = '\n'.join(L) + '\n'
    (C.OUT / 'rate_laws_and_prediction.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
