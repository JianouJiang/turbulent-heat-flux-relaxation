"""Closure classes calibrated on uniform heating and tested under streamwise-periodic heating, with an error budget
of the relaxation closure.

Every closure receives the velocity statistics shared by a pair (U, Reynolds stresses) and the mean temperature of
the modulated member, and returns both flux components. Nothing from the modulated member is used in a calibration.

  REL       relaxation with mean advection and gradient-diffusion transport,
              (ikU + r_i) q_i - d/dy[(nu_t/sigma_i + (nu+alpha)/2) dq_i/dy] + alpha k^2 q_i = P_i   (P_x includes -S q_y),
            with r_i(y) and sigma_i from the uniform member of the same pair
  REL-ONE   the same with r_i(y) and sigma_i from one case for all pairs: the uniform-heat-flux scalar of R1
  REL-LAW   the same with r_x = 2.3 eps/<uu> (the rate law of rate_laws_and_prediction.py) and r_y, sigma_i as REL-ONE
  ALG       REL without mean advection of the fluxes (weak equilibrium; an algebraic flux model)
  GGDH      q_i = -C(y) R_ij d_j T, C(y) calibrated on the uniform member's wall-normal flux
  GGDH-PUB  q_i = -0.3 (k/eps) R_ij d_j T        (form of Daly & Harlow 1970; 0.3 = 1/c_1theta of Launder 1975)
  EDD       q_i = -alpha_t(y) d_i T, alpha_t calibrated on the uniform member's wall-normal flux
  EDD-PRT   q_i = -(nu_t/0.85) d_i T

Error budget of REL (measured terms of the modulated member substituted one at a time; diagnostic, not predictive):
  +RATE      measured complex local rate instead of the uniform member's
  +RATE-RE   real part of the measured local rate
  +TRANSPORT measured transport instead of the gradient-diffusion model
  +QY        measured wall-normal flux in the shear production of the streamwise flux
  +ALL       measured rate and transport (and, for q_x, the measured q_y)

Scores over 5 <= y+ <= 60: relative L2 error, amplitude ratio and phase error of each flux; ratio and relative L2
error of the streamwise-constant temperature-variance production -1/2 Re[q_j conj(d_j T)].
Cases: nine pairs at kh = 2 (R2-R6; REL-ONE calibrated on R1), the wavenumber sweep and the heated wall at twelve
wavenumbers. Outputs: results/closure_classes.{json,md}.
"""
EXTENDED_NOTE = """
REL-CONST uses c_x = 2.256 and c_y = 0.968 from the six uniform-heating realizations and
sigma_x = 0.825 and sigma_y = 0.755 from R1. The augmented results include this class in each comparison.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from removal_relaxation import partner  # noqa: E402

CLOSURES = ('REL', 'REL-ONE', 'REL-LAW', 'ALG', 'GGDH', 'GGDH-PUB', 'EDD', 'EDD-PRT')
EXTENDED_CLASSES = CLOSURES + ('REL-CONST',)
EXTENDED_OUT = C.OUT
BUDGET = ('REL', '+RATE', '+RATE-RE', '+TRANSPORT', '+QY', '+ALL')
LAW = 2.3


def diffusion_matrix(y, hc, nu_e):
    """Matrix of d/dy(nu_e d/dy .) on cell centres with zero value at both walls."""
    n = len(y)
    nuf = np.r_[nu_e[0], .5 * (nu_e[1:] + nu_e[:-1]), nu_e[-1]]
    dyf = np.r_[y[0] + 1., y[1:] - y[:-1], 1. - y[-1]]
    L = np.zeros((n, n))
    for j in range(n):
        lo, hi = nuf[j] / dyf[j], nuf[j + 1] / dyf[j + 1]
        L[j, j] = -(lo + hi) / hc[j]
        if j > 0:
            L[j, j - 1] = lo / hc[j]
        if j < n - 1:
            L[j, j + 1] = hi / hc[j]
    return L


def smooth(a, n=5):
    return np.convolve(np.nan_to_num(a), np.ones(n) / n, mode='same')


class Calibration:
    """Uniform-heating quantities a closure may use: rate profiles, transport coefficients, diffusivities."""

    def __init__(self, run, fu):
        y, hc = run.y, run.hc
        self.S = C.gradient(fu['U'], y)
        R = fu['R']
        self.nu_t = np.clip(-R[0, 1] * self.S / (self.S ** 2 + 1e-3), 0, None)
        w = run.band()
        self.rate, self.sigma = [], []
        for i in (0, 1):
            rb = C.band_rate(w, fu, i).real
            loc = np.clip(np.nan_to_num(C.local_rate(fu, i).real, nan=rb), 0.0, 3.0 * rb)
            self.rate.append(smooth(loc))
            q, Dt = fu['q'][i].real, fu['D_t'][i].real
            model = diffusion_matrix(y, hc, self.nu_t) @ q
            wt = hc * run.lower
            a = np.sum(wt * model * Dt) / max(np.sum(wt * model * model), 1e-30)
            self.sigma.append(float(np.clip(1.0 / max(a, 1e-6), .2, 5.)))
        Tp = C.gradient(fu['T'].real, y)
        with np.errstate(divide='ignore', invalid='ignore'):
            self.alpha_t = np.clip(np.nan_to_num(-fu['q'][1].real / Tp), 0, None)
            self.C = np.nan_to_num(-fu['q'][1].real / (R[1, 1] * Tp))


def rel_solve(run, f, cal, advection=True, rate=None, transport=None, qy_exact=False):
    """Relaxation closure. rate: optional (r_x, r_y) arrays (may be complex); transport: optional measured (T_x, T_y)."""
    y, hc, k = run.y, run.hc, f['k']
    U, R = f['U'], f['R']
    T = f['T'].astype(complex); Tp = C.gradient(T, y)
    Px = -R[0, 0] * 1j * k * T - R[0, 1] * Tp
    Py = -R[0, 1] * 1j * k * T - R[1, 1] * Tp
    r = cal.rate if rate is None else rate
    adv = 1j * k * U if advection else 0.0
    out = []
    for i, P in ((1, Py), (0, Px)):                          # wall-normal first: q_x needs q_y
        if i == 0:
            P = P - cal.S * (f['q'][1] if qy_exact else out[0])
        if transport is None:
            L = diffusion_matrix(y, hc, cal.nu_t / cal.sigma[i] + (run.nu + run.alpha) / 2)
            q = np.linalg.solve(np.diag(adv + r[i] + run.alpha * k ** 2) - L, P)
        else:
            q = (P + transport[i]) / (adv + r[i])
        out.append(q)
    return out[1], out[0]


def predict(run, f, fu, closure, cal_pair, cal_one, eps):
    y, k = run.y, f['k']
    T = f['T'].astype(complex); Tp = C.gradient(T, y); R = f['R']
    if closure == 'REL':
        return rel_solve(run, f, cal_pair)
    if closure == 'REL-ONE':
        return rel_solve(run, f, cal_one)
    if closure == 'REL-LAW':
        law = LAW * eps / np.maximum(R[0, 0], 1e-12)
        return rel_solve(run, f, cal_one, rate=(law, cal_one.rate[1]))
    if closure == 'ALG':
        return rel_solve(run, f, cal_pair, advection=False)
    if closure == 'REL-CONST':
        from predictions import ConstantCalibration      # imported here: rev6_b_predictions imports this module
        return rel_solve(run, f, ConstantCalibration(cal_pair, R, eps))
    if closure in ('GGDH', 'GGDH-PUB'):
        Cc = cal_pair.C if closure == 'GGDH' else 0.3 * 0.5 * np.trace(R, axis1=0, axis2=1) / eps
        return (-Cc * (R[0, 0] * 1j * k * T + R[0, 1] * Tp), -Cc * (R[0, 1] * 1j * k * T + R[1, 1] * Tp))
    a = cal_pair.alpha_t if closure == 'EDD' else cal_pair.nu_t / 0.85
    return -a * 1j * k * T, -a * Tp


def budget(run, f, cal, variant):
    rc = (np.nan_to_num(C.local_rate(f, 0)), np.nan_to_num(C.local_rate(f, 1)))
    tr = (C.transport(f, 0), C.transport(f, 1))
    if variant == 'REL':
        return rel_solve(run, f, cal)
    if variant == '+RATE':
        return rel_solve(run, f, cal, rate=rc)
    if variant == '+RATE-RE':
        return rel_solve(run, f, cal, rate=(rc[0].real, rc[1].real))
    if variant == '+TRANSPORT':
        return rel_solve(run, f, cal, transport=tr)
    if variant == '+QY':
        return rel_solve(run, f, cal, qy_exact=True)
    return rel_solve(run, f, cal, rate=rc, transport=tr, qy_exact=True)


def score(run, f, qx, qy, w):
    idx = w > 0
    ww = w[idx]
    T = f['T'].astype(complex)
    G = (1j * f['k'] * T, C.gradient(T, run.y))
    Pm = -0.5 * np.real(f['q'][0] * np.conj(G[0]) + f['q'][1] * np.conj(G[1]))
    Pp = -0.5 * np.real(qx * np.conj(G[0]) + qy * np.conj(G[1]))
    out = {}
    for c, q, qm in (('x', qx, f['q'][0]), ('y', qy, f['q'][1])):
        out[f'error_{c}'] = C.rel(ww, q[idx], qm[idx])
        out[f'amplitude_{c}'] = C.norm(ww, q[idx]) / C.norm(ww, qm[idx])
        out[f'phase_{c}'] = C.phase(ww, q[idx], qm[idx])
    out['variance_production_ratio'] = float(np.sum(ww * Pp[idx]) / np.sum(ww * Pm[idx]))
    out['variance_production_error'] = float(np.sqrt(np.sum(ww * (Pp - Pm)[idx] ** 2) / np.sum(ww * Pm[idx] ** 2)))
    return out


def evaluate(run, cases, names, cal_one, per, closures=CLOSURES):
    w = run.band()
    for name in names:
        f, fu = cases[name], cases[partner(name)]
        eps, _ = C.epsilon_of(run, f)
        cal = Calibration(run, fu)
        for closure in closures:
            qx, qy = predict(run, f, fu, closure, cal, cal_one, eps)
            per.setdefault((name, closure), []).append(score(run, f, qx, qy, w))
        for variant in BUDGET[1:]:
            qx, qy = budget(run, f, cal, variant)
            per.setdefault((name, variant), []).append(score(run, f, qx, qy, w))
        per.setdefault((name, 'sigma'), []).append(dict(sigma_x=cal.sigma[0], sigma_y=cal.sigma[1]))


def main(legacy_out):
    Path(legacy_out).mkdir(parents=True, exist_ok=True)
    r1 = C.realization(C.REALIZATIONS[0])
    cal_one = Calibration(r1, r1.cases(keys=['F1_A'])['F1_A'])
    per = {}
    eps_sources = {}
    for number, seed in zip(C.REALIZATIONS[1:], C.SEEDS[1:]):
        run = C.realization(number)
        evaluate(run, run.cases(), C.MODULATED, cal_one, per, closures=EXTENDED_CLASSES)
        eps_sources[f'seed {seed}'] = C.epsilon_of(run, run.cases(keys=['F1_A'])['F1_A'])[1]
    kh2_all = {f'{n}|{c}': {k: C.summarize([r[k] for r in lst]) for k in lst[0]} for (n, c), lst in per.items()}
    other_all = {}
    for directory in ('wavenumber_sweep', 'wall_twelve_wavenumbers'):
        run = C.Run(C.DATA / directory); cases = run.cases()
        p = {}
        names = [n for n, f in cases.items() if f['k']]
        evaluate(run, cases, names, cal_one, p, closures=EXTENDED_CLASSES)
        eps_sources[directory] = C.epsilon_of(run, cases['F1_A'])[1]
        for (n, c), lst in p.items():
            other_all[f'{directory}:{n}|{c}'] = dict(kh=cases[n]['k'], **lst[0])
    legacy = lambda d: {k: v for k, v in d.items() if not k.endswith('|REL-CONST')}     # order of the legacy keys kept
    kh2, other = legacy(kh2_all), legacy(other_all)
    if legacy_out is not None:
        C.dump(Path(legacy_out) / 'closure_classes.json', dict(definition=__doc__, kh2=kh2, other_wavenumbers=other,
                                                                  one_case_calibration=dict(sigma=cal_one.sigma)))
    from predictions import CONST
    C.dump(EXTENDED_OUT / 'closure_classes_extended.json', dict(
        definition=__doc__ + EXTENDED_NOTE, kh2=kh2_all, other_wavenumbers=other_all, one_case_calibration=dict(sigma=cal_one.sigma),
        two_constant_class=dict(
            key='REL-CONST', constants=dict(c_x=CONST['cx'], c_y=CONST['cy'], sigma_x=CONST['sigma'][0], sigma_y=CONST['sigma'][1]),
            calibration_sample=dict(
                rate_constants='c_x, c_y: uniform-heat-flux scalar (F1_A) of the present DNS at Re_tau = 180, mean of the six '
                               'realizations R1-R6, lower wall, dissipation rate of Lee & Moser (2015) at Re_tau = 180 '
                               '(results/closure_constants_recipe.json), rounded to three decimals as in the sweeps',
                transport_coefficients='sigma_x, sigma_y: uniform-heat-flux scalar (F1_A) of realization R1 alone '
                                       '(results/closure_constants_recipe.json), rounded to three decimals as in the sweeps',
                exposure='R2-R6, whose modulated cases are scored at kh = 2, also contribute their uniform-heat-flux scalar to '
                         'the mean from which c_x and c_y are formed; R1, which supplies sigma_x and sigma_y, is not scored'),
            velocity_statistics='U and R_ij of the test case; S and nu_t from the uniform member of the same pair in the test '
                                'realization (Calibration(run, uniform member).S, .nu_t), as the sweeps take them from the '
                                'uniform-heat-flux scalar of the same run',
            dissipation_rate=eps_sources,
            score_sample='kh2: the nine modulated cases (eight prescribed profiles, heated wall) of R2-R6, medians over the '
                         'five realizations; other_wavenumbers: every modulated case of the wavenumber sweep and of the dense '
                         'wall set')))

    m = lambda n, c, k: kh2[f'{n}|{c}'][k]['median']
    L = ['# Closure classes calibrated on uniform heating, tested under streamwise-periodic heating', '',
         'kh = 2, medians over R2-R6, band 5 <= y+ <= 60. Each cell: relative error (amplitude ratio, phase error in degrees).', '']
    for c, title in (('x', 'Streamwise flux'), ('y', 'Wall-normal flux')):
        L += [f'## {title}', '', '| case | ' + ' | '.join(CLOSURES) + ' |', '|---|' + '---|' * len(CLOSURES)]
        for n in C.MODULATED:
            L.append(f'| {n} | ' + ' | '.join(f"{m(n, cl, 'error_' + c):.2f} ({m(n, cl, 'amplitude_' + c):.2f}, {m(n, cl, 'phase_' + c):+.0f})" for cl in CLOSURES) + ' |')
        L.append('')
    L += ['## Temperature-variance production: band integral over DNS (relative L2 error of the profile)', '',
          '| case | ' + ' | '.join(CLOSURES) + ' |', '|---|' + '---|' * len(CLOSURES)]
    for n in C.MODULATED:
        L.append(f'| {n} | ' + ' | '.join(f"{m(n, cl, 'variance_production_ratio'):.2f} ({m(n, cl, 'variance_production_error'):.2f})" for cl in CLOSURES) + ' |')
    L += ['', '## Error budget of the relaxation closure: measured terms substituted one at a time', '',
          'Each cell: streamwise error (amplitude) / wall-normal error (amplitude).', '',
          '| case | ' + ' | '.join(BUDGET) + ' | sigma_x, sigma_y |', '|---|' + '---|' * (len(BUDGET) + 1)]
    for n in C.MODULATED:
        L.append(f'| {n} | ' + ' | '.join(f"{m(n, v, 'error_x'):.2f} ({m(n, v, 'amplitude_x'):.2f}) / {m(n, v, 'error_y'):.2f} ({m(n, v, 'amplitude_y'):.2f})" for v in BUDGET)
                 + f" | {m(n, 'sigma', 'sigma_x'):.2f}, {m(n, 'sigma', 'sigma_y'):.2f} |")
    L += ['', '## Against the heating wavenumber: relative error, streamwise / wall-normal', '',
          '| case | kh | ' + ' | '.join(CLOSURES) + ' |', '|---|---|' + '---|' * len(CLOSURES)]
    names = sorted({k.split('|')[0] for k in other}, key=lambda n: (n.split(':')[0], n.split(':')[1].rstrip('0123456789p._'), other[f'{n}|REL']['kh']))
    for n in names:
        L.append(f"| {n} | {other[f'{n}|REL']['kh']} | " + ' | '.join(f"{other[f'{n}|{cl}']['error_x']:.2f} / {other[f'{n}|{cl}']['error_y']:.2f}" for cl in CLOSURES) + ' |')
    L += ['', 'Variance production over DNS against the heating wavenumber', '',
          '| case | kh | ' + ' | '.join(CLOSURES) + ' |', '|---|---|' + '---|' * len(CLOSURES)]
    for n in names:
        L.append(f"| {n} | {other[f'{n}|REL']['kh']} | " + ' | '.join(f"{other[f'{n}|{cl}']['variance_production_ratio']:.2f}" for cl in CLOSURES) + ' |')
    L += ['', 'Error budget against the heating wavenumber: streamwise / wall-normal error', '',
          '| case | kh | ' + ' | '.join(BUDGET) + ' |', '|---|---|' + '---|' * len(BUDGET)]
    for n in names:
        L.append(f"| {n} | {other[f'{n}|REL']['kh']} | " + ' | '.join(f"{other[f'{n}|{v}']['error_x']:.2f} / {other[f'{n}|{v}']['error_y']:.2f}" for v in BUDGET) + ' |')
    text = '\n'.join(L) + '\n'
    if legacy_out is not None:
        (Path(legacy_out) / 'closure_classes.md').write_text(text)
    print(text)
    m7 = lambda n, c, k: kh2_all[f'{n}|{c}'][k]['median']
    L7 = ['# Closure classes at kh = 2 including relaxation with two rate constants (REL-CONST)', '',
          'kh = 2, medians over R2-R6, band 5 <= y+ <= 60. Legacy classes as in results/closure_classes.md '
          '(unchanged; src/closure_regression.py). Each cell: relative error (amplitude ratio).', '']
    for c, title in (('x', 'Streamwise flux'), ('y', 'Wall-normal flux')):
        L7 += [f'## {title}', '', '| case | ' + ' | '.join(EXTENDED_CLASSES) + ' |', '|---|' + '---|' * len(EXTENDED_CLASSES)]
        for n in C.MODULATED:
            L7.append(f'| {n} | ' + ' | '.join(f"{m7(n, cl, 'error_' + c):.3f} ({m7(n, cl, 'amplitude_' + c):.2f})" for cl in EXTENDED_CLASSES) + ' |')
        L7.append('')
    L7 += ['## Temperature-variance production: band integral over DNS', '', '| case | ' + ' | '.join(EXTENDED_CLASSES) + ' |',
           '|---|' + '---|' * len(EXTENDED_CLASSES)]
    for n in C.MODULATED:
        L7.append(f'| {n} | ' + ' | '.join(f"{m7(n, cl, 'variance_production_ratio'):.2f}" for cl in EXTENDED_CLASSES) + ' |')
    (EXTENDED_OUT / 'closure_classes_extended.md').write_text('\n'.join(L7) + '\n')


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument('--legacy-out', default=C.OUT, type=Path, help='directory for the baseline tables')
    main(ap.parse_args().legacy_out)
