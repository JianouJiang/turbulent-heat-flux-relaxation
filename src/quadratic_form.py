"""The algebraic flux of Abe & Suga (2001), built on quadratic products of the Reynolds stresses, as a closure class
(QUAD) beside those of closure_classes.py and of the scores of the recorded predictions.

Form (Abe & Suga 2001, eq. 19, with their time scale tau = k/eps):
    <u_i theta> = -C tau (<u_i u_k><u_k u_j>/k) d_j T = -(C/eps) (R R)_ij d_j T,
evaluated on complex streamwise amplitudes of exp(ikx), so that d_x T = ik T. In a channel the streamwise flux of
uniform heating is -(C/eps) <uv>(<uu> + <vv>) dT/dy, a flux on <uu> with a time scale proportional to <uu>/eps.

1. One coefficient per run, fitted by least squares to both components of the uniform-heat-flux scalar of the same
   run (F1_A) over the band 5 <= y+ <= 60 (cell-width weights), with the run's own dissipation rate:
       C = (<a_x, q_x> + <a_y, q_y>) / (<a_x, a_x> + <a_y, a_y>),   a_i = the form with C = 1.
   The fits to one component only are reported beside it. The relative profile error on that scalar is the
   uniform-heating control, written beside the same control of the a-priori closures of predictions.py
   (`predictions.apriori` applied to the uniform-heat-flux scalar itself) and checked against the values recorded in
   the prediction file of the run.
2. Every modulated case of the two long runs (Re_tau = 180: long_waves; Re_tau = 395: re_tau_395_blocks_1_16, the
   first 36 h/u_tau, and re_tau_395, the full 72 h/u_tau), given the case's mean temperature and the velocity
   statistics of the run, exactly as prediction_scores.py evaluates the other closures: relative profile error of
   each flux over the band, band amplitude ratio ||q_model||/||q_DNS|| and phase arg sum w conj(q_DNS) q_model
   (positive: the model leads the DNS). For each case the errors of the two-constant relaxation closure (REL-CONST),
   of the relaxation closure without advection (ALG) and of gradient diffusion with C_theta = 0.3 (GGDH-PUB) are
   copied from prediction_scores_<run>.json for comparison.
3. The coefficient of the form measured in the twelve uniformly heated public databases of rate_laws_and_prediction.py
   (Kawamura 180-1020, Hoyas group 500-5000, Sapienza 550-4000), from each flux:
   C_x = -<u theta> eps / [<uv>(<uu> + <vv>) dT/dy] and C_y = -<v theta> eps / [(<uv>^2 + <vv>^2) dT/dy], at
   y+ = 5, 10, 15, 20, 30, 40, 60, with their spread between databases at one height and their variation across
   heights, beside c_x = r_x <uu>/eps of stress_budget_similarity.py.

Outputs: results/quadratic_form.{json,md}.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402

RUNS = ('long_waves', 're_tau_395_blocks_1_16', 're_tau_395')
HEIGHTS = (5, 10, 15, 20, 30, 40, 60)
COPIED = (('const_x', 'REL-CONST|error_x'), ('const_y', 'REL-CONST|error_y'), ('alg_x', 'ALG|error_x'), ('ggdh_x', 'GGDH-PUB|error_x'))


def basis(run, f, eps):
    """The quadratic form with C = 1, both components, complex amplitudes."""
    k, R = f['k'], f['R']
    T = f['T'].astype(complex); Tp = C.gradient(T, run.y)
    R2 = np.einsum('ikn,kjn->ijn', R, R)
    ax = -(R2[0, 0] * 1j * k * T + R2[0, 1] * Tp) / eps
    ay = -(R2[1, 0] * 1j * k * T + R2[1, 1] * Tp) / eps
    return ax, ay


def run_scores(tag):
    run = C.Run(C.RUNS / tag); cases = run.cases()
    fu = cases['F1_A']; eps, eps_source = C.epsilon_of(run, fu)
    w = run.band(); idx = w > 0; ww = w[idx]
    ax, ay = basis(run, fu, eps); qx, qy = fu['q'][0], fu['q'][1]
    num = C.inner(ww, ax[idx], qx[idx]) + C.inner(ww, ay[idx], qy[idx])
    den = C.inner(ww, ax[idx], ax[idx]) + C.inner(ww, ay[idx], ay[idx])
    coef = num / den
    coef_x = C.inner(ww, ax[idx], qx[idx]) / C.inner(ww, ax[idx], ax[idx])
    coef_y = C.inner(ww, ay[idx], qy[idx]) / C.inner(ww, ay[idx], ay[idx])
    uniform_error = [C.rel(ww, coef * ax[idx], qx[idx]), C.rel(ww, coef * ay[idx], qy[idx])]
    # the uniform-heating control on one metric for every closure of the comparison: the same a-priori closures as
    # the recorded predictions (predictions.apriori) applied to the uniform-heat-flux scalar itself
    from closure_classes import Calibration
    from predictions import ConstantCalibration, apriori, inputs
    cal = Calibration(run, fu); const = ConstantCalibration(cal, fu['R'], eps)
    control = dict(QUAD=dict(amplitude_x=float(C.norm(ww, coef * ax[idx]) / C.norm(ww, qx[idx])),
                             amplitude_y=float(C.norm(ww, coef * ay[idx]) / C.norm(ww, qy[idx])),
                             error_x=uniform_error[0], error_y=uniform_error[1]))
    for lab, (px, py) in apriori(run, inputs(fu), fu, cal, const, eps).items():
        control[lab] = dict(amplitude_x=float(C.norm(ww, px[idx]) / C.norm(ww, qx[idx])), amplitude_y=float(C.norm(ww, py[idx]) / C.norm(ww, qy[idx])),
                            error_x=C.rel(ww, px[idx], qx[idx]), error_y=C.rel(ww, py[idx], qy[idx]))
    recorded = json.loads((C.RECORDED / f'predictions_{tag}.json').read_text())['uniform_members'].get('F1_A', {})
    control_check = {f'{lab}|error_{c}': abs(control[lab][f'error_{c}'] - recorded[f'{lab}|error_{c}'])
                     for lab in control if lab != 'QUAD' for c in 'xy' if f'{lab}|error_{c}' in recorded}
    scores = json.loads((C.OUT / f'prediction_scores_{tag}.json').read_text())['cases']
    rows = {}
    for n in scores:                                   # the order of the score file: family, then wavenumber
        f = cases[n]
        bx, by = basis(run, f, eps)
        px, py = coef * bx, coef * by
        mx, my = f['q'][0], f['q'][1]
        row = dict(kh=f['k'], x=C.rel(ww, px[idx], mx[idx]), y=C.rel(ww, py[idx], my[idx]),
                   amp_x=float(C.norm(ww, px[idx]) / C.norm(ww, mx[idx])), phase_x=C.phase(ww, px[idx], mx[idx]))
        for key, src in COPIED:
            row[key] = scores[n][src]
        row.update(amp_y=float(C.norm(ww, py[idx]) / C.norm(ww, my[idx])), phase_y=C.phase(ww, py[idx], my[idx]),
                   wavelength_plus=float(2 * np.pi / f['k'] * run.re), family=scores[n]['family'],
                   rel_const_amplitude_x=scores[n]['REL-CONST|amplitude_x'], rel_const_phase_x=scores[n]['REL-CONST|phase_x'])
        rows[n] = row
    return dict(coefficient=coef, coefficient_x_only=coef_x, coefficient_y_only=coef_y, uniform_error=uniform_error,
                cases=rows, Re_tau=run.re, dissipation_source=eps_source, uniform_control=control,
                uniform_control_against_recorded_predictions=control_check)


def database_coefficients():
    D = DB.load_all()
    table = {}
    for name, d in D.items():
        y = d['y']; Tp = np.gradient(d['T'], y)
        with np.errstate(divide='ignore', invalid='ignore'):
            cxq = -d['qx'] * d['eps'] / (d['uv'] * (d['uu'] + d['vv']) * Tp)
            cyq = -d['qy'] * d['eps'] / ((d['uv'] ** 2 + d['vv'] ** 2) * Tp)
        table[name] = dict(Re_tau=d['re'], source=d['source'], eps_source=d['eps_source'],
                           from_streamwise={str(p): float(np.interp(p, y, cxq)) for p in HEIGHTS},
                           from_wall_normal={str(p): float(np.interp(p, y, cyq)) for p in HEIGHTS})
    def at(key, p):
        return [table[n][key][str(p)] for n in table]
    per_height = {}
    for key in ('from_streamwise', 'from_wall_normal'):
        per_height[key] = {str(p): dict(min=min(at(key, p)), max=max(at(key, p)), spread=max(at(key, p)) / min(at(key, p)) - 1) for p in HEIGHTS}
    def factor(key, lo, hi):
        v = [x for p in HEIGHTS if lo <= p <= hi for x in at(key, p)]
        return dict(min=min(v), max=max(v), factor=max(v) / min(v))
    similarity = json.loads((C.OUT / 'stress_budget_similarity.json').read_text())
    cx = similarity['tables']['c_x']
    cx_vals = [v for row in cx.values() for p, v in zip(similarity['points'], row) if v is not None and 5 <= p <= 30]
    summary = dict(streamwise_5_30=factor('from_streamwise', 5, 30), streamwise_10_60=factor('from_streamwise', 10, 60),
                   wall_normal_10_30=factor('from_wall_normal', 10, 30), wall_normal_10_60=factor('from_wall_normal', 10, 60),
                   largest_spread_between_databases_streamwise=max(v['spread'] for p, v in per_height['from_streamwise'].items() if 10 <= float(p) <= 60),
                   largest_spread_between_databases_wall_normal=max(v['spread'] for p, v in per_height['from_wall_normal'].items() if 10 <= float(p) <= 30),
                   c_x_stress_budget_similarity_5_30=dict(min=min(cx_vals), max=max(cx_vals), factor=max(cx_vals) / min(cx_vals)) if cx_vals else None)
    return dict(heights=list(HEIGHTS), databases=table, per_height=per_height, summary=summary)


def main():
    out = dict(definition=__doc__, runs={tag: run_scores(tag) for tag in RUNS}, databases=database_coefficients())
    C.dump(C.OUT / 'quadratic_form.json', out)
    L = ['# The quadratic algebraic form of Abe & Suga (2001) as a closure class', '']
    for tag, r in out['runs'].items():
        L += [f"## {tag} (Re_tau = {r['Re_tau']:.0f}): C = {r['coefficient']:.4f} (streamwise only {r['coefficient_x_only']:.4f}, "
              f"wall-normal only {r['coefficient_y_only']:.4f}); error on the uniform-heat-flux scalar {r['uniform_error'][0]:.3f} / {r['uniform_error'][1]:.3f}", '',
              '| case | kh | wavelength+ | amplitude x | phase x (deg) | error x | error y | two-constant relaxation: amplitude x, error x |', '|---|---|---|---|---|---|---|---|']
        for n, c in r['cases'].items():
            L.append(f"| {n} | {c['kh']} | {c['wavelength_plus']:.0f} | {c['amp_x']:.3f} | {c['phase_x']:+.1f} | {c['x']:.3f} | {c['y']:.3f} | "
                     f"{c['rel_const_amplitude_x']:.3f}, {c['const_x']:.3f} |")
        L.append('')
    db = out['databases']
    L += ['## Coefficient of the form in the twelve databases (min-max over databases at each height)', '',
          '| y+ | from <u theta> | from <v theta> |', '|---|---|---|']
    for p in db['heights']:
        a, b = db['per_height']['from_streamwise'][str(p)], db['per_height']['from_wall_normal'][str(p)]
        L.append(f"| {p} | {a['min']:.2f}-{a['max']:.2f} | {b['min']:.2f}-{b['max']:.2f} |")
    s = db['summary']
    L += ['', f"Over 5 <= y+ <= 30 the coefficient from <u theta> varies by a factor {s['streamwise_5_30']['factor']:.2f} "
          f"({s['streamwise_5_30']['min']:.2f}-{s['streamwise_5_30']['max']:.2f}); over 10 <= y+ <= 60 by {s['streamwise_10_60']['factor']:.2f}. "
          + (f"c_x of stress_budget_similarity.json over 5 <= y+ <= 30: factor {s['c_x_stress_budget_similarity_5_30']['factor']:.3f}." if s['c_x_stress_budget_similarity_5_30'] else ''), '']
    text = '\n'.join(L) + '\n'
    (C.OUT / 'quadratic_form.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
