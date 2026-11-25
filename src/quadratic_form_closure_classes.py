"""The quadratic algebraic form of Abe & Suga (2001) scored on the cases of closure_classes.py (the eight prescribed
profiles and the heated wall modulated at kh = 2, tested on realizations R2-R6), beside the eight classes scored
there; quadratic_form.py scores the same form on the two long runs.

Form and coefficient as in quadratic_form.py (`quadratic_form.basis`, used unchanged):
    <u_i theta> = -C (R R)_ij d_j T / eps   on complex streamwise amplitudes of exp(ikx), d_x T = ik T,
with one real coefficient C per realization, fitted by least squares to both components of that realization's
uniform-heat-flux scalar F1_A over the lower-wall band 5 <= y+ <= 60 with cell-width weights (`Run.band`):
    C = (<a_x, q_x> + <a_y, q_y>) / (<a_x, a_x> + <a_y, a_y>),  a_i the form with C = 1.
Inputs of the form for every case: the Reynolds stresses R of the realization (the velocity statistics shared by every
scalar of that velocity field), the mean temperature T of the modulated case (closure_classes.py gives every closure
the mean temperature of the case), and the dissipation rate of k returned by `channel_moments.epsilon_of`: the six
realizations did not accumulate it, so it is the profile of Lee & Moser (2015) at Re_tau = 180 interpolated in wall
units, the input closure_classes.py uses for every class that needs eps.
Information used by each coefficient: only the uniform-heat-flux scalar F1_A of its own realization; no modulated
scalar, no uniform member of a pair and no other realization enters it. The other classes are calibrated on the
uniform member of the same pair (relaxation with the rates of the uniform member, the same without advection,
calibrated gradient diffusion and eddy diffusivity), on F1_A of R1 (relaxation with the conventional rate profiles,
and with 2.3 eps/<uu>), or not at all (gradient diffusion with C_theta = 0.3, eddy diffusivity with Pr_t = 0.85).
Scores: `closure_classes.score` (used unchanged) over the same band: relative profile error, amplitude ratio and
phase of each flux, and the ratio and relative profile error of the streamwise-constant temperature-variance
production -1/2 Re[q_j conj(d_j T)]. Median, min and max over R2-R6 (n = 5), as in closure_classes.py. R1 is not a
test realization there (it calibrates two of the classes); its row is written and flagged, and not counted.
Sensitivity: the coefficient of R1 held for R2-R6 (as for the classes calibrated on R1) is also scored.
Ranking: on each case and metric the position of the quadratic form among the nine classes (1 = smallest error, or
variance-production ratio closest to one in |ratio - 1|), from the medians of closure_classes.json.
Check first: the scorer of closure_classes.py applied to the form on one case of the long-wave run reproduces the
coefficient of quadratic_form.json and its flux errors, amplitude and phase (largest absolute difference written).
Outputs: results/quadratic_form_closure_classes.{json,md}. Reads the moments, quadratic_form.json and
closure_classes.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from quadratic_form import basis  # noqa: E402
from closure_classes import CLOSURES as CLASSES_CLOSURES, score  # noqa: E402

CASES = C.MODULATED                     # dev1 ... dev8, wall_dev at kh = 2
KEYS = ('error_x', 'error_y', 'amplitude_x', 'amplitude_y', 'phase_x', 'phase_y', 'variance_production_ratio',
        'variance_production_error')
CHECK_RUN, CHECK_CASE = 'long_waves', 'dev1_k1'


def fit(run, fu, eps):
    """The joint least-squares coefficient of quadratic_form.py on both components of the uniform-heat-flux scalar."""
    w = run.band(); idx = w > 0; ww = w[idx]
    ax, ay = basis(run, fu, eps); qx, qy = fu['q'][0], fu['q'][1]
    num = C.inner(ww, ax[idx], qx[idx]) + C.inner(ww, ay[idx], qy[idx])
    den = C.inner(ww, ax[idx], ax[idx]) + C.inner(ww, ay[idx], ay[idx])
    coef = num / den
    return coef, [C.rel(ww, coef * ax[idx], qx[idx]), C.rel(ww, coef * ay[idx], qy[idx])]


def reproduce_quadratic_form():
    """The scorer of closure_classes.py on the form, one case of the long-wave run, against quadratic_form.json."""
    quadratic = json.loads((C.OUT / 'quadratic_form.json').read_text())['runs'][CHECK_RUN]
    run = C.Run(C.RUNS / CHECK_RUN); cases = run.cases(keys=['F1_A', CHECK_CASE])
    fu, f = cases['F1_A'], cases[CHECK_CASE]
    eps, source = C.epsilon_of(run, fu)
    coef, uerr = fit(run, fu, eps)
    bx, by = basis(run, f, eps)
    s = score(run, f, coef * bx, coef * by, run.band())
    ref = quadratic['cases'][CHECK_CASE]
    pairs = dict(coefficient=(coef, quadratic['coefficient']), uniform_error_x=(uerr[0], quadratic['uniform_error'][0]),
                 uniform_error_y=(uerr[1], quadratic['uniform_error'][1]), error_x=(s['error_x'], ref['x']),
                 error_y=(s['error_y'], ref['y']), amplitude_x=(s['amplitude_x'], ref['amp_x']),
                 phase_x=(s['phase_x'], ref['phase_x']), amplitude_y=(s['amplitude_y'], ref['amp_y']),
                 phase_y=(s['phase_y'], ref['phase_y']))
    diff = {k: abs(a - b) for k, (a, b) in pairs.items()}
    return dict(run=CHECK_RUN, case=CHECK_CASE, dissipation_source=source,
                values={k: dict(here=a, quadratic_form=b) for k, (a, b) in pairs.items()},
                largest_absolute_difference=max(diff.values()), at=max(diff, key=diff.get))


def main():
    check = reproduce_quadratic_form()
    assert check['largest_absolute_difference'] < 1e-12, check
    coefficients, per, per_r1cal, rows = {}, {}, {}, {}
    coef_r1 = None
    for label, run in C.realizations():                       # one realization at a time
        cases = run.cases(keys=list(CASES) + ['F1_A'])
        fu = cases['F1_A']
        eps_u, source = C.epsilon_of(run, fu)
        coef, uerr = fit(run, fu, eps_u)
        coefficients[label] = dict(coefficient=coef, uniform_error_x=uerr[0], uniform_error_y=uerr[1],
                                   dissipation_source=source, fitted_on=f'{label}: F1_A (uniform heat flux), both components, 5 <= y+ <= 60')
        if label == 'R1':
            coef_r1 = coef
        w = run.band()
        rows[label] = {}
        for name in CASES:
            f = cases[name]
            eps, _ = C.epsilon_of(run, f)
            bx, by = basis(run, f, eps)
            s = score(run, f, coef * bx, coef * by, w)
            rows[label][name] = s
            if label != 'R1':
                per.setdefault(name, []).append(s)
                per_r1cal.setdefault(name, []).append(score(run, f, coef_r1 * bx, coef_r1 * by, w))
        del cases
    kh2 = {name: {k: C.summarize([r[k] for r in lst]) for k in KEYS} for name, lst in per.items()}
    kh2_r1 = {name: {k: C.summarize([r[k] for r in lst]) for k in KEYS} for name, lst in per_r1cal.items()}
    sens = max(abs(kh2[n][k]['median'] - kh2_r1[n][k]['median']) / max(abs(kh2[n][k]['median']), 1e-30)
               for n in CASES for k in ('error_x', 'error_y', 'variance_production_ratio'))

    # ranking among the nine classes on the medians of closure_classes.json
    classes = json.loads((C.OUT / 'closure_classes.json').read_text())['kh2']
    metric = dict(error_x=lambda v: v, error_y=lambda v: v, variance_production_ratio=lambda v: abs(v - 1.0))
    ranking, better_than = {}, {}
    for name in CASES:
        ranking[name], better_than[name] = {}, {}
        for key, dev in metric.items():
            mine = dev(kh2[name][key]['median'])
            others = {cl: dev(classes[f'{name}|{cl}'][key]['median']) for cl in CLASSES_CLOSURES}
            beaten = sorted(cl for cl, v in others.items() if mine < v)
            ranking[name][key] = 1 + sum(v < mine for v in others.values())
            better_than[name][key] = beaten
    prof = [n for n in CASES if n != 'wall_dev']
    rng = lambda key, names: [min(kh2[n][key]['median'] for n in names), max(kh2[n][key]['median'] for n in names)]
    a4rng = lambda cl, key, names: [min(classes[f'{n}|{cl}'][key]['median'] for n in names), max(classes[f'{n}|{cl}'][key]['median'] for n in names)]
    summary = dict(
        n_test_realizations=5, test_realizations=['R2', 'R3', 'R4', 'R5', 'R6'],
        coefficient_range_R1_R6=[min(c['coefficient'] for c in coefficients.values()), max(c['coefficient'] for c in coefficients.values())],
        coefficient_range_R2_R6=[min(coefficients[l]['coefficient'] for l in ('R2', 'R3', 'R4', 'R5', 'R6')),
                                 max(coefficients[l]['coefficient'] for l in ('R2', 'R3', 'R4', 'R5', 'R6'))],
        uniform_error_x_R2_R6=[min(coefficients[l]['uniform_error_x'] for l in ('R2', 'R3', 'R4', 'R5', 'R6')),
                               max(coefficients[l]['uniform_error_x'] for l in ('R2', 'R3', 'R4', 'R5', 'R6'))],
        uniform_error_y_R2_R6=[min(coefficients[l]['uniform_error_y'] for l in ('R2', 'R3', 'R4', 'R5', 'R6')),
                               max(coefficients[l]['uniform_error_y'] for l in ('R2', 'R3', 'R4', 'R5', 'R6'))],
        profiles=dict(error_x=rng('error_x', prof), error_y=rng('error_y', prof), amplitude_x=rng('amplitude_x', prof),
                      phase_x=rng('phase_x', prof), variance_production_ratio=rng('variance_production_ratio', prof)),
        wall=dict(error_x=kh2['wall_dev']['error_x']['median'], error_y=kh2['wall_dev']['error_y']['median'],
                  amplitude_x=kh2['wall_dev']['amplitude_x']['median'], phase_x=kh2['wall_dev']['phase_x']['median'],
                  variance_production_ratio=kh2['wall_dev']['variance_production_ratio']['median']),
        all_nine=dict(error_x=rng('error_x', CASES), error_y=rng('error_y', CASES),
                      variance_production_ratio=rng('variance_production_ratio', CASES)),
        closure_classes_profiles={cl: dict(error_x=a4rng(cl, 'error_x', prof), error_y=a4rng(cl, 'error_y', prof),
                              variance_production_ratio=a4rng(cl, 'variance_production_ratio', prof)) for cl in CLASSES_CLOSURES},
        closure_classes_wall={cl: dict(error_x=classes[f'wall_dev|{cl}']['error_x']['median'], error_y=classes[f'wall_dev|{cl}']['error_y']['median'],
                          variance_production_ratio=classes[f'wall_dev|{cl}']['variance_production_ratio']['median']) for cl in CLASSES_CLOSURES},
        rank_range=dict({key: [min(ranking[n][key] for n in CASES), max(ranking[n][key] for n in CASES)] for key in metric}),
        cases_where_quad_beats={key: {n: better_than[n][key] for n in CASES if better_than[n][key]} for key in metric},
        largest_relative_change_when_R1_coefficient_is_held=sens)
    out = dict(definition=__doc__, check_against_quadratic_form=check, band='lower wall, 5 <= y+ <= 60, cell-width weights (Run.band)',
               dissipation_input='channel_moments.epsilon_of: Lee & Moser (2015) Re_tau = 180 in wall units (no own eps in R1-R6)',
               exposure='each coefficient: the uniform-heat-flux scalar F1_A of its own realization, both components; nothing modulated',
               coefficients=coefficients, kh2=kh2, kh2_R1_coefficient_held=kh2_r1, per_realization=rows,
               ranking_among_nine_classes=ranking, classes_beaten=better_than, summary=summary)
    C.dump(C.OUT / 'quadratic_form_closure_classes.json', out)

    f2 = lambda s: f"{s['median']:.2f} [{s['min']:.2f}, {s['max']:.2f}]"
    L = ['# The quadratic algebraic form of Abe & Suga (2001) on the cases of closure_classes.py (kh = 2, Re_tau = 180)', '',
         'Written by `python3 src/quadratic_form_closure_classes.py`. One coefficient per realization, least squares on both '
         'components of its uniform-heat-flux scalar F1_A over 5 <= y+ <= 60; mean temperature of each modulated case; '
         'Reynolds stresses of the realization; dissipation rate of Lee & Moser (2015) at Re_tau = 180. Scored with the '
         'scorer of closure_classes.py; median [min, max] over R2-R6.', '',
         f"Check against quadratic_form.json ({check['run']}, {check['case']}): largest absolute difference {check['largest_absolute_difference']:.1e} "
         f"({check['at']}).", '',
         '| realization | C | error on F1_A, streamwise | wall-normal |', '|---|---|---|---|']
    for label, c in coefficients.items():
        L.append(f"| {label}{' (not a test realization)' if label == 'R1' else ''} | {c['coefficient']:.4f} | {c['uniform_error_x']:.3f} | {c['uniform_error_y']:.3f} |")
    L += ['', '| case | streamwise error | wall-normal error | streamwise amplitude | streamwise phase (deg) | variance production over DNS | rank x / y / production among nine |',
          '|---|---|---|---|---|---|---|']
    for n in CASES:
        s = kh2[n]
        L.append(f"| {n} | {f2(s['error_x'])} | {f2(s['error_y'])} | {f2(s['amplitude_x'])} | {s['phase_x']['median']:+.1f} | "
                 f"{f2(s['variance_production_ratio'])} | {ranking[n]['error_x']} / {ranking[n]['error_y']} / {ranking[n]['variance_production_ratio']} |")
    L += ['', 'Classes the quadratic form beats (medians of closure_classes.json), by case:', '']
    for key in metric:
        items = [f"{n}: {', '.join(better_than[n][key])}" for n in CASES if better_than[n][key]]
        L.append(f"- {key}: " + ('; '.join(items) if items else 'none'))
    L += ['', f"Holding the coefficient of R1 for R2-R6 changes a median by at most {100 * sens:.2f}% (relative).", '']
    text = '\n'.join(L) + '\n'
    (C.OUT / 'quadratic_form_closure_classes.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
