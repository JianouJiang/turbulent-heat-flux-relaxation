"""Local two-term models of the streamwise removal term with three time scales, calibrated under uniform heating.

The removal term of the streamwise flux is D = -<theta d_x p> - eps_x (pressure-force form, `channel_moments.removal`)
or Pi_x - eps_x (scrambling form). Three local models, linear in the measured flux q_x and in the shear production
p_S = -q_y dU/dy, follow the slow/rapid structure of the usual pressure closures of the scalar flux:

    mechanical time scale:  D = -a(y) q_x - c(y) p_S
    mixed time scale:       D = -b(y) (eps_theta/k_theta)^(1/2) q_x - c(y) p_S
    thermal time scale:     D = -b(y) (eps_theta/k_theta) q_x - c(y) p_S

with eps_theta/k_theta the ratio of the dissipation to the variance of each case's own scalar (`Run.cases(extras=True)`,
thermal_rate). Because dU/dy is common to every case of one velocity field, the c(y) term also absorbs any slow part
proportional to q_y, so the mechanical model is the general local linear model with coefficients that depend on the
wall distance only; the velocity time scale k/eps is common to every case too and is absorbed into b(y). The
coefficients are fitted height by height, by least squares, on the eight uniform members of the prescribed-profile
pairs of realization R1 (the calibration realization) over the band 5 <= y+ <= 60 of the lower wall, and evaluated
with the DNS inputs on every case of R1-R6; the uniform member of the heated-wall pair is in no calibration set.

Written for every case, both forms (keys 'P', force form; 'R', scrambling form) and each model: relL2, the relative
error ||D_model - D||_w/||D||_w over the band (cell-width weights, `Run.band`); and, as summaries over the five
realizations R2-R6 that were not used for calibration ('heldout') and over all six ('all'), [min, median, max].
Output: results/removal_time_scales.json. The Supplemental Material prints the medians of relL2 over R2-R6 for the
force form (src/tables/supplement_tables.py, Sec. S7).
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402

TRAIN = 1                                          # realization R1 calibrates
FORMS = ('R', 'P')
MODELS = ('fixed', 'mixed', 'thermal')             # mechanical, mixed and thermal time scale
NAMES = C.UNIFORM + C.MODULATED


def case_fields(run):
    out = {}
    for name, f in run.cases(keys=list(NAMES), extras=True).items():
        if name not in NAMES:
            continue
        P = f['pressure']
        minus_eps = -f['epsilon'][0]
        out[name] = dict(q_x=f['q'][0], p_s=f['p_s'], thermal_rate=f['thermal_rate'],
                         drain=dict(R=sum(P[n]['Pi'][0] for n in 'vwh') + minus_eps,
                                    P=sum(P[n]['force'][0] for n in 'vwh') + minus_eps))
    return out


def regressor(f, model):
    scale = dict(fixed=1.0, mixed=np.sqrt(f['thermal_rate']), thermal=f['thermal_rate'])[model]
    return scale * f['q_x']


def calibrate(fields, idx, form, model):
    names = [f'ref{m}' for m in C.PROFILES]
    coef = np.empty((2, len(idx)))
    for c, i in enumerate(idx):
        X = np.array([[-regressor(fields[n], model)[i].real, -fields[n]['p_s'][i].real] for n in names])
        y = np.array([fields[n]['drain'][form][i].real for n in names])
        coef[:, c] = np.linalg.lstsq(X, y, rcond=None)[0]
    return coef


def predict(f, idx, coef, model):
    return -coef[0] * regressor(f, model)[idx] - coef[1] * f['p_s'][idx]


def stats(values):
    v = [x for x in values if x is not None and np.isfinite(x)]
    return [float(min(v)), float(np.median(v)), float(max(v))] if v else None


def main():
    runs = {label: (run, case_fields(run)) for label, run in C.realizations()}
    train_run, train_fields = runs[f'R{TRAIN}']
    w_full = train_run.band()
    idx = np.where(w_full > 0)[0]
    coefficients = {form: {model: calibrate(train_fields, idx, form, model) for model in MODELS} for form in FORMS}
    rows = []
    for label, (run, fields) in runs.items():
        if not np.allclose(run.band(), w_full) or not np.allclose(run.yp, train_run.yp):
            raise ValueError('realizations do not share the grid and band weights')
        w = w_full[idx]
        for name in NAMES:
            f = fields[name]
            for form in FORMS:
                drain = f['drain'][form][idx]
                row = dict(realization=label, heldout=label != f'R{TRAIN}', case=name, k=float(run.k.get(name, 0.0)), form=form)
                for model in MODELS:
                    pred = predict(f, idx, coefficients[form][model], model)
                    row[f'relL2_{model}'] = float(np.sqrt(np.sum(w * np.abs(pred - drain) ** 2) / np.sum(w * np.abs(drain) ** 2)))
                rows.append(row)
    summary = {}
    for group, keep in (('all', lambda r: True), ('heldout', lambda r: r['heldout'])):
        summary[group] = {form: {name: {f'relL2_{model}': stats([r[f'relL2_{model}'] for r in rows
                                                                  if keep(r) and r['case'] == name and r['form'] == form])
                                        for model in MODELS} for name in NAMES} for form in FORMS}
    out = dict(definition=__doc__, band='lower wall, 5 <= y+ <= 60, cell-width weights (Run.band)',
               calibration_realization=f'R{TRAIN}', calibration_cases=[f'ref{m}' for m in C.PROFILES],
               heldout_realizations=[r for r in runs if r != f'R{TRAIN}'],
               models=dict(fixed='D = -a(y) q_x - c(y) p_S', mixed='D = -b(y) (eps_theta/k_theta)^(1/2) q_x - c(y) p_S',
                           thermal='D = -b(y) (eps_theta/k_theta) q_x - c(y) p_S'),
               forms=dict(R='Pi_x - eps_x', P='-<theta d_x p> - eps_x'),
               coefficients={form: dict(y_plus=train_run.yp[idx], **{model: dict(rate=c[0], rapid=c[1]) for model, c in d.items()})
                             for form, d in coefficients.items()},
               summary=summary, rows=rows)
    C.dump(C.OUT / 'removal_time_scales.json', out)
    print('relative error of the modelled removal term (force form), median over R2-R6: mechanical / mixed / thermal time scale')
    for name in NAMES:
        s = summary['heldout']['P'][name]
        print(f"  {name:8s} " + ' / '.join(f"{s[f'relL2_{m}'][1]:.3f}" for m in MODELS))


if __name__ == '__main__':
    main()
