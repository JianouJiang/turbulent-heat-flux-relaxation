"""What can a regression of the removal term identify, and from which data?

Local linear models of the removal term D_i of flux component i, fitted by real least squares at each height of the
band (complex samples give a real and an imaginary row):

  streamwise    ONE    D_x = -a q_x
                SUM    D_x = -b q_x - c p_S                      (two-term model fitted to the total removal term)
                SPLIT  rapid pressure = -c_r p_S,  remainder = -b_s q_x   (each part fitted to its own measurement)
  wall-normal   ONE    D_y = -a q_y
                SUM    D_y = -b q_y - d (S q_x)                  (the second row of a local 2x2 map)
                SPLIT  rapid pressure = -d_r (S q_x),  remainder = -b_s q_y

Calibration sets, all on realization R1:
  U  the eight uniform members of the prescribed-profile pairs;
  J  U plus the eight modulated members at kh = 2; when the test case is one of these profiles at kh = 2, that
     profile is left out of the calibration (both members).
Tests, never on calibration samples: the modulated members of R2-R6 at kh = 2; the wavenumber sweep at
kh = 0.5, 1, 4 (prescribed profiles m = 1, 6 and the heated wall); the heated wall at twelve wavenumbers. The heated
wall is in no calibration set.

Scores: (i) relative L2 error of the modelled removal term over 5 <= y+ <= 60; (ii) the flux obtained when the
modelled term replaces the measured one in the exact budget, everything else measured: relative error, amplitude,
phase.

Also: the collinearity of the two inputs at each height (correlation, condition number), the coefficient profiles
with their spread over calibration realizations and under block resampling, and the directly measured rapid
coefficient beside the one the SUM fit returns.
Outputs: results/calibration_identifiability.{json,md,npz}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from removal_relaxation import partner  # noqa: E402

MODELS = ('ONE', 'SUM', 'SPLIT')
SETS = ('U', 'J')
BOOT = 100


def fields(run, f, i):
    """Inputs and targets of component i on the full grid."""
    S = C.gradient(f['U'], run.y)
    p = C.removal_parts(f, i)
    D = C.removal(f, i)
    other = f['p_s'] if i == 0 else S * f['q'][0]          # second input: shear production, or S q_x
    return dict(q=f['q'][i], other=other, rapid=p['rapid'], rest=D - p['rapid'], D=D, k=f['k'], U=f['U'],
                closed=f['storage_advection'][i] - D)          # equals (ikU + r_c) q up to the storage term


def rows(samples, key, idx):
    """Stack real (and, for modulated samples, imaginary) rows of one field at the band points."""
    out = []
    for s in samples:
        v = s[key][idx]
        out.append(v.real)
        if s['k']:
            out.append(v.imag)
    return np.array(out)                                    # (nrow, nband)


def lstsq(cols, target):
    n = target.shape[1]
    coef = np.zeros((len(cols), n))
    for j in range(n):
        X = np.stack([c[:, j] for c in cols], axis=1)
        s = np.linalg.norm(X, axis=0); s[s == 0] = 1.0
        coef[:, j] = np.linalg.lstsq(X / s, target[:, j], rcond=None)[0] / s
    return coef


def calibrate(samples, idx):
    q, o = rows(samples, 'q', idx), rows(samples, 'other', idx)
    D, rapid, rest = rows(samples, 'D', idx), rows(samples, 'rapid', idx), rows(samples, 'rest', idx)
    b, c = lstsq([-q, -o], D)
    out = dict(ONE=dict(a=lstsq([-q], D)[0]), SUM=dict(b=b, c=c),
               SPLIT=dict(b=lstsq([-q], rest)[0], c=lstsq([-o], rapid)[0]))
    # collinearity of the two inputs over the calibration samples
    num = np.sum(q * o, axis=0); den = np.sqrt(np.sum(q * q, axis=0) * np.sum(o * o, axis=0))
    rho = num / np.where(den > 0, den, 1.0)
    out['collinearity'] = dict(correlation=rho, condition=np.sqrt((1 + np.abs(rho)) / np.maximum(1 - np.abs(rho), 1e-12)))
    return out


def predict_removal(model, coef, F, idx):
    q, o = F['q'][idx], F['other'][idx]
    if model == 'ONE':
        return -coef['a'] * q
    return -coef['b'] * q - coef['c'] * o


def predict_flux(model, coef, F, idx):
    """Flux when the modelled removal term closes the measured budget: (ikU + rate) q = closed - c * other."""
    adv = 1j * F['k'] * F['U'][idx]
    storage = (F['closed'] + F['D'])[idx] - adv * F['q'][idx]            # measured storage (and V-advection) term
    rhs = F['closed'][idx] - storage
    if model == 'ONE':
        return rhs / (adv + coef['a'])
    return (rhs - coef['c'] * F['other'][idx]) / (adv + coef['b'])


def score(model, coef, F, idx, w):
    Dm = predict_removal(model, coef, F, idx)
    qm = predict_flux(model, coef, F, idx)
    D, q = F['D'][idx], F['q'][idx]
    return dict(removal=C.rel(w, Dm, D), flux=C.rel(w, qm, q), amplitude=C.norm(w, qm) / C.norm(w, q),
                phase=C.phase(w, qm, q))


def calibration_samples(run, cases, i, kind, leave_out=None):
    names = [n for n in C.UNIFORM[:8] if leave_out is None or n != f'ref{leave_out}']
    if kind == 'J':
        names += [n for n in C.MODULATED[:8] if leave_out is None or n != f'dev{leave_out}']
    return [fields(run, cases[n], i) for n in names]


def profile_of(name):
    return int(name[3:].split('_')[0]) if name.startswith('dev') else None


def main():
    train = C.realization(C.REALIZATIONS[0]); tc = train.cases()
    wfull = train.band(); idx = np.where(wfull > 0)[0]; w = wfull[idx]
    yp = train.yp[idx]
    cal = {}                                               # (component, set, leave_out) -> coefficients
    for i in (0, 1):
        for kind in SETS:
            cal[(i, kind, None)] = calibrate(calibration_samples(train, tc, i, kind), idx)
            if kind == 'J':
                for m in C.PROFILES:
                    cal[(i, kind, m)] = calibrate(calibration_samples(train, tc, i, kind, m), idx)

    def coefficients(i, kind, name, same_wavenumber):
        m = profile_of(name)
        return cal[(i, kind, m if (kind == 'J' and same_wavenumber and m is not None) else None)]

    # ---- tests at kh = 2 on the realizations not used for calibration ----
    per = {}
    for number in C.REALIZATIONS[1:]:
        run = C.realization(number); cs = run.cases()
        for name in C.MODULATED + C.UNIFORM:
            for i, c in ((0, 'x'), (1, 'y')):
                F = fields(run, cs[name], i)
                for kind in SETS:
                    co = coefficients(i, kind, name if name in C.MODULATED else 'x', True)
                    for model in MODELS:
                        per.setdefault((name, c, kind, model), []).append(score(model, co[model], F, idx, w))
    kh2 = {'|'.join(key): {k: C.summarize([r[k] for r in lst]) for k in lst[0]} for key, lst in per.items()}

    # ---- tests at other wavenumbers ----
    other = {}
    for directory in ('wavenumber_sweep', 'wall_twelve_wavenumbers'):
        run = C.Run(C.DATA / directory); cs = run.cases()
        for name, f in cs.items():
            if not f['k']:
                continue
            for i, c in ((0, 'x'), (1, 'y')):
                F = fields(run, f, i)
                for kind in SETS:
                    co = coefficients(i, kind, name, abs(f['k'] - 2.0) < 1e-9)
                    for model in MODELS:
                        other[f'{directory}:{name}|{c}|{kind}|{model}'] = dict(kh=f['k'], **score(model, co[model], F, idx, w))

    # ---- coefficient profiles: spread over calibration realizations and under block resampling of R1 ----
    spread = {}
    for number in C.REALIZATIONS:
        run = C.realization(number); cs = run.cases()
        for i, c in ((0, 'x'), (1, 'y')):
            for kind in SETS:
                co = calibrate(calibration_samples(run, cs, i, kind), idx)
                for model in MODELS:
                    for key, v in co[model].items():
                        spread.setdefault(f'{c}|{kind}|{model}|{key}', []).append(v)
                for key, v in co['collinearity'].items():
                    spread.setdefault(f'{c}|{kind}|collinearity|{key}', []).append(v)
    rng = np.random.default_rng(20261123); boot = {}
    for _ in range(BOOT):
        cs = train.cases(C.block_weights(train, rng))
        for i, c in ((0, 'x'), (1, 'y')):
            for kind in SETS:
                co = calibrate(calibration_samples(train, cs, i, kind), idx)
                for model in MODELS:
                    for key, v in co[model].items():
                        boot.setdefault(f'{c}|{kind}|{model}|{key}', []).append(v)
    arrays = dict(y_plus=yp)
    for key, lst in spread.items():
        a = np.array(lst); arrays[key + '|median'] = np.median(a, 0); arrays[key + '|min'] = a.min(0); arrays[key + '|max'] = a.max(0)
    for key, lst in boot.items():
        a = np.array(lst); arrays[key + '|boot_lo'], arrays[key + '|boot_hi'] = np.percentile(a, [2.5, 97.5], axis=0)
    for (i, kind, m), co in cal.items():
        if m is None:
            for model in MODELS:
                for key, v in co[model].items():
                    arrays[f"{'xy'[i]}|{kind}|{model}|{key}|R1"] = v

    at = lambda a, v: float(np.interp(v, yp, a))
    coef_table = {}
    for c in ('x', 'y'):
        for kind in SETS:
            for model in MODELS:
                for key in cal[('xy'.index(c), kind, None)][model]:
                    coef_table[f'{c}|{kind}|{model}|{key}'] = {str(v): [at(arrays[f'{c}|{kind}|{model}|{key}|{s}'], v) for s in ('median', 'min', 'max')]
                                                              for v in (10, 20, 30, 40, 55)}
    neg = {key: float(np.mean(arrays[key + '|R1'] < 0)) for key in ('x|U|SUM|b', 'x|U|SUM|c', 'x|J|SUM|b', 'x|U|SPLIT|c', 'y|U|SUM|b', 'y|J|SUM|b')}
    colin = {f'{c}|{kind}': dict(correlation_min=float(np.abs(arrays[f'{c}|{kind}|collinearity|correlation|median']).min()),
                                 correlation_max=float(np.abs(arrays[f'{c}|{kind}|collinearity|correlation|median']).max()),
                                 condition_median=float(np.median(arrays[f'{c}|{kind}|collinearity|condition|median'])),
                                 condition_max=float(arrays[f'{c}|{kind}|collinearity|condition|median'].max()))
             for c in ('x', 'y') for kind in SETS}
    C.dump(C.OUT / 'calibration_identifiability.json', dict(definition=__doc__, kh2=kh2, other_wavenumbers=other, coefficients=coef_table,
                                               negative_fraction_of_band=neg, collinearity=colin))
    np.savez_compressed(C.OUT / 'calibration_identifiability.npz', **{k.replace('|', '__'): v for k, v in arrays.items()})

    # ---- report ----
    g = lambda name, c, kind, model, k='removal', d=2: C.fmt(kh2[f'{name}|{c}|{kind}|{model}'][k], d)
    med = lambda name, c, kind, model, k='removal': kh2[f'{name}|{c}|{kind}|{model}'][k]['median']
    L = ['# What a regression of the removal term can identify, and from which data', '',
         'Calibration on R1; tests on R2-R6 (median [range]); band 5 <= y+ <= 60; errors are relative L2 errors.',
         'U: eight uniform scalars. J: uniform plus modulated at kh = 2, the tested profile left out.', '']
    for c, title in (('x', 'Streamwise'), ('y', 'Wall-normal')):
        L += [f'## {title} removal term at kh = 2: error of the modelled term', '',
              '| case | ONE, U | SUM, U | SPLIT, U | ONE, J | SUM, J | SPLIT, J |', '|---|---|---|---|---|---|---|']
        for name in C.MODULATED:
            L.append(f'| {name} | ' + ' | '.join(g(name, c, kind, model) for kind in SETS for model in MODELS) + ' |')
        L += ['', f'{title} flux when the modelled removal term closes the measured budget: relative error (amplitude ratio, phase error in degrees), medians', '',
              '| case | ONE, U | SUM, U | SPLIT, U | ONE, J | SUM, J | SPLIT, J |', '|---|---|---|---|---|---|---|']
        for name in C.MODULATED:
            L.append(f'| {name} | ' + ' | '.join(f"{med(name, c, kind, model, 'flux'):.2f} ({med(name, c, kind, model, 'amplitude'):.2f}, {med(name, c, kind, model, 'phase'):+.0f})"
                                               for kind in SETS for model in MODELS) + ' |')
        L += ['', f'{title} removal term of the uniform members of R2-R6 (calibration distribution): ' +
              ', '.join(f"{model}-{kind} {min(med(n, c, kind, model) for n in C.UNIFORM[:8]):.2f}-{max(med(n, c, kind, model) for n in C.UNIFORM[:8]):.2f}"
                        for kind in SETS for model in MODELS) + f"; uniform heated wall: " +
              ', '.join(f"{model}-{kind} {med('wall_ref', c, kind, model):.2f}" for kind in SETS for model in MODELS), '']
    L += ['## Other wavenumbers (never used for calibration, except kh = 2 of the sweep): error of the modelled removal term, streamwise | wall-normal', '',
          '| case | kh | ONE, U | SUM, U | SPLIT, U | ONE, J | SUM, J | SPLIT, J |', '|---|---|---|---|---|---|---|---|']
    names = sorted({k.split('|')[0] for k in other}, key=lambda n: (n.split(':')[0], n.split(':')[1].rstrip('0123456789p._'), other[f'{n}|x|U|ONE']['kh']))
    for n in names:
        L.append(f"| {n} | {other[f'{n}|x|U|ONE']['kh']} | " + ' | '.join(f"{other[f'{n}|x|{kind}|{model}']['removal']:.2f} / {other[f'{n}|y|{kind}|{model}']['removal']:.2f}"
                                                                    for kind in SETS for model in MODELS) + ' |')
    L += ['', 'Flux from the closed budget at other wavenumbers: relative error, streamwise | wall-normal', '',
          '| case | kh | ONE, U | SUM, U | SPLIT, U | ONE, J | SUM, J | SPLIT, J |', '|---|---|---|---|---|---|---|---|']
    for n in names:
        L.append(f"| {n} | {other[f'{n}|x|U|ONE']['kh']} | " + ' | '.join(f"{other[f'{n}|x|{kind}|{model}']['flux']:.2f} / {other[f'{n}|y|{kind}|{model}']['flux']:.2f}"
                                                                    for kind in SETS for model in MODELS) + ' |')
    L += ['', '## Coefficients at y+ = 10, 20, 30, 40, 55: median over calibrations on R1-R6 [range]', '']
    for key, tab in coef_table.items():
        L.append(f'- {key}: ' + '; '.join(f'{v[0]:.2f} [{v[1]:.2f}, {v[2]:.2f}]' for v in tab.values()))
    L += ['', '## Collinearity of the two inputs over the calibration samples', '']
    for key, v in colin.items():
        L.append(f"- {key}: |correlation| {v['correlation_min']:.3f} to {v['correlation_max']:.3f}; condition number median {v['condition_median']:.1f}, max {v['condition_max']:.1f}")
    L += ['', 'Fraction of the band with a negative coefficient (R1): ' + ', '.join(f'{k} {v:.2f}' for k, v in neg.items())]
    text = '\n'.join(L) + '\n'
    (C.OUT / 'calibration_identifiability.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
