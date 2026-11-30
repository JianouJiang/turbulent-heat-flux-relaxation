"""Refit the two rate constants over alternative wall-distance intervals and vary the streamwise transport coefficient. Compare the baseline and eight alternatives on the same wavelength sweeps and the twelve uniformly heated targets. Only the uniform-heating sample is used for fitting."""
from pathlib import Path
import hashlib
import json
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
NODE = HERE.parent
sys.path.insert(0, str(HERE))
import channel_moments as C  # noqa: E402
import rate_laws_and_prediction as PRED  # noqa: E402
import public_databases as DB  # noqa: E402
from closure_classes import Calibration, rel_solve  # noqa: E402
from predictions import CONST, inputs  # noqa: E402

RESULTS_DIR = C.OUT
RUNS = (('long_waves', 180.0), ('re_tau_395', 395.0))
NPOINTS = 40
BASE = dict(cx=(5.0, 30.0), cy=(20.0, 90.0), sx=1.0)
VARIANTS = [('baseline', {}),
            ('c_x over 5-20', dict(cx=(5.0, 20.0))), ('c_x over 10-30', dict(cx=(10.0, 30.0))), ('c_x over 5-40', dict(cx=(5.0, 40.0))),
            ('c_y over 10-90', dict(cy=(10.0, 90.0))), ('c_y over 30-90', dict(cy=(30.0, 90.0))), ('c_y over 20-60', dict(cy=(20.0, 60.0))),
            ('sigma_x x 0.8', dict(sx=0.8)), ('sigma_x x 1.2', dict(sx=1.2))]
NULL_X = ('c_x over 5-20', 'c_x over 10-30', 'c_x over 5-40', 'sigma_x x 0.8', 'sigma_x x 1.2')
SHORT = 1508.5
TABLE4 = [('uniform', 'long_waves', None), ('uniform', 're_tau_395', None), ('case', 'long_waves', 'dev1_k0p0625'),
          ('case', 're_tau_395', 'dev1_k4'), ('case', 're_tau_395', 'wall_dev_k13')]


class VariantConstants:
    """predictions.ConstantCalibration with the constants passed in (same arithmetic, same order)."""

    def __init__(self, base, R, eps, cx, cy, sigma):
        self.S, self.nu_t = base.S, base.nu_t
        self.rate = [cx * eps / np.maximum(R[0, 0], 1e-12), cy * R[1, 1] / np.maximum(self.nu_t, 1e-12)]
        self.sigma = list(sigma)
        self.alpha_t, self.C = base.alpha_t, base.C


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def constants():
    r1 = C.realization(C.REALIZATIONS[0])
    sig = Calibration(r1, r1.cases(keys=['F1_A'])['F1_A']).sigma
    cal = PRED.calibration_from(PRED.own_dns()['F1_A'], sigma=sig)
    top = float(cal['top'])
    sel = lambda lo, hi, key: float(np.mean(np.interp(np.linspace(lo, hi, NPOINTS), cal['y'], cal[key])))
    table = {}
    for label, var in VARIANTS:
        p = dict(BASE, **var)
        cx = sel(*p['cx'], 'cx'); cy = sel(p['cy'][0], min(p['cy'][1], top), 'cyS')
        table[label] = dict(cx_interval=list(p['cx']), cy_interval=[p['cy'][0], min(p['cy'][1], top)], sigma_x_factor=p['sx'],
                            targets=dict(c_x=cx, c_y=cy, sigma_x=sig[0] * p['sx'], sigma_y=sig[1]),
                            sweeps=dict(c_x=round(cx, 3), c_y=round(cy, 3), sigma_x=CONST['sigma'][0] * p['sx'], sigma_y=CONST['sigma'][1]))
    b = table['baseline']['sweeps']
    assert (b['c_x'], b['c_y'], b['sigma_x'], b['sigma_y']) == (CONST['cx'], CONST['cy'], *CONST['sigma']), (b, CONST)
    return table, cal, sig, top


def sweep_scores(consts):
    out = {}
    for tag, re_tau in RUNS:
        run = C.Run(C.RUNS / tag); cases = run.cases()
        fu = cases['F1_A']; eps, _ = C.epsilon_of(run, fu); cal = Calibration(run, fu)
        w = run.band(); idx = w > 0; ww = w[idx]
        names = sorted(n for n, f in cases.items() if f['k'] != 0)
        for label, c in consts.items():
            s = c['sweeps']
            vc = VariantConstants(cal, fu['R'], eps, s['c_x'], s['c_y'], (s['sigma_x'], s['sigma_y']))
            for n in names + ['F1_A']:
                f = cases[n]
                qx, qy = rel_solve(run, inputs(f), vc)
                row = dict(kh=float(f['k']), lambda_plus=(2 * math.pi / f['k'] * re_tau) if f['k'] else None)
                for i, comp, q in ((0, 'x', qx), (1, 'y', qy)):
                    qm = f['q'][i]
                    row[f'error_{comp}'] = C.rel(ww, q[idx], qm[idx]); row[f'amplitude_{comp}'] = float(C.norm(ww, q[idx]) / C.norm(ww, qm[idx]))
                    row[f'phase_{comp}'] = float(C.phase(ww, q[idx], qm[idx]))
                out.setdefault(label, {})[f'{tag}/{n}'] = row
    return out


def target_scores(consts, cal, sig):
    D = DB.load_all()
    direct = {name: PRED.score(d, *PRED.predict(d, cal, 'CONST')) for name, d in D.items()}
    out = {}
    for label, c in consts.items():
        t = c['targets']
        calv = dict(cal); calv['cx'] = np.full_like(cal['cx'], t['c_x']); calv['cyS'] = np.full_like(cal['cyS'], t['c_y'])
        calv['sigma'] = [t['sigma_x'], t['sigma_y']]
        out[label] = {name: PRED.score(d, *PRED.predict(d, calv, 'CONST')) for name, d in D.items()}
    return direct, out


def stats(rows, base, key):
    names = sorted(rows)
    v = {n: rows[n][key] for n in names}
    ch = {n: rows[n][key] - base[n][key] for n in names}
    worst = max(names, key=lambda n: abs(ch[n]))
    return dict(min=min(v.values()), max=max(v.values()), argmin=min(names, key=v.get), argmax=max(names, key=v.get),
                largest_change=ch[worst], at=worst, n=len(names))


def main():
    consts, cal, sig, top = constants()
    sw = sweep_scores(consts)
    direct, tg = target_scores(consts, cal, sig)
    # ---- baseline identity
    b = {tag: json.loads((RESULTS_DIR / f'prediction_scores_{tag}.json').read_text())['cases'] for tag, _ in RUNS}
    a10 = json.loads((RESULTS_DIR / 'quadratic_form.json').read_text())
    a67 = json.loads((RESULTS_DIR / 'rate_laws_and_prediction.json').read_text())['prediction']['table']
    diffs_sweep = []
    for key, row in sw['baseline'].items():
        tag, n = key.split('/')
        if n == 'F1_A':
            ref = a10['runs'][tag]['uniform_control']['REL-CONST']
            for q in ('amplitude_x', 'amplitude_y', 'error_x', 'error_y'):
                diffs_sweep.append((key, q, row[q] - ref[q]))
        else:
            for q in ('amplitude_x', 'amplitude_y', 'error_x', 'error_y', 'phase_x', 'phase_y'):
                diffs_sweep.append((key, q, row[q] - b[tag][n][f'REL-CONST|{q}']))
    keys6 = ('qx_peak', 'qx_inner', 'qx_half', 'nusselt_error', 'T_profile', 'qy', 'centreline_T')
    diffs_direct = [(n, k, direct[n][k] - a67[f'{n}|present180|CONST'][k]) for n in direct for k in keys6]
    diffs_inject = [(n, k, tg['baseline'][n][k] - a67[f'{n}|present180|CONST'][k]) for n in direct for k in keys6]
    ident = dict(
        sweeps_exact=dict(passed=all(d == 0.0 for _, _, d in diffs_sweep), n_leaves=len(diffs_sweep),
                          max_abs=max(abs(d) for _, _, d in diffs_sweep), worst=max(diffs_sweep, key=lambda r: abs(r[2]))[:2]),
        targets_direct_exact=dict(passed=all(d == 0.0 for _, _, d in diffs_direct), n_leaves=len(diffs_direct),
                                  max_abs=max(abs(d) for _, _, d in diffs_direct)),
        targets_injected_1e12=dict(passed=all(abs(d) <= 1e-12 for _, _, d in diffs_inject), n_leaves=len(diffs_inject),
                                   max_abs=max(abs(d) for _, _, d in diffs_inject)))
    # ---- null controls (against the same harness's baseline)
    null = {}
    for label in NULL_X:
        s_dev = max(abs(sw[label][k][q] - sw['baseline'][k][q]) for k in sw[label] for q in ('error_y', 'amplitude_y', 'phase_y'))
        t_dev = max(abs(tg[label][n][q] - tg['baseline'][n][q]) for n in tg[label] for q in ('nusselt_error', 'T_profile', 'qy', 'centreline_T'))
        null[label] = dict(sweeps_wall_normal_max_change=s_dev, targets_temperature_and_wall_normal_max_change=t_dev, passed=s_dev == 0.0 and t_dev == 0.0)
    # ---- statistics
    res = {}
    for label, _ in VARIANTS:
        S_ = sw[label]; B_ = sw['baseline']
        mod = {k: v for k, v in S_.items() if not k.endswith('/F1_A')}; mod_b = {k: B_[k] for k in mod}
        short = {k: v for k, v in mod.items() if v['lambda_plus'] <= SHORT}; short_b = {k: B_[k] for k in short}
        unif = {k: v for k, v in S_.items() if k.endswith('/F1_A')}; unif_b = {k: B_[k] for k in unif}
        t4 = {}
        for kind, tag, case in TABLE4:
            k = f'{tag}/{case or "F1_A"}'
            t4[f'{tag}/{case or "uniform heating"}'] = {q: S_[k][q] for q in ('amplitude_x', 'phase_x', 'error_x')}
        res[label] = dict(
            constants=consts[label],
            wavelength_sweep=dict(modulated_amplitude_x=stats(mod, mod_b, 'amplitude_x'), short_wave_amplitude_x=stats(short, short_b, 'amplitude_x'),
                       uniform_amplitude_x=stats(unif, unif_b, 'amplitude_x')),
            fig7bc=dict(error_x=stats(mod, mod_b, 'error_x'), error_y=stats(mod, mod_b, 'error_y')),
            matched_cases=t4,
            uniform_heating_targets={q: stats(tg[label], tg['baseline'], q) for q in ('qx_peak', 'nusselt_error', 'qx_inner')},
            printed_short_range_two_decimals=[f"{res_v:.2f}" for res_v in (stats(short, short_b, 'amplitude_x')['min'], stats(short, short_b, 'amplitude_x')['max'])])
    base_short = res['baseline']['printed_short_range_two_decimals']
    for label in res:
        res[label]['short_range_moves_at_two_decimals'] = res[label]['printed_short_range_two_decimals'] != base_short
    out = dict(definition=__doc__, half_channel_y_plus=top, baseline_identity=ident, null_controls=null, variants=res,
               per_case=dict(sweeps=sw, targets=tg),
               inputs={f: sha(RESULTS_DIR / f) for f in ('prediction_scores_long_waves.json', 'prediction_scores_re_tau_395.json', 'quadratic_form.json',
                                                 'rate_laws_and_prediction.json', 'closure_constants_recipe.json')},
               omp_num_threads=__import__('os').environ.get('OMP_NUM_THREADS'))
    C.OUT.mkdir(parents=True, exist_ok=True)
    (C.OUT / 'calibration_sensitivity.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
    L = ['# Sensitivity of the closure with two rate constants (one variant at a time)', '',
         f"Baseline identity: sweeps exact {ident['sweeps_exact']['passed']} (max {ident['sweeps_exact']['max_abs']:.1e}); targets, unmodified function "
         f"exact {ident['targets_direct_exact']['passed']}; targets, injected constants within 1e-12 {ident['targets_injected_1e12']['passed']} "
         f"(max {ident['targets_injected_1e12']['max_abs']:.1e}). Null controls (c_x, sigma_x leave the wall-normal flux and the mean temperature "
         f"unchanged): {all(v['passed'] for v in null.values())}.", '',
         '| variant | c_x (sweeps / targets) | c_y (sweeps / targets) | sigma_x | Fig. 10(a) amplitude, 38 cases | short waves | uniform | '
         'Fig. 7(c) peak error | Fig. 7(d) Nusselt error |', '|---|---|---|---|---|---|---|---|---|']
    for label, r in res.items():
        c = r['constants']; a = r['wavelength_sweep']; f10 = r['uniform_heating_targets']
        L.append(f"| {label} | {c['sweeps']['c_x']:.3f} / {c['targets']['c_x']:.4f} | {c['sweeps']['c_y']:.3f} / {c['targets']['c_y']:.4f} | "
                 f"{c['sweeps']['sigma_x']:.3f} | {a['modulated_amplitude_x']['min']:.2f}-{a['modulated_amplitude_x']['max']:.2f} "
                 f"(max change {a['modulated_amplitude_x']['largest_change']:+.3f}, {a['modulated_amplitude_x']['at']}) | "
                 f"{a['short_wave_amplitude_x']['min']:.2f}-{a['short_wave_amplitude_x']['max']:.2f} | "
                 f"{a['uniform_amplitude_x']['min']:.2f}-{a['uniform_amplitude_x']['max']:.2f} | "
                 f"{100 * f10['qx_peak']['min']:+.1f} to {100 * f10['qx_peak']['max']:+.1f} % (max change {100 * f10['qx_peak']['largest_change']:+.1f}) | "
                 f"{100 * f10['nusselt_error']['min']:+.1f} to {100 * f10['nusselt_error']['max']:+.1f} % (max change {100 * f10['nusselt_error']['largest_change']:+.2f}) |")
    L += ['', '## Table V, two-constant cells: amplitude / phase (deg) / error of the streamwise flux', '',
          '| variant | ' + ' | '.join(res['baseline']['matched_cases']) + ' |', '|---|' + '---|' * len(res['baseline']['matched_cases'])]
    for label, r in res.items():
        L.append(f'| {label} | ' + ' | '.join(f"{v['amplitude_x']:.2f} / {v['phase_x']:+.0f} / {v['error_x']:.2f}" for v in r['matched_cases'].values()) + ' |')
    (C.OUT / 'calibration_sensitivity.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))
    print(json.dumps(dict(identity=ident, null=null), indent=1, default=float))


if __name__ == '__main__':
    main()
