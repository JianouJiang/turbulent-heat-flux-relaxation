"""What sets the streamwise lag of each heat-flux component?

With r_c = -D_i/q_i the exact budget of the complex amplitude reads (ikU + r_c) q_i = drive_i, where drive_i is
production plus transport (plus the source covariance and the budget residual, both small). Hence, at every height,

    arg p_S - arg q_x  =  [arg p_S - arg P_x]  +  [arg P_x - arg drive_x]  +  [arg drive_x - arg q_x]
      lag behind shear      shear production       effect of transport        relaxation-advection factor,
      production            against total                                    arg(ikU + r_c)
                            production

and the last bracket is what a first-order response predicts: arg(r + ikU) = atan2(kU, r) for a real rate r of either
sign (arctan(kU/r) only where r > 0). The module reports
  * the three brackets as band means with one common weight (so that they add exactly) and at y+ = 15 and 30;
  * the factor predicted with the uniform member's rate, as a local profile r0(y) and as one band value, against
    the measured one;
  * the gain: flux amplitude relative to its equilibrium value ||P||/r0, measured and for a first-order response;
  * the flux obtained from the measured drive and the uniform member's local rate, q = drive/(ikU + r0);
  * the same for the wall-normal flux (two brackets: transport and factor), and across the heating wavenumber.

Uncertainty as in removal_relaxation.py. Outputs: results/lag_decomposition.{json,md,npz}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from removal_relaxation import partner  # noqa: E402

BOOT = 200
FIXED = (15.0, 30.0)


def stats(run, f, fu, w):
    k, U = f['k'], f['U']
    out = {}
    for i, c in ((0, 'x'), (1, 'y')):
        q, P, dr = f['q'][i], C.production(f, i), C.drive(f, i)
        r0 = np.nan_to_num(C.local_rate(fu, i).real)
        r0b = C.band_rate(w, fu, i).real
        W = w * np.abs(q) * np.abs(dr)
        out[f'lag_behind_production_{c}'] = C.mean_phase(W, P, q)
        out[f'transport_part_{c}'] = C.mean_phase(W, P, dr)
        out[f'factor_{c}'] = C.mean_phase(W, dr, q)
        out[f'factor_uniform_local_rate_{c}'] = float(np.sum(W * np.arctan2(k * U, r0)) / np.sum(W) * C.DEG)
        out[f'factor_uniform_band_rate_{c}'] = float(np.sum(W * np.arctan2(k * U, r0b)) / np.sum(W) * C.DEG)
        out[f'kU_over_r0_{c}'] = float(np.sum(w * k * U) / r0b)
        out[f'gain_{c}'] = C.norm(w, q) * r0b / C.norm(w, P)
        out[f'gain_first_order_{c}'] = C.norm(w, P / (1j * k * U + r0b)) * r0b / C.norm(w, P)
        qm = dr / (1j * k * U + np.where(r0 > 0, r0, r0b))
        out[f'first_order_error_{c}'] = C.rel(w, qm, q)
        out[f'first_order_amplitude_{c}'] = C.norm(w, qm) / C.norm(w, q)
        out[f'first_order_phase_error_{c}'] = C.phase(w, qm, q)
        out[f'lag_wall_units_{c}'] = out[f'lag_behind_production_{c}'] / 360.0 * 2 * np.pi / k * run.re
        for yp in FIXED:
            a = lambda v: run.at(yp, v)
            out[f'lag_behind_production_{c}_y{yp:.0f}'] = float(np.angle(a(P) / a(q)) * C.DEG)
            out[f'factor_{c}_y{yp:.0f}'] = float(np.angle(a(dr) / a(q)) * C.DEG)
            out[f'factor_uniform_local_rate_{c}_y{yp:.0f}'] = float(np.arctan2(k * a(U), a(r0)) * C.DEG)
    q, pS, P, dr = f['q'][0], f['p_s'], C.production(f, 0), C.drive(f, 0)
    W = w * np.abs(q) * np.abs(pS)
    out['lag_behind_shear_production'] = C.mean_phase(W, pS, q)
    out['shear_against_total_production'] = C.mean_phase(W, pS, P)
    out['transport_part_shear_weight'] = C.mean_phase(W, P, dr)
    out['factor_shear_weight'] = C.mean_phase(W, dr, q)
    out['closure_of_split'] = out['lag_behind_shear_production'] - (out['shear_against_total_production']
                                                                + out['transport_part_shear_weight'] + out['factor_shear_weight'])
    out['shear_over_total_production_norm'] = C.norm(w, pS) / C.norm(w, P)
    out['streamwise_gradient_production_share'] = C.norm(w, -f['R'][0, 0] * f['G'][0]) / C.norm(w, P)
    for yp in FIXED:
        a = lambda v: run.at(yp, v)
        out[f'lag_behind_shear_production_y{yp:.0f}'] = float(np.angle(a(pS) / a(q)) * C.DEG)
        out[f'shear_against_total_production_y{yp:.0f}'] = float(np.angle(a(pS) / a(P)) * C.DEG)
    return out


def profiles(run, f, fu):
    k, U = f['k'], f['U']
    out = {}
    for i, c in ((0, 'x'), (1, 'y')):
        q, P, dr = f['q'][i], C.production(f, i), C.drive(f, i)
        r0 = np.nan_to_num(C.local_rate(fu, i).real)
        out[f'lag_behind_production_{c}'] = C.wrap(np.angle(P) - np.angle(q)) * C.DEG
        out[f'factor_{c}'] = C.wrap(np.angle(dr) - np.angle(q)) * C.DEG
        out[f'factor_uniform_local_rate_{c}'] = np.arctan2(k * U, r0) * C.DEG
        out[f'amplitude_{c}'] = np.abs(q)
    out['lag_behind_shear_production'] = C.wrap(np.angle(f['p_s']) - np.angle(f['q'][0])) * C.DEG
    out['shear_against_total_production'] = C.wrap(np.angle(f['p_s']) - np.angle(C.production(f, 0))) * C.DEG
    return out


def main():
    rows, boot, prof = {}, {}, {}
    y_plus = None
    for label, run in C.realizations(include_double=True):
        cases = run.cases(); w = run.band(); y_plus = run.yp[run.lower]
        for name in C.MODULATED:
            rows.setdefault(name, {})[label] = stats(run, cases[name], cases[partner(name)], w)
            if label != 'R7':
                for key, v in profiles(run, cases[name], cases[partner(name)]).items():
                    prof.setdefault(f'{name}__{key}', []).append(v[run.lower])
        if label != 'R7':
            def statistic(cs, run=run, w=w):
                return {f'{n}|{key}': v for n in C.MODULATED for key, v in stats(run, cs[n], cs[partner(n)], w).items()}
            for key, v in C.bootstrap(run, statistic, BOOT).items():
                boot[key] = max(boot.get(key, 0.0), v)
            print(f'{label}: bootstrap done', flush=True)
    summary = {}
    for name, per in rows.items():
        six = [per[f'R{j}'] for j in range(1, 7)]
        summary[name] = {key: dict(C.summarize([r[key] for r in six]), r7=per['R7'][key], bootstrap=boot[f'{name}|{key}'])
                         for key in six[0]}
    sweeps = {}
    for directory in ('wavenumber_sweep', 'wall_twelve_wavenumbers'):
        run = C.Run(C.DATA / directory); cases = run.cases(); w = run.band()
        names = [n for n, f in cases.items() if f['k']]

        def statistic(cs, run=run, w=w, names=names):
            return {f'{n}|{key}': v for n in names for key, v in stats(run, cs[n], cs[partner(n)], w).items()}
        b = C.bootstrap(run, statistic, BOOT)
        sweeps[directory] = {n: dict(kh=cases[n]['k'], **{key: dict(value=v, bootstrap=b[f'{n}|{key}'])
                                                          for key, v in stats(run, cases[n], cases[partner(n)], w).items()})
                             for n in names}
        print(f'{directory}: done', flush=True)
    arrays = dict(y_plus=y_plus)
    for key, lst in prof.items():
        a = np.array(lst); arrays[key + '__mean'] = a.mean(0); arrays[key + '__min'] = a.min(0); arrays[key + '__max'] = a.max(0)
    C.dump(C.OUT / 'lag_decomposition.json', dict(definition=__doc__, kh2=summary, wavenumber=sweeps))
    np.savez_compressed(C.OUT / 'lag_decomposition.npz', **arrays)

    g = lambda n, key, d=1: C.fmt(summary[n][key], d)
    L = ['# What sets the streamwise lag of each flux component', '',
         'Band 5 <= y+ <= 60, lower wall, kh = 2; median over R1-R6 with the range in brackets; degrees.', '',
         '## Streamwise flux: exact split of the lag behind shear production (weight |q_x||p_S|)', '',
         '| case | lag behind shear production | = shear against total production | + transport | + relaxation-advection factor | closure | shear / total production (norm) |',
         '|---|---|---|---|---|---|---|']
    for n in C.MODULATED:
        L.append(f"| {n} | {g(n, 'lag_behind_shear_production')} | {g(n, 'shear_against_total_production')} | "
                 f"{g(n, 'transport_part_shear_weight')} | {g(n, 'factor_shear_weight')} | {summary[n]['closure_of_split']['median']:.1e} | "
                 f"{g(n, 'shear_over_total_production_norm', 2)} |")
    for c, title in (('x', 'Streamwise'), ('y', 'Wall-normal')):
        L += ['', f'## {title} flux: lag behind its own total production (weight |q||drive|)', '',
              '| case | lag behind production | in wall units | = transport | + factor (measured) | factor with uniform local rate | with uniform band rate | kU/r0 | gain measured | gain of a first-order response |',
              '|---|---|---|---|---|---|---|---|---|---|']
        for n in C.MODULATED:
            L.append(f"| {n} | {g(n, f'lag_behind_production_{c}')} | {g(n, f'lag_wall_units_{c}', 0)} | {g(n, f'transport_part_{c}')} | "
                     f"{g(n, f'factor_{c}')} | {g(n, f'factor_uniform_local_rate_{c}')} | {g(n, f'factor_uniform_band_rate_{c}')} | "
                     f"{g(n, f'kU_over_r0_{c}', 2)} | {g(n, f'gain_{c}', 3)} | {g(n, f'gain_first_order_{c}', 3)} |")
        L += ['', f'{title} flux from the measured drive and the uniform member\'s local rate, q = drive/(ikU + r0):', '',
              '| case | relative error | amplitude ratio | phase error |', '|---|---|---|---|']
        for n in C.MODULATED:
            L.append(f"| {n} | {g(n, f'first_order_error_{c}', 2)} | {g(n, f'first_order_amplitude_{c}', 2)} | {g(n, f'first_order_phase_error_{c}')} |")
    L += ['', '## At fixed heights (no band weighting), streamwise flux', '',
          '| case | y+ | lag behind shear production | shear against total production | lag behind total production | factor measured | factor with uniform local rate |',
          '|---|---|---|---|---|---|---|']
    for n in C.MODULATED:
        for yp in FIXED:
            s = f'_y{yp:.0f}'
            L.append(f"| {n} | {yp:.0f} | {g(n, 'lag_behind_shear_production' + s)} | {g(n, 'shear_against_total_production' + s)} | "
                     f"{g(n, 'lag_behind_production_x' + s)} | {g(n, 'factor_x' + s)} | {g(n, 'factor_uniform_local_rate_x' + s)} |")
    L += ['', '## Uncertainty (largest over the nine cases): range over R1-R6 | bootstrap half-width | R7 minus median', '']
    for key in ('lag_behind_shear_production', 'factor_shear_weight', 'lag_behind_production_x', 'lag_behind_production_y', 'gain_x', 'gain_y'):
        L.append(f"- {key}: {max(summary[n][key]['max'] - summary[n][key]['min'] for n in C.MODULATED):.3f} | "
                 f"{max(summary[n][key]['bootstrap'] for n in C.MODULATED):.3f} | "
                 f"{max(abs(summary[n][key]['r7'] - summary[n][key]['median']) for n in C.MODULATED):.3f}")
    L += ['', '## Against the heating wavenumber (one realization each; value +- bootstrap half-width)', '',
          '| case | kh | kU/r0 x | lag behind production x (deg) | wall units | factor x | factor, uniform local rate | gain x | gain first order | lag behind production y | gain y | lag behind shear production |',
          '|---|---|---|---|---|---|---|---|---|---|---|---|']
    for directory, block in sweeps.items():
        for n, e in sorted(block.items(), key=lambda kv: (kv[0].rstrip('0123456789p._'), kv[1]['kh'])):
            v = lambda key, d=1: f"{e[key]['value']:.{d}f} +- {e[key]['bootstrap']:.{d}f}"
            L.append(f"| {directory}:{n} | {e['kh']} | {e['kU_over_r0_x']['value']:.2f} | {v('lag_behind_production_x')} | {e['lag_wall_units_x']['value']:.0f} | "
                     f"{v('factor_x')} | {v('factor_uniform_local_rate_x')} | {v('gain_x', 3)} | {v('gain_first_order_x', 3)} | "
                     f"{v('lag_behind_production_y')} | {v('gain_y', 3)} | {v('lag_behind_shear_production')} |")
    text = '\n'.join(L) + '\n'
    (C.OUT / 'lag_decomposition.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
