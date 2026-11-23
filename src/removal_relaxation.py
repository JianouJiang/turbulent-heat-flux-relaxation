"""Is the removal of each heat-flux component by pressure and dissipation a relaxation?

The removal term D_i is the sum of the pressure terms and the dissipation in the budget of flux component i. For
every thermal case, both non-zero flux components and both forms of the pressure term, this module measures
  * the complex rate r_c = -D_i/q_i: its real part is the removal rate, its argument the phase of the removal term
    relative to exact anti-phase with the flux, and |Im(r_c) q|/|D| the part of the removal term that no real local
    rate can represent;
  * the share of the removal carried by the rapid pressure, the slow pressure, the harmonic pressure and the
    dissipation, and the phase of each part relative to the flux (rapid pressure also relative to shear production);
  * the change of the rate from the uniform to the modulated member of a pair, split by part, with the part
    explained by re-weighting the uniform member's local rate and the change of the thermal rate
    eps_theta/k_theta beside it;
  * where, from the wall to the centreline, each part opposes the flux;
  * the same at the upper wall, and against the heating wavenumber for the wavenumber sweep and the heated wall
    at twelve wavenumbers.

Uncertainty: range over the realizations R1-R6 (R7, double precision, listed separately) and the 95% half-width
under resampling of the sixteen blocks of each run (largest over realizations).
Outputs: results/removal_relaxation.{json,md,npz}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402

FORMS = ('force', 'Pi')
COMP = ((0, 'x'), (1, 'y'))
HEIGHTS = (5, 10, 15, 20, 30, 45, 60)
BOOT = 200


def partner(name):
    if name.startswith('dev'):
        return 'ref' + name[3:].split('_')[0]
    if name.startswith('wall'):
        return 'wall_ref'
    if name.startswith('src'):
        return 'F1_B'
    raise KeyError(name)


def stats(run, f, w, fu=None):
    """Flat dictionary of band statistics for one case (fu: its uniform partner, for the changes)."""
    out = {}
    for i, c in COMP:
        q = f['q'][i]
        for form in FORMS:
            tag = f'{c}_{form}'
            D = C.removal(f, i, form)
            rc = C.band_rate(w, f, i, form)
            out[f'rate_{tag}'] = rc.real
            out[f'phase_{tag}'] = float(np.angle(rc) * C.DEG)
            loc = C.local_rate(f, i, form)
            out[f'quadrature_{tag}'] = C.norm(w, np.nan_to_num(loc.imag) * q) / C.norm(w, D)
            parts = C.removal_parts(f, i, form)
            den = C.inner(w, q, D)
            for name, v in parts.items():
                out[f'share_{name}_{tag}'] = C.inner(w, q, v) / den
                out[f'rate_{name}_{tag}'] = -C.inner(w, q, v) / C.inner(w, q, q)
                if f['k']:
                    out[f'phase_{name}_{tag}'] = C.phase(w, v, -q)
            if f['k'] and i == 0:
                out[f'phase_rapid_vs_shear_{tag}'] = C.phase(w, parts['rapid'], -f['p_s'])
        if fu is not None:
            D = C.removal(f, i)
            rb = C.band_rate(w, fu, i).real
            # local rate of the uniform member, bounded where its flux changes sign (higher profiles)
            ru = np.clip(np.nan_to_num(C.local_rate(fu, i).real, nan=rb), 0.0, 3.0 * rb)
            wq = w * np.abs(q) ** 2
            out[f'rate_change_{c}'] = out[f'rate_{c}_force'] - C.band_rate(w, fu, i).real
            out[f'rate_ratio_{c}'] = out[f'rate_{c}_force'] / C.band_rate(w, fu, i).real
            out[f'rate_change_reweighting_{c}'] = float(np.sum(wq * ru) / np.sum(wq)) - C.band_rate(w, fu, i).real
            for name, v in C.removal_parts(f, i).items():
                vu = C.removal_parts(fu, i)[name]
                out[f'rate_change_{name}_{c}'] = (-C.inner(w, q, v) / C.inner(w, q, q)
                                                + C.inner(w, fu['q'][i], vu) / C.inner(w, fu['q'][i], fu['q'][i]))
    if fu is not None and 'thermal_rate' in f:
        out['thermal_rate_ratio'] = float(np.nansum(w * f['thermal_rate']) / np.nansum(w * fu['thermal_rate']))
    return out


def signs(run, f):
    """Fraction of the lower half-channel (0.5 < y+ < 0.98 Re_tau) over which each part opposes the flux."""
    m = run.lower & (run.yp > 0.5) & (run.yp < 0.98 * run.re)
    h = run.hc[m]
    out = {}
    for i, c in COMP:
        q = f['q'][i][m]
        terms = dict(C.removal_parts(f, i), total=C.removal(f, i))
        for name, v in terms.items():
            opp = np.real(np.conj(q) * v[m]) < 0
            out[f'{name}_{c}_height'] = float(np.sum(h * opp) / np.sum(h))
            out[f'{name}_{c}_flux_weighted'] = float(np.sum(h * np.abs(q) ** 2 * opp) / np.sum(h * np.abs(q) ** 2))
    return out


def heights(run, f):
    """Complex local rate at fixed distances from the wall (flux-weighted over a window of +-12%)."""
    out = {}
    for i, c in COMP:
        q, D = f['q'][i], C.removal(f, i)
        for yp in HEIGHTS:
            m = run.lower & (np.abs(run.yp - yp) <= max(0.6, 0.12 * yp))
            wq = run.hc[m] * np.abs(q[m]) ** 2
            rc = -np.sum(wq * D[m] / q[m]) / np.sum(wq)
            out[f'rate_{c}_y{yp}'] = float(rc.real)
            out[f'phase_{c}_y{yp}'] = float(np.angle(rc) * C.DEG)
            out[f'relative_amplitude_{c}_y{yp}'] = float(np.abs(q[m]).max() / np.abs(q[run.lower]).max())
    return out


def profiles(run, f):
    """Wall-normal profiles kept for the figures (lower half)."""
    out = {}
    for i, c in COMP:
        loc = C.local_rate(f, i)
        out[f'rate_{c}'] = loc.real
        out[f'phase_{c}'] = np.angle(loc) * C.DEG
        if f['k']:
            p = C.removal_parts(f, i)
            for name in ('rapid', 'slow', 'dissipation'):
                out[f'phase_{name}_{c}'] = C.wrap(np.angle(p[name]) - np.angle(-f['q'][i])) * C.DEG
            if i == 0:
                out['phase_rapid_vs_shear'] = C.wrap(np.angle(p['rapid']) - np.angle(-f['p_s'])) * C.DEG
        out[f'amplitude_{c}'] = np.abs(f['q'][i])
    return out


def main_realizations():
    rows, rows_upper, sign_rows, boot, prof = {}, {}, {}, {}, {}
    y_plus = None
    for label, run in C.realizations(include_double=True):
        cases = run.cases(extras=True)
        w, wu = run.band(), run.band(upper=True)
        y_plus = run.yp[run.lower]
        for name in C.UNIFORM + C.MODULATED + ('F1_A', 'F1_B'):
            fu = cases[partner(name)] if name in C.MODULATED else None
            s = stats(run, cases[name], w, fu)
            rows.setdefault(name, {})[label] = s
            sign_rows.setdefault(name, {})[label] = signs(run, cases[name])
            if not name.startswith(('wall', 'F1')):
                rows_upper.setdefault(name, {})[label] = stats(run, cases[name], wu, fu)
            if label != 'R7':
                for key, v in profiles(run, cases[name]).items():
                    prof.setdefault(f'{name}__{key}', []).append(v[run.lower])
        if label != 'R7':
            def statistic(cs, run=run, w=w):
                out = {}
                for name in C.UNIFORM + C.MODULATED:
                    fu = cs[partner(name)] if name in C.MODULATED else None
                    for key, v in stats(run, cs[name], w, fu).items():
                        out[f'{name}|{key}'] = v
                return out
            for key, v in C.bootstrap(run, statistic, BOOT, extras=True).items():
                boot[key] = max(boot.get(key, 0.0), v)
            print(f'{label}: bootstrap done', flush=True)
    summary = {}
    for name, per in rows.items():
        six = [per[f'R{j}'] for j in range(1, 7)]
        summary[name] = {key: dict(C.summarize([r[key] for r in six]), r7=per['R7'][key],
                                   bootstrap=boot.get(f'{name}|{key}')) for key in six[0]}
    upper = {}
    for name, per in rows_upper.items():
        six = [per[f'R{j}'] for j in range(1, 7)]
        upper[name] = {key: abs(np.median([r[key] for r in six]) - summary[name][key]['median'])
                       for key in ('rate_x_force', 'phase_x_force', 'rate_y_force', 'phase_y_force')}
    sign = {name: {key: C.summarize([per[f'R{j}'][key] for j in range(1, 7)]) for key in per['R1']}
            for name, per in sign_rows.items()}
    arrays = dict(y_plus=y_plus)
    for key, lst in prof.items():
        a = np.array(lst)
        arrays[key + '__mean'] = a.mean(0); arrays[key + '__min'] = a.min(0); arrays[key + '__max'] = a.max(0)
    return summary, upper, sign, arrays


def wavenumber_runs():
    out = {}
    for directory in ('wavenumber_sweep', 'wall_twelve_wavenumbers'):
        run = C.Run(C.DATA / directory)
        cases = run.cases(extras=True)
        w = run.band()
        names = [n for n, f in cases.items() if f['k']]

        def statistic(cs, run=run, w=w, names=names):
            res = {}
            for name in names:
                for key, v in stats(run, cs[name], w, cs[partner(name)]).items():
                    res[f'{name}|{key}'] = v
            return res
        boot = C.bootstrap(run, statistic, BOOT, extras=True)
        block = {}
        for name in names:
            f = cases[name]
            s = stats(run, f, w, cases[partner(name)])
            entry = dict(kh=f['k'], band={key: dict(value=v, bootstrap=boot[f'{name}|{key}']) for key, v in s.items()},
                         heights=heights(run, f))
            if name.startswith('wall'):
                T = np.abs(f['T'][run.lower]); yp = run.yp[run.lower]
                j = int(np.argmax(T < T[0] / np.e)) if np.any(T < T[0] / np.e) else len(T) - 1
                depth = float(np.interp(1 / np.e, [T[j] / T[0], T[j - 1] / T[0]], [yp[j], yp[j - 1]]))
                wl = run.hc * (run.lower & (run.yp >= 1) & (run.yp <= 3 * depth)); wl = wl / wl.sum()
                Tp = C.gradient(f['T'], run.y)
                m = run.lower & (run.yp <= 3 * depth)
                share = float(np.max(np.abs(f['q'][1][m]) / (np.abs(f['q'][1][m]) + np.abs(run.alpha * Tp[m]))))
                entry['thermal_layer'] = dict(efolding_depth_plus=depth, turbulent_share_of_wall_normal_heat_flux=share,
                                              **{k: v for k, v in stats(run, f, wl).items() if k.startswith(('rate_x_force', 'phase_x_force', 'quadrature_x_force', 'rate_y_force', 'phase_y_force', 'quadrature_y_force'))})
            block[name] = entry
        out[directory] = block
        print(f'{directory}: done', flush=True)
    return out


def report(summary, upper, sign, sweeps):
    g = lambda name, key, d=2: C.fmt(summary[name][key], d)
    L = ['# The removal of each flux component by pressure and dissipation as a relaxation', '',
         'Band 5 <= y+ <= 60, lower wall, pressure-force form unless stated. Entries are the median over the six',
         'realizations R1-R6 with the range in brackets. Phases are in degrees from exact anti-phase with the flux.', '',
         '## Streamwise flux, kh = 2', '',
         '| case | rate uniform (u_tau/h) | rate modulated | phase of removal term | part no real rate can represent | rapid vs shear production | slow vs flux | dissipation vs flux |',
         '|---|---|---|---|---|---|---|---|']
    for name in C.MODULATED:
        u = partner(name)
        L.append(f"| {name} | {g(u, 'rate_x_force')} | {g(name, 'rate_x_force')} | {g(name, 'phase_x_force', 1)} | "
                 f"{g(name, 'quadrature_x_force')} | {g(name, 'phase_rapid_vs_shear_x_force', 1)} | "
                 f"{g(name, 'phase_slow_x_force', 1)} | {g(name, 'phase_dissipation_x_force', 1)} |")
    L += ['', '## Wall-normal flux, kh = 2', '',
          '| case | rate uniform | rate modulated | phase of removal term | part no real rate can represent | slow vs flux | dissipation vs flux | rapid share of removal |',
          '|---|---|---|---|---|---|---|---|']
    for name in C.MODULATED:
        u = partner(name)
        L.append(f"| {name} | {g(u, 'rate_y_force')} | {g(name, 'rate_y_force')} | {g(name, 'phase_y_force', 1)} | "
                 f"{g(name, 'quadrature_y_force')} | {g(name, 'phase_slow_y_force', 1)} | "
                 f"{g(name, 'phase_dissipation_y_force', 1)} | {g(name, 'share_rapid_y_force')} |")
    L += ['', '## Shares of the removal rate (streamwise | wall-normal), medians', '',
          '| case | rapid | slow | harmonic | dissipation |', '|---|---|---|---|---|']
    for name in C.UNIFORM + C.MODULATED:
        L.append(f"| {name} | " + ' | '.join(f"{summary[name][f'share_{p}_x_force']['median']:.2f} / {summary[name][f'share_{p}_y_force']['median']:.2f}"
                                           for p in C.PARTS) + ' |')
    L += ['', '## Change of the rate under modulation (u_tau/h), streamwise | wall-normal', '',
          '| case | ratio modulated/uniform | change | explained by re-weighting | by dissipation | by slow pressure | by rapid pressure | thermal rate ratio |',
          '|---|---|---|---|---|---|---|---|']
    for name in C.MODULATED:
        cell = lambda key: f"{summary[name][key + '_x']['median']:.2f} / {summary[name][key + '_y']['median']:.2f}"
        L.append(f"| {name} | {cell('rate_ratio')} | {cell('rate_change')} | {cell('rate_change_reweighting')} | "
                 f"{cell('rate_change_dissipation')} | {cell('rate_change_slow')} | {cell('rate_change_rapid')} | "
                 f"{summary[name]['thermal_rate_ratio']['median']:.2f} |")
    L += ['', '## Uncertainty', '']
    keys = ('rate_x_force', 'phase_x_force', 'rate_y_force', 'phase_y_force', 'phase_rapid_vs_shear_x_force')
    L.append('Largest over the nine modulated cases of: range over R1-R6 | bootstrap half-width | distance of R7 from the R1-R6 median | lower-wall minus upper-wall median (prescribed profiles).')
    for key in keys:
        rng = max(summary[n][key]['max'] - summary[n][key]['min'] for n in C.MODULATED)
        bs = max(summary[n][key]['bootstrap'] for n in C.MODULATED)
        r7 = max(abs(summary[n][key]['r7'] - summary[n][key]['median']) for n in C.MODULATED)
        up = max(upper[n][key] for n in upper if n in C.MODULATED) if key in next(iter(upper.values())) else float('nan')
        L.append(f'- {key}: {rng:.3f} | {bs:.3f} | {r7:.3f} | {up:.3f}')
    L += ['', '## Where each part opposes the flux, wall to centreline (fraction of height / flux-weighted), smallest over R1-R6', '',
          '| case | component | total | dissipation | slow pressure | rapid pressure |', '|---|---|---|---|---|---|']
    for name in C.UNIFORM + C.MODULATED:
        for c in ('x', 'y'):
            cell = lambda p: f"{sign[name][f'{p}_{c}_height']['min']:.2f} / {sign[name][f'{p}_{c}_flux_weighted']['min']:.3f}"
            L.append(f"| {name} | {c} | {cell('total')} | {cell('dissipation')} | {cell('slow')} | {cell('rapid')} |")
    L += ['', '## Against the heating wavenumber (one realization each; value +- bootstrap half-width)', '',
          '| case | kh | rate x | phase x | rate ratio x | rate y | phase y | rate ratio y | thermal rate ratio |', '|---|---|---|---|---|---|---|---|---|']
    for directory, block in sweeps.items():
        for name, e in sorted(block.items(), key=lambda kv: (kv[0].rstrip('0123456789p._'), kv[1]['kh'])):
            b = e['band']; v = lambda key, d=2: f"{b[key]['value']:.{d}f} +- {b[key]['bootstrap']:.{d}f}"
            L.append(f"| {directory}:{name} | {e['kh']} | {v('rate_x_force')} | {v('phase_x_force', 1)} | {v('rate_ratio_x')} | "
                     f"{v('rate_y_force')} | {v('phase_y_force', 1)} | {v('rate_ratio_y')} | {v('thermal_rate_ratio')} |")
    L += ['', '## Heated wall inside its thermal layer (1 <= y+ <= three e-folding depths of |T|)', '',
          '| kh | depth (y+) | turbulent share of wall-normal heat flux | rate x | phase x | part no real rate can represent, x | rate y | phase y |', '|---|---|---|---|---|---|---|---|']
    for name, e in sorted(sweeps['wall_twelve_wavenumbers'].items(), key=lambda kv: kv[1]['kh']):
        t = e['thermal_layer']
        L.append(f"| {e['kh']} | {t['efolding_depth_plus']:.1f} | {t['turbulent_share_of_wall_normal_heat_flux']:.2f} | {t['rate_x_force']:.1f} | "
                 f"{t['phase_x_force']:.1f} | {t['quadrature_x_force']:.2f} | {t['rate_y_force']:.1f} | {t['phase_y_force']:.1f} |")
    L += forms_section(summary)
    return '\n'.join(L) + '\n'


def forms_section(summary):
    """The same band statistics with the pressure term in its scrambling form, <p d_i theta>, beside the force form."""
    g = lambda name, key, d=2: C.fmt(summary[name][key], d)
    L = ['', '## Pressure-force form against pressure-scrambling form, kh = 2 (rate in u_tau/h | phase | part no real rate can represent)', '',
         'The two forms differ by the pressure diffusion, -d_i<p theta>, which the scrambling form counts as transport.', '',
         '| case | streamwise, force: rate | phase | unrepresented | streamwise, scrambling: rate | phase | unrepresented | '
         'wall-normal, force: rate | phase | unrepresented | wall-normal, scrambling: rate | phase | unrepresented |', '|---|' + '---|' * 12]
    for name in C.MODULATED:
        cell = lambda c, form: f"{g(name, f'rate_{c}_{form}')} | {g(name, f'phase_{c}_{form}', 1)} | {g(name, f'quadrature_{c}_{form}')}"
        L.append(f"| {name} | {cell('x', 'force')} | {cell('x', 'Pi')} | {cell('y', 'force')} | {cell('y', 'Pi')} |")
    L += ['', 'Uniform members, rate in u_tau/h (force | scrambling), streamwise then wall-normal:', '']
    for name in C.UNIFORM:
        L.append(f"- {name}: {g(name, 'rate_x_force')} | {g(name, 'rate_x_Pi')}; {g(name, 'rate_y_force')} | {g(name, 'rate_y_Pi')}")
    return L


def main():
    summary, upper, sign, arrays = main_realizations()
    sweeps = wavenumber_runs()
    C.OUT.mkdir(parents=True, exist_ok=True)
    C.dump(C.OUT / 'removal_relaxation.json', dict(definition=__doc__, kh2=summary, upper_minus_lower=upper,
                                                    opposes_flux=sign, wavenumber=sweeps))
    np.savez_compressed(C.OUT / 'removal_relaxation.npz', **arrays)
    text = report(summary, upper, sign, sweeps)
    (C.OUT / 'removal_relaxation.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
