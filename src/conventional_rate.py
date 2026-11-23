"""Is the removal rate under streamwise-periodic heating the conventional one?

"Conventional rate": the local rate r(y) = -(pressure term + dissipation)/flux of the uniform-heat-flux scalar
in the same velocity field (the case for which the rate laws of rate_laws_and_prediction.py and
stress_budget_similarity.py hold). Three questions:

1. Band rate of every case over the conventional rate averaged with that case's own weights,
       R = Re[-<q, D>/<q, q>] / (<|q|^2 r_conv>/<|q|^2>),
   for the modulated members, for the uniform members of the prescribed-profile pairs and for the heated wall.
   (A comparison with a pair's own uniform member mixes this with the change of the weights and with the lower
   rate of the prescribed uniform members.)
2. Local rate over the conventional local rate, and its phase, at fixed heights.
3. The flux rebuilt as a first-order response to its measured drive (production plus transport),
       q = drive / (i k U + r),
   with r real and taken from (a) the pair's own uniform member, (b) the conventional rate, (c) the rate law
   2.3 eps/<uu> (streamwise only). Scores over 5 <= y+ <= 60: relative error, amplitude ratio, phase error.
   With the measured complex rate the reconstruction is exact; with a real rate from uniform heating its error is
   what the change of the rate costs.

Cases: nine pairs at kh = 2 (R1-R6), the wavenumber sweep (m = 1, m = 6, heated wall; kh = 0.5 to 4) and the heated
wall at twelve wavenumbers. Both components. Outputs: results/conventional_rate.{json,md}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from removal_relaxation import partner  # noqa: E402

PTS = (5, 10, 15, 20, 30, 40, 60)
LAW = 2.3


def bounded(run, f, i):
    w = run.band(); rb = C.band_rate(w, f, i).real
    return np.clip(np.nan_to_num(C.local_rate(f, i).real, nan=rb), 0.0, 3.0 * rb)


def weighted(w, f, i, rate):
    q = f['q'][i]
    return float(np.sum(w * rate * abs(q) ** 2) / np.sum(w * abs(q) ** 2))


def rebuild(run, f, i, rate):
    w = run.band(); idx = w > 0
    q = C.drive(f, i) / (1j * f['k'] * f['U'] + rate)
    ref = f['q'][i]
    z = np.sum(w[idx] * q[idx] * np.conj(ref[idx])) / np.sum(w[idx] * abs(ref[idx]) ** 2)
    return dict(error=C.rel(w[idx], q[idx], ref[idx]), amplitude=float(abs(z)), phase=float(np.angle(z) * C.DEG))


def uniform_of(cases, name):
    p = partner(name) if name in C.MODULATED else None
    if p in cases:
        return p
    if name.startswith('wall'):
        return 'wall_ref'
    stem = name.split('_k')[0].replace('dev', 'ref')
    return stem if stem in cases else None


def analyse(run, cases, names, conventional='F1_A'):
    w = run.band(); m = run.lower; y = run.yp[m]
    fc = cases[conventional]
    conv = [bounded(run, fc, i) for i in (0, 1)]
    eps, _ = C.epsilon_of(run, fc)
    law = LAW * eps / np.maximum(fc['R'][0, 0], 1e-12)
    out = {}
    for name in names:
        f = cases[name]; row = dict(kh=float(f['k']))
        for i, c in ((0, 'x'), (1, 'y')):
            rb = C.band_rate(w, f, i)
            row[f'rate_{c}'] = float(rb.real)
            row[f'over_conventional_{c}'] = float(rb.real / weighted(w, f, i, conv[i]))
            u = uniform_of(cases, name)
            if f['k'] > 0 and u is not None:
                row[f'over_own_uniform_{c}'] = float(rb.real / C.band_rate(w, cases[u], i).real)
            loc = C.local_rate(f, i)[m]
            with np.errstate(divide='ignore', invalid='ignore'):
                row[f'local_ratio_{c}'] = [float(np.interp(p, y, np.nan_to_num(loc.real / conv[i][m]))) for p in PTS]
                row[f'local_phase_{c}'] = [float(np.interp(p, y, np.nan_to_num(np.angle(loc) * C.DEG))) for p in PTS]
            band = (y >= 5) & (y <= 60) & np.isfinite(loc.real)
            with np.errstate(divide='ignore', invalid='ignore'):
                ratio = np.nan_to_num(loc.real / conv[i][m]); ph = np.nan_to_num(np.angle(loc) * C.DEG)
            row[f'local_ratio_range_{c}'] = [float(ratio[band].min()), float(ratio[band].max())]
            row[f'local_phase_range_{c}'] = [float(ph[band].min()), float(ph[band].max())]
            # excess of the band rate over the conventional one, by part of the removal
            parts = C.removal_parts(f, i); cparts = C.removal_parts(fc, i)
            for name_p in ('dissipation', 'slow', 'rapid'):
                mine = float(np.real(-C.cinner(w, f['q'][i], parts[name_p]) / C.inner(w, f['q'][i], f['q'][i])))
                with np.errstate(divide='ignore', invalid='ignore'):
                    rloc = np.nan_to_num(np.real(-cparts[name_p] / fc['q'][i]))
                rloc = np.clip(rloc, -3 * abs(conv[i]).max(), 3 * abs(conv[i]).max())
                row[f'excess_{name_p}_{c}'] = mine - weighted(w, f, i, rloc)
            if f['k'] > 0:
                idx = w > 0
                eq = C.drive(f, i) / conv[i]                       # equilibrium flux for the same drive
                eqp = C.production(f, i) / conv[i]
                row[f'gain_{c}'] = float(C.norm(w[idx], f['q'][i][idx]) / C.norm(w[idx], eq[idx]))
                row[f'gain_production_{c}'] = float(C.norm(w[idx], f['q'][i][idx]) / C.norm(w[idx], eqp[idx]))
                row[f'lag_behind_drive_{c}'] = float(-C.phase(w[idx], f['q'][i][idx], C.drive(f, i)[idx]))
                row[f'lag_behind_production_{c}'] = float(-C.phase(w[idx], f['q'][i][idx], C.production(f, i)[idx]))
                if u is not None:
                    row[f'rebuilt_own_uniform_{c}'] = rebuild(run, f, i, bounded(run, cases[u], i))
                row[f'rebuilt_conventional_{c}'] = rebuild(run, f, i, conv[i])
                if i == 0:
                    row['rebuilt_law_x'] = rebuild(run, f, i, law)
        out[name] = row
    return out


def main():
    # nine pairs at kh = 2, six realizations
    per = {}
    for label, run in C.realizations():
        cases = run.cases()
        for name, row in analyse(run, cases, C.MODULATED + C.UNIFORM + ('F1_B',)).items():
            per.setdefault(name, []).append(row)

    def stat(rows, key, sub=None):
        vals = [r[key][sub] if sub else r[key] for r in rows if key in r]
        return None if not vals else dict(median=float(np.median(vals)), min=float(np.min(vals)), max=float(np.max(vals)))

    kh2 = {}
    for name, rows in per.items():
        e = {}
        for key in rows[0]:
            if key.startswith('rebuilt'):
                e[key] = {s: stat(rows, key, s) for s in ('error', 'amplitude', 'phase')}
            elif key.startswith('local') or key == 'kh':
                e[key] = np.median([r[key] for r in rows], axis=0).tolist() if key != 'kh' else rows[0][key]
            else:
                e[key] = stat(rows, key)
        kh2[name] = e
    sweeps = {}
    for directory in ('wavenumber_sweep', 'wall_twelve_wavenumbers'):
        run = C.Run(C.DATA / directory); cases = run.cases()
        names = [n for n in cases if n not in ('F1', 'F1_A')]
        sweeps[directory] = analyse(run, cases, names)
    C.dump(C.OUT / 'conventional_rate.json', dict(definition=__doc__, points=PTS, kh2=kh2, wavenumber=sweeps))

    g = lambda s, d=2: 'n/a' if s is None else f"{s['median']:.{d}f} [{s['min']:.{d}f}, {s['max']:.{d}f}]"
    L = ['# The removal rate under streamwise-periodic heating against the conventional uniform-heating rate', '',
         'Conventional rate: local rate of the uniform-heat-flux scalar in the same velocity field. Band 5 <= y+ <= 60.',
         'kh = 2 entries are the median over R1-R6 with the range in brackets.', '',
         '## Band rate over the conventional rate with the same weights (and over the pair\'s own uniform member)', '',
         '| case | streamwise: over conventional | over own uniform member | wall-normal: over conventional | over own uniform member |', '|---|---|---|---|---|']
    for name in C.MODULATED + C.UNIFORM + ('F1_B',):
        e = kh2[name]
        L.append(f"| {name} | {g(e['over_conventional_x'])} | {g(e.get('over_own_uniform_x'))} | {g(e['over_conventional_y'])} | {g(e.get('over_own_uniform_y'))} |")
    L += ['', '## Flux rebuilt from its measured drive with a real rate from uniform heating, kh = 2: relative error | amplitude | phase (deg)', '',
          '| case | streamwise, own uniform member | streamwise, conventional | streamwise, 2.3 eps/<uu> | wall-normal, own uniform member | wall-normal, conventional |', '|---|---|---|---|---|---|']
    cell = lambda e, key: 'n/a' if key not in e else f"{g(e[key]['error'])} / {g(e[key]['amplitude'])} / {g(e[key]['phase'], 1)}"
    for name in C.MODULATED:
        e = kh2[name]
        L.append(f"| {name} | {cell(e, 'rebuilt_own_uniform_x')} | {cell(e, 'rebuilt_conventional_x')} | {cell(e, 'rebuilt_law_x')} | {cell(e, 'rebuilt_own_uniform_y')} | {cell(e, 'rebuilt_conventional_y')} |")
    L += ['', '## Against the heating wavenumber', '',
          '| case | kh | rate x over conventional | rate y over conventional | flux x from drive, own uniform: error / amplitude / phase | flux x, conventional | flux x, 2.3 eps/<uu> | flux y, conventional |',
          '|---|---|---|---|---|---|---|---|']
    c2 = lambda r, key: 'n/a' if key not in r else f"{r[key]['error']:.2f} / {r[key]['amplitude']:.2f} / {r[key]['phase']:+.1f}"
    for directory, block in sweeps.items():
        for name, r in sorted(block.items(), key=lambda kv: (kv[0].rstrip('0123456789p._'), kv[1]['kh'])):
            if r['kh'] == 0:
                continue
            L.append(f"| {directory}:{name} | {r['kh']} | {r['over_conventional_x']:.2f} | {r['over_conventional_y']:.2f} | {c2(r, 'rebuilt_own_uniform_x')} | "
                     f"{c2(r, 'rebuilt_conventional_x')} | {c2(r, 'rebuilt_law_x')} | {c2(r, 'rebuilt_conventional_y')} |")
    L += ['', '## Amplitude over the equilibrium flux for the same drive (drive / conventional rate), lag behind the drive and behind total production (deg), local rate range over 5 <= y+ <= 60', '',
          '| case | kh | wavelength (wall units) | amplitude over equilibrium | over production / rate | lag behind drive | lag behind production | fraction of a wavelength | local rate over conventional, range | local phase range (deg) |',
          '|---|---|---|---|---|---|---|---|---|---|']
    for directory, block in sweeps.items():
        for name, r in sorted(block.items(), key=lambda kv: (kv[0].rstrip('0123456789p._'), kv[1]['kh'])):
            if r['kh'] == 0:
                continue
            L.append(f"| {directory}:{name} | {r['kh']} | {2 * np.pi / r['kh'] * 180:.0f} | {r['gain_x']:.3f} | {r['gain_production_x']:.3f} | {r['lag_behind_drive_x']:.1f} | "
                     f"{r['lag_behind_production_x']:.1f} | {r['lag_behind_production_x'] / 360:.3f} | {r['local_ratio_range_x'][0]:.2f} to {r['local_ratio_range_x'][1]:.2f} | "
                     f"{r['local_phase_range_x'][0]:.0f} to {r['local_phase_range_x'][1]:.0f} |")
    L += ['', '## Excess of the streamwise band rate over the conventional one, by part (u_tau/h), kh = 2, median over R1-R6', '',
          '| case | total excess | dissipation | slow pressure | rapid pressure |', '|---|---|---|---|---|']
    for name in C.MODULATED:
        e = kh2[name]
        tot = sum(e[f'excess_{q}_x']['median'] for q in ('dissipation', 'slow', 'rapid'))
        L.append(f"| {name} | {tot:+.2f} | {e['excess_dissipation_x']['median']:+.2f} | {e['excess_slow_x']['median']:+.2f} | {e['excess_rapid_x']['median']:+.2f} |")
    L += ['', '## Local streamwise rate over the conventional local rate | phase of the local rate (deg), at y+ = ' + ', '.join(str(p) for p in PTS), '']
    for name in ('ref1', 'dev1_k0p5', 'dev1_k1', 'dev1_k2', 'dev1_k4', 'ref6', 'dev6_k0p5', 'dev6_k2', 'wall_ref', 'wall_dev_k0p5', 'wall_dev_k2', 'wall_dev_k4'):
        r = sweeps['wavenumber_sweep'].get(name)
        if r:
            L.append(f"- {name}: " + ', '.join(f'{v:.2f}' for v in r['local_ratio_x']) + ' | ' + ', '.join(f'{v:.1f}' for v in r['local_phase_x']))
    text = '\n'.join(L) + '\n'
    (C.OUT / 'conventional_rate.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
