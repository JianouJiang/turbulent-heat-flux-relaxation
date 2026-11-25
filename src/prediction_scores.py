"""Comparison of the DNS of a run with the predictions recorded for it beforehand (predictions.py).

    python3 src/prediction_scores.py <run> [<sha256 of predictions npz> <sha256 of predictions json>]

    python3 src/prediction_scores.py long_waves
    python3 src/prediction_scores.py re_tau_395_blocks_1_16      (the first comparison, first 36 h/u_tau of averaging)
    python3 src/prediction_scores.py re_tau_395                  (the same realization averaged over 72 h/u_tau)

The recorded prediction files are read from data/dns_moments/recorded_predictions/; the module refuses to compare
if their SHA-256 digests differ from those recorded in data/dns_moments_manifest.json (and from the two digests of
the command line, when given). Scores over 5 <= y+ <= 60 of the heated-wall side: relative error, amplitude ratio
and phase of each flux for each closure; band rate over the conventional rate, with its 95% half-width from 60
resamplings of the blocks of the run; flux rebuilt from the measured drive with the conventional rate; wall heat
flux of the heated wall against the coupled closures, the solution without turbulent flux and the Leveque solution.
Each recorded interval and statement of the prediction file is then checked, as worded; a check marked
"not recorded, for information" is listed and not counted.

The first comparisons of long_waves and re_tau_395_blocks_1_16 were scored with an earlier version of this module,
which accepted either relaxation closure as the closure with the smallest error, added 0.03 to both ends of the
closure-error interval and left the volumetric source out of that interval; its case rows are identical to those
written here, and its checks are kept in data/first_scoring/ (read by prediction_statements.py).

Outputs: results/prediction_scores_<run>.{json,md}.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from wall_heat_flux import wall_flux  # noqa: E402
from conventional_rate import analyse  # noqa: E402

APRIORI = ('REL-CONV', 'REL-CONST', 'ALG', 'GGDH-PUB', 'EDD-PRT')
COUPLED = ('REL-CONV', 'REL-CONST', 'ALG', 'EDD-PRT', 'LAM')


def family(name):
    return 'heated wall' if name.startswith('wall') else ('volumetric source' if name.startswith('src') else 'prescribed profile ' + name.split('_k')[0].replace('dev', 'm = '))


def recorded_digests(tag):
    """SHA-256 digests (npz, json) of the predictions recorded for a run, from data/dns_moments_manifest.json."""
    files = json.loads((C.ROOT / 'data' / 'dns_moments_manifest.json').read_text())['recorded_predictions']['files']
    return files[f'predictions_{tag}.npz'], files[f'predictions_{tag}.json']


def main(tag, sha_npz=None, sha_json=None):
    npz = C.RECORDED / f'predictions_{tag}.npz'; js = C.RECORDED / f'predictions_{tag}.json'
    if not npz.is_file() or not js.is_file():
        sys.exit(f'{C.RECORDED}: predictions_{tag}.npz/.json missing; run `python3 -I data/fetch_dns_moments.py recorded_predictions`')
    recorded = recorded_digests(tag)
    got = (hashlib.sha256(npz.read_bytes()).hexdigest(), hashlib.sha256(js.read_bytes()).hexdigest())
    if got != recorded or (sha_npz is not None and (sha_npz, sha_json) != got):
        sys.exit('the prediction files differ from the recorded digests; refusing to compare')
    sha_npz, sha_json = got
    P = np.load(npz); meta = json.loads(js.read_text())
    run = C.Run(C.RUNS / tag); cases = run.cases()
    w = run.band(); idx = w > 0; ww = w[idx]
    names = sorted(meta['modulated_cases'], key=lambda n: (family(n), cases[n]['k']))
    conventional = analyse(run, cases, names)
    boot = C.bootstrap(run, lambda cs: {f'{n}|{c}': analyse(run, cs, [n])[n][f'over_conventional_{c}'] for n in names for c in 'xy'}, 60,
                       keys=names + ['F1_A', 'wall_ref'] + [f'ref{m}' for m in range(1, 9)])
    rows = {}
    for n in names:
        f = cases[n]; row = dict(kh=f['k'], family=family(n))
        for c in 'xy':
            row[f'rate_over_conventional_{c}'] = conventional[n][f'over_conventional_{c}']; row[f'rate_bootstrap_{c}'] = boot[f'{n}|{c}']
            row[f'rebuilt_error_{c}'] = conventional[n][f'rebuilt_conventional_{c}']['error']
            row[f'gain_{c}'] = conventional[n][f'gain_{c}']; row[f'lag_{c}'] = conventional[n][f'lag_behind_drive_{c}']
            row[f'local_ratio_range_{c}'] = conventional[n][f'local_ratio_range_{c}']
            if f'over_own_uniform_{c}' in conventional[n]:
                row[f'rate_over_own_uniform_{c}'] = conventional[n][f'over_own_uniform_{c}']
        for label in APRIORI:
            for i, c in ((0, 'x'), (1, 'y')):
                q = P[f'apriori|{n}|{label}|q{c}'][idx]; qm = f['q'][i][idx]
                row[f'{label}|error_{c}'] = C.rel(ww, q, qm); row[f'{label}|amplitude_{c}'] = float(C.norm(ww, q) / C.norm(ww, qm))
                row[f'{label}|phase_{c}'] = float(C.phase(ww, q, qm))
        if n.startswith('wall'):
            H = wall_flux(run, f); row['wall'] = dict(amplitude=float(abs(H)), phase=float(np.angle(H) * C.DEG))
            for label in COUPLED:
                Hp = complex(P[f'coupled|{n}|{label}|H'])
                row['wall'][label] = dict(amplitude_ratio=float(abs(Hp) / abs(H)), phase_difference=float(np.angle(Hp / H) * C.DEG))
                for i, c in ((0, 'x'), (1, 'y')):
                    row[f'coupled|{label}|error_{c}'] = C.rel(ww, P[f'coupled|{n}|{label}|q{c}'][idx], f['q'][i][idx])
                T = P[f'coupled|{n}|{label}|T']; half = run.hc * run.lower
                row[f'coupled|{label}|temperature'] = float(np.sqrt(np.sum(half * abs(T - f['T']) ** 2) / np.sum(half * abs(f['T']) ** 2)))
            lev = meta['heated_wall_coupled'][n]['leveque']
            row['wall']['Leveque'] = dict(amplitude_ratio=float(lev / abs(H)), phase_difference=float(30.0 - np.angle(H) * C.DEG))
        rows[n] = row
    # ---- checks of the recorded intervals and statements
    iv = meta['intervals']; checks = []

    def check(title, values, lo, hi):
        bad = {n: round(v, 3) for n, v in values.items() if not (lo <= v <= hi)}
        checks.append(dict(statement=title, interval=[lo, hi], n=len(values), range=[min(values.values()), max(values.values())] if values else None,
                           outside=bad, met=not bad))
    sel = lambda fam: {n: rows[n]['rate_over_conventional_x'] for n in names if rows[n]['family'].startswith(fam)}
    lim = meta['uniform_members']
    rx = iv['rate_over_conventional_x']
    if sel('prescribed'):
        check('band rate over conventional, streamwise, prescribed profiles', sel('prescribed'), *rx['prescribed_profiles']['interval'])
        own = {}
        for n in sel('prescribed'):
            u = 'ref' + n.split('_k')[0][3:]
            lo, hi = sorted((lim[u]['rate_over_conventional_x'], 1.13))
            own[n] = (rows[n]['rate_over_conventional_x'], lo - 0.03, hi + 0.03)
        bad = {n: round(v, 3) for n, (v, lo, hi) in own.items() if not lo <= v <= hi}
        checks.append(dict(statement='each prescribed-profile case between its own uniform member and 1.13, within 0.03', n=len(own), outside=bad, met=not bad))
    if sel('heated') and rx['heated_wall'].get('interval'):
        check('band rate over conventional, streamwise, heated wall', sel('heated'), *rx['heated_wall']['interval'])
    wu = meta.get('wall_unit_collapse')
    if wu:
        for key, stat, tol in (('rate_x', 'rate_over_conventional_x', wu['tolerance_rate']), ('rate_y', 'rate_over_conventional_y', wu['tolerance_rate']),
                               ('gain_x', 'gain_x', wu['tolerance_gain']), ('lag_x', 'lag_x', wu['tolerance_lag_deg'])):
            scored = {n: (rows[n][stat], v[key]) for n, v in wu['cases'].items() if v and v['inside_range']}
            for n, v in wu['cases'].items():
                if v:
                    rows[n][f'collapse_{key}'] = v[key]; rows[n]['collapse_inside_range'] = v['inside_range']
            bad = {n: (round(a, 3), round(b, 3)) for n, (a, b) in scored.items() if abs(a - b) > tol}
            dev = [abs(a - b) for a, b in scored.values()]
            checks.append(dict(statement=f'wall-unit collapse of {stat} with the Re_tau = 180 runs at the same k+, within {tol}', n=len(scored),
                               range=[min(dev), max(dev)] if dev else None, outside=bad, met=not bad))
    if sel('volumetric'):
        check('band rate over conventional, streamwise, volumetric source', sel('volumetric'), *rx['volumetric_source']['interval'])
    rb = iv['rebuilt_from_drive_error_x']
    check('flux rebuilt from the measured drive, streamwise error, kh >= 1', {n: rows[n]['rebuilt_error_x'] for n in names if rows[n]['kh'] >= 1}, *rb['interval_kh_1_and_above'])
    check('flux rebuilt from the measured drive, streamwise error, kh < 1', {n: rows[n]['rebuilt_error_x'] for n in names if rows[n]['kh'] < 1}, *rb['interval_below_kh_1'])
    walls = [n for n in names if n.startswith('wall')]
    if walls:
        tol = iv['wall_heat_flux']
        bad = {n: (round(rows[n]['wall']['REL-CONV']['amplitude_ratio'], 3), round(rows[n]['wall']['REL-CONV']['phase_difference'], 1)) for n in walls
               if abs(rows[n]['wall']['REL-CONV']['amplitude_ratio'] - 1) > tol['amplitude_tolerance'] or abs(rows[n]['wall']['REL-CONV']['phase_difference']) > tol['phase_tolerance_deg']}
        checks.append(dict(statement='wall heat flux from the coupled relaxation closure within 5% and 3 degrees', n=len(walls), outside=bad, met=not bad))
        lam = {n: abs(rows[n]['wall']['LAM']['amplitude_ratio'] - 1) for n in sorted(walls, key=lambda n: rows[n]['kh'])}
        checks.append(dict(statement='the solution without turbulent flux departs from the DNS as the wave lengthens', values={n: round(v, 3) for n, v in lam.items()},
                           met=all(a >= b for a, b in zip(list(lam.values()), list(lam.values())[1:]))))
    # The statements below are scored as they were recorded: REL-CONV itself must have the smallest error; the interval
    # for its error has no tolerance and applies to every modulated case with kh >= 0.25, the volumetric source
    # included (its uniform partner is the uniform volumetric heating F1_B). The first scoring had accepted either
    # relaxation closure, added 0.03 and left the source out (its checks: data/first_scoring/).
    best = {}; factor = {}
    for n in names:
        if rows[n]['kh'] >= 0.25:
            for c in 'xy':
                e = {label: rows[n][f'{label}|error_{c}'] for label in APRIORI}
                best[f'{n}|{c}'] = min(e, key=e.get)
                if rows[n]['kh'] >= 1:
                    factor[f'{n}|{c}'] = e['ALG'] / e['REL-CONV']
    bad = {k: v for k, v in best.items() if v != 'REL-CONV'}
    checks.append(dict(statement='REL-CONV has the smallest error of the five closures at kh >= 0.25', n=len(best), misses=len(bad), outside=bad, met=not bad))
    either = {k: v for k, v in best.items() if v not in ('REL-CONV', 'REL-CONST')}
    checks.append(dict(statement='not recorded, for information: one of the two relaxation closures has the smallest error at kh >= 0.25', n=len(best), misses=len(either),
                       outside=either, met=not either, recorded=False))
    bad = {k: round(v, 2) for k, v in factor.items() if v < 2}
    checks.append(dict(statement='without advection the error is at least twice as large, kh >= 1', n=len(factor), misses=len(bad),
                       range=[min(factor.values()), max(factor.values())] if factor else None, outside=bad, met=not bad))
    hi = {}
    for n in names:
        if rows[n]['kh'] >= 0.25:
            u = 'wall_ref' if n.startswith('wall') else ('F1_B' if n.startswith('src') else 'ref' + n.split('_k')[0][3:])
            for c in 'xy':
                hi[f'{n}|{c}'] = (rows[n][f'REL-CONV|error_{c}'], lim[u][f'REL-CONV|error_{c}'])
    bad = {k: (round(v, 4), round(u, 4)) for k, (v, u) in hi.items() if not (min(u, 0.35) <= v <= max(u, 0.35))}
    checks.append(dict(statement='error of REL-CONV between its error on the uniform member and 0.35', n=len(hi), misses=len(bad), outside=bad, met=not bad))
    out = dict(run=tag, prediction_hashes=dict(npz=sha_npz, json=sha_json), cases=rows, checks=checks)
    C.dump(C.OUT / f'prediction_scores_{tag}.json', out)

    L = [f'# {tag}: DNS against the predictions recorded beforehand', '',
         f'Prediction files: npz {sha_npz[:16]}…, json {sha_json[:16]}… (SHA-256 as recorded in data/dns_moments_manifest.json). Band 5 <= y+ <= 60.', '',
         f"Recorded statements that held: {sum(c['met'] for c in checks if c.get('recorded', True))} of {sum(1 for c in checks if c.get('recorded', True))}.", '', '## Checks', '',
         '| statement | met | found | outside |', '|---|---|---|---|']
    for c in checks:
        found = f"{c['range'][0]:.3f}–{c['range'][1]:.3f} (interval {c['interval'][0]:.2f}–{c['interval'][1]:.2f}, n = {c['n']})" if c.get('range') and c.get('interval') else (
            f"{c['range'][0]:.2f}–{c['range'][1]:.2f} (n = {c['n']})" if c.get('range') else (str(c.get('values', '')) or f"n = {c.get('n')}"))
        if 'misses' in c and not c.get('range'):
            found = f"{c['misses']} of {c['n']} rows outside"
        L.append(f"| {c['statement']} | {'yes' if c['met'] else '**no**'} | {found} | {c.get('outside') or ''} |")
    if wu:
        L += ['', '## Collapse in wall units: found (predicted from Re_tau = 180 at the same k+)', '',
              '| case | kh | k+ | rate/conventional x | y | gain x | lag x (deg) | k+ inside the Re_tau = 180 range |', '|---|---|---|---|---|---|---|---|']
        for n in names:
            r = rows[n]
            if 'collapse_rate_x' in r:
                L.append(f"| {r['family']} | {r['kh']} | {r['kh'] / run.re:.5f} | {r['rate_over_conventional_x']:.3f} ({r['collapse_rate_x']:.3f}) | {r['rate_over_conventional_y']:.3f} ({r['collapse_rate_y']:.3f}) | "
                         f"{r['gain_x']:.3f} ({r['collapse_gain_x']:.3f}) | {r['lag_x']:.1f} ({r['collapse_lag_x']:.1f}) | {'yes' if r['collapse_inside_range'] else 'no'} |")
    L += ['', '## Rate under modulation against the conventional rate, and the flux rebuilt from its drive', '',
          '| case | kh | rate/conventional x (±) | y (±) | local ratio x, range | rebuilt error x | y | gain x | lag x (deg) |', '|---|---|---|---|---|---|---|---|---|']
    for n in names:
        r = rows[n]
        L.append(f"| {r['family']} | {r['kh']} | {r['rate_over_conventional_x']:.3f} ({r['rate_bootstrap_x']:.3f}) | {r['rate_over_conventional_y']:.3f} ({r['rate_bootstrap_y']:.3f}) | "
                 f"{r['local_ratio_range_x'][0]:.2f}–{r['local_ratio_range_x'][1]:.2f} | {r['rebuilt_error_x']:.3f} | {r['rebuilt_error_y']:.3f} | {r['gain_x']:.3f} | {r['lag_x']:.1f} |")
    L += ['', '## Closures given the mean temperature: relative error, streamwise / wall-normal', '', '| case | kh | ' + ' | '.join(APRIORI) + ' |', '|---|---|' + '---|' * len(APRIORI)]
    for n in names:
        r = rows[n]
        L.append(f"| {r['family']} | {r['kh']} | " + ' | '.join(f"{r[f'{lab}|error_x']:.2f} / {r[f'{lab}|error_y']:.2f}" for lab in APRIORI) + ' |')
    if walls:
        L += ['', '## Heated wall: wall heat flux predicted from the boundary condition, over DNS (amplitude ratio, phase difference in degrees)', '',
              '| kh | DNS amplitude, phase | ' + ' | '.join(COUPLED) + ' | Leveque |', '|---|---|' + '---|' * (len(COUPLED) + 1)]
        for n in sorted(walls, key=lambda n: rows[n]['kh']):
            r = rows[n]['wall']
            L.append(f"| {rows[n]['kh']} | {r['amplitude']:.4f}, {r['phase']:.1f} | " + ' | '.join(f"{r[lab]['amplitude_ratio']:.3f}, {r[lab]['phase_difference']:+.1f}" for lab in COUPLED)
                     + f" | {r['Leveque']['amplitude_ratio']:.3f}, {r['Leveque']['phase_difference']:+.1f} |")
        L += ['', 'Coupled solutions: error of the temperature / streamwise flux / wall-normal flux', '', '| kh | ' + ' | '.join(COUPLED) + ' |', '|---|' + '---|' * len(COUPLED)]
        for n in sorted(walls, key=lambda n: rows[n]['kh']):
            r = rows[n]
            L.append(f"| {r['kh']} | " + ' | '.join(f"{r[f'coupled|{lab}|temperature']:.2f} / {r[f'coupled|{lab}|error_x']:.2f} / {r[f'coupled|{lab}|error_y']:.2f}" for lab in COUPLED) + ' |')
    (C.OUT / f'prediction_scores_{tag}.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main(*sys.argv[1:4])
