"""Compare six closure predictions across wavenumbers and heating families at Re_tau = 180 and 395. Each band uses every eligible case at both Reynolds numbers. The dimensional example uses air with nu = 1.5e-5 m^2/s and u_tau = 0.3 m/s."""
from pathlib import Path
import hashlib
import json
import math

import channel_moments as C

HERE = Path(__file__).resolve().parent
NODE = HERE.parent
RESULTS_DIR = C.OUT
RUNS = (('long_waves', 180.0), ('re_tau_395', 395.0))
CLOSURES = ('QUAD', 'ALG', 'GGDH-PUB', 'EDD-PRT', 'REL-CONV', 'REL-CONST')
WALL_UNIT_MM = 1.5e-5 / 0.3 * 1e3          # nu/u_tau in mm for air
SHORT = 1508.5                              # src/numbers/numbers_fig07.py, SHORT
BANDS = (('lambda+ >= 4000', 4000.0, math.inf), ('1000 <= lambda+ < 4000', 1000.0, 4000.0), ('lambda+ < 1000', 0.0, 1000.0))
JOINED = {'wall_dev': 'heated wall', 'src': 'volumetric source', 'dev1': 'prescribed profile m = 1'}


def joined_family(name):
    stem = name.split('_k')[0]
    return JOINED.get(stem)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rng(v):
    return dict(min=min(v), max=max(v), n=len(v)) if v else None


def main():
    files = {f'prediction_scores_{t}.json': RESULTS_DIR / f'prediction_scores_{t}.json' for t, _ in RUNS}
    files['quadratic_form.json'] = RESULTS_DIR / 'quadratic_form.json'
    data = {k: json.loads(p.read_text()) for k, p in files.items()}
    a10 = data['quadratic_form.json']
    cases, controls = [], {}
    for tag, re_tau in RUNS:
        b = data[f'prediction_scores_{tag}.json']['cases']
        qa = a10['runs'][tag]['cases']
        assert set(b) == set(qa), tag
        ctrl = a10['runs'][tag]['uniform_control']
        controls[tag] = {c: dict(amp_x=ctrl[c]['amplitude_x'], err_x=ctrl[c]['error_x'], err_y=ctrl[c]['error_y']) for c in CLOSURES}
        for n, row in b.items():
            lam = 2 * math.pi / row['kh'] * re_tau
            vals = {'QUAD': dict(amp_x=qa[n]['amp_x'], err_x=qa[n]['x'], err_y=qa[n]['y'])}
            for c in CLOSURES[1:]:
                vals[c] = dict(amp_x=row[f'{c}|amplitude_x'], err_x=row[f'{c}|error_x'], err_y=row[f'{c}|error_y'])
            assert abs(qa[n]['wavelength_plus'] - lam) < 1e-9 * lam
            cases.append(dict(run=tag, Re_tau=re_tau, case=n, kh=row['kh'], lambda_plus=lam, lambda_mm=lam * WALL_UNIT_MM,
                              family=row['family'], joined_family=joined_family(n), values=vals))
    assert len(cases) == 38, len(cases)

    def band_rows(lo, hi):
        return [c for c in cases if lo <= c['lambda_plus'] < hi]

    bands = {}
    for label, lo, hi in BANDS + (('short waves, lambda+ <= 1508.5', 0.0, SHORT),):
        sel = band_rows(lo, hi) if 'short' not in label else [c for c in cases if c['lambda_plus'] <= SHORT]
        bands[label] = dict(n_cases=len(sel), lambda_plus=rng([c['lambda_plus'] for c in sel]), lambda_mm=rng([c['lambda_mm'] for c in sel]),
                            by_run={t: sum(c['run'] == t for c in sel) for t, _ in RUNS},
                            closures={cl: {k: rng([c['values'][cl][k] for c in sel]) for k in ('amp_x', 'err_x', 'err_y')} for cl in CLOSURES})
    # consistency with the macros the text prints now (same files, same selection)
    short = [c for c in cases if c['lambda_plus'] <= SHORT]
    printed_consistency = dict(
        nCcShortLam=[min(c['lambda_plus'] for c in short), max(c['lambda_plus'] for c in short)],
        nCcQuadAmpShort=[bands['short waves, lambda+ <= 1508.5']['closures']['QUAD']['amp_x'][k] for k in ('min', 'max')],
        nCcConstAmpShort=[bands['short waves, lambda+ <= 1508.5']['closures']['REL-CONST']['amp_x'][k] for k in ('min', 'max')])
    # pairwise tally of F2 and the heated-wall trend
    tally = {comp: sum(c['values']['REL-CONST'][f'err_{comp}'] < c['values']['REL-CONV'][f'err_{comp}'] for c in cases) for comp in 'xy'}
    ties = {comp: sum(c['values']['REL-CONST'][f'err_{comp}'] == c['values']['REL-CONV'][f'err_{comp}'] for c in cases) for comp in 'xy'}
    walls = sorted((c for c in cases if c['case'].startswith('wall')), key=lambda c: -c['lambda_plus'])
    wall_rows = [dict(run=c['run'], case=c['case'], kh=c['kh'], lambda_plus=c['lambda_plus'], lambda_mm=c['lambda_mm'],
                      err_x_two_constants=c['values']['REL-CONST']['err_x'], err_x_rate_profiles=c['values']['REL-CONV']['err_x'],
                      rate_profiles_minus_two_constants=c['values']['REL-CONV']['err_x'] - c['values']['REL-CONST']['err_x'],
                      closer='two rate constants' if c['values']['REL-CONST']['err_x'] < c['values']['REL-CONV']['err_x'] else 'rate profiles r0(y)')
                 for c in walls]
    trend = {}
    for label, lo, hi in BANDS:
        sel = [r for r in wall_rows if lo <= r['lambda_plus'] < hi]
        if sel:
            trend[label] = dict(n=len(sel), mean_err_x_two_constants=sum(r['err_x_two_constants'] for r in sel) / len(sel),
                                mean_err_x_rate_profiles=sum(r['err_x_rate_profiles'] for r in sel) / len(sel))
    tx10 = {f"kh = {r['kh']:g}": dict(two_constants=r['err_x_two_constants'], rate_profiles=r['err_x_rate_profiles'], lambda_plus=r['lambda_plus'])
            for r in wall_rows if r['run'] == 're_tau_395' and r['kh'] in (9.0, 13.0)}
    assert len(tx10) == 2
    out = dict(definition=__doc__, inputs={k: dict(file=f'results/{k}', sha256=sha(p)) for k, p in files.items()},
               wall_unit_mm=WALL_UNIT_MM, closures=list(CLOSURES), cases=cases, uniform_controls=controls, bands=bands,
               printed_consistency=printed_consistency,
               pairwise_two_constants_vs_rate_profiles=dict(lower_error_cases=tally, ties=ties, n_cases=len(cases)),
               heated_wall=wall_rows, heated_wall_band_means=trend, heated_wall_short_waves=tx10,
               joined_families={t: {f: sorted((c['case'] for c in cases if c['run'] == t and c['joined_family'] == f), key=lambda n: n)
                                    for f in JOINED.values()} for t, _ in RUNS},
               unjoined={t: sorted(c['case'] for c in cases if c['run'] == t and c['joined_family'] is None) for t, _ in RUNS})
    C.OUT.mkdir(parents=True, exist_ok=True)
    (C.OUT / 'wavelength_comparison.json').write_text(json.dumps(out, indent=1) + '\n')
    L = ['# Figure 10 closure comparisons: per closure against the heating wavelength', '',
         f'38 modulated cases (25 at Re_tau = 180, 13 at 395, full average); one wall unit = {WALL_UNIT_MM:.3f} mm (air, u_tau = 0.3 m/s).', '',
         '## Streamwise amplitude, closure over DNS: range per wavelength band', '',
         '| band | n | lambda+ | mm | ' + ' | '.join(CLOSURES) + ' |', '|---|---|---|---|' + '---|' * len(CLOSURES)]
    for label, b in bands.items():
        L.append(f"| {label} | {b['n_cases']} | {b['lambda_plus']['min']:.0f}-{b['lambda_plus']['max']:.0f} | "
                 f"{b['lambda_mm']['min']:.1f}-{b['lambda_mm']['max']:.1f} | " +
                 ' | '.join(f"{b['closures'][c]['amp_x']['min']:.2f}-{b['closures'][c]['amp_x']['max']:.2f}" for c in CLOSURES) + ' |')
    L += ['', '| uniform control | ' + ' | '.join(CLOSURES) + ' |', '|---|' + '---|' * len(CLOSURES)]
    for t, _ in RUNS:
        L.append(f'| {t} | ' + ' | '.join(f"{controls[t][c]['amp_x']:.2f}" for c in CLOSURES) + ' |')
    for comp, title in (('err_x', 'streamwise'), ('err_y', 'wall-normal')):
        L += ['', f'## Relative profile error of the {title} flux: range per band', '',
              '| band | ' + ' | '.join(CLOSURES) + ' |', '|---|' + '---|' * len(CLOSURES)]
        for label, b in bands.items():
            L.append(f'| {label} | ' + ' | '.join(f"{b['closures'][c][comp]['min']:.2f}-{b['closures'][c][comp]['max']:.2f}" for c in CLOSURES) + ' |')
    L += ['', f"## Two rate constants against the rate profiles r0(y): lower error in {tally['x']} of 38 (streamwise) and "
          f"{tally['y']} of 38 (wall-normal); ties {ties}", '',
          '| run | case | kh | lambda+ | mm | error x, two constants | error x, rate profiles | closer |', '|---|---|---|---|---|---|---|---|']
    for r in wall_rows:
        L.append(f"| {r['run']} | {r['case']} | {r['kh']:g} | {r['lambda_plus']:.0f} | {r['lambda_mm']:.1f} | {r['err_x_two_constants']:.3f} | "
                 f"{r['err_x_rate_profiles']:.3f} | {r['closer']} |")
    L += ['', 'Consistency with the printed macros (same selection): ' + json.dumps(printed_consistency)]
    (C.OUT / 'wavelength_comparison.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
