"""Populations and the reference profile behind statements about the conventional rate.

    python3 src/conventional_rate_checks.py        (reads the moments and the results files)

Writes results/conventional_rate_checks.json. It states, from the files that produced them, which runs and which
operation give five statements of the paper, and adds one number.

  reference   Sec. II C: the conventional rate profile r_0(y) of each component is the real local rate Re(-D_i/q_i)
              of the uniform-heat-flux scalar of the same run, set to that scalar's real band rate r_b where q_i = 0
              and clipped to [0, 3 r_b] (conventional_rate.bounded; not smoothed). For every run of Table I and both
              components: the band heights where the clip acts (raw rate below zero or above 3 r_b), their largest y+,
              and the number of band heights where q_i = 0. Printed: the clip acts in the band only on the wall-normal
              rate, below y+ = <largest height rounded up>.
  conventions Sec. II C and Fig. 6(c): the wall-normal band rate ratio of every modulated case at Re_tau = 395 with
              the raw and with the bounded profile, and the recorded Re_tau = 180 reference (the interpolation in
              log k+ of predictions.reference_curves) rebuilt with each profile: the collapse test under either
              convention used at both Reynolds numbers. Recorded, not printed.
  prod_alone  Sec. IV B: the rows of lag_decomposition.json behind 'exceeds ||q_x||_w by 21-85%': the runs that file
              holds, the rows at kh = 0.5 and 1, their excess 100 (||P_x/(ikU(y) + r_b)||_w/||q_x||_w - 1) =
              100 (gain_first_order_x/gain_x - 1), with r_b the real band rate of each scalar's uniform member.
  quadrature  Sec. IV A: the part no real rate can represent, ||Im(r_c) q_x||_w/||D_x||_w, as the median over R1-R6
              of each of the eight prescribed profiles at kh = 2 (removal_relaxation.json), beside the bulk cases of
              the long waves of R1 and of Re_tau = 395 (long_run_profiles_<run>.json).
  wall_heat_flux_coupled
              Sec. V A: the coupled heated-wall comparison of wall_heat_flux.json, which is the heated wall at twelve
              wavenumbers of R1 only; eddy diffusivity (EDD) and relaxation (REL), both calibrated on that run's
              uniform member: wall-normal flux errors at kh <= 3 and the variance production at every wave.
  largest     Sec. IV A and the note of nLdBulkDepMax: the bulk case of largest |R - 1| in sign_and_ranking_checks.json.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from conventional_rate import bounded, weighted  # noqa: E402
from predictions import REFERENCE_RUNS, family  # noqa: E402

RESULTS_DIR = C.OUT
J = lambda n: json.loads(((C.RECORDED if n.startswith('predictions_') else RESULTS_DIR) / n).read_text())   # recorded predictions or results
# every run of Table I, by its row label
TABLE_I = [(f'R{s - 707100}', f'realization_{s - 707100}') for s in C.SEEDS] + [
    ('R7, double precision', 'realization_7_double'), ('R1, dense wall set', 'wall_twelve_wavenumbers'),
    ('R1, long waves', 'long_waves'), ('R1, refined grid', 'wall_twelve_wavenumbers_fine_grid'), ('R6, wavenumber sweep', 'wavenumber_sweep'),
    ('new, half-size box', 'small_box'), ('new, second Re_tau', 're_tau_395')]


def raw(run, f, i):
    w = run.band(); rb = C.band_rate(w, f, i).real
    return np.nan_to_num(C.local_rate(f, i).real, nan=rb)


def ratio(run, f, fc, i, profile):
    w = run.band()
    return float(C.band_rate(w, f, i).real / weighted(w, f, i, profile))


out = dict(definition=__doc__)

# ------------------------------------------------------------------ reference: where the bound acts
ref = {}
for label, d in TABLE_I:
    run = C.Run(C.RUNS / d); fc = run.cases(keys=['F1_A'])['F1_A']; w = run.band(); band = w > 0
    row = dict(row=label, run=d, Re_tau=run.re)
    for i, c in ((0, 'x'), (1, 'y')):
        rb = C.band_rate(w, fc, i).real; r = raw(run, fc, i)
        low, high = band & (r < 0), band & (r > 3 * rb)
        hit = low | high
        row[c] = dict(band_rate=rb, n_band=int(band.sum()), n_below_zero=int(low.sum()), n_above_three=int(high.sum()),
                      heights=[float(v) for v in run.yp[hit]], largest_height=float(run.yp[hit].max()) if hit.any() else None,
                      raw_over_band_rate_at_clipped=[float(v) for v in (r[hit] / rb)],
                      n_undefined_in_band=int(np.sum(band & (np.abs(fc['q'][i]) == 0))),
                      bounded_equals_conventional_rate=bool(np.array_equal(np.clip(r, 0.0, 3 * rb), bounded(run, fc, i))))
    ref[d] = row
hy = [r['y']['largest_height'] for r in ref.values() if r['y']['largest_height'] is not None]
out['reference'] = dict(runs=ref, n_runs=len(ref),
                        streamwise_clipped_anywhere=any(r['x']['n_below_zero'] + r['x']['n_above_three'] for r in ref.values()),
                        wall_normal_clipped_in_every_run=all(r['y']['n_above_three'] > 0 for r in ref.values()),
                        wall_normal_below_zero_anywhere=any(r['y']['n_below_zero'] for r in ref.values()),
                        undefined_in_band_anywhere=any(r[c]['n_undefined_in_band'] for r in ref.values() for c in 'xy'),
                        largest_clipped_height=max(hy), largest_clipped_height_up=math.ceil(max(hy)),
                        lowest_band_height=min(min(r['y']['heights']) for r in ref.values()))

# ------------------------------------------------------------------ conventions: the wall-normal collapse with either profile
curves = {}
for d in REFERENCE_RUNS:
    run = C.Run(C.RUNS / d); cs = run.cases(); fc = cs['F1_A']
    prof = {'raw': raw(run, fc, 1), 'bounded': bounded(run, fc, 1)}
    for n, f in cs.items():
        if f['k'] == 0:
            continue
        curves.setdefault(family(n), []).append(dict(kplus=f['k'] / run.re, run=d, **{t: ratio(run, f, fc, 1, p) for t, p in prof.items()}))
ref180 = {}
for fam, rows in curves.items():
    kp = sorted({round(r['kplus'], 9) for r in rows})
    ref180[fam] = dict(kplus=kp, **{t: [float(np.mean([r[t] for r in rows if round(r['kplus'], 9) == k])) for k in kp] for t in ('raw', 'bounded')})
run = C.Run(C.RUNS / 're_tau_395'); cs = run.cases(); fc = cs['F1_A']
prof = {'raw': raw(run, fc, 1), 'bounded': bounded(run, fc, 1)}
tol = J('predictions_re_tau_395.json')['wall_unit_collapse']['tolerance_rate']
recorded = J('prediction_scores_re_tau_395.json')['cases']
conv = {}
for n, f in sorted(cs.items()):
    if f['k'] == 0:
        continue
    c = ref180.get(family(n)) or ref180['dev1']
    kp = f['k'] / run.re
    e = dict(kh=float(f['k']), family_used=family(n) if family(n) in ref180 else 'dev1')
    for t, p in prof.items():
        e[f'R_{t}'] = ratio(run, f, fc, 1, p)
        e[f'reference_{t}'] = float(np.interp(np.log(kp), np.log(np.array(c['kplus'])), np.array(c[t])))
        e[f'difference_{t}'] = e[f'R_{t}'] - e[f'reference_{t}']
    e['scored_R'] = recorded[n]['rate_over_conventional_y']; e['recorded_reference'] = recorded[n]['collapse_rate_y']
    conv[n] = e
out['conventions'] = dict(tolerance=tol, cases=conv, n_cases=len(conv),
                          largest_difference={t: max(abs(e[f'difference_{t}']) for e in conv.values()) for t in ('raw', 'bounded')},
                          inside_tolerance={t: all(abs(e[f'difference_{t}']) <= tol for e in conv.values()) for t in ('raw', 'bounded')},
                          bounded_reproduces_scores=max(max(abs(e['R_bounded'] - e['scored_R']), abs(e['reference_bounded'] - e['recorded_reference']))
                                                        for e in conv.values()))

# ------------------------------------------------------------------ prod_alone: the rows of lag_decomposition.json behind 21-85%
lag = J('lag_decomposition.json')['wavenumber']
rows = {}
for d, grp in lag.items():
    for n, e in grp.items():
        if e.get('kh') in (0.5, 1.0) and 'gain_first_order_x' in e:
            rows[f'{d}|{n}'] = dict(run=d, case=n, kh=e['kh'], family=family(n),
                                    excess_pct=100 * (e['gain_first_order_x']['value'] / e['gain_x']['value'] - 1))
ex = [r['excess_pct'] for r in rows.values()]
out['prod_alone'] = dict(runs_in_lag_decomposition=sorted(lag), rows=rows, n_rows=len(rows), range_pct=[min(ex), max(ex)],
                         every_row_of_lag_decomposition_at_kh_le_1=sorted(f'{d}|{n}' for d, g in lag.items() for n, e in g.items() if e.get('kh') is not None and e['kh'] <= 1))

# ------------------------------------------------------------------ quadrature: the medians at kh = 2 and the other samples
removal = J('removal_relaxation.json')['kh2']
med = {f'dev{m}': removal[f'dev{m}']['quadrature_x_force'] for m in range(1, 9)}
bx = {t: {k: v['quadrature_x'] for k, v in J(f'long_run_profiles_{t}.json')['cases'].items() if not k.startswith('wall') and 'quadrature_x' in v}
      for t in ('long_waves', 're_tau_395')}
out['quadrature'] = dict(medians={k: v['median'] for k, v in med.items()}, n_realizations={k: v['n'] for k, v in med.items()},
                         range_of_medians=[min(v['median'] for v in med.values()), max(v['median'] for v in med.values())],
                         range_over_realizations=[min(v['min'] for v in med.values()), max(v['max'] for v in med.values())],
                         long_waves_bulk=bx['long_waves'], long_waves_max=max(bx['long_waves'].values()),
                         re395_bulk=bx['re_tau_395'], re395_max=max(bx['re_tau_395'].values()))

# ------------------------------------------------------------------ wall_heat_flux_coupled: the heated wall at twelve wavenumbers of R1
t = J('wall_heat_flux.json')['coupled']['table']
waves = sorted({k.split('|')[0] for k in t}, key=lambda n: t[f'{n}|EDD']['kh'])
pairs = {n: dict(kh=t[f'{n}|EDD']['kh'], EDD=t[f'{n}|EDD']['flux_y'], REL=t[f'{n}|REL']['flux_y'],
                 vp_EDD=t[f'{n}|EDD']['variance_production'], vp_REL=t[f'{n}|REL']['variance_production']) for n in waves}
sel = {n: p for n, p in pairs.items() if p['kh'] <= 3}
out['wall_heat_flux_coupled'] = dict(run='wall_twelve_wavenumbers', table_waves=list(pairs), n_waves=len(pairs), kh=[p['kh'] for p in pairs.values()],
                      pairs=pairs, n_flux=len(sel), EDD_range=[min(p['EDD'] for p in sel.values()), max(p['EDD'] for p in sel.values())],
                      REL_range=[min(p['REL'] for p in sel.values()), max(p['REL'] for p in sel.values())],
                      EDD_closer_flux_each=all(p['EDD'] < p['REL'] for p in sel.values()),
                      EDD_closer_variance_every_wave=all(abs(p['vp_EDD'] - 1) < abs(p['vp_REL'] - 1) for p in pairs.values()),
                      table_keys_other_runs=[k for k in t if not k.split('|')[0].startswith('wall_k')])

# ------------------------------------------------------------------ largest: the bulk case of largest |R - 1|
cases = J('sign_and_ranking_checks.json')['bulk_signs']['cases']
top = max(cases, key=lambda c: abs(c['R'] - 1))
second = sorted(cases, key=lambda c: -abs(c['R'] - 1))[1]
out['largest'] = dict(n_cases=len(cases), row=top['row'], run=top['run'], realization=top['realization'], case=top['case'],
                      family=top['family'], kh=top['kh'], R=top['R'], departure=abs(top['R'] - 1),
                      next=dict(row=second['row'], realization=second['realization'], case=second['case'], R=second['R']))

C.dump(RESULTS_DIR / 'conventional_rate_checks.json', out)
r = out['reference']
print(f"reference: {r['n_runs']} runs; streamwise clipped anywhere: {r['streamwise_clipped_anywhere']}; wall-normal clipped in every run: "
      f"{r['wall_normal_clipped_in_every_run']} (below zero anywhere: {r['wall_normal_below_zero_anywhere']}); band heights "
      f"{r['lowest_band_height']:.2f}-{r['largest_clipped_height']:.2f} (bound {r['largest_clipped_height_up']}); undefined in band: {r['undefined_in_band_anywhere']}")
c = out['conventions']
print(f"conventions: {c['n_cases']} cases at Re_tau = 395, largest |R - reference| raw {c['largest_difference']['raw']:.6f}, bounded "
      f"{c['largest_difference']['bounded']:.6f} (tolerance {c['tolerance']}; inside: {c['inside_tolerance']}); bounded reproduces the scores to "
      f"{c['bounded_reproduces_scores']:.1e}")
p = out['prod_alone']
print(f"prod_alone: runs {p['runs_in_lag_decomposition']}, {p['n_rows']} rows, {p['range_pct'][0]:.4f}-{p['range_pct'][1]:.4f}%")
q = out['quadrature']
print(f"quadrature: medians {q['range_of_medians'][0]:.6f}-{q['range_of_medians'][1]:.6f}; long waves max {q['long_waves_max']:.6f}; 395 max {q['re395_max']:.6f}")
a = out['wall_heat_flux_coupled']
print(f"wall_heat_flux_coupled: {a['n_waves']} waves, {a['n_flux']} at kh <= 3: EDD {a['EDD_range']}, REL {a['REL_range']}, closer each {a['EDD_closer_flux_each']}, "
      f"variance every wave {a['EDD_closer_variance_every_wave']}; other-run keys {a['table_keys_other_runs']}")
g = out['largest']
print(f"largest: {g['row']} {g['realization']} {g['case']} kh = {g['kh']} R = {g['R']:.6f} (next {g['next']})")
