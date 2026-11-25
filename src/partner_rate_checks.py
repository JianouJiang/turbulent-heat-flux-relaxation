"""Which rate of a prescribed profile's own uniform member, and which cases, give the reconstruction errors of
Sec. IV B.

The streamwise flux of a modulated member is rebuilt from its measured drive as
    q = G_x / (i k U(y) + r(y)),      G_x = (storage + advection)_x - D_x,
and scored by the relative profile error over the lower-wall band 5 <= y+ <= 60 with the cell weights of the run
(`conventional_rate.rebuild`). Holding the drive, U(y), the DNS flux and the weights fixed, only r(y) is changed:

  raw          the real local rate of the pair's own uniform member, Re(-D_x/q_x), as measured (no bound);
  bounded      the same profile set to that member's real band rate r_b where q_x = 0 and clipped to [0, 3 r_b]
               (`conventional_rate.bounded` applied to the uniform member: the rate behind
               conventional_rate.json:rebuilt_own_uniform_x);
  conventional r_0 of Sec. II C: the same operation applied to the uniform-heat-flux scalar F1_A of the same run
               (conventional_rate.json:rebuilt_conventional_x).

Sample of the printed interval: the eight prescribed profiles m = 1-8 at kh = 2 in each of the six realizations
R1-R6 at Re_tau = 180, 48 observations (the eight profiles of one realization share its velocity field).
conventional_rate.json stores, per profile, the median and extrema over the six realizations; the extrema over the
48 observations are recomputed here from the moments and compared with those stored extrema. Outside that sample,
as controls: m = 1 at kh = 2 at Re_tau = 395 on the first 36 h/u_tau of averaging (re_tau_395_blocks_1_16, the
sample of the first comparison with the recorded predictions) and on all 72 h/u_tau (re_tau_395), with its uniform
member ref1 and the run's own F1_A.

Reads the moments only. Output: results/partner_rate_checks.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from conventional_rate import bounded, rebuild  # noqa: E402

DEV = [f'dev{m}' for m in C.PROFILES]
CONTROLS = (('re_tau_395_blocks_1_16', 'dev1_k2', 'ref1'), ('re_tau_395', 'dev1_k2', 'ref1'))


def raw_rate(f, i):
    return C.local_rate(f, i).real


def scores(run, f, u, conv):
    """Errors of the flux rebuilt with the three rates, and the band cells where the bound changes the partner rate."""
    w = run.band(); use = w > 0
    raw = raw_rate(u, 0); bnd = bounded(run, u, 0)
    changed = use & ~np.isclose(np.nan_to_num(raw, nan=np.inf), bnd, rtol=0.0, atol=0.0)
    rb = float(C.band_rate(w, u, 0).real)
    return dict(kh=float(f['k']),
                raw_error=rebuild(run, f, 0, np.nan_to_num(raw, nan=rb))['error'],
                bounded_error=rebuild(run, f, 0, bnd)['error'],
                conventional_error=rebuild(run, f, 0, conv)['error'],
                partner_band_rate=rb,
                band_cells=int(use.sum()),
                band_cells_changed_by_bound=int(changed.sum()),
                band_cells_raw_negative=int((use & (raw < 0)).sum()),
                band_cells_raw_above_3rb=int((use & (raw > 3 * rb)).sum()),
                partner_flux_vanishes_in_band=bool(np.any(np.abs(u['q'][0][use]) == 0)))


def extremum(rows, key, fn):
    r = fn(rows, key=lambda r: r[key])
    return dict(value=r[key], run=r['run'], label=r['label'], profile=r['profile'])


def main():
    rows = []
    for label, run in C.realizations():
        cases = run.cases(keys=DEV + [C.PARTNER[d] for d in DEV] + ['F1_A'])
        conv = bounded(run, cases['F1_A'], 0)
        for d in DEV:
            s = scores(run, cases[d], cases[C.PARTNER[d]], conv)
            rows.append(dict(run=run.directory.name, label=label, re_tau=run.re, profile=int(d[3:]), modulated=d,
                             uniform=C.PARTNER[d], **s))
    assert len(rows) == 48 and len({(r['label'], r['profile']) for r in rows}) == 48
    assert {r['label'] for r in rows} == {f'R{i}' for i in range(1, 7)} and all(r['kh'] == 2.0 for r in rows)
    assert all(abs(r['re_tau'] - 180.0) < 1e-9 for r in rows)

    conv = json.loads((C.OUT / 'conventional_rate.json').read_text())['kh2']
    agree = {}
    for key, ckey in (('bounded_error', 'rebuilt_own_uniform_x'), ('conventional_error', 'rebuilt_conventional_x')):
        diffs = []
        for d in DEV:
            vals = [r[key] for r in rows if r['modulated'] == d]
            st = conv[d][ckey]['error']
            diffs += [abs(min(vals) - st['min']), abs(max(vals) - st['max']), abs(float(np.median(vals)) - st['median'])]
        agree[key] = dict(conventional_rate_key=f'kh2/dev1-dev8/{ckey}/error', max_abs_difference=max(diffs))

    summary = {key: dict(min=extremum(rows, key, min), max=extremum(rows, key, max))
               for key in ('raw_error', 'bounded_error', 'conventional_error')}
    summary['observations'] = len(rows)
    summary['realizations'] = sorted({r['label'] for r in rows})
    summary['profiles'] = sorted({r['profile'] for r in rows})
    summary['observations_with_cells_changed_by_bound'] = sum(r['band_cells_changed_by_bound'] > 0 for r in rows)
    summary['largest_cells_changed_by_bound'] = max(r['band_cells_changed_by_bound'] for r in rows)
    summary['partner_flux_vanishes_in_band'] = any(r['partner_flux_vanishes_in_band'] for r in rows)
    summary['bounded_below_raw_or_equal'] = sum(r['bounded_error'] <= r['raw_error'] + 1e-15 for r in rows)
    summary['conventional_below_bounded'] = sum(r['conventional_error'] < r['bounded_error'] for r in rows)

    controls = []
    for directory, mod, uni in CONTROLS:
        run = C.Run(C.RUNS / directory)
        cases = run.cases(keys=[mod, uni, 'F1_A'])
        s = scores(run, cases[mod], cases[uni], bounded(run, cases['F1_A'], 0))
        controls.append(dict(run=directory, re_tau=run.re, blocks=run.nblock, modulated=mod, uniform=uni, **s,
                             inside_printed_sample=False))

    out = dict(definition=__doc__, band='lower wall, 5 <= y+ <= 60, cell weights (Run.band)', observations=rows,
               summary=summary, conventional_rate_agreement=agree, controls=controls,
               conventions=dict(
                   phase_diagnostic='lag_decomposition.json:factor_uniform_local_rate_x (printed as nReSplitUniformRate): '
                                    'arctan2(kU, r) with r the raw real local rate of the uniform member, nan_to_num (no bound)',
                   reconstruction_interval='conventional_rate.json:rebuilt_own_uniform_x (printed as nTxOwnUniform): the bounded rate above',
                   figure_5d='conventional_rate.json:rebuilt_conventional_x and prediction_scores_<run>.json:rebuilt_drive_x: '
                             'the conventional rate r_0'))
    C.dump(C.OUT / 'partner_rate_checks.json', out)
    b, rw, cv = summary['bounded_error'], summary['raw_error'], summary['conventional_error']
    print(f"48 observations: bounded {b['min']['value']:.6f} ({b['min']['label']}, m = {b['min']['profile']}) to "
          f"{b['max']['value']:.6f} ({b['max']['label']}, m = {b['max']['profile']}); raw {rw['min']['value']:.6f} to "
          f"{rw['max']['value']:.6f}; conventional {cv['min']['value']:.6f} to {cv['max']['value']:.6f}")
    print('agreement with conventional_rate.json:', {k: v['max_abs_difference'] for k, v in agree.items()})
    for c in controls:
        print(f"control {c['run']}: raw {c['raw_error']:.6f}, bounded {c['bounded_error']:.6f}, conventional "
              f"{c['conventional_error']:.6f}, cells changed {c['band_cells_changed_by_bound']}")


if __name__ == '__main__':
    main()
