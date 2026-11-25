"""Figure 6: the streamwise flux under streamwise-periodic heating at two Reynolds numbers, compared at equal
wavenumber in wall units k+ = kh/Re_tau, with the predictions recorded before the comparison.

Every point is drawn at its own k+ (no displacement): circles, Re_tau = 180 (conventional_rate.json: wavenumber sweep,
heated wall at twelve wavenumbers, nine pairs at kh = 2 as medians over R1-R6); diamonds, the Re_tau = 180 long-wave
continuation of 25 cases, whose intervals were recorded beforehand (predictions_long_waves.json); squares, Re_tau = 395,
blocks 1-32 (72 h/u_tau); large open squares at the same k+, the values recorded beforehand for Re_tau = 395 (the
Re_tau = 180 value at the same k+; predictions_re_tau_395.json, recorded before the comparison of the 72 h sample, its
SHA-256 in data/dns_moments_manifest.json), with the recorded tolerance as a bar.
(a) band rate ratio R (band removal rate over the flux-weighted conventional rate, 5 <= y+ <= 60); bars, the 95%
    block-bootstrap half-width of each long run (Re_tau = 180 continuation and 395); grey, from each point R(D) to the
    ratio evaluated with the imbalance of the force-form flux budget counted as removal, R(A - N) (A = storage +
    advection, N = production + transport + source covariance; long_run_profiles_<run>.json and response_profiles.json:
    rate_ratio_residual_as_removal_x, evaluated directly; for the medians of the six realizations at kh = 2, the
    median of R(A - N) over the realizations). Every change R(A - N) - R(D) is positive (asserted below), so each
    grey bar points up; at the heated-wall points that missed the recorded tolerance at Re_tau = 395 it moves the
    ratio further from the recorded value. Dashed, the family intervals recorded for the Re_tau = 180 continuation
    over the k+ of its cases; circled, the heated-wall points outside the recorded tolerance at Re_tau = 395 (kh = 4, 9
    and 13 at 72 h; kh = 9 and 13 in the 36 h record).
(b) gain ||q||/||drive/r0|| and (c) lag of the flux behind its drive.
(d) relative profile error of the flux rebuilt from its drive with the conventional rate; the bounds recorded for each
    run (kh >= 1 and kh < 1, at that run's k+): dashed Re_tau = 395, dotted Re_tau = 180 continuation; circled, the points
    outside the recorded bound.
Reads results/conventional_rate.json, response_profiles.json, prediction_scores_*.json, long_run_profiles_*.json and
the recorded predictions data/dns_moments/recorded_predictions/predictions_*.json.
Output: output/figures/fig06_second_re.pdf.
"""
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402


SECOND_RE = 're_tau_395'     # the full 72 h/u_tau sample of the Re_tau = 395 run and the statements recorded before its comparison


def family(name):
    if name.startswith('wall'):
        return 'wall'
    if name.startswith('src'):
        return 'source'
    if name.startswith('dev1'):
        return 'm1'
    return 'other'


def collect():
    conventional = S.load_json('conventional_rate.json'); profiles = S.load_json('response_profiles.json')
    scores_180 = S.load_json('prediction_scores_long_waves.json')['cases']; profiles_180 = S.load_json('long_run_profiles_long_waves.json')['cases']
    scores_395 = S.load_json(f'prediction_scores_{SECOND_RE}.json')['cases']; profiles_395 = S.load_json(f'long_run_profiles_{SECOND_RE}.json')['cases']
    rows = []
    sw, swp = conventional['wavenumber']['wavenumber_sweep'], profiles['wavenumber']['wavenumber_sweep']
    for n, r in sw.items():
        if r['kh'] > 0 and not n.startswith('wall'):
            rows.append(dict(re=180, src='sweeps_180', fam=family(n), kh=r['kh'], R=r['over_conventional_x'], alt=swp[n]['rate_ratio_residual_as_removal_x'],
                             gain=r['gain_x'], lag=r['lag_behind_drive_x'], err=r['rebuilt_conventional_x']['error']))
    mk, mkp = conventional['wavenumber']['wall_twelve_wavenumbers'], profiles['wavenumber']['wall_twelve_wavenumbers']
    for n, r in mk.items():
        if r['kh'] > 0:
            rows.append(dict(re=180, src='sweeps_180', fam='wall', kh=r['kh'], R=r['over_conventional_x'], alt=mkp[n]['rate_ratio_residual_as_removal_x'],
                             gain=r['gain_x'], lag=r['lag_behind_drive_x'], err=r['rebuilt_conventional_x']['error']))
    for n in [f'dev{m}' for m in (2, 3, 4, 5, 7, 8)]:
        e = conventional['kh2'][n]
        # the median after counting the imbalance as removal in each realization
        alt = float(np.median([v['rate_ratio_residual_as_removal_x'] for v in profiles['kh2'][n]['per_realization'].values()]))
        rows.append(dict(re=180, src='sweeps_180', fam='other', kh=2.0, R=e['over_conventional_x']['median'], alt=alt, gain=e['gain_x']['median'],
                         lag=e['lag_behind_drive_x']['median'], err=e['rebuilt_conventional_x']['error']['median']))
    for n, r in scores_180.items():
        rows.append(dict(re=180, src='long_waves_180', fam=family(n), kh=r['kh'], R=r['rate_over_conventional_x'], boot=r['rate_bootstrap_x'],
                         alt=profiles_180[n]['rate_ratio_residual_as_removal_x'], gain=r['gain_x'], lag=r['lag_x'], err=r['rebuilt_error_x']))
    for n, r in scores_395.items():
        rows.append(dict(re=395, src='second_re_395', name=n, fam=family(n), kh=r['kh'], R=r['rate_over_conventional_x'], boot=r['rate_bootstrap_x'],
                         alt=profiles_395[n]['rate_ratio_residual_as_removal_x'], gain=r['gain_x'], lag=r['lag_x'], err=r['rebuilt_error_x'],
                         pR=r.get('collapse_rate_x'), pgain=r.get('collapse_gain_x'), plag=r.get('collapse_lag_x')))
    # counting the force-form imbalance as removal raises every plotted ratio (checked, not assumed)
    assert all(r['alt'] > r['R'] for r in rows), [(r.get('name'), r['kh'], r['R'], r['alt']) for r in rows if r['alt'] <= r['R']]
    pred = S.load_recorded(f'predictions_{SECOND_RE}.json')['wall_unit_collapse']
    for r in rows:
        r['kp'] = r['kh'] / r['re']
        if r['re'] == 395:
            r['perr'] = pred['cases'][r['name']]['rebuilt_x']
    return rows, pred


def main():
    rows, pred = collect()
    p2 = S.load_recorded('predictions_long_waves.json')['intervals']
    p1 = S.load_recorded(f'predictions_{SECOND_RE}.json')['intervals']
    tol = dict(R=pred['tolerance_rate'], gain=pred['tolerance_gain'], lag=pred['tolerance_lag_deg'])
    fig, axs = plt.subplots(2, 2, figsize=(S.PAGE, 4.95), layout='constrained', sharex=True)
    panels = (('R', 'band removal rate / conventional rate', (0.55, 1.3), axs[0, 0]),
              ('gain', 'gain, relative to equilibrium\nwith the drive', (0, 1.35), axs[0, 1]),
              ('lag', 'lag behind the drive (deg)', (0, 100), axs[1, 0]),
              ('err', 'relative profile error of the flux\nrebuilt with the conventional rate', (0, 0.36), axs[1, 1]))
    fams = ('m1', 'other', 'source', 'wall')
    # every point at its own k+ = kh/Re_tau: circles Re_tau = 180, diamonds the Re_tau = 180 long-wave continuation,
    # squares Re_tau = 395; large open squares the values recorded beforehand for Re_tau = 395, at the same k+
    MARK = {'sweeps_180': ('o', 3.0), 'long_waves_180': ('D', 3.0), 'second_re_395': ('s', 3.8)}
    for key, label, ylim, ax in panels:
        if key == 'R':
            S.background(ax.axhline(1.0, color=S.MUTED, lw=0.6, ls=(0, (2, 2))))
        for fam in fams:
            _, col, _ = S.FAMILIES[fam]
            for src in ('sweeps_180', 'long_waves_180', 'second_re_395'):
                mk, ms = MARK[src]
                sel = sorted([r for r in rows if r['fam'] == fam and r['src'] == src], key=lambda r: r['kp'])
                if not sel:
                    continue
                x = np.array([r['kp'] for r in sel]); v = np.array([r[key] for r in sel])
                if key == 'R':
                    # from the measured R(D) to R(A - N), the force-form imbalance counted as removal (one-sided, from the point)
                    for xi, vi, r in zip(x, v, sel):
                        ax.plot([xi, xi], [vi, r['alt']], color=S.GRID, lw=3.0, solid_capstyle='butt', zorder=1)
                    if src in ('long_waves_180', 'second_re_395'):
                        ax.errorbar(x, v, yerr=[r['boot'] for r in sel], fmt='none', ecolor=col, elinewidth=0.8, capsize=0, zorder=3)
                ax.plot(x, v, marker=mk, ms=ms, color=col, ls='none', zorder=4)
                if src == 'second_re_395' and key in ('R', 'gain', 'lag'):
                    p = np.array([r['p' + key] for r in sel], float)
                    ax.errorbar(x, p, yerr=tol[key], fmt='s', ms=7.0, color=col, mfc='none', mew=0.7, elinewidth=0.6, capsize=2.0, zorder=2)
                if src == 'second_re_395' and key == 'err':
                    p = np.array([r['perr'] for r in sel], float)
                    ax.plot(x, p, marker='s', ms=7.0, color=col, mfc='none', mew=0.7, ls='none', zorder=2)
        ax.set_ylabel(label); ax.set_ylim(*ylim); ax.set_xscale('log'); ax.set_xlim(2.6e-4, 0.05)
    # (a) intervals recorded beforehand for the Re_tau = 180 long-wave continuation, over the k+ of its cases
    ax = axs[0, 0]
    rx = p2['rate_over_conventional_x']
    for fam_key, fams_in, col in (('prescribed_profiles', ('m1', 'other'), S.INK2), ('heated_wall', ('wall',), S.FAMILIES['wall'][1]),
                                  ('volumetric_source', ('source',), S.FAMILIES['source'][1])):
        ks = [r['kp'] for r in rows if r['src'] == 'long_waves_180' and r['fam'] in fams_in]
        lo, hi = rx[fam_key]['interval']
        for yv in (lo, hi):
            S.background(ax.plot([min(ks) / 1.12, max(ks) * 1.12], [yv, yv], color=col, lw=0.7, ls=(0, (4, 1.5, 1, 1.5)), zorder=0)[0])
    # (d) bounds recorded for each run: kh >= 1 and kh < 1, at the k+ of that run
    ax = axs[1, 1]
    for run_pred, re, rsel, style in ((p1, 395.0, 'second_re_395', (0, (3, 1.5))), (p2, 180.0, 'long_waves_180', (0, (1, 1.2)))):
        rb = run_pred['rebuilt_from_drive_error_x']
        ks = [r['kp'] for r in rows if r['src'] == rsel]
        k1 = 1.0 / re
        S.background(ax.plot([min(ks) / 1.12, k1], [rb['interval_below_kh_1'][1]] * 2, color=S.INK2, lw=0.8, ls=style, zorder=0)[0])
        S.background(ax.plot([k1, max(ks) * 1.12], [rb['interval_kh_1_and_above'][1]] * 2, color=S.INK2, lw=0.8, ls=style, zorder=0)[0])
    bad = [r for r in rows if r['src'] == 'second_re_395' and r['kh'] >= 1 and r['err'] > p1['rebuilt_from_drive_error_x']['interval_kh_1_and_above'][1]]
    ax.plot([r['kp'] for r in bad], [r['err'] for r in bad], marker='o', ms=9.5, mfc='none', mec=S.INK, ls='none', zorder=5)
    # (a) heated-wall rate ratio outside the recorded tolerance at Re_tau = 395
    ax = axs[0, 0]
    badR = [r for r in rows if r['src'] == 'second_re_395' and r['pR'] is not None and abs(r['R'] - r['pR']) > tol['R']]
    ax.plot([r['kp'] for r in badR], [r['R'] for r in badR], marker='o', ms=9.5, mfc='none', mec=S.INK, ls='none', zorder=5)
    for a in axs[1]:
        a.set_xlabel(r'heating wavenumber in wall units, $k^+ = kh/Re_\tau$')
    for a, letter in zip(axs.flat, 'abcd'):
        S.panel_label(a, letter)
    handles = [Line2D([], [], color=S.FAMILIES[f][1], marker='s', ls='none', ms=4) for f in fams]
    labels = ['$m = 1$', 'other prescribed profiles', 'volumetric source', 'heated wall']
    handles += [Line2D([], [], color=S.INK2, marker='o', ls='none', ms=3), Line2D([], [], color=S.INK2, marker='D', ls='none', ms=3),
                Line2D([], [], color=S.INK2, marker='s', ls='none', ms=3.8),
                Line2D([], [], color=S.INK2, marker='s', mfc='none', ls='-', lw=0.6, ms=7.0, mew=0.7),
                Line2D([], [], color=S.INK2, lw=0.7, ls=(0, (4, 1.5, 1, 1.5))), Line2D([], [], color=S.INK2, lw=0.8, ls=(0, (3, 1.5))),
                Line2D([], [], color=S.INK2, lw=0.8, ls=(0, (1, 1.2))),
                Line2D([], [], color=S.INK, marker='o', mfc='none', ls='none', ms=9.5), Line2D([], [], color=S.GRID, lw=3.0)]
    labels += [r'$Re_\tau = 180$', '180, long waves', r'$Re_\tau = 395$', '395, recorded, tolerance',
               '(a) recorded interval, 180', '(d) recorded bound, 395', '(d) recorded bound, 180',
               'missed tolerance or bound', '(a) budget residual counted as removal']
    fig.legend(handles, labels, loc='outside lower center', ncol=3, frameon=False)
    S.save(fig, 'fig06_second_re', S.PAGE,
           sources=['conventional_rate.json', 'response_profiles.json', 'prediction_scores_long_waves.json', 'long_run_profiles_long_waves.json',
                    f'prediction_scores_{SECOND_RE}.json', f'long_run_profiles_{SECOND_RE}.json',
                    S.C.RECORDED / f'predictions_{SECOND_RE}.json', S.C.RECORDED / 'predictions_long_waves.json'],
           statement='The comparison at equal k+ (every point at its own k+), and the recorded predictions with the ones that '
                     'failed; counting the budget residual as removal raises every ratio, so it moves each heated-wall '
                     'miss further from its recorded value, and the two at the shortest waves stay below one.')


if __name__ == '__main__':
    main()
