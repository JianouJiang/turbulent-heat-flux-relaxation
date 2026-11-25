"""Figure 5: response of the streamwise heat flux to streamwise-periodic heating at Re_tau = 180.

(a) local removal rate over the conventional rate, Re r_c(y)/r0(y), against y+ (top axis y/h): m = 1 at kh = 0.5-4,
    the heated wall at kh = 0.5, 2, 4 and the profile m = 4 at kh = 0.25, each with its band value (5 <= y+ <= 60,
    original weights) as a mark at the right; heights where |q_x| is below 5% of its band maximum, and the two ends
    of a segment between adjacent heights on which the complex flux passes closer to zero than that, are left out
    (gaps; `response_profiles.gap_mask`, unchanged by a shift of the heating wave). response_profiles.{npz,json},
    long_run_profiles_long_waves.{npz,json}.
(b) streamwise lag split at kh = 2 for the nine pairs, medians over R1-R6 with their range: each term is a weighted
    band mean of the wrapped local phase differences (channel_moments.mean_phase), behind shear production with the
    weight w|q_x||P_S| and behind total production with the weight w|q_x||drive|; each chain is the signed sum of the
    terms drawn beside it within every realization. lag_two_term_closure.json (recomputed per realization; the
    medians equal those of lag_decomposition.json). These means of local phases differ from the lag of (c), the argument of the band inner product
    sum w conj(q_x) drive (heated wall: 59.14 and 62.67 degrees against 62.91, response_profile_checks.json).
(c) gain ||q||/||drive/r0|| and lag of the flux behind its drive, arg sum w conj(q_x) drive, against the wavelength
    in wall units, m = 1, m = 6 and the heated wall; open symbols: amplitude per unit total production over the
    conventional rate and lag behind total production (wavenumber sweep, kh = 0.5-4). conventional_rate.json,
    prediction_scores_long_waves.json.
(d) relative profile error of the flux rebuilt from its drive with the conventional rate, and (open symbols) from
    production and transport summed term by term. response_profiles.json, long_run_profiles_long_waves.json.
Output: output/figures/fig05_response.pdf.
"""
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

RE = 180.0


def lam(kh):
    return 2 * np.pi * RE / np.asarray(kh, float)


def ramp(name, n, lo=0.45, hi=0.95):
    cmap = plt.get_cmap(name)
    return [cmap(v) for v in np.linspace(lo, hi, n)]


def panel_a(fig, spec, pr, prj, bx, bxj):
    axs = spec.subgridspec(3, 1, hspace=0.08, height_ratios=[1, 1.2, 1.2]).subplots(sharex=True)
    xmark = 62.5
    # m = 1
    ax = axs[0]
    for kh, col in zip(('0p5', '1', '2', '4'), ramp('Blues', 4)):
        key = f'wavenumber_sweep__dev1_k{kh}'
        y = pr['wavenumber_sweep__y_plus']; r = np.where(pr[f'{key}__shown_x'], pr[f'{key}__local_ratio_x'], np.nan)
        sel = (y >= 5) & (y <= 60)
        k = float(kh.replace('p', '.'))
        ax.plot(y[sel], r[sel], color=col, lw=1.0, label=f'$kh = {k:g}$')
        ax.plot([xmark], [prj['wavenumber']['wavenumber_sweep'][f'dev1_k{kh}']['band_ratio_x']], marker='<', color=col, ms=4, ls='none')
    ax.set_ylim(0.3, 1.42); ax.set_yticks([0.6, 1.0])
    ax.text(0.02, 0.95, '$m = 1$', transform=ax.transAxes, ha='left', va='top')
    ax.legend(loc='lower left', ncol=4, handlelength=1.2, columnspacing=0.6, bbox_to_anchor=(0.0, -0.02))
    # heated wall
    ax = axs[1]
    for kh, col in zip(('0p5', '2', '4'), ramp('Reds', 3)):
        key = f'wavenumber_sweep__wall_dev_k{kh}'
        y = pr['wavenumber_sweep__y_plus']; r = np.where(pr[f'{key}__shown_x'], pr[f'{key}__local_ratio_x'], np.nan)
        sel = (y >= 5) & (y <= 60)
        k = float(kh.replace('p', '.'))
        ax.plot(y[sel], r[sel], color=col, lw=1.0, label=f'$kh = {k:g}$')
        ax.plot([xmark], [prj['wavenumber']['wavenumber_sweep'][f'wall_dev_k{kh}']['band_ratio_x']], marker='<', color=col, ms=4, ls='none')
    ax.set_ylim(0.15, 1.9); ax.set_yticks([0.5, 1.0, 1.5])
    ax.text(0.02, 0.95, 'heated wall', transform=ax.transAxes, ha='left', va='top')
    ax.legend(loc='lower right', ncol=3, handlelength=1.2, columnspacing=0.6, bbox_to_anchor=(0.9, -0.02))
    ax.set_ylabel(r'local removal rate / conventional rate')
    # m = 4 at kh = 0.25, with its gap
    ax = axs[2]
    y = bx['y_plus']; show = bx['dev4_k0p25__shown_x'].astype(bool); r = np.where(show, bx['dev4_k0p25__local_ratio_x'], np.nan)
    sel = (y >= 5) & (y <= 60)
    gap = sel & ~show
    lo_gap, hi_gap = y[gap].min(), y[gap].max()
    S.background(ax.axvspan(lo_gap, hi_gap, color=S.BAND, lw=0))
    col = S.SERIES[2]
    ax.plot(y[sel], r[sel], color=col, lw=1.0, label='$m = 4$, $kh = 0.25$')
    ax.plot([xmark], [bxj['cases']['dev4_k0p25']['band_ratio_x']], marker='<', color=col, ms=4, ls='none')
    ax.set_ylim(-1.0, 3.6); ax.set_yticks([-1, 0, 1, 2, 3])
    ax.text(0.02, 0.92, '$m = 4$, $kh = 0.25$', transform=ax.transAxes, ha='left', va='top')
    ax.annotate('gap', xy=(lo_gap - 0.8, -0.05), ha='right', va='center', color=S.INK2)
    for a in axs:
        S.background(a.axhline(1.0, color=S.MUTED, lw=0.6, ls=(0, (2, 2))))
        a.set_xlim(0, 65)
    axs[-1].set_xlabel(r'$y^+$  (marks at right: band values, $5 \leq y^+ \leq 60$)')
    top = axs[0].secondary_xaxis('top', functions=(lambda v: v / RE, lambda v: v * RE))
    top.set_xlabel(r'$y/h$'); top.set_xticks([0, 0.1, 0.2, 0.3])
    S.panel_label(axs[0], 'a', dx=-11.0, dy=3.5)   # beside the top-axis tick label 0.0, not on it
    return axs


def panel_b(fig, spec, lag):
    axs = spec.subgridspec(3, 1, hspace=0.12, height_ratios=[1, 1, 0.62]).subplots()
    names = [f'dev{m}' for m in range(1, 9)] + ['wall_dev']
    labels = [f'{m}' for m in range(1, 9)] + ['wall']
    x = np.arange(len(names))
    LAG = ('lag of the flux, as a mean of local phases', S.INK, 'o', True)
    SHEAR = ('shear production relative to total production', S.SERIES[6], 's', True)
    TRANS = ('total production relative to the drive', S.SERIES[0], '^', True)
    FACT = ('drive relative to the flux', S.SERIES[1], 'D', True)
    UNIF = (r'$\arg(r+ikU)$, $r$ the real local rate of the uniform member', S.SERIES[1], 'D', False)   # r of either sign
    chains = ((('lag_behind_shear_production',) + LAG, ('shear_against_total_production',) + SHEAR,
               ('transport_part_shear_weight',) + TRANS, ('factor_shear_weight',) + FACT),
              (('lag_behind_production_x',) + LAG, ('transport_part_x',) + TRANS, ('factor_x',) + FACT,
               ('factor_uniform_local_rate_x',) + UNIF))
    offsets = (-0.27, -0.09, 0.09, 0.27)
    handles = {}
    for ax, chain, title in zip(axs[:2], chains, ('lag behind shear production, as the sum of three terms',
                                                   'lag behind total production, as the sum of two terms')):
        S.background(ax.axhline(0.0, color=S.MUTED, lw=0.6))
        for (key, label, col, mk, filled), dx in zip(chain, offsets):
            med = np.array([lag['kh2'][n][key]['median'] for n in names])
            lo = np.array([lag['kh2'][n][key]['min'] for n in names]); hi = np.array([lag['kh2'][n][key]['max'] for n in names])
            h = ax.errorbar(x + dx, med, yerr=[med - lo, hi - med], fmt=mk, color=col, mfc=col if filled else 'white', mec=col,
                            ms=3.6, lw=0.8, capsize=0)
            handles.setdefault(label, h)
        ax.set_ylim(-45, 95); ax.set_yticks([-40, 0, 40, 80]); ax.set_xlim(-0.6, len(names) - 0.4)
        ax.set_xticks(x); ax.set_title(title)
        ax.set_ylabel('mean of local\nphases (deg)')
    axs[0].set_xticklabels([])
    axs[1].set_xticklabels(labels); axs[1].set_xlabel(r'prescribed profile $m$, or heated wall ($kh = 2$)')
    axs[2].axis('off')
    axs[2].legend(list(handles.values()), list(handles.keys()), loc='center', ncol=1, frameon=False)
    S.panel_label(axs[0], 'b')
    return axs


def series_c(conventional, long_waves):
    """(lambda+, gain, lag) for m = 1, m = 6 and the heated wall at Re_tau = 180, plus production references."""
    sw = conventional['wavenumber']['wavenumber_sweep']; mk = conventional['wavenumber']['wall_twelve_wavenumbers']; bc = long_waves['cases']
    out = {}
    for fam, a9names, b2names in (('m1', [f'dev1_k{k}' for k in ('0p5', '1', '2', '4')], ['dev1_k0p0625', 'dev1_k0p125', 'dev1_k0p25', 'dev1_k0p75']),
                                  ('m6', [f'dev6_k{k}' for k in ('0p5', '1', '2', '4')], ['dev6_k0p25']),
                                  ('wall', [f'wall_k{j}' for j in range(1, 13)], ['wall_dev_k0p0625', 'wall_dev_k0p125', 'wall_dev_k0p25'])):
        src = sw if fam != 'wall' else mk
        pts = [(src[n]['kh'], src[n]['gain_x'], src[n]['lag_behind_drive_x']) for n in a9names]
        pts += [(bc[n]['kh'], bc[n]['gain_x'], bc[n]['lag_x']) for n in b2names]
        pts.sort()
        prod = [(sw[n]['kh'], sw[n]['gain_production_x'], sw[n]['lag_behind_production_x'])
                for n in ([f'dev1_k{k}' for k in ('0p5', '1', '2', '4')] if fam == 'm1' else
                          [f'dev6_k{k}' for k in ('0p5', '1', '2', '4')] if fam == 'm6' else [f'wall_dev_k{k}' for k in ('0p5', '1', '2', '4')])]
        out[fam] = (np.array(pts), np.array(prod))
    return out


def panel_c(fig, spec, conventional, long_waves):
    axs = spec.subgridspec(2, 1, hspace=0.1).subplots(sharex=True)
    data = series_c(conventional, long_waves)
    for fam, (pts, prod) in data.items():
        label, col, mk = S.FAMILIES[fam]
        axs[0].plot(lam(pts[:, 0]), pts[:, 1], marker=mk, color=col, ms=3.6, lw=1.0, label=label)
        axs[1].plot(lam(pts[:, 0]), pts[:, 2], marker=mk, color=col, ms=3.6, lw=1.0, label=label)
        axs[0].plot(lam(prod[:, 0]), prod[:, 1], marker=mk, color=col, mfc='white', ms=3.6, ls='none')
        axs[1].plot(lam(prod[:, 0]), prod[:, 2], marker=mk, color=col, mfc='white', ms=3.6, ls='none')
    axs[0].set_ylabel('gain, relative to\nequilibrium with the drive'); axs[0].set_ylim(0, 1.45)
    axs[1].set_ylabel('lag behind\nthe drive (deg)'); axs[1].set_ylim(0, 95)
    axs[1].set_xscale('log'); axs[1].set_xlabel(r'heating wavelength $\lambda^+$')
    axs[1].legend(loc='upper right', ncol=1)
    from matplotlib.lines import Line2D
    axs[0].legend([Line2D([], [], color=S.INK2, marker='o', mfc='white', ls='none', ms=3.6)],
                  ['open: relative to total production'], loc='upper left')
    for a in axs:
        a.set_xlim(150, 25000)
    S.panel_label(axs[0], 'c')
    return axs


def panel_d(fig, spec, a9p, bxj):
    ax = fig.add_subplot(spec)
    sw = a9p['wavenumber']['wavenumber_sweep']; mk = a9p['wavenumber']['wall_twelve_wavenumbers']; bc = bxj['cases']
    for fam, names in (('m1', [('a', f'dev1_k{k}') for k in ('0p5', '1', '2', '4')] + [('b', n) for n in ('dev1_k0p0625', 'dev1_k0p125', 'dev1_k0p25', 'dev1_k0p75')]),
                       ('m6', [('a', f'dev6_k{k}') for k in ('0p5', '1', '2', '4')] + [('b', 'dev6_k0p25')]),
                       ('wall', [('w', f'wall_k{j}') for j in range(1, 13)] + [('b', n) for n in ('wall_dev_k0p0625', 'wall_dev_k0p125', 'wall_dev_k0p25')])):
        rows = []
        for src, n in names:
            s = sw[n] if src == 'a' else (mk[n] if src == 'w' else bc[n])
            rows.append((s['kh'], s['rebuilt_drive_x']['error'], s['rebuilt_production_transport_x']['error']))
        rows = np.array(sorted(rows))
        label, col, m = S.FAMILIES[fam]
        ax.plot(lam(rows[:, 0]), rows[:, 1], marker=m, color=col, ms=3.6, lw=1.0, label=label)
        ax.plot(lam(rows[:, 0]), rows[:, 2], marker=m, color=col, mfc='white', ms=3.6, ls='none')
    ax.set_xscale('log'); ax.set_xlim(150, 25000); ax.set_ylim(0, 0.42)
    ax.set_xlabel(r'heating wavelength $\lambda^+$')
    ax.set_ylabel('relative profile error of the flux\nrebuilt with the conventional rate')
    from matplotlib.lines import Line2D
    h, l = ax.get_legend_handles_labels()
    h.append(Line2D([], [], color=S.INK2, marker='o', mfc='white', ls='none', ms=3.6)); l.append('open: production and\ntransport in place of the drive')
    ax.legend(h, l, loc='upper center', ncol=2, columnspacing=0.6)
    S.panel_label(ax, 'd')
    return ax


def bulk_tolerance(conventional, long_waves):
    """Largest departure of the band rate ratio from one over the bulk-heated cases at Re_tau = 180 (the nine pairs at
    kh = 2 over R1-R6 and m = 1 and 6 of the wavenumber sweep, conventional_rate.json; the prescribed profiles and the
    source of the long-wave run, prediction_scores_long_waves.json), per cent rounded up, and their wavelengths."""
    vals, khs = [], []
    for m in range(1, 9):
        e = conventional['kh2'][f'dev{m}']['over_conventional_x']; vals += [e['min'], e['max']]; khs.append(2.0)
    for n, r in conventional['wavenumber']['wavenumber_sweep'].items():
        if n.startswith('dev') and r['kh'] > 0:
            vals.append(r['over_conventional_x']); khs.append(r['kh'])
    for n, r in long_waves['cases'].items():
        if r['family'] != 'heated wall':
            vals.append(r['rate_over_conventional_x']); khs.append(r['kh'])
    walls = sorted((r['kh'], r['over_conventional_x']) for n, r in conventional['wavenumber']['wall_twelve_wavenumbers'].items() if n.startswith('wall_k'))
    khw = None
    for kh, ratio in walls:                      # largest sampled kh up to which the heated wall stays above one
        if ratio <= 1.0:
            break
        khw = kh
    return int(np.ceil(100 * max(abs(v - 1) for v in vals))), lam(max(khs)), lam(min(khs)), khw


def main():
    pr = S.load_npz('response_profiles.npz'); prj = S.load_json('response_profiles.json')
    bx = S.load_npz('long_run_profiles_long_waves.npz'); bxj = S.load_json('long_run_profiles_long_waves.json')
    lag = S.load_json('lag_two_term_closure.json'); conventional = S.load_json('conventional_rate.json'); long_waves = S.load_json('prediction_scores_long_waves.json')
    tol, lmin, lmax, khw = bulk_tolerance(conventional, long_waves)
    fig = plt.figure(figsize=(S.PAGE, 6.05), layout='constrained')
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1.0])
    panel_a(fig, gs[0, 0], pr, prj, bx, bxj)
    panel_b(fig, gs[0, 1], lag)
    panel_c(fig, gs[1, 0], conventional, long_waves)
    panel_d(fig, gs[1, 1], prj, bxj)
    S.save(fig, 'fig05_response', S.PAGE,
           sources=['response_profiles.npz', 'response_profiles.json', 'long_run_profiles_long_waves.npz', 'long_run_profiles_long_waves.json',
                    'lag_two_term_closure.json', 'conventional_rate.json', 'prediction_scores_long_waves.json'],
           statement=f'At Re_tau = 180 the band-averaged rate of the bulk cases stays within {tol}% of the conventional rate for '
                     f'lambda+ = {lmin:.0f}-{lmax:.0f}, that of the heated wall above it to kh = {khw:g}, while the local rate is '
                     'shown with its gaps, profile 4 among them; the lag split as weighted means of local phase differences; '
                     'the first-order response given the measured drive, with its error.')


if __name__ == '__main__':
    main()
