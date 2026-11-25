"""Figure 4: streamwise phase of the removal and of each of its parts under streamwise-periodic heating, kh = 2.

Reads results/removal_relaxation.npz (local phase profiles, mean and range over the six realizations R1-R6
of removal_relaxation.py: total removal relative to -q_i, rapid and slow pressure and dissipation relative to -q_i, rapid pressure of
the streamwise flux relative to -p_S) and results/response_profiles.npz (|q| and the gap mask of the same
realizations, `response_profiles.gap_mask`: heights where the reference of a phase is below 5% of its band maximum,
and the two ends of a segment between adjacent heights on which the complex reference passes closer to zero than
that, are left out; the mask does not depend on the phase origin). Phase 0 is exact anti-phase with the reference.
For a curve drawn relative to -q_i the part opposes (removes) the flux within +-90 degrees and supplies flux beyond.
The rapid pressure of the streamwise budget is drawn relative to -p_S: its phase says whether it opposes the shear
production; whether it removes or supplies streamwise flux is read from its phase relative to -q_x
(removal_relaxation.npz phase_rapid_x; for m = 6 at y+ = 12.7 the two are +33.8 and +100.2 degrees,
response_profile_checks.json:rapid_pressure_m6). Band of the statistics: 5 <= y+ <= 60.

Ordinate. The axes of (a-c) run from -100 to +125 degrees, so that every retained (not masked)
mean and both ends of the six-realization range of every drawn curve lie inside them, the +-90 degree thresholds
included: next to the wall, below the band of the statistics, the slow pressure lies beyond +90 degrees from -q_x
(m = 1 and m = 6, y+ = 2.21-3.40 in all six realizations; 111.4 and 108.7 degrees at y+ = 2.21), where it supplies
streamwise flux, while farther from the wall it removes flux; the m = 6 rapid pressure reaches -60.9 degrees from
-p_S; limits of (-60, +90) would cut off both. (d-f) keep the full wrap interval [-180, 180).
Ordinate-coverage check: for every panel and drawn curve, the means and the realization minima and maxima at the
retained heights drawn (1 <= y+ <= 60.5, outside the gaps) are compared with the axis limits, each required to lie at
least ORDINATE_MARGIN of the axis span inside them, and both +-90 degree thresholds inside the axis; the record is
written into the record fig04_phases.checks.json beside the figure as 'ordinate_coverage' (read by
src/figures/check_figures.py), and the script exits non-zero if any retained value lies outside.
Output: output/figures/fig04_phases.pdf and its record.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

CASES = (('dev1', '$m = 1$'), ('dev6', '$m = 6$'), ('wall_dev', 'heated wall'))
YLIM = {0: (-100.0, 125.0), 1: (-180.0, 180.0)}         # (a-c), (d-f); see the docstring
YTICKS = {0: [-90, -45, 0, 45, 90], 1: [-180, -90, 0, 90, 180]}
ORDINATE_MARGIN = 0.02                                   # fraction of the axis span a retained value must keep from a limit
PARTS_X = (('phase_x', 'total removal, including harmonic pressure', S.INK, '-', 'x'),
           ('phase_slow_x', 'slow pressure', S.SERIES[0], '--', 'x'),
           ('phase_dissipation_x', 'dissipation', S.SERIES[1], '-.', 'x'),
           ('phase_rapid_vs_shear', 'rapid pressure, relative to minus the shear production', S.SERIES[7], ':', 'shear_production'))
PARTS_Y = (('phase_y', 'total removal, including harmonic pressure', S.INK, '-', 'y'),
           ('phase_slow_y', 'slow pressure', S.SERIES[0], '--', 'y'),
           ('phase_dissipation_y', 'dissipation', S.SERIES[1], '-.', 'y'),
           ('phase_rapid_y', 'rapid pressure', S.SERIES[7], ':', 'y'))


def broken(y, v, show):
    """Profile with NaN where masked and where the wrapped phase jumps across +-180 degrees."""
    v = np.where(show, v, np.nan).astype(float)
    jump = np.abs(np.diff(v)) > 180
    out_y, out_v = [], []
    for j in range(len(v)):
        out_y.append(y[j]); out_v.append(v[j])
        if j < len(v) - 1 and jump[j]:
            out_y.append(np.nan); out_v.append(np.nan)
    return np.array(out_y), np.array(out_v)


def coverage(ax, letter, case, parts, removal_npz, pr, yp, sel):
    """Means and realization minima and maxima at the retained heights drawn, against the axis limits."""
    lo, hi = (float(v) for v in ax.get_ylim())
    margin = ORDINATE_MARGIN * (hi - lo)
    rows = []
    for key, label, color, ls, ref in parts:
        keep = sel & pr[f'kh2__{case}__shown_{ref}__all'].astype(bool)
        mean, rmin, rmax = (removal_npz[f'{case}__{key}__{stat}'][keep] for stat in ('mean', 'min', 'max'))
        values = np.concatenate([mean, rmin, rmax])
        values = values[np.isfinite(values)]
        rows.append(dict(panel=letter, case=case, curve=key, reference=ref, n_retained=int(keep.sum()),
                         mean=[round(float(mean.min()), 4), round(float(mean.max()), 4)],
                         realization_range=[round(float(rmin.min()), 4), round(float(rmax.max()), 4)],
                         ylim=[lo, hi], margin_deg=round(margin, 4),
                         inside=bool(values.size and values.min() >= lo + margin and values.max() <= hi - margin)))
    return rows


def main():
    removal_npz = S.load_npz('removal_relaxation.npz'); pr = S.load_npz('response_profiles.npz')
    yp = removal_npz['y_plus']
    assert np.allclose(yp, pr['kh2__y_plus'])
    sel = (yp >= 1.0) & (yp <= 60.5)
    fig, axes = plt.subplots(2, 3, figsize=(S.PAGE, 4.3), layout='constrained', sharex=True)
    letters = 'abcdef'
    record = []
    for row, parts in enumerate((PARTS_X, PARTS_Y)):
        for col, (case, title) in enumerate(CASES):
            ax = axes[row, col]
            S.background(ax.axhline(0.0, color=S.MUTED, lw=0.6))
            for h in (-90, 90):                    # the sign test of the caption: beyond +-90 degrees a part supplies flux
                S.background(ax.axhline(h, color=S.MUTED, lw=0.6, ls=(0, (2, 2))))
            S.background(ax.axvspan(0, 5, color=S.BAND, lw=0))
            for key, label, color, ls, ref in parts:
                show = pr[f'kh2__{case}__shown_{ref}__all'].astype(bool)
                y, m = broken(yp[sel], removal_npz[f'{case}__{key}__mean'][sel], show[sel])
                _, lo = broken(yp[sel], removal_npz[f'{case}__{key}__min'][sel], show[sel])
                _, hi = broken(yp[sel], removal_npz[f'{case}__{key}__max'][sel], show[sel])
                ax.fill_between(y, lo, hi, color=color, alpha=0.25, lw=0)
                ax.plot(y, m, color=color, ls=ls, lw=1.0, label=label)
            ax.set_xlim(0, 60)
            ax.set_yticks(YTICKS[row])
            ax.set_ylim(*YLIM[row])                 # after the ticks, so that the limits are exactly these
            if row == 1:
                ax.set_xlabel(r'$y^+$')
            ax.set_title(title, loc='center')
            S.panel_label(ax, letters[3 * row + col])
            record += coverage(ax, letters[3 * row + col], case, parts, removal_npz, pr, yp, sel)
        axes[row, 0].set_ylabel(r'phase relative to $-\langle u\theta\rangle$ (deg)' if row == 0
                                else r'phase relative to $-\langle v\theta\rangle$ (deg)')
    hx, lx = axes[0, 0].get_legend_handles_labels()
    fig.legend(hx, ['total removal, including harmonic pressure', 'slow pressure', 'dissipation',
                    'rapid pressure; in (a)–(c) relative to minus the shear production'],
               loc='outside lower center', ncol=2, frameon=False)
    thresholds = all(ax.get_ylim()[0] < -90 and ax.get_ylim()[1] > 90 for ax in axes.flat)
    S.save(fig, 'fig04_phases', S.PAGE, sources=['removal_relaxation.npz', 'response_profiles.npz'],
           statement='Over the band the total removal opposes the flux, the rapid pressure opposes the shear production and '
                     'each part has its own phase; next to the wall, below the band, the slow pressure supplies streamwise flux; '
                     'in the wall-normal budget of the heated wall the rapid pressure supplies flux.')
    side = S.FIGDIR / 'fig04_phases.checks.json'
    checks = json.loads(side.read_text())
    checks['ordinate_coverage'] = dict(
        rule='every retained mean and realization minimum and maximum of every drawn curve, at the heights drawn '
             '(1 <= y+ <= 60.5, outside the gaps), lies at least margin_fraction of the axis span inside the axis limits; '
             'the +-90 degree thresholds lie inside every axis',
        margin_fraction=ORDINATE_MARGIN, panels=record, thresholds_inside=bool(thresholds),
        all_inside=bool(thresholds and all(r['inside'] for r in record)))
    side.write_text(json.dumps(checks, indent=1) + '\n')
    bad = [f"({r['panel']}) {r['curve']}" for r in record if not r['inside']]
    print(f"ordinate coverage: {len(record) - len(bad)} of {len(record)} curves inside; thresholds inside: {thresholds}")
    if bad or not thresholds:
        raise SystemExit(f'ordinate does not cover the retained data: {bad}')


if __name__ == '__main__':
    main()
