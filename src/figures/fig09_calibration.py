"""Figure 9: what a calibration on uniform heating determines (streamwise flux, calibration_identifiability.py).

(a) correlation of the two inputs, the flux and its shear production, over the calibration samples against y+
(U: the eight uniformly heated scalars of R1; J: U plus the eight scalars modulated at kh = 2), median and range over
calibrations on R1-R6; (b) the rapid coefficient c (dimensionless) and (c) the coefficient b of the remaining removal
(units u_tau/h, the outer units of the simulations) against y+, from the sum fit (both fitted to the total removal)
and from the split fit, the part-wise least-squares fit (c fitted to the measured rapid pressure, b to the measured
remaining removal), which is the measured reference of the sum fit's coefficients; (d) error of the modelled removal
and (e) of the flux it gives when it closes the measured budget, for each fit and calibration set, all fits made on
R1. Calibration sets as calibration_identifiability.py forms them (calibration_samples, coefficients): open symbols,
set U, the eight uniformly heated scalars of R1; filled symbols, set J, U plus the eight scalars of R1 modulated at kh = 2, that
is all EIGHT pairs for every test under uniform heating and for the heated wall (kh = 2 and 4), and SEVEN pairs (both
R1 members of the tested profile's pair left out) for a prescribed profile tested at kh = 2.
  left, uniform heating: the uniform members of the five realizations R2-R6 (the eight prescribed profiles, one mark
    each at the median over R2-R6, joined by a line over their extent; and, separately, the uniformly heated wall,
    median and range over R2-R6). They have the thermal condition of the calibration set U but not its realization:
    tests on the training heating, not scores on the fit sample itself;
  right, modulated heating: the eight prescribed profiles and the heated wall at kh = 2 (tests on the five
    realizations R2-R6: median and range; the heated wall is in no calibration set), and the heated wall at kh = 4,
    which has one score per continuation run: the continuation of R6 (wavenumber sweep) and that of R1, the
    calibration parent (twelve-wavenumber set).
Ringed in both blocks: profile 1 under the SAME fit, the sum fit on set U, tested on its uniform
member (left) and on its partner modulated at kh = 2 (right), so that one profile can be followed across the two
heatings (calibration_identifiability.json:kh2 'ref1|x|U|SUM' and 'dev1|x|U|SUM').
Panel (e) is logarithmic so that the uniform-heating flux errors (to about 3) and the modulated ones (about 0.05)
are both readable.

Reads results/calibration_identifiability.{json,npz}. Writes output/figures/fig09_calibration.pdf.
"""
from pathlib import Path
import sys

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

J = S.load_json('calibration_identifiability.json')
Z = S.load_npz('calibration_identifiability.npz')
FITS = (('ONE', 'one term', S.SERIES[2], '^'), ('SUM', 'sum fit', S.SERIES[7], 'o'), ('SPLIT', 'split fit', S.SERIES[0], 's'))
SETS = (('U', 'uniform heating', 'white'), ('J', 'uniform + modulated at $kh=2$', None))
RING = dict(marker='o', ms=8.0, mfc='none', mec=S.INK, mew=0.7, ls='none', zorder=5)   # profile 1, sum fit on set U


def profile(key):
    y = Z['y_plus']
    return y, Z[f'{key}__median'], Z[f'{key}__min'], Z[f'{key}__max']


def coefficient_panel(ax, coef, ylabel):
    for fit, set_, col, ls, label in (('SUM', 'U', S.SERIES[7], '-', 'sum fit, uniform heating'),
                                      ('SUM', 'J', S.SERIES[7], '--', 'sum fit, uniform + modulated'),
                                      ('SPLIT', 'U', S.SERIES[0], '-', 'split fit (least squares to\neach measured part), uniform')):
        y, med, lo, hi = profile(f'x__{set_}__{fit}__{coef}')
        ax.fill_between(y, lo, hi, color=col, alpha=0.18, lw=0)
        ax.plot(y, med, color=col, ls=ls, lw=1.1, label=label)
    S.background(ax.axhline(0, color=S.GRID, lw=0.6, zorder=0))
    ax.set_xlim(5, 60); ax.set_xlabel(r'$y^+$'); ax.set_ylabel(ylabel)


def cases():
    """(x position, label, key prefix in kh2 or other, replicated)"""
    out = [(m - 1, f'{m}', f'dev{m}', True) for m in range(1, 9)]
    out += [(9.0, 'wall', 'wall_dev', True), (10.7, 'test', 'wavenumber_sweep:wall_dev_k4', False),
            (11.9, 'calib.', 'wall_twelve_wavenumbers:wall_k8', False)]
    return out


OFF = {('ONE', 'U'): -0.30, ('ONE', 'J'): -0.18, ('SUM', 'U'): -0.06, ('SUM', 'J'): 0.06, ('SPLIT', 'U'): 0.18, ('SPLIT', 'J'): 0.30}


def uniform_panel(ax, score, labels=True):
    """Tests under uniform heating: the uniform members of R2-R6, fits on R1 (the thermal condition of set U)."""
    for fit, _, col, mk in FITS:
        for set_, _, face in SETS:
            xx = 0 + OFF[(fit, set_)]
            med = [J['kh2'][f'ref{m}|x|{set_}|{fit}'][score]['median'] for m in range(1, 9)]
            ax.plot([xx, xx], [min(med), max(med)], color=col, lw=0.8, zorder=2)
            ax.plot([xx] * len(med), med, ls='none', marker=mk, ms=2.6, mfc=face or col, mec=col, mew=0.6, zorder=3)
            if (fit, set_) == ('SUM', 'U'):                  # profile 1 (med[0]) under the sum fit on set U
                ax.plot([xx], [med[0]], **RING)
            s = J['kh2'][f'wall_ref|x|{set_}|{fit}'][score]
            ax.errorbar([1 + OFF[(fit, set_)]], [s['median']], yerr=[[s['median'] - s['min']], [s['max'] - s['median']]], fmt=mk,
                        ms=3.4, mfc=face or col, mec=col, ecolor=col, elinewidth=0.8, capsize=0, mew=0.8)
    ax.set_xticks([0, 1]); ax.set_xticklabels(['profiles', 'wall'])
    ax.set_xlim(-0.5, 1.5)
    if labels:
        ax.text(0.5, -0.2, 'uniform heating', transform=ax.get_xaxis_transform(), ha='center', va='top')
    else:
        ax.tick_params(labelbottom=False)


def error_panel(ax, score, labels=True):
    off = OFF
    for x, lab, key, rep in cases():
        for fit, _, col, mk in FITS:
            for set_, _, face in SETS:
                xx = x + off[(fit, set_)]
                if rep:
                    s = J['kh2'][f'{key}|x|{set_}|{fit}'][score]
                    ax.errorbar([xx], [s['median']], yerr=[[s['median'] - s['min']], [s['max'] - s['median']]], fmt=mk, ms=3.4,
                                mfc=face or col, mec=col, ecolor=col, elinewidth=0.8, capsize=0, mew=0.8)
                else:
                    v = J['other_wavenumbers'][f'{key}|x|{set_}|{fit}'][score]
                    ax.plot([xx], [v], ls='none', marker=mk, ms=3.4, mfc=face or col, mec=col, mew=0.8)
    # profile 1 at kh = 2 under the same sum fit on set U as the ring of the uniform block
    ax.plot([0 + off[('SUM', 'U')]], [J['kh2']['dev1|x|U|SUM'][score]['median']], **RING)
    S.background(ax.axvline(8.25, color=S.GRID, lw=0.6)); S.background(ax.axvline(9.8, color=S.GRID, lw=0.6))
    ax.set_xticks([x for x, *_ in cases()]); ax.set_xticklabels([lab for _, lab, *_ in cases()])
    ax.set_xlim(-0.6, 12.5)
    if not labels:
        ax.tick_params(labelbottom=False)
        return
    ax.text(3.5, -0.2, r'prescribed profile $m$, $kh=2$', transform=ax.get_xaxis_transform(), ha='center', va='top')
    ax.text(9.0, -0.2, r'$kh=2$', transform=ax.get_xaxis_transform(), ha='center', va='top')
    ax.text(11.3, -0.2, r'wall, $kh=4$', transform=ax.get_xaxis_transform(), ha='center', va='top')


def main():
    fig = plt.figure(figsize=(S.PAGE, 5.32), layout='constrained')     # 5.45 + one legend row (ring of profile 1)
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 0.72, 0.86], width_ratios=[0.92, 1.16, 0.92])
    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])]
    uni = []
    for j in range(2):                                     # (d) removal error, (e) flux error, each the full width
        cell = gs[1 + j, :].subgridspec(1, 2, width_ratios=[0.2, 1.0], wspace=0.01)
        u = fig.add_subplot(cell[0, 0], sharex=uni[0] if uni else None)
        m = fig.add_subplot(cell[0, 1], sharey=u, sharex=ax[3] if len(ax) > 3 else None)
        uni.append(u); ax.append(m)
    # (a) collinearity
    for set_, col, ls, label in (('U', S.INK, '-', 'uniform heating'), ('J', S.INK, '--', 'uniform + modulated\nat $kh=2$')):
        y, med, lo, hi = profile(f'x__{set_}__collinearity__correlation')
        ax[0].fill_between(y, lo, hi, color=col, alpha=0.18, lw=0)
        ax[0].plot(y, med, color=col, ls=ls, lw=1.1, label=label)
    ax[0].set_xlim(5, 60); ax[0].set_ylim(0.25, 1.08); ax[0].set_yticks(np.arange(0.4, 1.01, 0.1)); ax[0].set_xlabel(r'$y^+$')
    ax[0].set_ylabel('correlation of the two inputs')
    ax[0].legend(loc='lower right', handlelength=1.8)
    # (b, c) coefficients
    coefficient_panel(ax[1], 'c', r'rapid coefficient $c$')
    ax[1].set_ylim(-1.45, 4.75); ax[1].set_yticks([-1, 0, 1, 2, 3, 4])
    ax[1].legend(loc='upper left', handlelength=1.8)
    coefficient_panel(ax[2], 'b', 'coefficient $b$ of the remaining\nremoval ($u_\\tau/h$)')
    ax[2].set_ylim(-4.5, 20.5)
    # (d, e) errors
    uniform_panel(uni[0], 'removal', labels=False); error_panel(ax[3], 'removal', labels=False)
    uni[0].set_ylabel('error of the\nmodelled removal'); uni[0].set_ylim(0, 1.25); ax[3].tick_params(labelleft=False)
    w2 = {s_: J['kh2'][f'wall_dev|x|{s_}|SUM']['removal']['median'] for s_ in ('U', 'J')}
    ax[3].annotate('', xy=(8.62, w2['J']), xytext=(8.62, w2['U']),
                   arrowprops=dict(arrowstyle='-|>', color=S.SERIES[7], lw=0.8, mutation_scale=6, shrinkA=0, shrinkB=0))
    uniform_panel(uni[1], 'flux'); error_panel(ax[4], 'flux')
    uni[1].set_yscale('log'); uni[1].set_ylim(0.03, 4.5)
    uni[1].set_yticks([0.05, 0.1, 0.2, 0.5, 1, 2]); uni[1].set_yticklabels(['0.05', '0.1', '0.2', '0.5', '1', '2'])
    uni[1].set_ylabel('error of the\nreconstructed flux'); ax[4].tick_params(labelleft=False)
    handles = [Line2D([], [], ls='none', marker=mk, ms=3.6, mfc=col, mec=col, label=label) for _, label, col, mk in FITS]
    handles += [Line2D([], [], ls='none', marker='o', ms=3.6, mfc='white', mec=S.INK2, label='calibrated on uniform heating'),
                Line2D([], [], ls='none', marker='o', ms=3.6, mfc=S.INK2, mec=S.INK2, label='on uniform + modulated at $kh=2$'),
                Line2D([], [], **dict(RING, label='profile 1, sum fit on uniform heating'))]
    fig.legend(handles=handles, loc='outside lower center', ncol=3, handlelength=1.0)
    for a, letter in zip(ax[:3] + uni, 'abcde'):
        S.panel_label(a, letter)
    S.save(fig, 'fig09_calibration', S.PAGE, sources=['calibration_identifiability.json', 'calibration_identifiability.npz'],
           statement='Fitted to the total removal on uniform heating, two coefficients come out far from fits to the measured parts, '
                     'with small removal but large flux errors under uniform heating; one added modulated wavenumber lowers its '
                     'profile errors and raises its heated-wall error.')


if __name__ == '__main__':
    main()
