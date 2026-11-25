"""Figure 10: the uniformly heated channel predicted to Re_tau = 5000 from each target's velocity statistics
(rate_laws_and_prediction.py), with the closures calibrated on the present DNS at Re_tau = 180.

(a, b) <u theta>+ against y+ for Kawamura's Re_tau = 395 and the Hoyas group's Re_tau = 5043: DNS; relaxation with
two rate constants (form 'CONST'), with the coefficient profiles (form 'SHEAR', held beyond y+ = 90) and with rates
from the velocity budgets (form 'BUDGET'); gradient diffusion with C_theta = 0.3 (the streamwise flux of the baseline
of rate_laws_and_prediction.py, temperature from Pr_t = 0.85); the quadratic algebraic form (Abe & Suga, C from the
present DNS; prediction_baselines.py).
(c) error of the peak <u theta> against Re_tau on the twelve targets, each at its own Re_tau (closure: colour and
marker; source group: fill, filled Kawamura, open Hoyas group (Alcantara-Avila et al. 2018 for 500-2000, 2021 for
5043), lower half Sapienza), with the range of the 24 variants of the robustness test (eight calibration cases, three
holding heights) as a grey bar per target; the gradient-diffusion points sit on a lower axis segment. (d) error of
the Nusselt number, beside the eddy diffusivity with Pr_t = 0.85 and with the Pr_t profile of the present
Re_tau = 180 DNS (prediction_baselines.py).

Reads results/rate_laws_and_prediction.{json,npz} and prediction_baselines.{json,npz}; the DNS profiles of the targets
are third-party data and are read from the parsed public databases (reference_data/databases_cache.npz, written by
`python3 -I src/public_databases.py`), on the grid stored in rate_laws_and_prediction.npz.
Writes output/figures/fig10_higher_re.pdf.
"""
from pathlib import Path
import sys

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import public_databases as DB  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

A = S.load_json('rate_laws_and_prediction.json')['prediction']['table']
Z = S.load_npz('rate_laws_and_prediction.npz')
B = S.load_json('prediction_baselines.json')
ZB = S.load_npz('prediction_baselines.npz')
TARGETS = B['targets']
D = DB.load_all()                  # the DNS profiles of the targets (third-party data, not stored in results/)
for _name in TARGETS:
    assert np.array_equal(np.asarray(D[_name]['y']), Z[f'{_name}__y']), f'{_name}: grid of the database differs from the prediction grid'
BUDGET_LABEL = 'relaxation, rates from the velocity budgets'
PRT_PROFILE_LABEL = r'eddy diffusivity, $Pr_t$ profile'
# key: (label, colour, marker, line style in (a,b), unused index; every point is drawn at its own Re_tau)
STYLE = {
    'CONST': (S.CLOSURES['REL-CONST'][0], S.CLOSURES['REL-CONST'][1], 'o', '-', -2),
    'SHEAR': (S.CLOSURES['REL-CONV'][0], S.CLOSURES['REL-CONV'][1], 's', '--', -1),
    'BUDGET': (BUDGET_LABEL, S.SERIES[2], '^', '-.', 0),
    'GGDH': (S.CLOSURES['GGDH-0.3'][0], S.CLOSURES['GGDH-0.3'][1], 'P', ':', 1),
    'QUAD': (S.CLOSURES['QUAD'][0], S.CLOSURES['QUAD'][1], 'X', (0, (5, 1.5, 1, 1.5)), 2),
    'PRT': (S.CLOSURES['EDD-PRT'][0], S.CLOSURES['EDD-PRT'][1], '>', '-', 1),
    'PRTP': (PRT_PROFILE_LABEL, S.SERIES[4], '<', '-', 2),
}


def profile(name, key):
    if key == 'DNS':
        return np.asarray(D[name]['qx'])
    if key == 'SHEAR':
        return Z[f'{name}__present180__qx']
    if key == 'GGDH':
        return Z[f'{name}__PRT__qx']
    if key == 'QUAD':
        return ZB[f'{name}__quad_qx']
    return ZB[f'{name}__{key}__qx']


def peak_error(name, key):
    if key == 'QUAD':
        return B['quadratic_form']['cases'][name]['qx_peak']
    if key == 'GGDH':
        return A[f'{name}|PRT']['qx_peak']
    return A[f'{name}|present180|{key}']['qx_peak']


def nusselt_error(name, key):
    if key == 'PRT':
        return A[f'{name}|PRT']['nusselt_error']
    if key == 'PRTP':
        return B['prt_profile_baseline']['cases'][name]['nusselt_error']
    return A[f'{name}|present180|{key}']['nusselt_error']


FILL = {'K': 'full', 'H': 'none', 'R': 'bottom'}   # source group of a target: Kawamura filled, Hoyas group open, Sapienza half


def points(ax, keys, value, band_key):
    """Every target at its own Re_tau (no displacement); the closure is the colour and marker shape, the source
    group the fill (filled Kawamura, open Hoyas group, lower half Sapienza)."""
    for name, t in TARGETS.items():
        re = t['re']; lo, hi = B['variants_24']['per_target'][name][band_key]
        S.background(ax.vlines(re, 100 * lo, 100 * hi, color=S.BAND, lw=6, zorder=0))
    for key in keys:
        label, col, mk, _, _ = STYLE[key]
        for name, t in TARGETS.items():
            fs = FILL[name[0]]
            kw = dict(ls='none', marker=mk, ms=3.6, mec=col, mew=0.7, zorder=3)
            if fs == 'none':
                ax.plot([t['re']], [100 * value(name, key)], mfc='white', **kw)
            else:
                ax.plot([t['re']], [100 * value(name, key)], mfc=col, fillstyle=fs, markerfacecoloralt='white', **kw)
    ax.set_xscale('log'); ax.set_xlim(140, 6500)
    ax.set_xticks([200, 500, 1000, 2000, 5000]); ax.set_xticklabels(['200', '500', '1000', '2000', '5000'])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())


def main():
    fig = plt.figure(figsize=(S.PAGE, 4.9), layout='constrained')
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
    pa, pb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    sub = gs[1, 0].subgridspec(2, 1, height_ratios=[3.2, 1], hspace=0.04)
    pc, pc2 = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
    pd = fig.add_subplot(gs[1, 1])
    # (a, b) profiles
    for ax, name in ((pa, 'K395'), (pb, 'H5000')):
        y = Z[f'{name}__y']; re = TARGETS[name]['re']
        ax.plot(y, profile(name, 'DNS'), color=S.INK, lw=1.6, zorder=2)
        for key in ('CONST', 'SHEAR', 'BUDGET', 'GGDH', 'QUAD'):
            _, col, _, ls, _ = STYLE[key]
            ax.plot(y, profile(name, key), color=col, ls=ls, lw=1.1, zorder=3)
        ax.set_xscale('log'); ax.set_xlim(1, re); ax.set_ylim(0, 9.2)
        ax.set_xlabel(r'$y^+$'); ax.set_ylabel(r'$\langle u\theta\rangle^+$')
        src = 'Kawamura' if name.startswith('K') else 'Hoyas group'
        ax.text(0.97, 0.95, f'{src}, $Re_\\tau = {re:.0f}$', transform=ax.transAxes, ha='right', va='top')
    # (c) peak error, broken axis
    keys_c = ('CONST', 'SHEAR', 'BUDGET', 'QUAD', 'GGDH')
    for ax in (pc, pc2):
        points(ax, keys_c, peak_error, 'qx_peak')
        S.background(ax.axhline(0, color=S.GRID, lw=0.6, zorder=0))
    pc.set_ylim(-7, 14); pc2.set_ylim(-71, -66); pc2.set_yticks([-70, -68])
    pc.spines['bottom'].set_visible(False); pc2.spines['top'].set_visible(False)
    pc.tick_params(axis='x', which='both', bottom=False, labelbottom=False); pc2.tick_params(axis='x', which='both', top=False)
    for ax, yy in ((pc, 0.0), (pc2, 1.0)):
        kw = dict(transform=ax.transAxes, color=S.INK2, lw=0.6, clip_on=False)
        for xx in (0.0, 1.0):
            ax.plot([xx - 0.012, xx + 0.012], [yy - 0.03 * (3.2 if yy == 1.0 else 1), yy + 0.03 * (3.2 if yy == 1.0 else 1)], **kw)
    pc.set_ylabel(r'error of the peak $\langle u\theta\rangle$ (%)'); pc2.set_xlabel(r'$Re_\tau$')
    # (d) Nusselt-number error
    points(pd, ('CONST', 'SHEAR', 'BUDGET', 'PRT', 'PRTP'), nusselt_error, 'nusselt_error')
    S.background(pd.axhline(0, color=S.GRID, lw=0.6, zorder=0))
    pd.set_ylim(-8.5, 8.5); pd.set_xlabel(r'$Re_\tau$'); pd.set_ylabel('error of the Nusselt number (%)')
    # legend
    h = [Line2D([], [], color=S.INK, lw=1.6, label='DNS')]
    for key in ('CONST', 'SHEAR', 'BUDGET', 'GGDH', 'QUAD', 'PRT', 'PRTP'):
        label, col, mk, ls, _ = STYLE[key]
        if key in ('PRT', 'PRTP'):
            h.append(Line2D([], [], ls='none', marker=mk, ms=3.6, mfc=col, mec=col, label=label))
        else:
            h.append(Line2D([], [], color=col, ls=ls, lw=1.1, marker=mk, ms=3.6, label=label))
    h.append(Patch(color=S.BAND, label='range of 24 calibration variants'))
    h += [Line2D([], [], ls='none', marker='o', ms=4, mec=S.INK2, mfc=S.INK2, label='(c, d) Kawamura, filled'),
          Line2D([], [], ls='none', marker='o', ms=4, mec=S.INK2, mfc='white', label='(c, d) Hoyas group, open'),
          Line2D([], [], ls='none', marker='o', ms=4, mec=S.INK2, mfc=S.INK2, fillstyle='bottom', markerfacecoloralt='white',
                 label='(c, d) Sapienza, lower half filled')]
    fig.legend(handles=h, loc='outside lower center', ncol=3, handlelength=2.6)
    for ax, letter in ((pa, 'a'), (pb, 'b'), (pc, 'c'), (pd, 'd')):
        S.panel_label(ax, letter)
    S.save(fig, 'fig10_higher_re', S.PAGE,
           sources=['rate_laws_and_prediction.json', 'rate_laws_and_prediction.npz', 'prediction_baselines.json', 'prediction_baselines.npz'],
           statement='Two rate constants and two transport coefficients found at Re_tau = 180 give the streamwise flux of '
                     'uniformly heated channels to Re_tau = 5000 from each target\'s velocity statistics, where gradient '
                     'diffusion with C_theta = 0.3 gives a third of its peak; Nusselt-number errors beside Pr_t = 0.85 and '
                     'the Re_tau = 180 Pr_t profile.')


if __name__ == '__main__':
    main()
