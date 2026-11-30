"""Figure 10. Closure amplitude and profile errors against wavelength for 38 cases at both Reynolds numbers, and the kh = 2 comparison across realizations. The dimensional wavelength axis uses the illustrative air properties in wavelength_comparison.json."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import transforms  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RUNS = (('long_waves', 180.0, True), ('re_tau_395', 395.0, False))     # Full 72 h/u_tau sample at 395.
AMP = ('QUAD', 'ALG', 'REL-CONV', 'REL-CONST')
ERR = ('QUAD', 'ALG', 'GGDH-PUB', 'EDD-PRT', 'REL-CONV', 'REL-CONST')
# A4 classes at kh = 2, in the order of their columns on the kh = 2 axes and in (d): advected, then not advected
ADVECTED = ('REL-CONST', 'REL-ONE', 'REL', 'REL-LAW')
NOT_ADVECTED = ('QUAD', 'ALG', 'GGDH', 'GGDH-PUB', 'EDD', 'EDD-PRT')
CLASSES_ORDER = ADVECTED + NOT_ADVECTED
CLASSES_AMP = ('REL-CONST', 'REL-ONE', 'REL', 'REL-LAW', 'QUAD', 'ALG')
CLASSES_CASES = [f'dev{i}' for i in range(1, 9)] + ['wall_dev']
# Every panel uses the colours and markers from figure_style.CLOSURES.
LOCAL = {k: S.CLOSURES['GGDH-0.3' if k == 'GGDH-PUB' else k] for k in ('QUAD', 'ALG', 'GGDH', 'GGDH-PUB', 'EDD', 'EDD-PRT')}
CLOSURE_NAMES = {k: S.CLOSURES[k] for k in ADVECTED + ('REL-CONV',)}
CLOSURE_NAMES.update(LOCAL)
# Re_tau: fill, marker size and the style of the joining line
SIZE = {True: 3.0, False: 4.4}
JOIN = {True: '-', False: (0, (3.0, 1.6))}


def style(lab):
    name, col, mk = CLOSURE_NAMES[lab]
    return name, col, mk


def scatter(ax, x, y, lab, filled, size=None, zorder=None):
    name, col, mk = style(lab)
    ax.plot(x, y, ls='none', marker=mk, ms=size or SIZE[filled], mec=col, mfc=col if filled else 'white', mew=0.8,
            zorder=zorder if zorder is not None else (4 if filled else 3))


def cases(a10, b):
    """(lambda+, Re, filled, values{closure: (amp_x, err_x, err_y)}, case) for every modulated case of the two runs."""
    out = []
    for tag, re, filled in RUNS:
        for n, row in b[tag]['cases'].items():
            qa = a10['runs'][tag]['cases'][n]
            lam = 2 * np.pi / row['kh'] * re
            vals = {'QUAD': (qa['amp_x'], qa['x'], qa['y'])}
            for lab in ('REL-CONV', 'REL-CONST', 'ALG', 'GGDH-PUB', 'EDD-PRT'):
                vals[lab] = (row[f'{lab}|amplitude_x'], row[f'{lab}|error_x'], row[f'{lab}|error_y'])
            out.append((lam, re, filled, vals, n))
    return out


def join(ax, rows, joined, labels, col_index):
    """Thin line through the points of one heating family at one Re_tau, per closure, in order of wavelength."""
    by_case = {(re, n): (lam, vals) for lam, re, filled, vals, n in rows}
    for tag, re, filled in RUNS:
        for family, names in joined[tag].items():
            pts = sorted(by_case[(re, n)] for n in names)
            for lab in labels:
                _, col, _ = style(lab)
                ax.plot([p[0] for p in pts], [p[1][lab][col_index] for p in pts], color=col, lw=0.55, ls=JOIN[filled],
                        alpha=0.85, zorder=2)


def kh2_value(a4, a10b, case, lab, key):
    """Summary (median, min, max over R2-R6) of one class at kh = 2: the quadratic form from A10b, the others from A4."""
    return a10b['kh2'][case][key] if lab == 'QUAD' else a4['kh2'][f'{case}|{lab}'][key]


def kh2_axis(ax, a4, a10b, labels, key):
    """Medians over R2-R6 at kh = 2 (Re_tau = 180): one column per class, the eight prescribed profiles filled just
    left of the column centre and the heated wall open just right of it; the two groups labelled under the axis."""
    pos = {lab: j for j, lab in enumerate(CLASSES_ORDER)}
    for lab in labels:
        j = pos[lab]
        prof = [kh2_value(a4, a10b, c, lab, key)['median'] for c in CLASSES_CASES[:-1]]
        wall = kh2_value(a4, a10b, 'wall_dev', lab, key)['median']
        scatter(ax, [j - 0.14] * len(prof), prof, lab, True, size=SIZE[True])
        scatter(ax, [j + 0.24], [wall], lab, False, size=SIZE[True] + 0.4)
    S.background(ax.axvline(len(ADVECTED) - 0.5, color=S.GRID, lw=0.7, zorder=0))
    ax.set_xlim(-0.6, len(CLASSES_ORDER) - 0.4)
    # the two groups: a line under the columns of each, 3.5 pt below the axis, and its name under the line
    under = transforms.offset_copy(ax.get_xaxis_transform(), fig=ax.figure, y=-3.5, units='points')
    for lo, hi in ((-0.4, len(ADVECTED) - 0.6), (len(ADVECTED) - 0.4, len(CLASSES_ORDER) - 0.6)):
        ax.plot([lo, hi], [0, 0], transform=under, color=S.INK2, lw=0.6, clip_on=False, solid_capstyle='butt')
    ax.set_xticks([(len(ADVECTED) - 1) / 2, len(ADVECTED) + (len(NOT_ADVECTED) - 1) / 2])
    ax.set_xticklabels(['with', 'without'])
    ax.tick_params(axis='x', length=0, pad=6.5)
    ax.tick_params(labelleft=False)
    ax.set_xlabel('advection, $kh=2$', labelpad=1.5)


def mm_axis(ax, wall_unit_mm):
    """Second wavelength axis on top of a sweep axis: lambda in mm for air at u_tau = 0.3 m/s."""
    top = ax.secondary_xaxis('top', functions=(lambda v: v * wall_unit_mm, lambda v: v / wall_unit_mm))
    top.set_xticks([10, 100, 1000]); top.set_xticklabels(['10', '100', '1000'])
    top.xaxis.set_minor_formatter(plt.NullFormatter())
    top.set_xlabel('wavelength in air (mm)', labelpad=3.0)
    return top


def main():
    a10 = S.load_json('quadratic_form.json')
    a4 = S.load_json('closure_classes_extended.json')
    an1 = S.load_json('wavelength_comparison.json')
    a10b = S.load_json('quadratic_form_closure_classes.json')
    b = {tag: S.load_json(f'prediction_scores_{tag}.json') for tag, _, _ in RUNS}
    joined = an1['joined_families']; wall_unit_mm = an1['wall_unit_mm']
    rows = cases(a10, b)
    fig = plt.figure(figsize=(S.PAGE, 5.4), layout='constrained')
    outer = fig.add_gridspec(2, 2)
    axes = {}
    for key, cell in dict(a=outer[0, 0], b=outer[0, 1], c=outer[1, 0]).items():
        sg = cell.subgridspec(1, 3, width_ratios=[0.2, 1.0, 0.8])
        u = fig.add_subplot(sg[0, 0]); m = fig.add_subplot(sg[0, 1], sharey=u); k = fig.add_subplot(sg[0, 2], sharey=u)
        axes[key] = (u, m, k)
    axd = fig.add_subplot(outer[1, 1])
    # ---- (a) amplitude ratio
    u, m, k = axes['a']
    for j, (tag, re, filled) in enumerate(RUNS):
        ctrl = a10['runs'][tag]['uniform_control']
        for i, lab in enumerate(AMP):
            scatter(u, [0.2 * (i - 1.5) + 0.05 * (j - 0.5)], [ctrl[lab]['amplitude_x']], lab, filled)
    join(m, rows, joined, AMP, 0)
    for lam, re, filled, vals, n in rows:
        for lab in AMP:
            scatter(m, [lam], [vals[lab][0]], lab, filled)
    kh2_axis(k, a4, a10b, CLASSES_AMP, 'amplitude_x')
    for ax in (u, m, k):
        ax.axhline(1.0, color=S.MUTED, lw=0.7, zorder=0)
    u.set_yscale('log')
    m.set_xscale('log'); m.set_xlabel(r'heating wavelength $\lambda^+$'); m.tick_params(labelleft=False)
    u.set_ylim(0.5, 9); u.set_yticks([0.5, 1, 2, 4, 8]); u.set_yticklabels(['0.5', '1', '2', '4', '8'])
    u.set_ylabel('streamwise heat-flux amplitude,\nclosure over DNS')
    # ---- (b) streamwise profile error, (c) wall-normal profile error
    for key, col in (('b', 1), ('c', 2)):
        u, m, k = axes[key]
        comp = 'x' if col == 1 else 'y'
        for j, (tag, re, filled) in enumerate(RUNS):
            ctrl = a10['runs'][tag]['uniform_control']
            for i, lab in enumerate(ERR):
                scatter(u, [0.15 * (i - 2.5) + 0.05 * (j - 0.5)], [ctrl[lab][f'error_{comp}']], lab, filled)
        join(m, rows, joined, ERR, col)
        for lam, re, filled, vals, n in rows:
            for lab in ERR:
                scatter(m, [lam], [vals[lab][col]], lab, filled)
        kh2_axis(k, a4, a10b, CLASSES_ORDER, f'error_{comp}')
        u.set_yscale('log'); m.set_xscale('log'); m.tick_params(labelleft=False)
        u.set_ylim(0.015, 12); m.set_xlabel(r'heating wavelength $\lambda^+$')
        u.set_ylabel(('streamwise' if col == 1 else 'wall-normal') + ' heat flux,\nprofile error relative to DNS')
    for key in 'abc':
        u, m, k = axes[key]
        u.set_xlim(-0.5, 0.5); u.set_xticks([])
        u.set_xlabel('uniform')
        m.set_xlim(150, 25000)
        if key in 'ab':                 # the top row; (c) shares the wavelength range of (a) above it
            mm_axis(m, wall_unit_mm)
        S.panel_label(u, key)
    # ---- (d) variance production at kh = 2
    labels = [f'{i}' for i in range(1, 9)] + ['wall']
    for i, case in enumerate(CLASSES_CASES):
        for j, lab in enumerate(CLASSES_ORDER):
            s = kh2_value(a4, a10b, case, lab, 'variance_production_ratio')
            x = i + 0.085 * (j - (len(CLASSES_ORDER) - 1) / 2)
            name, col, mk = style(lab)
            axd.errorbar([x], [s['median']], yerr=[[s['median'] - s['min']], [s['max'] - s['median']]], fmt='none', ecolor=col, elinewidth=0.7)
            scatter(axd, [x], [s['median']], lab, True, size=SIZE[True])
    axd.axhline(1.0, color=S.MUTED, lw=0.7, zorder=0)
    axd.set_yscale('log'); axd.set_ylim(0.3, 25); axd.set_yticks([0.5, 1, 2, 5, 10, 20]); axd.set_yticklabels(['0.5', '1', '2', '5', '10', '20'])
    axd.set_xticks(range(9)); axd.set_xticklabels(labels); axd.set_xlim(-0.6, 8.6)
    axd.set_xlabel(r'prescribed profile $m$, or heated wall ($kh=2$, $Re_\tau=180$)')
    axd.set_ylabel('temperature-variance production,\nclosure over DNS')
    S.panel_label(axd, 'd')
    # ---- legend: closures (advected first), and what fill, size and line mean
    shown = ('REL-CONST', 'REL-CONV', 'REL', 'REL-LAW', 'QUAD', 'ALG', 'GGDH', 'GGDH-PUB', 'EDD', 'EDD-PRT')
    handles = [Line2D([], [], ls='none', marker=style(l)[2], mec=style(l)[1], mfc=style(l)[1], ms=4, mew=0.8, label=style(l)[0]) for l in shown]
    handles += [Line2D([], [], color=S.INK2, lw=0.55, ls=JOIN[True], marker='o', mec=S.INK2, mfc=S.INK2, ms=SIZE[True],
                       label=r'$Re_\tau=180$: filled, small, solid line'),
                Line2D([], [], color=S.INK2, lw=0.55, ls=JOIN[False], marker='o', mec=S.INK2, mfc='white', ms=SIZE[False],
                       label=r'$Re_\tau=395$: open, large, dashed line'),
                Line2D([], [], ls='none', marker='o', mec=S.INK2, mfc='white', ms=SIZE[True] + 0.4,
                       label=r'at $kh=2$: heated wall open, profiles filled')]
    fig.legend(handles=handles, loc='outside upper center', ncol=3, handletextpad=0.3, columnspacing=1.2, handlelength=2.2)
    statement = ('On one metric, the band amplitude of the streamwise flux, the algebraic forms miss the amplitude at short waves '
                 'several-fold while the transported relaxation closure does not.')
    S.save(fig, 'fig07_closures', S.PAGE, sources=['quadratic_form.json', 'quadratic_form_closure_classes.json', 'prediction_scores_long_waves.json',
                                                   'prediction_scores_re_tau_395.json', 'results/closure_classes_extended.json',
                                                   'results/wavelength_comparison.json'], statement=statement)


if __name__ == '__main__':
    main()
