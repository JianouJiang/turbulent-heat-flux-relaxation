"""Figure 7: closure classes on one metric. Every closure is given the mean temperature of the case and the velocity
statistics of the run; its coefficients come from the uniform-heat-flux scalar of the same run (or, for the two rate
constants, from Re_tau = 180).

(a) Band amplitude ratio of the streamwise flux, closure over DNS, against the heating wavelength in wall units, at
    Re_tau = 180 (filled, long_waves) and 395 (open, re_tau_395, blocks 1-32, 72 h/u_tau), for the quadratic
    algebraic form, the transported relaxation closure with two rate constants and with the conventional rate
    profiles, and the same relaxation without advection; the uniform-heating control (the uniform-heat-flux scalar of
    each run, filled 180, open 395) at the left.
(b, c) Relative profile error of the streamwise and wall-normal flux over 5 <= y+ <= 60 for the same cases and also
    gradient diffusion with C_theta = 0.3 and an eddy diffusivity with Pr_t = 0.85.
(a-c, right) kh = 2 at Re_tau = 180 (closure_classes.json and quadratic_form_closure_classes.json): medians over
    realizations R2-R6 for the eight prescribed profiles (filled) and the heated wall (open), for the nine classes:
    the quadratic algebraic form (one coefficient per realization, fitted to both components of its uniform-heat-flux
    scalar), relaxation with the rates of each pair's uniform member, with the conventional rate profiles and with
    2.3 eps/<uu>; without advection; gradient diffusion calibrated and with C_theta = 0.3; eddy diffusivity calibrated
    and with Pr_t = 0.85. (a) shows the quadratic form and the four relaxation-type classes there (the amplitude of
    gradient diffusion and eddy diffusivity is in (b) through their errors).
(d) Temperature-variance production of each closure over that of the DNS at kh = 2, Re_tau = 180 (medians over
    realizations R2-R6 with their range), the same nine classes.
Sources: results/quadratic_form.json, quadratic_form_closure_classes.json, prediction_scores_long_waves.json,
prediction_scores_re_tau_395.json, closure_classes.json. Output: output/figures/fig07_closures.pdf.

Local style: figure_style gives 'gradient diffusion, calibrated' (GGDH) and 'gradient diffusion, C_theta = 0.3'
(GGDH-0.3) the same colour and marker; this figure draws the calibrated variant with a hexagon.
"""
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RUNS = (('long_waves', 180.0, True), ('re_tau_395', 395.0, False))     # re_tau_395: the full 72 h/u_tau sample
AMP = ('QUAD', 'ALG', 'REL-CONV', 'REL-CONST')
ERR = ('QUAD', 'ALG', 'GGDH-PUB', 'EDD-PRT', 'REL-CONV', 'REL-CONST')
# the classes of closure_classes.py at kh = 2, in the order of their columns on the kh = 2 axes and in (d)
CLASSES_ORDER = ('QUAD', 'REL', 'REL-ONE', 'REL-LAW', 'ALG', 'GGDH', 'GGDH-PUB', 'EDD', 'EDD-PRT')
CLASSES_AMP = ('QUAD', 'REL', 'REL-ONE', 'REL-LAW', 'ALG')
CLASSES_CASES = [f'dev{i}' for i in range(1, 9)] + ['wall_dev']
CLOSURE_NAMES = dict(S.CLOSURES)
CLOSURE_NAMES['GGDH-PUB'] = S.CLOSURES['GGDH-0.3']
CLOSURE_NAMES['GGDH'] = (S.CLOSURES['GGDH'][0], S.CLOSURES['GGDH'][1], 'h')     # local: distinct from C_theta = 0.3


def style(lab):
    name, col, mk = CLOSURE_NAMES[lab]
    return name, col, mk


def scatter(ax, x, y, lab, filled, size=3.6, zorder=3):
    name, col, mk = style(lab)
    ax.plot(x, y, ls='none', marker=mk, ms=size, mec=col, mfc=col if filled else 'white', mew=0.8, zorder=zorder)


def cases(quadratic, b):
    """(lambda+, Re, filled, values{closure: (amp_x, err_x, err_y)}) for every modulated case of the two runs."""
    out = []
    for tag, re, filled in RUNS:
        for n, row in b[tag]['cases'].items():
            qa = quadratic['runs'][tag]['cases'][n]
            lam = 2 * np.pi / row['kh'] * re
            vals = {'QUAD': (qa['amp_x'], qa['x'], qa['y'])}
            for lab in ('REL-CONV', 'REL-CONST', 'ALG', 'GGDH-PUB', 'EDD-PRT'):
                vals[lab] = (row[f'{lab}|amplitude_x'], row[f'{lab}|error_x'], row[f'{lab}|error_y'])
            out.append((lam, re, filled, vals, n))
    return out


def kh2_value(classes, quadratic_classes, case, lab, key):
    """Summary (median, min, max over R2-R6) of one class at kh = 2: the quadratic form from
    quadratic_form_closure_classes.json, the others from closure_classes.json."""
    return quadratic_classes['kh2'][case][key] if lab == 'QUAD' else classes['kh2'][f'{case}|{lab}'][key]


def kh2_axis(ax, classes, quadratic_classes, labels, key):
    """Medians over R2-R6 at kh = 2 (Re_tau = 180): one column per class, the eight prescribed profiles filled just
    left of the column centre and the heated wall open just right of it."""
    pos = {lab: j for j, lab in enumerate(CLASSES_ORDER)}
    for lab in labels:
        j = pos[lab]
        prof = [kh2_value(classes, quadratic_classes, c, lab, key)['median'] for c in CLASSES_CASES[:-1]]
        wall = kh2_value(classes, quadratic_classes, 'wall_dev', lab, key)['median']
        scatter(ax, [j - 0.14] * len(prof), prof, lab, True, size=3.0)
        scatter(ax, [j + 0.22], [wall], lab, False, size=3.4)
    ax.set_xlim(-0.6, len(CLASSES_ORDER) - 0.4)
    ax.set_xticks([]); ax.tick_params(labelleft=False)
    ax.set_xlabel('$kh=2$')


def main():
    quadratic = S.load_json('quadratic_form.json'); classes = S.load_json('closure_classes.json')
    quadratic_classes = S.load_json('quadratic_form_closure_classes.json')
    b = {tag: S.load_json(f'prediction_scores_{tag}.json') for tag, _, _ in RUNS}
    rows = cases(quadratic, b)
    fig = plt.figure(figsize=(S.PAGE, 5.05), layout='constrained')
    outer = fig.add_gridspec(2, 2)
    axes = {}
    for key, cell in dict(a=outer[0, 0], b=outer[0, 1], c=outer[1, 0]).items():
        sg = cell.subgridspec(1, 3, width_ratios=[0.2, 1.0, 0.64])
        u = fig.add_subplot(sg[0, 0]); m = fig.add_subplot(sg[0, 1], sharey=u); k = fig.add_subplot(sg[0, 2], sharey=u)
        axes[key] = (u, m, k)
    axd = fig.add_subplot(outer[1, 1])
    # ---- (a) amplitude ratio
    u, m, k = axes['a']
    for j, (tag, re, filled) in enumerate(RUNS):
        ctrl = quadratic['runs'][tag]['uniform_control']
        for i, lab in enumerate(AMP):
            scatter(u, [0.2 * (i - 1.5) + 0.05 * (j - 0.5)], [ctrl[lab]['amplitude_x']], lab, filled)
    for lam, re, filled, vals, n in rows:
        for lab in AMP:
            scatter(m, [lam], [vals[lab][0]], lab, filled)
    kh2_axis(k, classes, quadratic_classes, CLASSES_AMP, 'amplitude_x')
    for ax in (u, m, k):
        ax.axhline(1.0, color=S.MUTED, lw=0.7, zorder=0)
    u.set_yscale('log')
    m.set_xscale('log'); m.set_xlabel(r'heating wavelength $\lambda^+$'); m.tick_params(labelleft=False)
    u.set_ylim(0.5, 9); u.set_yticks([0.5, 1, 2, 4, 8]); u.set_yticklabels(['0.5', '1', '2', '4', '8'])
    u.set_ylabel('streamwise amplitude,\nclosure over DNS')
    # ---- (b) streamwise profile error, (c) wall-normal profile error
    for key, col in (('b', 1), ('c', 2)):
        u, m, k = axes[key]
        comp = 'x' if col == 1 else 'y'
        for j, (tag, re, filled) in enumerate(RUNS):
            ctrl = quadratic['runs'][tag]['uniform_control']
            for i, lab in enumerate(ERR):
                scatter(u, [0.15 * (i - 2.5) + 0.05 * (j - 0.5)], [ctrl[lab][f'error_{comp}']], lab, filled, size=3.2)
        for lam, re, filled, vals, n in rows:
            for lab in ERR:
                scatter(m, [lam], [vals[lab][col]], lab, filled, size=3.2)
        kh2_axis(k, classes, quadratic_classes, CLASSES_ORDER, f'error_{comp}')
        u.set_yscale('log'); m.set_xscale('log'); m.tick_params(labelleft=False)
        u.set_ylim(0.015, 12); m.set_xlabel(r'heating wavelength $\lambda^+$')
        u.set_ylabel(('streamwise' if col == 1 else 'wall-normal') + ' flux,\nrelative profile error')
    for key in 'abc':
        u, m, k = axes[key]
        u.set_xlim(-0.5, 0.5); u.set_xticks([])
        u.set_xlabel('uniform')
        m.set_xlim(150, 25000)
        S.panel_label(u, key)
    # ---- (d) variance production at kh = 2
    labels = [f'{i}' for i in range(1, 9)] + ['wall']
    for i, case in enumerate(CLASSES_CASES):
        for j, lab in enumerate(CLASSES_ORDER):
            s = kh2_value(classes, quadratic_classes, case, lab, 'variance_production_ratio')
            x = i + 0.09 * (j - 4.0)
            name, col, mk = style(lab)
            axd.errorbar([x], [s['median']], yerr=[[s['median'] - s['min']], [s['max'] - s['median']]], fmt='none', ecolor=col, elinewidth=0.7)
            scatter(axd, [x], [s['median']], lab, True, size=3.0)
    axd.axhline(1.0, color=S.MUTED, lw=0.7, zorder=0)
    axd.set_yscale('log'); axd.set_ylim(0.3, 25); axd.set_yticks([0.5, 1, 2, 5, 10, 20]); axd.set_yticklabels(['0.5', '1', '2', '5', '10', '20'])
    axd.set_xticks(range(9)); axd.set_xticklabels(labels); axd.set_xlim(-0.6, 8.6)
    axd.set_xlabel(r'prescribed profile $m$, or heated wall ($kh=2$, $Re_\tau=180$)')
    axd.set_ylabel('variance production,\nclosure over DNS')
    S.panel_label(axd, 'd')
    # ---- legend: closures, and what filled and open mean
    shown = ('QUAD', 'ALG', 'GGDH', 'GGDH-PUB', 'EDD', 'EDD-PRT', 'REL-CONV', 'REL', 'REL-LAW', 'REL-CONST')
    handles = [Line2D([], [], ls='none', marker=style(l)[2], mec=style(l)[1], mfc=style(l)[1], ms=4, mew=0.8, label=style(l)[0]) for l in shown]
    handles += [Line2D([], [], ls='none', marker='o', mec=S.INK2, mfc=S.INK2, ms=4, label=r'filled: $Re_\tau=180$; at $kh=2$, the profiles'),
                Line2D([], [], ls='none', marker='o', mec=S.INK2, mfc='white', ms=4, label=r'open: $Re_\tau=395$; at $kh=2$, the heated wall')]
    fig.legend(handles=handles, loc='outside upper center', ncol=3, handletextpad=0.3, columnspacing=1.2)
    statement = ('On one metric, the band amplitude of the streamwise flux, the algebraic forms miss the amplitude at short waves '
                 'several-fold while the transported relaxation closure does not.')
    S.save(fig, 'fig07_closures', S.PAGE, sources=['quadratic_form.json', 'quadratic_form_closure_classes.json', 'prediction_scores_long_waves.json',
                                                   'prediction_scores_re_tau_395.json', 'closure_classes.json'], statement=statement)


if __name__ == '__main__':
    main()
