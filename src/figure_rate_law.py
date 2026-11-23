"""Figure for the README: the streamwise removal rate in units of eps/<uu> in eight DNS, and the same rate
estimated from the budget of <uu> alone.

Reads results/stress_budget_similarity.npz and .json (written by stress_budget_similarity.py) and writes
figures/rate_law.png. Left: the measured rate at which pressure and dissipation remove <u theta>, times <uu>/eps.
Right: the expression [(1 + 1/Pr)/2 eps_11 - phi_11]/eps, formed from the budget of <uu> with no adjustable
coefficient. Each case is drawn up to half its channel. The two ranges written in the panels are computed here from
the tabulated heights y+ = 5, 10, 15, 20, 30 of the record.
"""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'results'
OUT = ROOT / 'figures' / 'rate_law.png'

# one hue per source, light to dark with the Reynolds number; the present DNS in ink
INK, SECONDARY, MUTED, GRID, AXIS, SURFACE = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7', '#fcfcfb'
CASES = (('present', 180, INK), ('K180', 180, '#86b6ef'), ('K395', 395, '#2a78d6'), ('K640', 640, '#104281'),
         ('H500', 500, '#fe946d'), ('H1000', 1000, '#eb6834'), ('H2000', 2000, '#c84704'), ('H5000', 5000, '#993604'))
GROUPS = (('This study', ('present',)), ('Kawamura laboratory', ('K180', 'K395', 'K640')),
          ('Hoyas group', ('H500', 'H1000', 'H2000', 'H5000')))
BAND = (5.0, 30.0)
FONT = 11.5


def main():
    z = np.load(RESULTS / 'stress_budget_similarity.npz')
    record = json.loads((RESULTS / 'stress_budget_similarity.json').read_text())
    near = [record['points'].index(p) for p in record['near']]
    rate = [record['tables']['c_x'][name][j] for name, _, _ in CASES for j in near]
    ratio = [record['tables']['c_x'][name][j] / record['tables']['s_x2'][name][j] for name, _, _ in CASES for j in near]
    print(f'measured rate times <uu>/eps, {BAND[0]:.0f} <= y+ <= {BAND[1]:.0f}, eight DNS: {min(rate):.2f} to {max(rate):.2f}')
    print(f'measured rate over the expression from the <uu> budget: {min(ratio):.2f} to {max(ratio):.2f}')

    plt.rcParams.update({'font.size': FONT, 'font.family': 'sans-serif', 'axes.edgecolor': AXIS, 'axes.linewidth': 0.8,
                         'xtick.color': AXIS, 'ytick.color': AXIS, 'xtick.labelcolor': SECONDARY,
                         'ytick.labelcolor': SECONDARY, 'axes.labelcolor': INK, 'text.color': INK,
                         'mathtext.fontset': 'dejavusans'})
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 5.0), sharey=True, facecolor=SURFACE)
    fig.subplots_adjust(left=0.085, right=0.975, top=0.9, bottom=0.31, wspace=0.11)
    titles = ('Measured in the heat-flux budget', r'From the budget of $\langle uu\rangle$, no adjustable coefficient')
    for ax, key, title in zip(axes, ('c_x', 's_x2'), titles):
        ax.set_facecolor(SURFACE)
        ax.axvspan(*BAND, color='#f0efec', lw=0, zorder=0)
        for name, re_tau, colour in CASES:
            y, v = z[f'{name}__y'], z[f'{name}__{key}']
            keep = (y >= 1.0) & (y <= 0.5 * re_tau)
            ax.plot(y[keep], v[keep], color=colour, lw=1.9, solid_capstyle='round', solid_joinstyle='round',
                    zorder=3 if name == 'present' else 2)
        ax.set_xscale('log'); ax.set_xlim(1.0, 300.0); ax.set_ylim(1.6, 3.6)
        ax.set_xticks([1, 3, 10, 30, 100, 300]); ax.set_xticklabels(['1', '3', '10', '30', '100', '300'])
        ax.minorticks_off()
        ax.grid(True, color=GRID, lw=0.8, zorder=1); ax.set_axisbelow(True)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=3, width=0.8)
        ax.set_xlabel(r'distance from the wall, $y^+$')
        ax.set_title(title, fontsize=FONT, loc='left', pad=8)
        ax.text(np.sqrt(BAND[0] * BAND[1]), 3.47, r'$5 \leq y^+ \leq 30$', ha='center', va='top', color=SECONDARY, fontsize=FONT)
    axes[0].set_ylabel(r'streamwise removal rate $\times\ \langle uu\rangle/\varepsilon$')
    axes[0].text(np.sqrt(BAND[0] * BAND[1]), 1.68, f'{min(rate):.2f} to {max(rate):.2f}\nin the eight DNS', ha='center', va='bottom',
                 fontsize=FONT, linespacing=1.25)
    axes[1].text(np.sqrt(BAND[0] * BAND[1]), 1.68, f'measured rate is {min(ratio):.2f} to\n{max(ratio):.2f} of this estimate', ha='center',
                 va='bottom', fontsize=FONT, linespacing=1.25)
    axes[1].text(0.985, 0.74, r'$\left[\frac{1}{2}\left(1+\frac{1}{Pr}\right)\varepsilon_{11}-\phi_{11}\right]/\varepsilon$',
                 transform=axes[1].transAxes, ha='right', va='top', fontsize=FONT + 2.5)

    colour_of = {name: colour for name, _, colour in CASES}
    re_of = {name: re_tau for name, re_tau, _ in CASES}
    x = 0.085
    for title, names in GROUPS:
        handles = [Line2D([0], [0], color=colour_of[n], lw=2.4, solid_capstyle='round') for n in names]
        labels = [rf'$Re_\tau$ = {re_of[n]}' for n in names]
        options = dict(title=title, loc='upper left', bbox_to_anchor=(x, 0.205), ncol=min(len(names), 2), frameon=False,
                       fontsize=FONT, title_fontsize=FONT, handlelength=1.6, columnspacing=1.4, handletextpad=0.6,
                       borderaxespad=0.0)
        if _has_alignment():
            options['alignment'] = 'left'
        legend = fig.legend(handles, labels, **options)
        legend.get_title().set_color(INK)
        for text in legend.get_texts():
            text.set_color(SECONDARY)
        x += {1: 0.2, 3: 0.36, 4: 0.36}[len(names)]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=200, facecolor=SURFACE)
    print(f'wrote {OUT.relative_to(ROOT)}')


def _has_alignment():
    """Legend(alignment=...) exists from Matplotlib 3.6."""
    return tuple(int(p) for p in matplotlib.__version__.split('.')[:2]) >= (3, 6)


if __name__ == '__main__':
    main()
