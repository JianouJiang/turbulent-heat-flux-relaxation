#!/usr/bin/env python3
"""Five-minute example: predict the heat transfer of a channel flow at Re_tau = 1000 from its velocity statistics.

    python3 examples/quickstart.py

Downloads, with checksum verification, the thermal channel DNS of the Hoyas group (Re_tau = 1000, Pr = 0.71,
uniform wall heat flux) and the Lee & Moser channel statistics at Re_tau = 1000, about 2.6 MB in all. The closure
of closure/heat_flux_closure.py is then given the velocity statistics of the case only: its mean velocity and
Reynolds stresses, and the dissipation rate, which that database does not hold and which is taken from Lee &
Moser. The predicted Nusselt number, temperature and heat fluxes are compared with the DNS, beside a
gradient-diffusion baseline with a constant turbulent Prandtl number. The closure constants come from a DNS at
Re_tau = 180; nothing is fitted here.

This is the case 'H1000' of results/rate_laws_and_prediction.md (form CONST).
"""
import argparse
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for folder in ('data', 'src', 'closure'):
    sys.path.insert(0, str(ROOT / folder))

import numpy as np  # noqa: E402

import fetch_public_data  # noqa: E402
import heat_flux_closure as closure  # noqa: E402

INK, SECONDARY, GRID, AXIS, SURFACE = '#0b0b0b', '#52514e', '#e1e0d9', '#c3c2b7', '#fcfcfb'
BLUE, ORANGE = '#2a78d6', '#eb6834'


def load_case(directory=None):
    """Download what is missing, verify it, and read the case in wall units."""
    if directory is not None:
        os.environ['HEATFLUX_REFERENCE_DATA'] = str(directory)       # read by the two modules used below
    fetch_public_data.fetch('hoyas')
    fetch_public_data.fetch('lee_moser', files=[f'LM_Channel_1000_RSTE_{name}_prof.dat' for name in ('k', 'uu', 'uv')])
    import public_databases                      # reads the location of the data when it is imported
    return public_databases.hoyas(1000)


def evaluate(d):
    model = closure.predict(d['y'], d['U'], d['uu'], d['vv'], d['uv'], d['eps'], re_tau=d['re'], heating='flux')
    base = closure.gradient_diffusion_baseline(d['y'], d['U'], d['uv'], d['k'], d['eps'], re_tau=d['re'], heating='flux')
    dns = dict(nusselt=float(closure.nusselt(d['y'], d['U'], d['T'], d['re'])), T=d['T'], flux_x=d['qx'], flux_y=d['qy'])
    return dns, model, base


def report(d, dns, model, base):
    pct = lambda a, b: f'{100 * (a / b - 1):+.1f}%'
    rows = (('Nusselt number', dns['nusselt'], model['nusselt'], base['nusselt']),
            ('peak streamwise heat flux <u theta>+', dns['flux_x'].max(), model['flux_x'].max(), base['flux_x'].max()),
            ('centreline temperature T+', dns['T'][-1], model['T'][-1], base['T'][-1]))
    print(f"\nTurbulent channel flow, Re_tau = {d['re']:.0f}, Pr = 0.71, uniform wall heat flux")
    print(f"closure constants: c_x = {closure.C_X}, c_y = {closure.C_Y}, sigma = {closure.SIGMA} (from a DNS at Re_tau = 180)\n")
    print(f"{'':38s}{'DNS':>9s}{'closure':>18s}{'baseline':>18s}")
    for name, a, b, c in rows:
        print(f'{name:38s}{a:9.3f}{b:10.3f} ({pct(b, a):>6s}){c:10.3f} ({pct(c, a):>6s})')
    print('\nbaseline: turbulent Prandtl number 0.85, and <u theta> = -0.3 (k/eps) <uv> dT/dy')
    print('velocity statistics: mean velocity and Reynolds stresses of the same DNS; dissipation rate from Lee & Moser (2015)')


def figure(d, dns, model, base, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 11.5, 'axes.edgecolor': AXIS, 'axes.linewidth': 0.8, 'xtick.color': AXIS,
                         'ytick.color': AXIS, 'xtick.labelcolor': SECONDARY, 'ytick.labelcolor': SECONDARY,
                         'axes.labelcolor': INK, 'text.color': INK, 'mathtext.fontset': 'dejavusans'})
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.6), facecolor=SURFACE)
    fig.subplots_adjust(left=0.075, right=0.98, top=0.9, bottom=0.26, wspace=0.2)
    y = d['y']
    panels = (('T', r'mean temperature $T^+$', 'Mean temperature'),
              ('flux_x', r'streamwise heat flux $\langle u\theta\rangle^+$', 'Streamwise turbulent heat flux'))
    for ax, (key, label, title) in zip(axes, panels):
        ax.set_facecolor(SURFACE)
        sparse = np.unique(np.searchsorted(y, np.geomspace(max(y[0], 1.0), y[-1], 34)).clip(0, len(y) - 1))
        ax.plot(y, base[key], color=ORANGE, lw=1.9, solid_capstyle='round', zorder=2)
        ax.plot(y, model[key], color=BLUE, lw=1.9, solid_capstyle='round', zorder=3)
        ax.plot(y[sparse], dns[key][sparse], ls='none', marker='o', ms=5.2, mfc=INK, mec=SURFACE, mew=1.0, zorder=4)
        ax.set_xscale('log'); ax.set_xlim(1.0, 1100.0)
        ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(['1', '10', '100', '1000']); ax.minorticks_off()
        ax.grid(True, color=GRID, lw=0.8, zorder=1); ax.set_axisbelow(True)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=3, width=0.8)
        ax.set_xlabel(r'distance from the wall, $y^+$'); ax.set_ylabel(label)
        ax.set_title(title, fontsize=11.5, loc='left', pad=8)
        ax.set_ylim(bottom=0.0)
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], ls='none', marker='o', ms=5.2, mfc=INK, mec=SURFACE, mew=1.0),
               Line2D([0], [0], color=BLUE, lw=2.4), Line2D([0], [0], color=ORANGE, lw=2.4)]
    labels = [rf"DNS, $Re_\tau$ = {d['re']:.0f}", 'relaxation closure', r'baseline ($Pr_t$ = 0.85, gradient diffusion)']
    legend = fig.legend(handles, labels, loc='lower left', bbox_to_anchor=(0.075, 0.02), ncol=3, frameon=False, fontsize=11.5,
                        handlelength=1.6, columnspacing=1.8, handletextpad=0.6, borderaxespad=0.0)
    for text in legend.get_texts():
        text.set_color(SECONDARY)
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, facecolor=SURFACE)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--figure', default=str(ROOT / 'examples' / 'output' / 'quickstart.png'), help='where to save the figure')
    parser.add_argument('--directory', default=None, help='where the public data are kept (default: reference_data in the '
                                                          'repository, or $HEATFLUX_REFERENCE_DATA)')
    args = parser.parse_args()
    try:
        d = load_case(args.directory)
    except fetch_public_data.FetchError as error:
        sys.exit(f'\nThe example needs two public data sets and could not obtain one of them.\n{error}')
    dns, model, base = evaluate(d)
    report(d, dns, model, base)
    path = figure(d, dns, model, base, args.figure)
    try:
        shown = path.resolve().relative_to(ROOT)
    except ValueError:
        shown = path
    print(f'\nfigure: {shown}')
    for name in ('hoyas', 'lee_moser'):
        print(f'\nPlease cite the data. {fetch_public_data.describe(name)}')


if __name__ == '__main__':
    main()
