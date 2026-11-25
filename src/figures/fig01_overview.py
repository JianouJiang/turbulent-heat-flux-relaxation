"""Figure 1: one velocity field carrying paired scalars, and the three quantities read from the streamwise waveforms
of the heat-flux budget (rate, gain, lag).

(a) Instantaneous streamwise velocity fluctuation in an x-y plane of realization R1 (results/fig01_slice.npz, a
    plane extracted from the final flow state of realization_1, results/fig01_slice.json), with the heating of the
    paired scalars drawn from their definitions: the wall temperature of the uniformly and of the periodically heated
    wall (kh = 2) along the lower wall, and across the channel the shape of the prescribed mean temperature (m = 1, a
    control device) and of the volumetric source (uniform in y, modulated along x, mean temperature free).
(b) Streamwise waveforms over one wavelength at y+ = 15, prescribed profile m = 1, kh = 2, from the mean of the six
    realizations (results/fig01_waveforms.npz, src/figures/fig01_data.py): the drive, the total production, the flux
    and the removal, the source terms divided by the conventional rate r0 so that all are fluxes.
(c) The three quantities read from (b): the removal over the flux (rate), the flux over the flux in equilibrium with
    the same drive (gain), and the streamwise shift of the flux behind its drive (lag).
Output: output/figures/fig01_overview.pdf.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch  # noqa: E402



def wave(a, x):
    return np.real(a * np.exp(2j * np.pi * x))


def main():
    sl = S.load_npz('fig01_slice.npz')
    wf = S.load_npz('fig01_waveforms.npz'); js = S.load_json('fig01_waveforms.json')
    kh = float(wf['kh']); r0 = float(np.real(wf['r0_mean']))
    q, D, drv, P = (complex(wf[f'{k}_mean']) for k in ('q', 'D', 'drive', 'P'))
    scale = abs(drv / r0)
    fig = plt.figure(figsize=(S.PAGE, 4.15), layout='constrained')
    top, bottom = fig.subfigures(2, 1, height_ratios=[1.0, 1.0], frameon=False)   # no background patches: the figure's own
    # background is white, and a patch at the lower edge was written at y = 0 or -0 from run to run
    # ---------------- (a) -------------------------------------------------------------------------------------------
    gs = top.add_gridspec(2, 3, width_ratios=[4.6, 0.12, 1.05], height_ratios=[1.0, 0.50], wspace=0.04, hspace=0.04)
    ax = top.add_subplot(gs[0, 0]); cax = top.add_subplot(gs[0, 1]); axp = top.add_subplot(gs[0, 2], sharey=ax)
    axw = top.add_subplot(gs[1, 0], sharex=ax)
    x, y, u = sl['x'], sl['y'], sl['u_prime']
    lim = 5.0
    im = ax.pcolormesh(x, y, u.T, cmap='RdBu_r', vmin=-lim, vmax=lim, shading='auto', rasterized=False, linewidth=0)
    ax.set_ylim(-1, 1); ax.set_xlim(x[0], x[-1]); ax.set_ylabel('$y/h$')
    ax.tick_params(labelbottom=False)
    cb = top.colorbar(im, cax=cax); cb.set_label(r"$u'^{+}$", labelpad=1); cb.set_ticks([-5, 0, 5])
    cb.solids.set_rasterized(False)                       # keep the colour scale vector as well
    S.panel_label(ax, 'a')
    xx = np.linspace(x[0], x[-1], 800)
    axw.plot(xx, np.cos(kh * xx), color=S.FAMILIES['wall'][1], lw=1.0, label=f'periodically heated, $kh={kh:g}$')
    axw.plot(xx, np.ones_like(xx), color=S.INK2, lw=1.0, ls='--', label='uniformly heated')
    axw.set_ylim(-1.3, 1.3); axw.set_yticks([-1, 0, 1]); axw.set_ylabel(r'$T_w$')
    axw.set_xlabel('$x/h$')
    axl = top.add_subplot(gs[1, 1:]); axl.axis('off')
    axl.legend(*axw.get_legend_handles_labels(), loc='center left', bbox_to_anchor=(0.0, 0.5), handlelength=1.6, borderaxespad=0.0,
               title='lower wall', alignment='left')
    yy = np.linspace(-1, 1, 201)
    axp.plot(np.sin(np.pi * (yy + 1) / 2), yy, color=S.FAMILIES['m1'][1], lw=1.0, label='prescribed mean\ntemperature, $m=1$')
    axp.plot(np.full_like(yy, 0.5), yy, color=S.FAMILIES['source'][1], lw=1.0, ls='-.', label='volumetric\nsource')
    axp.set_xlim(0, 1.05); axp.set_xticks([0, 1]); axp.set_xlabel('shape across $y$')
    axp.tick_params(labelleft=False)
    axp.legend(loc='upper left', bbox_to_anchor=(1.0, 1.02), borderaxespad=0.2, handlelength=1.4)
    # ---------------- (b) and (c) ---------------------------------------------------------------------------------
    bx, cx = bottom.subplots(1, 2, width_ratios=[1.35, 1.0])
    xl = np.linspace(0, 1, 400)
    series = ((drv / r0, 'drive$/r_0$', S.SERIES[0], '-'), (P / r0, 'total production$/r_0$', S.SERIES[3], ':'),
              (q, r"flux $\langle u\theta\rangle$", S.INK, '-'), (-D / r0, '$-$removal$/r_0$', S.SERIES[1], '--'))
    for a, lab, col, ls in series:
        bx.plot(xl, wave(a, xl) / scale, color=col, ls=ls, lw=1.1, label=lab)
    bx.axhline(0, color=S.GRID, lw=0.6, zorder=0)
    bx.set_xlim(0, 1); bx.set_ylim(-1.15, 2.45); bx.set_xlabel(r'$x/\lambda$'); bx.set_ylabel(r'flux / $|$drive$/r_0|$')
    bx.legend(loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.0), borderaxespad=0.15)
    S.panel_label(bx, 'b')
    # (c): the readings, drawn on the drive and the flux
    for a, lab, col, ls in (series[0], series[2], series[3]):
        cx.plot(xl, wave(a, xl) / scale, color=col, ls=ls, lw=1.1)
    xd = (-np.angle(drv / r0) / (2 * np.pi)) % 1.0; xq = (-np.angle(q) / (2 * np.pi)) % 1.0
    aq = abs(q) / scale
    cx.annotate('', xy=(xq, 1.22), xytext=(xd, 1.22), arrowprops=dict(arrowstyle='->', color=S.INK, lw=0.8, shrinkA=0, shrinkB=0))
    cx.text(0.5 * (xd + xq), 1.40, 'lag', ha='center', va='bottom')
    for xv in (xd, xq):
        cx.plot([xv, xv], [0, 1.15], color=S.MUTED, lw=0.5, ls=':')
    cx.annotate('', xy=(xd, 1.0), xytext=(xd, 0.0), arrowprops=dict(arrowstyle='<->', color=S.SERIES[0], lw=0.8, shrinkA=0, shrinkB=0))
    cx.annotate('', xy=(xq, aq), xytext=(xq, 0.0), arrowprops=dict(arrowstyle='<->', color=S.INK, lw=0.8, shrinkA=0, shrinkB=0))
    cx.text(0.47, 0.78, 'gain: flux amplitude\nover drive$/r_0$ amplitude', ha='left', va='center')
    cx.text(0.47, 1.92, r'rate: $-$removal (dashed)' + '\nover flux (solid black)', ha='left', va='center')
    cx.axhline(0, color=S.GRID, lw=0.6, zorder=0)
    cx.set_xlim(0, 1); cx.set_ylim(-1.15, 2.45); cx.set_xlabel(r'$x/\lambda$'); cx.tick_params(labelleft=False)
    S.panel_label(cx, 'c')
    statement = ('One velocity field carries paired scalars that differ only in their heating; at one height the flux follows its drive with a '
                 'gain below one and a streamwise lag, while the removal stays close to the flux times the conventional rate.')
    S.save(fig, 'fig01_overview', S.PAGE, sources=['fig01_slice.npz', 'fig01_slice.json', 'fig01_waveforms.npz', 'fig01_waveforms.json'], statement=statement)


if __name__ == '__main__':
    main()
