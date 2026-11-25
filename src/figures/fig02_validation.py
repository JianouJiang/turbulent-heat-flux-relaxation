"""Figure 2: validation of the simulations against independent DNS.

(a) mean velocity; (b, c) Reynolds stresses at Re_tau = 180 (six-realization mean on the production grid, fine grid)
and 395 against Lee & Moser (2015), Moser, Kim & Mansour (1999) and Kawamura, with a band of 3% of the reference peak
(the tolerance of the validation metric, the largest profile difference over the reference peak); (d, e) the
uniform-heat-flux scalar against Kawamura at both Reynolds numbers, at 395 the run mean of the full 72 h/u_tau
(blocks 1-32), its last block and its extrapolation to the stationary state with one decay time; (f) the <u theta>
budget of the present DNS at Re_tau = 180 against Kawamura, with its residual; (g) the late profiles at 395, blocks
17-32 and 25-32 (re_tau_395_blocks_17_32 and re_tau_395_blocks_25_32), both still drifting by the stationarity test
of the late blocks (late_stationarity.py).

Reads results/fig02_validation_profiles.npz (src/figures/fig02_data.py) and the reference profiles from the public
databases (fig02_data.reference_profiles). Writes output/figures/fig02_validation.pdf.
"""
from pathlib import Path
import sys

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
from fig02_data import reference_profiles  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

Z = {**S.load_npz('fig02_validation_profiles.npz'), **reference_profiles()}   # present DNS, then the references
REF = S.MUTED


def g(tag, key):
    return Z[f'{tag}__{key}']


def thin(y, *a, n=14, lo=0.5, hi=None):
    """Reference points spaced evenly in log y+ (markers only)."""
    hi = hi or y.max()
    t = np.geomspace(max(lo, y[y > 0].min()), hi, n)
    return [t] + [np.interp(t, y, v) for v in a]


def band(ax, y, ref, peak, **kw):
    return S.background(ax.fill_between(y, ref - 0.03 * peak, ref + 0.03 * peak, color=S.BAND, lw=0, zorder=0, **kw))


QCOL = dict(uu=S.SERIES[0], ww=S.SERIES[1], vv=S.SERIES[2], uv=S.SERIES[7])
QLAB = dict(uu=r'$\langle uu\rangle^+$', ww=r'$\langle ww\rangle^+$', vv=r'$\langle vv\rangle^+$', uv=r'$-\langle uv\rangle^+$')
TCOL = dict(T=S.SERIES[6], qx=S.SERIES[0], qy=S.SERIES[7])
TLAB = dict(T=r'$T^+$', qx=r'$\langle u\theta\rangle^+$', qy=r'$-10\langle v\theta\rangle^+$')
TSC = dict(T=1.0, qx=1.0, qy=-10.0)


def stresses(ax, tag, refs, hi, extra=None):
    ys = g(tag, 'y')
    for key in ('uu', 'ww', 'vv', 'uv'):
        sign = -1 if key == 'uv' else 1
        r0 = refs[0][0]
        yr, vr = g(r0, 'y'), sign * g(r0, key)
        sel = (yr > 0) & (yr <= hi)
        band(ax, yr[sel], vr[sel], np.max(np.abs(vr[sel])))
        ax.plot(ys, sign * g(tag, key), color=QCOL[key], lw=1.0)
        if extra is not None:
            ax.plot(g(extra, 'y'), sign * g(extra, key), color=QCOL[key], lw=1.0, ls='--')
        for r, mk in refs:
            t = thin(g(r, 'y'), sign * g(r, key), lo=1.0, hi=hi)
            ax.plot(t[0], t[1], ls='none', marker=mk, mfc='white', mec=QCOL[key], ms=3.0, mew=0.6)
    ax.set_xscale('log'); ax.set_xlim(1, hi)
    ax.set_xlabel(r'$y^+$')


def scalar(axx, refname, hi, styles):
    for key in ('T', 'qx', 'qy'):
        for t2, ls in styles:
            axx.plot(g(t2, 'y'), TSC[key] * g(t2, key), color=TCOL[key], lw=1.0, ls=ls)
        t = thin(g(refname, 'y'), TSC[key] * g(refname, key), lo=0.7, hi=hi)
        axx.plot(t[0], t[1], ls='none', marker='o', mfc='white', mec=TCOL[key], ms=3.0, mew=0.6)
    axx.set_xscale('log'); axx.set_xlim(0.7, hi); axx.set_xlabel(r'$y^+$'); axx.set_ylim(0, 27.5)


def main():
    fig = plt.figure(figsize=(S.PAGE, 4.9), layout='constrained')
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 0.62])
    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2:]),
          fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[1, 2]), fig.add_subplot(gs[1, 3])]
    ref = lambda mk, lab: Line2D([], [], ls='none', marker=mk, mfc='white', mec=REF, ms=3.0, mew=0.6, label=lab)
    # (a) mean velocity
    a = ax[0]
    a.plot(g('p180', 'y'), g('p180', 'U'), color=S.INK, lw=1.0)
    a.plot(g('fine180', 'y'), g('fine180', 'U'), color=S.INK, lw=1.0, ls='--')
    a.plot(g('p395', 'y'), g('p395', 'U'), color=S.SERIES[1], lw=1.0)
    for r, mk, hi in (('LM180', 'o', 180), ('MKM395', 's', 392)):
        t = thin(g(r, 'y'), g(r, 'U'), lo=0.7, hi=hi)
        a.plot(t[0], t[1], ls='none', marker=mk, mfc='white', mec=REF, ms=3.0, mew=0.6)
    a.set_xscale('log'); a.set_xlim(0.7, 400); a.set_ylim(0, 40); a.set_yticks([0, 10, 20, 30, 40])
    a.set_xlabel(r'$y^+$'); a.set_ylabel(r'$U^+$')
    a.legend(handles=[Line2D([], [], color=S.INK, lw=1.0, label=r'$Re_\tau=180$'),
                      Line2D([], [], color=S.INK, lw=1.0, ls='--', label='180, refined'),
                      Line2D([], [], color=S.SERIES[1], lw=1.0, label=r'$Re_\tau=395$'),
                      ref('o', 'Lee & Moser'), ref('s', 'Moser et al.')], loc='upper left', handlelength=1.2)
    # (b, c) stresses
    stresses(ax[1], 'p180', (('LM180', 'o'),), 180, extra='fine180')
    ax[1].set_ylabel(r'Reynolds stresses, $Re_\tau=180$'); ax[1].set_ylim(-0.2, 10.6)
    ax[1].legend(handles=[Line2D([], [], color=QCOL[k], lw=1.0, label=QLAB[k]) for k in ('uu', 'ww', 'vv', 'uv')],
                 loc='upper right', ncol=2, handlelength=0.8, handletextpad=0.3, columnspacing=0.6, borderpad=0.2)
    stresses(ax[2], 'p395', (('MKM395', 'o'), ('K395', '^')), 395)
    ax[2].set_ylabel(r'Reynolds stresses, $Re_\tau=395$'); ax[2].set_ylim(-0.2, 15.2); ax[2].set_yticks([0, 2.5, 5.0, 7.5, 10.0, 12.5])   # room for the key above the peak
    ax[2].legend(handles=[Line2D([], [], color=S.INK2, lw=1.0, label='present'),
                          Line2D([], [], color=S.INK2, lw=1.0, ls='--', label='refined grid'),
                          ref('o', 'Lee & Moser; Moser et al.'), ref('^', 'Kawamura'),
                          Line2D([], [], color=S.BAND, lw=5, label='tolerance, 3% of peak')],
                 loc='upper right', ncol=1, handlelength=1.6)
    # (d, e) uniform-heat-flux scalar
    scalar(ax[3], 'K180', 180, (('p180', '-'),))
    ax[3].set_ylabel(r'scalar, $Re_\tau=180$')
    ax[3].legend(handles=[Line2D([], [], color=TCOL[k], lw=1.0, label=TLAB[k]) for k in ('T', 'qx', 'qy')] + [ref('o', 'Kawamura')],
                 loc='upper left', handlelength=1.4)
    scalar(ax[4], 'K395', 395, (('p395', ':'), ('last395', '--'), ('fit395', '-')))
    ax[4].set_ylabel(r'scalar, $Re_\tau=395$')
    ax[4].legend(handles=[Line2D([], [], color=S.INK2, lw=1.0, label='extrapolated,\none decay time'),
                          Line2D([], [], color=S.INK2, lw=1.0, ls='--', label='last of 32 blocks'),
                          Line2D([], [], color=S.INK2, lw=1.0, ls=':', label='mean of 32 blocks')],
                 loc='upper left', handlelength=1.4)
    # (f) <u theta> budget at 180
    b = ax[5]
    yb = g('budget180', 'y'); sel = yb <= 60
    terms = (('production', 'production', 'Px', S.SERIES[0]), ('pressure', 'pressure term', 'Dxp', S.SERIES[1]),
             ('dissipation', 'dissipation', 'Dxd', S.SERIES[7]), ('turbulent_transport', 'turbulent transport', 'Tx', S.SERIES[2]),
             ('molecular_transport', 'molecular transport', None, S.SERIES[6]), ('residual', 'residual', None, S.INK))
    yk = g('K180', 'y'); kk = (yk >= 0.5) & (yk <= 60)
    handles = []
    for key, label, kname, col in terms:
        b.plot(yb[sel], g('budget180', key)[sel], color=col, lw=1.0, ls='-' if key != 'residual' else ':')
        if kname is not None:
            idx = np.where(kk)[0][::3]
            b.plot(yk[idx], g('K180', kname)[idx], ls='none', marker='o', mfc='white', mec=col, ms=2.6, mew=0.6)
        handles.append(Line2D([], [], color=col, lw=1.0, ls='-' if key != 'residual' else ':', label=label))
    handles.append(ref('o', 'Kawamura'))
    S.background(b.axhline(0, color=S.GRID, lw=0.6, zorder=0))
    b.set_xlim(0, 60); b.set_ylim(-0.3, 1.75); b.set_yticks([0.0, 0.5, 1.0, 1.5]); b.set_xlabel(r'$y^+$')
    b.set_ylabel(r'$\langle u\theta\rangle$ budget, $Re_\tau=180$')
    b.legend(handles=handles, loc='upper right', ncol=1, handlelength=1.4)
    # (g) late profiles of the uniform-heat-flux scalar at 395, still drifting (stationarity test of the late blocks)
    scalar(ax[6], 'K395', 395, (('late395', '-'), ('late2395', '--')))
    ax[6].set_ylabel(r'scalar, $Re_\tau=395$, late blocks')
    ax[6].legend(handles=[Line2D([], [], color=S.INK2, lw=1.0, label='17–32'),
                          Line2D([], [], color=S.INK2, lw=1.0, ls='--', label='25–32')],
                 loc='upper left', handlelength=1.4, title='drifting blocks', title_fontsize=S.FONT, alignment='left',
                 borderaxespad=0.1)
    for axx, letter in zip(ax, 'abcdefg'):
        S.panel_label(axx, letter)
    S.save(fig, 'fig02_validation', S.PAGE, sources=['fig02_validation_profiles.npz', 'fig02_validation_profiles.json'],
           statement='The simulations reproduce independent DNS of the velocity and of the uniform-heat-flux scalar, with the '
                     'missed tolerances shown (metric: largest profile difference over the reference peak, tolerance 3%): <uu> '
                     'and <ww> on the production grid at Re_tau = 180 (mean of six realizations) and at 395, <u theta> '
                     'at 180, and the scalar of the second run before it reached its stationary state; its late blocks still drift.',
           pending=[])


if __name__ == '__main__':
    main()
