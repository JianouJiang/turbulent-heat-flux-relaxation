"""Figure 1. Paired scalars in a channel, the DNS velocity slice, and the streamwise drive, flux and removal waveforms at y+ = 15."""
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


# Small see-through sketch of the channel: the two walls, x streamwise (the flow direction),
# y wall-normal, z spanwise (right-handed: towards the viewer), the periodic box with the proportions of realization
# R1 (data/dns_moments/realization_1/result.json, grid lx and lz; the box is 2h high) and the periodic heating of the lower
# wall (kh of panel (b), uniform in z). Oblique (cabinet) projection, depth drawn up and to the right:
# (x, y, z) -> (x + D (lz - z) cos A, y + D (lz - z) sin A). No lag arrow or angle.
SKETCH_RUN = 'data/dns_moments/realization_1/result.json'
D_OBLIQUE, A_OBLIQUE = 0.9, np.deg2rad(35.0)


def sketch(ax, lx, lz, kh):
    from matplotlib.patches import Polygon
    wall_col = S.FAMILIES['wall'][1]

    def P(x, y, z):
        return x + D_OBLIQUE * (lz - z) * np.cos(A_OBLIQUE), y + D_OBLIQUE * (lz - z) * np.sin(A_OBLIQUE)

    def quad(pts, **kw):
        ax.add_patch(Polygon([P(*q) for q in pts], closed=True, **kw))

    def seg(a, b, **kw):
        (x0, y0), (x1, y1) = P(*a), P(*b)
        ax.plot([x0, x1], [y0, y1], **kw)
    edge = dict(color=S.INK2, lw=0.6, solid_capstyle='butt')
    hidden = dict(color=S.INK2, lw=0.5, ls=(0, (2.0, 1.5)))
    # lower wall: the heated half-wavelengths, cos(kh x) > 0, uniform in z
    n = int(np.ceil(lx * kh / (2 * np.pi))) + 1
    for j in range(-1, n + 1):
        a, b = max(0.0, (2 * np.pi * j - np.pi / 2) / kh), min(lx, (2 * np.pi * j + np.pi / 2) / kh)
        if b > a:
            quad([(a, -1, 0), (b, -1, 0), (b, -1, lz), (a, -1, lz)], facecolor=wall_col, alpha=0.35, edgecolor='none', zorder=1)
    # upper wall, see-through
    quad([(0, 1, 0), (lx, 1, 0), (lx, 1, lz), (0, 1, lz)], facecolor=S.BAND, alpha=0.6, edgecolor='none', zorder=1)
    # edges of the periodic box: those of the far side (z = 0) and the far lower edge dashed
    for yw in (-1, 1):
        seg((0, yw, lz), (lx, yw, lz), **edge); seg((lx, yw, lz), (lx, yw, 0), **edge)
        seg((0, yw, 0), (lx, yw, 0), **(edge if yw == 1 else hidden)); seg((0, yw, lz), (0, yw, 0), **(edge if yw == 1 else hidden))
    seg((0, -1, lz), (0, 1, lz), **edge); seg((lx, -1, lz), (lx, 1, lz), **edge)
    seg((lx, -1, 0), (lx, 1, 0), **hidden); seg((0, -1, 0), (0, 1, 0), **hidden)
    # directions x, y, z from the near lower corner, outside the box
    arrow = dict(arrowstyle='-|>,head_length=0.6,head_width=0.25', mutation_scale=6, color=S.INK, lw=0.7, shrinkA=0, shrinkB=0)
    o = P(0, -1, lz)
    zt = lz + 2.4 / D_OBLIQUE
    for tip, lab, off, ha, va in (((lx + 2.2, -1, lz), '$x$, flow', (0.0, -0.6), 'right', 'top'),
                                  ((0, 2.4, lz), '$y$', (-0.8, 0.0), 'right', 'center'),
                                  ((0, -1, zt), '$z$', (-0.6, 0.0), 'right', 'center')):
        t = P(*tip)
        ax.annotate('', xy=t, xytext=o, arrowprops=arrow, zorder=3)
        ax.text(t[0] + off[0], t[1] + off[1], lab, ha=ha, va=va)
    ax.set_aspect('equal'); ax.axis('off')
    ax.update_datalim([P(0, -1, zt), P(lx + 2.2, -1, lz), P(0, 2.4, lz), P(lx, 1, 0)])
    ax.autoscale_view()


def channel3d(ax, x, y, u, lx, lz, kh, lim):
    """The periodic box of R1 in its proportions (oblique projection), the u' field of (a) as the x-y section at
    mid-depth, and the periodically heated lower wall (cos kx > 0, kh of (b))."""
    from matplotlib.patches import Polygon
    D, A = 0.36, np.deg2rad(35.0)
    def P(x_, y_, z_):
        return x_ + D * (lz - z_) * np.cos(A), y_ + D * (lz - z_) * np.sin(A)
    def quad(pts, **kw):
        ax.add_patch(Polygon([P(*q) for q in pts], closed=True, **kw))
    def seg(p, q, **kw):
        (x0, y0), (x1, y1) = P(*p), P(*q)
        ax.plot([x0, x1], [y0, y1], **kw)
    edge = dict(color=S.INK2, lw=0.6, solid_capstyle='butt', zorder=4)
    hidden = dict(color=S.INK2, lw=0.5, ls=(0, (2.0, 1.5)), zorder=0.8)
    wall_col = S.FAMILIES['wall'][1]
    n = int(np.ceil(lx * kh / (2 * np.pi))) + 1
    for j in range(-1, n + 1):
        a, b = max(0.0, (2 * np.pi * j - np.pi / 2) / kh), min(lx, (2 * np.pi * j + np.pi / 2) / kh)
        if b > a:
            quad([(a, -1, 0), (b, -1, 0), (b, -1, lz), (a, -1, lz)], facecolor=wall_col, alpha=0.55, edgecolor='none', zorder=1)
    src_col, m1_col = S.FAMILIES['source'][1], S.FAMILIES['m1'][1]
    zm = 0.5 * lz
    def hull(points):
        pts = sorted(set(points))
        def half(seq):
            h = []
            for p in seq:
                while len(h) >= 2 and (h[-1][0] - h[-2][0]) * (p[1] - h[-2][1]) - (h[-1][1] - h[-2][1]) * (p[0] - h[-2][0]) <= 0:
                    h.pop()
                h.append(p)
            return h[:-1]
        return half(pts) + half(pts[::-1])
    halves = []
    for j in range(-1, n + 1):
        a, b = max(0.0, (2 * np.pi * j - np.pi / 2) / kh), min(lx, (2 * np.pi * j + np.pi / 2) / kh)
        if b > a:
            halves.append((a, b))
    def slab(a, b, z0, z1, alpha, zorder):
        corners = [P(x_, y_, z_) for x_ in (a, b) for y_ in (-1, 1) for z_ in (z0, z1)]
        ax.add_patch(Polygon(hull([(round(p[0], 9), round(p[1], 9)) for p in corners]), closed=True,
                             facecolor=src_col, alpha=alpha, edgecolor='none', zorder=zorder))
    for a, b in halves:          # volumetric source: the fluid heated where cos kx > 0; behind the section
        slab(a, b, 0.0, zm, 0.16, 1.2)
    # back edges (hidden behind the section where it covers them)
    seg((0, -1, 0), (lx, -1, 0), **hidden); seg((0, -1, 0), (0, 1, 0), **hidden); seg((0, -1, 0), (0, -1, lz), **hidden)
    # the section at mid-depth: in this projection an x-y plane keeps its shape and is only shifted
    dx, dy = P(0, 0, zm)
    im = ax.pcolormesh(x + dx, y + dy, u.T, cmap='RdBu_r', vmin=-lim, vmax=lim, shading='auto', rasterized=False, linewidth=0, zorder=2)
    seg((0, -1, zm), (lx, -1, zm), color=S.INK2, lw=0.4, zorder=2.5); seg((0, 1, zm), (lx, 1, zm), color=S.INK2, lw=0.4, zorder=2.5)
    for a, b in halves:          # the same slabs in front of the section, lighter so that the section stays readable
        slab(a, b, zm, lz, 0.07, 2.6)
    # prescribed mean temperature: a local patch of T_8(y) cos kx over one wavelength, in front of the section
    from matplotlib.colors import LinearSegmentedColormap
    pmap = LinearSegmentedColormap.from_list('profile3d', ['#9a9a9a', '#ffffff', m1_col])
    zp = 0.82 * lz; x0p = 0.5 * np.pi / kh + 0.05 + np.pi / kh
    xp = np.linspace(x0p, x0p + 2 * np.pi / kh, 120); yp = np.linspace(-1, 1, 60)
    dxp, dyp = P(0, 0, zp)
    ax.pcolormesh(xp + dxp, yp + dyp, np.outer(np.sin(8 * np.pi * (yp + 1) / 2), np.cos(kh * xp)), cmap=pmap, vmin=-1, vmax=1,
                  shading='auto', rasterized=False, linewidth=0, zorder=2.85, alpha=0.92)
    ax.plot([xp[0] + dxp, xp[-1] + dxp, xp[-1] + dxp, xp[0] + dxp, xp[0] + dxp], [-1 + dyp, -1 + dyp, 1 + dyp, 1 + dyp, -1 + dyp],
            color=m1_col, lw=0.6, zorder=2.9)
    # upper wall, see-through: only its outline over the section, so the section keeps its colours
    quad([(0, 1, 0), (lx, 1, 0), (lx, 1, lz), (0, 1, lz)], facecolor=S.BAND, alpha=0.10, edgecolor='none', zorder=3)
    for p, q in (((0, 1, 0), (lx, 1, 0)), ((lx, 1, 0), (lx, 1, lz)), ((lx, -1, 0), (lx, 1, 0)), ((lx, -1, 0), (lx, -1, lz)),
                 ((0, 1, 0), (0, 1, lz)), ((0, -1, lz), (lx, -1, lz)), ((0, 1, lz), (lx, 1, lz)), ((0, -1, lz), (0, 1, lz)),
                 ((lx, -1, lz), (lx, 1, lz))):
        seg(p, q, **edge)
    arrow = dict(arrowstyle='-|>,head_length=0.6,head_width=0.25', mutation_scale=7, color=S.INK, lw=0.7, shrinkA=0, shrinkB=0)
    o = P(0, -1, lz); zt = lz + 1.0 / D
    for tip, lab, off, ha, va in (((2.6, -1, lz), '$x$, flow', (0.0, -0.25), 'center', 'top'),
                                  ((0, 1.2, lz), '$y$', (-0.25, 0.0), 'right', 'center'),
                                  ((0, -1, zt), '$z$', (-0.25, 0.0), 'right', 'center')):
        tp = P(*tip)
        ax.annotate('', xy=tp, xytext=o, arrowprops=arrow, zorder=5)
        ax.text(tp[0] + off[0], tp[1] + off[1], lab, ha=ha, va=va)
    # labels of the two heatings in the fluid: the source above the box (like the wall's label below it) and the
    # prescribed profile above its patch
    import matplotlib.patheffects as pe
    tp = P(lx, 1, 0)
    ax.text(tp[0], tp[1] + 0.22, f'volumetric source, $kh={kh:g}$', color=src_col, ha='right', va='bottom').set_in_layout(False)
    # the profile's label above the box, level with the source's, joined to its patch by a thin leader
    xc = 0.5 * (xp[0] + xp[-1]) + dxp
    from matplotlib.lines import Line2D
    x_left = P(0, -1, lz + 1.0 / D)[0]                    # the tip of the z arrow, the left end of the drawing
    ax.text(x_left, tp[1] + 0.22, f'prescribed profile, $m=8$, $kh={kh:g}$', color=m1_col, ha='left', va='bottom').set_in_layout(False)
    ax.add_artist(Line2D([xc, xc], [tp[1] + 0.20, 1 + dyp], color=m1_col, lw=0.6, zorder=6))   # does not change the limits
    lp = P(lx, -1, lz)
    ax.text(lp[0], lp[1] - 0.25, f'heated lower wall, $kh={kh:g}$', color=wall_col, ha='right', va='top')
    ax.set_aspect('equal'); ax.axis('off')
    ax.update_datalim([P(0, -1, zt), P(lx, -1, lz), P(0, 1.2, lz), P(lx, 1, 0), P(lx + 0.2, -1, lz), (lp[0], lp[1] - 0.9)])
    ax.autoscale_view()
    return im


def main():
    sl = S.load_npz('fig01_slice.npz')
    wf = S.load_npz('fig01_waveforms.npz'); js = S.load_json('fig01_waveforms.json')
    kh = float(wf['kh']); r0 = float(np.real(wf['r0_mean']))
    q, D, drv, P = (complex(wf[f'{k}_mean']) for k in ('q', 'D', 'drive', 'P'))
    scale = abs(drv / r0)
    run = json.loads((S.C.DATA / 'realization_1' / 'result.json').read_text())['grid']
    fig = plt.figure(figsize=(S.PAGE, 4.15), layout='constrained')
    top, bottom = fig.subfigures(2, 1, height_ratios=[1.1, 1.0], frameon=False)
    # ---------------- (a): the channel with its section, and the heatings ----------------------------------------
    gs = top.add_gridspec(2, 2, width_ratios=[5.0, 1.65], height_ratios=[1.0, 0.44], wspace=0.03, hspace=0.02)
    ax = top.add_subplot(gs[0, 0]); ax.set_anchor('W')
    lim = 4.0
    im = channel3d(ax, sl['x'], sl['y'], sl['u_prime'], run['lx'], run['lz'], kh, lim)
    x_end = run['lx'] + 0.36 * run['lz'] * np.cos(np.deg2rad(35.0))
    ax.update_datalim([(x_end + 1.6, 0.0)]); ax.autoscale_view()
    cax = ax.inset_axes([x_end + 0.55, -0.6, 0.28, 2.6], transform=ax.transData)
    cb = top.colorbar(im, cax=cax); cb.set_label(r"$u'^{+}$", labelpad=1); cb.set_ticks([-4, 0, 4]); cb.solids.set_rasterized(False)
    S.panel_label(ax, 'a')
    # heating across y: four of the eight prescribed profiles, and the volumetric source
    gp = gs[0, 1].subgridspec(1, 4, wspace=0.15)
    yy = np.linspace(-1, 1, 201)
    m1 = S.FAMILIES['m1'][1]; src = S.FAMILIES['source'][1]
    paxes = []
    from matplotlib.colors import LinearSegmentedColormap
    bmap = LinearSegmentedColormap.from_list('profile', ['#9a9a9a', '#ffffff', m1])   # negative grey, zero white, positive blue
    xm_ = np.linspace(0.0, 2 * np.pi / kh * 2, 241)                                     # two wavelengths at the kh of (b)
    grid_axes = {}
    for r_, m in enumerate((1, 8)):
        for c_, khv in enumerate((0.0, kh)):
            a_ = top.add_subplot(gp[0, 2 * r_ + c_]); paxes.append(a_); grid_axes[(r_, c_)] = a_
            field = np.outer(np.sin(m * np.pi * (yy + 1) / 2), np.cos(khv * xm_))
            a_.pcolormesh(xm_, yy, field, cmap=bmap, vmin=-1, vmax=1, shading='auto', rasterized=False, linewidth=0)
            a_.set_xlim(xm_[0], xm_[-1]); a_.set_ylim(-1, 1); a_.set_xticks([]); a_.set_yticks([])
            a_.tick_params(top=False, right=False, left=False, bottom=False)
            if r_ == 0:
                a_.set_title('$kh=0$, uniform' if khv == 0 else f'$kh={khv:g}$', pad=4)
            if c_ == 0:
                a_.set_ylabel(f'$m={m}$', rotation=0, ha='right', va='center', labelpad=3)
            if r_ == 1:
                a_.set_xlabel('$x$', labelpad=1)
            if c_ == 1:
                a_.text(1.06, 0.5, '$y$', transform=a_.transAxes, ha='left', va='center').set_in_layout(False)
    axh = top.add_subplot(gs[1, 1]); axh.axis('off')
    from matplotlib.patches import Patch as _P
    axh.legend([_P(facecolor=m1, lw=0), _P(facecolor='#9a9a9a', lw=0)],
               ['prescribed mean\ntemperature\n$T_m(y)\\cos kx$,\ntwo of\n$m=1,\\ldots,8$', 'negative'],
               loc='center left', bbox_to_anchor=(0.0, 0.5), borderaxespad=0.0, handlelength=1.0, handleheight=0.8,
               labelspacing=0.4).set_in_layout(False)
    # heating along x, below the channel: cos kx at three wavenumbers, offset
    axw = top.add_subplot(gs[1, 0])
    xx = np.linspace(0, run['lx'], 1500)
    wall_c = S.FAMILIES['wall'][1]
    axw.plot(xx, np.full_like(xx, 5.8), color=wall_c, lw=0.9, ls='--', alpha=0.85)
    axw.text(run['lx'] * 1.015, 5.8, '$kh=0$, uniform', ha='left', va='center', clip_on=False)
    for off, khv in ((2.9, 0.5), (0.0, 2.0), (-2.9, 6.0)):
        axw.plot(xx, off + np.cos(khv * xx), color=wall_c, lw=1.1 if khv == kh else 0.8, alpha=1.0 if khv == kh else 0.75)
        axw.text(run['lx'] * 1.015, off, f'$kh={khv:g}$', ha='left', va='center', clip_on=False)
    axw.set_xlim(0, run['lx']); axw.set_ylim(-4.1, 6.6); axw.set_yticks([]); axw.set_xticks([0, 2, 4, 6, 8, 10, 12])
    axw.set_xlabel('$x/h$: heating along the flow, $\\cos kx$', labelpad=1)
    for s_ in ('top', 'right', 'left'):
        axw.spines[s_].set_visible(False)
    axw.tick_params(top=False, right=False, left=False)
    # the volumetric source beside the red strip, one row per kh: heated where cos kx > 0, the same at every height
    axs = top.add_subplot(gs[1, 1]); axs.set_in_layout(False)
    xg = np.linspace(0, run['lx'], 1500)
    axs.plot(xg, np.full_like(xg, 5.8), color=src, lw=0.9, ls='--', alpha=0.85)
    for off, khv in ((2.9, 0.5), (0.0, 2.0), (-2.9, 6.0)):
        axs.plot(xg, off + np.cos(khv * xg), color=src, lw=1.1 if khv == kh else 0.8, alpha=1.0 if khv == kh else 0.75)
    axs.set_xlim(0, run['lx']); axs.set_ylim(-4.1, 6.6); axs.set_yticks([]); axs.set_xticks([0, 2, 4, 6, 8, 10, 12])
    axs.set_xlabel('$x/h$: volumetric source, uniform in $y$ and $z$', labelpad=1)
    for s_ in ('top', 'right', 'left'):
        axs.spines[s_].set_visible(False)
    axs.tick_params(top=False, right=False, left=False)
    # ---------------- (b) and (c) ---------------------------------------------------------------------------------
    bx, cx = bottom.subplots(1, 2, width_ratios=[1.35, 1.0])
    xl = np.linspace(0, 1, 400)
    DRIVE = '#203b80'      # navy: the drive of (b, c), kept apart from the blue of the prescribed profiles in (a)
    series = ((drv / r0, 'drive$/r_0$', DRIVE, '-'), (P / r0, 'total production$/r_0$', S.SERIES[3], ':'),
              (q, r"flux $\langle u\theta\rangle$", S.INK, '-'), (-D / r0, '$-$removal$/r_0$', S.SERIES[1], '--'))
    for a, lab, col, ls in series:
        bx.plot(xl, wave(a, xl) / scale, color=col, ls=ls, lw=1.1, label=lab)
    bx.axhline(0, color=S.GRID, lw=0.6, zorder=0)
    bx.set_xlim(0, 1); bx.set_ylim(-1.15, 2.45); bx.set_xlabel(r'$x/\lambda$'); bx.set_ylabel('fluxes, normalised\n' r'by $|$drive$/r_0|$')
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
    cx.annotate('', xy=(xd, 1.0), xytext=(xd, 0.0), arrowprops=dict(arrowstyle='<->', color=DRIVE, lw=0.8, shrinkA=0, shrinkB=0))
    cx.annotate('', xy=(xq, aq), xytext=(xq, 0.0), arrowprops=dict(arrowstyle='<->', color=S.INK, lw=0.8, shrinkA=0, shrinkB=0))
    cx.text(0.47, 0.78, 'gain: flux amplitude\nover drive$/r_0$ amplitude', ha='left', va='center')
    cx.text(0.47, 1.92, r'rate: $-$removal (dashed)' + '\nover flux (solid black)', ha='left', va='center')
    cx.axhline(0, color=S.GRID, lw=0.6, zorder=0)
    cx.set_xlim(0, 1); cx.set_ylim(-1.15, 2.45); cx.set_xlabel(r'$x/\lambda$'); cx.tick_params(labelleft=False)
    S.panel_label(cx, 'c')
    statement = ('One velocity field carries paired scalars that differ only in their heating; at one height the flux follows its drive with a '
                 'gain below one and a streamwise lag, while the removal stays close to the flux times the conventional rate.')
    # align, after the layout has settled: the heating strip spans the front edge of the channel (x = 0 to lx), and the
    # profile panels span its front face from wall to wall (y = -1 to 1)
    fig.canvas.draw()
    fig.set_layout_engine('none')
    inv = top.transSubfigure.inverted()          # axes positions in a subfigure are relative to it
    lz = run['lz']
    ytop = 1.0 + 0.36 * lz * np.sin(np.deg2rad(35.0))          # top back edge of the drawn box
    (fx0, fy0), (fx1, fy1) = inv.transform(ax.transData.transform([(0.0, -1.0), (run['lx'], ytop)]))
    pw = axw.get_position(); axw.set_position([fx0, pw.y0, fx1 - fx0, pw.height])
    # the profile column starts just right of the colour bar and fills the width to the page edge
    r = fig.canvas.get_renderer()
    cb_right = inv.transform(cax.get_tightbbox(r).get_points())[1, 0]
    xs, xe = cb_right + 0.075, cb_right + 0.075 + 0.16
    gx, gy = 0.014, 0.035
    w = (xe - xs - gx) / 2; hpan = (fy1 - fy0 - gy) / 2
    for (r_, c_), a_ in grid_axes.items():
        a_.set_position([xs + c_ * (w + gx), fy1 - (r_ + 1) * hpan - r_ * gy, w, hpan])
    # raise the top of the grid so that its column titles end level with the top of '(a)'
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    # the top edge of the grid at the height of the colour bar's '4' (the top of the colour bar)
    g_top = inv.transform(cax.get_window_extent(r).get_points())[1, 1]
    # bottom of the grid at the bottom of everything drawn in the 3D plot (arrows and labels included)
    tb = inv.transform(ax.get_tightbbox(r).get_points())
    g_bot = tb[0, 1]
    hpan = (g_top - g_bot - gy) / 2
    for (r_, c_), a_ in grid_axes.items():
        a_.set_position([xs + c_ * (w + gx), g_top - (r_ + 1) * hpan - r_ * gy, w, hpan])
    pr = grid_axes[(0, 1)].get_position(); pb = grid_axes[(1, 1)].get_position()
    axh.set_position([pr.x1 + 0.02, pb.y0, 0.98 - pr.x1 - 0.02, pr.y1 - pb.y0])
    # green rows: same vertical position as the red strip, from just right of its kh labels to the page edge
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    lab_right = max(inv.transform(tx.get_window_extent(r).get_points())[1, 0] for tx in axw.texts)
    pw = axw.get_position()
    axs.set_position([lab_right + 0.02, pw.y0, 0.985 - lab_right - 0.02, pw.height])
    # both strips a little lower, clear of the grid's x labels (there is room above panels (b) and (c))
    for a_ in (axw, axs):
        pp = a_.get_position(); a_.set_position([pp.x0, pp.y0 - 0.045, pp.width, pp.height])
    S.save(fig, 'fig01_overview', S.PAGE, sources=['fig01_slice.npz', 'fig01_slice.json', 'fig01_waveforms.npz', 'fig01_waveforms.json', SKETCH_RUN], statement=statement)


if __name__ == '__main__':
    main()
