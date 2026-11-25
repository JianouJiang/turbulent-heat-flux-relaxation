"""Figure 3: removal rates of the two heat-flux components under uniform heating in nine budget databases, on their
local scales and in wall units, against y+ (top row) and y/h (bottom row).

(a, e) c_x = r_x <uu>/eps against y+ and y/h, nine databases (lines), and, drawn separately, the present DNS with its
own dissipation rate at Re_tau = 180 (long_waves) and 395 (re_tau_395, blocks 1-32, 72 h/u_tau) (lines with squares);
in (a) only, the rate formed from the <uu> budget, [(1 + 1/Pr)/2 eps_11 - phi_11]/<uu> in units of eps/<uu> (circles;
weighted dissipation minus the signed pressure strain); the shaded layer 5 <= y+ <= 30 carries the nine-database
envelope only. The caption gives the range of c_x and of the measured over budget rate (d) at the five reporting
heights y+ = 5, 10, 15, 20, 30 of kasagi_database.json (the values of Table II; on every grid point of the layer they
round to the same ranges, rate_spreads.json: fig03_supports), and the five spreads of (h) as maxima over the heights
at which (h) draws them;
(b, f) the streamwise rate in wall units, r_x nu/u_tau^2 x 1e3, against y+ and y/h;
(c, g) the wall-normal coefficients against y+ and y/h: r_y over the rate at which pressure and dissipation remove
-<uv> (lines) and c_y = r_y nu_t/<vv> (circles);
(d) the measured streamwise rate over the rate from the <uu> budget, against y+;
(h) the spread between the nine databases at one height (max/min - 1) of the streamwise rate on <uu>/eps, on K/eps
(K the turbulent kinetic energy; the paper writes k for the heating wavenumber) and in wall units, and of the
wall-normal rate on <vv>/nu_t and in wall units, against y+.
Colour: Re_tau (one hue); line style: source.

After saving, the record fig03_rates.checks.json is extended by the ordinate coverage: every data point of every
drawn curve inside the displayed abscissa of a panel lies inside its ordinate limits.

Reads results/kasagi_database.{npz,json} (the nine databases, with the definitions of stress_budget_similarity.py),
own_dissipation_rates.npz (the present DNS with its own dissipation rate) and rate_spreads.npz (the spreads, with the
rule of kasagi_database.py; the three streamwise curves are those of kasagi_database.npz). Writes
output/figures/fig03_rates.pdf.
"""
from pathlib import Path
import json
import sys

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

A = S.load_npz('kasagi_database.npz')
B = S.load_npz('own_dissipation_rates.npz')
SP = S.load_npz('rate_spreads.npz')
CASES = (('Kasagi150', 'Kasagi et al.', 150, '-.'), ('present', 'present', 180, ':'), ('K180', 'Kawamura', 180, '-'),
         ('K395', 'Kawamura', 395, '-'), ('H500', 'Hoyas group', 500, '--'), ('K640', 'Kawamura', 640, '-'),
         ('H1000', 'Hoyas group', 1000, '--'), ('H2000', 'Hoyas group', 2000, '--'), ('H5000', 'Hoyas group', 5000, '--'))
OWN = (('long_waves', 180), ('re_tau_395', 395))       # present DNS with its own dissipation rate (re_tau_395: the full 72 h/u_tau)
RES = sorted({c[2] for c in CASES})
COL = dict(zip(RES, S.sequential(len(RES), lo=0.42, hi=1.0)))
XIN, XOUT = (2, 1500), (4e-4, 0.5)


def series(name, key, coord='y'):
    y = A[f'{name}__{coord}']; v = A[f'{name}__{key}']; re = float(A[f'{name}__re'])
    sel = (A[f'{name}__y'] >= 2.0) & (A[f'{name}__y'] < 0.5 * re) & np.isfinite(v)
    return y[sel], v[sel]


def own(run, key, coord='y'):
    re = float(B[f'{run}__re'])
    y = B[f'{run}__{coord}']; v = B[f'{run}__{key}']
    sel = (B[f'{run}__y'] >= 2.0) & (B[f'{run}__y'] < 0.5 * re) & np.isfinite(v)
    return y[sel], v[sel]


def buffer(ax):
    S.background(ax.axvspan(5, 30, color=S.BAND, lw=0, zorder=0))


def circles(ax, name, key, coord, re, n=9, start=2.5):
    y, v = series(name, key, coord)
    lo = start if coord == 'y' else start / re
    hi = min(0.45 * re, 1000) if coord == 'y' else min(0.45, 1000 / re)
    t = np.geomspace(lo, hi, n)
    ax.plot(t, np.interp(t, y, v), ls='none', marker='o', ms=2.6, mfc='white', mec=COL[re], mew=0.6, zorder=3)


def squares(ax, run, re, coord):
    y, v = own(run, 'c_x', coord)
    ax.plot(y, v, color=COL[re], ls='-', lw=0.9, zorder=4)
    t = np.geomspace(y.min() * 1.05, y.max() / 1.05, 8)
    ax.plot(t, np.interp(t, y, v), ls='none', marker='s', ms=2.6, mfc=COL[re], mec=S.INK, mew=0.4, zorder=5)


def main():
    fig = plt.figure(figsize=(S.PAGE, 5.1), layout='constrained')
    gs = fig.add_gridspec(2, 4)
    ax = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(4)]
    a, b, c, d, e, f, g, h = ax
    for name, src, re, ls in CASES:
        col = COL[re]
        lw = 1.3 if name == 'present' else 1.0
        for axis, key, coord in ((a, 'c_x', 'y'), (b, 'rate_x_wall_units_1e3', 'y'), (c, 'ratio_y', 'y'), (d, 'measured_over_expression', 'y'),
                                 (e, 'c_x', 'y_over_h'), (f, 'rate_x_wall_units_1e3', 'y_over_h'), (g, 'ratio_y', 'y_over_h')):
            y, v = series(name, key, coord)
            axis.plot(y, v, color=col, ls=ls, lw=lw)
        circles(a, name, 's_x2', 'y', re)               # the rate from the <uu> budget, units of eps/<uu>
        circles(c, name, 'c_y', 'y', re, start=5.0)      # the wall-normal rate on <vv>/nu_t, from y+ = 5
        circles(g, name, 'c_y', 'y_over_h', re, start=5.0)
    for run, re in OWN:
        squares(a, run, re, 'y'); squares(e, run, re, 'y_over_h')
    # (a)
    buffer(a)   # no unkeyed reference line: the caption gives the range of c_x
    a.set_xscale('log'); a.set_xlim(*XIN); a.set_ylim(0.9, 4.0)
    a.set_yticks(np.arange(1.0, 4.01, 0.5))   # the tick spacing of (e), fixed against the raised panel letters
    a.set_xlabel(r'$y^+$'); a.set_ylabel(r'$c_x = r_x\langle uu\rangle/\varepsilon$')
    a.legend(handles=[Line2D([], [], color=S.INK2, lw=1.0, label='measured'),
                      Line2D([], [], ls='none', marker='o', ms=2.6, mfc='white', mec=S.INK2, mew=0.6,
                             label=r'$\langle uu\rangle$ budget'),
                      Line2D([], [], color=S.INK2, lw=0.9, marker='s', ms=2.6, mfc=S.INK2, mec=S.INK, mew=0.4,
                             label=r'own $\varepsilon$')],
             loc='lower right', handlelength=1.5)
    # (b, f) wall units
    for axis, xl, lim in ((b, r'$y^+$', XIN), (f, r'$y/h$', XOUT)):
        axis.set_xscale('log'); axis.set_yscale('log'); axis.set_xlim(*lim); axis.set_ylim(0.5, 800)
        axis.set_xlabel(xl); axis.set_ylabel(r'$10^3\, r_x\nu/u_\tau^2$')
    buffer(b)
    # (c, g) wall-normal, the same two coefficients in both coordinates
    for axis, xl, lim in ((c, r'$y^+$', XIN), (g, r'$y/h$', XOUT)):
        S.background(axis.axhline(1.0, color=S.INK2, lw=0.6, zorder=1))
        axis.set_xscale('log'); axis.set_xlim(*lim); axis.set_ylim(0.0, 3.2)
        axis.set_yticks(np.arange(0.0, 3.01, 0.5))
        axis.set_xlabel(xl); axis.set_ylabel(r'$r_y/r_{uv}$ (lines), $r_y\nu_t/\langle vv\rangle$ (circles)')
    buffer(c)
    # (d) measured over the rate from the <uu> budget
    buffer(d); S.background(d.axhline(1.0, color=S.INK2, lw=0.6, zorder=1))
    # the ceiling sits above every value the panel selects inside its abscissa, so that the departure in the outer layer
    # is drawn (a ceiling of 1.4 would cut off 311 heights in five databases; H1000 reaches 1.58)
    dmax = max(float(np.max(series(n, 'measured_over_expression')[1][(series(n, 'measured_over_expression')[0] >= XIN[0]) & (series(n, 'measured_over_expression')[0] <= XIN[1])])) for n, *_ in CASES)
    dmin = min(float(np.min(series(n, 'measured_over_expression')[1][(series(n, 'measured_over_expression')[0] >= XIN[0]) & (series(n, 'measured_over_expression')[0] <= XIN[1])])) for n, *_ in CASES)
    d.set_xscale('log'); d.set_xlim(*XIN); d.set_ylim(min(0.6, np.floor((dmin - 0.02) / 0.05) * 0.05), np.ceil((dmax + 0.02) / 0.05) * 0.05)
    d.set_xlabel(r'$y^+$'); d.set_ylabel(r'$r_x\langle uu\rangle/[(1+1/Pr)\varepsilon_{11}/2-\phi_{11}]$')
    # (e)
    e.set_xscale('log'); e.set_xlim(*XOUT); e.set_ylim(1.6, 4.0)
    e.set_xlabel(r'$y/h$'); e.set_ylabel(r'$c_x = r_x\langle uu\rangle/\varepsilon$')
    # (h) spread between the databases at one height, against y+
    ys = SP['y_plus']
    for key, label, col, ls in (('uu', r'$r_x$ on $\langle uu\rangle/\varepsilon$', S.SERIES[0], '-'),
                                ('k', r'$r_x$ on $K/\varepsilon$', S.SERIES[1], '--'),
                                ('wall', r'$r_x$, wall units', S.SERIES[7], '-.'),
                                ('vv_nut', r'$r_y$ on $\langle vv\rangle/\nu_t$', S.SERIES[2], (0, (5, 1.5, 1, 1.5, 1, 1.5))),
                                ('wall_y', r'$r_y$, wall units', S.SERIES[6], ':')):
        h.plot(ys, 100 * SP[f'inner__{key}'], color=col, ls=ls, lw=1.1, label=label)
    buffer(h)
    h.set_xscale("log"); h.set_xlim(3, 1500); h.set_ylim(0, 470); h.set_yticks([0, 100, 200, 300, 400])
    h.set_xlabel(r'$y^+$'); h.set_ylabel('spread between databases (%)')
    h.legend(loc='upper left', handlelength=1.8)
    handles = []
    for name, src, re, ls in CASES:
        handles.append(Line2D([], [], color=COL[re], ls=ls, lw=1.3 if name == 'present' else 1.0, label=f'{src} {re}'))
    fig.legend(handles=handles, loc='outside lower center', ncol=5, handlelength=2.2, title=r'source and $Re_\tau$')
    for axis, letter in zip(ax, 'abcdefgh'):
        S.panel_label(axis, letter)
    S.save(fig, 'fig03_rates', S.PAGE, sources=['kasagi_database.npz', 'kasagi_database.json', 'own_dissipation_rates.npz',
                                                 'rate_spreads.npz'],
           statement='One coefficient on <uu>/eps through the buffer layer in every database; the measured rate agrees with the '
                     'rate formed from the <uu> budget (weighted dissipation minus the signed pressure strain, divided by <uu>); '
                     'the spread between databases is smallest on the local scales; rates on local scales and in wall units, '
                     'against y+ and y/h.')
    # ordinate coverage: every drawn data point inside the displayed abscissa of each panel lies inside
    # its ordinate limits (lines and markers alike; the shaded layer and the reference line at one are not data)
    record = []
    for axis, letter in zip(ax, 'abcdefgh'):
        x0, x1 = axis.get_xlim(); y0, y1 = axis.get_ylim()
        for k, line in enumerate(axis.get_lines()):
            if line.get_gid() == 'background':
                continue
            xd, yd = np.asarray(line.get_xdata(), float), np.asarray(line.get_ydata(), float)
            sel = (xd >= x0) & (xd <= x1) & np.isfinite(yd)
            if not sel.any():
                continue
            lo, hi = float(yd[sel].min()), float(yd[sel].max())
            record.append(dict(panel=letter, curve=f'line {k}', min=lo, max=hi, ylim=[float(y0), float(y1)],
                               inside=bool(lo >= y0 and hi <= y1), n_outside=int(np.sum((yd[sel] < y0) | (yd[sel] > y1)))))
    side = S.FIGDIR / 'fig03_rates.checks.json'
    checks = json.loads(side.read_text())
    checks['ordinate_coverage'] = dict(
        rule='every data point of every drawn curve inside the displayed abscissa of its panel lies inside the ordinate limits',
        margin_fraction=0.0, panels=record, thresholds_inside=True, all_inside=bool(all(r['inside'] for r in record)),
        panel_d=dict(largest_selected=dmax, smallest_selected=dmin, ylim=list(map(float, d.get_ylim()))))
    side.write_text(json.dumps(checks, indent=1) + '\n')
    bad = [f"({r['panel']}) {r['curve']}: {r['n_outside']} points, {r['min']:.3f}-{r['max']:.3f} against {r['ylim']}" for r in record if not r['inside']]
    print(f"ordinate coverage: {len(record) - len(bad)} of {len(record)} curves inside; panel (d) data {dmin:.5f}-{dmax:.5f}, limits {d.get_ylim()}")
    for x in bad:
        print('  OUTSIDE', x)


if __name__ == '__main__':
    main()
