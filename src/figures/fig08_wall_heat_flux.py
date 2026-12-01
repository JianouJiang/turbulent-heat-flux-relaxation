"""Figure 8: wall heat flux of the periodically heated wall. Every comparison is model over DNS in amplitude and model
minus DNS in phase (positive: the model leads), paired at each wavelength against the DNS of the same run.

(a, b) The two solutions without turbulent flux (conduction in a linear shear; the mean-temperature equation with the
    DNS mean velocity, every plotted phase difference of which is positive, so that it leads the DNS) against the DNS,
    at Re_tau = 180 on the production grid (kh = 0.0625-6) and the fine grid (kh = 0.5-6) and at Re_tau = 395
    (kh = 0.5-13, blocks 1-32, 72 h/u_tau): amplitude ratio with a descriptive 3% band, and phase difference beside
    the block-bootstrap half-width of the DNS phase of each run (lines; 200 resamples of the run's equal blocks: 16,
    six on the fine grid) and the change of the DNS phase from the production to the fine grid. At lambda+ < 1100
    every departure (conduction and coupled closures) is compared with the bootstrap half-width of the DNS phase of
    its own run; two of 108 are not larger (src/numbers/numbers_fig08.py, nWhShortUnresolved).
(c, d) Coupled closures (mean-temperature equation solved with the closure) against the DNS, amplitude ratio and phase
    difference, with the solution without turbulent flux for reference; the tolerance recorded beforehand (5%, 3 deg)
    belongs to the relaxation closure with the rate profiles r0(y) only; the band around zero in (d) is the
    DNS phase half-width of the production run.
(e) Relative profile error of the interior streamwise flux (5 <= y+ <= 60) of the same coupled solutions.
(f) A Gaussian strip of wall temperature built from the twelve harmonics (Re_tau = 180): wall heat flux of the DNS and
    of the coupled relaxation closure, each over the peak of the DNS, and the wall temperature over its peak; the
    ordinate includes the negative downstream lobe of both wall heat fluxes (-0.300 and -0.303 of the DNS peak).
Sources: results/wall_flux_phase.json (src/wall_flux_phase.py), wall_heat_flux.json, wall_heat_flux_strip_gaussian.npz,
short_run_validation.json. Output: output/figures/fig08_wall_heat_flux.pdf.
"""
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import figure_style as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RUN_STYLE = {'production': ('$Re_\\tau=180$, production grid', S.INK), 'refined': ('$Re_\\tau=180$, refined grid', S.SERIES[2]),
             '395': ('$Re_\\tau=395$', S.SERIES[6])}
GROUPS = {'production': ('wall_twelve_wavenumbers', 'long_waves'), 'refined': ('wall_twelve_wavenumbers_fine_grid',), '395': ('re_tau_395',)}
CLOSURES = ('REL-CONST', 'REL-CONV', 'REL-ONE', 'REL', 'ALG', 'EDD-PRT', 'EDD')


def series(bw, group, model, key):
    pts = []
    for tag in GROUPS[group]:
        for n, e in bw['runs'][tag]['waves'].items():
            v = e['models'].get(model, {})
            if key in v and v[key] is not None:
                pts.append((e['wavelength_plus'], v[key]))
            elif key == 'dns_phase_half_width':
                pts.append((e['wavelength_plus'], e['dns_phase_half_width']))
    pts.sort()
    return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])


def halfwidth(bw, group):
    pts = sorted((e['wavelength_plus'], e['dns_phase_half_width']) for tag in GROUPS[group] for e in bw['runs'][tag]['waves'].values())
    return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])


def closure_points(bw, model):
    """(lambda+, amplitude, phase, interior error, filled) of a coupled closure over every run that has it."""
    out = []
    for tag, filled in (('wall_twelve_wavenumbers', True), ('long_waves', True), ('re_tau_395', False)):
        for n, e in bw['runs'][tag]['waves'].items():
            v = e['models'].get(model)
            if v and 'amplitude_ratio' in v and model not in ('SHEAR', 'LAM'):
                out.append((e['wavelength_plus'], v['amplitude_ratio'], v['phase_difference'], v.get('interior_error_x'), filled))
    return out


def main():
    bw = S.load_json('wall_flux_phase.json'); wall = S.load_json('wall_heat_flux.json'); strip = S.load_npz('wall_heat_flux_strip_gaussian.npz')
    fig = plt.figure(figsize=(S.PAGE, 5.2), layout='constrained')
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 0.92])
    axa, axb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])
    axc, axd = fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
    axe, axf = fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[1, 2])
    # ---- (a, b): conduction solutions against the DNS of each run
    S.background(axa.axhspan(0.97, 1.03, color=S.BAND, lw=0, zorder=0))
    for group, (label, col) in RUN_STYLE.items():
        for model, mk, ls in (('LAM', 'x', '-'), ('SHEAR', '+', (0, (1.5, 1.2)))):
            x, a = series(bw, group, model, 'amplitude_ratio')
            axa.plot(x, a, color=col, lw=0.8, ls=ls, marker=mk, ms=3.6, mec=col, mew=0.8)
            x, p = series(bw, group, model, 'phase_difference')
            axb.plot(x, p, color=col, lw=0.8, ls=ls, marker=mk, ms=3.6, mec=col, mew=0.8)
        x, h = halfwidth(bw, group)
        axb.plot(x, h, color=col, lw=0.8, ls=(0, (4, 2)))
    gx = [(wv['kh'], abs(wv['phase_difference'])) for wv in S.load_json('short_run_validation.json')['fine_grid']['wavenumbers']]
    gx = sorted((2 * np.pi / k * 180.0, d) for k, d in gx)
    axb.plot([g[0] for g in gx], [g[1] for g in gx], color=S.MUTED, lw=0.9, ls=':')
    for ax in (axa, axb):
        ax.set_xscale('log'); ax.set_xlim(150, 25000)
    axa.set_ylim(0.72, 1.07); axa.set_ylabel(r'$|q_w|$ without turbulent flux' + '\nover $|q_w|$ of DNS')
    axa.tick_params(labelbottom=False)
    axb.set_yscale('log'); axb.set_ylim(1e-3, 40); axb.set_xlabel(r'heating wavelength $\lambda^+$')
    axb.set_ylabel('phase of $q_w$, solution\nminus DNS (deg)')
    h1 = [Line2D([], [], color=c, lw=1.2, label=l) for l, c in RUN_STYLE.values()]
    h1 += [Line2D([], [], color=S.INK2, lw=0.8, marker='x', ms=3.6, label='(a, b) mean velocity, no turbulent flux'),
           Line2D([], [], color=S.INK2, lw=0.8, ls=(0, (1.5, 1.2)), marker='+', ms=3.6, label='(a, b) conduction in a linear shear'),
           Line2D([], [], color=S.INK2, lw=0.8, ls=(0, (4, 2)), label='(b) DNS phase half-width of the run'),
           Line2D([], [], color=S.MUTED, lw=0.9, ls=':', label='(b) refined minus production grid')]
    S.panel_label(axa, 'a'); S.panel_label(axb, 'b')
    # ---- (c, d, e): coupled closures
    S.background(axc.axhspan(0.95, 1.05, facecolor='none', edgecolor=S.CLOSURES['REL-CONV'][1], ls='--', lw=0.7, zorder=0))
    S.background(axd.axhspan(-3, 3, facecolor='none', edgecolor=S.CLOSURES['REL-CONV'][1], ls='--', lw=0.7, zorder=0))
    xh, hh = halfwidth(bw, 'production')
    S.background(axd.fill_between(xh, -hh, hh, color=S.INK2, alpha=0.25, lw=0, zorder=1))
    for group, filled in (('production', True), ('395', False)):
        x, a = series(bw, group, 'LAM', 'amplitude_ratio'); x2, p = series(bw, group, 'LAM', 'phase_difference')
        name, col, mk = S.CLOSURES['LAM']
        axc.plot(x, a, color=col, lw=0.7, ls='-', marker=mk, ms=3.4, mew=0.8)
        axd.plot(x2, p, color=col, lw=0.7, ls='-', marker=mk, ms=3.4, mew=0.8)
    for model in CLOSURES:
        name, col, mk = S.CLOSURES[model]
        pts = closure_points(bw, model)
        for lam, amp, ph, err, filled in pts:
            kw = dict(ls='none', marker=mk, ms=3.4, mec=col, mfc=col if filled else 'white', mew=0.8)
            axc.plot([lam], [amp], **kw); axd.plot([lam], [ph], **kw)
            if err is not None:
                axe.plot([lam], [err], **kw)
    for ax in (axc, axd, axe):
        ax.set_xscale('log'); ax.set_xlim(150, 25000)
    axc.set_ylim(0.72, 1.12); axc.tick_params(labelbottom=False)
    axc.set_ylabel(r'$|q_w|$ coupled over DNS')
    axd.set_yscale('symlog', linthresh=0.5, linscale=0.8); axd.set_ylim(-4, 25)
    axd.set_yticks([-3, -1, -0.5, 0, 0.5, 1, 3, 10]); axd.set_yticklabels(['$-3$', '$-1$', '', '0', '', '1', '3', '10'])
    axd.set_xlabel(r'heating wavelength $\lambda^+$'); axd.set_ylabel('phase of $q_w$, coupled\nminus DNS (deg)')
    axe.set_yscale('log'); axe.set_ylim(0.06, 3); axe.set_ylabel('interior streamwise flux,\nrelative profile error')
    axe.set_xlabel(r'heating wavelength $\lambda^+$')
    S.panel_label(axc, 'c'); S.panel_label(axd, 'd'); S.panel_label(axe, 'e')
    # ---- (f): Gaussian strip
    x = strip['x']; dns = strip['dns']; rel = strip['relaxation']; tw = strip['wall_temperature']
    peak = dns.max()
    axf.plot(x, tw / tw.max(), color=S.MUTED, lw=1.0, ls='--', label='wall temperature')
    axf.plot(x, dns / peak, color=S.INK, lw=1.2, label='DNS')
    axf.plot(x, rel / peak, color=S.CLOSURES['REL'][1], lw=1.0, ls=(0, (2, 1.2)), label=S.CLOSURES['REL'][0].replace('of the', 'of\nthe'))
    axf.set_xlim(-3, 3); axf.set_ylim(-0.42, 1.95); axf.set_yticks([0.0, 0.5, 1.0, 1.5]); axf.set_xlabel('$x/h$'); axf.set_ylabel('over peak value')
    S.background(axf.axhline(0, color=S.GRID, lw=0.6, zorder=0))
    axf.legend(loc='upper left', borderaxespad=0.25, borderpad=0, labelspacing=0.08, handlelength=1.4, handletextpad=0.35)
    S.panel_label(axf, 'f')
    handles = h1 + [Line2D([], [], ls='none', marker=S.CLOSURES[m][2], mec=S.CLOSURES[m][1], mfc=S.CLOSURES[m][1], ms=4, mew=0.8, label=S.CLOSURES[m][0])
                    for m in ('REL-CONST', 'REL-CONV', 'REL', 'ALG', 'EDD-PRT', 'EDD')]
    handles += [Line2D([], [], color=S.CLOSURES['REL-CONV'][1], ls='--', lw=0.7, label='(c, d) tolerance recorded beforehand,\n' r'rate profiles $r_0(y)$ only'),
                Line2D([], [], ls='none', marker='o', mec=S.INK2, mfc=S.INK2, ms=4, label=r'(c$-$e) $Re_\tau=180$, filled'),
                Line2D([], [], ls='none', marker='o', mec=S.INK2, mfc='white', ms=4, label=r'(c$-$e) $Re_\tau=395$, open')]
    fig.legend(handles=handles, loc='outside upper center', ncol=3, handletextpad=0.3, columnspacing=1.0)
    statement = ('Conduction with the DNS mean velocity and no turbulent flux leaves the 3% band of the DNS wall-heat-flux amplitude '
                 'only on the sampled waves of about 4500 wall units and more; in phase this conduction solution leads the DNS by 3-7 '
                 'degrees at 1100-2500 wall units, where the coupled turbulent closures are within 2 degrees; at shorter waves all '
                 'departures are at most about 2 degrees, all but two of 108 beyond the DNS sampling half-width of their run; the '
                 'interior streamwise flux tells the closures apart.')
    S.save(fig, 'fig08_wall_heat_flux', S.PAGE, sources=['wall_flux_phase.json', 'wall_heat_flux.json', 'wall_heat_flux_strip_gaussian.npz', 'short_run_validation.json'],
           statement=statement)


if __name__ == '__main__':
    main()
