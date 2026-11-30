"""Compare the fitted quadratic coefficient with numerical readings of Fig. 8 of Abe and Suga (2001), and assess gradient diffusion on uniform-heating controls and independent DNS. The sampled plot columns and their calibration are supplied in data/. An optional --source-pdf repeats the digitization from a reader-provided copy."""
from pathlib import Path
import hashlib
import inspect
import json
import subprocess
import sys
import tempfile

import numpy as np

import channel_moments as C

HERE = Path(__file__).resolve().parent
NODE = HERE.parent
RESULTS_DIR = C.OUT
READINGS = NODE / 'data' / 'abe_suga_2001_fig8.json'
PAPER_SHA = 'ca15012bee2cfc5e90499fd984bc49f9d0904385b16bfbc2ddc0a037daa3741f'
DPI = 300
XMAX, CMAX = 0.6, 2.0          # frame corners of Fig. 8: y/delta 0 to 0.6, C_theta 0 to 2
RE_CASE2 = 180.0               # Table 1 of the paper, case 2


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def runs(mask):
    """[(start, end)] of consecutive True entries."""
    out, start = [], None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        if not v and start is not None:
            out.append((start, i - 1)); start = None
    if start is not None:
        out.append((start, len(mask) - 1))
    return out


def digitize(paper):
    from PIL import Image
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(['pdftoppm', '-f', '6', '-l', '6', '-r', str(DPI), '-gray', '-png', str(paper), f'{tmp}/p'], check=True)
        png = sorted(Path(tmp).glob('p*.png'))[0]
        a = np.array(Image.open(png).convert('L'))
    H, W = a.shape
    dark = a < 128
    region = dark[: H // 3, : W // 2]                                  # Fig. 8 is the upper-left figure of page 6
    hrows = [r for r in range(region.shape[0]) if region[r].sum() > 500]
    vcols = [c for c in range(region.shape[1]) if region[:, c].sum() > 250]
    top_r = [r for r in hrows if r < hrows[0] + 10]; bot_r = [r for r in hrows if r > hrows[-1] - 10]
    lef_c = [c for c in vcols if c < vcols[0] + 10]; rig_c = [c for c in vcols if c > vcols[-1] - 10]
    y_top, y_bot = float(np.mean(top_r)), float(np.mean(bot_r))
    x_lef, x_rig = float(np.mean(lef_c)), float(np.mean(rig_c))
    frame = dict(top=y_top, bottom=y_bot, left=x_lef, right=x_rig, line_rows=[top_r, bot_r], line_cols=[lef_c, rig_c])
    # ticks of the abscissa: short dark vertical segments just above the bottom line, inside the frame
    band = dark[int(max(bot_r)) - 30:int(min(bot_r)) - 3, int(max(lef_c)) + 3:int(min(rig_c)) - 2]
    tick_cols = [c for c in range(band.shape[1]) if band[:, c].sum() >= 6]
    ticks = [int(max(lef_c)) + 3 + 0.5 * (s + e) for s, e in runs(np.isin(np.arange(band.shape[1]), tick_cols))]
    tick_x = [(t - x_lef) / (x_rig - x_lef) * XMAX for t in ticks]
    to_x = lambda c: (c - x_lef) / (x_rig - x_lef) * XMAX
    to_c = lambda r: (y_bot - r) / (y_bot - y_top) * CMAX
    # curves: dark pixels inside the frame, 20 px clear of the left and right frame lines (their inward ticks) and 25 px
    # clear of the bottom ticks; the legend and the label 'Case 2, Quadratic form' sit above C_theta = 1.3 for
    # y/delta > 0.06, where no curve is drawn
    c0, c1 = int(max(lef_c)) + 20, int(min(rig_c)) - 20
    r0, r1 = int(max(top_r)) + 5, int(min(bot_r)) - 25
    u, v, merged = {}, {}, []
    last_u = last_v = None
    for c in range(c0, c1 + 1):
        x = to_x(c)
        col = dark[r0:r1 + 1, c].copy()
        if x > 0.06:
            col[: max(0, int(y_bot - 1.3 / CMAX * (y_bot - y_top)) - r0)] = False
        segs = [(r0 + s, r0 + e) for s, e in runs(col) if e - s <= 14]      # a curve is at most a few px thick
        if not segs:
            continue
        cent = [0.5 * (s + e) for s, e in segs]
        if len(cent) >= 2:
            cu, cv = min(cent), max(cent)                                # upper line: <u theta>; lower: <v theta>
            u[x], v[x] = to_c(cu), to_c(cv); last_u, last_v = cu, cv
        else:
            cc = cent[0]
            if last_u is None or (last_v is not None and abs(last_u - last_v) < 8):
                u[x] = v[x] = to_c(cc); merged.append(x); last_u = last_v = cc
            elif abs(cc - last_u) <= abs(cc - last_v):
                u[x] = to_c(cc); last_u = cc
            else:
                v[x] = to_c(cc); last_v = cc
    return dict(frame=frame, tick_y_over_delta=tick_x, u=u, v=v, merged_until=max(merged) if merged else None,
                pixel=dict(y_over_delta=XMAX / (x_rig - x_lef), C_theta=CMAX / (y_bot - y_top)))


def window(curve, lo, hi):
    xs = [x for x in curve if lo <= x <= hi]
    if not xs:
        return None
    vals = [curve[x] for x in xs]
    i, j = int(np.argmin(vals)), int(np.argmax(vals))
    return dict(min=float(vals[i]), at_min=float(xs[i]), max=float(vals[j]), at_max=float(xs[j]), n_columns=len(xs),
                first_column=float(min(xs)), last_column=float(max(xs)))


def main(paper=None):
    a10 = json.loads((RESULTS_DIR / 'quadratic_form.json').read_text())
    a10b = json.loads((RESULTS_DIR / 'quadratic_form_closure_classes.json').read_text())
    a67 = json.loads((RESULTS_DIR / 'rate_laws_and_prediction.json').read_text())['prediction']['table']
    ours = dict(fit_both_components_5_60={tag: a10['runs'][tag]['coefficient'] for tag in ('long_waves', 're_tau_395', 're_tau_395_blocks_1_16')},
                fit_streamwise_only={tag: a10['runs'][tag]['coefficient_x_only'] for tag in ('long_waves', 're_tau_395')},
                fit_wall_normal_only={tag: a10['runs'][tag]['coefficient_y_only'] for tag in ('long_waves', 're_tau_395')})
    ours['kh2_per_realization'] = {r: v['coefficient'] for r, v in a10b['coefficients'].items()}   # R2-R6 drawn at kh = 2; R1 not scored
    k180 = a10['databases']['databases']['K180']
    ours['pointwise_K180'] = dict(source=k180.get('source'), Re_tau=k180.get('Re_tau'), from_streamwise=k180['from_streamwise'],
                                  from_wall_normal=k180['from_wall_normal'])
    rec = dict(paper='Abe & Suga (2001), Int. J. Heat Fluid Flow 22, 19-29, doi:10.1016/S0142-727X(00)00062-X', figure='Fig. 8, p. 24',
               case='case 2 of Table 1: LES, Re_tau = 180, Pr = 0.71, fixed walls, uniform internal source (Q_in = 1)',
               readings='data/abe_suga_2001_fig8.json', source_pdf_sha256=PAPER_SHA)
    if paper:
        if sha(paper) != PAPER_SHA:
            raise ValueError("Source PDF differs from the edition used for digitization")
        d = digitize(paper)
    else:
        d = json.loads(READINGS.read_text())
        for component in ('u', 'v'):
            d[component] = dict(d[component])
    band = (5.0 / RE_CASE2, 60.0 / RE_CASE2)                 # our fitting band 5 <= y+ <= 60 in their units
    fit_window = f'{band[0]:.4f} <= y/delta <= {band[1]:.4f} (5 <= y+ <= 60 at Re_tau = 180)'
    wins = {'0.05 <= y/delta <= 0.6 (beyond the near-wall rise)': (0.05, 0.6),
            fit_window: band,
            '0.2 <= y/delta <= 0.6': (0.2, 0.6)}
    digit = {lab: dict(from_u_theta=window(d['u'], lo, hi), from_v_theta=window(d['v'], lo, hi)) for lab, (lo, hi) in wins.items()}
    rec.update(digitized=digit, frame=d['frame'], pixel_resolution=d['pixel'], abscissa_ticks=d['tick_y_over_delta'],
               ticks_on_tenths=bool(len(d['tick_y_over_delta']) >= 2 and max(abs(t - round(t, 1)) for t in d['tick_y_over_delta']) < 0.005),
               curves_merge_up_to_y_over_delta=d['merged_until'],
               first_digitized_y_over_delta=min(d['u']) if d['u'] else None,
               near_wall_note='closer to the wall the lines are nearly vertical (the coefficient rises steeply toward the '
                              'top of the plotted range, 2) and are not digitized; the windows start at the first digitized column',
               sampled=dict(u={f'{x:.3f}': round(c, 3) for x, c in sorted(d['u'].items())[::20]},
                            v={f'{x:.3f}': round(c, 3) for x, c in sorted(d['v'].items())[::20]}))
    w = digit[fit_window]
    rec['comparison_window'] = fit_window
    rec['sampled_y_plus'] = {
        component: [RE_CASE2 * values['first_column'], RE_CASE2 * values['last_column']]
        for component, values in w.items()
    }
    lo = min(w['from_u_theta']['min'], w['from_v_theta']['min']); hi = max(w['from_u_theta']['max'], w['from_v_theta']['max'])
    verdict = {}
    for tag, cval in ours['fit_both_components_5_60'].items():
        pos = (cval - lo) / (hi - lo)
        verdict[tag] = dict(coefficient=cval, window=fit_window, digitized_range=[lo, hi], position_in_range=pos,
                            where='below the range' if cval < lo else ('above the range' if cval > hi else
                                  ('lower third of the range' if pos < 1 / 3 else ('middle third' if pos < 2 / 3 else 'upper third'))),
                            component_ranges={k: [v['min'], v['max']] for k, v in w.items()})
    rec['comparison'] = verdict
    # ---- gradient diffusion
    import closure_classes as CLASSES
    import rate_laws_and_prediction as PRED
    s4, s6 = inspect.getsource(CLASSES.predict), inspect.getsource(PRED.predict)
    form_a4 = "0.3 * 0.5 * np.trace(R, axis1=0, axis2=1) / eps" in s4 and "-Cc * (R[0, 0] * 1j * k * T + R[0, 1] * Tp)" in s4
    form_a6 = "Fx = -0.3 * d['k'] / d['eps'] * d['uv'] * dT" in s6
    peaks = {n.split('|')[0]: 1.0 + v['qx_peak'] for n, v in a67.items() if n.endswith('|PRT')}
    ctrl = {tag: a10['runs'][tag]['uniform_control']['GGDH-PUB']['amplitude_x'] for tag in ('long_waves', 're_tau_395')}
    ggdh = dict(record='The form <u_i theta> = -C_theta (k/eps) <u_i u_j> dT/dx_j cited to Daly & Harlow '
                       '(1970) ; 0.3 is 1/c_1theta with c_1theta = 3.2 from Launder (1975, eq. 2.16)',
                coded_form_matches=dict(a4_GGDH_PUB=form_a4, a6_PRT_streamwise=form_a6),
                coded_constant=0.3, launder_c1theta=3.2, one_over_c1theta=1.0 / 3.2, coded_minus_record=0.3 - 1.0 / 3.2,
                streamwise_peak_over_dns_twelve_targets=dict(min=min(peaks.values()), max=max(peaks.values()), argmin=min(peaks, key=peaks.get),
                                                             argmax=max(peaks, key=peaks.get), n=len(peaks)),
                streamwise_band_amplitude_uniform_control=ctrl,
                fig7_coefficients=dict(wall_normal_approx=0.3, outside_near_wall_y_over_delta=0.1,
                                       streamwise_to_wall_normal_greater_than=3),
                abe_suga_statement='section 3.2, beside Fig. 7: with tau_theta = k/eps, C_theta of Eq. (15) is about 0.3 for <v theta> '
                                   '(except y/delta < 0.1) and more than three times as large for <u theta> (section 3.2)',
                consistent=bool(max(peaks.values()) < 1.0 / 3.0 + 0.02 and max(ctrl.values()) < 0.5))
    out = dict(definition=__doc__, quadratic_form=dict(ours=ours, published=rec), gradient_diffusion=ggdh,
               inputs={f: sha(RESULTS_DIR / f) for f in ('quadratic_form.json', 'quadratic_form_closure_classes.json', 'rate_laws_and_prediction.json')})
    C.OUT.mkdir(parents=True, exist_ok=True)
    (C.OUT / 'published_closures.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
    L = ['# Consistency check of the published closures (readings from the published figure)', '',
         '## Quadratic form: our fitted coefficient against Fig. 8 of Abe and Suga (2001), case 2 (Re_tau = 180, Pr = 0.71)', '',
         'What is compared. OURS: one coefficient C per run, fitted by least squares to both flux components of the '
         'uniform-heat-flux scalar over 5 <= y+ <= 60 (quadratic_form.json, runs/<run>/coefficient); and, like for like '
         'with their figure, the pointwise coefficient from each flux component separately on Kawamura\'s DNS at Re_tau = 180, '
         'Pr = 0.71 (quadratic_form.json, databases/K180). THEIRS: the pointwise coefficient of their Eq. (19) with '
         'tau_theta = k/eps deduced from <u theta> and from <v theta> in their Fig. 8 (p. 24) for their case 2 (LES, uniform '
         'internal source), digitized from the published plot over the windows below; a reading of a plot, not printed values. '
         'Same basis and normalisation (src/quadratic_form.py, basis).', '']
    L += ['| Nominal window | <u theta>, accepted columns (min-max) | <v theta>, accepted columns (min-max) |', '|---|---|---|']
    for lab, wv in rec['digitized'].items():
        L.append(f"| {lab} | {wv['from_u_theta']['min']:.2f}-{wv['from_u_theta']['max']:.2f} | {wv['from_v_theta']['min']:.2f}-{wv['from_v_theta']['max']:.2f} |")
    L += ['', f"Abscissa ticks found at y/delta = {', '.join(f'{t:.3f}' for t in rec['abscissa_ticks'])} (on tenths of the axis: {rec['ticks_on_tenths']}); first digitized column y/delta = {rec['first_digitized_y_over_delta']:.3f}; "
          f"a common reading is assigned where the curves merge, at some columns out to y/delta = {rec['curves_merge_up_to_y_over_delta']:.3f}.", '']
    for component, (first, last) in rec['sampled_y_plus'].items():
        L.append(f"- {component}, sampled in the DNS fitting band: first and last accepted columns at y+ = {first:.4f}, {last:.4f}.")
    L += ['The plotted coefficient rises steeply wallward of those columns within the fitting band.',
          f"All comparisons below use the accepted columns in {rec['comparison_window']}.", '']
    for tag, vv in rec['comparison'].items():
        L.append(f"- {tag}: C = {vv['coefficient']:.4f}: {vv['where']} {vv['digitized_range'][0]:.2f}-{vv['digitized_range'][1]:.2f} "
                 f"(position {vv['position_in_range']:.2f}); <v theta> values {vv['component_ranges']['from_v_theta'][0]:.2f}-{vv['component_ranges']['from_v_theta'][1]:.2f}")
    pk = ours['pointwise_K180']
    L += ['', f"Pointwise coefficient on Kawamura's DNS, Re_tau = {pk['Re_tau']:.0f} (y+: from <u theta> / from <v theta>): "
          + '; '.join(f"{y}: {pk['from_streamwise'][y]:.2f} / {pk['from_wall_normal'][y]:.2f}" for y in pk['from_streamwise'])
          + '. The second row gives the accepted plot readings inside the DNS fitting interval.']
    g = ggdh['streamwise_peak_over_dns_twelve_targets']
    fig7 = ggdh['fig7_coefficients']
    L += ['', '## Gradient diffusion', '',
          f"The two coded branches implement the Daly–Harlow form ({ggdh['coded_form_matches']}). "
          f"The reciprocal of Launder’s c_1theta = {ggdh['launder_c1theta']} is {ggdh['one_over_c1theta']:.4f}, "
          f"which rounds to the implemented {ggdh['coded_constant']}.",
          f"Abe and Suga’s Fig. 7 gives a wall-normal coefficient near {fig7['wall_normal_approx']} "
          f"for y/delta >= {fig7['outside_near_wall_y_over_delta']}, and a streamwise coefficient more than "
          f"{fig7['streamwise_to_wall_normal_greater_than']} times as large.",
          f"Our streamwise peak divided by DNS ranges from {g['min']:.3f} to {g['max']:.3f} on {g['n']} uniformly "
          "heated targets. Our uniform-control band amplitude ratios are "
          + ', '.join(f'{k} {v:.3f}' for k, v in ctrl.items()) + '.']
    (C.OUT / 'published_closures.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    sys.path.insert(0, str(HERE))
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pdf", type=Path, help="digitize a local copy of the cited article")
    main(parser.parse_args().source_pdf)
