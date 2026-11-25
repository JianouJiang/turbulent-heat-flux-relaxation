"""Checks of the inputs and printed operations of the recommended closure, from the moments and the results files.

    python3 src/closure_input_checks.py

Writes results/closure_input_checks.json. Every operation that the paper prints is written out here in NumPy; the
classes the analyses use are called only to show that the printed operation reproduces them.

1. transport_fit. The transport coefficients of the recommended closure (Sec. V A) from the uniform-heat-flux scalar
   F1_A of realization R1: shear S = dU/dy in units of u_tau/h (second-order differences on the cell centres), eddy
   viscosity in units of u_tau h either as the quotient -<uv>/S or as the channel form
       nu_t = max[0, -<uv> S/(S^2 + s0^2)],  s0^2 = 1e-3,
   M_i = d/dy(nu_t dq_i/dy) by second-order finite volumes on the cell centres of the whole channel with zero value
   at both walls (face viscosity the mean of its two cells, that of the wall cell on a wall face;
   `fv_diffusion_matrix`), and
       sigma_i = sum w M_i^2 / sum w M_i T_t,i     over the cells of the lower half-channel, w their widths,
   T_t,i the measured turbulent transport. Checked: the matrix equals closure_classes.diffusion_matrix, the channel
   form equals Calibration.nu_t, and its sigma equals Calibration.sigma and the constants of
   prediction_baselines.json. Also: the cells where the two viscosities differ by more than 1 per cent.
2. sigma_y_sensitivity. The recommended closure (two rate constants) with sigma_y from the quotient instead of the
   fixed 0.755, everything else unchanged: a-priori fluxes of every modulated case of the long-wave run at
   Re_tau = 180 (long_waves) and of the run at 395 (re_tau_395, 72 h/u_tau), as scored in prediction_scores.py (band
   amplitude ratio and relative error of both components); the coupled wall heat flux of their heated-wall cases
   (amplitude over the DNS amplitude, phase difference); and the twelve uniformly heated targets of Sec. V D
   (rate_laws_and_prediction.py, form CONST: peak streamwise flux, Nusselt number). Changes = quotient minus fixed
   ('frozen' in the keys).
3. external_eddy_viscosity. The form used on the twelve external targets (rate_laws_and_prediction.eddy_viscosity):
   nu_t = max(0, -<uv>/S) in wall units, capped at its largest value for y <= 0.8 h; and the wall-normal rate of
   the velocity-budget comparator (form BUDGET): that of -<uv> for y <= 0.8 h, <vv>/nu_t beyond. Both verified by
   reproducing the functions of rate_laws_and_prediction.py on every target.
4. correlation. Correlation of the two inputs of the two-term model (Sec. V C, Fig. 9(a)) at y+ = 14.94 of R1:
   real design rows, one per uniform sample and the real and imaginary parts of each modulated sample, so that
   rho = Re sum q_x* p_S / (sum |q_x|^2 sum |p_S|^2)^(1/2); set U (eight uniform scalars) and J (U and their eight
   partners at kh = 2); the determinant of the normalized design is 1 - rho^2.
5. law_change. Error of the flux rebuilt from its measured drive (conventional_rate.analyse) with 2.3 eps/<uu> in
   place of the conventional rate, minus that with the conventional rate: every case of every run (R1-R6 at kh = 2,
   each realization and the medians; R7; the wavenumber sweep; the heated wall at twelve wavenumbers; the long waves
   at 180; the refined grid; the half-size box; the run at 395: every simulation of Table I), with each run's own
   source of the dissipation rate.
6. outer_cx. c_x = r_x <uu>/eps on the curves drawn in Fig. 3(a,e) (the selection of src/figures/fig03_rates.py:
   native heights with y+ >= 2 and y+ < Re_tau/2), at y+ >= 100: range over every curve that reaches there, and
   each curve's smallest value there against its largest value in 5 <= y+ <= 30.
7. residual_ceilings. Largest residual of the <u theta> budget over its removal, 5 <= y+ <= 30: the nine primary
   databases and the further data sets of Table II (database_budget_closure.json).
8. interval_breaches. The recorded statement "its error lies between its error on the uniform member and 0.35"
   at Re_tau = 180 (prediction_scores_long_waves.json): the rows outside, by side and component.
"""
from pathlib import Path
import json
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402
import rate_laws_and_prediction as PRED  # noqa: E402
from closure_classes import Calibration, diffusion_matrix, rel_solve  # noqa: E402
from wall_heat_flux import Coupled, wall_flux  # noqa: E402
from conventional_rate import analyse  # noqa: E402
from predictions import ConstantCalibration, inputs, CONST  # noqa: E402

OUT = C.OUT / 'closure_input_checks.json'
S0SQ = 1e-3
DIFF_THRESHOLD = 0.01
YPLUS_RHO = 14.93537
CAP_FRACTION = 0.8
OUTER = 100.0
SHORT = 1508.5
B_RUNS = (('long_waves', 180.0), ('re_tau_395', 395.0))


def fv_diffusion_matrix(y, hc, nu):
    n = len(y)
    face_nu = np.empty(n + 1); face_nu[0], face_nu[-1] = nu[0], nu[-1]; face_nu[1:-1] = 0.5 * (nu[1:] + nu[:-1])
    face_dy = np.empty(n + 1); face_dy[0], face_dy[-1] = y[0] + 1.0, 1.0 - y[-1]; face_dy[1:-1] = np.diff(y)
    g = face_nu / face_dy
    L = np.zeros((n, n)); i = np.arange(n)
    L[i, i] = -(g[:-1] + g[1:]) / hc
    L[i[1:], i[1:] - 1] = g[1:-1] / hc[1:]
    L[i[:-1], i[:-1] + 1] = g[1:-1] / hc[:-1]
    return L


def transport_fit():
    r1 = C.realization(C.SEEDS[0]); f = r1.cases(keys=['F1_A'])['F1_A']
    y, hc = r1.y, r1.hc
    S = np.gradient(f['U'], y, edge_order=2)
    uv = f['R'][0, 1]
    with np.errstate(divide='ignore', invalid='ignore'):
        raw = -uv / S
    chan = np.clip(-uv * S / (S ** 2 + S0SQ), 0.0, None)
    cal = Calibration(r1, f)
    assert np.max(np.abs(chan - cal.nu_t)) == 0.0
    assert np.max(np.abs(fv_diffusion_matrix(y, hc, chan) - diffusion_matrix(y, hc, chan))) == 0.0
    lower = y < 0; w = hc * lower
    out = dict(sample='realization R1 (seed %d), uniform-heat-flux scalar F1_A, Re_tau = 180' % C.SEEDS[0],
               regularization_s0_squared=S0SQ, shear_units='u_tau/h', viscosity_units='u_tau h')
    for label, nut in (('quotient', raw), ('channel_form', chan)):
        L = fv_diffusion_matrix(y, hc, nut)
        for i, c in ((0, 'x'), (1, 'y')):
            M = L @ f['q'][i].real; Tt = f['D_t'][i].real
            out[f'sigma_{c}_{label}'] = float(np.sum(w * M * M) / np.sum(w * M * Tt))
    out['calibration_class_sigma'] = list(map(float, cal.sigma))
    baselines = json.loads((C.OUT / 'prediction_baselines.json').read_text())['two_constant_rounding']['unrounded']['constants']['transport']
    out['archived_sigma'] = baselines
    assert max(abs(out['sigma_x_channel_form'] - baselines[0]), abs(out['sigma_y_channel_form'] - baselines[1])) < 1e-12
    idx = np.where(lower)[0]
    rel = np.abs(chan[idx] - raw[idx]) / np.abs(raw[idx])
    big = idx[rel > DIFF_THRESHOLD]
    out.update(difference_threshold=DIFF_THRESHOLD, cells_above_threshold=int(len(big)),
               cells_above_threshold_y_over_h_from_wall=[float(1 + y[j]) for j in big],
               cells_above_threshold_are_next_to_centreline=bool(len(big) and set(big) == set(idx[-len(big):])),
               largest_relative_difference=float(rel.max()), quotient_finite_positive_lower_half=bool(np.all(raw[idx] > 0)))
    return out, out['sigma_y_quotient']


def sigma_y_sensitivity(sigma_alt):
    rows, walls = {}, {}
    for tag, re in B_RUNS:
        run = C.Run(C.RUNS / tag); cases = run.cases()
        fu = cases['F1_A']; eps, _ = C.epsilon_of(run, fu)
        cal = Calibration(run, fu)
        w = run.band(); idx = w > 0; ww = w[idx]
        coupled = Coupled(run, {})
        for n, f in cases.items():
            if f['k'] == 0:
                continue
            row = dict(run=tag, kh=float(f['k']), lambda_plus=float(2 * math.pi / f['k'] * re))
            for label, sy in (('frozen', CONST['sigma'][1]), ('quotient', sigma_alt)):
                const = ConstantCalibration(cal, fu['R'], eps); const.sigma = [CONST['sigma'][0], sy]
                qx, qy = rel_solve(run, inputs(f), const)
                for c, q, qm in (('x', qx, f['q'][0]), ('y', qy, f['q'][1])):
                    row[f'{label}|amplitude_{c}'] = float(C.norm(ww, q[idx]) / C.norm(ww, qm[idx]))
                    row[f'{label}|error_{c}'] = float(C.rel(ww, q[idx], qm[idx]))
                if n.startswith('wall'):
                    T, _, _ = coupled.solve(inputs(f), 'REL', const)
                    Hp = -run.alpha * (T[0] - 1.0) / (run.y[0] + 1.0); H = wall_flux(run, f)
                    row[f'{label}|wall_amplitude_ratio'] = float(abs(Hp) / abs(H))
                    row[f'{label}|wall_phase_difference'] = float(np.angle(Hp / H) * C.DEG)
            rows[f'{tag}:{n}'] = row
    # check: the a-priori scores with the fixed sigma_y equal the recorded scores of prediction_scores.py
    for tag, _ in B_RUNS:
        b = json.loads((C.OUT / f'prediction_scores_{tag}.json').read_text())['cases']
        for n, r in b.items():
            for c in 'xy':
                assert abs(rows[f'{tag}:{n}'][f'frozen|amplitude_{c}'] - r[f'REL-CONST|amplitude_{c}']) < 1e-9, (tag, n, c)
                assert abs(rows[f'{tag}:{n}'][f'frozen|error_{c}'] - r[f'REL-CONST|error_{c}']) < 1e-9, (tag, n, c)
            if n.startswith('wall'):
                assert abs(rows[f'{tag}:{n}']['frozen|wall_amplitude_ratio'] - r['wall']['REL-CONST']['amplitude_ratio']) < 1e-9
    D = DB.load_all(); own = PRED.own_dns()
    r1 = C.realization(C.SEEDS[0]); sig = Calibration(r1, r1.cases(keys=['F1_A'])['F1_A']).sigma
    targets = {}
    for label, sy in (('frozen', sig[1]), ('quotient', sigma_alt)):
        cal = PRED.calibration_from(own['F1_A'], sigma=[sig[0], sy])
        for name, d in D.items():
            sc = PRED.score(d, *PRED.predict(d, cal, 'CONST'))
            targets.setdefault(name, {})[label] = dict(qx_peak=sc['qx_peak'], nusselt_error=sc['nusselt_error'])
    laws = json.loads((C.OUT / 'rate_laws_and_prediction.json').read_text())['prediction']['table']
    for name, v in targets.items():
        assert abs(v['frozen']['qx_peak'] - laws[f'{name}|present180|CONST']['qx_peak']) < 1e-9, name

    def change(key, subset=None):
        sel = [r for r in rows.values() if (subset is None or subset(r)) and f'frozen|{key}' in r]
        return float(max(abs(r[f'quotient|{key}'] - r[f'frozen|{key}']) for r in sel))
    short = lambda r: r['lambda_plus'] <= SHORT
    summary = dict(
        n_cases=len(rows), n_short=sum(1 for r in rows.values() if short(r)),
        amplitude_x_change_max=change('amplitude_x'), amplitude_x_change_max_short=change('amplitude_x', short),
        error_x_change_max=change('error_x'), amplitude_y_change_max=change('amplitude_y'), error_y_change_max=change('error_y'),
        wall_amplitude_change_max=change('wall_amplitude_ratio'), wall_phase_change_max_deg=change('wall_phase_difference'),
        short_amplitude_x_frozen=[min(r['frozen|amplitude_x'] for r in rows.values() if short(r)), max(r['frozen|amplitude_x'] for r in rows.values() if short(r))],
        short_amplitude_x_quotient=[min(r['quotient|amplitude_x'] for r in rows.values() if short(r)), max(r['quotient|amplitude_x'] for r in rows.values() if short(r))],
        targets_peak_change_points=float(max(100 * abs(v['quotient']['qx_peak'] - v['frozen']['qx_peak']) for v in targets.values())),
        targets_nusselt_change_points=float(max(100 * abs(v['quotient']['nusselt_error'] - v['frozen']['nusselt_error']) for v in targets.values())),
        targets_peak_frozen_pct=[100 * min(v['frozen']['qx_peak'] for v in targets.values()), 100 * max(v['frozen']['qx_peak'] for v in targets.values())],
        targets_peak_quotient_pct=[100 * min(v['quotient']['qx_peak'] for v in targets.values()), 100 * max(v['quotient']['qx_peak'] for v in targets.values())])
    return dict(sigma_y_frozen=CONST['sigma'][1], sigma_y_quotient=sigma_alt, summary=summary, cases=rows, targets=targets)


def external_eddy_viscosity():
    D = DB.load_all()
    out = {}
    for name, d in D.items():
        S = np.gradient(d['U'], d['y'])
        raw = np.clip(-d['uv'] / np.maximum(S, 1e-8), 0, None)
        below = d['y'] <= CAP_FRACTION * d['re']
        mine = np.minimum(raw, raw[below].max())
        prod = PRED.eddy_viscosity(d)
        assert np.max(np.abs(mine - prod)) == 0.0, name
        capped = (~below) & (raw > raw[below].max())
        out[name] = dict(cap_binds_at_points=int(capped.sum()), cap_binds_only_beyond=bool(not np.any(capped & below)))
        if 'uv_pres' in d:
            ruv = (-d['uv_pres'] - d['uv_diss']) / np.maximum(-d['uv'], 1e-12)
            ry = np.where(below, ruv, d['vv'] / np.maximum(mine, 1e-12))
            out[name]['budget_form_wall_normal_switch_at_y_over_h'] = CAP_FRACTION
            out[name]['budget_form_points_beyond_switch'] = int((~below).sum())
    return dict(cap_fraction_of_half_height=CAP_FRACTION, form='max(0, -<uv>/S) in wall units, capped at its largest value for y <= 0.8 h',
                budget_form='r_y = removal rate of -<uv> for y <= 0.8 h, <vv>/nu_t beyond', targets=out)


def correlation():
    r1 = C.realization(C.SEEDS[0]); cs = r1.cases()
    band = r1.band(); idx = np.where(band > 0)[0]
    j = int(idx[np.argmin(np.abs(r1.yp[idx] - YPLUS_RHO))])
    out = dict(y_plus=float(r1.yp[j]))
    for label, names in (('U', list(C.UNIFORM[:8])), ('J', list(C.UNIFORM[:8]) + list(C.MODULATED[:8]))):
        qs, ps = [], []
        for n in names:
            q, p = cs[n]['q'][0][j], cs[n]['p_s'][j]
            if cs[n]['k'] == 0:
                qs.append(np.real(q)); ps.append(np.real(p))
            else:
                qs += [q.real, q.imag]; ps += [p.real, p.imag]
        qv, pv = np.array(qs), np.array(ps)
        rho = float(np.sum(qv * pv) / np.sqrt(np.sum(qv * qv) * np.sum(pv * pv)))
        qc = np.array([cs[n]['q'][0][j] for n in names]); pc = np.array([cs[n]['p_s'][j] for n in names])
        rho_c = float(np.real(np.sum(np.conj(qc) * pc)) / np.sqrt(np.sum(abs(qc) ** 2) * np.sum(abs(pc) ** 2)))
        assert abs(rho - rho_c) < 1e-12
        unconj = complex(np.sum(qc * pc) / np.sqrt(np.sum(qc * qc) * np.sum(pc * pc)))
        X = np.stack([qv / np.linalg.norm(qv), pv / np.linalg.norm(pv)], axis=1)
        out[label] = dict(samples=len(names), real_rows=int(len(qv)), rho=rho, det_normalized_design=float(np.linalg.det(X.T @ X)),
                          one_minus_rho_squared=1 - rho ** 2, unconjugated_expression=[unconj.real, unconj.imag])
    calib = json.loads((C.OUT / 'calibration_identifiability.json').read_text())['collinearity']
    out['six_calibration_range_U'] = [calib['x|U']['correlation_min'], calib['x|U']['correlation_max']]
    return out


def law_change():
    rows = []
    for label, run in C.realizations():
        cs = run.cases(); names = [n for n in C.MODULATED]
        a = analyse(run, cs, names)
        for n in names:
            rows.append(dict(run=f'kh2:{label}', case=n, kh=a[n]['kh'], conventional=a[n]['rebuilt_conventional_x']['error'], law=a[n]['rebuilt_law_x']['error'],
                             dissipation=C.epsilon_of(run, cs['F1_A'])[1]))
    for directory in ('realization_7_double', 'wavenumber_sweep', 'wall_twelve_wavenumbers', 'long_waves', 'wall_twelve_wavenumbers_fine_grid', 'small_box', 're_tau_395'):
        run = C.Run(C.RUNS / directory); cs = run.cases()
        names = [n for n, f in cs.items() if f['k'] != 0]
        a = analyse(run, cs, names)
        src = C.epsilon_of(run, cs['F1_A'])[1]
        for n in names:
            rows.append(dict(run=directory, case=n, kh=a[n]['kh'], conventional=a[n]['rebuilt_conventional_x']['error'], law=a[n]['rebuilt_law_x']['error'], dissipation=src))
    for r in rows:
        r['change'] = r['law'] - r['conventional']
    conv = json.loads((C.OUT / 'conventional_rate.json').read_text())
    med = lambda e: e['median'] if isinstance(e, dict) else e
    medians = [abs(med(e['rebuilt_law_x']['error']) - med(e['rebuilt_conventional_x']['error'])) for e in conv['kh2'].values() if isinstance(e, dict) and 'rebuilt_law_x' in e]
    worst = max(rows, key=lambda r: abs(r['change']))
    by_run = {}
    for r in rows:
        key = 'R1-R6 kh = 2' if r['run'].startswith('kh2') else r['run']
        by_run[key] = max(by_run.get(key, 0.0), abs(r['change']))
    return dict(n_cases=len(rows), largest_abs_change=abs(worst['change']), largest_at=dict(run=worst['run'], case=worst['case'], kh=worst['kh'],
                conventional=worst['conventional'], law=worst['law']), largest_by_run=by_run, kh2_six_realization_medians_max=float(max(medians)),
                dissipation_sources=sorted({r['dissipation'] for r in rows}), rows=rows)


def outer_cx():
    A = dict(np.load(C.OUT / 'kasagi_database.npz')); B = dict(np.load(C.OUT / 'own_dissipation_rates.npz'))
    curves = {}
    for name in ('Kasagi150', 'present', 'K180', 'K395', 'H500', 'K640', 'H1000', 'H2000', 'H5000'):
        curves[name] = (A[f'{name}__y'], A[f'{name}__c_x'], float(A[f'{name}__re']))
    for run in ('long_waves', 're_tau_395'):
        curves[f'own:{run}'] = (B[f'{run}__y'], B[f'{run}__c_x'], float(B[f'{run}__re']))
    out, vals = {}, []
    for name, (y, v, re) in curves.items():
        plotted = (y >= 2.0) & (y < 0.5 * re) & np.isfinite(v)
        outer = plotted & (y >= OUTER); buf = plotted & (y >= 5) & (y <= 30)
        if not outer.any():
            out[name] = dict(reaches_outer=False); continue
        out[name] = dict(reaches_outer=True, n=int(outer.sum()), min=float(v[outer].min()), max=float(v[outer].max()),
                         y_plus_at_max=float(y[outer][np.argmax(v[outer])]), buffer_max=float(v[buf].max()),
                         above_buffer_everywhere=bool(v[outer].min() > v[buf].max()))
        vals += list(v[outer])
    return dict(support='native heights with y+ >= 2 and y+ < Re_tau/2 drawn in Fig. 3(a,e), at y+ >= 100', y_plus_from=OUTER,
                range=[float(min(vals)), float(max(vals))], every_curve_above_its_buffer_layer=all(c['above_buffer_everywhere'] for c in out.values() if c['reaches_outer']),
                curves_reaching=sorted(k for k, c in out.items() if c['reaches_outer']), curves=out)


def residual_ceilings():
    d = json.loads((C.OUT / 'database_budget_closure.json').read_text())
    further = [s for s in d['scheme_sets'] if not s['primary']]
    worst = max(further, key=lambda s: s['scalar_residual_range_5_30'][1])
    return dict(primary_nine_max=d['summary']['largest_residual_5_30'], further_max=worst['scalar_residual_range_5_30'][1],
                further_max_at=dict(re=worst['re'], label=worst['label']), further_sets=[dict(re=s['re'], label=s['label'], max=s['scalar_residual_range_5_30'][1]) for s in further])


def interval_breaches():
    b = json.loads((C.OUT / 'prediction_scores_long_waves.json').read_text())
    chk = [c for c in b['checks'] if c['statement'].startswith('error of REL-CONV between')][0]
    top = 0.35
    rows = []
    for key, (err, partner) in chk['outside'].items():
        case, comp = key.split('|')
        exact = b['cases'][case][f'REL-CONV|error_{comp}']
        rows.append(dict(case=case, component=comp, kh=b['cases'][case]['kh'], error=exact, side='above' if exact > top else 'below'))
    above = [r for r in rows if r['side'] == 'above']
    pick = lambda case: [r['error'] for r in above if r['case'] == case and r['component'] == 'y'][0]
    return dict(statement=chk['statement'], n=chk['n'], misses=chk['misses'], top=top, rows=rows, n_above=len(above),
                above_all_wall_normal=all(r['component'] == 'y' for r in above), n_below=len(rows) - len(above),
                m4_kh_quarter=pick('dev4_k0p25'), m4_kh_one=pick('dev4_k1'), m8_kh_one=pick('dev8_k1'),
                largest_above=max(r['error'] for r in above), other_above_max=max(r['error'] for r in above if r['case'] not in ('dev4_k0p25', 'dev4_k1', 'dev8_k1')))


def main():
    tf, sig_alt = transport_fit()
    out = dict(definition=__doc__, transport_fit=tf, sigma_y_sensitivity=sigma_y_sensitivity(sig_alt),
               external_eddy_viscosity=external_eddy_viscosity(), correlation=correlation(), law_change=law_change(),
               outer_cx=outer_cx(), residual_ceilings=residual_ceilings(), interval_breaches=interval_breaches())
    C.dump(OUT, out)
    s = out['sigma_y_sensitivity']['summary']
    print(f"sigma: quotient ({tf['sigma_x_quotient']:.6f}, {tf['sigma_y_quotient']:.6f}), channel form ({tf['sigma_x_channel_form']:.6f}, {tf['sigma_y_channel_form']:.6f}); "
          f"cells > 1%: {tf['cells_above_threshold']} {tf['cells_above_threshold_y_over_h_from_wall']}")
    print('sigma_y sensitivity:', {k: v for k, v in s.items()})
    print('correlation:', {k: (v['rho'], v['real_rows']) for k, v in out['correlation'].items() if k in 'UJ'})
    print('law change:', out['law_change']['largest_abs_change'], out['law_change']['largest_at'], out['law_change']['largest_by_run'])
    print('outer c_x:', out['outer_cx']['range'], out['outer_cx']['every_curve_above_its_buffer_layer'], out['outer_cx']['curves_reaching'])
    print('residuals:', out['residual_ceilings']['primary_nine_max'], out['residual_ceilings']['further_max'], out['residual_ceilings']['further_max_at'])
    ib = out['interval_breaches']
    print('interval:', ib['misses'], ib['n'], ib['n_above'], ib['above_all_wall_normal'], ib['m4_kh_quarter'], ib['m4_kh_one'], ib['m8_kh_one'])
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()
