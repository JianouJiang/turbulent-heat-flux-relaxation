"""Check the calibration, target-coordinate and validation choices in the channel study.

Only reads archived runs, profiles and printed number definitions. The alternative
inputs deliberately use the same velocity statistics, heating and error metric.
"""
import ast
import hashlib
import inspect
import json
import re
from unittest.mock import patch

import numpy as np
from figures.fig02_data import reference_profiles

import closure_classes as a4
import prediction_baselines as baselines
import rate_laws_and_prediction as targets
import channel_moments as C
import public_databases as databases
from equation_replay import ATOL, RTOL, EQUATION, prescription

OUT = C.OUT/'calibration_validation.json'


def close(left, right):
    np.testing.assert_allclose(left, right, rtol=RTOL, atol=ATOL)


def paired_calibration():
    run = C.realization(2)
    field = run.cases(keys=['wall_ref'])['wall_ref']
    flux, stress = field['q'][1].real, field['R'][1, 1]
    mask = run.band() > 0
    fits = []
    for scale in (1, 2):
        scaled = dict(field, T=scale*field['T'])
        gradient = C.gradient(scaled['T'].real, run.y)
        with np.errstate(divide='ignore', invalid='ignore'):
            c = np.nan_to_num(-flux / (stress * gradient))
            alpha = np.maximum(0., np.nan_to_num(-flux / gradient))
        calibration = a4.Calibration(run, scaled)
        close(c, calibration.C)
        close(alpha, calibration.alpha_t)
        fits.append((c[mask], alpha[mask]))
    result = dict(case='R2 wall_ref', cells=int(mask.sum()), inputs=['wall-normal flux', 'mean temperature gradient'])
    for i, name in enumerate(('gradient_diffusion', 'eddy_diffusivity')):
        original, doubled = fits[0][i], fits[1][i]
        assert np.all(np.abs(original) > ATOL)
        close(doubled, original/2)
        # A flux-only prescription would predict the original profile after this intervention.
        assert np.all(~np.isclose(doubled, original, rtol=RTOL, atol=ATOL))
        result[name] = dict(ratio_range=[min(doubled/original), max(doubled/original)])
    return result


def uniform_gradient(flow, ctheta, prt):
    heat = targets.total_flux(flow)
    nut = targets.eddy_viscosity(flow)
    shear_factor = -ctheta * flow['k'] * flow['uv'] / flow['eps']
    stored = targets.predict(flow, None, 'PRT')
    scores = {}
    for name, diffusivity in [('constant_Prt', nut/prt),
                              ('gradient_diffusion_both_components', ctheta*flow['k']*flow['vv']/flow['eps'])]:
        grad = C.PR * heat / (1 + C.PR*diffusivity)
        qy = -diffusivity * grad
        qx = shear_factor * grad
        slopes = np.r_[C.PR, grad]
        temp = np.cumsum((slopes[1:]+slopes[:-1])*np.diff(np.r_[0, flow['y']])/2)
        close(grad / C.PR - qy, heat)
        if name == 'constant_Prt':
            for computed, archived in zip((temp, qx, qy), stored):
                close(computed, archived)
        scores[name] = float(qx.max()/flow['qx'].max())
    saved = json.loads((C.OUT/'rate_laws_and_prediction.json').read_text())['prediction']['table']['K395|PRT']['qx_peak']
    close(scores['constant_Prt'], 1+saved)
    assert not np.isclose(*scores.values(), rtol=RTOL, atol=ATOL)
    return scores


def source_selector(function):
    """Recover the actual indexing expression in the producer for a row-by-row comparison."""
    tree = ast.parse(inspect.getsource(function))
    selectors = [expr for expr in ast.walk(tree) if isinstance(expr, ast.Compare)
                 and isinstance(expr.ops[0], ast.LtE) and "d['re']" in ast.unparse(expr)]
    expr, = selectors
    return compile(ast.Expression(expr), inspect.getsourcefile(function), 'eval')


def uniform_coordinates(equation, table, values, shear_floor):
    # Table IV specifies the wall-distance threshold for the cap and the model switch.
    assert r'$d=h-|y|$ the wall distance' in table
    key, = re.findall(r'd/h\\le\\(n[A-Za-z]+)', table)
    cutoff = float(values[key])
    cap_selector = source_selector(targets.eddy_viscosity)
    switch_selector = source_selector(targets.predict)
    params = prescription(equation, values)
    saved = json.loads((C.OUT/'rate_laws_and_prediction.json').read_text())['prediction']
    sigma = saved['calibrations']['present180']['sigma']
    cal = targets.calibration_from(targets.own_dns()['F1_A'], sigma=sigma)
    all_targets = databases.load_all()
    rows = {}
    for name, flow in all_targets.items():
        y, re_tau = flow['y'], flow['re']
        centered_over_h = y/re_tau - 1.
        distance_over_h = 1. - abs(centered_over_h)
        mask = distance_over_h <= cutoff
        for code in (cap_selector, switch_selector):
            actual = eval(code, {'__builtins__': {}}, {'d': flow, 'y': y})
            np.testing.assert_array_equal(np.flatnonzero(mask), np.flatnonzero(actual))
        shear = np.gradient(flow['U'], y)
        raw = np.maximum(0., -flow['uv']/np.maximum(shear, shear_floor))
        cap = float(raw[mask].max())
        close(np.minimum(raw, cap), targets.eddy_viscosity(flow))
        computed = baselines.predict_const(flow, params[0], params[1], params[2:])
        scores = targets.score(flow, *computed)
        budget_scores = targets.score(flow, *targets.predict(flow, cal, 'BUDGET'))
        for key in ('nusselt_error', 'qx_peak'):
            close(budget_scores[key], saved['table'][name+'|present180|BUDGET'][key])
        rows[name] = dict(actual_Re_tau=float(re_tau), selected=int(mask.sum()), all_rows=int(mask.size),
                          wall_distance_indices=np.flatnonzero(mask).tolist(), cap=cap,
                          nusselt_error=scores['nusselt_error'], qx_peak=scores['qx_peak'])
        if name == 'R4000':
            wrong = centered_over_h <= cutoff
            assert mask.sum() < wrong.sum()
            wrong_cap = float(raw[wrong].max())
            with patch.object(targets, 'eddy_viscosity', return_value=np.minimum(raw, wrong_cap)):
                rival = baselines.predict_const(flow, params[0], params[1], params[2:])
            wrong_scores = targets.score(flow, *rival)
            assert not np.isclose(scores['nusselt_error'], wrong_scores['nusselt_error'], rtol=RTOL, atol=ATOL)
            rows[name]['signed_coordinate'] = dict(selected=int(wrong.sum()), cap=wrong_cap,
                                                   nusselt_error=wrong_scores['nusselt_error'],
                                                   max_abs_qx_difference=float(max(abs(rival[1]-computed[1]))))
    assert len(rows) == 12
    return rows


def validation():
    with np.load(C.OUT/'fig02_validation_profiles.npz') as own:
        data = {**own, **reference_profiles()}
    archive = json.loads((C.OUT/'fig02_validation_profiles.json').read_text())
    table = json.loads((C.OUT/'supplement_tables.json').read_text())['cells']
    tol = archive['tolerance_profile']
    rows = {}
    def difference(sample, reference, key, hi):
        y = data[sample+'__y']
        support = (y >= 1.) & (y <= hi)
        ref = np.interp(y[support], data[reference+'__y'], data[reference+'__'+key])
        return float(max(abs(data[sample+'__'+key][support]-ref))/max(abs(ref)))
    for sample, reference, prefix, hi, source in (
            ('p180', 'LM180', 'nSuBValab', 170., 'production_grid_vs_lee_moser'),
            ('p180', 'K180', 'nSuBValaa', 170., None),
            ('p395', 'MKM395', 'nSuBValaf', 375., 're395_vs_moser1999'),
            ('p395', 'K395', 'nSuBValag', .95*395, None)):
        errors = {}
        for key in ('U', 'uu', 'vv', 'ww', 'uv'):
            errors[key] = difference(sample, reference, key, hi)
            close(errors[key]*100, table[prefix+key.capitalize()]['value'])
            if source:
                close(errors[key], archive['checks'][source][key])
        misses = [k for k, error in errors.items() if error > tol]
        if source:
            assert misses == ['uu', 'ww'], (sample, reference, misses)
        else:
            assert 'vv' in misses
        rows[sample+'/'+reference] = dict(differences=errors, above_tolerance=misses)
    for sample, ref, hi, source in [('p180','K180',170.,'re180_scalar_vs_kawamura'),
                 *[(s,'K395',.95*395,'re395_'+key+'_vs_kawamura') for s, key in (
                     ('p395','mean'),('last395','last_block'),('fit395','fit'),
                     ('late395','late_17_32'),('late2395','late_25_32'))]]:
        errors = {k:difference(sample, ref, k, hi) for k in ('T','qx','qy')}
        for key, value in errors.items():
            close(value, archive['checks'][source][key])
        rows[sample+'/'+ref+' scalar'] = dict(differences=errors, above_tolerance=[k for k,v in errors.items() if v>tol])
    assert rows['p180/K180 scalar']['above_tolerance']==rows['fit395/K395 scalar']['above_tolerance']==['qx']
    return dict(metric='max abs(profile - interpolated reference) / max abs(interpolated reference)',
                tolerance=tol, samples=rows)


def main():
    equation = EQUATION.read_text()
    table = (C.ROOT/'src/tables/tab_closuredefs.tex').read_text()
    entries = json.loads((C.OUT/'numbers.json').read_text())['entries']
    values = {name: value['text'] for name, value in entries.items()}
    row = dict(line.split(' & ',1) for line in table.splitlines() if ' & ' in line)
    for name in ('gradient diffusion, calibrated','eddy diffusivity, calibrated'):
        assert "$q_y$ and $T'$ of the paired uniform member" in row[name].split(' & ')[2]
    assert r"$Pr_t=\nCsPrtConst$ for $T$, $T'$ and $q_y$, then gradient diffusion for $q_x$" in table
    report = dict(paired=paired_calibration(),
                  K395=uniform_gradient(databases.load_all()['K395'], float(values['nCsCthetaPub']), float(values['nCsPrtConst'])),
                  uniform=uniform_coordinates(equation, table, values, entries['nUniformShearFloor']['value']), validation=validation())
    OUT.write_text(json.dumps(report, indent=1)+'\n')
    print('Two fitted profiles, K395 alternate gradient, both cutoff masks and 12 uniform targets, four velocity references and six scalar samples')
    print('K395 peak ratios', report['K395'])
    row = report['uniform']['R4000']
    print('R4000', {key:v for key,v in row.items() if key!='wall_distance_indices'})
    print('velocity vv differences (%)', {k:100*v['differences']['vv'] for k,v in report['validation']['samples'].items() if 'vv' in v['differences']})
    print('result', OUT, hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
