"""Recompute the drive-reconstruction bound, the two short-wave sweeps and the channel coordinates from the archived fields."""
from pathlib import Path
import json

import numpy as np
import channel_moments as common
from response_profiles import bounded, rebuild_with
from sign_and_ranking_checks import fig7_selection
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent/'numbers'))
from numbers_fig07 import RUNS

ROOT = Path(__file__).resolve().parents[1]
DATA = common.OUT


def read(name):
    return json.loads((DATA/(name + '.json')).read_text())


def measured_drive(numbers):
    name = 'dev5_k0p25'
    run_id = 'long_waves'
    scores = {}
    counts = {}
    for tag, _ in RUNS:
        cases = read('prediction_scores_' + tag)['cases']
        bulk = {k: row['rebuilt_error_x'] for k, row in cases.items() if row['family'] != 'heated wall'}
        counts[tag] = len(bulk)
        scores.update({(tag, k): error for k, error in bulk.items()})
    assert counts == {'long_waves': 22, 're_tau_395': 7}
    worst = max(scores, key=scores.get)
    assert worst == (run_id, name)
    run = common.Run(common.RUNS/run_id)
    cases = run.cases(keys={name, 'F1_A'})
    field = cases[name]
    rate = bounded(run, cases['F1_A'], 0)
    terms = common.production(field, 0) + common.transport(field, 0)
    row = read('long_run_profiles_' + run_id)['cases'][name]
    errors = {}
    for key, numerator in [('drive', common.drive(field, 0)), ('production_transport', terms)]:
        error = rebuild_with(run, field, 0, rate, numerator)['error']
        np.testing.assert_allclose(error, row['rebuilt_' + key + '_x']['error'], rtol=1e-12)
        errors[key] = error
    np.testing.assert_allclose(errors['drive'], [scores[worst], numbers['nClRebuiltBulkMax']['value']], rtol=1e-12)
    bound = float(numbers['nClRebuiltBulkMax']['text'])
    assert errors['drive'] <= bound < errors['production_transport']
    return dict(run=run_id, scalar=name, bulk_cases=counts, band_cells=int(np.count_nonzero(run.band())),
                printed_bound=bound, **errors)


def short_waves(numbers):
    selected = fig7_selection()
    deposited = read('sign_and_ranking_checks')['fig7_selection']
    assert selected['selection'] == deposited['selection']
    assert selected['selection']['n_by_run'] == {'long_waves': 11, 're_tau_395': 9}
    keys = [(s['run'], s['case']) for s in selected['joined']]
    assert len(keys) == len(set(keys)) == 20
    for key, macros in [('quad_range', ('nCcQuadAmpShortMin', 'nCcQuadAmpShortMax')),
                        ('rel_const_range', ('nCcConstAmpShortMin', 'nCcConstAmpShortMax')),
                        ('lambda_plus_range', ('nCcShortLamMin', 'nCcShortLamMax'))]:
        np.testing.assert_allclose(selected[key], [numbers[m]['value'] for m in macros], rtol=1e-12)
    excluded = selected['r6_sweep']
    assert not excluded['in_selection'] and excluded['run'] not in dict(RUNS)
    control = {}
    for name in ('dev1_k4', 'dev6_k4'):
        trial = excluded['cases'][name]
        np.testing.assert_allclose(trial['quad'], deposited['r6_sweep']['cases'][name]['quad'], rtol=1e-12)
        lo, hi = selected['lambda_plus_range']
        assert lo < trial['lambda_plus'] < hi and trial['quad'] > selected['quad_range'][1]
        control[name] = trial
    return dict(selection=selected['selection'], joined=selected['joined'], quadratic=selected['quad_range'],
                two_constants=selected['rel_const_range'], wavelength=selected['lambda_plus_range'],
                excluded_run=excluded['run'], excluded_quadratic_fit=excluded['coefficient'], excluded=control)


def coordinate():
    case = 'wavenumber_sweep'
    directory = common.RUNS/case
    re_tau = float(json.loads((directory/'result.json').read_text())['Re_tau'])
    with (np.load(DATA/'kasagi_database.npz') as f3, np.load(DATA/'response_profiles.npz') as f5,
          np.load(directory/'raw_moments.npz') as raw):
        signed = raw['y'][raw['y'] < 0]
        distance = signed + 1
        for outer, inner in [(f3['present__y_over_h'], f3['present__y']),
                             (f5[case+'__y_over_h'], f5[case+'__y_plus'])]:
            np.testing.assert_allclose(outer, distance, atol=1e-14, rtol=1e-13)
            np.testing.assert_allclose(inner, distance*re_tau, atol=1e-12, rtol=1e-13)
        # The archived prescribed mean was advanced in single precision.
        i = 33
        assert f5[case+'__dev1_k2__shown_x'][i]
        actual = complex(raw['mean__dev1_k2__theta'][i])
        shape = lambda y: np.sin(np.pi*(y+1)/2)
        correct = shape(signed[i])
        direct = shape(distance[i])
        precision = np.finfo(np.float32).eps
        np.testing.assert_allclose(correct, actual, rtol=precision, atol=precision)
        assert not np.isclose(direct, actual, rtol=precision, atol=precision)
        return dict(case=case, scalar='dev1_k2', lower_half_cells=len(signed), index=i, Re_tau=re_tau,
                    y_plus=float(f5[case+'__y_plus'][i]), d_over_h=float(distance[i]), y_over_h=float(signed[i]),
                    prescribed=float(correct), mean_real=actual.real, mean_imag=actual.imag, unshifted_reading=float(direct))


if __name__ == '__main__':
    numbers = read('numbers')['entries']
    result = dict(reconstruction=measured_drive(numbers), short_waves=short_waves(numbers), coordinate=coordinate())
    path = common.OUT/'reconstruction_checks.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    print('Reconstruction:', result['reconstruction'])
    print('Paired short waves:', result['short_waves']['selection'], result['short_waves']['quadratic'], result['short_waves']['two_constants'])
    print('R6 at kh=4:', {k: v['quad'] for k, v in result['short_waves']['excluded'].items()})
    print('First prescribed mode:', result['coordinate'])
