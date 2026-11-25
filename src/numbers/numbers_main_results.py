"""Numbers of the abstract, the introduction, the opening and scope sentences of the results, the recommended closure
and the recorded predictions. Read by src/numbers/write_numbers.py; see its docstring for the format.

Figure-specific numbers are in numbers_figNN.py. Every value is computed here from a results file; nothing is typed
in. Ranges are written as two macros (Min, Max) so that the text can set its own dash. PROVENANCE records the SHA-256
digests of the scorer of the recorded predictions and of the first-scoring records (data/first_scoring/).
"""
import math

import numpy as np

NEAR = slice(0, 5)            # reporting heights y+ = 5, 10, 15, 20, 30 (stress_budget_similarity.json:points)
BULK_PRESCRIBED = tuple(f'dev{m}' for m in range(1, 9))


def _vals(table, keys=None, sl=NEAR):
    out = []
    for k, v in table.items():
        if keys is None or k in keys:
            out += [x for x in v[sl] if x is not None]
    return np.array(out, float)


def similarity_range(name, sl=NEAR):
    return lambda d: (float(_vals(d['tables'][name], sl=sl).min()), float(_vals(d['tables'][name], sl=sl).max()))


def _bulk_ratios(files):
    """Band rate over the conventional rate of every bulk-heated case: the eight prescribed profiles at kh = 2 over
    the six realizations (min and max of conventional_rate.json), m = 1 and 6 across the wavenumber sweep, and every
    prescribed-profile and volumetric-source case of the two long runs (prediction_scores_<run>.json)."""
    conv, s180, s395 = files
    vals = []
    for m in BULK_PRESCRIBED:
        vals += [conv['kh2'][m]['over_conventional_x']['min'], conv['kh2'][m]['over_conventional_x']['max']]
    for name, row in conv['wavenumber']['wavenumber_sweep'].items():
        if name.startswith('dev') and row.get('kh', 0) > 0:
            v = row['over_conventional_x']
            vals.append(v if not isinstance(v, dict) else v['median'])
    for b in (s180, s395):
        for name, row in b['cases'].items():
            if row['family'] != 'heated wall':
                vals.append(row['rate_over_conventional_x'])
    return np.array(vals, float)


def _scores_bulk(b, key):
    return np.array([row[key] for row in b['cases'].values() if row['family'] != 'heated wall'], float)


def _scores_wall(b, key, kh_max=None):
    return np.array([row[key] for row in b['cases'].values()
                     if row['family'] == 'heated wall' and (kh_max is None or row['kh'] <= kh_max)], float)


def _conventional_wall(conv, kh_max):
    out = []
    for name, row in conv['wavenumber']['wall_twelve_wavenumbers'].items():
        if name.startswith('wall_k') and 0 < row.get('kh', 99) <= kh_max:
            v = row['over_conventional_x']; out.append(v if not isinstance(v, dict) else v['median'])
    return np.array(out, float)


def _check(b, start):
    return next(c for c in b['checks'] if c['statement'].startswith(start))


def _prediction(d, variant, key):
    return np.array([v[key] for k, v in d['prediction']['table'].items() if k.endswith('|present180|' + variant)], float)


def pct_range(arr):
    return (100 * float(arr.min()), 100 * float(arr.max()))


def _bx_cases(d, wall):
    return {n: v for n, v in d['cases'].items() if n.startswith('wall') == wall}


def _phase_180(files):
    """Largest |band phase| of the streamwise removal from anti-phase with the flux at Re_tau = 180 for heating in the
    bulk: removal_relaxation.json at kh = 2 (medians of the eight profiles) and across the wavenumber sweep (m = 1,
    m = 6, kh = 0.5-4), and every bulk case of the long-wave run (long_run_profiles_long_waves.json)."""
    rem, prof180 = files
    vals = [rem['kh2'][m]['phase_x_force']['median'] for m in BULK_PRESCRIBED]
    vals += [row['band']['phase_x_force']['value'] for n, row in rem['wavenumber']['wavenumber_sweep'].items()
             if n.startswith('dev')]
    vals += [v['band_phase_x'] for v in _bx_cases(prof180, False).values()]
    return float(np.max(np.abs(vals)))


def _sha(rel):
    """SHA-256 of a file of the repository, given relative to its root."""
    import hashlib
    from pathlib import Path
    return hashlib.sha256((Path(__file__).resolve().parents[2] / rel).read_bytes()).hexdigest()


F2 = '{:.2f}'
BUDGETS = 'database_budget_closure.json'


def up(nd):
    """Formatter of a bound introduced by 'at most' or 'within': the value rounded up (outward) at nd decimals, so that
    the printed bound is never below the unrounded value it bounds."""
    s = 10 ** nd
    return lambda v: f'{math.ceil(v * s - 1e-9) / s:.{nd}f}'


F3 = '{:.3f}'
SIGNED1 = lambda v: ('+' if v >= 0 else '\\ensuremath{-}') + f'{abs(v):.1f}'   # noqa: E731

ENTRIES = [
    # ---- the rate under uniform heating (eight databases of stress_budget_similarity.py; the ninth is in numbers_fig03.py)
    dict(name='nClCxEightMin', file='stress_budget_similarity.json', key=lambda d: similarity_range('c_x')(d)[0], fmt=F2,
         note='c_x = r_x<uu>/eps, smallest over 5 <= y+ <= 30 in the eight databases of stress_budget_similarity.json'),
    dict(name='nClCxEightMax', file='stress_budget_similarity.json', key=lambda d: similarity_range('c_x')(d)[1], fmt=F2,
         note='c_x, largest over 5 <= y+ <= 30 in the eight databases of stress_budget_similarity.json'),
    dict(name='nClExprMin', file='stress_budget_similarity.json', key=lambda d: similarity_range('s_x2')(d)[0], fmt=F2,
         note='rate from the <uu> budget, [(1+1/Pr)eps11/2 - phi11]/<uu>, in units of eps/<uu>, smallest'),
    dict(name='nClExprMax', file='stress_budget_similarity.json', key=lambda d: similarity_range('s_x2')(d)[1], fmt=F2,
         note='rate from the <uu> budget, largest'),
    dict(name='nClMeasOverExprMin', file='kasagi_database.json',
         key='summary/measured_over_expression_buffer_nine/0', fmt=F2,
         note='measured rate over the rate from the <uu> budget, smallest over the nine databases, 5 <= y+ <= 30 (abstract)'),
    dict(name='nClMeasOverExprMax', file='kasagi_database.json',
         key='summary/measured_over_expression_buffer_nine/1', fmt=F2,
         note='measured rate over the rate from the <uu> budget, largest over the nine databases'),
    dict(name='nClMeasOverExprEightMin', file='stress_budget_similarity.json',
         key='summary/total_measured_over_similarity_with_twice_the_pressure_term/0', fmt=F2,
         note='the same, smallest over the eight databases of stress_budget_similarity.json'),
    dict(name='nClMeasOverExprEightMax', file='stress_budget_similarity.json',
         key='summary/total_measured_over_similarity_with_twice_the_pressure_term/1', fmt=F2,
         note='the same, largest over the eight databases of stress_budget_similarity.json'),
    dict(name='nClCxNineMin', file='kasagi_database.json', key='summary/c_x_buffer_nine/0', fmt=F2,
         note='c_x over 5 <= y+ <= 30, smallest over the nine databases'),
    dict(name='nClCxNineMax', file='kasagi_database.json', key='summary/c_x_buffer_nine/1', fmt=F2,
         note='c_x over 5 <= y+ <= 30, largest over the nine databases'),
    dict(name='nClCxDepartureLowPct', file='kasagi_database.json',
         key=lambda d: 100 * d['summary']['c_x_largest_departure_from_2p3_nine'][0], fmt=SIGNED1,
         note='largest departure of c_x below 2.3 over the nine databases, per cent (the "7%" of the text)'),
    dict(name='nClCxDepartureHighPct', file='kasagi_database.json',
         key=lambda d: 100 * d['summary']['c_x_largest_departure_from_2p3_nine'][1], fmt=SIGNED1,
         note='largest departure of c_x above 2.3 over the nine databases, per cent'),
    dict(name='nClCySpreadNinePct', file='kasagi_database.json',
         key=lambda d: 100 * d['spreads']['y nu_t/<vv>|5-30|nine'], fmt='{:.0f}',
         note='largest spread of c_y = r_y nu_t/<vv> between the nine databases at one height, 5 <= y+ <= 30, per cent'),
    dict(name='nClCyWallUnitsSpreadPct', file='kasagi_database.json',
         key=lambda d: 100 * d['spreads']['y wall units (x1e3)|5-30|nine'], fmt='{:.0f}',
         note='the same for r_y in wall units, per cent'),
    dict(name='nClKawamuraDissYFifteen', file='stress_budget_similarity.json', key='tables/s_d/K395/2', fmt='{:.3f}',
         note='Kawamura 395, y+ = 15: (1+1/Pr)eps11/2 in units of eps/<uu> (sign check of the expression)'),
    dict(name='nClKawamuraPressYFifteen', file='stress_budget_similarity.json', key=lambda d: 2 * d['tables']['s_p']['K395'][2],
         fmt='{:.3f}', note='Kawamura 395, y+ = 15: minus the signed pressure strain, -phi11, in units of eps/<uu>'),
    dict(name='nClKawamuraExprYFifteen', file='stress_budget_similarity.json', key='tables/s_x2/K395/2', fmt='{:.3f}',
         note='Kawamura 395, y+ = 15: the expression, weighted dissipation minus signed pressure strain (2.343)'),
    dict(name='nClDissOverSimMin', file='stress_budget_similarity.json', key='summary/dissipation_measured_over_similarity/0', fmt=F2,
         note='dissipation over its similarity estimate, smallest'),
    dict(name='nClDissOverSimMax', file='stress_budget_similarity.json', key='summary/dissipation_measured_over_similarity/1', fmt=F2,
         note='dissipation over its similarity estimate, largest'),
    dict(name='nClPressOverFullMin', file='stress_budget_similarity.json', key='summary/pressure_term_over_full_pressure_strain/0', fmt=F2,
         note='pressure term over the full pressure strain of <uu>, smallest'),
    dict(name='nClPressOverFullMax', file='stress_budget_similarity.json', key='summary/pressure_term_over_full_pressure_strain/1', fmt=F2,
         note='pressure term over the full pressure strain of <uu>, largest'),
    dict(name='nClOverUuRemovalMin', file='stress_budget_similarity.json', key='summary/rate_over_removal_rate_of_uu_itself/0', fmt=F2,
         note='measured rate over the removal rate of <uu> itself (no Prandtl factor), smallest'),
    dict(name='nClOverUuRemovalMax', file='stress_budget_similarity.json', key='summary/rate_over_removal_rate_of_uu_itself/1', fmt=F2,
         note='measured rate over the removal rate of <uu> itself, largest'),
    dict(name='nClRatioYMin', file='stress_budget_similarity.json', key=lambda d: similarity_range('ratio_y', slice(1, 7))(d)[0], fmt=F2,
         note='wall-normal rate over the removal rate of -<uv>, 10 <= y+ <= 60, smallest'),
    dict(name='nClRatioYMax', file='stress_budget_similarity.json', key=lambda d: similarity_range('ratio_y', slice(1, 7))(d)[1], fmt=F2,
         note='wall-normal rate over the removal rate of -<uv>, 10 <= y+ <= 60, largest'),
    # ---- band rate ratio under streamwise-periodic heating
    dict(name='nClBulkPct', file=['conventional_rate.json', 'prediction_scores_long_waves.json', 'prediction_scores_re_tau_395.json'],
         key=lambda f: float(np.abs(_bulk_ratios(f) - 1).max() * 100), fmt='{:.0f}',
         note='largest departure of the band rate ratio from one over every bulk-heated case, per cent (abstract 13%)'),
    dict(name='nClBulkMin', file=['conventional_rate.json', 'prediction_scores_long_waves.json', 'prediction_scores_re_tau_395.json'],
         key=lambda f: float(_bulk_ratios(f).min()), fmt=F3, note='band rate ratio, smallest over bulk-heated cases'),
    dict(name='nClBulkMax', file=['conventional_rate.json', 'prediction_scores_long_waves.json', 'prediction_scores_re_tau_395.json'],
         key=lambda f: float(_bulk_ratios(f).max()), fmt=F3, note='band rate ratio, largest over bulk-heated cases'),
    dict(name='nClBulkThreeNineFiveMin', file='prediction_scores_re_tau_395.json',
         key=lambda d: float(_scores_bulk(d, 'rate_over_conventional_x').min()), fmt=F3,
         note='band rate ratio at Re_tau = 395, bulk cases, smallest [72 h, blocks 1-32]'),
    dict(name='nClBulkThreeNineFiveMax', file='prediction_scores_re_tau_395.json',
         key=lambda d: float(_scores_bulk(d, 'rate_over_conventional_x').max()), fmt=F3,
         note='band rate ratio at Re_tau = 395, bulk cases, largest [72 h, blocks 1-32]'),
    dict(name='nClWallOneEightyMinPct', file=['prediction_scores_long_waves.json', 'conventional_rate.json'],
         key=lambda f: 100 * (min(_scores_wall(f[0], 'rate_over_conventional_x').min(), _conventional_wall(f[1], 2.5).min()) - 1), fmt='{:.0f}',
         note='heated wall, Re_tau = 180, kh <= 2.5: smallest excess of the band rate over the conventional rate, per cent'),
    dict(name='nClWallOneEightyMaxPct', file=['prediction_scores_long_waves.json', 'conventional_rate.json'],
         key=lambda f: 100 * (max(_scores_wall(f[0], 'rate_over_conventional_x').max(), _conventional_wall(f[1], 2.5).max()) - 1), fmt='{:.0f}',
         note='heated wall, Re_tau = 180, kh <= 2.5: largest excess, per cent'),
    dict(name='nClWallThreeNineFiveMinPct', file='prediction_scores_re_tau_395.json',
         key=lambda d: 100 * (_scores_wall(d, 'rate_over_conventional_x', 4).min() - 1), fmt='{:.0f}',
         note='heated wall, Re_tau = 395, kh <= 4: smallest excess, per cent [72 h, blocks 1-32]'),
    dict(name='nClWallThreeNineFiveMaxPct', file='prediction_scores_re_tau_395.json',
         key=lambda d: 100 * (_scores_wall(d, 'rate_over_conventional_x', 4).max() - 1), fmt='{:.0f}',
         note='heated wall, Re_tau = 395, kh <= 4: largest excess, per cent [72 h, blocks 1-32]'),
    # ---- first-order response given the measured drive
    dict(name='nClRebuiltBulkMax', file=['prediction_scores_long_waves.json', 'prediction_scores_re_tau_395.json'],
         key=lambda f: float(max(_scores_bulk(b, 'rebuilt_error_x').max() for b in f)), fmt=F3,
         note='largest error of the flux rebuilt from the measured drive with the conventional rate, bulk heating, both long runs (0.224 at Re_tau = 180; 0.223 at 395 over 72 h)'),
    dict(name='nClCollapseGainMax', file='prediction_scores_re_tau_395.json',
         key=lambda d: _check(d, 'wall-unit collapse of gain_x')['range'][1], fmt=up(2),
         note='"gain within ...": largest gain difference from Re_tau = 180 at the same k+ (13 cases), rounded outward [72 h, blocks 1-32]'),
    dict(name='nClCollapseLagMax', file='prediction_scores_re_tau_395.json',
         key=lambda d: _check(d, 'wall-unit collapse of lag_x')['range'][1], fmt=up(1),
         note='"lag within ...": largest lag difference from Re_tau = 180 at the same k+, degrees, rounded outward (4.45 -> 4.5; 4.11 -> 4.2 in the 36 h record) [72 h, blocks 1-32]'),
    dict(name='nClCollapseRateYMax', file='prediction_scores_re_tau_395.json',
         key=lambda d: _check(d, 'wall-unit collapse of rate_over_conventional_y')['range'][1], fmt=up(2),
         note='"wall-normal rate ratio within ...": largest difference from Re_tau = 180 at the same k+, rounded outward [72 h, blocks 1-32]'),
    # ---- advection switched off at fixed calibration
    dict(name='nClAlgFactorThreeNineFiveMax', file='prediction_scores_re_tau_395.json',
         key=lambda d: _check(d, 'without advection the error is at least twice')['range'][1], fmt='{:.0f}',
         note='largest factor of the error without advection over REL-CONV, kh >= 1, Re_tau = 395 [72 h, blocks 1-32]'),
    # ---- the recommended closure and its test on twelve DNS
    dict(name='nClCx', file='predictions_long_waves.json', key='constants/cx', fmt='{:.3f}',
         note='rate constant c_x of the recommended closure, r_x = c_x eps/<uu>'),
    dict(name='nClCy', file='predictions_long_waves.json', key='constants/cy', fmt='{:.3f}',
         note='rate constant c_y, r_y = c_y <vv>/nu_t'),
    dict(name='nClSigmaX', file='predictions_long_waves.json', key='constants/sigma/0', fmt='{:.3f}',
         note='transport coefficient of the streamwise flux'),
    dict(name='nClSigmaY', file='predictions_long_waves.json', key='constants/sigma/1', fmt='{:.3f}',
         note='transport coefficient of the wall-normal flux'),
    dict(name='nClConstPeakMin', file='rate_laws_and_prediction.json', key=lambda d: 100 * _prediction(d, 'CONST', 'qx_peak').min(),
         fmt=SIGNED1, note='two constants: peak streamwise flux error over twelve targets, smallest, per cent'),
    dict(name='nClConstPeakMax', file='rate_laws_and_prediction.json', key=lambda d: 100 * _prediction(d, 'CONST', 'qx_peak').max(),
         fmt=SIGNED1, note='two constants: peak streamwise flux error, largest, per cent ("within 7%")'),
    dict(name='nClConstNuMin', file='rate_laws_and_prediction.json', key=lambda d: 100 * _prediction(d, 'CONST', 'nusselt_error').min(),
         fmt=SIGNED1, note='two constants: Nusselt-number error, smallest, per cent'),
    dict(name='nClConstNuMax', file='rate_laws_and_prediction.json', key=lambda d: 100 * _prediction(d, 'CONST', 'nusselt_error').max(),
         fmt=SIGNED1, note='two constants: Nusselt-number error, largest, per cent'),
    # ---- the removal as a relaxation, its band phase at both Reynolds numbers (removal_relaxation.py; long_run_profiles.py)
    dict(name='nClRemovalPhaseMaxOneEighty', file=['removal_relaxation.json', 'long_run_profiles_long_waves.json'],
         key=_phase_180, fmt='{:.1f}', note='largest |band phase| of the streamwise removal, bulk heating, Re_tau = 180, degrees'),
    dict(name='nClRemovalPhaseBoundOneEighty', file=['removal_relaxation.json', 'long_run_profiles_long_waves.json'],
         key=lambda f: math.ceil(_phase_180(f)), fmt='{:d}', note='"within ... degrees of anti-phase", Re_tau = 180'),
    dict(name='nClRemovalPhaseBTwoMin', file='long_run_profiles_long_waves.json',
         key=lambda d: min(v['band_phase_x'] for v in _bx_cases(d, False).values()), fmt='{:.1f}',
         note='band phase of the streamwise removal, bulk cases of the long-wave continuation, smallest, degrees'),
    dict(name='nClRemovalPhaseBTwoMax', file='long_run_profiles_long_waves.json',
         key=lambda d: max(v['band_phase_x'] for v in _bx_cases(d, False).values()), fmt='{:.1f}',
         note='same, largest'),
    dict(name='nClRemovalPhaseBOneMin', file='long_run_profiles_re_tau_395.json',
         key=lambda d: min(v['band_phase_x'] for v in _bx_cases(d, False).values()), fmt='{:.1f}',
         note='band phase of the streamwise removal, bulk cases at Re_tau = 395 (blocks 1-32, 72 h), smallest, degrees'),
    dict(name='nClRemovalPhaseBOneMax', file='long_run_profiles_re_tau_395.json',
         key=lambda d: max(v['band_phase_x'] for v in _bx_cases(d, False).values()), fmt='{:.1f}',
         note='same, largest'),
    dict(name='nClRemovalPhaseBoundThreeNineFive', file='long_run_profiles_re_tau_395.json',
         key=lambda d: math.ceil(max(abs(v['band_phase_x']) for v in _bx_cases(d, False).values())), fmt='{:d}',
         note='"within ... degrees of anti-phase", Re_tau = 395 [72 h, blocks 1-32]'),
    dict(name='nClQuadKhTwoMin', file='removal_relaxation.json',
         key=lambda d: min(d['kh2'][m]['quadrature_x_force']['median'] for m in BULK_PRESCRIBED), fmt=F2,
         note='Sec. IV A: part of the streamwise removal no real rate can represent, ||Im(r_c) q_x||_w/||D_x||_w, median over R1-R6 of each of the eight prescribed profiles at kh = 2, Re_tau = 180, smallest (the sample named in the text)'),
    dict(name='nClQuadKhTwoMax', file='removal_relaxation.json',
         key=lambda d: max(d['kh2'][m]['quadrature_x_force']['median'] for m in BULK_PRESCRIBED), fmt=F2,
         note='same, largest of the eight medians'),
    dict(name='nClQuadBTwoMax', file='long_run_profiles_long_waves.json',
         key=lambda d: max(v['quadrature_x'] for v in _bx_cases(d, False).values()), fmt=up(2),
         note='"at most ...": same part, bulk cases of the long-wave continuation, largest, rounded outward'),
    dict(name='nClQuadBOneMax', file='long_run_profiles_re_tau_395.json',
         key=lambda d: max(v['quadrature_x'] for v in _bx_cases(d, False).values()), fmt=up(2),
         note='"at most ...": same part, bulk cases at Re_tau = 395 [72 h, blocks 1-32], largest, rounded outward (0.302 -> 0.31 in the 36 h record)'),
    dict(name='nClQuadBOneLargest', file='long_run_profiles_re_tau_395.json',
         key=lambda d: max(v['quadrature_x'] for v in _bx_cases(d, False).values()), fmt=F3,
         note='the same largest value as an observation, for "largest ..." [72 h, blocks 1-32; 0.302 in the 36 h record]'),
    # ---- closure of the <u theta> budgets of the nine databases (src/database_budget_closure.py)
    dict(name='nClResKasagiMinPct', file=BUDGETS, key=lambda d: 100 * d['databases']['Kasagi150']['range_5_30'][0], fmt=F2,
         note='residual of the <u theta> budget over the removal, Kasagi et al., smallest for 5 <= y+ <= 30 (%)'),
    dict(name='nClResKasagiMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['Kasagi150']['range_5_30'][1], fmt=F2,
         note='same, largest (%)'),
    dict(name='nClResKOneEightyMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['K180']['range_5_30'][1], fmt=F2,
         note='same, Kawamura et al. Re_tau = 180, largest (%)'),
    dict(name='nClResKThreeNineFiveMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['K395']['range_5_30'][1], fmt='{:.1f}',
         note='same, Kawamura et al. Re_tau = 395, largest (%)'),
    dict(name='nClResKSixFortyMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['K640']['range_5_30'][1], fmt='{:.1f}',
         note='same, Kawamura et al. Re_tau = 640, largest (%)'),
    dict(name='nClResPresentMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['present']['range_5_30'][1], fmt='{:.1f}',
         note='same, present DNS at Re_tau = 180 (mean of R1-R6), largest (%)'),
    dict(name='nClResHFiveHundredMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['H500']['range_5_30'][1], fmt='{:.1f}',
         note='same, Hoyas group Re_tau = 500, largest (%)'),
    dict(name='nClResHThousandMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['H1000']['range_5_30'][1], fmt='{:.1f}',
         note='same, Hoyas group Re_tau = 1000, largest (%)'),
    dict(name='nClResHTwoThousandMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['H2000']['range_5_30'][1], fmt=F2,
         note='same, Hoyas group Re_tau = 2000, largest (%)'),
    dict(name='nClResHFiveThousandMaxPct', file=BUDGETS, key=lambda d: 100 * d['databases']['H5000']['range_5_30'][1], fmt=F2,
         note='same, Hoyas group Re_tau = 5000, largest (%)'),
    dict(name='nClResNineMaxPct', file=BUDGETS, key=lambda d: 100 * d['summary']['largest_residual_5_30'], fmt='{:.1f}',
         note='same, largest over the nine databases (%)'),
    dict(name='nClResolvedPairs', file=BUDGETS, key='summary/resolved', fmt='{:d}',
         note='database-height pairs (Table II heights) where the departure of the measured rate from the expression exceeds the residual'),
    dict(name='nClHeightPairs', file=BUDGETS, key='summary/pairs', fmt='{:d}', note='database-height pairs compared'),
    dict(name='nClDepTenTwentyMinPct', file=BUDGETS, key=lambda d: 100 * d['summary']['departure_10_20_re_tau_ge_395'][0], fmt='{:.1f}',
         note='departure of the measured rate below the expression at y+ = 10-20, databases at Re_tau >= 395, smallest (%)'),
    dict(name='nClDepTenTwentyMaxPct', file=BUDGETS, key=lambda d: 100 * d['summary']['departure_10_20_re_tau_ge_395'][1], fmt='{:.1f}',
         note='same, largest (%)'),
    dict(name='nClResTenTwentyMaxPct', file=BUDGETS, key=lambda d: 100 * d['summary']['residual_10_20_re_tau_ge_395_max'], fmt='{:.1f}',
         note='largest residual at y+ = 10-20 in those databases (%)'),
    dict(name='nClUnresolvedDepMaxPct', file=BUDGETS, key=lambda d: 100 * d['summary']['unresolved_departure_range'][1], fmt='{:.1f}',
         note='largest departure among the unresolved pairs, all at y+ = 30 (%)'),
    # ---- the recorded predictions (src/prediction_statements.py)
    dict(name='nClHeldOneEighty', file='prediction_statements_long_waves.json', key='archived_met', fmt='{:d}',
         note='recorded checks met at Re_tau = 180 (src/prediction_scores.py)'),
    dict(name='nClChecksOneEighty', file='prediction_statements_long_waves.json', key='archived_n', fmt='{:d}',
         note='recorded checks at Re_tau = 180'),
    dict(name='nClHeldThreeNineFive', file='prediction_statements_re_tau_395_blocks_1_16.json', key='archived_met', fmt='{:d}',
         note='recorded checks met at Re_tau = 395 (src/prediction_scores.py) [first 36 h/u_tau, blocks 1-16; 72 h in nClHeldThreeNineFiveLong]'),
    dict(name='nClChecksThreeNineFive', file='prediction_statements_re_tau_395_blocks_1_16.json', key='archived_n', fmt='{:d}',
         note='recorded checks at Re_tau = 395 [36 h record]'),
    dict(name='nClFirstHeldThreeNineFive', file='prediction_statements_re_tau_395_blocks_1_16.json', key='first_met', fmt='{:d}',
         note='checks met at Re_tau = 395 in the first-scoring record [first 36 h/u_tau; the 72 h sample has no first-scoring record, so no Long counterpart]'),
    dict(name='nClLiteralHeldOneEighty', file='prediction_statements_long_waves.json', key='held', fmt='{:d}',
         note='enumerated predicates held as worded, Re_tau = 180'),
    dict(name='nClLiteralScoredOneEighty', file='prediction_statements_long_waves.json', key='scored', fmt='{:d}',
         note='enumerated predicates scored, Re_tau = 180'),
    dict(name='nClLiteralHeldThreeNineFive', file='prediction_statements_re_tau_395_blocks_1_16.json', key='held', fmt='{:d}',
         note='enumerated predicates held as worded, Re_tau = 395 [36 h record]'),
    dict(name='nClLiteralScoredThreeNineFive', file='prediction_statements_re_tau_395_blocks_1_16.json', key='scored', fmt='{:d}',
         note='enumerated predicates scored, Re_tau = 395 [36 h record]'),
    # 72 h counterparts (run re_tau_395, blocks 1-32; statements of predictions_re_tau_395.json, recorded before the
    # 72 h comparison and scored by src/prediction_scores.py)
    dict(name='nClHeldThreeNineFiveLong', file='prediction_statements_re_tau_395.json', key='archived_met', fmt='{:d}',
         note='recorded checks met at Re_tau = 395 (src/prediction_scores.py) [72 h, blocks 1-32]'),
    dict(name='nClChecksThreeNineFiveLong', file='prediction_statements_re_tau_395.json', key='archived_n', fmt='{:d}',
         note='recorded checks at Re_tau = 395 [72 h]'),
    dict(name='nClLiteralHeldThreeNineFiveLong', file='prediction_statements_re_tau_395.json', key='held', fmt='{:d}',
         note='enumerated predicates held as worded, Re_tau = 395 [72 h]'),
    dict(name='nClLiteralScoredThreeNineFiveLong', file='prediction_statements_re_tau_395.json', key='scored', fmt='{:d}',
         note='enumerated predicates scored, Re_tau = 395 [72 h]'),
]

PROVENANCE = [
    dict(name='scorer_sha256', value=lambda: _sha('src/prediction_scores.py'),
         note='SHA-256 of src/prediction_scores.py, the scorer that writes results/prediction_scores_*.json, from which '
              'every printed count of the recorded predictions is taken'),
    dict(name='scorer_first_sha256_prefix', value='8f8abb46e739',
         note='first twelve hexadecimal digits of the SHA-256 of the version of the scorer that wrote the first-scoring '
              'records (data/first_scoring/); its source was not kept. Its case rows are those of the scorer of this '
              'repository (prediction_statements.py checks that they are identical); its checks of three recorded '
              'statements differ'),
    dict(name='first_scoring_files_sha256',
         value=lambda: {f: _sha(f'data/first_scoring/{f}') for f in ('prediction_scores_long_waves.first_scoring.json',
                                                                       'prediction_scores_re_tau_395_blocks_1_16.first_scoring.json')},
         note='SHA-256 of the first-scoring records in data/first_scoring/, read by prediction_statements.py beside the '
              'scores of src/prediction_scores.py'),
    dict(name='first_scoring_files_sha256_as_written',
         value={'prediction_scores_long_waves.first_scoring.json':
                '4b95311f229a80608b48eb82a4ed535b63d413b367fc1408e93835c9d63efc95',
                'prediction_scores_re_tau_395_blocks_1_16.first_scoring.json':
                'fa6810d11e74d7ea6256bb8f895335d7a17e45eee29a9467da0c37bb22d3d83f'},
         note='SHA-256 of the two first-scoring records as written; the copies in data/first_scoring/ differ from them '
              'only in the value of the field run, which carries the name of the run used in this repository'),
]
