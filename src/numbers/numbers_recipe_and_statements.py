"""Numbers of the recipe of the rate constants, of the comparison at equal k+ with both pressure forms, of the
recorded statements on their eligible rows, and of outward bounds quoted in the text.

Each entry reads a results file written by a script of this repository (write_numbers.py records its SHA-256).
Bounds printed after 'at most', 'within' or 'under' are rounded outward (function `up`); ranges of observed values
are rounded to the nearest printed digit and called observed extrema in the text.

  recipe        results/closure_constants_recipe.json (src/closure_constants_recipe.py): heights and points of the
                averages that give the two rate constants (Sec. V A)
  collapse      long_run_profiles_re_tau_395.json:collapse_sensitivity (src/long_run_profiles.py): heated-wall
                streamwise rate ratio at Re_tau = 395 minus the Re_tau = 180 curve at the same k+, with the budget
                imbalance counted as removal at both Reynolds numbers (a sensitivity of the comparison, not a score)
  statements    prediction_statements_<run>.json (src/prediction_statements.py): the recorded closure ranking and error
                interval on their eligible rows, and the recorded trend of the rebuilt error at Re_tau = 395
  bounds        database_budget_closure.json, stress_budget_similarity.json, rate_laws_and_prediction.json,
                long_run_profiles_*.json, short_run_validation.json: outward bounds and named populations of the text
"""
import math

RECIPE = 'closure_constants_recipe.json'
PROFILES_395 = 'long_run_profiles_re_tau_395.json'
PROFILES_180 = 'long_run_profiles_long_waves.json'
STATEMENTS_180 = 'prediction_statements_long_waves.json'
STATEMENTS_395_FIRST_HALF = 'prediction_statements_re_tau_395_blocks_1_16.json'
STATEMENTS_395 = 'prediction_statements_re_tau_395.json'
BUDGETS = 'database_budget_closure.json'
SIMILARITY = 'stress_budget_similarity.json'
RATE_LAWS = 'rate_laws_and_prediction.json'
BB = 'short_run_validation.json'


def up(x, nd):
    """A bound printed after 'at most', 'within' or 'under': rounded outward."""
    return math.ceil(x * 10 ** nd - 1e-9) / 10 ** nd


def check(key, name):
    def get(d):
        for c in d['checks']:
            if c['key'] == key:
                return c
        raise KeyError(f'{name}: no check {key}')
    return get


def sens(case, key):
    return lambda d: d['collapse_sensitivity']['cases'][case]['x'][key]


def interval_row(d, kind):
    """The full-record row of the recorded error interval that lies above (kind='above') or below it."""
    rows = [r for r in check('closures_interval', 'interval')(d)['rows'] if not r['held'] and r[f'{kind}_by'] > 0]
    assert len(rows) == 1, (kind, rows)
    return rows[0]


def trend_row(d, family, k_from, k_to):
    rows = [m for m in check('rebuilt_trend', 'trend')(d)['misses'] if m[0] == family and m[1] == k_from and m[2] == k_to]
    assert len(rows) == 1, rows
    return rows[0]


def pr_both_deficit(d):
    """Largest deficit of the expression below the measured rate at Pr = 2, y+ = 10-30, Kawamura 180 and 395."""
    out = []
    for key, p in d['prandtl'].items():
        re_tau, pr = key.split('|')
        if abs(float(pr) - 2.0) < 1e-12:
            out += [1 - p['s_x2'][i] / p['c_x'][i] for i in range(1, len(p['c_x']))]
    assert len(out) == 8, len(out)
    return max(out)


def box_against_runs(d):
    v = [x for c in ('dev1_k2', 'dev6_k2', 'wall_dev_k2') for x in d['small_box']['production_realizations_kh2'][c]['flux_x_small_box_against_R']]
    return (100 * min(v), 100 * max(v))


def production_pairs(d):
    v = [x for c in ('dev1_k2', 'dev6_k2', 'wall_dev_k2') for x in d['small_box']['production_realizations_kh2'][c]['flux_x_pairwise']]
    return (100 * min(v), 100 * max(v))


ENTRIES = [
    # ---------------------------------------------------------------- Sec. V A: the recipe of the rate constants
    dict(name='nRcCxLo', file=RECIPE, key='rate_constants/c_x/interval_y_plus/0', fmt='{:.0f}', note='c_x: lower end of the averaging interval, y+'),
    dict(name='nRcCxHi', file=RECIPE, key='rate_constants/c_x/interval_y_plus/1', fmt='{:.0f}', note='c_x: upper end, y+'),
    dict(name='nRcCyLo', file=RECIPE, key='rate_constants/c_y/interval_y_plus/0', fmt='{:.0f}', note='c_y: lower end of the averaging interval, y+'),
    dict(name='nRcCyHi', file=RECIPE, key='rate_constants/c_y/interval_y_plus/1', fmt='{:.0f}', note='c_y: upper end (half the channel at Re_tau = 180), y+'),
    dict(name='nRcPoints', file=RECIPE, key='rate_constants/n_points', fmt='{:d}', note='equally spaced heights of each average'),
    # ---------------------------------------------------------------- Sec. IV C: the heated-wall collapse, both conventions
    dict(name='nSeWallFourBothDiff', file=PROFILES_395, key=sens('wall_dev_k4', 'difference_residual_as_removal_both'), fmt='{:.3f}',
         note='heated wall kh = 4: R(395) minus the Re_tau = 180 curve at the same k+, imbalance counted as removal at both Reynolds numbers (inside 0.05)'),
    dict(name='nSeWallNineBothDiffU', file=PROFILES_395, key=sens('wall_dev_k9', 'difference_residual_as_removal_both'), fmt='{:.3f}', note='same, kh = 9 (unsigned print)'),
    dict(name='nSeWallThirteenBothDiffU', file=PROFILES_395, key=sens('wall_dev_k13', 'difference_residual_as_removal_both'), fmt='{:.3f}', note='same, kh = 13 (unsigned print)'),
    # ---------------------------------------------------------------- Sec. IV A: imbalance counted as removal, outward bound
    dict(name='nSeChangeBulkMaxOut', file=[PROFILES_395, PROFILES_180], key=lambda f: up(max(abs(s['change_residual_as_removal_x']) for d in f for n, s in d['cases'].items() if not n.startswith('wall')), 4),
         fmt='{:.4f}', note='largest change of a bulk streamwise band ratio when the imbalance is counted as removal (long waves at 180, every bulk case at 395), outward'),
    # ---------------------------------------------------------------- Secs. IV C and V A: recorded statements on their eligible rows
    dict(name='nTxRankMissLow', file=STATEMENTS_180, key=lambda d: len(check('closures_smallest_of_five', 'rank')(d)['misses']), fmt='{:d}', note='rows where the closure with the conventional rate profiles is not the smallest of five, Re_tau = 180'),
    dict(name='nTxRankRowsLow', file=STATEMENTS_180, key=lambda d: check('closures_smallest_of_five', 'rank')(d)['n'], fmt='{:d}', note='eligible rows, Re_tau = 180'),
    dict(name='nTxRankMissHighFirst', file=STATEMENTS_395_FIRST_HALF, key=lambda d: len(check('closures_smallest_of_five', 'rank')(d)['misses']), fmt='{:d}', note='same, Re_tau = 395, 36 h record'),
    dict(name='nTxRankMissHigh', file=STATEMENTS_395, key=lambda d: len(check('closures_smallest_of_five', 'rank')(d)['misses']), fmt='{:d}', note='same, Re_tau = 395, 72 h'),
    dict(name='nTxRankRowsHigh', file=[STATEMENTS_395, STATEMENTS_395_FIRST_HALF], key=lambda f: check('closures_smallest_of_five', 'rank')(f[0])['n'] if check('closures_smallest_of_five', 'rank')(f[0])['n'] == check('closures_smallest_of_five', 'rank')(f[1])['n'] else float('nan'),
         fmt='{:d}', note='eligible rows, Re_tau = 395 (the same on both records)'),
    dict(name='nTxIntervalAboveVal', file=STATEMENTS_395, key=lambda d: interval_row(d, 'above')['error'], fmt='{:.3f}', note='72 h: the error above the recorded interval (m = 1, kh = 1, streamwise)'),
    dict(name='nTxIntervalBelowVal', file=STATEMENTS_395, key=lambda d: interval_row(d, 'below')['error'], fmt='{:.3f}', note='72 h: the error below the recorded interval (volumetric source, kh = 2, streamwise)'),
    dict(name='nTxIntervalBelowPartner', file=STATEMENTS_395, key=lambda d: interval_row(d, 'below')['partner_error'], fmt='{:.3f}', note='its lower end, the error on the uniform member'),
    dict(name='nTxTrendHighFrom', file=STATEMENTS_395, key=lambda d: trend_row(d, 'dev1', 1.0, 0.5)[3], fmt='{:.3f}', note='72 h: rebuilt error of m = 1 at kh = 1'),
    dict(name='nTxTrendHighTo', file=STATEMENTS_395, key=lambda d: trend_row(d, 'dev1', 1.0, 0.5)[4], fmt='{:.3f}', note='72 h: rebuilt error of m = 1 at kh = 0.5 (lower: the recorded trend fails)'),
    # ---------------------------------------------------------------- Sec. III: outward residual bounds, off-Prandtl population
    dict(name='nClResNineOut', file=BUDGETS, key=lambda d: up(100 * d['summary']['largest_residual_5_30'], 2), fmt='{:.2f}', note='largest <u theta> budget residual over removal, 5 <= y+ <= 30, nine databases, per cent, outward'),
    dict(name='nClResTenTwentyOut', file=BUDGETS, key=lambda d: up(100 * d['summary']['residual_10_20_re_tau_ge_395_max'], 2), fmt='{:.2f}', note='same at y+ = 10, 15, 20 in the databases at Re_tau >= 395, outward'),
    dict(name='nPcPrHighDeficitBothPct', file=SIMILARITY, key=lambda d: up(100 * pr_both_deficit(d), 1), fmt='{:.1f}', note='Pr = 2: largest deficit of the expression below the measured rate, y+ = 10-30, Kawamura 180 and 395, outward'),
    # ---------------------------------------------------------------- Sec. V D: heat balance of the targets
    dict(name='nTxGateFourThousandMax', file=RATE_LAWS, key=lambda d: up(100 * d['prediction']['consistency_check']['R4000']['max'], 2), fmt='{:.2f}', note='heat-balance residual of the Re_tau = 4000 target, largest over 5 <= y+ <= 0.9 Re_tau, per cent of the wall heat flux, outward'),
    # ---------------------------------------------------------------- Sec. II D: the small box against the production realizations
    dict(name='nTxBoxQxVsRMin', file=BB, key=lambda d: box_against_runs(d)[0], fmt='{:.1f}', note='small box: streamwise-flux profile difference from each production realization, kh = 2 (m = 1, 6, heated wall), smallest, per cent'),
    dict(name='nTxBoxQxVsRMax', file=BB, key=lambda d: box_against_runs(d)[1], fmt='{:.1f}', note='same, largest'),
    dict(name='nTxProdPairMin', file=BB, key=lambda d: production_pairs(d)[0], fmt='{:.1f}', note='production realizations against one another, same cases, smallest pairwise difference, per cent'),
    dict(name='nTxProdPairMax', file=BB, key=lambda d: production_pairs(d)[1], fmt='{:.1f}', note='same, largest'),
]
