"""Numbers that the text of the paper prints and that no other registry writes.

Each entry reads results files of results/ written by the scripts of src/ (format: see write_numbers.py). The run at
Re_tau = 395 is the full 72 h/u_tau sample, re_tau_395 (blocks 1-32), except where an entry names the first
36 h/u_tau (re_tau_395_blocks_1_16), the sample of the first comparison with the recorded predictions. A bound
printed after 'within', 'at most' or 'under' is rounded outward (`up`); ranges and single values are rounded to
nearest. Numbers printed in words are derived from the same entries as their numerals.
"""
import math
import re

import numpy as np

SECOND_RE = 'prediction_scores_re_tau_395.json'           # 72 h/u_tau, blocks 1-32
SECOND_RE_FIRST_HALF = 'prediction_scores_re_tau_395_blocks_1_16.json'  # first 36 h/u_tau, the prospective record
LONG_WAVES = 'prediction_scores_long_waves.json'
STATEMENTS_180, STATEMENTS_395, STATEMENTS_395_FIRST_HALF = 'prediction_statements_long_waves.json', 'prediction_statements_re_tau_395.json', 'prediction_statements_re_tau_395_blocks_1_16.json'
REMOVAL, LAG, CALIBRATION, WALL = 'removal_relaxation.json', 'lag_decomposition.json', 'calibration_identifiability.json', 'wall_heat_flux.json'
RATE_LAWS, SIMILARITY, CONVENTIONAL, KASAGI, BUDGETS, SPREADS = ('rate_laws_and_prediction.json', 'stress_budget_similarity.json', 'conventional_rate.json',
                               'kasagi_database.json', 'database_budget_closure.json', 'rate_spreads.json')
BW, TC, BB = 'wall_flux_phase.json', 'text_constants.json', 'short_run_validation.json'
NPZ = ['removal_relaxation.npz', 'response_profiles.npz']
DEV = [f'dev{m}' for m in range(1, 9)]
REF = [f'ref{m}' for m in range(1, 9)]
TG = ['K180', 'K395', 'K640', 'K1020', 'H500', 'H1000', 'H2000', 'H5000', 'R550', 'R1000', 'R2000', 'R4000']
CALIBRATION_HEIGHTS = ('10', '20', '30', '40', '55')


def med(v):
    if isinstance(v, dict):
        return v['median'] if 'median' in v else v['value']     # statistics over realizations, or one value with its bootstrap
    return v


def lam(re_tau, kh):
    return 2 * math.pi * re_tau / kh


def up(x, nd):
    """A bound printed after 'within', 'at most' or 'under': rounded outward."""
    return math.ceil(x * 10 ** nd - 1e-9) / 10 ** nd


def span(v):
    return (min(v), max(v))


def big(v):
    def one(x):
        return f'{x:,.0f}'.replace(',', '\\,')
    return '--'.join(one(x) for x in v) if isinstance(v, (list, tuple)) else one(v)


def signed(nd):
    def f(x):
        s = f'{abs(x):.{nd}f}'
        return ('\\ensuremath{-}' if x < 0 else '+') + s
    return f


def mixed(nd_lo, nd_hi):
    return lambda v: f'{v[0]:.{nd_lo}f}--{v[1]:.{nd_hi}f}'


def checked(value, ok, what):
    if not ok:
        raise ValueError(f'check failed: {what} ({value!r})')
    return value


# --- helpers on the loaded files
def cases(d, wall=None):
    return {k: c for k, c in d['cases'].items() if wall is None or k.startswith('wall') == wall}


def wall180_lambdas(d):
    s180, conv = d
    ks = [c['kh'] for c in cases(s180, True).values()]
    ks += [e['kh'] for k, e in conv['wavenumber']['wall_twelve_wavenumbers'].items() if k.startswith('wall_k')]
    return span([lam(180, k) for k in ks])


def fine(d):
    return d['fine_grid']['wavenumbers']


def slow_wall(stat):
    """Heated wall: phase of the slow pressure from minus <u theta> at the first height kept below the band
    (y+ = 2.21, the height of nPhSlowSupplyLo)."""
    def get(z):
        rem, pr = z
        y = rem['y_plus']
        keep = lambda case: pr[f'kh2__{case}__shown_x__all'].astype(bool) & (y >= 1.0) & (y < 5.0)
        j = int(np.where(keep('dev1'))[0].min())
        return checked(float(rem[f'wall_dev__phase_slow_x__{stat}'][j]), bool(keep('wall_dev')[j]), 'height kept at the heated wall')
    return get


def thermal(case, what):
    def get(d):
        e = d['wavenumber']['wall_twelve_wavenumbers'][case]
        return e['thermal_layer'][what]
    return get


def kh_of(d, case):
    return d['wavenumber']['wall_twelve_wavenumbers'][case]['kh']


def bulk_ratios(d):
    """Bulk cases of the two long runs, kh = 2 of conventional_rate.json (eight profiles, every realization) and the
    medians of its wavenumber sweep."""
    s180, s395, conv = d
    v = [c['rate_over_conventional_x'] for c in list(cases(s180, False).values()) + list(cases(s395, False).values())]
    oc = [conv['kh2'][m]['over_conventional_x'] for m in DEV]
    v += [x['min'] for x in oc] + [x['max'] for x in oc]
    ws = conv['wavenumber']['wavenumber_sweep']
    v += [med(ws[c]['over_conventional_x']) for c in ws if c.startswith('dev')]
    return v


def law_change(d):
    k2, ws, mk = d['kh2'], d['wavenumber']['wavenumber_sweep'], d['wavenumber']['wall_twelve_wavenumbers']
    return max(abs(med(e['rebuilt_law_x']['error']) - med(e['rebuilt_conventional_x']['error']))
               for grp in (k2, ws, mk) for e in grp.values() if isinstance(e, dict) and 'rebuilt_law_x' in e)


def prod_alone(d):
    """||P_x/(ikU(y) + r_b)||_w/||q_x||_w - 1 in per cent = gain_first_order_x/gain_x - 1 (lag_decomposition.json: both
    gains carry the same ||P_x||_w/r_b, which cancels); r_b the real band rate of each scalar's uniform member, U(y)
    local. lag_decomposition.json holds two runs, the R6 wavenumber sweep and the R1 heated wall at twelve wavenumbers;
    the rows are selected by run and stored kh and asserted, eight rows: m = 1, m = 6 and the heated wall of the sweep
    and the heated wall of the twelve-wavenumber run at kh = 0.5 and 1 (the long waves of R1 are not in that file)."""
    assert sorted(d['wavenumber']) == ['wall_twelve_wavenumbers', 'wavenumber_sweep'], sorted(d['wavenumber'])
    rows = {(g, c): 100 * (med(e['gain_first_order_x']) / med(e['gain_x']) - 1)
            for g, grp in d['wavenumber'].items() for c, e in grp.items() if e.get('kh') in (0.5, 1.0)}
    assert sorted(rows) == sorted([('wall_twelve_wavenumbers', 'wall_k1'), ('wall_twelve_wavenumbers', 'wall_k2')]
                                  + [('wavenumber_sweep', f'{f}_k{k}') for f in ('dev1', 'dev6', 'wall_dev') for k in ('0p5', '1')]), sorted(rows)
    return span(list(rows.values()))


def own_uniform(d, which):
    """Sec. IV B: extrema of the rebuilt streamwise error over the 48 observations m = 1-8 x R1-R6 at kh = 2,
    Re_tau = 180. which = 'bounded': the real local rate of each profile's own uniform member bounded by zero and three
    times that member's real band rate (conventional_rate.json rebuilt_own_uniform_x); 'conventional': r_0
    (rebuilt_conventional_x). conventional_rate.json stores the extrema over the six realizations of each profile;
    partner_rate_checks.json recomputes the 48 observations from the moments, and the two must agree; the
    Re_tau = 395 control is outside the sample."""
    conv, prc = d
    a9key = dict(bounded='rebuilt_own_uniform_x', conventional='rebuilt_conventional_x')[which]
    lo = min(conv['kh2'][c][a9key]['error']['min'] for c in DEV)
    hi = max(conv['kh2'][c][a9key]['error']['max'] for c in DEV)
    obs = prc['observations']
    assert len(obs) == 48 and {(o['label'], o['profile']) for o in obs} == {(f'R{i}', m) for i in range(1, 7) for m in range(1, 9)}
    assert all(o['kh'] == 2.0 and abs(o['re_tau'] - 180.0) < 1e-9 for o in obs)
    vals = [o[f'{which}_error'] for o in obs]
    assert abs(min(vals) - lo) < 1e-12 and abs(max(vals) - hi) < 1e-12, (min(vals), lo, max(vals), hi)
    assert all(not c['inside_printed_sample'] and c['re_tau'] > 300 for c in prc['controls'])
    return (lo, hi)


def wall_rebuilt(d):
    s180, conv, s395 = d
    mk = conv['wavenumber']['wall_twelve_wavenumbers']
    v = [c['rebuilt_error_x'] for c in cases(s180, True).values()]
    v += [med(mk[c]['rebuilt_conventional_x']['error']) for c in mk if c.startswith('wall_k')]
    v += [c['rebuilt_error_x'] for c in cases(s395, True).values()]
    return span(v)


def collapse_rows(d):
    rows = [c for c in d['cases'].values() if 'collapse_gain_x' in c]
    return checked(rows, len(rows) == len(d['cases']), 'every Re_tau = 395 case has its recorded collapse values')


def adv_y(d, names):
    return span([d['cases'][c]['ALG|error_y'] / d['cases'][c]['REL-CONV|error_y'] for c in names])


def coupled_wall(d, form):
    """The coupled table of wall_heat_flux.json holds the R1 heated wall at twelve wavenumbers only
    (wall_twelve_wavenumbers: wall_k1 ... wall_k12, kh = 0.5 ... 6), with every closure calibrated on that run's
    uniform member; the six waves with kh <= 3 (asserted)."""
    t = d['coupled']['table']
    assert all(k.split('|')[0].startswith('wall_k') for k in t), 'coupled table of wall_heat_flux.json: the twelve-wavenumber run only'
    v = [v['flux_y'] for k, v in t.items() if k.endswith(f'|{form}') and v['kh'] <= 3]
    assert len(v) == 6, len(v)
    return span(v)


def src_err(model):
    return lambda d: span([c[f'{model}|error_y'] for s in d for k, c in s['cases'].items() if k.startswith('src')])


def interval(d):
    return [c for c in d['checks'] if c['key'] == 'closures_interval'][0]


def interval_top(d):
    """The upper end of the recorded closure-error interval, read from the recorded clause and checked against
    every row it bounds from above (error - above_by)."""
    ck = interval(d)
    top = float(re.search(r'and (\d+(?:\.\d+)?)\s*$', ck['clause']).group(1))
    ends = [m[2] - m[5] for m in ck['misses'] if m[4] == 'above' and m[3] < top]
    return checked(top, all(abs(e - top) < 1e-9 for e in ends), 'clause bound = error - above_by of the rows above')


def wall_amp(d, model):
    w = d['runs']['re_tau_395']['waves']
    return [w[k]['models'][model]['amplitude_ratio'] for k in w if model in w[k]['models']]


def wall_phase(d, model):
    w = d['runs']['re_tau_395']['waves']
    return [w[k]['models'][model]['phase_difference'] for k in w if model in w[k]['models']]


def interior(d, models):
    v = []
    for run in ('wall_twelve_wavenumbers', 'long_waves', 're_tau_395'):
        for e in d['runs'][run]['waves'].values():
            v += [e['models'][m]['interior_error_x'] for m in models if m in e['models'] and 'interior_error_x' in e['models'][m]]
    return span(v)


def calibration_coefficients(d, key):
    return span([d['coefficients'][key][h][0] for h in CALIBRATION_HEIGHTS])


def calibration_profile(files, key):
    """Range over y+ = 10-55 of the median coefficient profile that Fig. 9(b,c) draws (calibration_identifiability.npz),
    its two ends interpolated as calibration_identifiability.py interpolates its five heights; the five values of
    calibration_identifiability.json must lie on the profile (the range of the five heights alone misses the peak of
    the sum fit at y+ = 28.3)."""
    d, z = files
    y, v = z['y_plus'], z[key.replace('|', '__') + '__median']
    for h in CALIBRATION_HEIGHTS:
        checked(h, abs(float(np.interp(float(h), y, v)) - d['coefficients'][key][h][0]) < 1e-12, 'calibration height on the drawn profile')
    lo, hi = float(CALIBRATION_HEIGHTS[0]), float(CALIBRATION_HEIGHTS[-1])
    return span([float(x) for x in v[(y > lo) & (y < hi)]] + [float(np.interp(lo, y, v)), float(np.interp(hi, y, v))])


def every_realization(v):
    """(smallest, largest) single-realization value of a statistic over R1-R6, not its median"""
    return checked((v['min'], v['max']), v['n'] == 6, 'six realizations')


def pr_key(d, pr_value):
    keys = [k for k in d['prandtl'] if k.startswith('180|') and abs(float(k.split('|')[1]) - pr_value) < 1e-12]
    return checked(keys[0], len(keys) == 1, f'one Prandtl record at Pr = {pr_value}')


def pr_ratio(d, key):
    p = d['prandtl'][key]
    return [p['s_x2'][i] / p['c_x'][i] for i in range(len(p['c_x']))]   # expression over measured, five reporting heights


def rapid(comp):
    def get(d):
        return [abs(med(d['kh2'][c][f'share_rapid_{comp}_force'])) for c in REF + DEV + ['wall_ref', 'wall_dev']]
    return get



# --- numbers printed in words (the abstract allows four numerals), derived from the same entries as their numerals
import numbers_fig07 as _F7          # noqa: E402  (src/numbers is on sys.path when write_numbers.py loads a registry)
_E7 = {e['name']: e for e in _F7.ENTRIES}
_UNITS = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten', 'eleven', 'twelve',
          'thirteen', 'fourteen', 'fifteen', 'sixteen', 'seventeen', 'eighteen', 'nineteen']
_FRACTIONS = [(0.1, 'a tenth'), (0.2, 'a fifth'), (0.25, 'a quarter'), (1 / 3, 'a third'), (0.5, 'a half')]


def words(n):
    n = int(n)
    if n < 20:
        return _UNITS[n]
    if n % 1000 == 0 and n // 1000 < 20:
        return f'{_UNITS[n // 1000]} thousand'
    if n % 100 == 0 and n // 100 < 20:
        return f'{_UNITS[n // 100]} hundred'
    raise ValueError(f'no word form for {n}')


def pair7(lo, hi):
    a, b = _E7[lo], _E7[hi]
    assert a['file'] == b['file'], (lo, hi)
    return a['file'], (lambda d: (a['key'](d), b['key'](d)))


def fraction_bound(v):
    dev = max(abs(1 - v[0]), abs(v[1] - 1))
    return [t for f, t in _FRACTIONS if dev <= f][0]

ENTRIES = [
    # ---------------------------------------------------------------- II A: wavelengths and the dimensional example
    dict(name='nTxWallLamLow', file=[LONG_WAVES, CONVENTIONAL], key=wall180_lambdas, fmt=big,
         note='heated wall at Re_tau = 180: wavelengths lambda+ = 2 pi Re_tau/kh of the long-wave run and of the twelve-wavenumber run'),
    dict(name='nTxWallLamHigh', file=SECOND_RE, key=lambda d: span([lam(395, c['kh']) for c in cases(d, True).values()]), fmt=big,
         note='heated wall at Re_tau = 395'),
    dict(name='nTxBulkLamHigh', file=SECOND_RE, key=lambda d: span([lam(395, c['kh']) for c in cases(d, False).values()]), fmt=big,
         note='bulk cases at Re_tau = 395'),
    dict(name='nDxUtau', file=TC, key='dimensional_example/u_tau_m_per_s', fmt='{:.1f}', note='example friction velocity in air, m/s'),
    dict(name='nDxWallUnitMm', file=TC, key='dimensional_example/wall_unit_mm', fmt='{:.2f}', note='one wall unit in that example, mm'),
    dict(name='nDxLamMinMm', file=TC, key='dimensional_example/lambda_min_mm', fmt='{:.0f}', note='shortest sampled wavelength in that example, mm'),
    dict(name='nDxLamMaxM', file=TC, key='dimensional_example/lambda_max_m', fmt='{:.1f}', note='longest sampled wavelength in that example, m'),
    # ---------------------------------------------------------------- II D: refined grid, half box
    dict(name='nTxFineAmpPct', file=BB, key=lambda d: up(100 * max(abs(w['amplitude_ratio'] - 1) for w in fine(d)), 1), fmt='{:.1f}',
         note='refined over production grid: largest change of the heated-wall heat-flux amplitude, twelve wavenumbers, per cent, outward'),
    dict(name='nTxFinePhaseDeg', file=BB, key=lambda d: up(max(abs(w['phase_difference']) for w in fine(d)), 1), fmt='{:.1f}',
         note='same, phase, degrees, outward'),
    dict(name='nTxFineRateLowPct', file=BB, key=lambda d: checked(span([100 * (1 - w[f'raw_rate_{c}'][0] / w[f'raw_rate_{c}'][1]) for w in fine(d) for c in 'xy']),
                                                                  all(w[f'raw_rate_{c}'][0] < w[f'raw_rate_{c}'][1] for w in fine(d) for c in 'xy'), 'every refined-grid band rate lower'),
         fmt='{:.0f}', note='band removal rates of the heated wall on the refined grid below those of the production grid, per cent, both components'),
    dict(name='nTxFineRatioChange', file=BB, key=lambda d: up(max(abs(w[f'rate_{c}'][0] - w[f'rate_{c}'][1]) for w in fine(d) for c in 'xy'), 2), fmt='{:.2f}',
         note='largest change of their ratio to the conventional rate, outward'),
    dict(name='nTxHalfBoxUuPct', file=BB, key=lambda d: 100 * d['small_box']['small']['against_production_mean']['uu'], fmt='{:.1f}',
         note='box of half the size against the mean of the six production realizations: <uu>, per cent of its peak'),
    dict(name='nTxHalfBoxQxPct', file=BB, key=lambda d: 100 * d['small_box']['small']['against_production_mean']['qx'], fmt='{:.1f}',
         note='same, streamwise flux'),
    # ---------------------------------------------------------------- I and III: uniform heating
    dict(name='nTxCxWithinPct', file=KASAGI, key=lambda d: math.ceil(100 * max(abs(x) for x in d['summary']['c_x_largest_departure_from_2p3_nine']) - 1e-9), fmt='{:d}',
         note='largest departure of c_x from 2.3 at the reporting heights of the nine databases, per cent, outward'),
    dict(name='nTxBorrowedEps', file=SIMILARITY, key=lambda d: checked(span([-100 * x for x in d['summary']['coefficient_change_when_the_dissipation_rate_is_borrowed_K180']]),
                                                               all(x < 0 for x in d['summary']['coefficient_change_when_the_dissipation_rate_is_borrowed_K180']), 'borrowing lowers c_x at every height'),
         fmt='{:.1f}', note='Kawamura 180: c_x lowered by the dissipation rate of Lee and Moser in place of its own, per cent, five heights'),
    dict(name='nTxHeightTen', file=SIMILARITY, key=lambda d: checked(d['points'][1], d['points'][1] == 10, 'reporting height'), fmt='{:d}', note='reporting height of stress_budget_similarity.json'),
    dict(name='nTxHeightTwenty', file=SIMILARITY, key=lambda d: checked(d['points'][3], d['points'][3] == 20, 'reporting height'), fmt='{:d}', note='reporting height of stress_budget_similarity.json'),
    dict(name='nTxHeightHundred', file=SIMILARITY, key=lambda d: checked(d['points'][7], d['points'][7] == 100, 'reporting height'), fmt='{:d}', note='reporting height of stress_budget_similarity.json, upper end of the inner profile error'),
    dict(name='nTxStressPairsExceed', file=BUDGETS, key='summary/exceeds_both_residuals', fmt='{:d}',
         note='database-height pairs with their own velocity budgets in which the departure exceeds both budget residuals'),
    dict(name='nTxStressPairs', file=BUDGETS, key='summary/own_velocity_budget_pairs', fmt='{:d}', note='pairs with their own velocity budgets'),
    dict(name='nTxSchemeAtLeast', file=BUDGETS, key='summary/scheme_spread_at_least_departure', fmt='{:d}',
         note='two-scheme/three-grid comparisons in which the spread is at least the departure'),
    dict(name='nTxSchemePairs', file=BUDGETS, key='summary/scheme_pairs', fmt='{:d}', note='those comparisons'),
    dict(name='nTxLayerVarUuPct', file=SPREADS, key=lambda d: 100 * d['fig03_supports']['c_x_variation_5_30_grid_nine'], fmt='{:.0f}',
         note='variation of c_x on eps/<uu> across 5 <= y+ <= 30, grid points of the nine databases, per cent'),
    dict(name='nTxKVariationPct', file=SPREADS, key=lambda d: 100 * d['fig03_supports']['c_x_on_k_variation_5_30_grid_nine'], fmt='{:.0f}',
         note='same on eps/K'),
    dict(name='nTxPhaseThreshold', file=TC, key='conventions/removal_phase_threshold_deg', fmt='{:.0f}',
         note='phase from minus the flux beyond which a part supplies flux'),
    # ---------------------------------------------------------------- IV A: relaxation
    dict(name='nTxWallSlowPhase', file=NPZ, key=slow_wall('mean'), fmt=signed(1), note='heated wall, kh = 2: slow pressure from minus <u theta> at y+ = 2.21, six-realization mean'),
    dict(name='nTxWallSlowPhaseLo', file=NPZ, key=slow_wall('min'), fmt='{:.1f}', note='same, smallest realization'),
    dict(name='nTxWallSlowPhaseHi', file=NPZ, key=slow_wall('max'), fmt='{:.1f}', note='same, largest realization'),
    dict(name='nTxThermPhaseLong', file=REMOVAL, key=lambda d: checked(thermal('wall_k1', 'phase_x_force')(d), kh_of(d, 'wall_k1') == 0.5, 'kh = 0.5'), fmt=signed(0),
         note='heated wall, inside the thermal layer: phase of the streamwise removal from anti-phase, kh = 0.5'),
    dict(name='nTxThermPhaseShort', file=REMOVAL, key=lambda d: checked(thermal('wall_k12', 'phase_x_force')(d), kh_of(d, 'wall_k12') == 6.0, 'kh = 6'), fmt=signed(0), note='same, kh = 6'),
    dict(name='nTxThermQuadLong', file=REMOVAL, key=thermal('wall_k1', 'quadrature_x_force'), fmt='{:.2f}', note='part no real rate can represent there, kh = 0.5'),
    dict(name='nTxThermQuadShort', file=REMOVAL, key=thermal('wall_k12', 'quadrature_x_force'), fmt='{:.2f}', note='same, kh = 6'),
    dict(name='nTxWallRSix', file=CONVENTIONAL, key=lambda d: med(d['wavenumber']['wall_twelve_wavenumbers']['wall_k12']['over_conventional_x']), fmt='{:.2f}',
         note='band rate ratio of the heated wall at kh = 6, Re_tau = 180'),
    dict(name='nTxBootRange', file=[LONG_WAVES, SECOND_RE], key=lambda d: span([c['rate_bootstrap_x'] for s in d for c in cases(s, False).values()]), fmt=mixed(4, 3),
         note='block-bootstrap half-widths of the band rate ratio, bulk cases of the long-wave run and of re_tau_395 (72 h)'),
    dict(name='nTxBulkDepMax', file=[LONG_WAVES, SECOND_RE, CONVENTIONAL], key=lambda d: max(abs(x - 1) for x in bulk_ratios(d)), fmt='{:.3f}',
         note='largest departure from one of the bulk band rate ratio: long-wave run, re_tau_395 (72 h), kh = 2 realizations and wavenumber sweep'),
    dict(name='nTxBOneUnresolvedR', file=SECOND_RE, key=lambda d: checked(d['cases']['dev1_k1']['rate_over_conventional_x'],
                                                                   abs(d['cases']['dev1_k1']['rate_over_conventional_x'] - 1) < d['cases']['dev1_k1']['rate_bootstrap_x'], 'departure inside its half-width'),
         fmt='{:.3f}', note='m = 1, kh = 1, Re_tau = 395 (72 h): band rate ratio, departure from one smaller than its half-width'),
    dict(name='nTxBOneUnresolvedHw', file=SECOND_RE, key='cases/dev1_k1/rate_bootstrap_x', fmt='{:.3f}', note='its block-bootstrap half-width'),
    # ---------------------------------------------------------------- IV B: response
    dict(name='nTxShearShare', file=LAG, key=lambda d: (min(every_realization(d['kh2'][c]['shear_over_total_production_norm'])[0] for c in DEV),
                                                       max(every_realization(d['kh2'][c]['shear_over_total_production_norm'])[1] for c in DEV)), fmt='{:.2f}',
         note='shear production over total production by norm, eight profiles at kh = 2 in every one of R1-R6 (48 observations; the span of the eight medians is 0.19-0.23)'),
    dict(name='nTxLagFractionMax', file=CONVENTIONAL, key=lambda d: d['wavenumber']['wavenumber_sweep']['dev1_k4']['lag_behind_drive_x'] / 360.0, fmt='{:.2f}',
         note='lag of m = 1 behind its drive at kh = 4 (nReLagShortWave) as a fraction of the wavelength'),
    dict(name='nTxLawChange', file=CONVENTIONAL, key=lambda d: up(law_change(d), 2), fmt='{:.2f}',
         note='largest change of the rebuilt error when 2.3 eps/<uu> replaces r_0, every case of conventional_rate.json, outward'),
    dict(name='nTxOwnUniform', file=[CONVENTIONAL, 'partner_rate_checks.json'], key=lambda d: own_uniform(d, 'bounded'), fmt='{:.2f}',
         note='Sec. IV B: rebuilt streamwise error, G_x/(ikU(y) + r) with r the real local rate of each prescribed profile own '
              'uniform member bounded by zero and three times that member real band rate (conventional_rate.json '
              'rebuilt_own_uniform_x); extrema over the 48 observations m = 1-8 in R1-R6 at kh = 2, Re_tau = 180 (asserted '
              'against partner_rate_checks.json, which also holds the errors without the bound and the Re_tau = 395 '
              'control outside the sample)'),
    dict(name='nTxOwnUniformConv', file=[CONVENTIONAL, 'partner_rate_checks.json'], key=lambda d: own_uniform(d, 'conventional'), fmt='{:.2f}',
         note='Sec. IV B: the same 48 observations rebuilt with the conventional rate r_0 (conventional_rate.json rebuilt_conventional_x), extrema'),
    dict(name='nTxProdAlonePct', file=LAG, key=prod_alone, fmt='{:.0f}',
         note='Sec. IV B: ||P_x/(ikU(y) + r_b)||_w over ||q_x||_w, minus one, per cent; P_x total production, U(y) local, r_b the real band rate of each scalar uniform member (lag_decomposition.json gain_first_order_x over gain_x); the eight rows at kh = 0.5 and 1: R6 wavenumber sweep m = 1, m = 6, heated wall, and the R1 heated wall at twelve wavenumbers'),
    dict(name='nTxWallRebuilt', file=[LONG_WAVES, CONVENTIONAL, SECOND_RE], key=wall_rebuilt, fmt='{:.2f}',
         note='error of the heated-wall flux rebuilt from its drive: long-wave run, twelve-wavenumber run, re_tau_395 (72 h)'),
    # ---------------------------------------------------------------- IV C: second Reynolds number
    dict(name='nTxAvgHighFirst', file='validation_re_tau_395_blocks_1_16.json', key='averaging_time', fmt='{:.0f}',
         note='averaging time of the first comparison at Re_tau = 395 (blocks 1-16), h/u_tau'),
    dict(name='nTxCollapseCases', file=SECOND_RE, key=lambda d: len(collapse_rows(d)), fmt='{:d}', note='modulated cases at Re_tau = 395 compared at equal k+'),
    dict(name='nTxCollapseRateYMax', file=SECOND_RE, key=lambda d: max(abs(c['rate_over_conventional_y'] - c['collapse_rate_y']) for c in collapse_rows(d)), fmt='{:.3f}',
         note='largest wall-normal rate-ratio difference from the recorded value (72 h)'),
    dict(name='nTxWallAbove', file=SECOND_RE, key=lambda d: span([c['rate_over_conventional_x'] - c['collapse_rate_x'] for c in cases(d, True).values()]), fmt='{:.2f}',
         note='heated wall, Re_tau = 395 (72 h): streamwise band rate ratio above the recorded Re_tau = 180 value at the same k+'),
    # ---------------------------------------------------------------- V A: closure classes
    dict(name='nTxAdvYWall', file=SECOND_RE, key=lambda d: adv_y(d, ['wall_dev_k1', 'wall_dev_k2', 'wall_dev_k4', 'wall_dev_k9']), fmt='{:.1f}',
         note='wall-normal error without advection over that with it, heated wall, kh = 1-9, Re_tau = 395 (72 h)'),
    dict(name='nTxAdvYProf', file=LONG_WAVES, key=lambda d: adv_y(d, ['dev3_k1', 'dev7_k1', 'dev8_k1']), fmt=mixed(2, 1), note='same, m = 3, 7, 8 at kh = 1, Re_tau = 180'),
    dict(name='nTxEddWall', file=WALL, key=lambda d: coupled_wall(d, 'EDD'), fmt='{:.2f}', note='Sec. V A: coupled eddy diffusivity calibrated on the uniform member of the R1 heated wall at twelve wavenumbers (wall_heat_flux.py, wall_twelve_wavenumbers), wall-normal flux error at its six waves kh = 0.5-3'),
    dict(name='nTxRelWall', file=WALL, key=lambda d: coupled_wall(d, 'REL'), fmt='{:.2f}', note='same run and waves: coupled relaxation closure with the rate profiles and transport coefficients of the same uniform member (REL of wall_heat_flux.py)'),
    dict(name='nTxSrcEdd', file=[LONG_WAVES, SECOND_RE], key=src_err('EDD-PRT'), fmt='{:.2f}', note='volumetric source, wall-normal error with Pr_t = 0.85, both Reynolds numbers'),
    dict(name='nTxSrcRel', file=[LONG_WAVES, SECOND_RE], key=src_err('REL-CONV'), fmt='{:.2f}', note='same with the conventional rate profiles'),
    dict(name='nTxIntervalTop', file=STATEMENTS_180, key=interval_top, fmt='{:.2f}', note='upper end of the recorded closure-error interval'),
    dict(name='nTxIntervalMissLow', file=STATEMENTS_180, key=lambda d: len(interval(d)['misses']), fmt='{:d}', note='rows outside it at Re_tau = 180'),
    dict(name='nTxIntervalRowsLow', file=STATEMENTS_180, key=lambda d: interval(d)['n'], fmt='{:d}', note='rows scored at Re_tau = 180'),
    dict(name='nTxIntervalMissHighFirst', file=STATEMENTS_395_FIRST_HALF, key=lambda d: len(interval(d)['misses']), fmt='{:d}', note='rows outside it at Re_tau = 395, first 36 h'),
    dict(name='nTxIntervalMissHigh', file=STATEMENTS_395, key=lambda d: len(interval(d)['misses']), fmt='{:d}', note='rows outside it at Re_tau = 395, 72 h'),
    dict(name='nTxIntervalRowsHigh', file=[STATEMENTS_395, STATEMENTS_395_FIRST_HALF], key=lambda d: checked(interval(d[0])['n'], interval(d[0])['n'] == interval(d[1])['n'], 'same rows at 36 and 72 h'), fmt='{:d}',
         note='rows scored at Re_tau = 395 (the same on both records)'),
    # ---------------------------------------------------------------- V B: wall heat flux
    dict(name='nTxWallBandPct', file=TC, key=lambda d: 100 * d['conventions']['wall_flux_band'], fmt='{:.0f}', note='descriptive band of Fig. 8(a), per cent'),
    dict(name='nTxHalfWidthLevel', file=TC, key='conventions/half_width_percent', fmt='{:.0f}', note='percentile span of the DNS phase half-width, per cent'),
    dict(name='nTxInteriorEdd', file=BW, key=lambda d: interior(d, ('EDD', 'EDD-PRT')), fmt='{:.2f}', note='interior streamwise-flux error of the coupled eddy diffusivities'),
    dict(name='nTxWallTolPct', file='predictions_long_waves.json', key=lambda d: 100 * d['intervals']['wall_heat_flux']['amplitude_tolerance'], fmt='{:.0f}',
         note='recorded tolerance of the coupled wall heat flux, amplitude, per cent'),
    dict(name='nTxWallTolDeg', file='predictions_long_waves.json', key='intervals/wall_heat_flux/phase_tolerance_deg', fmt='{:.0f}', note='same, phase, degrees'),
    # ---------------------------------------------------------------- V C: calibration
    dict(name='nTxCorr', file=CALIBRATION, key=lambda d: (d['collinearity']['x|U']['correlation_min'], d['collinearity']['x|U']['correlation_max']), fmt='{:.3f}',
         note='correlation of the flux and its shear production over the uniform calibration cases'),
    dict(name='nTxSumC', file=[CALIBRATION, 'calibration_identifiability.npz'], key=lambda f: calibration_profile(f, 'x|U|SUM|c'), fmt=lambda v: f"{signed(2)(v[0])} to {v[1]:.2f}",
         note='rapid coefficient of the sum fit, median profile of Fig. 9(b) over y+ = 10-55 (the five heights alone give -0.19 to 1.85; the profile peaks at y+ = 28.3)'),
    dict(name='nTxSplitC', file=[CALIBRATION, 'calibration_identifiability.npz'], key=lambda f: calibration_profile(f, 'x|U|SPLIT|c'), fmt='{:.2f}',
         note='rapid coefficient from its measured part, median profile of Fig. 9(b) over the same range'),
    dict(name='nTxHeightFiftyFive', file=CALIBRATION, key=lambda d: checked(float(CALIBRATION_HEIGHTS[-1]), CALIBRATION_HEIGHTS[-1] in d['coefficients']['x|U|SUM|c'], 'calibration height'), fmt='{:.0f}', note='highest height of calibration_identifiability.json'),
    dict(name='nTxWallSplitU', file=CALIBRATION, key=lambda d: med(d['kh2']['wall_dev|x|U|SPLIT']['removal']), fmt='{:.3f}', note='heated wall, kh = 2: split fit on the uniform set, removal error'),
    dict(name='nTxWallOneU', file=CALIBRATION, key=lambda d: med(d['kh2']['wall_dev|x|U|ONE']['removal']), fmt='{:.3f}', note='one term, uniform set'),
    dict(name='nTxWallSplitJ', file=CALIBRATION, key=lambda d: med(d['kh2']['wall_dev|x|J|SPLIT']['removal']), fmt='{:.3f}', note='split fit with one modulated wavenumber'),
    dict(name='nTxWallOneJ', file=CALIBRATION, key=lambda d: med(d['kh2']['wall_dev|x|J|ONE']['removal']), fmt='{:.3f}', note='one term with one modulated wavenumber'),
    # ---------------------------------------------------------------- V D: higher Reynolds numbers
    dict(name='nTxConstPeakWithinPct', file=RATE_LAWS, key=lambda d: math.ceil(max(abs(100 * d['prediction']['table'][f'{g}|present180|CONST']['qx_peak']) for g in TG) - 1e-9), fmt='{:d}',
         note='two rate constants: largest peak streamwise-flux error over the twelve targets, per cent, outward'),
    dict(name='nTxConstInner', file=RATE_LAWS, key=lambda d: span([100 * d['prediction']['table'][f'{g}|present180|CONST']['qx_inner'] for g in TG]), fmt='{:.1f}',
         note='same: profile error over 5 <= y+ <= 100, per cent'),
    dict(name='nTxHoldHeight', file=RATE_LAWS, key='prediction/calibrations/present180/top', fmt='{:.0f}', note='height beyond which the coefficient profiles are held'),
    dict(name='nTxGate', file=RATE_LAWS, key=lambda d: span([100 * v['rms'] for k, v in d['prediction']['consistency_check'].items() if k != 'R4000']), fmt='{:.2f}',
         note='heat-balance residual (rms) of the target databases except Re_tau = 4000, per cent of the wall heat flux'),
    dict(name='nTxGateFourThousand', file=RATE_LAWS, key=lambda d: 100 * d['prediction']['consistency_check']['R4000']['rms'], fmt='{:.2f}', note='same, Re_tau = 4000'),
    dict(name='nTxConstWallAmpPct', file=BW, key=lambda d: up(100 * max(abs(x - 1) for x in wall_amp(d, 'REL-CONST')), 1), fmt='{:.1f}',
         note='two rate constants, coupled wall heat flux at Re_tau = 395 (72 h), six wavenumbers: amplitude, per cent, outward'),
    dict(name='nTxConstWallPhase', file=BW, key=lambda d: up(max(abs(x) for x in wall_phase(d, 'REL-CONST')), 1), fmt='{:.1f}', note='same, phase, degrees, outward'),
    # ---------------------------------------------------------------- VI: limitations
    dict(name='nTxOuterCx', file=RATE_LAWS, key=lambda d: span([v for db in d['rate_laws']['tables']['x <uu>/eps'].values() for i, v in enumerate(db) if i >= 7 and v is not None]), fmt='{:.2f}',
         note='c_x beyond y+ = 100, eight databases'),
    dict(name='nTxHalfProfPct', file=RATE_LAWS, key=lambda d: up(max(100 * d['prediction']['table'][f'{g}|present180|SHEAR']['qx_half'] for g in TG), 0), fmt='{:.0f}',
         note='coefficient profiles: largest streamwise-flux profile error over 5 <= y+ <= Re_tau/2, per cent, outward'),
    dict(name='nTxHalfConstPct', file=RATE_LAWS, key=lambda d: up(max(100 * d['prediction']['table'][f'{g}|present180|CONST']['qx_half'] for g in TG), 0), fmt='{:.0f}',
         note='same with the two rate constants'),
    dict(name='nTxPrLow', file=SIMILARITY, key=lambda d: float(pr_key(d, 0.4).split('|')[1]), fmt='{:g}', note='Prandtl number of the low Prandtl-number test of stress_budget_similarity.py'),
    dict(name='nTxPrHigh', file=SIMILARITY, key=lambda d: float(pr_key(d, 2.0).split('|')[1]), fmt='{:g}', note='Prandtl number of the high Prandtl-number test of stress_budget_similarity.py'),
    dict(name='nTxPrLowExcessPct', file=SIMILARITY, key=lambda d: up(100 * (max(pr_ratio(d, pr_key(d, 0.4))[1:]) - 1), 1), fmt='{:.1f}',
         note='expression over measured at Pr = 0.4, Kawamura 180, y+ = 10-30: largest excess, per cent, outward'),
    dict(name='nTxPrHighDeficitPct', file=SIMILARITY, key=lambda d: up(100 * (1 - min(pr_ratio(d, pr_key(d, 2.0))[1:])), 1), fmt='{:.1f}',
         note='same at Pr = 2: largest deficit'),
    dict(name='nTxRapidShareX', file=REMOVAL, key=lambda d: span([100 * x for x in rapid('x')(d)]), fmt='{:.0f}',
         note='rapid pressure share of the streamwise removal, kh = 2, every pair and the heated wall, per cent'),
    dict(name='nTxRapidShareYMax', file=REMOVAL, key=lambda d: math.floor(100 * max(rapid('y')(d))) + 1, fmt='{:d}', note='same, wall-normal: the next whole per cent above the largest (printed after under)'),
    # ---------------------------------------------------------------- words (abstract, introduction, conclusions)
    dict(name='nTxQuadFactorWords', file=pair7('nCcQuadAmpShortMin', 'nCcQuadAmpShortMax')[0], key=pair7('nCcQuadAmpShortMin', 'nCcQuadAmpShortMax')[1],
         fmt=lambda v: f'{words(round(v[0]))} to {words(round(v[1]))}', note='nCcQuadAmpShortMin--Max rounded to whole numbers, in words'),
    dict(name='nTxConstFractionWords', file=pair7('nCcConstAmpShortMin', 'nCcConstAmpShortMax')[0], key=pair7('nCcConstAmpShortMin', 'nCcConstAmpShortMax')[1],
         fmt=fraction_bound, note='smallest of a tenth, a fifth, a quarter, a third, a half bounding |nCcConstAmpShortMin/Max - 1|'),
    dict(name='nTxShortLamWords', file=pair7('nCcShortLamMin', 'nCcShortLamMax')[0], key=pair7('nCcShortLamMin', 'nCcShortLamMax')[1],
         fmt=lambda v: f'{words(round(v[0], -2))} to {words(round(v[1], -2))}', note='nCcShortLamMin--Max rounded to hundreds, in words'),
    dict(name='nTxReDbMaxWords', file='design_values.json', key='values/re_db_max/value', fmt=lambda v: words(round(v, -3)), note='nDsReDbMax rounded to thousands, in words'),
]
