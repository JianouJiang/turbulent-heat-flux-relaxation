"""Numbers printed from the checks of the inputs of the recommended closure: results/closure_input_checks.json
(src/closure_input_checks.py).

Bounds printed after 'at most' or 'by more than' are rounded outward (function `up`); ranges of observed values are
rounded to the nearest printed digit. Method constants (the regularization of the channel eddy viscosity, the height
above which the eddy viscosity of the external targets is capped) are read from the same file, where the script
verifies them against the functions the analyses use.

  transport   Sec. V A: nu_t = max[0, -<uv>S/(S^2 + s0^2)] in the channel, the cells where it departs from -<uv>/S,
              and sigma_y from the quotient; the change of the tested results of the two-constant closure with it
  external    Sec. V D: the cap of nu_t on the external targets and the switch of the budget comparator at 0.8 h
  law         Sec. IV B: the change of the rebuilt-flux error when 2.3 eps/<uu> replaces the conventional rate,
              every modulated case of every simulation of Table I
  outer       Sec. VI: c_x at y+ >= 100 on the curves of Fig. 3(a,e)
  residual    Sec. III: the residual ceiling of the further data sets of Table II
  interval    Sec. V A: the wall-normal errors above 0.35 of the recorded error interval at Re_tau = 180
"""
import math

INPUT_CHECKS = 'closure_input_checks.json'
_UNITS = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten', 'eleven', 'twelve']


def up(x, nd):
    """A bound printed after 'within', 'at most' or 'under': rounded outward."""
    return math.ceil(x * 10 ** nd - 1e-9) / 10 ** nd


def words(n):
    n = int(n)
    assert 0 <= n < len(_UNITS), n
    return _UNITS[n]


def power_of_ten(v):
    e = math.log10(v)
    assert abs(e - round(e)) < 1e-12, v
    return f'10^{{{int(round(e))}}}'


def sens(key):
    return lambda d: d['sigma_y_sensitivity']['summary'][key]


ENTRIES = [
    # ---------------------------------------------------------------- V A: the channel eddy viscosity and sigma_i
    dict(name='nLcRegular', file=INPUT_CHECKS, key='transport_fit/regularization_s0_squared', fmt=power_of_ten,
         note='s0^2 of the channel eddy viscosity max[0, -<uv>S/(S^2 + s0^2)], S in u_tau/h (Calibration.nu_t, verified)'),
    dict(name='nLcNutDiffPct', file=INPUT_CHECKS, key=lambda d: 100 * d['transport_fit']['difference_threshold'], fmt='{:.0f}',
         note='threshold of the relative difference between the channel form and -<uv>/S, per cent'),
    dict(name='nLcNutDiffCellsWords', file=INPUT_CHECKS, key=lambda d: d['transport_fit']['cells_above_threshold'] if d['transport_fit']['cells_above_threshold_are_next_to_centreline'] else -1,
         fmt=words, note='number of lower-half cells of R1 where the two differ by more than that, all next to the centreline (in words)'),
    dict(name='nLcSigmaYQuotient', file=INPUT_CHECKS, key='transport_fit/sigma_y_quotient', fmt='{:.3f}',
         note='sigma_y of R1 with -<uv>/S in the fit instead of the channel form'),
    dict(name='nLcSigmaXQuotient', file=INPUT_CHECKS, key='transport_fit/sigma_x_quotient', fmt='{:.3f}',
         note='sigma_x of R1 with -<uv>/S (rounds as the channel form, 0.825)'),
    dict(name='nLcSigAll', file=INPUT_CHECKS, key=lambda d: up(max(sens(k)(d) for k in ('amplitude_x_change_max', 'error_x_change_max', 'amplitude_y_change_max', 'error_y_change_max')), 2), fmt='{:.2f}',
         note='largest change of any band amplitude ratio or profile error (both components) of the two-constant closure with sigma_y from the quotient, every modulated case at both Re_tau, outward'),
    dict(name='nLcSigX', file=INPUT_CHECKS, key=lambda d: up(max(sens('amplitude_x_change_max')(d), sens('error_x_change_max')(d)), 2), fmt='{:.2f}',
         note='largest change of the streamwise band amplitude ratio or profile error of the two-constant closure with sigma_y from the quotient, every modulated case at both Re_tau, outward'),
    dict(name='nLcSigErrY', file=INPUT_CHECKS, key=lambda d: up(sens('error_y_change_max')(d), 2), fmt='{:.2f}',
         note='same, wall-normal profile error, outward'),
    dict(name='nLcSigWallPct', file=INPUT_CHECKS, key=lambda d: up(100 * sens('wall_amplitude_change_max')(d), 1), fmt='{:.1f}',
         note='same, coupled wall heat flux amplitude over the DNS amplitude, per cent, outward'),
    dict(name='nLcSigWallDeg', file=INPUT_CHECKS, key=lambda d: up(sens('wall_phase_change_max_deg')(d), 1), fmt='{:.1f}',
         note='same, coupled wall heat flux phase, degrees, outward'),
    dict(name='nLcSigPeakPts', file=INPUT_CHECKS, key=lambda d: up(sens('targets_peak_change_points')(d), 1), fmt='{:.1f}',
         note='same, peak streamwise flux of the twelve uniformly heated targets, percentage points, outward'),
    dict(name='nLcSigNuPts', file=INPUT_CHECKS, key=lambda d: up(sens('targets_nusselt_change_points')(d), 1), fmt='{:.1f}',
         note='same, Nusselt number of the twelve targets, percentage points, outward'),
    # ---------------------------------------------------------------- V D: external targets
    dict(name='nLcCapFraction', file=INPUT_CHECKS, key='external_eddy_viscosity/cap_fraction_of_half_height', fmt='{:g}',
         note='height (in h) up to which the largest nu_t of an external target is taken as its cap, and of the switch of the budget comparator'),
    # ---------------------------------------------------------------- IV B: rate law in the rebuilt flux
    dict(name='nLcLawChangeAll', file=INPUT_CHECKS, key=lambda d: up(d['law_change']['largest_abs_change'], 2), fmt='{:.2f}',
         note='largest change of the rebuilt-flux error when 2.3 eps/<uu> replaces the conventional rate, every modulated case of every simulation of Table I, outward'),
    # ---------------------------------------------------------------- VI: outer layer
    dict(name='nLcOuterCx', file=INPUT_CHECKS, key=lambda d: tuple(d['outer_cx']['range']) if d['outer_cx']['every_curve_above_its_buffer_layer'] else None, fmt='{:.2f}',
         note='c_x at y+ >= 100 on the curves of Fig. 3(a,e), range (each curve above its buffer-layer values there)'),
    # ---------------------------------------------------------------- III: residual of the further data sets
    dict(name='nLcResFurtherOut', file=INPUT_CHECKS, key=lambda d: up(100 * d['residual_ceilings']['further_max'], 2), fmt='{:.2f}',
         note='largest <u theta> budget residual over removal, 5 <= y+ <= 30, the further data sets of Table II, per cent, outward'),
    # ---------------------------------------------------------------- V A: recorded error interval at 180
    dict(name='nLcIntervalAboveWords', file=INPUT_CHECKS, key=lambda d: d['interval_breaches']['n_above'] if d['interval_breaches']['above_all_wall_normal'] else -1, fmt=words,
         note='rows of the 180 interval miss that lie above 0.35, all wall-normal (in words)'),
    dict(name='nLcIntervalMFourQuarter', file=INPUT_CHECKS, key='interval_breaches/m4_kh_quarter', fmt='{:.2f}', note='wall-normal error, m = 4, kh = 0.25'),
    dict(name='nLcIntervalMFourOne', file=INPUT_CHECKS, key='interval_breaches/m4_kh_one', fmt='{:.2f}', note='wall-normal error, m = 4, kh = 1'),
    dict(name='nLcIntervalMEightOne', file=INPUT_CHECKS, key='interval_breaches/m8_kh_one', fmt='{:.2f}', note='wall-normal error, m = 8, kh = 1'),
]
