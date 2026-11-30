"""Numbers from the checks of the sign of the band rate ratio, the local extrema, the slow pressure next to the wall
and the closure ranking: results/sign_and_ranking_checks.json (src/sign_and_ranking_checks.py), except the
wall-normal grid range, read from results/rate_spreads.json (src/rate_spreads.py). Observed values and ranges are
rounded to the nearest printed digit; a bound printed after 'at most' would be rounded outward (none here).

  bulk      Sec. IV A: the sign of R - 1 for every bulk-heated case of Table I (99 cases): the measured band rate
            ratio R(D), the ratio with the force-form imbalance counted as removal, R(A - N), the percentile interval
            of R(D) from the block resampling of each run (common weights for the case and its conventional
            reference), and the two cases whose sign is not resolved, each with its reason
  local     Sec. IV A: the local ratio of the streamwise flux, m = 1-2 and the volumetric source, over every run of
            Table I at the heights of the lower-wall band kept by the gap mask; the half-size-box cell of the largest
            local ratio
  slow      Sec. IV A and Fig. 4: the heights below the band at which the slow pressure of all eight profiles supplies
            streamwise flux in all six realizations, and the height from which it removes flux at every retained
            height of the band
  fig7      Sec. V A: the wavenumber sweep of R6 at kh = 4, outside the two runs of Fig. 10(a): quadratic form and
            two-constant closure, streamwise band amplitude over the DNS
  ranking   Sec. V A: the rows of the recorded ranking statement the closure with the conventional rate profiles
            loses, the closure with two rate constants having the smallest of the five errors there
  stress    Sec. III: the measured rate over the removal rate of <uu> itself in the nine databases; the number of
            databases with their own <uu> budget (the 18 of 20 pairs); the wall-normal ratio over every grid point of
            10 <= y+ <= 60 drawn in Fig. 3(c)
"""
SIGN_CHECKS = 'sign_and_ranking_checks.json'
SPREADS = 'rate_spreads.json'
_UNITS = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten', 'eleven', 'twelve']


def words(n):
    n = int(n)
    assert 0 <= n < len(_UNITS), n
    return _UNITS[n]


def case(d, run, name):
    hit = [c for c in d['bulk_signs']['cases'] if c['run'] == run and c['case'] == name]
    assert len(hit) == 1, (run, name, len(hit))
    return hit[0]


def unresolved(reason):
    """The one bulk case whose sign is not resolved for the given reason (asserted single)."""
    def f(d):
        hit = [u for u in d['bulk_signs']['summary']['unresolved'] if u['reason'] == [reason]]
        assert len(hit) == 1, (reason, hit)
        return hit[0]
    return f


def unres(reason, key, index=None):
    def f(d):
        v = unresolved(reason)(d)[key]
        return v if index is None else v[index]
    return f


def mixed(nd_lo, nd_hi):
    return lambda v: f'{v[0]:.{nd_lo}f}--{v[1]:.{nd_hi}f}'


def r6_kh4(key, which):
    def f(d):
        cs = {n: c for n, c in d['fig7_selection']['r6_sweep']['cases'].items() if c['kh'] == 4.0 and n.startswith('dev')}
        v = [c[key] for c in cs.values()]
        assert len(v) == 2, cs.keys()
        return min(v) if which == 'min' else max(v)
    return f


def winners(tag):
    def f(d):
        r = d['ranking'][tag]
        assert r['rel_const_closer_than_rel_conv'] == r['losses'], tag           # pairwise: REL-CONST closer on every losing row
        assert set(r['five_way_winners']) <= {'REL-CONST', 'EDD-PRT'} and r['five_way_winners'].get('EDD-PRT', 0) == 1, r['five_way_winners']
        return r['five_way_winners']['REL-CONST']
    return f


def largest_departure(d):
    """The largest |R - 1| over the bulk cases, with the identity of its row asserted (R5, m = 7, kh = 2)."""
    c = max(d['bulk_signs']['cases'], key=lambda c: abs(c['R'] - 1))
    assert (c['realization'], c['case'], c['kh']) == ('R5', 'dev7', 2.0), (c['realization'], c['case'], c['kh'])
    v = d['bulk_signs']['summary']['largest_departure']
    assert abs(v - abs(c['R'] - 1)) < 1e-15, v
    return v


ENTRIES = [
    # ---------------------------------------------------------------- IV A: the sign of R - 1, every bulk case of Table I
    dict(name='nLdBulkN', file=SIGN_CHECKS, key='bulk_signs/summary/n_cases', fmt='{:d}',
         note='bulk-heated cases (prescribed profiles and free-mean source) of every run of Table I'),
    dict(name='nLdBulkResolved', file=SIGN_CHECKS, key='bulk_signs/summary/n_resolved', fmt='{:d}',
         note='of them, cases whose sign of R - 1 is resolved: percentile interval of R(D) excludes one and R(A - N) - 1 has the same sign'),
    dict(name='nLdBulkRes', file=SIGN_CHECKS, key=lambda d: [100 * x for x in d['bulk_signs']['summary']['residual_range']], fmt='{:.2f}',
         note='force-form budget imbalance of the streamwise flux over the removal, band norm, every bulk case of Table I, per cent (range)'),
    dict(name='nLdBulkHw', file=SIGN_CHECKS, key='bulk_signs/summary/half_width_range', fmt=mixed(4, 3),
         note='half-width of the 2.5-97.5 percentile interval of R(D), 60 block resamplings of each run (seed 20261123), every bulk case of Table I (range)'),
    dict(name='nLdBulkDepMax', file=SIGN_CHECKS, key=largest_departure, fmt='{:.3f}',
         note='largest |R - 1| over every bulk case of Table I (R5, m = 7 at kh = 2, R = 1.126141: the extreme of the 13% envelope; R7 and the half-size box lie inside; the identity of the row is asserted)'),
    dict(name='nLdBulkChange', file=SIGN_CHECKS, key='bulk_signs/summary/change_range', fmt='{:.4f}',
         note='R(A - N) - R(D), the rise of R when the imbalance is counted as removal, every bulk case of Table I (range; every one positive)'),
    dict(name='nLdBootPct', file=SIGN_CHECKS, key=lambda d: d['bulk_signs']['percentiles'][1] - d['bulk_signs']['percentiles'][0], fmt='{:.0f}',
         note='coverage of the percentile interval, per cent'),
    dict(name='nLdSignBudgetR', file=SIGN_CHECKS, key=unres('budget', 'R'), fmt='{:.3f}',
         note='the case whose sign is changed by the imbalance: R6 wavenumber sweep, m = 1, kh = 4, Re_tau = 180, measured R(D)'),
    dict(name='nLdSignBudgetLo', file=SIGN_CHECKS, key=unres('budget', 'interval', 0), fmt='{:.3f}', note='same case, lower end of the percentile interval of R(D)'),
    dict(name='nLdSignBudgetHi', file=SIGN_CHECKS, key=unres('budget', 'interval', 1), fmt='{:.3f}', note='same case, upper end'),
    dict(name='nLdSignBudgetRan', file=SIGN_CHECKS, key=unres('budget', 'R_residual_as_removal'), fmt='{:.3f}', note='same case, R(A - N): the imbalance counted as removal'),
    dict(name='nLdSignBudgetResPct', file=SIGN_CHECKS, key=lambda d: 100 * unresolved('budget')(d)['residual_force_over_removal'], fmt='{:.2f}',
         note='same case, force-form imbalance over the removal, per cent'),
    dict(name='nLdSignSampR', file=SIGN_CHECKS, key=unres('sampling', 'R'), fmt='{:.3f}',
         note='the case whose sign sampling does not resolve: second Re_tau run (72 h), m = 1, kh = 1, measured R(D)'),
    dict(name='nLdSignSampLo', file=SIGN_CHECKS, key=unres('sampling', 'interval', 0), fmt='{:.3f}', note='same case, lower end of the percentile interval'),
    dict(name='nLdSignSampHi', file=SIGN_CHECKS, key=unres('sampling', 'interval', 1), fmt='{:.3f}', note='same case, upper end'),
    dict(name='nLdSmallestResolved', file=SIGN_CHECKS, key='bulk_signs/summary/smallest_resolved_departure', fmt='{:.4f}',
         note='smallest |R - 1| among the resolved cases (R6 sweep, m = 6, kh = 0.5; record)'),
    # ---------------------------------------------------------------- IV A: local ratio over every run of Table I
    dict(name='nLdLocalMOneTwoMin', file=SIGN_CHECKS, key='local_extrema/extrema/m12_every_run/min/value', fmt='{:.2f}',
         note='local ratio of the streamwise flux outside the gaps, lower-wall band, m = 1 and 2, every run of Table I, smallest (R6 sweep, m = 1, kh = 4)'),
    dict(name='nLdLocalMOneTwoMax', file=SIGN_CHECKS, key='local_extrema/extrema/m12_every_run/max/value', fmt='{:.2f}',
         note='same, largest (half-size box, m = 1, kh = 2, y+ = 9.45)'),
    dict(name='nLdLocalSrcMin', file=SIGN_CHECKS, key='local_extrema/extrema/source_every_run/min/value', fmt='{:.2f}',
         note='same for the free-mean volumetric source (carried by the long waves of R1 and the second Re_tau run only), smallest'),
    dict(name='nLdLocalSrcMax', file=SIGN_CHECKS, key='local_extrema/extrema/source_every_run/max/value', fmt='{:.2f}', note='same, largest'),
    dict(name='nLdLocalSelectorMax', file=SIGN_CHECKS, key='local_extrema/extrema/m12_profile_selection/max/value', fmt='{:.2f}',
         note='m = 1 and 2 on the populations of the main runs (R1-R6, R6 sweep, the two long runs), largest: 1.10 (record)'),
    dict(name='nLdHalfBoxCellRatio', file=SIGN_CHECKS, key='local_extrema/half_box_cell/local_ratio', fmt='{:.3f}',
         note='the half-size-box cell of the largest local ratio (m = 1, kh = 2), local ratio (record)'),
    dict(name='nLdHalfBoxCellYplus', file=SIGN_CHECKS, key='local_extrema/half_box_cell/y_plus', fmt='{:.2f}', note='its height (record)'),
    # ---------------------------------------------------------------- IV A and Fig. 4: slow pressure next to the wall
    dict(name='nLdSlowSupplyLo', file=SIGN_CHECKS, key=lambda d: min(d['slow_supply']['supply_common_heights']), fmt='{:.2f}',
         note='lowest height at which every one of the eight profiles is retained and its slow pressure lies beyond +90 deg from -q_x in all six realizations (kh = 2, Re_tau = 180)'),
    dict(name='nLdSlowSupplyHi', file=SIGN_CHECKS, key=lambda d: max(d['slow_supply']['supply_common_heights']), fmt='{:.2f}',
         note='highest such height (contiguous run)'),
    dict(name='nLdSlowRemoveFrom', file=SIGN_CHECKS, key=lambda d: d['slow_supply']['remove_from_height'] if d['slow_supply']['wall_removes_at_every_retained_height'] else None, fmt='{:.2f}',
         note='height from which the slow pressure of all eight profiles removes streamwise flux (within +-90 deg in all six realizations) at every retained height up to the top of the band; the heated wall removes at every retained height'),
    dict(name='nLdSlowRemovePhase', file=SIGN_CHECKS, key='slow_supply/remove_phase_range_at_that_height_deg', fmt='{:.1f}',
         note='phase of the slow pressure from -q_x at that height, eight profiles and six realizations (deg, record)'),
    # ---------------------------------------------------------------- V A: the R6 sweep outside the sample of Fig. 10(a)
    dict(name='nLdRSixQuad', file=SIGN_CHECKS, key=lambda d: (r6_kh4('quad', 'min')(d), r6_kh4('quad', 'max')(d)), fmt='{:.1f}',
         note='R6 wavenumber sweep, kh = 4 (lambda+ = 283), m = 6 and m = 1: quadratic form fitted to the sweep\'s uniform-heat-flux scalar, streamwise band amplitude over the DNS (range)'),
    dict(name='nLdRSixConst', file=SIGN_CHECKS, key=lambda d: (r6_kh4('rel_const', 'min')(d), r6_kh4('rel_const', 'max')(d)), fmt='{:.2f}',
         note='same cases: the two-constant closure, given the DNS mean temperature, streamwise band amplitude over the DNS (range)'),
    dict(name='nLdFigSevenN', file=SIGN_CHECKS, key='fig7_selection/selection/n', fmt='{:d}',
         note='cases of the two runs of Fig. 10(a) with lambda+ <= 1508.5, joined by run and scalar between the quadratic form and the two-constant closure (record)'),
    # ---------------------------------------------------------------- V A: the five-closure ranking
    dict(name='nLdRankConstLow', file=SIGN_CHECKS, key=winners('long_waves'), fmt='{:d}',
         note='Re_tau = 180: losing rows of REL-CONV on which REL-CONST has the smallest of the five errors (REL-CONST is closer than REL-CONV on every losing row; the other, the source wall-normal error at kh = 1, goes to EDD-PRT)'),
    dict(name='nLdRankConstHighFirst', file=SIGN_CHECKS, key=winners('re_tau_395_blocks_1_16'), fmt='{:d}',
         note='same, Re_tau = 395, first 36 h (the other: source wall-normal error at kh = 4, EDD-PRT)'),
    dict(name='nLdRankConstHigh', file=SIGN_CHECKS, key=winners('re_tau_395'), fmt='{:d}',
         note='same, Re_tau = 395, full 72 h (the other: source wall-normal error at kh = 4, EDD-PRT)'),
    # ---------------------------------------------------------------- III: the nine databases
    dict(name='nLdOverUuNine', file=SIGN_CHECKS, key=lambda d: (d['unweighted_nine']['min']['ratio'], d['unweighted_nine']['max']['ratio']), fmt='{:.2f}',
         note='measured rate over the removal rate of <uu> itself, c_x/(s_d/W + 2 s_p), nine databases at y+ = 5, 10, 15, 20, 30 (Kasagi 150 at y+ = 30 to Kawamura 180 at y+ = 5)'),
    dict(name='nLdOwnBudgetDbWords', file=SIGN_CHECKS, key=lambda d: len(d['budget_pairs']['databases']), fmt=words,
         note='databases with their own <uu> budget behind the 18 of 20 pairs (Kasagi et al., Kawamura 180, 395, 640), in words'),
    dict(name='nLdRatioYGrid', file=SPREADS, key=lambda d: (d['fig03_supports']['ratio_y_10_60_grid']['min'], d['fig03_supports']['ratio_y_10_60_grid']['max']), fmt='{:.2f}',
         note='wall-normal rate over the removal rate of -<uv>, every grid point of 10 <= y+ <= 60 of the nine databases (Fig. 3(c)): Hoyas 500 at y+ = 15.2 to Kawamura 180 at y+ = 43.9'),
]
