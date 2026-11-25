"""Numbers printed with Figure 6: comparison at equal k+ of the run at Re_tau = 395 (re_tau_395, blocks 1-32,
72 h/u_tau) with the runs at Re_tau = 180, and with the predictions recorded before the comparison
(data/dns_moments/recorded_predictions/predictions_re_tau_395.json). Tolerances are those of
predictions_re_tau_395.json:wall_unit_collapse (equal to those recorded for the first 36 h/u_tau,
predictions_re_tau_395_blocks_1_16.json); the bounds of the rebuilt error are those of both prediction files
(identical in kh). The values measured on the first 36 h/u_tau (blocks 1-16, the first comparison with the recorded
predictions) are kept beside the 72 h values in the entries with the suffix Prosp. Outcome counts of the recorded
statements are taken on the 36 h sample under the base name; their 72 h counterparts have the suffix Long.

The rate ratio is evaluated twice (response_profiles.residual_terms, used by long_run_profiles.py): on the
force-form removal D (the measured ratio R, which is scored) and on A - N, storage plus advection minus production,
transport and source covariance, that is with the imbalance of the force-form budget counted as removal. Their
difference, long_run_profiles_<run>.json:change_residual_as_removal_x = R(A - N) - R(D) = -Re<q, e>_w / sum w|q|^2 r0,
is positive in every case (it raises the ratio). The two heated-wall cases that miss the recorded tolerance are split
into the excess over the tolerance (|R - recorded| - tolerance), before and after counting the imbalance as removal,
and the deficit from one (1 - R). The difference between the two Reynolds numbers with the imbalance counted as
removal on both sides is long_run_profiles_re_tau_395.json:collapse_sensitivity (a sensitivity; the scores use R).
On 72 h/u_tau the heated-wall rate ratio also misses the tolerance at kh = 4 (by 0.0002).
"""
SECOND_RE = 'prediction_scores_re_tau_395.json'
PROFILES_395 = 'long_run_profiles_re_tau_395.json'
PROFILES_180 = 'long_run_profiles_long_waves.json'
PRED_395 = 'predictions_re_tau_395.json'
SECOND_RE_FIRST_HALF = 'prediction_scores_re_tau_395_blocks_1_16.json'          # the 36 h record (prospective test)
PROFILES_395_FIRST_HALF = 'long_run_profiles_re_tau_395_blocks_1_16.json'
PRED_395_FIRST_HALF = 'predictions_re_tau_395_blocks_1_16.json'


def collapse_dev(key, pkey):
    return lambda d: max(abs(r[key] - r[pkey]) for r in d['cases'].values() if r.get(pkey) is not None)


def rebuilt_fail(which):
    def f(d):
        v = [r['rebuilt_error_x'] for r in d['cases'].values() if r['kh'] >= 1 and r['rebuilt_error_x'] > 0.18]
        return min(v) if which == 'min' else (max(v) if which == 'max' else len(v))
    return f


ENTRIES = [
    dict(name='nSeTolRate', file=PRED_395, key='wall_unit_collapse/tolerance_rate', fmt='{:.2f}', note='recorded tolerance on the rate ratio'),
    dict(name='nSeTolGain', file=PRED_395, key='wall_unit_collapse/tolerance_gain', fmt='{:.2f}', note='recorded tolerance on the gain'),
    dict(name='nSeTolLag', file=PRED_395, key='wall_unit_collapse/tolerance_lag_deg', fmt='{:.0f}', note='recorded tolerance on the lag (deg)'),
    dict(name='nSeBound', file=PRED_395, key=lambda d: d['intervals']['rebuilt_from_drive_error_x']['interval_kh_1_and_above'][1], fmt='{:.2f}', note='recorded bound of the rebuilt error, kh >= 1'),
    dict(name='nSeGainDevMax', file=SECOND_RE, key=collapse_dev('gain_x', 'collapse_gain_x'), fmt='{:.2f}', note='largest |gain - recorded| at Re_tau = 395'),
    dict(name='nSeLagDevMax', file=SECOND_RE, key=collapse_dev('lag_x', 'collapse_lag_x'), fmt='{:.1f}', note='largest |lag - recorded| at Re_tau = 395 (deg)'),
    dict(name='nSeWallNineR', file=SECOND_RE, key='cases/wall_dev_k9/rate_over_conventional_x', fmt='{:.3f}', note='heated wall kh = 9, Re_tau = 395: rate ratio'),
    dict(name='nSeWallNinePred', file=SECOND_RE, key='cases/wall_dev_k9/collapse_rate_x', fmt='{:.3f}', note='same, recorded beforehand'),
    dict(name='nSeWallThirteenR', file=SECOND_RE, key='cases/wall_dev_k13/rate_over_conventional_x', fmt='{:.3f}', note='heated wall kh = 13, Re_tau = 395: rate ratio'),
    dict(name='nSeWallThirteenPred', file=SECOND_RE, key='cases/wall_dev_k13/collapse_rate_x', fmt='{:.3f}', note='same, recorded beforehand'),
    dict(name='nSeWallNineChange', file=PROFILES_395, key='cases/wall_dev_k9/change_residual_as_removal_x', fmt='{:+.3f}', note='heated wall kh = 9, Re_tau = 395: R(A - N) - R(D), the change of the rate ratio when the force-form budget imbalance is counted as removal (signed; positive raises R)'),
    dict(name='nSeWallThirteenChange', file=PROFILES_395, key='cases/wall_dev_k13/change_residual_as_removal_x', fmt='{:+.3f}', note='heated wall kh = 13, Re_tau = 395: same, signed'),
    dict(name='nSeWallNineReassigned', file=PROFILES_395, key='cases/wall_dev_k9/rate_ratio_residual_as_removal_x', fmt='{:.3f}', note='heated wall kh = 9, Re_tau = 395: R(A - N), the rate ratio with the imbalance counted as removal'),
    dict(name='nSeWallThirteenReassigned', file=PROFILES_395, key='cases/wall_dev_k13/rate_ratio_residual_as_removal_x', fmt='{:.3f}', note='heated wall kh = 13, Re_tau = 395: same'),
    dict(name='nSeBootMax', file=SECOND_RE, key=lambda d: max(r['rate_bootstrap_x'] for r in d['cases'].values()), fmt='{:.3f}', note='largest bootstrap half-width of the rate ratio at Re_tau = 395'),
    dict(name='nSeRebuiltFailMin', file=SECOND_RE, key=rebuilt_fail('min'), fmt='{:.3f}', note='smallest rebuilt error above the recorded bound at Re_tau = 395'),
    dict(name='nSeRebuiltFailMax', file=SECOND_RE, key=rebuilt_fail('max'), fmt='{:.3f}', note='largest rebuilt error above the recorded bound at Re_tau = 395'),
    dict(name='nSeRebuiltFailCount', file=SECOND_RE_FIRST_HALF, key=rebuilt_fail('n'), fmt='{:d}', note='number of Re_tau = 395 cases with kh >= 1 above the recorded bound [36 h record; 72 h in nSeRebuiltFailCountLong]'),
    dict(name='nSeRebuiltFailCountLong', file=SECOND_RE, key=rebuilt_fail('n'), fmt='{:d}', note='same count at 72 h (blocks 1-32)'),
    dict(name='nSeResidualBulkMinOne', file=PROFILES_395, key=lambda d: 100 * min(s['residual_over_removal_x'] for n, s in d['cases'].items() if not n.startswith('wall')), fmt='{:.2f}', note='Re_tau = 395 modulated bulk cases: budget residual over removal, smallest (per cent)'),
    dict(name='nSeResidualBulkMaxOne', file=PROFILES_395, key=lambda d: 100 * max(s['residual_over_removal_x'] for n, s in d['cases'].items() if not n.startswith('wall')), fmt='{:.2f}', note='same, largest (per cent)'),
    dict(name='nSeResidualBulkMinTwo', file=PROFILES_180, key=lambda d: 100 * min(s['residual_over_removal_x'] for n, s in d['cases'].items() if not n.startswith('wall')), fmt='{:.2f}', note='Re_tau = 180 continuation, modulated bulk cases: residual, smallest (per cent)'),
    dict(name='nSeResidualBulkMaxTwo', file=PROFILES_180, key=lambda d: 100 * max(s['residual_over_removal_x'] for n, s in d['cases'].items() if not n.startswith('wall')), fmt='{:.2f}', note='same, largest (per cent)'),
    dict(name='nSeResidualWallMaxOne', file=PROFILES_395, key=lambda d: 100 * max(s['residual_over_removal_x'] for n, s in d['cases'].items() if n.startswith('wall')), fmt='{:.2f}', note='Re_tau = 395 heated wall: residual, largest (per cent)'),
    dict(name='nSeChangeBulkMax', file=[PROFILES_395, PROFILES_180], key=lambda f: max(abs(s['change_residual_as_removal_x']) for d in f for n, s in d['cases'].items() if not n.startswith('wall')), fmt='{:.3f}', note='largest |R(A - N) - R(D)| over the modulated bulk cases of both runs (every value positive)'),
    dict(name='nSeResidualForceWallNineY', file=PROFILES_395, key=lambda d: 100 * d['cases']['wall_dev_k9']['residual_force_over_removal_y'], fmt='{:.2f}', note='heated wall kh = 9, Re_tau = 395, wall-normal budget: force-form imbalance over removal (per cent)'),
    dict(name='nSeResidualForceWallThirteenY', file=PROFILES_395, key=lambda d: 100 * d['cases']['wall_dev_k13']['residual_force_over_removal_y'], fmt='{:.2f}', note='same, kh = 13'),
    dict(name='nSeResidualObsWallNineY', file=PROFILES_395, key=lambda d: 100 * d['cases']['wall_dev_k9']['residual_over_removal_y'], fmt='{:.2f}', note='heated wall kh = 9, Re_tau = 395, wall-normal budget: residual in the scrambling-plus-diffusion form over removal (per cent)'),
    dict(name='nSeResidualObsWallThirteenY', file=PROFILES_395, key=lambda d: 100 * d['cases']['wall_dev_k13']['residual_over_removal_y'], fmt='{:.2f}', note='same, kh = 13'),
]

PRED_180 = 'predictions_long_waves.json'
LONG_WAVES = 'prediction_scores_long_waves.json'


def excess(case):
    def f(files):
        b, p = files
        r = b['cases'][case]
        return abs(r['rate_over_conventional_x'] - r['collapse_rate_x']) - p['wall_unit_collapse']['tolerance_rate']
    return f


ENTRIES += [
    dict(name='nSeWallNineExcess', file=[SECOND_RE, PRED_395], key=excess('wall_dev_k9'), fmt='{:.3f}', note='heated wall kh = 9, Re_tau = 395: |R - recorded| minus the recorded tolerance'),
    dict(name='nSeWallThirteenExcess', file=[SECOND_RE, PRED_395], key=excess('wall_dev_k13'), fmt='{:.3f}', note='heated wall kh = 13: same'),
    dict(name='nSeWallNineDeficit', file=SECOND_RE, key=lambda d: 1 - d['cases']['wall_dev_k9']['rate_over_conventional_x'], fmt='{:.3f}', note='heated wall kh = 9, Re_tau = 395: 1 - R'),
    dict(name='nSeWallThirteenDeficit', file=SECOND_RE, key=lambda d: 1 - d['cases']['wall_dev_k13']['rate_over_conventional_x'], fmt='{:.3f}', note='heated wall kh = 13: 1 - R'),
    dict(name='nSeWallNineBoot', file=SECOND_RE, key='cases/wall_dev_k9/rate_bootstrap_x', fmt='{:.3f}', note='heated wall kh = 9, Re_tau = 395: bootstrap half-width of R'),
    dict(name='nSeWallThirteenBoot', file=SECOND_RE, key='cases/wall_dev_k13/rate_bootstrap_x', fmt='{:.3f}', note='heated wall kh = 13: same'),
    dict(name='nSeBootMaxLow', file=LONG_WAVES, key=lambda d: max(r['rate_bootstrap_x'] for r in d['cases'].values()), fmt='{:.3f}', note='largest bootstrap half-width of R in the Re_tau = 180 continuation'),
    dict(name='nSeBoundLong', file=PRED_395, key=lambda d: d['intervals']['rebuilt_from_drive_error_x']['interval_below_kh_1'][1], fmt='{:.2f}', note='recorded bound of the rebuilt error, kh < 1 (both runs)'),
]


def excess_reassigned(case):
    def f(files):
        prof, p = files
        r = prof['collapse_sensitivity']['cases'][case]['x']
        return abs(r['measured_residual_as_removal'] - r['recorded']) - p['wall_unit_collapse']['tolerance_rate']
    return f


def sens(case, key):
    return lambda d: d['collapse_sensitivity']['cases'][case]['x'][key]


ENTRIES += [
    dict(name='nSeWallNineExcessReassigned', file=[PROFILES_395, PRED_395], key=excess_reassigned('wall_dev_k9'), fmt='{:.3f}', note='heated wall kh = 9, Re_tau = 395: excess over the recorded tolerance after counting the imbalance as removal'),
    dict(name='nSeWallThirteenExcessReassigned', file=[PROFILES_395, PRED_395], key=excess_reassigned('wall_dev_k13'), fmt='{:.3f}', note='heated wall kh = 13: same'),
    dict(name='nSeWallNineDiff', file=PROFILES_395, key=sens('wall_dev_k9', 'difference_measured'), fmt='{:+.3f}', note='heated wall kh = 9: measured R at Re_tau = 395 minus the recorded Re_tau = 180 reference at the same k+ (signed)'),
    dict(name='nSeWallThirteenDiff', file=PROFILES_395, key=sens('wall_dev_k13', 'difference_measured'), fmt='{:+.3f}', note='heated wall kh = 13: same'),
    dict(name='nSeWallNineBothDiff', file=PROFILES_395, key=sens('wall_dev_k9', 'difference_residual_as_removal_both'), fmt='{:+.3f}', note='heated wall kh = 9: the same difference with the imbalance counted as removal at both Reynolds numbers (a sensitivity, not a score)'),
    dict(name='nSeWallThirteenBothDiff', file=PROFILES_395, key=sens('wall_dev_k13', 'difference_residual_as_removal_both'), fmt='{:+.3f}', note='heated wall kh = 13: same'),
    dict(name='nSeWallNineRefChange', file=PROFILES_395, key=sens('wall_dev_k9', 'reference_change'), fmt='{:+.3f}', note='heated wall kh = 9: change of the Re_tau = 180 reference at the same k+ when its imbalances are counted as removal'),
    dict(name='nSeWallThirteenRefChange', file=PROFILES_395, key=sens('wall_dev_k13', 'reference_change'), fmt='{:+.3f}', note='heated wall kh = 13: same'),
]


def rate_misses(files):
    d, p = files
    tol = p['wall_unit_collapse']['tolerance_rate']          # the recorded tolerance, read from the predictions file
    return sum(1 for r in d['cases'].values() if r.get('collapse_rate_x') is not None and abs(r['rate_over_conventional_x'] - r['collapse_rate_x']) > tol)


ENTRIES += [
    # the heated wall at kh = 4 also misses the recorded tolerance at 72 h (1.1468 against 1.0966)
    dict(name='nSeWallFourR', file=SECOND_RE, key='cases/wall_dev_k4/rate_over_conventional_x', fmt='{:.3f}', note='heated wall kh = 4, Re_tau = 395 (72 h): rate ratio'),
    dict(name='nSeWallFourPred', file=SECOND_RE, key='cases/wall_dev_k4/collapse_rate_x', fmt='{:.3f}', note='same, recorded beforehand (the Re_tau = 180 value at the same k+)'),
    dict(name='nSeWallFourExcess', file=[SECOND_RE, PRED_395], key=excess('wall_dev_k4'), fmt='{:.4f}', note='heated wall kh = 4 (72 h): |R - recorded| minus the recorded tolerance (four decimals: 0.0002)'),
    dict(name='nSeWallFourChange', file=PROFILES_395, key='cases/wall_dev_k4/change_residual_as_removal_x', fmt='{:+.3f}', note='heated wall kh = 4 (72 h): R(A - N) - R(D)'),
    dict(name='nSeWallFourReassigned', file=PROFILES_395, key='cases/wall_dev_k4/rate_ratio_residual_as_removal_x', fmt='{:.3f}', note='heated wall kh = 4 (72 h): R(A - N)'),
    dict(name='nSeWallFourExcessReassigned', file=[PROFILES_395, PRED_395], key=excess_reassigned('wall_dev_k4'), fmt='{:.3f}', note='heated wall kh = 4 (72 h): excess over the tolerance after counting the imbalance as removal'),
    dict(name='nSeWallFourBoot', file=SECOND_RE, key='cases/wall_dev_k4/rate_bootstrap_x', fmt='{:.3f}', note='heated wall kh = 4 (72 h): bootstrap half-width of R'),
    dict(name='nSeRateMissCount', file=[SECOND_RE_FIRST_HALF, PRED_395_FIRST_HALF], key=rate_misses, fmt='{:d}', note='heated-wall cases whose streamwise rate ratio misses the recorded tolerance, 36 h record (kh = 9, 13); 72 h in nSeRateMissCountLong'),
    dict(name='nSeRateMissCountLong', file=[SECOND_RE, PRED_395], key=rate_misses, fmt='{:d}', note='same count at 72 h (kh = 4, 9, 13)'),
    # the 36 h record (prospective test), kept beside the 72 h values
    dict(name='nSeWallFourRProsp', file=SECOND_RE_FIRST_HALF, key='cases/wall_dev_k4/rate_over_conventional_x', fmt='{:.3f}', note='heated wall kh = 4, 36 h record: rate ratio (inside the tolerance)'),
    dict(name='nSeWallNineRProsp', file=SECOND_RE_FIRST_HALF, key='cases/wall_dev_k9/rate_over_conventional_x', fmt='{:.3f}', note='heated wall kh = 9, 36 h record: rate ratio'),
    dict(name='nSeWallThirteenRProsp', file=SECOND_RE_FIRST_HALF, key='cases/wall_dev_k13/rate_over_conventional_x', fmt='{:.3f}', note='heated wall kh = 13, 36 h record: rate ratio'),
    dict(name='nSeWallNineExcessProsp', file=[SECOND_RE_FIRST_HALF, PRED_395_FIRST_HALF], key=excess('wall_dev_k9'), fmt='{:.3f}', note='heated wall kh = 9, 36 h record: excess over the tolerance'),
    dict(name='nSeWallThirteenExcessProsp', file=[SECOND_RE_FIRST_HALF, PRED_395_FIRST_HALF], key=excess('wall_dev_k13'), fmt='{:.3f}', note='heated wall kh = 13, 36 h record: excess over the tolerance'),
    dict(name='nSeGainDevMaxProsp', file=SECOND_RE_FIRST_HALF, key=collapse_dev('gain_x', 'collapse_gain_x'), fmt='{:.3f}', note='largest |gain - recorded|, 36 h record'),
    dict(name='nSeLagDevMaxProsp', file=SECOND_RE_FIRST_HALF, key=collapse_dev('lag_x', 'collapse_lag_x'), fmt='{:.2f}', note='largest |lag - recorded|, 36 h record (deg)'),
    dict(name='nSeRebuiltFailMinProsp', file=SECOND_RE_FIRST_HALF, key=rebuilt_fail('min'), fmt='{:.3f}', note='smallest such error, 36 h record'),
    dict(name='nSeRebuiltFailMaxProsp', file=SECOND_RE_FIRST_HALF, key=rebuilt_fail('max'), fmt='{:.3f}', note='largest such error, 36 h record'),
]

