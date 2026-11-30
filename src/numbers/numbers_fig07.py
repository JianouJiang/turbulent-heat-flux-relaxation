"""Numbers of Fig. 10 (closure classes) and its caption, from results/quadratic_form.json (src/quadratic_form.py),
results/prediction_scores_<run>.json (src/prediction_scores.py), results/closure_classes.json (src/closure_classes.py)
and results/quadratic_form_closure_classes.json. 'Short waves' means the sampled wavelengths 191 <= lambda+ <= 1508 of
both long runs (long_waves at Re_tau = 180; re_tau_395 at Re_tau = 395, blocks 1-32, 72 h/u_tau).
"""
import math

QUADRATIC = 'quadratic_form.json'
SCORES_180, SCORES_395 = 'prediction_scores_long_waves.json', 'prediction_scores_re_tau_395.json'
CLASSES = 'closure_classes.json'
QUADRATIC_CLASSES = 'quadratic_form_closure_classes.json'          # the quadratic form on the cases of closure_classes.py
RUNS = (('long_waves', 180.0), ('re_tau_395', 395.0))
SHORT = 1508.5


def lam(kh, re):
    return 2 * math.pi / kh * re


def quad_short(qf, key):
    return [c[key] for tag, re in RUNS for c in qf['runs'][tag]['cases'].values() if lam(c['kh'], re) <= SHORT]


def scores_short(bs, key):
    out = []
    for b, (tag, re) in zip(bs, RUNS):
        out += [c[key] for c in b['cases'].values() if lam(c['kh'], re) <= SHORT]
    return out


def scores_all(bs, key):
    return [c[key] for b in bs for c in b['cases'].values()]


def run_range(qf, tag, key):
    v = [c[key] for c in qf['runs'][tag]['cases'].values()]
    return (min(v), max(v))


def scores_range(b, key):
    v = [c[key] for c in b['cases'].values()]
    return (min(v), max(v))


def factor(b, comp):
    v = [c[f'ALG|error_{comp}'] / c[f'REL-CONV|error_{comp}'] for c in b['cases'].values() if c['kh'] >= 1]
    return (min(v), max(v))


def short_lambda(bs):
    """Wavelengths in wall units of the scored cases counted as short waves (lambda+ <= SHORT), both runs."""
    out = []
    for b, (tag, re) in zip(bs, RUNS):
        out += [lam(c['kh'], re) for c in b['cases'].values() if lam(c['kh'], re) <= SHORT]
    return out


def quad_classes(d, key, cases):
    v = [d['kh2'][c][key]['median'] for c in cases]
    return (min(v), max(v))


PROFILES = [f'dev{i}' for i in range(1, 9)]
NINE = PROFILES + ['wall_dev']


def classes_range(cl, closure, key):
    v = [cl['kh2'][f'{c}|{closure}'][key]['median'] for c in [f'dev{i}' for i in range(1, 9)] + ['wall_dev']]
    return (min(v), max(v))


def classes_profiles(cl, closure, key):
    v = [cl['kh2'][f'dev{i}|{closure}'][key]['median'] for i in range(1, 9)]
    return (min(v), max(v))


ENTRIES = [
    dict(name='nCcQuadCoefLow', file=QUADRATIC, key='runs/long_waves/coefficient', fmt='{:.3f}', note='quadratic form, coefficient fitted to the uniform-heat-flux scalar, Re_tau = 180'),
    dict(name='nCcQuadCoefHigh', file=QUADRATIC, key='runs/re_tau_395/coefficient', fmt='{:.3f}', note='same, Re_tau = 395'),
    dict(name='nCcQuadUniformErrXLow', file=QUADRATIC, key='runs/long_waves/uniform_error/0', fmt='{:.2f}', note='its streamwise profile error on that scalar, 180'),
    dict(name='nCcQuadUniformErrYLow', file=QUADRATIC, key='runs/long_waves/uniform_error/1', fmt='{:.2f}', note='wall-normal, 180'),
    dict(name='nCcQuadUniformErrXHigh', file=QUADRATIC, key='runs/re_tau_395/uniform_error/0', fmt='{:.2f}', note='streamwise, 395'),
    dict(name='nCcQuadUniformErrYHigh', file=QUADRATIC, key='runs/re_tau_395/uniform_error/1', fmt='{:.2f}', note='wall-normal, 395'),
    dict(name='nCcConstUniformErrXLow', file=QUADRATIC, key='runs/long_waves/uniform_control/REL-CONST/error_x', fmt='{:.2f}', note='two-rate-constant relaxation on the uniform-heat-flux scalar, streamwise, 180'),
    dict(name='nCcConstUniformErrXHigh', file=QUADRATIC, key='runs/re_tau_395/uniform_control/REL-CONST/error_x', fmt='{:.2f}', note='same, 395'),
    dict(name='nCcQuadAmpShortMin', file=QUADRATIC, key=lambda d: min(quad_short(d, 'amp_x')), fmt='{:.2f}', note='quadratic form, band amplitude ratio of the streamwise flux, min over 191 <= lambda+ <= 1508'),
    dict(name='nCcQuadAmpShortMax', file=QUADRATIC, key=lambda d: max(quad_short(d, 'amp_x')), fmt='{:.2f}', note='max over the same cases'),
    dict(name='nCcQuadPhaseShortMin', file=QUADRATIC, key=lambda d: min(quad_short(d, 'phase_x')), fmt='{:.0f}', note='phase lead of the quadratic form over the DNS, min, degrees'),
    dict(name='nCcQuadPhaseShortMax', file=QUADRATIC, key=lambda d: max(quad_short(d, 'phase_x')), fmt='{:.0f}', note='phase lead, max, degrees'),
    dict(name='nCcConstAmpShortMin', file=[SCORES_180, SCORES_395], key=lambda bs: min(scores_short(bs, 'REL-CONST|amplitude_x')), fmt='{:.2f}', note='two-rate-constant relaxation, band amplitude ratio, min over the same short waves'),
    dict(name='nCcConstAmpShortMax', file=[SCORES_180, SCORES_395], key=lambda bs: max(scores_short(bs, 'REL-CONST|amplitude_x')), fmt='{:.2f}', note='max over the same short waves'),
    dict(name='nCcConstAmpAllMax', file=[SCORES_180, SCORES_395], key=lambda bs: max(scores_all(bs, 'REL-CONST|amplitude_x')), fmt='{:.2f}', note='max over all 38 cases (m = 1, kh = 0.5, Re_tau = 395)'),
    dict(name='nCcAlgAmpShortMax', file=[SCORES_180, SCORES_395], key=lambda bs: max(scores_short(bs, 'ALG|amplitude_x')), fmt='{:.1f}', note='relaxation without advection, band amplitude ratio, max over the short waves'),
    dict(name='nCcQuadErrXLowMin', file=QUADRATIC, key=lambda d: run_range(d, 'long_waves', 'x')[0], fmt='{:.2f}', note='quadratic form, streamwise profile error, 25 cases at 180, min'),
    dict(name='nCcQuadErrXLowMax', file=QUADRATIC, key=lambda d: run_range(d, 'long_waves', 'x')[1], fmt='{:.2f}', note='max'),
    dict(name='nCcQuadErrXHighMin', file=QUADRATIC, key=lambda d: run_range(d, 're_tau_395', 'x')[0], fmt='{:.2f}', note='13 cases at 395, min'),
    dict(name='nCcQuadErrXHighMax', file=QUADRATIC, key=lambda d: run_range(d, 're_tau_395', 'x')[1], fmt='{:.2f}', note='max'),
    dict(name='nCcConstErrXLowMin', file=SCORES_180, key=lambda b: scores_range(b, 'REL-CONST|error_x')[0], fmt='{:.2f}', note='two-rate-constant relaxation, streamwise profile error, 180, min'),
    dict(name='nCcConstErrXLowMax', file=SCORES_180, key=lambda b: scores_range(b, 'REL-CONST|error_x')[1], fmt='{:.2f}', note='max'),
    dict(name='nCcConstErrXHighMin', file=SCORES_395, key=lambda b: scores_range(b, 'REL-CONST|error_x')[0], fmt='{:.2f}', note='395, min'),
    dict(name='nCcConstErrXHighMax', file=SCORES_395, key=lambda b: scores_range(b, 'REL-CONST|error_x')[1], fmt='{:.2f}', note='max'),
    dict(name='nCcAdvFactorXLowMin', file=SCORES_180, key=lambda b: factor(b, 'x')[0], fmt='{:.1f}', note='streamwise error without advection over that with it (conventional rate profiles), kh >= 1, 180, min'),
    dict(name='nCcAdvFactorXLowMax', file=SCORES_180, key=lambda b: factor(b, 'x')[1], fmt='{:.0f}', note='max'),
    dict(name='nCcAdvFactorXHighMin', file=SCORES_395, key=lambda b: factor(b, 'x')[0], fmt='{:.1f}', note='395, min'),
    dict(name='nCcAdvFactorXHighMax', file=SCORES_395, key=lambda b: factor(b, 'x')[1], fmt='{:.0f}', note='max'),
    dict(name='nCcAdvFactorXMin', file=[SCORES_180, SCORES_395], key=lambda bs: min(factor(b, 'x')[0] for b in bs), fmt='{:.1f}',
         note='streamwise error without advection over that with it, kh >= 1, min over both Reynolds numbers (the printed range)'),
    dict(name='nCcAdvFactorXMax', file=[SCORES_180, SCORES_395], key=lambda bs: max(factor(b, 'x')[1] for b in bs), fmt='{:.0f}',
         note='max over both Reynolds numbers'),
    dict(name='nCcAdvFactorYLowMin', file=SCORES_180, key=lambda b: factor(b, 'y')[0], fmt='{:.2f}', note='wall-normal, 180, min'),
    dict(name='nCcAdvFactorYLowMax', file=SCORES_180, key=lambda b: factor(b, 'y')[1], fmt='{:.1f}', note='wall-normal, 180, max'),
    dict(name='nCcAdvFactorYHighMin', file=SCORES_395, key=lambda b: factor(b, 'y')[0], fmt='{:.1f}', note='wall-normal, 395, min'),
    dict(name='nCcAdvFactorYHighMax', file=SCORES_395, key=lambda b: factor(b, 'y')[1], fmt='{:.1f}', note='wall-normal, 395, max'),
    dict(name='nCcVarRelMin', file=CLASSES, key=lambda d: classes_range(d, 'REL-ONE', 'variance_production_ratio')[0], fmt='{:.2f}', note='variance production over DNS, relaxation with the conventional rate profiles, kh = 2, eight profiles and the heated wall, min of medians'),
    dict(name='nCcVarRelMax', file=CLASSES, key=lambda d: classes_range(d, 'REL-ONE', 'variance_production_ratio')[1], fmt='{:.2f}', note='max'),
    dict(name='nCcVarRelUnifMin', file=CLASSES, key=lambda d: classes_range(d, 'REL', 'variance_production_ratio')[0], fmt='{:.2f}', note='variance production over DNS, relaxation with the rates of each pair uniform member, kh = 2, eight profiles and the heated wall, min of medians'),
    dict(name='nCcVarRelUnifMax', file=CLASSES, key=lambda d: classes_range(d, 'REL', 'variance_production_ratio')[1], fmt='{:.2f}', note='max'),
    dict(name='nCcVarAlgProfMin', file=CLASSES, key=lambda d: classes_profiles(d, 'ALG', 'variance_production_ratio')[0], fmt='{:.1f}', note='without advection, eight profiles, min of medians'),
    dict(name='nCcVarAlgProfMax', file=CLASSES, key=lambda d: classes_profiles(d, 'ALG', 'variance_production_ratio')[1], fmt='{:.1f}', note='max'),
    dict(name='nCcVarAlgNineMin', file=CLASSES, key=lambda d: classes_range(d, 'ALG', 'variance_production_ratio')[0], fmt='{:.1f}',
         note='without advection, the nine cases Fig. 10(d) plots (eight profiles and the heated wall), min of medians'),
    dict(name='nCcVarAlgNineMax', file=CLASSES, key=lambda d: classes_range(d, 'ALG', 'variance_production_ratio')[1], fmt='{:.1f}', note='max'),
    dict(name='nCcQuadMOneKFourAmp', file=QUADRATIC, key='runs/re_tau_395/cases/dev1_k4/amp_x', fmt='{:.2f}', note='quadratic form, m = 1, kh = 4, Re_tau = 395: band amplitude ratio'),
    dict(name='nCcQuadMOneKFourPhase', file=QUADRATIC, key='runs/re_tau_395/cases/dev1_k4/phase_x', fmt='{:.1f}', note='its phase lead, degrees'),
    dict(name='nCcQuadMOneKFourErr', file=QUADRATIC, key='runs/re_tau_395/cases/dev1_k4/x', fmt='{:.2f}', note='its streamwise profile error'),
    dict(name='nCcConstMOneKFourAmp', file=SCORES_395, key='cases/dev1_k4/REL-CONST|amplitude_x', fmt='{:.2f}', note='two-rate-constant relaxation, same case: amplitude ratio'),
    dict(name='nCcConstMOneKFourErr', file=SCORES_395, key='cases/dev1_k4/REL-CONST|error_x', fmt='{:.3f}', note='its streamwise profile error'),
    dict(name='nCcDbCoefFactorBuffer', file=QUADRATIC, key='databases/summary/streamwise_5_30/factor', fmt='{:.1f}', note='quadratic-form coefficient from <u theta> in twelve databases, max/min over 5 <= y+ <= 30'),
    dict(name='nCcDbCoefFactorOuter', file=QUADRATIC, key='databases/summary/streamwise_10_60/factor', fmt='{:.1f}', note='same over 10 <= y+ <= 60'),
    dict(name='nCcDbCxFactorBuffer', file=QUADRATIC, key='databases/summary/c_x_stress_budget_similarity_5_30/factor', fmt='{:.2f}', note='c_x of stress_budget_similarity.json (eight databases), max/min over 5 <= y+ <= 30'),
    # ---- measured endpoints of the short-wave set; the quadratic form on the cases of closure_classes.py
    dict(name='nCcShortLamMin', file=[SCORES_180, SCORES_395], key=lambda bs: min(short_lambda(bs)), fmt='{:.0f}',
         note='shortest sampled heating wavelength lambda+ of the two long runs (Re_tau = 395, kh = 13)'),
    dict(name='nCcShortLamMax', file=[SCORES_180, SCORES_395], key=lambda bs: max(short_lambda(bs)), fmt='{:.0f}',
         note='longest wavelength counted as a short wave (Re_tau = 180, kh = 0.75)'),
    dict(name='nCcQuadKTwoErrX', file=QUADRATIC_CLASSES, key=lambda d: quad_classes(d, 'error_x', NINE), fmt='{:.2f}',
         note='quadratic form at kh = 2 (cases of closure_classes.py), streamwise profile error, medians over R2-R6, nine cases (range)'),
    dict(name='nCcQuadKTwoErrY', file=QUADRATIC_CLASSES, key=lambda d: quad_classes(d, 'error_y', NINE), fmt='{:.2f}',
         note='same, wall-normal (range)'),
    dict(name='nCcQuadKTwoVar', file=QUADRATIC_CLASSES, key=lambda d: quad_classes(d, 'variance_production_ratio', NINE), fmt='{:.1f}',
         note='same, temperature-variance production over DNS (range)'),
    dict(name='nCcQuadKTwoAmpProf', file=QUADRATIC_CLASSES, key=lambda d: quad_classes(d, 'amplitude_x', PROFILES), fmt='{:.1f}',
         note='same, streamwise band amplitude ratio, eight prescribed profiles (range)'),
    dict(name='nCcQuadKTwoAmpWall', file=QUADRATIC_CLASSES, key='kh2/wall_dev/amplitude_x/median', fmt='{:.1f}',
         note='same, heated wall'),
    dict(name='nCcQuadKTwoCoef', file=QUADRATIC_CLASSES, key='summary/coefficient_range_R2_R6', fmt='{:.3f}',
         note='coefficient of the form fitted to the uniform-heat-flux scalar of each of R2-R6 (range)'),
    dict(name='nCcQuadKTwoMFiveErrX', file=QUADRATIC_CLASSES, key='kh2/dev5/error_x/median', fmt='{:.2f}',
         note='quadratic form, profile 5 at kh = 2: streamwise error (median), the one case where it is not the largest'),
    dict(name='nCcGgdhKTwoMFiveErrX', file=CLASSES, key='kh2/dev5|GGDH/error_x/median', fmt='{:.2f}',
         note='calibrated gradient diffusion, profile 5 at kh = 2: streamwise error (median)'),
    dict(name='nCcQuadKTwoNotLast', file=QUADRATIC_CLASSES, key=lambda d: sum(1 for c in NINE for k in ('error_x', 'error_y', 'variance_production_ratio')
                                                                 if d['ranking_among_nine_classes'][c][k] < 9), fmt='{:d}',
         note='number of (case, metric) pairs at kh = 2 where the quadratic form is not the worst of the nine classes'),
]
