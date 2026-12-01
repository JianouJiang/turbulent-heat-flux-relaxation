"""Numbers printed with Figure 7 (uniformly heated channels to Re_tau = 5000 predicted from the velocity statistics
of each target), from results/rate_laws_and_prediction.json (prediction.table, calibration present180) and
results/prediction_baselines.json.

Ranges are over the twelve targets (Kawamura 180-1020, Hoyas group 500-5000, Sapienza 550-4000); errors are
model over DNS minus one, in per cent. 'PRT' is the baseline of rate_laws_and_prediction.py: temperature and
<v theta> with Pr_t = 0.85, <u theta> by gradient diffusion with C_theta = 0.3.
"""
import re

PRED = 'rate_laws_and_prediction.json'
B = 'prediction_baselines.json'


# A6b records the selection limits and continuation in one producer-written field.
PROFILE_LIMITS = re.compile(
    r'profile on (?P<lower>[\d.]+) <= y\+ <= (?P<upper>[\d.]+); '
    r'held at its value at y\+ = (?P=lower) below and at y\+ = (?P=upper) above '
    r'\(fixed before scoring\); sensitivity: held beyond y\+ = (?P<sensitivity>[\d.]+)'
)


def profile_limit(field):
    def read(result):
        match = PROFILE_LIMITS.fullmatch(result['prt_profile']['continuation'])
        if match is None:
            raise ValueError('Unrecognized A6b Pr_t profile continuation')
        return float(match[field])
    return read


def spct(v):
    """signed per cent, one decimal, with a true minus sign in text mode"""
    t = f'{100 * v:+.1f}'
    return '\\ensuremath{-}' + t[1:] if t.startswith('-') else t


def over_targets(form, score):
    def f(d):
        t = d['prediction']['table']
        names = sorted({k.split('|')[0] for k in t})
        key = (lambda n: f'{n}|PRT') if form == 'PRT' else (lambda n: f'{n}|present180|{form}')
        v = [t[key(n)][score] for n in names]
        return min(v), max(v)
    return f


def lo(f):
    return lambda d: f(d)[0]


def hi(f):
    return lambda d: f(d)[1]


ENTRIES = [
    dict(name=name, file=B, key=profile_limit(field), fmt='{:g}', note=note)
    for name, field, note in (
        ('nHrPrtpYMin', 'lower', 'Pr_t calibration, lower sample-selection limit in wall units'),
        ('nHrPrtpYMax', 'upper', 'Pr_t calibration, upper sample-selection limit in wall units'),
        ('nHrPrtpYMaxAlt', 'sensitivity', 'Pr_t calibration, sensitivity upper limit in wall units'),
    )
]
for tag, form in (('Const', 'CONST'), ('Prof', 'SHEAR'), ('Budget', 'BUDGET'), ('Grad', 'PRT')):
    ENTRIES += [dict(name=f'nHr{tag}PeakMin', file=PRED, key=lo(over_targets(form, 'qx_peak')), fmt=spct,
                     note=f'peak <u theta> error, form {form} of rate_laws_and_prediction.py (calibration present180), twelve targets, smallest (%)'),
                dict(name=f'nHr{tag}PeakMax', file=PRED, key=hi(over_targets(form, 'qx_peak')), fmt=spct,
                     note=f'same, largest (%)')]
ENTRIES += [
    dict(name='nHrQuadPeakMin', file=B, key='quadratic_form/qx_peak_range/0', fmt=spct, note='quadratic form, peak <u theta> error, smallest (%)'),
    dict(name='nHrQuadPeakMax', file=B, key='quadratic_form/qx_peak_range/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrConstNuMin', file=B, key='nusselt_comparison/ranges/two_constants/0', fmt=spct, note='Nusselt error, two rate constants, smallest (%)'),
    dict(name='nHrConstNuMax', file=B, key='nusselt_comparison/ranges/two_constants/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrProfNuMin', file=B, key='nusselt_comparison/ranges/coefficient_profiles/0', fmt=spct, note='Nusselt error, coefficient profiles, smallest (%)'),
    dict(name='nHrProfNuMax', file=B, key='nusselt_comparison/ranges/coefficient_profiles/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrPrtNuMin', file=B, key='nusselt_comparison/ranges/prt_constant/0', fmt=spct, note='Nusselt error, Pr_t = 0.85, smallest (%)'),
    dict(name='nHrPrtNuMax', file=B, key='nusselt_comparison/ranges/prt_constant/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrPrtpNuMin', file=B, key='prt_profile_baseline/nusselt_error_range/0', fmt=spct, note='Nusselt error, Pr_t profile of the present Re_tau = 180 DNS (to y+ = 90, held beyond), smallest (%)'),
    dict(name='nHrPrtpNuMax', file=B, key='prt_profile_baseline/nusselt_error_range/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrPrtpSixtyMin', file=B, key='prt_profile_baseline/sensitivity_held_beyond_60/nusselt_error_range/0', fmt=spct, note='same, profile held beyond y+ = 60, smallest (%)'),
    dict(name='nHrPrtpSixtyMax', file=B, key='prt_profile_baseline/sensitivity_held_beyond_60/nusselt_error_range/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrVariantsNuMin', file=B, key='variants_24/overall/nusselt_error/0', fmt=spct, note='24 variants of the coefficient profiles, Nusselt error, smallest (%)'),
    dict(name='nHrVariantsNuMax', file=B, key='variants_24/overall/nusselt_error/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrVariantsPeakMin', file=B, key='variants_24/overall/qx_peak/0', fmt=spct, note='24 variants, peak <u theta> error, smallest (%)'),
    dict(name='nHrVariantsPeakMax', file=B, key='variants_24/overall/qx_peak/1', fmt=spct, note='same, largest (%)'),
    dict(name='nHrQuadCoefficient', file=B, key='quadratic_form/coefficient', fmt='{:.3f}', note='coefficient C of the quadratic form, from the present DNS'),
]
