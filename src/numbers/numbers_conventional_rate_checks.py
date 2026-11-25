"""Numbers from the checks of the conventional rate profile: results/conventional_rate_checks.json
(src/conventional_rate_checks.py).

One entry is printed (the height below which the clip of the conventional rate profile acts, Sec. II C, a bound
rounded outward); the others are recorded, not printed: they state what the printed definition implies for the
wall-normal band rate ratio and its collapse at the second Reynolds number.

  clip         Sec. II C: in the band the clip of r_0 to [0, 3 r_b] acts only on the wall-normal rate of the
               uniform-heat-flux scalar, from above, in every run of Table I, below this height
  conventions  the wall-normal band rate ratio of the Re_tau = 395 heated wall at kh = 13 with the raw and the bounded
               profile, the recorded Re_tau = 180 reference rebuilt with each, and the largest difference over the 13
               cases at 395 under either convention used at both Reynolds numbers (tolerance 0.05)
"""
import math

RATE_CHECKS = 'conventional_rate_checks.json'


def clip_bound(d):
    r = d['reference']
    assert not r['streamwise_clipped_anywhere'] and not r['wall_normal_below_zero_anywhere'], 'clip acts only on q_y, from above'
    assert r['wall_normal_clipped_in_every_run'] and r['n_runs'] == 13 and not r['undefined_in_band_anywhere'], r['n_runs']
    assert r['largest_clipped_height_up'] == math.ceil(r['largest_clipped_height'])
    return r['largest_clipped_height_up']


def conv(case, key):
    return lambda d: d['conventions']['cases'][case][key]


ENTRIES = [
    dict(name='nLeClipYMax', file=RATE_CHECKS, key=clip_bound, fmt='{:d}',
         note='Sec. II C: the clip of r_0 to [0, 3 r_b] acts in the band only on the wall-normal rate, from above, in every run of Table I, at '
              'y+ below this (largest clipped height 8.27, Re_tau = 395; 7.72 at Re_tau = 180; rounded outward)'),
    dict(name='nLeClipYLargest', file=RATE_CHECKS, key='reference/largest_clipped_height', fmt='{:.2f}',
         note='recorded: the largest band height at which the clip acts (Re_tau = 395)'),
    dict(name='nLeClipYLowest', file=RATE_CHECKS, key='reference/lowest_band_height', fmt='{:.2f}',
         note='recorded: the lowest band height at which the clip acts (Re_tau = 395)'),
    dict(name='nLeWallThirteenYRaw', file=RATE_CHECKS, key=conv('wall_dev_k13', 'R_raw'), fmt='{:.6f}',
         note='recorded: wall-normal band rate ratio, Re_tau = 395 heated wall at kh = 13, with the raw (unclipped) profile'),
    dict(name='nLeWallThirteenYBounded', file=RATE_CHECKS, key=conv('wall_dev_k13', 'R_bounded'), fmt='{:.6f}',
         note='recorded: the same with the bounded profile of Sec. II C (the scored value, prediction_scores_re_tau_395.json)'),
    dict(name='nLeWallThirteenRefRaw', file=RATE_CHECKS, key=conv('wall_dev_k13', 'reference_raw'), fmt='{:.6f}',
         note='recorded: the Re_tau = 180 reference at the same k+ rebuilt with the raw profile'),
    dict(name='nLeWallThirteenRefBounded', file=RATE_CHECKS, key=conv('wall_dev_k13', 'reference_bounded'), fmt='{:.6f}',
         note='recorded: the same with the bounded profile (the recorded reference, predictions_re_tau_395.json)'),
    dict(name='nLeConvRawMax', file=RATE_CHECKS, key='conventions/largest_difference/raw', fmt='{:.3f}',
         note='recorded: largest |R_y(395) - reference(180)| over the 13 cases at Re_tau = 395, raw profile at both Reynolds numbers (tolerance 0.05)'),
    dict(name='nLeConvBoundedMax', file=RATE_CHECKS, key='conventions/largest_difference/bounded', fmt='{:.3f}',
         note='recorded: the same with the bounded profile (the scored collapse, nClCollapseRateYMax)'),
]
