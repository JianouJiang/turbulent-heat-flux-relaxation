"""Numbers printed with Figure 4 (phases of the removal and its parts, kh = 2, Re_tau = 180), from
results/removal_relaxation.{json,npz} (removal_relaxation.py), results/response_profiles.npz and
results/response_profile_checks.json.

Band phases: medians over R1-R6 of removal_relaxation.json:kh2.<case>.<key>.median, in degrees; 0 is exact
anti-phase with the reference (-q_i; for the rapid pressure of the streamwise flux, -P_S).

The local supply of streamwise flux by the slow pressure next to the wall, below the band of the statistics, is read
from the profiles Fig. 4 draws (removal_relaxation.npz: <case>__phase_slow_x__{mean,min,max}, mean and range over
R1-R6; response_profiles.npz: kh2__<case>__shown_x__all, the gap mask of Fig. 4). Supply heights: the retained
heights below y+ = 5 at which every one of the six realizations lies beyond +90 degrees from -q_x, for both cases
drawn (m = 1 and m = 6); they must be contiguous and start at the lowest retained height.
"""
import numpy as np
REMOVAL = 'removal_relaxation.json'
REMOVAL_NPZ = 'removal_relaxation.npz'
PROFILES_NPZ = 'response_profiles.npz'
PROFILE_CHECKS = 'response_profile_checks.json'
PROFILES = [f'dev{m}' for m in range(1, 9)]


def med(names, key, f):
    return lambda d: f(d['kh2'][n][key]['median'] for n in names)


def every(names, key, f):
    """smallest (f = min) or largest (f = max) single-realization value over R1-R6 of the named cases"""
    s = 'min' if f is min else 'max'

    def g(d):
        assert all(d['kh2'][n][key]['n'] == 6 for n in names), 'six realizations'
        return f(d['kh2'][n][key][s] for n in names)
    return g


def realization_range(d):
    keys = ('phase_x_force', 'phase_slow_x_force', 'phase_dissipation_x_force', 'phase_rapid_vs_shear_x_force',
            'phase_y_force', 'phase_rapid_y_force', 'phase_slow_y_force', 'phase_dissipation_y_force')
    return max(d['kh2'][n][k]['max'] - d['kh2'][n][k]['min'] for n in ('dev1', 'dev6', 'wall_dev') for k in keys)



def near_wall(files, case):
    """(y+, retained mask below y+ = 5, mean, min, max) of the slow-pressure phase relative to -q_x, kh = 2."""
    rem, pr = files
    yp = rem['y_plus']
    assert np.allclose(yp, pr['kh2__y_plus'])
    keep = pr[f'kh2__{case}__shown_x__all'].astype(bool) & (yp >= 1.0) & (yp < 5.0)
    return yp, keep, rem[f'{case}__phase_slow_x__mean'], rem[f'{case}__phase_slow_x__min'], rem[f'{case}__phase_slow_x__max']


def supply_heights(files):
    """retained heights below the band where all six realizations of m = 1 and m = 6 lie beyond +90 deg from -q_x"""
    common, first = None, []
    for case in ('dev1', 'dev6'):
        yp, keep, mean, rmin, rmax = near_wall(files, case)
        idx = set(np.where(keep & (rmin > 90.0))[0])
        common = idx if common is None else common & idx
        first.append(int(np.where(keep)[0].min()))
    common = sorted(common)
    assert common and common == list(range(common[0], common[-1] + 1)), 'supply heights not contiguous'
    assert first[0] == first[1] == common[0], 'supply does not start at the lowest retained height'
    return yp[common]


def at_lowest(case, stat):
    def f(files):
        yp, keep, mean, rmin, rmax = near_wall(files, case)
        j = int(np.where(keep)[0].min())
        return float({'mean': mean, 'min': rmin, 'max': rmax}[stat][j])
    return f


ENTRIES = [
    dict(name='nPhXTotalMin', file=REMOVAL, key=every(PROFILES, 'phase_x_force', min), fmt='{:.1f}', note='streamwise total removal from anti-phase with -q_x, eight profiles in every one of R1-R6 (48 observations), smallest (deg; the smallest of the eight medians is 4.8)'),
    dict(name='nPhXTotalMax', file=REMOVAL, key=every(PROFILES, 'phase_x_force', max), fmt='{:.1f}', note='same, largest (deg; the largest of the eight medians is 10.6)'),
    dict(name='nPhXTotalWall', file=REMOVAL, key='kh2/wall_dev/phase_x_force/median', fmt='{:.1f}', note='heated wall, streamwise total removal phase (deg)'),
    dict(name='nPhXSlowMin', file=REMOVAL, key=med(PROFILES, 'phase_slow_x_force', min), fmt='{:.1f}', note='slow pressure relative to -q_x, eight profiles, smallest median (deg)'),
    dict(name='nPhXSlowMax', file=REMOVAL, key=med(PROFILES, 'phase_slow_x_force', max), fmt='{:.1f}', note='same, largest (deg)'),
    dict(name='nPhXSlowWall', file=REMOVAL, key='kh2/wall_dev/phase_slow_x_force/median', fmt='{:.1f}', note='heated wall, slow pressure (deg)'),
    dict(name='nPhXDissMin', file=REMOVAL, key=med(PROFILES, 'phase_dissipation_x_force', min), fmt='{:.1f}', note='dissipation relative to -q_x, eight profiles, smallest (deg)'),
    dict(name='nPhXDissMax', file=REMOVAL, key=med(PROFILES, 'phase_dissipation_x_force', max), fmt='{:.1f}', note='same, largest (deg)'),
    dict(name='nPhXDissWall', file=REMOVAL, key='kh2/wall_dev/phase_dissipation_x_force/median', fmt='{:.1f}', note='heated wall, dissipation (deg)'),
    dict(name='nPhRapidShearLowMin', file=REMOVAL, key=med(PROFILES[:5], 'phase_rapid_vs_shear_x_force', min), fmt='{:.1f}', note='rapid pressure from anti-phase with P_S, m <= 5, smallest (deg)'),
    dict(name='nPhRapidShearLowMax', file=REMOVAL, key=med(PROFILES[:5], 'phase_rapid_vs_shear_x_force', max), fmt='{:.1f}', note='same, largest (deg)'),
    dict(name='nPhRapidShearHighMin', file=REMOVAL, key=med(PROFILES[5:], 'phase_rapid_vs_shear_x_force', min), fmt='{:.1f}', note='rapid pressure from anti-phase with P_S, m >= 6, smallest (deg)'),
    dict(name='nPhRapidShearHighMax', file=REMOVAL, key=med(PROFILES[5:], 'phase_rapid_vs_shear_x_force', max), fmt='{:.1f}', note='same, largest (deg)'),
    dict(name='nPhRapidShearWall', file=REMOVAL, key='kh2/wall_dev/phase_rapid_vs_shear_x_force/median', fmt='{:.1f}', note='heated wall, rapid pressure from anti-phase with P_S (deg)'),
    dict(name='nPhYTotalMin', file=REMOVAL, key=med(PROFILES, 'phase_y_force', min), fmt='{:.1f}', note='wall-normal total removal relative to -q_y, eight profiles, most negative (deg)'),
    dict(name='nPhYTotalMax', file=REMOVAL, key=med(PROFILES, 'phase_y_force', max), fmt='{:.1f}', note='same, least negative (deg)'),
    dict(name='nPhWallYTotal', file=REMOVAL, key='kh2/wall_dev/phase_y_force/median', fmt='{:.1f}', note='heated wall, wall-normal total removal including the harmonic pressure, relative to -q_y (deg)'),
    dict(name='nPhWallYHarmonicShare', file=REMOVAL, key='kh2/wall_dev/share_harmonic_y_force/median', fmt='{:.2f}', note='share of the harmonic pressure in the band wall-normal removal, heated wall'),
    dict(name='nPhWallYRapid', file=REMOVAL, key='kh2/wall_dev/phase_rapid_y_force/median', fmt='{:.0f}', note='heated wall, wall-normal rapid pressure relative to -q_y (deg): a source'),
    dict(name='nPhYRapidLowMin', file=REMOVAL, key=med(PROFILES[:5], 'phase_rapid_y_force', min), fmt='{:.0f}', note='wall-normal rapid pressure relative to -q_y, m <= 5, smallest (deg)'),
    dict(name='nPhYRapidLowMax', file=REMOVAL, key=med(PROFILES[:5], 'phase_rapid_y_force', max), fmt='{:.0f}', note='same, largest (deg)'),
    dict(name='nPhYSlowMin', file=REMOVAL, key=med(PROFILES, 'phase_slow_y_force', min), fmt='{:.0f}', note='wall-normal slow pressure relative to -q_y, eight profiles, most negative (deg)'),
    dict(name='nPhYSlowMax', file=REMOVAL, key=med(PROFILES, 'phase_slow_y_force', max), fmt='{:.0f}', note='same, least negative (deg)'),
    dict(name='nPhYDissMin', file=REMOVAL, key=med(PROFILES, 'phase_dissipation_y_force', min), fmt='{:.0f}', note='wall-normal dissipation relative to -q_y, eight profiles, smallest (deg)'),
    dict(name='nPhYDissMax', file=REMOVAL, key=med(PROFILES, 'phase_dissipation_y_force', max), fmt='{:.0f}', note='same, largest (deg)'),
    dict(name='nPhRapidYplus', file=PROFILE_CHECKS, key='rapid_pressure_m6/y_plus', fmt='{:.1f}', note='m = 6, kh = 2: grid height of the local rapid-pressure example (y+)'),
    dict(name='nPhRapidShearLocal', file=PROFILE_CHECKS, key='rapid_pressure_m6/relative_to_minus_shear_production/mean', fmt='{:.1f}',
         note='m = 6, kh = 2, y+ = 12.7: rapid pressure from anti-phase with the shear production, mean over R1-R6 (deg): it opposes that production'),
    dict(name='nPhRapidFluxLocal', file=PROFILE_CHECKS, key='rapid_pressure_m6/relative_to_minus_flux/mean', fmt='{:.1f}',
         note='same height: rapid pressure from anti-phase with the streamwise flux (deg): beyond 90, it supplies flux'),
    dict(name='nPhRealizationRangeMax', file=REMOVAL, key=realization_range, fmt='{:.1f}', note='largest R1-R6 range of the band phases of Fig. 4 (m = 1, m = 6, heated wall), deg'),
    # ---- slow pressure next to the wall, below the band of the statistics (Fig. 4(a, b))
    dict(name='nPhSlowSupplyLo', file=[REMOVAL_NPZ, PROFILES_NPZ], key=lambda f: float(supply_heights(f).min()), fmt='{:.2f}',
         note='lowest retained height where the slow pressure of m = 1 and m = 6 lies beyond +90 deg from -q_x in all six realizations (y+; the lowest retained height)'),
    dict(name='nPhSlowSupplyHi', file=[REMOVAL_NPZ, PROFILES_NPZ], key=lambda f: float(supply_heights(f).max()), fmt='{:.2f}',
         note='highest such height below the band (y+)'),
    dict(name='nPhSlowWallMOne', file=[REMOVAL_NPZ, PROFILES_NPZ], key=at_lowest('dev1', 'mean'), fmt='{:.1f}',
         note='m = 1, kh = 2, lowest retained height: slow pressure from anti-phase with -q_x, mean over R1-R6 (deg); beyond 90, it supplies streamwise flux'),
    dict(name='nPhSlowWallMOneLo', file=[REMOVAL_NPZ, PROFILES_NPZ], key=at_lowest('dev1', 'min'), fmt='{:.1f}', note='same, smallest of the six realizations (deg)'),
    dict(name='nPhSlowWallMOneHi', file=[REMOVAL_NPZ, PROFILES_NPZ], key=at_lowest('dev1', 'max'), fmt='{:.1f}', note='same, largest of the six realizations (deg)'),
    dict(name='nPhSlowWallMSix', file=[REMOVAL_NPZ, PROFILES_NPZ], key=at_lowest('dev6', 'mean'), fmt='{:.1f}',
         note='m = 6, kh = 2, lowest retained height: slow pressure from anti-phase with -q_x, mean over R1-R6 (deg)'),
    dict(name='nPhSlowWallMSixLo', file=[REMOVAL_NPZ, PROFILES_NPZ], key=at_lowest('dev6', 'min'), fmt='{:.1f}', note='same, smallest of the six realizations (deg)'),
    dict(name='nPhSlowWallMSixHi', file=[REMOVAL_NPZ, PROFILES_NPZ], key=at_lowest('dev6', 'max'), fmt='{:.1f}', note='same, largest of the six realizations (deg)'),
]
