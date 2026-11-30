"""Numbers printed with Figure 5 (response at Re_tau = 180): local and band rate ratios with the gap rule
(response_profiles.json, long_run_profiles_long_waves.{json,npz}), the lag split at kh = 2 (lag_two_term_closure.json,
medians over R1-R6), gain and lag (conventional_rate.json, prediction_scores_long_waves.json) and the error of the
flux rebuilt from its drive, with the checks of response_profile_checks.json.
"""
import numpy as np

import math

PROFILES_JSON = 'response_profiles.json'
BX2 = 'long_run_profiles_long_waves.json'
LAG_TWO_TERM = 'lag_two_term_closure.json'
CONVENTIONAL = 'conventional_rate.json'
LONG_WAVES = 'prediction_scores_long_waves.json'
NPZ = 'long_run_profiles_long_waves.npz'
PROFILE_CHECKS = 'response_profile_checks.json'
RE = 180.0                      # nominal Re_tau of the runs of Fig. 5 (design value)


def bulk_180(files):
    """Band rate ratios and wavenumbers of the bulk-heated cases at Re_tau = 180: kh = 2 over R1-R6 (min, max) and the
    wavenumber sweep, m = 1 and 6 (conventional_rate.json), and the prescribed profiles and the volumetric source of
    the long-wave run (prediction_scores_long_waves.json), as fig05_response.bulk_tolerance."""
    conv, s180 = files
    vals, khs = [], []
    for m in range(1, 9):
        e = conv['kh2'][f'dev{m}']['over_conventional_x']; vals += [e['min'], e['max']]; khs.append(2.0)
    for n, r in conv['wavenumber']['wavenumber_sweep'].items():
        if n.startswith('dev') and r['kh'] > 0:
            vals.append(r['over_conventional_x']); khs.append(r['kh'])
    for n, r in s180['cases'].items():
        if r['family'] != 'heated wall':
            vals.append(r['rate_over_conventional_x']); khs.append(r['kh'])
    return vals, khs


def wall_above_kh(conv):
    """Largest sampled kh of the twelve heated-wall wavenumbers (Re_tau = 180) up to which every band rate ratio stays
    above one (the scope of the heated-wall statement of Fig. 5 and of the text)."""
    rows = sorted((r['kh'], r['over_conventional_x']) for n, r in conv['wavenumber']['wall_twelve_wavenumbers'].items() if n.startswith('wall_k'))
    best = None
    for kh, ratio in rows:
        if ratio <= 1.0:
            break
        best = kh
    return best


def lam_fmt(v):
    n = int(round(v))
    return f'{n // 1000}\\,{n % 1000:03d}' if n >= 10000 else str(n)


def gap_bounds(z, which):
    yp = z['y_plus']; show = z['dev4_k0p25__shown_x'].astype(bool)
    band = (yp >= 5) & (yp <= 60)
    g = yp[band & ~show]
    return float(g.min() if which == 'lo' else g.max())


def summed_change(files):
    prof, longp = files
    d = []
    for block in prof['wavenumber'].values():
        for s in block.values():
            d.append(abs(s['rebuilt_production_transport_x']['error'] - s['rebuilt_drive_x']['error']))
    for s in longp['cases'].values():
        d.append(abs(s['rebuilt_production_transport_x']['error'] - s['rebuilt_drive_x']['error']))
    return max(d)


ENTRIES = [
    dict(name='nReGapFraction', file=PROFILES_JSON, key=lambda d: 100 * d['gap_fraction'], fmt='{:.0f}', note='gap rule: |q| below this per cent of its band maximum'),
    dict(name='nReMFourBand', file=BX2, key='cases/dev4_k0p25/band_ratio_x', fmt='{:.3f}', note='m = 4, kh = 0.25: band rate ratio (original weights)'),
    dict(name='nReMFourLocalMin', file=BX2, key=lambda d: d['cases']['dev4_k0p25']['local_ratio_unmasked_x'][0], fmt='{:.2f}', note='m = 4, kh = 0.25: unmasked local ratio, smallest'),
    dict(name='nReMFourLocalMax', file=BX2, key=lambda d: d['cases']['dev4_k0p25']['local_ratio_unmasked_x'][1], fmt='{:.2f}', note='m = 4, kh = 0.25: unmasked local ratio, largest'),
    dict(name='nReMFourShownMin', file=BX2, key=lambda d: d['cases']['dev4_k0p25']['local_ratio_shown_x'][0], fmt='{:.2f}', note='m = 4, kh = 0.25: displayed local ratio, smallest'),
    dict(name='nReMFourShownMax', file=BX2, key=lambda d: d['cases']['dev4_k0p25']['local_ratio_shown_x'][1], fmt='{:.2f}', note='m = 4, kh = 0.25: displayed local ratio, largest'),
    dict(name='nReGapLo', file=NPZ, key=lambda z: gap_bounds(z, 'lo'), fmt='{:.1f}', note='m = 4, kh = 0.25: lowest y+ left out'),
    dict(name='nReGapHi', file=NPZ, key=lambda z: gap_bounds(z, 'hi'), fmt='{:.1f}', note='m = 4, kh = 0.25: highest y+ left out'),
    dict(name='nReGapMinAbsQ', file=BX2, key=lambda d: 100 * d['cases']['dev4_k0p25']['min_abs_q_over_band_max_x'], fmt='{:.2f}', note='m = 4, kh = 0.25: smallest |q_x| in the band, per cent of its band maximum'),
    dict(name='nReMOneLocalMin', file=PROFILES_JSON, key=lambda d: min(d['wavenumber']['wavenumber_sweep'][f'dev1_k{k}']['local_ratio_unmasked_x'][0] for k in ('0p5', '1', '2', '4')), fmt='{:.2f}', note='m = 1, kh = 0.5-4: local ratio, smallest (no gaps)'),
    dict(name='nReMOneLocalMax', file=PROFILES_JSON, key=lambda d: max(d['wavenumber']['wavenumber_sweep'][f'dev1_k{k}']['local_ratio_unmasked_x'][1] for k in ('0p5', '1', '2', '4')), fmt='{:.2f}', note='m = 1, kh = 0.5-4: local ratio, largest'),
    dict(name='nReWallTwoShownMax', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k2']['local_ratio_shown_x'][1], fmt='{:.2f}', note='heated wall kh = 2: displayed local ratio, largest'),
    dict(name='nReWallTwoUnmaskedMax', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k2']['local_ratio_unmasked_x'][1], fmt='{:.2f}', note='heated wall kh = 2: unmasked local ratio, largest'),
    dict(name='nReWallFourShownMax', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k4']['local_ratio_shown_x'][1], fmt='{:.2f}', note='heated wall kh = 4: displayed local ratio, largest'),
    dict(name='nReWallFourUnmaskedMax', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k4']['local_ratio_unmasked_x'][1], fmt='{:.2f}', note='heated wall kh = 4: unmasked local ratio, largest'),
    dict(name='nReWallFourGapShare', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k4']['gap_fraction_of_band_x'], fmt='{:.2f}', note='heated wall kh = 4: share of the band cell width left out (outer band, |q_x| < 5% of max)'),
    dict(name='nReWallFourGapNormShare', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k4']['gap_norm_weight_fraction_x'], fmt='{:.4f}', note='heated wall kh = 4: share of the band flux weight w|q_x|^2 left out'),
    dict(name='nReWallTwoGapShare', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k2']['gap_fraction_of_band_x'], fmt='{:.2f}', note='heated wall kh = 2: share of the band cell width left out'),
    dict(name='nReWallTwoGapNormShare', file=PROFILES_JSON, key=lambda d: d['wavenumber']['wavenumber_sweep']['wall_dev_k2']['gap_norm_weight_fraction_x'], fmt='{:.4f}', note='heated wall kh = 2: share of the band flux weight w|q_x|^2 left out'),
    dict(name='nReBandTolPct', file=['conventional_rate.json', LONG_WAVES], key=lambda f: math.ceil(100 * max(abs(v - 1) for v in bulk_180(f)[0])), fmt='{:d}',
         note='Fig. 5 first sentence: largest departure of the band rate ratio from one over the bulk-heated cases at Re_tau = 180, per cent rounded up'),
    dict(name='nReWallAboveKhMax', file='conventional_rate.json', key=wall_above_kh, fmt='{:g}',
         note='heated wall, Re_tau = 180: largest sampled kh up to which the band rate ratio stays above one (2.5; 0.990 at kh = 3)'),
    dict(name='nReBulkLamMin', file=['conventional_rate.json', LONG_WAVES], key=lambda f: 2 * math.pi * RE / max(bulk_180(f)[1]), fmt=lam_fmt,
         note='shortest wavelength lambda+ of those bulk cases (kh = 4)'),
    dict(name='nReBulkLamMax', file=['conventional_rate.json', LONG_WAVES], key=lambda f: 2 * math.pi * RE / min(bulk_180(f)[1]), fmt=lam_fmt,
         note='longest wavelength lambda+ of those bulk cases (kh = 0.0625)'),
    dict(name='nReMFourClosest', file=PROFILE_CHECKS, key=lambda d: 100 * d['long_waves_profile_4']['kh0p25']['closest_point_over_band_max'], fmt='{:.2f}',
         note='m = 4, kh = 0.25: closest approach of the complex flux to zero between y+ = 44.6 and 46.2, per cent of its band maximum'),
    dict(name='nReMFourKOneAbsQ', file=PROFILE_CHECKS, key=lambda d: 100 * min(d['long_waves_profile_4']['kh1']['abs_q_over_band_max']), fmt='{:.0f}',
         note='m = 4, kh = 1: |q_x| at y+ = 56.6 and 58.5 (heights that a rule based on sign changes of Re q and Im q would hide), smallest, per cent of its band maximum'),
    dict(name='nReLagWallShear', file=PROFILE_CHECKS, key='lag_heated_wall_kh2/summary/mean_local_shear_weight/median', fmt='{:.1f}',
         note='heated wall kh = 2: drive relative to the flux, mean of local phases with weight w|q_x||p_S| (as lag_decomposition.py), deg'),
    dict(name='nReLagWallDrive', file=PROFILE_CHECKS, key='lag_heated_wall_kh2/summary/mean_local_drive_weight/median', fmt='{:.1f}',
         note='same with weight w|q_x||drive| (as lag_decomposition.py), deg'),
    dict(name='nReLagWallInner', file=PROFILE_CHECKS, key='lag_heated_wall_kh2/summary/inner_product/median', fmt='{:.1f}',
         note='heated wall kh = 2: lag behind the drive, argument of the band inner product (as conventional_rate.py), deg'),
    dict(name='nReStorageMaxPct', file=PROFILE_CHECKS, key=lambda d: 100 * d['storage_over_drive']['summary']['largest'], fmt='{:.2f}',
         note='largest band norm of the finite-sample storage over that of the drive, every modulated case drawn or listed, per cent'),
    dict(name='nReSplitShear', file=LAG_TWO_TERM, key='kh2/dev1/lag_behind_shear_production/median', fmt='{:.1f}', note='m = 1, kh = 2: lag behind shear production (deg)'),
    dict(name='nReSplitShearTotal', file=LAG_TWO_TERM, key='kh2/dev1/shear_against_total_production/median', fmt='{:.1f}', note='shear production relative to total production (deg)'),
    dict(name='nReSplitTransportShearW', file=LAG_TWO_TERM, key='kh2/dev1/transport_part_shear_weight/median', fmt='{:.1f}', note='total production relative to the drive, shear weight (deg)'),
    dict(name='nReSplitFactorShearW', file=LAG_TWO_TERM, key='kh2/dev1/factor_shear_weight/median', fmt='{:.1f}', note='drive relative to the flux, shear weight (deg)'),

    # drive-to-flux term is cancelled by the two negative terms, and the drive-to-flux term over the nine cases of Fig. 5(b)
    dict(name='nReSplitWallShear', file=LAG_TWO_TERM, key='kh2/wall_dev/lag_behind_shear_production/median', fmt='{:.1f}', note='heated wall, kh = 2: lag behind shear production, weight w|q_x||p_S| (deg)'),
    dict(name='nReSplitWallShearTotal', file=LAG_TWO_TERM, key='kh2/wall_dev/shear_against_total_production/median', fmt='{:.1f}', note='heated wall: shear production relative to total production, same weight (deg)'),
    dict(name='nReSplitWallTransportShearW', file=LAG_TWO_TERM, key='kh2/wall_dev/transport_part_shear_weight/median', fmt='{:.1f}', note='heated wall: total production relative to the drive, shear weight (deg)'),
    dict(name='nReSplitWallFactorShearW', file=LAG_TWO_TERM, key='kh2/wall_dev/factor_shear_weight/median', fmt='{:.1f}', note='heated wall: drive relative to the flux, shear weight (deg)'),
    dict(name='nReSplitFactorShearWMin', file=LAG_TWO_TERM, key=lambda d: min(d['kh2'][c]['factor_shear_weight']['min'] for c in [f'dev{m}' for m in range(1, 9)] + ['wall_dev']), fmt=lambda v: f'{math.floor(v):d}',
         note='drive relative to the flux, shear weight: smallest over the nine cases of Fig. 5(b) and R1-R6 (deg, rounded down: the lower end of a range all values lie in)'),
    dict(name='nReSplitFactorShearWMax', file=LAG_TWO_TERM, key=lambda d: max(d['kh2'][c]['factor_shear_weight']['max'] for c in [f'dev{m}' for m in range(1, 9)] + ['wall_dev']), fmt=lambda v: f'{math.ceil(v):d}',
         note='same, largest over the nine cases and R1-R6 (deg, rounded up)'),
    dict(name='nReSplitTotal', file=LAG_TWO_TERM, key='kh2/dev1/lag_behind_production_x/median', fmt='{:.1f}', note='m = 1, kh = 2: lag behind total production (deg)'),
    dict(name='nReSplitTransport', file=LAG_TWO_TERM, key='kh2/dev1/transport_part_x/median', fmt='{:.1f}', note='total production relative to the drive, drive weight (deg)'),
    dict(name='nReSplitFactor', file=LAG_TWO_TERM, key='kh2/dev1/factor_x/median', fmt='{:.1f}', note='drive relative to the flux, drive weight (deg)'),
    dict(name='nReSplitUniformRate', file=LAG_TWO_TERM, key='kh2/dev1/factor_uniform_local_rate_x/median', fmt='{:.1f}', note='arg(r + ikU) = atan2(kU, r), r the real local rate of the uniform member of either sign, band mean with the weight w|q_x||G_x|, median over R1-R6 for m = 1 (deg; at m = 1 r > 0 in the band, so it equals arctan(kU/r))'),
    dict(name='nReSplitClosure', file=LAG_TWO_TERM, key=lambda d: max(d['largest_closure']['three_term_deg'], d['largest_closure']['two_term_deg']),
         fmt=lambda v: '\\ensuremath{{{:.0f}\\times 10^{{{}}}}}'.format(v / 10 ** int(np.floor(np.log10(v))), int(np.floor(np.log10(v)))),
         note='largest closure of either chain in any realization (deg), arithmetic of angles'),
    dict(name='nReSummedChangeMax', file=[PROFILES_JSON, BX2], key=summed_change, fmt='{:.3f}', note='largest change of the rebuilt error when production and transport replace the drive, Re_tau = 180'),
    dict(name='nReRebuiltBulkMax', file=[PROFILES_JSON, BX2], key=lambda f: max([s['rebuilt_drive_x']['error'] for k, s in f[1]['cases'].items() if not k.startswith('wall')]
                                                                        + [s['rebuilt_drive_x']['error'] for k, s in f[0]['wavenumber']['wavenumber_sweep'].items() if not k.startswith('wall')]),
         fmt='{:.3f}', note='largest rebuilt error over the bulk cases at Re_tau = 180 drawn or listed (wavenumber sweep and long-wave run)'),
    dict(name='nReGainLongWave', file=LONG_WAVES, key='cases/dev1_k0p0625/gain_x', fmt='{:.2f}', note='m = 1, kh = 0.0625: gain'),
    dict(name='nReLagLongWave', file=LONG_WAVES, key='cases/dev1_k0p0625/lag_x', fmt='{:.0f}', note='m = 1, kh = 0.0625: lag behind the drive (deg)'),
    dict(name='nReGainShortWave', file=CONVENTIONAL, key='wavenumber/wavenumber_sweep/dev1_k4/gain_x', fmt='{:.2f}', note='m = 1, kh = 4: gain'),
    dict(name='nReLagShortWave', file=CONVENTIONAL, key='wavenumber/wavenumber_sweep/dev1_k4/lag_behind_drive_x', fmt='{:.0f}', note='m = 1, kh = 4: lag behind the drive (deg)'),
]
