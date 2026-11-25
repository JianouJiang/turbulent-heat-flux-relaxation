"""Numbers printed with Figure 2 (validation against independent DNS), from results/fig02_validation_profiles.json
(src/figures/fig02_data.py) and results/short_run_validation.json.

Metric of every validation number (the 3% profile criterion of the validation, `short_run_validation.peak_difference`):
the largest absolute difference between the present and the reference profile over the comparison range, the
reference interpolated to the present points, divided by the reference peak over the same points. It is not the
difference between the two peaks (`peaks` in the file; e.g. the <uu> peak at Re_tau = 395 is 4.9% below that of
Moser, Kim & Mansour, while the profile metric is 5.2%). Samples: Re_tau = 180 'production' is the mean of the six
realizations R1-R6 on the production grid (what Fig. 2 draws); 'continuation' is one production-grid continuation of
R1 (wall_twelve_wavenumbers, the 5.0% of short_run_validation.json); Re_tau = 395 is the mean of blocks 1-32 of
re_tau_395 (72 h/u_tau). The late profiles at Re_tau = 395 are the means of blocks 17-32 and 25-32, with the
stationarity test of results/late_stationarity_re_tau_395.json (late_stationarity.py): the largest difference
between the means of the two halves of each window over the Kawamura peak, its block scatter, and the bulk test.

Formats. A number compared with the 3% tolerance is printed with the fewest decimals (at least one) for which the
rounded value lies on the same side of the tolerance as the full-precision value (`tol`): <vv> at 395 is 2.83% on
72 h/u_tau and 3.0011% on the first 36 h/u_tau, printed 3.001. A bound introduced by 'at most' is rounded up (`up`).
"""
import math

F = 'fig02_validation_profiles.json'
pct = lambda v: f'{100 * v:.1f}'
TOL = 0.03


def tol(v):
    """per cent with the fewest decimals (>= 1) that keep the comparison with the 3% tolerance of the full value"""
    p = 100 * v
    for nd in range(1, 6):
        t = f'{p:.{nd}f}'
        if (float(t) > 100 * TOL) == (p > 100 * TOL) and float(t) != 100 * TOL:
            return t
    return f'{p:.5f}'


def up(v, nd=1):
    """per cent rounded up at nd decimals (for 'at most')"""
    s = 10 ** nd
    return f'{math.ceil(100 * v * s - 1e-9) / s:.{nd}f}'


def last_range(which):
    def f(d):
        v = list(d['checks']['re395_last_block_vs_kawamura'].values())
        return min(v) if which == 'min' else max(v)
    return f


ENTRIES = [
    dict(name='nVaTolerance', file='short_run_validation.json', key='tolerances/profile', fmt=lambda v: f'{100 * v:.0f}',
         note='validation tolerance: largest profile difference over the reference peak (%), Fig. 2 grey band'),
    dict(name='nVaUuProduction', file=F, key='checks/production_grid_vs_lee_moser/uu', fmt=tol,
         note='<uu>, largest profile difference over the reference peak, Re_tau = 180, mean of R1-R6, production grid, vs Lee & Moser (%)'),
    dict(name='nVaWwProduction', file=F, key='checks/production_grid_vs_lee_moser/ww', fmt=tol,
         note='<ww>, same metric and sample (%), above the tolerance'),
    dict(name='nVaUuContinuation', file=F, key='checks/production_continuation_vs_lee_moser/uu', fmt=tol,
         note='<uu>, same metric, one production-grid continuation of R1 (wall_twelve_wavenumbers), the 5.0% of short_run_validation (%)'),
    dict(name='nVaUuRefined', file=F, key='checks/refined_grid_vs_lee_moser/uu', fmt=tol,
         note='<uu>, same metric, refined grid, vs Lee & Moser (%)'),
    dict(name='nVaUuHigh', file=F, key='checks/re395_vs_moser1999/uu', fmt=tol,
         note='<uu>, same metric, Re_tau = 395, blocks 1-32 (72 h/u_tau), vs Moser, Kim & Mansour 1999 (%)'),
    dict(name='nVaWwHigh', file=F, key='checks/re395_vs_moser1999/ww', fmt=tol,
         note='<ww>, same metric, Re_tau = 395 (%), above the tolerance'),
    dict(name='nVaVvHigh', file=F, key='checks/re395_vs_moser1999/vv', fmt=tol,
         note='<vv>, same metric, Re_tau = 395, blocks 1-32 (%); below the tolerance at 72 h (2.83; 3.0011 at 36 h)'),
    dict(name='nVaUuPeakLow', file=F, key=lambda d: -d['peaks']['uu_production_grid_vs_lee_moser']['on_present_points'], fmt=pct,
         note='<uu> peak below the Lee & Moser peak, Re_tau = 180, mean of R1-R6, on the comparison points (%), a different metric'),
    dict(name='nVaUuPeakHigh', file=F, key=lambda d: -d['peaks']['uu_re395_vs_moser1999']['on_present_points'], fmt=pct,
         note='<uu> peak below the Moser, Kim & Mansour peak, Re_tau = 395, on the comparison points (%), a different metric'),
    dict(name='nVaQxLow', file=F, key='checks/re180_scalar_vs_kawamura/qx', fmt=tol,
         note='<u theta>, largest profile difference over the reference peak, Re_tau = 180, mean of R1-R6, vs Kawamura 180 (%)'),
    dict(name='nVaTLow', file=F, key='checks/re180_scalar_vs_kawamura/T', fmt=tol,
         note='T, same metric, Re_tau = 180, vs Kawamura 180 (%)'),
    dict(name='nVaQyLow', file=F, key='checks/re180_scalar_vs_kawamura/qy', fmt=tol,
         note='<v theta>, same metric, Re_tau = 180, vs Kawamura 180 (%)'),
    dict(name='nVaTMeanHigh', file=F, key='checks/re395_mean_vs_kawamura/T', fmt=tol,
         note='T, same metric, Re_tau = 395, mean of blocks 1-32 (scalar started 12 h/u_tau before averaging), vs Kawamura 395 (%)'),
    dict(name='nVaQxMeanHigh', file=F, key='checks/re395_mean_vs_kawamura/qx', fmt=tol,
         note='<u theta>, same (%)'),
    dict(name='nVaQyMeanHigh', file=F, key='checks/re395_mean_vs_kawamura/qy', fmt=tol,
         note='<v theta>, same (%)'),
    dict(name='nVaLastMinHigh', file=F, key=last_range('min'), fmt=tol,
         note='Re_tau = 395, last block (32) alone vs Kawamura 395, smallest of T, <u theta>, <v theta> (%)'),
    dict(name='nVaLastMaxHigh', file=F, key=last_range('max'), fmt=tol,
         note='same, largest (%)'),
    dict(name='nVaQxFit', file=F, key='checks/re395_fit_vs_kawamura/qx', fmt=tol,
         note='<u theta>, same metric, Re_tau = 395, blocks 1-32 extrapolated to the stationary state with one decay time, vs Kawamura 395 (%)'),
    dict(name='nVaTFit', file=F, key='checks/re395_fit_vs_kawamura/T', fmt=tol,
         note='T, same extrapolation (%)'),
    dict(name='nVaQyFit', file=F, key='checks/re395_fit_vs_kawamura/qy', fmt=tol,
         note='<v theta>, same extrapolation (%)'),
    dict(name='nVaDecayTime', file=F, key='re395/fitted_decay_time', fmt='{:.1f}',
         note='decay time of the extrapolation of the Re_tau = 395 scalar, h/u_tau'),
    dict(name='nVaBlocks', file=F, key='re395/blocks', fmt='{:d}',
         note='blocks of the Re_tau = 395 run in the printed sample (32: the full 72 h/u_tau; 16 in the 36 h record)'),
    dict(name='nVaResidualMax', file=F, key='budget180/residual_over_removal_max_5_60', fmt=up,
         note='largest |residual| over |removal| at one height of the <u theta> budget, Re_tau = 180, 5 <= y+ <= 60 (%), rounded up'),
    dict(name='nVaResidualNorm', file=F, key='budget180/residual_norm_over_removal_norm_5_60', fmt=lambda v: f'{100 * v:.2f}',
         note='norm of the residual over the norm of the removal, same budget and range (%)'),
    # ---- the late profiles of the uniform-heat-flux scalar at Re_tau = 395 (Fig. 2(g)) and their stationarity test
    dict(name='nVaTLate', file=F, key='checks/re395_late_17_32_vs_kawamura/T', fmt=tol,
         note='T, largest profile difference over the Kawamura 395 peak, mean of blocks 17-32 (re_tau_395_blocks_17_32) (%)'),
    dict(name='nVaQxLate', file=F, key='checks/re395_late_17_32_vs_kawamura/qx', fmt=tol,
         note='<u theta>, same, blocks 17-32 (%), above the tolerance'),
    dict(name='nVaQyLate', file=F, key='checks/re395_late_17_32_vs_kawamura/qy', fmt=tol,
         note='<v theta>, same, blocks 17-32 (%)'),
    dict(name='nVaTLateShort', file=F, key='checks/re395_late_25_32_vs_kawamura/T', fmt=tol,
         note='T, same metric, mean of blocks 25-32 (re_tau_395_blocks_25_32) (%)'),
    dict(name='nVaQxLateShort', file=F, key='checks/re395_late_25_32_vs_kawamura/qx', fmt=tol,
         note='<u theta>, same, blocks 25-32 (%), above the tolerance'),
    dict(name='nVaQyLateShort', file=F, key='checks/re395_late_25_32_vs_kawamura/qy', fmt=tol,
         note='<v theta>, same, blocks 25-32 (%)'),
    dict(name='nVaDriftDeltaT', file=F, key=lambda d: 100 * d['late_stationarity']['blocks_17_32']['profile_test']['T']['delta'], fmt='{:.1f}',
         note='stationarity test of the late blocks, 17-24 against 25-32: largest difference of the half means of T over the Kawamura peak (%)'),
    dict(name='nVaDriftScatterT', file=F, key=lambda d: 100 * d['late_stationarity']['blocks_17_32']['profile_test']['T']['scatter'], fmt='{:.1f}',
         note='same test, block scatter s of that difference (%)'),
    dict(name='nVaDriftDeltaQx', file=F, key=lambda d: 100 * d['late_stationarity']['blocks_17_32']['profile_test']['qx']['delta'], fmt='{:.1f}',
         note='same test, <u theta> (%)'),
    dict(name='nVaDriftScatterQx', file=F, key=lambda d: 100 * d['late_stationarity']['blocks_17_32']['profile_test']['qx']['scatter'], fmt='{:.1f}',
         note='same test, scatter of the <u theta> difference (%)'),
    dict(name='nVaDriftDeltaQy', file=F, key=lambda d: 100 * d['late_stationarity']['blocks_17_32']['profile_test']['qy']['delta'], fmt='{:.1f}',
         note='same test, <v theta> (%)'),
    dict(name='nVaDriftScatterQy', file=F, key=lambda d: 100 * d['late_stationarity']['blocks_17_32']['profile_test']['qy']['scatter'], fmt='{:.1f}',
         note='same test, scatter of the <v theta> difference (%)'),
    dict(name='nVaDriftBulk', file=F, key='late_stationarity/blocks_17_32/bulk_test/first_over_last', fmt='{:.3f}',
         note='bulk test of the late blocks 17-32: bulk temperature of the first block over the last (rule: at least 0.99)'),
    dict(name='nVaDriftShortBulk', file=F, key='late_stationarity/blocks_25_32/bulk_test/first_over_last', fmt='{:.3f}',
         note='bulk test of the shorter late window 25-32: bulk temperature of the first block over the last (rule: at least 0.99)'),
]
