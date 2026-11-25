"""Numbers of Fig. 1 (overview) and of its caption: one height (y+ = 15) of prescribed profile m = 1 at kh = 2,
Re_tau = 180, from results/fig01_waveforms.json (src/figures/fig01_data.py); medians over the six
realizations R1-R6 with their range."""
F = 'fig01_waveforms.json'
S = 'summary/'
ENTRIES = [
    dict(name='nFoYplus', file=F, key=S + 'yplus', fmt='{:.0f}', note='height of the waveforms, wall units (nearest cell to 15)'),
    dict(name='nFoRateRatio', file=F, key=S + 'rate_ratio_realizations/median', fmt='{:.2f}', note='local removal rate over the conventional rate at that height, median of R1-R6'),
    dict(name='nFoRateRatioMin', file=F, key=S + 'rate_ratio_realizations/min', fmt='{:.3f}', note='min over R1-R6'),
    dict(name='nFoRateRatioMax', file=F, key=S + 'rate_ratio_realizations/max', fmt='{:.3f}', note='max over R1-R6'),
    dict(name='nFoGain', file=F, key=S + 'gain_realizations/median', fmt='{:.2f}', note='flux over the flux in equilibrium with the same drive, median'),
    dict(name='nFoGainMin', file=F, key=S + 'gain_realizations/min', fmt='{:.3f}', note='min over R1-R6'),
    dict(name='nFoGainMax', file=F, key=S + 'gain_realizations/max', fmt='{:.3f}', note='max over R1-R6'),
    dict(name='nFoLagDeg', file=F, key=S + 'lag_deg_realizations/median', fmt='{:.0f}', note='phase of the drive relative to the flux (flux lags), degrees, median'),
    dict(name='nFoLagDegMin', file=F, key=S + 'lag_deg_realizations/min', fmt='{:.1f}', note='min over R1-R6'),
    dict(name='nFoLagDegMax', file=F, key=S + 'lag_deg_realizations/max', fmt='{:.1f}', note='max over R1-R6'),
    dict(name='nFoLagFraction', file=F, key=S + 'lag_fraction_realizations/median', fmt='{:.2f}', note='the lag as a fraction of the wavelength'),
    dict(name='nFoLagPlus', file=F, key=S + 'lag_plus_realizations/median', fmt='{:.0f}', note='the lag in wall units'),
    dict(name='nFoRemovalPhase', file=F, key=S + 'phase_removal_from_antiphase_realizations/median', fmt='{:.1f}', note='phase of the removal from exact anti-phase with the flux at that height, degrees'),
    dict(name='nFoKUoverR', file=F, key=S + 'kU_over_r0', fmt='{:.1f}', note='kU/r0 at that height'),
    dict(name='nFoWavelengthPlus', file=F, key=S + 'wavelength_plus', fmt='{:.0f}', note='heating wavelength in wall units'),
]
