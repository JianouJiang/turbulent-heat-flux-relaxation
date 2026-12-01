"""Number definitions for the closure comparisons, calibration sensitivity, published plot readings, and solver verification."""
SWEEPS = 'wavelength_comparison.json'
CLASSES = 'closure_classes_extended.json'
REGRESSION = 'closure_regression.json'
SENSITIVITY = 'calibration_sensitivity.json'
PUBLISHED = 'published_closures.json'
VERIFICATION = 'solver_verification.json'
TARGETS = 'target_profile_errors.json'

SW = 'short waves, lambda+ <= 1508.5'
BANDS = (('BandLong', 'lambda+ >= 4000'), ('BandMid', '1000 <= lambda+ < 4000'), ('BandShort', 'lambda+ < 1000'))
CLOSURE_TAGS = (('Quad', 'QUAD'), ('Alg', 'ALG'), ('Prof', 'REL-CONV'), ('Const', 'REL-CONST'))
VARIANTS = (('Base', 'baseline'), ('CxA', 'c_x over 5-20'), ('CxB', 'c_x over 10-30'), ('CxC', 'c_x over 5-40'),
            ('CyA', 'c_y over 10-90'), ('CyB', 'c_y over 30-90'), ('CyC', 'c_y over 20-60'),
            ('SigLo', 'sigma_x x 0.8'), ('SigHi', 'sigma_x x 1.2'))
PROFILES = [f'dev{i}' for i in range(1, 9)]


def spct(v):
    """signed per cent, one decimal, with a true minus sign in text mode"""
    t = f'{100 * v:+.1f}'
    return '\\ensuremath{-}' + t[1:] if t.startswith('-') else t


def pct1(v):
    return f'{100 * v:.1f}'


def sampled_height(record, endpoint):
    heights = record['quadratic_form']['published']['sampled_y_plus']
    u, v = heights['from_u_theta'][endpoint], heights['from_v_theta'][endpoint]
    if u != v:
        raise ValueError('The published components require separate height endpoints.')
    return u


def gpu_suite_count(record):
    return len({row['suite'] for row in record['rows'] if row['device'].startswith('GPU')})


def sci2(v):
    """three significant digits times a power of ten, in math mode"""
    mant, exp = f'{v:.2e}'.split('e')
    return f'\\ensuremath{{{mant}\\times10^{{{int(exp)}}}}}'


ENTRIES = []
# ---- SWEEPS: the last figure (Fig. 10) over wavelength sets ------------------------------------------------------
for end in ('min', 'max'):
    ENTRIES += [dict(name=f'nRvSwLam{end.capitalize()}', file=SWEEPS, key=f'bands/{SW}/lambda_plus/{end}', fmt='{:.0f}',
                     note=f'{end} heating wavelength lambda+ of the short-wave set (lambda+ <= 1508.5), both runs'),
                dict(name=f'nRvSwMm{end.capitalize()}', file=SWEEPS, key=f'bands/{SW}/lambda_mm/{end}', fmt='{:.1f}',
                     note=f'the same in mm for air at u_tau = 0.3 m/s ({end})')]
ENTRIES += [dict(name='nRvSwCases', file=SWEEPS, key=f'bands/{SW}/n_cases', fmt='{:d}', note='modulated cases in the short-wave set'),
            dict(name='nRvWallUnitMm', file=SWEEPS, key='wall_unit_mm', fmt='{:.2f}', note='one wall unit in mm (air, u_tau = 0.3 m/s)')]
for tag, lab in CLOSURE_TAGS + (('Grad', 'GGDH-PUB'),):
    for end in ('min', 'max'):
        ENTRIES.append(dict(name=f'nRvSw{tag}Amp{end.capitalize()}', file=SWEEPS, key=f'bands/{SW}/closures/{lab}/amp_x/{end}', fmt='{:.2f}',
                            note=f'streamwise band amplitude, closure over DNS, {lab}, short-wave set, {end}'))
for btag, band in BANDS:
    ENTRIES.append(dict(name=f'nRv{btag}Cases', file=SWEEPS, key=f'bands/{band}/n_cases', fmt='{:d}', note=f'modulated cases with {band}'))
    for tag, lab in CLOSURE_TAGS:
        for end in ('min', 'max'):
            ENTRIES.append(dict(name=f'nRv{btag}{tag}Amp{end.capitalize()}', file=SWEEPS, key=f'bands/{band}/closures/{lab}/amp_x/{end}',
                                fmt='{:.2f}', note=f'streamwise band amplitude, {lab}, {band}, {end}'))
ENTRIES += [dict(name='nRvPairLowerX', file=SWEEPS, key='pairwise_two_constants_vs_rate_profiles/lower_error_cases/x', fmt='{:d}',
                 note='cases where the two rate constants give the lower streamwise profile error than the rate profiles'),
            dict(name='nRvPairLowerY', file=SWEEPS, key='pairwise_two_constants_vs_rate_profiles/lower_error_cases/y', fmt='{:d}',
                 note='the same for the wall-normal profile error'),
            dict(name='nRvPairCases', file=SWEEPS, key='pairwise_two_constants_vs_rate_profiles/n_cases', fmt='{:d}',
                 note='modulated cases compared (both runs)')]
for kt, kh in (('Knine', 'kh = 9'), ('Kthirteen', 'kh = 13')):
    ENTRIES += [dict(name=f'nRvWall{kt}Const', file=SWEEPS, key=f'heated_wall_short_waves/{kh}/two_constants', fmt='{:.2f}',
                     note=f'streamwise profile error of the heated wall at Re_tau = 395, {kh}, two rate constants'),
                dict(name=f'nRvWall{kt}Prof', file=SWEEPS, key=f'heated_wall_short_waves/{kh}/rate_profiles', fmt='{:.2f}',
                     note=f'the same, rate profiles r0(y)'),
                dict(name=f'nRvWall{kt}Lam', file=SWEEPS, key=f'heated_wall_short_waves/{kh}/lambda_plus', fmt='{:.0f}',
                     note=f'heating wavelength lambda+ of the heated wall at {kh}, Re_tau = 395')]
ENTRIES += [dict(name='nRvWallShortMeanConst', file=SWEEPS, key='heated_wall_band_means/lambda+ < 1000/mean_err_x_two_constants', fmt='{:.2f}',
                 note='mean streamwise profile error of the heated walls with lambda+ < 1000, two rate constants'),
            dict(name='nRvWallShortMeanProf', file=SWEEPS, key='heated_wall_band_means/lambda+ < 1000/mean_err_x_rate_profiles', fmt='{:.2f}',
                 note='the same, rate profiles r0(y)')]

# ---- CLASSES: the two rate constants at kh = 2 (A4 sample: realizations R2-R6, medians) -------------------------------
KH2 = {'Amp': 'amplitude_x', 'Errx': 'error_x', 'Erry': 'error_y', 'Var': 'variance_production_ratio'}
for qt, q in KH2.items():
    ENTRIES.append(dict(name=f'nRvKtwoWallConst{qt}', file=CLASSES, key=f'kh2/wall_dev|REL-CONST/{q}/median', fmt='{:.2f}',
                        note=f'heated wall at kh = 2, Re_tau = 180, two rate constants, {q}, median over R2-R6'))
    for end, fn in (('Min', min), ('Max', max)):
        ENTRIES.append(dict(name=f'nRvKtwoProfConst{qt}{end}', file=CLASSES,
                            key=(lambda q, fn: lambda d: fn(d['kh2'][f'{c}|REL-CONST'][q]['median'] for c in PROFILES))(q, fn), fmt='{:.2f}',
                            note=f'eight prescribed profiles at kh = 2, two rate constants, {q}, {end.lower()} of the medians over R2-R6'))
ENTRIES += [dict(name='nRvKtwoConstCx', file=CLASSES, key='two_constant_class/constants/c_x', fmt='{:.3f}', note='c_x used at kh = 2'),
            dict(name='nRvKtwoConstCy', file=CLASSES, key='two_constant_class/constants/c_y', fmt='{:.3f}', note='c_y used at kh = 2'),
            dict(name='nRvRegNumericLeaves', file=REGRESSION, key='R2/numeric_legacy_leaves', fmt='{:d}',
                 note='CLASSES regression: numeric leaves of the earlier classes, identical to the last digit after the class was added')]

# ---- SENSITIVITY: sensitivity of the two rate constants to their intervals and of sigma_x ---------------------------------
for vt, v in VARIANTS:
    base = f'variants/{v}'
    ENTRIES += [dict(name=f'nRvSe{vt}Cx', file=SENSITIVITY, key=f'{base}/constants/sweeps/c_x', fmt='{:.3f}', note=f'{v}: c_x'),
                dict(name=f'nRvSe{vt}Cy', file=SENSITIVITY, key=f'{base}/constants/sweeps/c_y', fmt='{:.3f}', note=f'{v}: c_y'),
                dict(name=f'nRvSe{vt}SigmaX', file=SENSITIVITY, key=f'{base}/constants/sweeps/sigma_x', fmt='{:.3f}', note=f'{v}: sigma_x')]
    for end in ('min', 'max'):
        E = end.capitalize()
        ENTRIES += [dict(name=f'nRvSe{vt}SwAmp{E}', file=SENSITIVITY, key=f'{base}/wavelength_sweep/short_wave_amplitude_x/{end}', fmt='{:.2f}',
                         note=f'{v}: streamwise band amplitude over DNS on the short waves (Fig. 10(a)), {end}'),
                    dict(name=f'nRvSe{vt}Nu{E}', file=SENSITIVITY, key=f'{base}/uniform_heating_targets/nusselt_error/{end}', fmt=spct,
                         note=f'{v}: Nusselt-number error on the twelve targets (Fig. 7(d)), {end} (%)'),
                    dict(name=f'nRvSe{vt}Peak{E}', file=SENSITIVITY, key=f'{base}/uniform_heating_targets/qx_peak/{end}', fmt=spct,
                         note=f'{v}: error of the peak <u theta> on the twelve targets (Fig. 7(c)), {end} (%)'),
                    dict(name=f'nRvSe{vt}Inner{E}', file=SENSITIVITY, key=f'{base}/uniform_heating_targets/qx_inner/{end}', fmt=pct1,
                         note=f'{v}: streamwise profile error over 5 <= y+ <= 100 on the twelve targets, {end} (%)')]

# ---- PUBLISHED: the published closures against their records -----------------------------------------------------------
ENTRIES += [dict(name='nRvGradPeakMin', file=PUBLISHED, key='gradient_diffusion/streamwise_peak_over_dns_twelve_targets/min', fmt='{:.2f}',
                 note='peak streamwise flux of gradient diffusion with C_theta = 0.3 over DNS, twelve targets, smallest'),
            dict(name='nRvGradPeakMax', file=PUBLISHED, key='gradient_diffusion/streamwise_peak_over_dns_twelve_targets/max', fmt='{:.2f}',
                 note='the same, largest'),

            dict(name='nRvQuadOursOneEighty', file=PUBLISHED, key='quadratic_form/ours/fit_both_components_5_60/long_waves', fmt='{:.3f}',
                 note='coefficient C of the quadratic form fitted to both components over 5 <= y+ <= 60, Re_tau = 180'),
            dict(name='nRvQuadOursThreeNineFive', file=PUBLISHED, key='quadratic_form/ours/fit_both_components_5_60/re_tau_395', fmt='{:.3f}',
                 note='the same at Re_tau = 395')]
for rng, tag in (('0.0278 <= y/delta <= 0.3333 (5 <= y+ <= 60 at Re_tau = 180)', 'Band'), ('0.2 <= y/delta <= 0.6', 'Outer')):
    for comp, ct in (('from_u_theta', 'X'), ('from_v_theta', 'Y')):
        for end in ('min', 'max'):
            ENTRIES.append(dict(name=f'nRvQuadPub{tag}{ct}{end.capitalize()}', file=PUBLISHED,       # the range label holds a '/'
                                key=(lambda r, c, e: lambda d: d['quadratic_form']['published']['digitized'][r][c][e])(rng, comp, end), fmt='{:.2f}',
                                note=f'coefficient of the published figure (Abe & Suga 2001, Fig. 8), {comp}, {rng}, {end}'))

# ---- VERIFICATION: verification table -----------------------------------------------------------------------------------
ENTRIES += [dict(name='nRvQuadReadLo', file=PUBLISHED, key=lambda d: sampled_height(d, 0), fmt='{:.1f}',
                 note='first accepted column of both components within the DNS fitting band, y+ of the LES'),
            dict(name='nRvQuadReadHi', file=PUBLISHED, key=lambda d: sampled_height(d, 1), fmt='{:.1f}',
                 note='last accepted column of both components within the DNS fitting band, y+ of the LES'),
            dict(name='nRvQuadMergeHeight', file=PUBLISHED, key='quadratic_form/published/curves_merge_up_to_y_over_delta', fmt='{:.2f}',
                 note='last column assigned a common reading, in y/delta'),
            dict(name='nRvQuadSourceFigure', file=PUBLISHED, key=lambda d: int(d['quadratic_form']['published']['figure'].split()[1].rstrip(',')),
                 fmt='{:d}', note='figure number in the source of the pointwise coefficient readings'),
            dict(name='nRvQuadReadMin', file=PUBLISHED, key='quadratic_form/published/comparison/long_waves/digitized_range/0', fmt='{:.2f}',
                 note='smallest pooled reading of the two curves over the sampled part of the fitting band'),
            dict(name='nRvQuadReadMax', file=PUBLISHED, key='quadratic_form/published/comparison/long_waves/digitized_range/1', fmt='{:.2f}',
                 note='largest pooled reading of the two curves over the sampled part of the fitting band'),
            dict(name='nRvGradLaunder', file=PUBLISHED, key='gradient_diffusion/launder_c1theta', fmt='{:.1f}',
                 note='Launder Eq. (2.16), c_1theta, from the original article'),
            dict(name='nRvGradReciprocal', file=PUBLISHED, key='gradient_diffusion/one_over_c1theta', fmt='{:.4f}',
                 note='reciprocal of c_1theta before rounding to the implemented coefficient'),
            dict(name='nRvGradTargets', file=PUBLISHED, key='gradient_diffusion/streamwise_peak_over_dns_twelve_targets/n', fmt='{:d}',
                 note='uniformly heated targets for the gradient-diffusion peak ratio'),
            dict(name='nRvGradFigWall', file=PUBLISHED, key='gradient_diffusion/fig7_coefficients/wall_normal_approx', fmt='{:.1f}',
                 note='approximate wall-normal coefficient described beside Fig. 7 of Abe and Suga'),
            dict(name='nRvGradFigHeight', file=PUBLISHED, key='gradient_diffusion/fig7_coefficients/outside_near_wall_y_over_delta', fmt='{:.1f}',
                 note='lower y/delta for the approximately constant wall-normal coefficient'),
            dict(name='nRvGradFigFactor', file=PUBLISHED, key='gradient_diffusion/fig7_coefficients/streamwise_to_wall_normal_greater_than', fmt='{:d}',
                 note='lower bound on the component coefficient ratio stated beside their Fig. 7')]
ENTRIES += [dict(name='nRvVerRows', file=VERIFICATION, key='n_rows', fmt='{:d}', note='rows of the verification table'),
            dict(name='nRvVerRowsCpu', file=VERIFICATION, key='n_rows_cpu', fmt='{:d}', note='rows run on the CPU'),
            dict(name='nRvVerRowsGpu', file=VERIFICATION, key='n_rows_gpu', fmt='{:d}', note='rows run on the GPU'),
            dict(name='nRvVerSuites', file=VERIFICATION, key=lambda d: len(d['suites']), fmt='{:d}', note='suites of checks'),
            dict(name='nRvVerGpuSuites', file=VERIFICATION, key=gpu_suite_count, fmt='{:d}',
                 note='distinct suites run on the production GPU, counting each production-step precision separately'),
            dict(name='nRvVerChecks', file=VERIFICATION, key=lambda d: sum(s['checks'] for s in d['suites'].values()), fmt='{:d}',
                 note='checks over all suites'),
            dict(name='nRvVerSplitExact', file=VERIFICATION, key='key_values/pressure_split|A1_split_is_exact/value', fmt='{:.0e}',
                 note='rapid plus slow pressure against the pressure of the solver (relative)'),
            dict(name='nRvVerNeumannOrder', file=VERIFICATION, key='key_values/pressure_split|A10_neumann_laplacian_second_order/value', fmt='{:.2f}',
                 note='observed order of the Neumann Laplacian'),
            # the two closure-code checks of F6
            dict(name='nRvCodeMeasuredXMin', file=VERIFICATION, key='closure_code/measured_terms/streamwise/min', fmt='{:.4f}',
                 note='pointwise reconstruction with measured complex local rates, turbulent and molecular transport, and measured wall-normal flux in shear production, streamwise profile error at kh = 2, smallest median'),
            dict(name='nRvCodeMeasuredXMax', file=VERIFICATION, key='closure_code/measured_terms/streamwise/max', fmt='{:.4f}',
                 note='the same, largest median'),
            dict(name='nRvCodeMeasuredYMin', file=VERIFICATION, key='closure_code/measured_terms/wall_normal/min', fmt='{:.4f}',
                 note='the same for the wall-normal flux, smallest median'),
            dict(name='nRvCodeMeasuredYMax', file=VERIFICATION, key='closure_code/measured_terms/wall_normal/max', fmt='{:.4f}',
                 note='the same for the wall-normal flux, largest median'),
            dict(name='nRvCodeCoupled', file=VERIFICATION, key='closure_code/coupled/value', fmt=sci2,
                 note='coupled mean-temperature solver given the DNS fluxes, largest relative error of the mean temperature')]

# ---- TARGETS: profile errors of Fig. 7's three relaxation variants on the twelve targets -------------------------
for vt, v in (('Const', 'CONST'), ('Coef', 'SHEAR'), ('Budget', 'BUDGET')):
    for end in ('min', 'max'):
        ENTRIES.append(dict(name=f'nRvInner{vt}{end.capitalize()}', file=TARGETS, key=f'ranges/{v}/qx_inner/{end}', fmt=pct1,
                            note=f'streamwise profile error over 5 <= y+ <= 100 on the twelve targets, A6 {v} (present180), {end} (%)'))
ENTRIES += [dict(name='nRvInnerCoefCloser', file=TARGETS, key='coefficient_profiles_closer_than_two_constants/targets/qx_inner', fmt='{:d}',
                 note='targets on which the coefficient profiles give a smaller profile error than the two constants'),
            dict(name='nRvPeakCoefCloser', file=TARGETS, key='coefficient_profiles_closer_than_two_constants/targets/qx_peak', fmt='{:d}',
                 note='targets on which the coefficient profiles give a smaller peak error than the two constants')]

ENTRIES += [dict(name='nRvSeVarNuMin', file=SENSITIVITY, key=lambda d: min(v['uniform_heating_targets']['nusselt_error']['min'] for k, v in d['variants'].items() if k != 'baseline'),
                 fmt=spct, note='smallest Nusselt-number error on the twelve targets over the eight variants (%)'),
            dict(name='nRvSeVarNuMax', file=SENSITIVITY, key=lambda d: max(v['uniform_heating_targets']['nusselt_error']['max'] for k, v in d['variants'].items() if k != 'baseline'),
                 fmt=spct, note='largest Nusselt-number error on the twelve targets over the eight variants (%)'),
            dict(name='nRvQuadPubRe', file=PUBLISHED, key=lambda d: float(__import__('re').search(r'Re_tau = ([0-9.]+)', d['quadratic_form']['published']['case']).group(1)),
                 fmt='{:.0f}', note='friction Reynolds number of the simulation of Abe and Suga (2001) whose Fig. 8 is read (their case 2)'),
            dict(name='nRvQuadPubPr', file=PUBLISHED, key=lambda d: float(__import__('re').search(r'Pr = ([0-9.]+)', d['quadratic_form']['published']['case']).group(1)),
                 fmt='{:.2f}', note='Prandtl number of that simulation')]
