"""Numbers of Fig. 8 (wall heat flux) and its caption, from results/wall_flux_phase.json (src/wall_flux_phase.py) and
results/wall_heat_flux.json (src/wall_heat_flux.py). Convention: model over DNS in amplitude, model minus DNS in
phase (degrees, positive: the model leads). Re_tau = 395 numbers are on blocks 1-32 of re_tau_395 (72 h/u_tau).

Every caption statement of Fig. 8 is over the runs the figure draws (PLOTTED: production grid wall_twelve_wavenumbers
and long_waves, refined grid wall_twelve_wavenumbers_fine_grid, and re_tau_395), with the same model set, wavelength
intervals and statistic as the figure. The amplitude statement names its conduction solution ('LAM', the
mean-temperature equation with the DNS mean velocity and no turbulent flux; 'SHEAR', conduction in a linear shear, is
the other one and leaves the 3% band at shorter waves on both grids). Bounds introduced by 'at most' or 'within' are
rounded up (`up`); wavelength endpoints are the wavelengths of the cases in the stated interval, rounded to 100
(`lam100`) or 10 (`lam10`); each DNS phase half-width is from its own run: 200 resamples of the equal blocks of the
run, 16 blocks (32 at Re_tau = 395) except six on the refined grid (wall_flux_phase.json runs.<run>.blocks, draws).

LAM leaves the 3% amplitude band only on the sampled waves of lambda+ >= 4524 and leads the DNS in phase (positive
model minus DNS). The two ends of the lead at 1100 <= lambda+ <= 2500 are named by run: both are kh = 1, the refined
grid at Re_tau = 180 (lambda+ = 1131, the smallest) and Re_tau = 395 (lambda+ = 2482, the largest); `lead_end`
asserts that each is the extreme of the plotted interval and that every LAM phase difference of every plotted run is
positive (a lead).
"""
import math

BW = 'wall_flux_phase.json'
WALL = 'wall_heat_flux.json'
PROD = ('wall_twelve_wavenumbers', 'long_waves')
HIGH = ('re_tau_395',)
TURB = ('REL', 'REL-ONE', 'ALG', 'EDD', 'EDD-PRT', 'REL-CONV', 'REL-CONST')


def waves(d, tags):
    for t in tags:
        for e in d['runs'][t]['waves'].values():
            yield t, e


def vals(d, tags, model, key, lo=0.0, hi=1e9):
    return [e['models'][model][key] for t, e in waves(d, tags) if lo <= e['wavelength_plus'] <= hi and model in e['models']
            and key in e['models'][model] and e['models'][model][key] is not None]


def turb(d, tags, key, lo, hi):
    return [v for m in TURB for v in vals(d, tags, m, key, lo, hi)]


def mx(seq):
    return max(seq)


def up(v, nd=1):
    """rounded up at nd decimals, for a bound introduced by 'at most' or 'within'"""
    s = 10 ** nd
    return f'{math.ceil(v * s - 1e-9) / s:.{nd}f}'


def lam100(v):
    return f'{int(round(v, -2))}'


def lam10(v):
    return f'{int(round(v, -1))}'


PLOTTED = ('wall_twelve_wavenumbers', 'long_waves', 'wall_twelve_wavenumbers_fine_grid', 're_tau_395')   # the runs drawn in Fig. 8
TURB_ALL = TURB


def departures(d, models, lo=0.0, hi=1e9):
    """(|model minus DNS phase|, DNS half-width of the same run and wave) for every plotted run, wave and model."""
    return [(abs(e['models'][m]['phase_difference']), e['dns_phase_half_width']) for t, e in waves(d, PLOTTED)
            if lo <= e['wavelength_plus'] < hi for m in models if m in e['models'] and e['models'][m].get('phase_difference') is not None]


ENTRIES = [
    dict(name='nWhLamAmpShortDev', file=BW, key=lambda d: 100 * max(abs(v - 1) for v in vals(d, PROD + HIGH, 'LAM', 'amplitude_ratio', 0, 2500)), fmt='{:.1f}',
         note='largest departure (%) of the amplitude without turbulent flux (DNS mean velocity) from the DNS at lambda+ <= 2480, both Re_tau'),
    dict(name='nWhShearAmpShortDev', file=BW, key=lambda d: 100 * max(abs(v - 1) for v in vals(d, PROD + HIGH, 'SHEAR', 'amplitude_ratio', 0, 2500)), fmt='{:.1f}',
         note='same for conduction in a linear shear'),
    dict(name='nWhLamAmpLongMin', file=BW, key=lambda d: min(vals(d, PROD, 'LAM', 'amplitude_ratio', 4000)), fmt='{:.3f}', note='amplitude without turbulent flux over DNS, Re_tau = 180, lambda+ = 18096'),
    dict(name='nWhLamAmpLongMax', file=BW, key=lambda d: max(vals(d, PROD, 'LAM', 'amplitude_ratio', 4000)), fmt='{:.3f}', note='same, lambda+ = 4524'),
    dict(name='nWhLamAmpLongHigh', file=BW, key='runs/re_tau_395/waves/wall_dev_k0p5/models/LAM/amplitude_ratio', fmt='{:.3f}', note='same at Re_tau = 395, kh = 0.5 (lambda+ = 4964)'),
    dict(name='nWhLamPhaseLongMax', file=BW, key=lambda d: max(vals(d, PROD, 'LAM', 'phase_difference', 4000)), fmt='{:.1f}', note='phase lead without turbulent flux, Re_tau = 180, lambda+ >= 4524, max'),
    dict(name='nWhLamPhaseLongMin', file=BW, key=lambda d: min(vals(d, PROD, 'LAM', 'phase_difference', 4000)), fmt='{:.1f}', note='min'),
    dict(name='nWhLamPhaseMidMin', file=BW, key=lambda d: min(vals(d, PLOTTED, 'LAM', 'phase_difference', 1100, 2500)), fmt='{:.1f}', note='phase lead of the solution with the DNS mean velocity and no turbulent flux at 1100 <= lambda+ <= 2500, all plotted runs (refined grid included), min'),
    dict(name='nWhLamPhaseMidMax', file=BW, key=lambda d: max(vals(d, PLOTTED, 'LAM', 'phase_difference', 1100, 2500)), fmt='{:.1f}', note='max'),
    dict(name='nWhTurbPhaseMidMax', file=BW, key=lambda d: max(abs(v) for v in turb(d, PLOTTED, 'phase_difference', 1100, 2500)), fmt=lambda v: up(v), note='largest |phase difference| of a coupled turbulent closure at the same wavelengths, rounded up ("within")'),
    dict(name='nWhConstPhaseKOneHigh', file=BW, key='runs/re_tau_395/waves/wall_dev_k1/models/REL-CONST/phase_difference', fmt='{:.3f}', note='two rate constants, Re_tau = 395, kh = 1'),
    dict(name='nWhConstPhaseKTwoHigh', file=BW, key='runs/re_tau_395/waves/wall_dev_k2/models/REL-CONST/phase_difference', fmt='{:.3f}', note='two rate constants, Re_tau = 395, kh = 2'),
    dict(name='nWhLamKTwo', file=BW, key='paired/re180_kh2/LAM', fmt='{:.3f}', note='Re_tau = 180, kh = 2: no turbulent flux'),
    dict(name='nWhRelKTwo', file=BW, key='paired/re180_kh2/REL', fmt='{:.3f}', note='relaxation, rates of the uniform member'),
    dict(name='nWhAlgKTwo', file=BW, key='paired/re180_kh2/ALG', fmt='{:.3f}', note='relaxation without advection'),
    dict(name='nWhHalfWidthKTwo', file=BW, key='paired/re180_kh2/dns_half_width', fmt='{:.3f}', note='DNS phase half-width of that run at kh = 2'),
    dict(name='nWhRangeKTwo', file=BW, key='kh2/range_R1_R6', fmt='{:.3f}', note='range of the DNS phase over R1-R6 at kh = 2'),
    dict(name='nWhGridKTwo', file=BW, key='kh2/fine_minus_base', fmt='{:.3f}', note='refined minus production grid, DNS phase at kh = 2'),
    dict(name='nWhLamKSix', file=BW, key='paired/re180_kh6/LAM', fmt='{:.3f}', note='Re_tau = 180, kh = 6: no turbulent flux'),
    dict(name='nWhRelKSix', file=BW, key='paired/re180_kh6/REL', fmt='{:.3f}', note='kh = 6: relaxation'),
    dict(name='nWhAlgKSix', file=BW, key='paired/re180_kh6/ALG', fmt='{:.3f}', note='kh = 6: without advection'),
    dict(name='nWhLamKThirteen', file=BW, key='paired/re395_long_kh13/LAM', fmt='{:.3f}', note='Re_tau = 395, kh = 13: no turbulent flux'),
    dict(name='nWhConstKThirteen', file=BW, key='paired/re395_long_kh13/REL_CONST', fmt='{:.3f}', note='Re_tau = 395, kh = 13: two rate constants'),
    dict(name='nWhHalfWidthProdMax', file=BW, key=lambda d: max(e['dns_phase_half_width'] for e in d['runs']['wall_twelve_wavenumbers']['waves'].values()), fmt='{:.2f}',
         note='largest DNS phase half-width, production grid, kh = 0.5-6 (the series of wall_heat_flux.py)'),
    dict(name='nWhHalfWidthFineKHalf', file=BW, key='runs/wall_twelve_wavenumbers_fine_grid/waves/wall_k1/dns_phase_half_width', fmt='{:.2f}', note='refined grid, kh = 0.5 (six blocks)'),
    dict(name='nWhHalfWidthLongWave', file=BW, key='runs/long_waves/waves/wall_dev_k0p0625/dns_phase_half_width', fmt='{:.2f}', note='Re_tau = 180, kh = 0.0625'),
    dict(name='nWhHalfWidthHighKOne', file=BW, key='runs/re_tau_395/waves/wall_dev_k1/dns_phase_half_width', fmt='{:.3f}', note='Re_tau = 395, kh = 1 (200 resamples of 32 blocks)'),
    dict(name='nWhHalfWidthHighKTwo', file=BW, key='runs/re_tau_395/waves/wall_dev_k2/dns_phase_half_width', fmt='{:.3f}', note='Re_tau = 395, kh = 2'),
    dict(name='nWhHalfBoxPhaseShift', file=BW, key='kh2/half_box_minus_production_size_box', fmt='{:.3f}', note='half-size box minus production-size box, DNS phase at kh = 2'),
    dict(name='nWhCoupledLongMin', file=BW, key=lambda d: min(turb(d, PROD + HIGH, 'amplitude_ratio', 4000, 1e9)), fmt='{:.2f}', note='coupled turbulent closures over DNS, lambda+ >= 4524, min'),
    dict(name='nWhCoupledLongMax', file=BW, key=lambda d: max(turb(d, PROD + HIGH, 'amplitude_ratio', 4000, 1e9)), fmt='{:.2f}', note='max'),
    dict(name='nWhConvTolLong', file=BW, key='runs/long_waves/waves/wall_dev_k0p0625/models/REL-CONV/amplitude_ratio', fmt='{:.3f}', note='conventional rate profiles at kh = 0.0625: outside the recorded 5%'),
    dict(name='nWhInteriorRelMin', file=BW, key=lambda d: min(v for m in ('REL', 'REL-ONE', 'REL-CONV', 'REL-CONST') for v in vals(d, PROD + HIGH, m, 'interior_error_x')), fmt='{:.2f}', note='interior streamwise-flux error of the coupled relaxation closures, all waves, min'),
    dict(name='nWhInteriorRelMax', file=BW, key=lambda d: max(v for m in ('REL', 'REL-ONE', 'REL-CONV', 'REL-CONST') for v in vals(d, PROD + HIGH, m, 'interior_error_x')), fmt='{:.2f}', note='max'),
    dict(name='nWhInteriorAlgMin', file=BW, key=lambda d: min(vals(d, PROD + HIGH, 'ALG', 'interior_error_x')), fmt='{:.2f}', note='without advection, min'),
    dict(name='nWhInteriorAlgMax', file=BW, key=lambda d: max(vals(d, PROD + HIGH, 'ALG', 'interior_error_x')), fmt='{:.2f}', note='without advection, max'),
    dict(name='nWhStripLastHarmonic', file=WALL, key=lambda d: 100 * d['strip']['gaussian']['last_harmonic_effect'], fmt='{:.2f}', note='Gaussian strip: change of the DNS wall heat flux on dropping the last of twelve harmonics (%)'),
    dict(name='nWhStripRepresentation', file=WALL, key=lambda d: 100 * d['strip']['gaussian']['wall_temperature_representation_error'], fmt='{:.2f}', note='Gaussian strip: wall temperature represented by twelve harmonics to this % of its peak'),
    dict(name='nWhStripRelError', file=WALL, key=lambda d: 100 * d['strip']['gaussian']['closures']['REL']['error'], fmt='{:.1f}', note='Gaussian strip: relative L2 error of q_w(x) of the coupled relaxation closure (%)'),
    dict(name='nWhStripLamError', file=WALL, key=lambda d: 100 * d['strip']['gaussian']['closures']['LAM']['error'], fmt='{:.1f}', note='same without turbulent flux (%)'),
    dict(name='nWhStripCosineLastHarmonic', file=WALL, key=lambda d: 100 * d['strip']['raised_cosine']['last_harmonic_effect'], fmt='{:.2f}', note='raised-cosine strip of half-width h, last-harmonic effect (%)'),
    dict(name='nWhShortDepMax', file=BW, key=lambda d: max(p for p, h in departures(d, ('SHEAR', 'LAM') + TURB_ALL, 0, 1100)), fmt=lambda v: up(v),
         note='largest |phase difference| of any model (both conduction solutions and every coupled closure) from the DNS of its run at lambda+ < 1100, plotted runs'),
    dict(name='nWhShortTurbMax', file=BW, key=lambda d: max(p for p, h in departures(d, TURB_ALL, 0, 1100)), fmt=lambda v: up(v),
         note='same, coupled turbulent closures only'),
    dict(name='nWhShortPairs', file=BW, key=lambda d: len(departures(d, ('SHEAR', 'LAM') + TURB_ALL, 0, 1100)), fmt='{:d}',
         note='number of model-wave departures at lambda+ < 1100 in the plotted runs (conduction and coupled closures)'),
    dict(name='nWhShortUnresolved', file=BW, key=lambda d: sum(p <= h for p, h in departures(d, ('SHEAR', 'LAM') + TURB_ALL, 0, 1100)), fmt='{:d}',
         note='of these, departures not larger than the DNS phase half-width of their own run (relaxation at kh = 2.5, Re_tau = 180; two rate constants at kh = 4, Re_tau = 395)'),
    dict(name='nWhClosurePairsAll', file=BW, key=lambda d: len(departures(d, TURB_ALL)), fmt='{:d}',
         note='coupled turbulent closure departures over all plotted waves'),
    dict(name='nWhClosureUnresolvedAll', file=BW, key=lambda d: sum(p <= h for p, h in departures(d, TURB_ALL)), fmt='{:d}',
         note='of these, not larger than the DNS half-width of their run (adds the calibrated eddy diffusivity at kh = 0.5, Re_tau = 180)'),
]


def amp_exceed(d, model, lo=0.0, hi=1e9, tol=0.03):
    """(lambda+, |amplitude ratio - 1|) of every plotted wave where the model leaves the 3% band"""
    return [(e['wavelength_plus'], abs(e['models'][model]['amplitude_ratio'] - 1)) for t, e in waves(d, PLOTTED)
            if lo <= e['wavelength_plus'] < hi and abs(e['models'][model]['amplitude_ratio'] - 1) > tol]


def mid_waves(d):
    return [e['wavelength_plus'] for t, e in waves(d, PLOTTED) if 1100 <= e['wavelength_plus'] <= 2500]


def inside_names(d):
    """the departures at lambda+ < 1100 not larger than the DNS half-width of their run, as 'run:wave:model'"""
    return [f"{t}:{n}:{m}" for t in PLOTTED for n, e in d['runs'][t]['waves'].items() if e['wavelength_plus'] < 1100
            for m in ('SHEAR', 'LAM') + TURB_ALL if m in e['models'] and e['models'][m].get('phase_difference') is not None
            and abs(e['models'][m]['phase_difference']) <= e['dns_phase_half_width']]


ENTRIES += [
    dict(name='nWhLambdaLong', file=BW, key=lambda d: min(l for l, _ in amp_exceed(d, 'LAM')), fmt=lam100,
         note='smallest wavelength at which the solution with the DNS mean velocity leaves the 3% amplitude band, plotted runs (4524, kh = 0.25 at Re_tau = 180)'),
    dict(name='nWhLamAmpInsideMax', file=BW, key=lambda d: 100 * max(abs(e['models']['LAM']['amplitude_ratio'] - 1) for t, e in waves(d, PLOTTED) if e['wavelength_plus'] < 4500),
         fmt=lambda v: up(v), note='largest |amplitude ratio - 1| of the solution with the DNS mean velocity at lambda+ < 4500, plotted runs (%), rounded up'),
    dict(name='nWhShearExceedLo', file=BW, key=lambda d: min(l for l, _ in amp_exceed(d, 'SHEAR', 0, 4500)), fmt=lam10,
         note='conduction in a linear shear: shortest plotted wavelength (< 4500) outside the 3% amplitude band'),
    dict(name='nWhShearExceedHi', file=BW, key=lambda d: max(l for l, _ in amp_exceed(d, 'SHEAR', 0, 4500)), fmt=lam10,
         note='same, longest'),
    dict(name='nWhShearExceedMax', file=BW, key=lambda d: 100 * max(a for _, a in amp_exceed(d, 'SHEAR', 0, 4500)), fmt=lambda v: up(v, 2),
         note='same, largest departure from the DNS amplitude (%), rounded up (1.0322 on the refined grid at kh = 1.5)'),
    dict(name='nWhShearFineKThreeHalves', file=BW, key='runs/wall_twelve_wavenumbers_fine_grid/waves/wall_k3/models/SHEAR/amplitude_ratio', fmt='{:.4f}',
         note='conduction in a linear shear over DNS, refined grid, kh = 1.5 (lambda+ = 754)'),
    dict(name='nWhLambdaMidMin', file=BW, key=lambda d: min(mid_waves(d)), fmt=lam100, note='shortest wavelength of the plotted cases in 1100 <= lambda+ <= 2500 (1131)'),
    dict(name='nWhLambdaMidMax', file=BW, key=lambda d: max(mid_waves(d)), fmt=lam100, note='longest (2482)'),
    dict(name='nWhBlocksProd', file=BW, key='runs/wall_twelve_wavenumbers/blocks', fmt='{:d}', note='blocks of the production-grid runs resampled for the DNS phase half-width'),
    dict(name='nWhBlocksFine', file=BW, key='runs/wall_twelve_wavenumbers_fine_grid/blocks', fmt='{:d}', note='blocks of the refined-grid run'),
    dict(name='nWhBlocksHigh', file=BW, key='runs/re_tau_395/blocks', fmt='{:d}', note='blocks of the Re_tau = 395 sample (72 h/u_tau; 16 in the 36 h record)'),
    dict(name='nWhDraws', file=BW, key='runs/wall_twelve_wavenumbers/draws', fmt='{:d}', note='bootstrap resamples per run'),
    dict(name='nWhInsideRelTwoHalf', file=BW, key=lambda d: abs(d['runs']['wall_twelve_wavenumbers']['waves']['wall_k5']['models']['REL']['phase_difference']), fmt='{:.3f}',
         note='|phase difference| of the relaxation closure, production grid, kh = 2.5 (inside its run\'s DNS half-width)'),
    dict(name='nWhInsideRelTwoHalfWidth', file=BW, key='runs/wall_twelve_wavenumbers/waves/wall_k5/dns_phase_half_width', fmt='{:.3f}', note='DNS half-width of that run at kh = 2.5'),
    dict(name='nWhInsideConstFour', file=BW, key=lambda d: abs(d['runs']['re_tau_395']['waves']['wall_dev_k4']['models']['REL-CONST']['phase_difference']), fmt='{:.3f}',
         note='|phase difference| of the two-constant closure, Re_tau = 395, kh = 4 (inside its run\'s DNS half-width)'),
    dict(name='nWhInsideConstFourWidth', file=BW, key='runs/re_tau_395/waves/wall_dev_k4/dns_phase_half_width', fmt='{:.3f}', note='DNS half-width of that run at kh = 4'),
    dict(name='nWhStripDnsMin', file='wall_heat_flux_strip_gaussian.npz', key=lambda z: float(z['dns'].min() / z['dns'].max()), fmt='{:.3f}',
         note='Gaussian strip: downstream minimum of the DNS wall heat flux over its positive peak'),
    dict(name='nWhStripRelMin', file='wall_heat_flux_strip_gaussian.npz', key=lambda z: float(z['relaxation'].min() / z['dns'].max()), fmt='{:.3f}',
         note='Gaussian strip: downstream minimum of the coupled relaxation closure over the DNS peak'),
]


def lead_end(run, wave, which):
    """LAM phase lead of one named case, asserted to be the smallest ('min') or largest ('max') over the plotted runs at
    1100 <= lambda+ <= 2500, every plotted LAM phase difference being positive (conduction leads the DNS)."""
    def f(d):
        v = d['runs'][run]['waves'][wave]['models']['LAM']['phase_difference']
        mid = vals(d, PLOTTED, 'LAM', 'phase_difference', 1100, 2500)
        assert v == (min(mid) if which == 'min' else max(mid)), (run, wave, which)
        assert all(x > 0 for x in vals(d, PLOTTED, 'LAM', 'phase_difference')), 'a LAM phase difference is not a lead'
        return v
    return f


ENTRIES += [
    dict(name='nWhLamLeadKOneFine', file=BW, key=lead_end('wall_twelve_wavenumbers_fine_grid', 'wall_k2', 'min'), fmt='{:.1f}',
         note='conduction with the DNS mean velocity, no turbulent flux: phase lead over the DNS (model minus DNS), Re_tau = 180, refined grid, kh = 1 (lambda+ = 1131); the smallest at 1100-2500'),
    dict(name='nWhLamLeadKOneHigh', file=BW, key=lead_end('re_tau_395', 'wall_dev_k1', 'max'), fmt='{:.1f}',
         note='same, Re_tau = 395, kh = 1 (lambda+ = 2482), blocks 1-32; the largest at 1100-2500'),
]
