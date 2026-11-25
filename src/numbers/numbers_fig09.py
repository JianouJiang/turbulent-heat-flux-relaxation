"""Numbers printed with Figure 9 (what a calibration on uniform heating determines), from
results/calibration_identifiability.json (src/calibration_identifiability.py).

kh2: fits on R1, tests on the five realizations R2-R6 (median, min, max; n = 5). Calibration sets as
calibration_identifiability.py forms them: U, the eight uniform members of the prescribed-profile pairs of R1; J, U
plus the eight members of R1 modulated at kh = 2. A prescribed profile tested at kh = 2 has both R1 members of its
pair left out of its J fit (seven plus seven); every test under uniform heating (ref1-ref8 and wall_ref) and the
heated wall (wall_dev, and the kh = 4 records) use the J fit on all eight pairs, as the caption of Fig. 9 says.

The uniform-heating control: 'TestUnif' entries are tests of the R1 fits on the uniform members ref1-ref8 (and
wall_ref) of R2-R6, the thermal condition of calibration set U but other realizations; 'TestMod' entries are the same
fits on the modulated members dev1-dev8 at kh = 2. Medians over R2-R6, range over the eight profiles. The 'TestUnif'
ranges are over the eight prescribed profiles ref1-ref8 only; the uniformly heated wall is given apart
(nCaSumTestUnifWallSink, nCaSumTestUnifWallFlux). Profile 1 under the sum fit on set U (nCaProfOneTest*) is ringed
in both blocks of Fig. 9(d, e).

other_wavenumbers: single scores of one run each, the wavenumber sweep (continuing R6) and the heated wall at twelve
wavenumbers (continuing R1, the calibration realization); kh = 4 is wall_dev_k4 and wall_k8 respectively.
"""
F = 'calibration_identifiability.json'
PROF = [f'dev{m}' for m in range(1, 9)]


def over_profiles(kind, fit):
    return lambda d: (min(d['kh2'][f'{p}|x|{kind}|{fit}']['removal']['median'] for p in PROF),
                      max(d['kh2'][f'{p}|x|{kind}|{fit}']['removal']['median'] for p in PROF))


def test_range(kind, fit, score, members, cal='U'):
    names = [f'{kind}{m}' for m in range(1, 9)]
    return lambda d: (min(d['kh2'][f'{n}|x|{cal}|{fit}'][score]['median'] for n in names),
                      max(d['kh2'][f'{n}|x|{cal}|{fit}'][score]['median'] for n in names))


def kh4_all(d):
    v = [d['other_wavenumbers'][f'{r}|x|{k}|{f}']['removal'] for r in ('wavenumber_sweep:wall_dev_k4', 'wall_twelve_wavenumbers:wall_k8')
         for k in ('U', 'J') for f in ('ONE', 'SUM', 'SPLIT')]
    return min(v), max(v)


ENTRIES = [
    dict(name='nCaSumUniform', file=F, key=over_profiles('U', 'SUM'), fmt='{:.2f}',
         note='removal error, sum fit on uniform heating, eight profiles at kh = 2, medians over R2-R6 (range)'),
    dict(name='nCaSplitUniform', file=F, key=over_profiles('U', 'SPLIT'), fmt='{:.2f}',
         note='same, split fit (range)'),
    dict(name='nCaOneUniform', file=F, key=over_profiles('U', 'ONE'), fmt='{:.2f}',
         note='same, one term (range)'),
    dict(name='nCaSumJoint', file=F, key=over_profiles('J', 'SUM'), fmt='{:.2f}',
         note='removal error, sum fit with the modulated profiles added (seven plus seven), eight profiles (range)'),
    dict(name='nCaProfOneJoint', file=F, key='kh2/dev1|x|J|SUM/removal/median', fmt='{:.3f}',
         note='profile 1, sum fit, joint calibration without its pair, median over R2-R6 (0.19340)'),
    dict(name='nCaWallSumU', file=F, key='kh2/wall_dev|x|U|SUM/removal/median', fmt='{:.3f}',
         note='heated wall kh = 2, sum fit on uniform heating, median over R2-R6'),
    dict(name='nCaWallSumURange', file=F, key=lambda d: (d['kh2']['wall_dev|x|U|SUM']['removal']['min'], d['kh2']['wall_dev|x|U|SUM']['removal']['max']),
         fmt='{:.3f}', note='same, range over R2-R6'),
    dict(name='nCaWallSumJ', file=F, key='kh2/wall_dev|x|J|SUM/removal/median', fmt='{:.3f}',
         note='heated wall kh = 2, sum fit with all eight pairs, median over R2-R6'),
    dict(name='nCaWallSumJRange', file=F, key=lambda d: (d['kh2']['wall_dev|x|J|SUM']['removal']['min'], d['kh2']['wall_dev|x|J|SUM']['removal']['max']),
         fmt='{:.3f}', note='same, range over R2-R6'),
    dict(name='nCaKfourTestU', file=F, key='other_wavenumbers/wavenumber_sweep:wall_dev_k4|x|U|SUM/removal', fmt='{:.3f}',
         note='heated wall kh = 4, sum fit on uniform heating, single score of the run continuing R6'),
    dict(name='nCaKfourTestJ', file=F, key='other_wavenumbers/wavenumber_sweep:wall_dev_k4|x|J|SUM/removal', fmt='{:.3f}',
         note='same run, joint fit'),
    dict(name='nCaKfourCalU', file=F, key='other_wavenumbers/wall_twelve_wavenumbers:wall_k8|x|U|SUM/removal', fmt='{:.3f}',
         note='heated wall kh = 4, sum fit on uniform heating, single score of the run continuing R1 (calibration parent)'),
    dict(name='nCaKfourCalJ', file=F, key='other_wavenumbers/wall_twelve_wavenumbers:wall_k8|x|J|SUM/removal', fmt='{:.3f}',
         note='same run, joint fit'),
    dict(name='nCaKfourAll', file=F, key=kh4_all, fmt='{:.2f}',
         note='heated wall kh = 4, removal error over both runs, all fits and both sets (range of single scores)'),
    # ---- the same R1 fits tested under uniform heating (R2-R6) beside the modulated tests
    dict(name='nCaSumTestUnifSink', file=F, key=test_range('ref', 'SUM', 'removal', 8), fmt='{:.2f}',
         note='removal error, sum fit on set U, tested on the uniform members ref1-ref8 of R2-R6 (medians; range over the eight prescribed profiles, the wall apart)'),
    dict(name='nCaSumTestUnifFlux', file=F, key=test_range('ref', 'SUM', 'flux', 8), fmt='{:.2f}',
         note='error of the flux the sum fit gives, same tests (range over the eight prescribed profiles, the wall apart)'),
    dict(name='nCaSumTestUnifWallFlux', file=F, key='kh2/wall_ref|x|U|SUM/flux/median', fmt='{:.1f}',
         note='flux error of the sum fit on set U, uniformly heated wall (wall_ref), median over R2-R6 (printed apart from the profile range)'),
    dict(name='nCaSumTestUnifWallSink', file=F, key='kh2/wall_ref|x|U|SUM/removal/median', fmt='{:.2f}',
         note='removal error of the sum fit, uniformly heated wall, median over R2-R6'),
    dict(name='nCaSplitTestUnifSink', file=F, key=test_range('ref', 'SPLIT', 'removal', 8), fmt='{:.2f}',
         note='removal error, split fit on set U, uniform tests (range over profiles)'),
    dict(name='nCaSplitTestUnifFlux', file=F, key=test_range('ref', 'SPLIT', 'flux', 8), fmt='{:.2f}',
         note='flux error, split fit on set U, uniform tests (range over profiles)'),
    dict(name='nCaOneTestUnifSink', file=F, key=test_range('ref', 'ONE', 'removal', 8), fmt='{:.2f}',
         note='removal error, one term on set U, uniform tests (range over profiles)'),
    dict(name='nCaOneTestUnifFlux', file=F, key=test_range('ref', 'ONE', 'flux', 8), fmt='{:.2f}',
         note='flux error, one term on set U, uniform tests (range over profiles)'),
    dict(name='nCaSumTestModFlux', file=F, key=test_range('dev', 'SUM', 'flux', 8), fmt='{:.2f}',
         note='flux error, sum fit on set U, modulated tests at kh = 2 (range over profiles)'),
    dict(name='nCaSplitTestModFlux', file=F, key=test_range('dev', 'SPLIT', 'flux', 8), fmt='{:.2f}',
         note='flux error, split fit on set U, modulated tests at kh = 2 (range over profiles)'),
    dict(name='nCaOneTestModFlux', file=F, key=test_range('dev', 'ONE', 'flux', 8), fmt='{:.2f}',
         note='flux error, one term on set U, modulated tests at kh = 2 (range over profiles)'),
    dict(name='nCaProfOneTestUnifSink', file=F, key='kh2/ref1|x|U|SUM/removal/median', fmt='{:.3f}',
         note='profile 1, sum fit on set U, uniform member of R2-R6: removal error (median); ringed in Fig. 9(d), left'),
    dict(name='nCaProfOneTestUnifFlux', file=F, key='kh2/ref1|x|U|SUM/flux/median', fmt='{:.3f}',
         note='same: flux error (median)'),
    dict(name='nCaProfOneTestModSink', file=F, key='kh2/dev1|x|U|SUM/removal/median', fmt='{:.3f}',
         note='profile 1, the same sum fit on set U, modulated member at kh = 2: removal error (median); ringed in Fig. 9(d), right'),
    dict(name='nCaProfOneTestModFlux', file=F, key='kh2/dev1|x|U|SUM/flux/median', fmt='{:.3f}',
         note='same: flux error (median)'),
]
