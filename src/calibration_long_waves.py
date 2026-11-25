"""The calibrations of calibration_identifiability.py, made on R1, tested at wavenumbers never used for calibration.

The test cases are every modulated case of the long-wave run (`long_waves`, a continuation of R1): the eight
prescribed profiles at kh = 0.25 and 1, m = 1 at kh = 0.0625, 0.125 and 0.75, the volumetric source at kh = 0.25, 1
and 2, and the heated wall at kh = 0.0625, 0.125 and 0.25.

The functions `fields`, `calibration_samples`, `calibrate` and `score` of calibration_identifiability.py are used
unchanged, with its two calibration sets: U, the eight uniform members of the prescribed-profile pairs of R1; J, U
plus the eight modulated members of R1 at kh = 2, with both members of the tested pair left out only when the test is
that profile at kh = 2 (never the case here: every test wavenumber differs from 2 except that of the volumetric
source at kh = 2, which is not a prescribed profile). The long-wave run continues R1, the calibration realization, so
these tests measure the dependence on wavenumber on the same velocity realization, not the variation between
realizations; each score is a single record.

Scores as in calibration_identifiability.py: relative L2 error over 5 <= y+ <= 60 of the modelled removal term
("removal"; summarized as sink_min and sink_max) and of the flux obtained when the modelled removal term closes the
measured budget ("flux"), with its amplitude and phase.
Outputs: results/calibration_long_waves.{json,md}.
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import calibration_identifiability as CALIBRATION  # noqa: E402

RUN = 'long_waves'


def main():
    train = C.realization(C.SEEDS[0]); tc = train.cases()
    wfull = train.band(); idx = np.where(wfull > 0)[0]; w = wfull[idx]
    cal = {}
    for i in (0, 1):
        for kind in CALIBRATION.SETS:
            cal[(i, kind, None)] = CALIBRATION.calibrate(CALIBRATION.calibration_samples(train, tc, i, kind), idx)
            if kind == 'J':
                for m in C.PROFILES:
                    cal[(i, kind, m)] = CALIBRATION.calibrate(CALIBRATION.calibration_samples(train, tc, i, kind, m), idx)

    def coefficients(i, kind, name, same_wavenumber):          # as in calibration_identifiability.main
        m = CALIBRATION.profile_of(name)
        return cal[(i, kind, m if (kind == 'J' and same_wavenumber and m is not None) else None)]

    run = C.Run(C.RUNS / RUN); cs = run.cases()
    wb = run.band(); idb = np.where(wb > 0)[0]
    assert np.array_equal(idb, idx) and np.allclose(wb[idb], w), 'the long-wave run must share the band grid of R1'
    out = {}
    for name, f in cs.items():
        if not f['k']:
            continue
        for i, c in ((0, 'x'), (1, 'y')):
            F = CALIBRATION.fields(run, f, i)
            for kind in CALIBRATION.SETS:
                co = coefficients(i, kind, name, abs(f['k'] - 2.0) < 1e-9)
                for model in CALIBRATION.MODELS:
                    out[f'{RUN}:{name}|{c}|{kind}|{model}'] = dict(kh=f['k'], **CALIBRATION.score(model, co[model], F, idx, w))
    summary = {}
    for fam, pick in (('prescribed', lambda n: n.startswith('dev')), ('source', lambda n: n.startswith('src')),
                      ('wall', lambda n: n.startswith('wall'))):
        for kh in sorted({v['kh'] for k, v in out.items() if pick(k.split(':')[1].split('|')[0])}):
            for kind in CALIBRATION.SETS:
                for model in CALIBRATION.MODELS:
                    vals = [v['removal'] for k, v in out.items() if pick(k.split(':')[1].split('|')[0]) and v['kh'] == kh
                            and k.endswith(f'|x|{kind}|{model}')]
                    flux = [v['flux'] for k, v in out.items() if pick(k.split(':')[1].split('|')[0]) and v['kh'] == kh
                            and k.endswith(f'|x|{kind}|{model}')]
                    if vals:
                        summary[f'{fam}|kh{kh:g}|x|{kind}|{model}'] = dict(n=len(vals), sink_min=min(vals), sink_max=max(vals),
                                                                          flux_min=min(flux), flux_max=max(flux))
    C.dump(C.OUT / 'calibration_long_waves.json', dict(definition=__doc__, run=RUN, tests=out, summary=summary))
    L = ['# Calibrations of R1 tested on the long-wave continuation of R1 (single records; streamwise)', '',
         'Error of the modelled removal term and flux error, min-max over the cases of each family at each wavenumber.', '',
         '| family | kh | n | U SUM | U SPLIT | U ONE | J SUM | J SPLIT | J ONE |', '|---|---|---|---|---|---|---|---|---|']
    fams = sorted({k.split('|')[0] for k in summary}, key=['prescribed', 'source', 'wall'].index)
    for fam in fams:
        for kh in sorted({float(k.split('|')[1][2:]) for k in summary if k.startswith(fam + '|')}):
            cells = []
            n = None
            for kind in CALIBRATION.SETS:
                for model in ('SUM', 'SPLIT', 'ONE'):
                    s = summary.get(f'{fam}|kh{kh:g}|x|{kind}|{model}')
                    n = s['n'] if s else n
                    cells.append('' if not s else (f"{s['sink_min']:.2f}" if s['n'] == 1 else f"{s['sink_min']:.2f}-{s['sink_max']:.2f}"))
            L.append(f'| {fam} | {kh:g} | {n} | ' + ' | '.join(cells) + ' |')
    (C.OUT / 'calibration_long_waves.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
