"""Data of Figure 1(b, c): streamwise waveforms of the streamwise heat-flux budget at one height, prescribed profile
m = 1 at kh = 2, from the six independent realizations R1-R6 at Re_tau = 180.

At the cell of the lower half nearest y+ = 15 the script stores, for each realization and as the mean of the six
complex amplitudes (exp(ikx) convention, as channel_moments):
  q      the streamwise flux <u theta>;
  D      the removal by pressure and dissipation (channel_moments.removal, force form);
  drive  storage + advection - D (channel_moments.drive): by the budget, production + transport + source covariance +
         residual;
  P      the total production (channel_moments.production: mean temperature and velocity gradients, shear production
         included);
  r0     the conventional rate at that height: the real local removal rate of the uniform-heat-flux scalar of the
         same realization (conventional_rate.bounded);
  U      the mean velocity.
and the three quantities read from them at that height: the local rate ratio Re(-D/q)/r0, the gain
|q|/|drive/r0| (flux over the flux in equilibrium with the same drive), and the lag arg(drive/q) (phase of the drive
relative to the flux, positive: the flux lags), in degrees, as a fraction of the wavelength and in wall units.
Output: results/fig01_waveforms.{npz,json}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import channel_moments as C  # noqa: E402
from conventional_rate import bounded  # noqa: E402

YPLUS = 15.0
CASE = 'dev1'


def main():
    rows, acc = [], {}
    for label, run in C.realizations():
        cs = run.cases(keys=[CASE, 'F1_A'])
        f, fu = cs[CASE], cs['F1_A']
        lower = np.where(run.lower)[0]
        j = int(lower[np.argmin(np.abs(run.yp[lower] - YPLUS))])
        r0 = bounded(run, fu, 0)
        vals = dict(q=f['q'][0][j], D=C.removal(f, 0)[j], drive=C.drive(f, 0)[j], P=C.production(f, 0)[j],
                    p_S=f['p_s'][j], r0=r0[j], U=f['U'][j])
        k = f['k']
        rate_ratio = float(np.real(-vals['D'] / vals['q']) / vals['r0'])
        gain = float(abs(vals['q']) / abs(vals['drive'] / vals['r0']))
        lag = float(np.angle(vals['drive'] / vals['q']) * C.DEG)
        rows.append(dict(realization=label, yplus=float(run.yp[j]), kh=k, rate_ratio=rate_ratio, gain=gain, lag_deg=lag,
                         lag_fraction=lag / 360.0, lag_plus=lag / 360.0 * 2 * np.pi / k * run.re,
                         phase_removal_from_antiphase=float(np.angle(-vals['D'] / vals['q']) * C.DEG)))
        for key, v in vals.items():
            acc.setdefault(key, []).append(complex(v))
    mean = {key: complex(np.mean(v)) for key, v in acc.items()}
    k = rows[0]['kh']; re = 180.0
    lag_m = float(np.angle(mean['drive'] / mean['q']) * C.DEG)
    summary = dict(yplus=rows[0]['yplus'], kh=k, wavelength_plus=2 * np.pi / k * re,
                   rate_ratio_of_mean=float(np.real(-mean['D'] / mean['q']) / mean['r0'].real),
                   gain_of_mean=float(abs(mean['q']) / abs(mean['drive'] / mean['r0'].real)),
                   lag_of_mean_deg=lag_m, lag_of_mean_fraction=lag_m / 360.0, lag_of_mean_plus=lag_m / 360.0 * 2 * np.pi / k * re,
                   phase_removal_of_mean=float(np.angle(-mean['D'] / mean['q']) * C.DEG),
                   lag_behind_production_of_mean_deg=float(np.angle(mean['P'] / mean['q']) * C.DEG),
                   kU_over_r0=float(k * mean['U'].real / mean['r0'].real))
    for key in ('rate_ratio', 'gain', 'lag_deg', 'lag_fraction', 'lag_plus', 'phase_removal_from_antiphase'):
        summary[f'{key}_realizations'] = C.summarize([r[key] for r in rows])
    C.dump(C.OUT / 'fig01_waveforms.json', dict(definition=__doc__, case=CASE, realizations=rows, mean=mean, summary=summary))
    np.savez_compressed(C.OUT / 'fig01_waveforms.npz', **{f'{key}_mean': np.array(v) for key, v in mean.items()},
                        **{f'{key}_realizations': np.array(acc[key]) for key in acc}, kh=np.array(k), yplus=np.array(rows[0]['yplus']))
    print(summary)


if __name__ == '__main__':
    main()
