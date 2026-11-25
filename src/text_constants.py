"""Numbers of presentation that the text prints and that no analysis module writes, each checked against its user.

Writes results/text_constants.json (read by src/numbers/numbers_text.py):

dimensional_example
    An illustration of the sampled heating wavelengths in air: friction velocity u_tau = 0.3 m/s and kinematic
    viscosity nu = 1.5e-5 m^2/s (air near 20 C), so that one wall unit nu/u_tau is 0.05 mm. The wavelengths
    lambda+ = 2 pi Re_tau / kh of every sampled modulated case are read from the scores of the long-wave run and of
    the run at Re_tau = 395 (prediction_scores_long_waves.json, prediction_scores_re_tau_395.json) and from
    conventional_rate.json (wall_twelve_wavenumbers, wavenumber_sweep and the six realizations at kh = 2); their
    extremes are converted to millimetres and metres. The two inputs are the only typed values of this file; they
    are an example, not data.

conventions
    removal_phase_threshold_deg = 90: a part of the removal whose phase lies within +-90 deg of minus the flux has a
        positive real rate and removes flux (cos 90 deg = 0, asserted).
    wall_flux_band = 0.03: the descriptive band of Fig. 8(a); asserted to be the band drawn by
        src/figures/fig08_wall_heat_flux.py (axhspan(0.97, 1.03)) and the tolerance of numbers_fig08.amp_exceed.
    half_width_percent = 95: the DNS phase half-width is half the 2.5-97.5 percentile span of the block bootstrap;
        asserted against the definition stored in wall_flux_phase.json.

Usage (from the repository root):  python3 src/text_constants.py
"""
from pathlib import Path
import json
import math

import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import channel_moments as C  # noqa: E402

RES = C.OUT
OUT = RES / 'text_constants.json'

U_TAU = 0.3        # m/s, example friction velocity
NU_AIR = 1.5e-5    # m^2/s, air near 20 C


def wavelengths():
    lam = []
    for run, re in (('long_waves', 180.0), ('re_tau_395', 395.0)):
        d = json.loads((RES / f'prediction_scores_{run}.json').read_text())
        lam += [(2 * math.pi * re / c['kh'], f'prediction_scores_{run}:{k}') for k, c in d['cases'].items() if c['kh'] > 0]
    conv = json.loads((RES / 'conventional_rate.json').read_text())
    for grp in ('wall_twelve_wavenumbers', 'wavenumber_sweep'):
        lam += [(2 * math.pi * 180.0 / e['kh'], f'conventional_rate:{grp}:{k}') for k, e in conv['wavenumber'][grp].items()
                if isinstance(e, dict) and e.get('kh', 0) > 0]     # kh = 0: the uniform members
    lam.append((2 * math.pi * 180.0 / 2.0, 'conventional_rate:kh2 (the six realizations at kh = 2)'))
    return lam


def conventions():
    fig = (HERE / 'figures' / 'fig08_wall_heat_flux.py').read_text()
    reg = (HERE / 'numbers' / 'numbers_fig08.py').read_text()
    band = 0.03
    assert f'axhspan({1 - band:.2f}, {1 + band:.2f}' in fig, 'Fig. 8(a) no longer draws the 3% band'
    assert f'tol={band}' in reg, 'numbers_fig08.amp_exceed no longer uses the 3% band'
    wp = json.loads((RES / 'wall_flux_phase.json').read_text())
    lo, hi = 2.5, 97.5
    assert f'{lo}-{hi} percentile' in wp['definition'], 'wall_flux_phase.json no longer defines the 2.5-97.5 percentile span'
    threshold = 90.0
    assert abs(math.cos(math.radians(threshold))) < 1e-12
    return dict(removal_phase_threshold_deg=threshold, wall_flux_band=band, half_width_percentiles=[lo, hi],
                half_width_percent=hi - lo,
                checked_against=['src/figures/fig08_wall_heat_flux.py', 'src/numbers/numbers_fig08.py',
                                 'results/wall_flux_phase.json:definition'])


def main():
    lam = wavelengths()
    lo, hi = min(lam), max(lam)
    wall_unit = NU_AIR / U_TAU
    out = dict(
        definition=__doc__,
        dimensional_example=dict(u_tau_m_per_s=U_TAU, nu_m2_per_s=NU_AIR, wall_unit_mm=1e3 * wall_unit,
                                 lambda_plus_min=lo[0], lambda_plus_min_case=lo[1], lambda_plus_max=hi[0],
                                 lambda_plus_max_case=hi[1], lambda_min_mm=1e3 * wall_unit * lo[0],
                                 lambda_max_m=wall_unit * hi[0], n_cases=len(lam)),
        conventions=conventions())
    OUT.write_text(json.dumps(out, indent=1) + '\n')
    e = out['dimensional_example']
    print(f"wrote {OUT}: wall unit {e['wall_unit_mm']:.3f} mm, lambda+ {e['lambda_plus_min']:.1f} "
          f"({e['lambda_plus_min_case']}) to {e['lambda_plus_max']:.1f} ({e['lambda_plus_max_case']}): "
          f"{e['lambda_min_mm']:.2f} mm to {e['lambda_max_m']:.3f} m")


if __name__ == '__main__':
    main()
