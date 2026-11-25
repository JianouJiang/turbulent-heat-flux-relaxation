"""Recipe of the constants of the recommended closure, and an example of the band phase.

The paper prints how the four constants of the recommended closure are obtained, so that a reader can repeat the
calibration. This module derives them again from the moments with the functions the analyses use and writes the
recipe, with the samples, heights and weights, beside the values, so that the paper prints the recipe through
generated macros:

  * rate constants c_x and c_y (as in prediction_baselines.py): the uniform-heat-flux scalar of the present DNS at
    Re_tau = 180, mean of the six realizations R1-R6, lower wall, in wall units, with the dissipation rate of Lee &
    Moser (2015) at Re_tau = 180 (rate_laws_and_prediction.own_dns); its removal rates r_i = -D_i/<u_i theta>
    (public_databases.rates); c_x is the mean of r_x <uu>/eps at 40 equally spaced heights of 5 <= y+ <= 30, c_y the
    mean of r_y nu_t/<vv> at 40 equally spaced heights of 20 <= y+ <= min(90, Re_tau/2), the profiles linearly
    interpolated;
  * transport coefficients sigma_x and sigma_y: the uniform-heat-flux scalar of realization R1 alone;
    sigma_i = sum w M_i^2 / sum w M_i T_t,i over the cells of the lower half-channel, w their widths, T_t,i the
    measured turbulent transport and M_i = d/dy(nu_t d<u_i theta>/dy) by second-order finite volumes on the cell
    centres of the whole channel with zero value at both walls (closure_input_checks.fv_diffusion_matrix), where in
    the channel
        nu_t = max[0, -<uv> S/(S^2 + 1e-3)],  S = dU/dy in units of u_tau/h;
    the result is checked against closure_classes.Calibration, which the analyses use (with nu_t = -<uv>/S the same
    fit gives sigma_y = 0.971, results/closure_input_checks.json);
  * the complex band quotient Z = -<q, D>_w/<q, q>_w of the streamwise flux of profile m = 1 at kh = 2 in R1
    (channel_moments.band_rate), its real part (the band removal rate) and its argument (the band phase), both in the
    units of the simulation (u_tau/h), to show that the phase is taken of Z, not of its real part.

Reads the moments and results/prediction_baselines.json, lag_two_term_closure.json and removal_relaxation.json.
Output: results/closure_constants_recipe.json. Usage (from the repository root):

    python3 src/closure_constants_recipe.py
"""
from pathlib import Path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import channel_moments as C  # noqa: E402
import rate_laws_and_prediction as PRED  # noqa: E402
from closure_classes import Calibration  # noqa: E402
from closure_input_checks import fv_diffusion_matrix, S0SQ  # noqa: E402

OUT = C.OUT / 'closure_constants_recipe.json'
NPOINTS = 40
CX_INTERVAL = (5.0, 30.0)
CY_INTERVAL = (20.0, 90.0)


def main():
    baselines = json.loads((C.OUT / 'prediction_baselines.json').read_text())
    archived = baselines['two_constant_rounding']['unrounded']['constants']
    printed = baselines['two_constant_rounding']['three_decimals']['constants']

    # ---- transport coefficients: R1, uniform-heat-flux scalar ------------------------------------------------
    r1 = C.realization(C.SEEDS[0])
    f1 = r1.cases(keys=['F1_A'])['F1_A']
    S = np.gradient(f1['U'], r1.y, edge_order=2)                        # u_tau/h
    nu_t = np.clip(-f1['R'][0, 1] * S / (S ** 2 + S0SQ), 0.0, None)         # u_tau h, the channel form
    L = fv_diffusion_matrix(r1.y, r1.hc, nu_t)
    w = r1.hc * (r1.y < 0)
    sigma = []
    for i in (0, 1):
        M, Tt = L @ f1['q'][i].real, f1['D_t'][i].real
        sigma.append(float(np.sum(w * M * M) / np.sum(w * M * Tt)))
    production = Calibration(r1, f1).sigma               # the class the analyses use
    assert max(abs(a - b) for a, b in zip(sigma, production)) < 1e-12, (sigma, production)

    # ---- rate constants: mean of R1-R6, uniform-heat-flux scalar, Lee & Moser dissipation --------------------
    own = PRED.own_dns()['F1_A']
    cal = PRED.calibration_from(own, sigma=sigma)
    top = float(cal['top'])
    cy_hi = min(CY_INTERVAL[1], top)
    sel = lambda lo, hi, key: float(np.mean(np.interp(np.linspace(lo, hi, NPOINTS), cal['y'], cal[key])))
    cx = sel(*CX_INTERVAL, 'cx')
    cy = sel(CY_INTERVAL[0], cy_hi, 'cyS')

    checks = dict(cx=abs(cx - archived['c_x']), cy=abs(cy - archived['c_y']),
                  sigma_x=abs(sigma[0] - archived['transport'][0]), sigma_y=abs(sigma[1] - archived['transport'][1]))
    assert max(checks.values()) < 1e-12, checks
    rounded = dict(cx=round(cx, 3), cy=round(cy, 3), sigma_x=round(sigma[0], 3), sigma_y=round(sigma[1], 3))
    assert [rounded['cx'], rounded['cy'], [rounded['sigma_x'], rounded['sigma_y']]] == \
        [printed['c_x'], printed['c_y'], printed['transport']], (rounded, printed)

    # ---- band quotient of one case -----------------------------------------------------------------------------
    cs = r1.cases(keys={'dev1'})
    f = cs['dev1']
    w = r1.band()
    Z = C.band_rate(w, f, 0)
    lag = json.loads((C.OUT / 'lag_two_term_closure.json').read_text())['kh2']['dev1']
    per = lag['per_realization']['R1']

    out = dict(
        definition=__doc__,
        rate_constants=dict(
            sample='present DNS, Re_tau = 180, uniform-heat-flux scalar (F1_A), mean of the six realizations R1-R6, lower wall',
            dissipation=str(own.get('eps_source')), n_points=NPOINTS,
            c_x=dict(value=cx, interval_y_plus=list(CX_INTERVAL), profile='r_x <uu>/eps'),
            c_y=dict(value=cy, interval_y_plus=[CY_INTERVAL[0], cy_hi], profile='r_y nu_t/<vv>, nu_t = -<uv>/S'),
            re_tau=float(own['re']), half_channel_y_plus=top),
        transport_coefficients=dict(
            sample='present DNS, Re_tau = 180, uniform-heat-flux scalar (F1_A) of realization R1, lower half-channel',
            weights='cell widths of the lower half-channel',
            eddy_viscosity='nu_t = max[0, -<uv> S/(S^2 + 1e-3)], S = dU/dy in u_tau/h, nu_t in u_tau h',
            regression='sigma_i = sum w M_i^2 / sum w M_i T_t,i, M_i = d/dy(nu_t d<u_i theta>/dy) by second-order finite volumes on the cell centres, zero value at both walls; T_t,i the measured turbulent transport',
            agreement_with_calibration_class=max(abs(a - b) for a, b in zip(sigma, production)),
            sigma_x=sigma[0], sigma_y=sigma[1]),
        agreement_with_prediction_baselines=checks, printed=rounded,
        band_quotient_example=dict(
            case='R1, profile m = 1 (dev1), kh = 2, streamwise flux, 5 <= y+ <= 60, lower wall, cell-width weights',
            kh=float(f['k']), Z_real=Z.real, Z_imag=Z.imag, Z_arg_deg=float(np.angle(Z) * C.DEG),
            arg_of_real_part_deg=float(np.angle(Z.real) * C.DEG),
            units='u_tau/h (simulation units)',
            six_realization_band_phase=json.loads((C.OUT / 'removal_relaxation.json').read_text())['kh2']['dev1']['phase_x_force']),
        lag_sums_example=dict(
            case='R1, profile m = 1, kh = 2, weight w|q_x||G_x| (lag_decomposition.py)',
            lag_behind_total_production=per['lag_behind_production_x'],
            total_production_relative_to_drive=per['transport_part_x'],
            drive_relative_to_flux=per['factor_x'],
            sum_minus_lag=per['transport_part_x'] + per['factor_x'] - per['lag_behind_production_x'],
            drive_relative_to_flux_with_uniform_local_rate=per['factor_uniform_local_rate_x']),
    )
    C.dump(OUT, out)
    print(f"c_x = {cx:.6f}  c_y = {cy:.6f}  sigma = {sigma[0]:.6f}, {sigma[1]:.6f}  (agreement with prediction_baselines.json: {max(checks.values()):.1e})")
    print(f"Z(R1, m = 1, kh = 2) = {Z.real:.5f} + {Z.imag:.5f} i, arg {np.angle(Z) * C.DEG:+.5f} deg; arg of Re Z = {np.angle(Z.real) * C.DEG:.1f}")
    print(f"R1 lag sums: {per['transport_part_x']:+.4f} + {per['factor_x']:+.4f} = {per['lag_behind_production_x']:+.4f}; "
          f"uniform local rate in the drive-to-flux factor: {per['factor_uniform_local_rate_x']:+.4f}")
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()
