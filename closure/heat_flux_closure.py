"""Relaxation closure for the turbulent heat flux in a uniformly heated plane channel.

Given the velocity statistics of a fully developed channel flow, the closure returns the mean temperature, both
components of the turbulent heat flux and the Nusselt number. Each flux component is removed, by pressure and
dissipation together, at a rate set by a local time scale of the turbulence,

    streamwise    r_x = c_x eps/<uu>,       c_x = 2.26
    wall-normal   r_y = c_y <vv>/nu_t,      c_y = 0.97,      nu_t = -<uv>/(dU/dy),

and is carried across the channel by gradient diffusion with D_i = nu_t/sigma_i + (1 + 1/Pr)/2,
sigma = (0.83, 0.76). The code keeps one more digit of each constant (2.256, 0.968; 0.825, 0.755):

    (1/Pr) dT/dy - F_y = Q(y)                                  mean heat balance
    r_y F_y - d/dy(D_y dF_y/dy) = -<vv> dT/dy                  wall-normal flux F_y = <v theta>
    r_x F_x - d/dy(D_x dF_x/dy) = -<uv> dT/dy - F_y dU/dy      streamwise flux  F_x = <u theta>

Everything is in wall units: velocities in u_tau, lengths in nu/u_tau, temperature in the friction temperature
q_w/(rho c_p u_tau). y is the distance from the wall, T the mean temperature difference from the wall (increasing
with y) and Q(y) the total wall-normal heat flux fixed by the heating: 1 - (integral of U from 0 to y)/(integral
of U from 0 to the centreline) for a uniform wall heat flux, 1 - y/Re_tau for uniform volumetric heating.

Inputs are profiles over half the channel on any grid of points 0 < y_1 < ... < y_n, the last one at (or next
to) the centreline: U, <uu>, <vv>, <uv> (negative) and the dissipation rate eps of turbulent kinetic energy
(positive).

The constants were calibrated on one DNS at Re_tau = 180 and Pr = 0.71 and tested, at Pr = 0.71, against twelve
public DNS up to Re_tau = 5000 (src/rate_laws_and_prediction.py, form 'CONST';
results/rate_laws_and_prediction.md). With the three-decimal constants this module returns the recorded
predictions to 0.01 percentage point. The Nusselt number is sensitive to the last digit of c_y: with the
constants rounded to two decimals it is 0.1 percentage point lower. Other Prandtl numbers, and heating that
varies along the flow, are outside what `predict` covers; for the latter see `first_order_response`.

Requires NumPy only. `python3 closure/heat_flux_closure.py` prints a small reference table.
"""
import numpy as np

PR = 0.71                 # Prandtl number of the calibration
C_X = 2.256               # streamwise rate constant:  r_x = C_X eps/<uu>          (2.26 to two decimals)
C_Y = 0.968               # wall-normal rate constant: r_y = C_Y <vv>/nu_t         (0.97)
SIGMA = (0.825, 0.755)    # transport coefficients of the streamwise and wall-normal flux   (0.83, 0.76)

_trapezoid = getattr(np, 'trapezoid', None) or np.trapz        # name of the rule in NumPy 2 and 1


def _profiles(y, *arrays):
    y = np.asarray(y, dtype=float)
    out = [np.asarray(a, dtype=float) for a in arrays]
    if y.ndim != 1 or len(y) < 4 or any(a.shape != y.shape for a in out):
        raise ValueError('y and the profiles must be one-dimensional arrays of the same length')
    if y[0] <= 0.0 or np.any(np.diff(y) <= 0.0):
        raise ValueError('y must increase from the first point off the wall (y > 0) to the centreline')
    return [y] + out


def eddy_viscosity(y, U, uv, re_tau):
    """nu_t = -<uv>/(dU/dy) in wall units, held at its largest value below 0.8 Re_tau where the shear vanishes."""
    S = np.gradient(U, y)
    nut = np.clip(-uv / np.maximum(S, 1e-8), 0, None)
    return np.minimum(nut, nut[y <= 0.8 * re_tau].max())


def total_heat_flux(y, U, re_tau, heating='flux'):
    """Total wall-normal heat flux Q(y), in units of the wall heat flux.

    heating: 'flux' for a uniform wall heat flux (the mean temperature rises linearly along the flow) or 'source'
    for uniform volumetric heating.
    """
    if heating not in ('flux', 'source'):
        raise ValueError("heating must be 'flux' or 'source'")
    yy = np.r_[0.0, y]; UU = np.r_[0.0, U]
    if heating == 'source':
        return 1.0 - y / re_tau
    cum = np.cumsum(0.5 * (UU[1:] + UU[:-1]) * np.diff(yy))
    return 1.0 - cum / cum[-1]


def _diffusion(y, D, top):
    """Matrix of d/dy(D d/dy .) on the grid points y (wall at 0 excluded, value zero there); top: 'zero' or 'symmetric'."""
    n = len(y)
    yy = np.r_[0.0, y]
    Dh = np.r_[D[0], 0.5 * (D[1:] + D[:-1])]                  # diffusivity on the interval below each grid point
    L = np.zeros((n, n))
    for j in range(n - 1):
        hm, hp = yy[j + 1] - yy[j], yy[j + 2] - yy[j + 1]
        c = 0.5 * (hm + hp)
        L[j, j] = -(Dh[j] / hm + Dh[j + 1] / hp) / c
        if j > 0:
            L[j, j - 1] = Dh[j] / hm / c
        L[j, j + 1] = Dh[j + 1] / hp / c
    hm = yy[n] - yy[n - 1]
    if top == 'symmetric':
        L[n - 1, n - 1] = -2 * Dh[n - 1] / hm ** 2; L[n - 1, n - 2] = 2 * Dh[n - 1] / hm ** 2
    return L


def _temperature(y, dT, pr):
    dTT = np.r_[pr, dT]                                       # wall value: (1/Pr) dT/dy = 1
    return np.cumsum(0.5 * (dTT[1:] + dTT[:-1]) * np.diff(np.r_[0.0, y]))


def nusselt(y, U, T, re_tau, pr=PR):
    """Nusselt number 2 h q_w/(lambda (T_w - T_b)) = 2 Re_tau Pr / T_b+, with the bulk temperature weighted by U."""
    return 2 * re_tau * pr / (_trapezoid(U * T, y) / _trapezoid(U, y))


def predict(y, U, uu, vv, uv, eps, re_tau=None, heating='flux', pr=PR, c_x=C_X, c_y=C_Y, sigma=SIGMA):
    """Mean temperature, turbulent heat fluxes and Nusselt number from velocity statistics (wall units).

    y, U, uu, vv, uv, eps: profiles over half the channel (see the module docstring); re_tau: friction Reynolds
    number (default: the last value of y); heating: 'flux' or 'source'.
    Returns a dict with the profiles T, flux_x = <u theta>, flux_y = <v theta>, the rates rate_x, rate_y, the eddy
    viscosity nu_t, the total heat flux Q, and the number `nusselt`.
    """
    y, U, uu, vv, uv, eps = _profiles(y, U, uu, vv, uv, eps)
    if np.any(uu <= 0.0):
        raise ValueError('<uu> must be positive at every point (leave the wall point out)')
    re_tau = float(y[-1] if re_tau is None else re_tau)
    S = np.gradient(U, y)
    nut = eddy_viscosity(y, U, uv, re_tau)
    Q = total_heat_flux(y, U, re_tau, heating)
    rx = c_x * eps / uu
    ry = c_y * vv / np.maximum(nut, 1e-12)
    mol = 0.5 * (1.0 + 1.0 / pr)
    Ay = np.diag(ry + pr * vv) - _diffusion(y, nut / sigma[1] + mol, 'zero')
    Ay[-1, :] = 0.0; Ay[-1, -1] = 1.0                         # no wall-normal flux at the centreline
    rhs = -pr * vv * Q; rhs[-1] = 0.0
    Fy = np.linalg.solve(Ay, rhs)
    dT = pr * (Q + Fy)
    Ax = np.diag(rx) - _diffusion(y, nut / sigma[0] + mol, 'symmetric')
    Fx = np.linalg.solve(Ax, -uv * dT - Fy * S)
    T = _temperature(y, dT, pr)
    return dict(y=y, T=T, flux_x=Fx, flux_y=Fy, rate_x=rx, rate_y=ry, nu_t=nut, Q=Q,
                nusselt=float(nusselt(y, U, T, re_tau, pr)))


def gradient_diffusion_baseline(y, U, uv, k, eps, re_tau=None, heating='flux', pr=PR, pr_t=0.85, c=0.3):
    """Baseline for comparison: constant turbulent Prandtl number and the gradient-diffusion hypothesis.

    <v theta> = -(nu_t/Pr_t) dT/dy with Pr_t = 0.85, and <u theta> = -c (k/eps) <uv> dT/dy with c = 0.3
    (form of Daly & Harlow 1970). k is the turbulent kinetic energy. Returns the same keys as `predict`.
    """
    y, U, uv, k, eps = _profiles(y, U, uv, k, eps)
    re_tau = float(y[-1] if re_tau is None else re_tau)
    nut = eddy_viscosity(y, U, uv, re_tau)
    Q = total_heat_flux(y, U, re_tau, heating)
    dT = pr * Q / (1.0 + pr * nut / pr_t)
    Fy = -(nut / pr_t) * dT
    Fx = -c * k / eps * uv * dT
    T = _temperature(y, dT, pr)
    return dict(y=y, T=T, flux_x=Fx, flux_y=Fy, nu_t=nut, Q=Q, nusselt=float(nusselt(y, U, T, re_tau, pr)))


def first_order_response(drive, k, U, rate):
    """Heat flux under heating that varies along the flow as exp(ikx): q = drive/(i k U + r).

    drive: complex amplitude of what feeds the flux at one height (its production plus its transport); k: the
    heating wavenumber; U: the mean velocity there; rate: the removal rate r of the same flux component under
    uniform heating. All in one consistent system of units. The flux then lags its drive by arctan(kU/r) and its
    amplitude is |drive|/sqrt((kU)^2 + r^2).
    """
    return np.asarray(drive) / (1j * k * np.asarray(U) + np.asarray(rate))


def analytic_test_input(re_tau=180.0, n=160):
    """Smooth analytic profiles shaped like channel statistics, for testing an implementation without any data.

    They are NOT DNS data and the output computed from them is not a result. The mean velocity and the shear
    stress satisfy the mean momentum balance with the analytic eddy viscosity of Cess (in the form given by
    Reynolds & Tiederman 1967, J. Fluid Mech. 27, 253; kappa = 0.426, A = 25.4); the normal stresses and the
    dissipation rate are simple closed forms of the right magnitude. Returns y, U, uu, vv, uv, eps in wall units.
    """
    y = re_tau * (1.0 - np.cos(0.5 * np.pi * np.arange(1, n + 1) / n))
    eta = 1.0 - y / re_tau                                    # distance from the centreline over the half-height
    nut = 0.5 * np.sqrt(1.0 + (0.426 * re_tau / 3.0) ** 2 * (1.0 - eta ** 2) ** 2 * (1.0 + 2.0 * eta ** 2) ** 2
                        * (1.0 - np.exp(-y / 25.4)) ** 2) - 0.5
    shear = np.r_[1.0, eta / (1.0 + nut)]                     # dU/dy, from the wall
    U = np.cumsum(0.5 * (shear[1:] + shear[:-1]) * np.diff(np.r_[0.0, y]))
    uv = -nut * shear[1:]
    damp = 1.0 - np.exp(-y / 8.0)
    s = y / 11.0
    uu = 17.3 * s ** 2 / (1.0 + s ** 2) ** 1.5 + 0.6 * damp
    vv = 1.1 * damp ** 2 * (1.0 - 0.45 * y / re_tau) * y / (y + 30.0)
    eps = 0.17 * (1.0 - 0.5 * y / re_tau) / np.sqrt(1.0 + (y / 12.0) ** 2) + 0.02 / (1.0 + y / 5.0)
    return y, U, uu, vv, uv, eps


if __name__ == '__main__':
    y, U, uu, vv, uv, eps = analytic_test_input()
    out = predict(y, U, uu, vv, uv, eps, re_tau=180.0)
    print('Relaxation closure: c_x = %.3f, c_y = %.3f, sigma = (%.3f, %.3f), Pr = %.2f' % (C_X, C_Y, *SIGMA, PR))
    print('Reference output for analytic_test_input() at Re_tau = 180, uniform wall heat flux, wall units.')
    print('The input is an analytic stand-in, not DNS data: the table checks an implementation and is not a result.')
    print('For a DNS case run examples/quickstart.py.\n')
    print('     y+       U+       T+   <u theta>+  <v theta>+     r_x+     r_y+')
    for target in (1.0, 5.0, 10.0, 15.0, 30.0, 60.0, 100.0, 150.0):
        j = int(np.argmin(np.abs(y - target)))
        print('%7.2f  %7.3f  %7.3f  %10.4f  %10.4f  %7.4f  %7.4f' % (y[j], U[j], out['T'][j], out['flux_x'][j],
                                                                out['flux_y'][j], out['rate_x'][j], out['rate_y'][j]))
    print('\nCentreline temperature T+ = %.3f; Nusselt number of the test input: %.3f' % (out['T'][-1], out['nusselt']))
    base = gradient_diffusion_baseline(y, U, uv, 0.5 * (uu + 2.0 * vv), eps, re_tau=180.0)
    print('Baseline (Pr_t = 0.85, gradient diffusion) on the same input: Nusselt number %.3f, peak <u theta>+ %.3f'
          ' against %.3f' % (base['nusselt'], base['flux_x'].max(), out['flux_x'].max()))
    print('\nFirst-order response q = drive/(i k U + r), amplitude |q| r/|drive| and lag behind the drive:')
    print('   kU/r   amplitude   lag (degrees)')
    for ratio in (0.0, 0.5, 1.0, 2.0, 4.0, 8.0):
        q = first_order_response(drive=1.0, k=ratio, U=1.0, rate=1.0)
        print('%7.1f  %10.4f  %10.1f' % (ratio, abs(q), -np.degrees(np.angle(q))))
