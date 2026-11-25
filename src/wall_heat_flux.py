"""Wall heat flux under a streamwise-varying wall temperature, and the coupled test of the closures.

1. Transfer function H(k) = q_w/T_w of the heated wall from the DNS (twelve wavenumbers on the continuation of
   R1, kh = 2 on R1-R7), against two solutions without any turbulent flux: the Leveque solution (linear shear)
   and the same equation with the DNS mean velocity ("laminar").
2. Sensitivity of the DNS wall heat flux at kh = 2 to grid, time step and arithmetic precision.
3. Coupled test: the mean scalar equation solved together with a closure for the fluxes,
       ikU T + ik q_x + dq_y/dy = alpha (T'' - k^2 T),   T = 1 on the heated wall, 0 on the other,
   for the relaxation closure (rates from the uniform member of the heated-wall pair, and from the
   uniform-heat-flux scalar), the same without advection of the fluxes, two eddy diffusivities, and no turbulent
   flux at all. Scored on the wall heat flux, the mean temperature, both fluxes and the temperature-variance
   production. Consistency check: the DNS fluxes inserted in the mean equation must return the DNS temperature.
4. A localized heating by superposition: a Gaussian strip that the twelve harmonics represent accurately, so that
   no truncation question arises, and a raised-cosine strip of half-width h for comparison.

Outputs: results/wall_heat_flux.{json,md} and results/wall_heat_flux_strip_{gaussian,raised_cosine}.npz.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import airy

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from closure_classes import Calibration, diffusion_matrix  # noqa: E402

CLOSURES = ('REL', 'REL-ONE', 'ALG', 'EDD', 'EDD-PRT', 'LAM')
SIGMA_STRIP = 0.6          # standard deviation of the Gaussian strip, in h
BOOT = 200


def wall_flux(run, f, lo=1.0):
    """Heat flux from the lower wall into the fluid, -alpha dT/dy at the wall, complex amplitude."""
    return -run.alpha * (f['T'][0] - lo) / (run.y[0] + 1.0)


def leveque(run, k):
    airy0, airy0_prime, _, _ = airy(0.0)
    return run.alpha * (-airy0_prime / airy0) * (k * run.re / run.alpha) ** (1.0 / 3.0)


class Coupled:
    def __init__(self, run, cases):
        self.run, self.cases = run, cases
        y, hc, n = run.y, run.hc, len(run.y)
        self.n = n
        self.D1 = np.zeros((n, n))
        for i in range(n):
            e = np.zeros(n); e[i] = 1.0; self.D1[:, i] = C.gradient(e, y)
        self.Lg = diffusion_matrix(y, hc, np.full(n, run.alpha))
        self.w = run.band(); self.idx = self.w > 0
        self.half = run.hc * run.lower

    def bc(self, lo, hi=0.0):
        r = self.run; b = np.zeros(self.n, complex)
        b[0] += r.alpha * lo / ((r.y[0] + 1.0) * r.hc[0]); b[-1] += r.alpha * hi / ((1.0 - r.y[-1]) * r.hc[-1])
        return b

    def consistency(self, f):
        r, k = self.run, f['k']
        A = np.diag(1j * k * f['U']) + r.alpha * k * k * np.eye(self.n) - self.Lg
        T = np.linalg.solve(A, -1j * k * f['q'][0] - self.D1 @ f['q'][1] + self.bc(1.0))
        return float(np.sqrt(np.sum(r.hc * abs(T - f['T']) ** 2) / np.sum(r.hc * abs(f['T']) ** 2)))

    def solve(self, f, closure, cal):
        r, n, k = self.run, self.n, f['k']
        U, R, S = f['U'], f['R'], cal.S
        mean = np.diag(1j * k * U) + r.alpha * k * k * np.eye(n) - self.Lg
        if closure in ('EDD', 'EDD-PRT', 'LAM'):
            at = cal.alpha_t if closure == 'EDD' else (cal.nu_t / 0.85 if closure == 'EDD-PRT' else np.zeros(n))
            T = np.linalg.solve(mean + np.diag(at) * k * k - diffusion_matrix(r.y, r.hc, at), self.bc(1.0))
            return T, -at * 1j * k * T, -at * (self.D1 @ T)
        adv = 0.0 if closure == 'ALG' else 1.0
        Lx = diffusion_matrix(r.y, r.hc, cal.nu_t / cal.sigma[0] + (r.nu + r.alpha) / 2)
        Ly = diffusion_matrix(r.y, r.hc, cal.nu_t / cal.sigma[1] + (r.nu + r.alpha) / 2)
        Mx = np.diag(adv * 1j * k * U + cal.rate[0] + r.alpha * k * k) - Lx
        My = np.diag(adv * 1j * k * U + cal.rate[1] + r.alpha * k * k) - Ly
        A = np.zeros((3 * n, 3 * n), complex); b = np.zeros(3 * n, complex)
        A[:n, :n] = mean; A[:n, n:2 * n] = 1j * k * np.eye(n); A[:n, 2 * n:] = self.D1; b[:n] = self.bc(1.0)
        A[n:2 * n, :n] = 1j * k * np.diag(R[0, 0]) + np.diag(R[0, 1]) @ self.D1
        A[n:2 * n, n:2 * n] = Mx; A[n:2 * n, 2 * n:] = np.diag(S)
        A[2 * n:, :n] = 1j * k * np.diag(R[0, 1]) + np.diag(R[1, 1]) @ self.D1
        A[2 * n:, 2 * n:] = My
        s = np.linalg.solve(A, b)
        return s[:n], s[n:2 * n], s[2 * n:]

    def score(self, f, T, qx, qy):
        r, w, idx = self.run, self.w[self.idx], self.idx
        gp = -r.alpha * (T[0] - 1.0) / (r.y[0] + 1.0); gd = wall_flux(r, f)
        G = (1j * f['k'] * f['T'], self.D1 @ f['T']); Gm = (1j * f['k'] * T, self.D1 @ T)
        Pd = -0.5 * np.real(f['q'][0] * np.conj(G[0]) + f['q'][1] * np.conj(G[1]))
        Pp = -0.5 * np.real(qx * np.conj(Gm[0]) + qy * np.conj(Gm[1]))
        return dict(wall_flux_error=float(abs(gp - gd) / abs(gd)), wall_flux_amplitude=float(abs(gp) / abs(gd)),
                    wall_flux_phase=float(np.angle(gp / gd) * C.DEG),
                    temperature=float(np.sqrt(np.sum(self.half * abs(T - f['T']) ** 2) / np.sum(self.half * abs(f['T']) ** 2))),
                    flux_x=C.rel(w, qx[idx], f['q'][0][idx]), flux_y=C.rel(w, qy[idx], f['q'][1][idx]),
                    variance_production=float(np.sum(w * Pp[idx]) / np.sum(w * Pd[idx])))


def gaussian_coefficients(kh, lx):
    c0 = SIGMA_STRIP * np.sqrt(2 * np.pi) / lx
    return c0, {k: 2 * c0 * np.exp(-0.5 * (k * SIGMA_STRIP) ** 2) for k in kh}


def cosine_coefficients(kh, lx, L=1.0):
    c = {}
    for k in kh:
        kL = k * L
        c[k] = 2.0 / lx * ((np.sin(kL) / k) * np.pi ** 2 / (np.pi ** 2 - kL ** 2) if abs(np.pi - kL) > 1e-9 else L / 2)
    return L / lx, c


def synthesize(x, c0, cn, mean_value, amplitudes):
    out = np.full_like(x, float(np.real(c0 * mean_value)))
    for k, a in amplitudes.items():
        out = out + cn[k] * np.real(a * np.exp(1j * k * x))
    return out


def main():
    out = dict(definition=__doc__)
    # ---------------- 1. transfer function ----------------
    rows = []
    wallrun = C.Run(C.DATA / 'wall_twelve_wavenumbers'); mc = wallrun.cases()
    walls = sorted([n for n in mc if n.startswith('wall_k')], key=lambda n: mc[n]['k'])
    coupled = Coupled(wallrun, mc)
    cal_pair = Calibration(wallrun, mc['wall_ref'])
    r1 = C.realization(C.REALIZATIONS[0]); cal_one = Calibration(r1, r1.cases(keys=['F1_A'])['F1_A'])
    boot = C.bootstrap(wallrun, lambda cs: {f'{n}|{part}': v for n in walls for part, v in
                                           (('amp', abs(wall_flux(wallrun, cs[n]))), ('phase', float(np.angle(wall_flux(wallrun, cs[n])) * C.DEG)))},
                       BOOT, keys=walls)
    for n in walls:
        f = mc[n]; k = f['k']; H = wall_flux(wallrun, f); lev = leveque(wallrun, k)
        Tl, _, _ = coupled.solve(f, 'LAM', cal_pair); Hl = -wallrun.alpha * (Tl[0] - 1.0) / (wallrun.y[0] + 1.0)
        rows.append(dict(kh=k, k_plus=k / wallrun.re, wavelength_plus=2 * np.pi / k * wallrun.re, amplitude=abs(H),
                         phase=float(np.angle(H) * C.DEG), amplitude_bootstrap=boot[f'{n}|amp'], phase_bootstrap=boot[f'{n}|phase'],
                         over_leveque=abs(H) / lev, over_laminar=abs(H) / abs(Hl), laminar_phase=float(np.angle(Hl) * C.DEG)))
    out['transfer_function'] = rows
    six = []
    for label, run in C.realizations(include_double=True):
        f = run.cases(keys=['wall_dev'])['wall_dev']; H = wall_flux(run, f)
        six.append(dict(label=label, amplitude=abs(H), phase=float(np.angle(H) * C.DEG)))
    out['kh2_realizations'] = six
    # ---------------- 2. numerical sensitivity ----------------
    sens = {}
    for d in ('grid_coarse', 'grid_base', 'grid_fine', 'timestep_base', 'timestep_fine_grid',
              'timestep_half', 'precision_double'):
        meta = json.loads((C.DATA / d / 'result.json').read_text()); z = np.load(C.DATA / d / 'raw_moments.npz')
        T = z['mean__wall_dev__theta']; y = z['y']; H = -(1 / (180 * C.PR)) * (T[0] - 1.0) / (y[0] + 1.0)
        Tu = z['mean__wall_ref__theta']; Hu = -(1 / (180 * C.PR)) * (Tu[0] - 1.0) / (y[0] + 1.0)
        sens[d] = dict(grid=[meta['grid']['nx'], meta['grid']['ny'], meta['grid']['nz']], amplitude=float(abs(H)),
                       phase=float(np.angle(H) * C.DEG), uniform=float(abs(Hu)))
    out['sensitivity'] = sens
    # ---------------- 3. coupled test ----------------
    check = max(coupled.consistency(mc[n]) for n in walls)
    table = {}
    solutions = {}
    for n in walls + ['wall_ref']:
        f = mc[n]
        for cl in CLOSURES:
            T, qx, qy = coupled.solve(f, cl, cal_one if cl == 'REL-ONE' else cal_pair)
            solutions[(n, cl)] = T
            if n != 'wall_ref':
                table[f'{n}|{cl}'] = dict(kh=f['k'], **coupled.score(f, T, qx, qy))
    out['coupled'] = dict(consistency_check=check, table=table, sigma_pair=cal_pair.sigma, sigma_one=cal_one.sigma)
    # ---------------- 4. localized heating ----------------
    lx = float(wallrun.metadata['grid']['lx']); kh = [mc[n]['k'] for n in walls]
    x = np.linspace(-lx / 2, lx / 2, 2401)
    strips = {}
    for label, (c0, cn), exact in (('gaussian', gaussian_coefficients(kh, lx),
                                    sum(np.exp(-0.5 * ((x + j * lx) / SIGMA_STRIP) ** 2) for j in (-1, 0, 1))),
                                   ('raised_cosine', cosine_coefficients(kh, lx), np.where(abs(x) < 1, 0.5 * (1 + np.cos(np.pi * x)), 0.0))):
        Tw = synthesize(x, c0, cn, 1.0, {k: 1.0 for k in kh})
        g = lambda n, T: -wallrun.alpha * (T[0] - 1.0) / (wallrun.y[0] + 1.0)
        dns = synthesize(x, c0, cn, g('wall_ref', mc['wall_ref']['T']), {mc[n]['k']: g(n, mc[n]['T']) for n in walls})
        without_last = synthesize(x, c0, {k: v for k, v in cn.items() if k != max(kh)}, g('wall_ref', mc['wall_ref']['T']),
                                  {mc[n]['k']: g(n, mc[n]['T']) for n in walls if mc[n]['k'] != max(kh)})
        entry = dict(wall_temperature_representation_error=float(np.max(abs(Tw - exact)) / exact.max()),
                     last_harmonic_effect=float(np.linalg.norm(without_last - dns) / np.linalg.norm(dns)),
                     peak_position_dns_plus=float(x[np.argmax(dns)] * wallrun.re), closures={})
        for cl in CLOSURES:
            p = synthesize(x, c0, cn, g('wall_ref', solutions[('wall_ref', cl)]), {mc[n]['k']: g(n, solutions[(n, cl)]) for n in walls})
            entry['closures'][cl] = dict(error=float(np.linalg.norm(p - dns) / np.linalg.norm(dns)),
                                         peak=float(p.max() / dns.max() - 1), peak_shift_plus=float((x[np.argmax(p)] - x[np.argmax(dns)]) * wallrun.re))
            if cl == 'REL':
                np.savez_compressed(C.OUT / f'wall_heat_flux_strip_{label}.npz', x=x, wall_temperature=Tw, dns=dns, relaxation=p)
        strips[label] = entry
    out['strip'] = strips
    C.dump(C.OUT / 'wall_heat_flux.json', out)

    L = ['# Wall heat flux under streamwise-varying wall temperature, and the coupled test', '',
         '## Transfer function of the heated wall (continuation of R1; +- bootstrap half-width)', '',
         '| kh | k+ | wavelength+ | amplitude (u_tau T_w) | phase (deg) | over Leveque | over laminar (DNS mean velocity) | laminar phase |',
         '|---|---|---|---|---|---|---|---|']
    for r in rows:
        L.append(f"| {r['kh']} | {r['k_plus']:.4f} | {r['wavelength_plus']:.0f} | {r['amplitude']:.4f} +- {r['amplitude_bootstrap']:.4f} | "
                 f"{r['phase']:.2f} +- {r['phase_bootstrap']:.2f} | {r['over_leveque']:.3f} | {r['over_laminar']:.3f} | {r['laminar_phase']:.2f} |")
    a = np.array([s['amplitude'] for s in six[:6]]); p = np.array([s['phase'] for s in six[:6]])
    L += ['', f"kh = 2 over R1-R6: amplitude {np.median(a):.5f} [{a.min():.5f}, {a.max():.5f}], phase {np.median(p):.2f} [{p.min():.2f}, {p.max():.2f}]; "
          f"R7 (double precision): {six[6]['amplitude']:.5f}, {six[6]['phase']:.2f}.", '',
          '## Numerical sensitivity of the wall heat flux at kh = 2 (restarts of R1)', '',
          '| run | grid | amplitude | phase | uniform member |', '|---|---|---|---|---|']
    for d, s in sens.items():
        L.append(f"| {d} | {s['grid'][0]} x {s['grid'][1]} x {s['grid'][2]} | {s['amplitude']:.5f} | {s['phase']:.2f} | {s['uniform']:.5f} |")
    L += ['', f"## Coupled test (consistency check: the DNS fluxes return the DNS temperature to {check:.1e}; transport coefficients {cal_pair.sigma[0]:.2f}, {cal_pair.sigma[1]:.2f} "
          f"from the uniform wall-heated member, {cal_one.sigma[0]:.2f}, {cal_one.sigma[1]:.2f} from the uniform-heat-flux scalar)", '']
    for key, title, scale in (('wall_flux_error', 'Wall heat flux: relative error of the complex amplitude (%)', 100), ('temperature', 'Mean temperature: relative L2 error over the heated half (%)', 100),
                              ('flux_x', 'Streamwise flux, 5 <= y+ <= 60: relative error', 1), ('flux_y', 'Wall-normal flux: relative error', 1),
                              ('variance_production', 'Temperature-variance production over DNS', 1)):
        L += [f'### {title}', '', '| kh | ' + ' | '.join(CLOSURES) + ' |', '|---|' + '---|' * len(CLOSURES)]
        for n in walls:
            L.append(f"| {mc[n]['k']} | " + ' | '.join(f"{scale * table[f'{n}|{cl}'][key]:.{1 if scale == 100 else 2}f}" for cl in CLOSURES) + ' |')
        L.append('')
    L += ['## Localized heating by superposition of the twelve harmonics', '']
    for label, e in strips.items():
        L += [f"### {label}: wall temperature represented to {100 * e['wall_temperature_representation_error']:.2f}% of its peak; dropping the last harmonic changes the DNS wall heat flux by {100 * e['last_harmonic_effect']:.2f}%", '',
              '| closure | relative L2 error of q_w(x) (%) | peak error (%) | peak shift (wall units) |', '|---|---|---|---|']
        for cl, v in e['closures'].items():
            L.append(f"| {cl} | {100 * v['error']:.2f} | {100 * v['peak']:+.2f} | {v['peak_shift_plus']:+.1f} |")
        L.append('')
    text = '\n'.join(L) + '\n'
    (C.OUT / 'wall_heat_flux.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
