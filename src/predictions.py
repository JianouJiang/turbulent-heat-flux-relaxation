"""Predictions for the modulated cases of a run, written before those cases are analysed.

    python3 src/predictions.py <run>        e.g. long_waves, re_tau_395_blocks_1_16, re_tau_395

What the module may read of a modulated case: its wavenumber, the velocity statistics it shares with every scalar of
the run (U, Reynolds stresses) and its mean temperature. It never reads a flux, a budget term or a wall heat flux of
a modulated case (the dictionary handed to every closure holds k, U, R and T only). Everything else comes from the
uniform members of the same run and from numbers fixed earlier at Re_tau = 180.

1. Both flux profiles of every modulated case from five closures, given the mean temperature:
     REL-CONV   relaxation with mean advection and gradient-diffusion transport; rates r_i(y) and transport
                coefficients from the uniform-heat-flux scalar of the same run (the conventional rate)
     REL-CONST  the same with the two constants of the Re_tau = 180 DNS: r_x = 2.256 eps/<uu>,
                r_y = 0.968 <vv>/nu_t, transport coefficients 0.825 and 0.755
     ALG        REL-CONV without mean advection of the fluxes
     GGDH-PUB   q_i = -0.3 (k/eps) R_ij d_j T
     EDD-PRT    q_i = -(nu_t/0.85) d_i T
2. For the heated wall: mean temperature, fluxes and wall heat flux from the mean equation solved together with
   REL-CONV, REL-CONST, ALG and EDD-PRT, from the boundary condition alone; the same with no turbulent flux (LAM) and
   the Leveque solution.
3. The same closures applied to the uniform members (k = 0), which is what a modulated case must tend to as its
   wavelength grows, and each uniform member's band rate over the conventional rate.
4. Intervals for scalar statistics (json), with the earlier results they rest on.
5. For a run at another Reynolds number: the band rate over the conventional rate of every modulated case predicted
   from the Re_tau = 180 runs at the same wavenumber in wall units (k nu/u_tau), by interpolation in log k+ within the
   same family (heated wall; prescribed profile m; volumetric source), with a tolerance of 0.05. This is the
   statement that the response collapses in wall units; the same is recorded for the gain and the lag of the flux.

The predictions used in the paper were written by this module before the comparison and are distributed with the
moments: data/dns_moments/recorded_predictions/predictions_<run>.{npz,json}, with the SHA-256 digests recorded at
the time in data/dns_moments_manifest.json; prediction_scores.py reads those files. Running this module again
writes the predictions to output/predictions/predictions_<run>.{npz,json} (HEATFLUX_OUTPUT), where they can be
compared with the recorded ones; it never writes to the recorded files.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from closure_classes import Calibration, predict, rel_solve  # noqa: E402
from wall_heat_flux import Coupled, leveque  # noqa: E402
from conventional_rate import bounded, weighted  # noqa: E402

CONST = dict(cx=2.256, cy=0.968, sigma=(0.825, 0.755))
APRIORI = ('REL-CONV', 'REL-CONST', 'ALG', 'GGDH-PUB', 'EDD-PRT')
COUPLED = ('REL-CONV', 'REL-CONST', 'ALG', 'EDD-PRT', 'LAM')


class ConstantCalibration:
    """The two-constant closure of the Re_tau = 180 DNS on the velocity statistics of another run."""

    def __init__(self, base, R, eps):
        self.S, self.nu_t = base.S, base.nu_t
        self.rate = [CONST['cx'] * eps / np.maximum(R[0, 0], 1e-12), CONST['cy'] * R[1, 1] / np.maximum(self.nu_t, 1e-12)]
        self.sigma = list(CONST['sigma'])
        self.alpha_t, self.C = base.alpha_t, base.C


REFERENCE_RUNS = ('wall_twelve_wavenumbers', 'wavenumber_sweep', 'long_waves', 'realization_1')


def family(name):
    if name.startswith('wall'):
        return 'wall'
    if name.startswith('src'):
        return 'src'
    return name.split('_k')[0]                     # dev1 ... dev8


def reference_curves():
    """Statistics of the modulated cases already analysed at Re_tau = 180, by family, against k+ = k/Re_tau."""
    from conventional_rate import analyse
    curves = {}
    for d in REFERENCE_RUNS:
        if not (C.RUNS / d / 'result.json').exists():
            continue
        run = C.Run(C.RUNS / d); cs = run.cases()
        names = [n for n, f in cs.items() if f['k'] != 0]
        a = analyse(run, cs, names)
        for n in names:
            fam = family(n)
            curves.setdefault(fam, []).append(dict(kplus=cs[n]['k'] / run.re, run=d, rate_x=a[n]['over_conventional_x'], rate_y=a[n]['over_conventional_y'],
                                                   gain_x=a[n]['gain_x'], lag_x=a[n]['lag_behind_drive_x'], rebuilt_x=a[n]['rebuilt_conventional_x']['error']))
    out = {}
    for fam, rows in curves.items():
        rows.sort(key=lambda r: r['kplus'])
        kp = sorted({round(r['kplus'], 9) for r in rows})
        out[fam] = dict(kplus=kp, **{key: [float(np.mean([r[key] for r in rows if round(r['kplus'], 9) == k])) for k in kp]
                                     for key in ('rate_x', 'rate_y', 'gain_x', 'lag_x', 'rebuilt_x')})
    return out


def collapse(curves, name, kplus):
    c = curves.get(family(name)) or (curves.get('dev1') if family(name).startswith('dev') else None)
    if c is None:
        return None
    x = np.log(np.array(c['kplus']))
    row = dict(kplus=kplus, family_used=family(name) if family(name) in curves else 'dev1', inside_range=bool(c['kplus'][0] <= kplus <= c['kplus'][-1]),
               reference_kplus_range=[c['kplus'][0], c['kplus'][-1]])
    for key in ('rate_x', 'rate_y', 'gain_x', 'lag_x', 'rebuilt_x'):
        row[key] = float(np.interp(np.log(kplus), x, np.array(c[key])))
    return row


def inputs(f):
    """The only fields of a modulated case that a prediction may use."""
    return dict(k=f['k'], U=f['U'], R=f['R'], T=f['T'])


def apriori(run, g, fu, cal, const, eps):
    out = {}
    out['REL-CONV'] = rel_solve(run, g, cal)
    out['REL-CONST'] = rel_solve(run, g, const)
    out['ALG'] = rel_solve(run, g, cal, advection=False)
    out['GGDH-PUB'] = predict(run, g, fu, 'GGDH-PUB', cal, cal, eps)
    out['EDD-PRT'] = predict(run, g, fu, 'EDD-PRT', cal, cal, eps)
    return out


def main(tag):
    run = C.Run(C.RUNS / tag)
    cases = run.cases()
    fu = cases['F1_A']
    eps, eps_source = C.epsilon_of(run, fu)
    cal = Calibration(run, fu)
    const = ConstantCalibration(cal, fu['R'], eps)
    w = run.band()
    conv = [bounded(run, fu, i) for i in (0, 1)]
    modulated = sorted(n for n, f in cases.items() if f['k'] != 0)
    uniform = sorted(n for n, f in cases.items() if f['k'] == 0)
    arrays = dict(y=run.y, hc=run.hc, yplus=run.yp, band_weights=w, conventional_rate_x=conv[0], conventional_rate_y=conv[1],
                  constant_rate_x=const.rate[0], constant_rate_y=const.rate[1], dissipation=eps)
    # ---- 1. a-priori fluxes of the modulated cases
    for n in modulated:
        for label, (qx, qy) in apriori(run, inputs(cases[n]), fu, cal, const, eps).items():
            arrays[f'apriori|{n}|{label}|qx'] = qx; arrays[f'apriori|{n}|{label}|qy'] = qy
    # ---- 2. heated wall: coupled solutions from the boundary condition
    walls = [n for n in modulated if n.startswith('wall')]
    table = {}
    if walls:
        coupled = Coupled(run, {})
        for n in walls:
            g = inputs(cases[n]); k = g['k']; row = dict(kh=k, leveque=float(leveque(run, k)))
            for label in COUPLED:
                closure, c = {'REL-CONV': ('REL', cal), 'REL-CONST': ('REL', const), 'ALG': ('ALG', cal), 'EDD-PRT': ('EDD-PRT', cal), 'LAM': ('LAM', cal)}[label]
                T, qx, qy = coupled.solve(g, closure, c)
                H = -run.alpha * (T[0] - 1.0) / (run.y[0] + 1.0)
                arrays[f'coupled|{n}|{label}|T'] = T; arrays[f'coupled|{n}|{label}|qx'] = qx; arrays[f'coupled|{n}|{label}|qy'] = qy
                arrays[f'coupled|{n}|{label}|H'] = np.array(H)
                row[label] = dict(amplitude=float(abs(H)), phase=float(np.angle(H) * C.DEG))
            table[n] = row
    # ---- 3. the long-wave limit: the uniform members
    limit = {}
    idx = w > 0
    for n in uniform:
        f = cases[n]
        if not np.any(np.abs(f['q'][1][idx]) > 0):
            continue
        row = {}
        for i, c in ((0, 'x'), (1, 'y')):
            row[f'rate_over_conventional_{c}'] = float(C.band_rate(w, f, i).real / weighted(w, f, i, conv[i]))
        pr = apriori(run, inputs(f), fu, cal, const, eps)
        for label, (qx, qy) in pr.items():
            row[f'{label}|error_x'] = C.rel(w[idx], qx[idx], f['q'][0][idx]); row[f'{label}|error_y'] = C.rel(w[idx], qy[idx], f['q'][1][idx])
        limit[n] = row
    # ---- 4. intervals
    lim_x = {n: v['rate_over_conventional_x'] for n, v in limit.items()}
    prescribed = [v for n, v in lim_x.items() if n.startswith('ref')]
    wall_limit = lim_x.get('wall_ref')
    intervals = dict(
        basis='Re_tau = 180, results/conventional_rate.md: band rate over the conventional rate 1.06-1.12 (eight prescribed profiles, kh = 2), '
              '0.99-1.06 (m = 1) and 1.01-1.12 (m = 6) for kh = 0.5-4; heated wall 1.11, 1.13, 1.12, 1.09, 1.04 at kh = 0.5-2.5; flux rebuilt from the '
              'measured drive with the conventional rate: error 0.03-0.07 at kh = 2 and 0.14-0.17 at kh = 0.5. A long wave must tend to its own uniform '
              'member, whose ratio is computed above from uniform data of this run.',
        rate_over_conventional_x=dict(
            prescribed_profiles=dict(interval=[min(min(prescribed), 0.99) - 0.03, 1.15] if prescribed else None,
                                     statement='every prescribed-profile case lies between the ratio of its own uniform member and 1.13, within 0.03'),
            heated_wall=dict(interval=[min(wall_limit, 1.04) - 0.03, max(wall_limit, 1.13) + 0.03] if wall_limit else None,
                             statement='heated wall, wavelengths longer than those tested: between its uniform member and the largest value found at kh = 0.5-2.5, within 0.03'),
            volumetric_source=dict(interval=[0.96, 1.16], statement='free-mean volumetric source: as the prescribed profiles at the same wavenumber (0.99-1.13), within 0.03')),
        rebuilt_from_drive_error_x=dict(interval_kh_1_and_above=[0.02, 0.18], interval_below_kh_1=[0.03, 0.30],
                                        statement='the error grows as the wave lengthens, because the advection term no longer dominates the rate; it does not exceed the '
                                                  'departure of the rate from the conventional one by more than the error already present at kh = 0.5'),
        wall_heat_flux=dict(statement='the coupled relaxation closure (REL-CONV) gives the wall heat flux within 5% in amplitude and 3 degrees in phase at every '
                                      'wavenumber; the solution with no turbulent flux (LAM) departs from the DNS as the wave lengthens, where the thermal layer reaches '
                                      'the turbulent region', amplitude_tolerance=0.05, phase_tolerance_deg=3.0),
        closures=dict(statement='for both fluxes the relaxation closure with advection (REL-CONV) has the smallest error of the five at every modulated case with '
                                'kh >= 0.25, and its error lies between its error on the uniform member (above) and 0.35; without advection (ALG) the error exceeds '
                                'that of REL-CONV by a factor of two or more for kh >= 1'))
    wall_units = None
    if abs(run.re - 180.0) > 1e-9:
        curves = reference_curves()
        wall_units = dict(tolerance_rate=0.05, tolerance_gain=0.08, tolerance_lag_deg=8.0,
                          statement='band rate over the conventional rate, gain and lag of every modulated case equal those of the Re_tau = 180 runs at the same k+ '
                                    'within the tolerances (cases whose k+ lies outside the range covered at Re_tau = 180 are listed but not scored)',
                          reference={k: v for k, v in curves.items()}, cases={n: collapse(curves, n, cases[n]['k'] / run.re) for n in modulated})
        intervals['rate_over_conventional_x']['heated_wall'] = dict(interval=None, statement='heated wall at another Reynolds number: see wall_unit_collapse')
    out = dict(run=tag, Re_tau=run.re, written_before_analysis=True, wall_unit_collapse=wall_units, definition=__doc__, dissipation_source=eps_source, constants=CONST,
               transport_coefficients_conventional=cal.sigma, modulated_cases={n: cases[n]['k'] for n in modulated},
               heated_wall_coupled=table, uniform_members=limit, intervals=intervals)
    where = C.OUTPUT / 'predictions'
    where.mkdir(parents=True, exist_ok=True)
    npz = where / f'predictions_{tag}.npz'; js = where / f'predictions_{tag}.json'
    np.savez_compressed(npz, **arrays)
    C.dump(js, out)
    sha = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (npz, js)}
    print(json.dumps(dict(run=tag, cases=len(modulated), heated_wall=len(walls), uniform_members=len(limit), sha256=sha), indent=1))
    print('uniform members, band rate over conventional (x, y):', {n: (round(v['rate_over_conventional_x'], 3), round(v['rate_over_conventional_y'], 3)) for n, v in limit.items()})
    print('uniform members, REL-CONV error (x, y):', {n: (round(v['REL-CONV|error_x'], 3), round(v['REL-CONV|error_y'], 3)) for n, v in limit.items()})
    for n, r in table.items():
        print(f"{n}: kh {r['kh']}: " + '; '.join(f"{lab} {r[lab]['amplitude']:.4f} at {r[lab]['phase']:.1f} deg" for lab in COUPLED) + f"; Leveque {r['leveque']:.4f} at 30.0 deg")
    if wall_units:
        print('wall-unit collapse, predicted rate/conventional x (gain, lag):', {n: (round(v['rate_x'], 3), round(v['gain_x'], 2), round(v['lag_x'], 1), v['inside_range']) for n, v in wall_units['cases'].items() if v})
    print('intervals:', json.dumps({k: v.get('interval') for k, v in intervals['rate_over_conventional_x'].items()}))


if __name__ == '__main__':
    main(sys.argv[1])
