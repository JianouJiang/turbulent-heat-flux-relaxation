"""Baselines and variants of the prediction of the twelve uniformly heated public DNS from velocity statistics.

The twelve targets, their inputs (each target's mean velocity and Reynolds stresses; its own dissipation rate for the
four Kawamura cases and that of Lee & Moser at the nearest Reynolds number for the eight others), the total heat flux
Q(y), the mesh and the Nusselt-number integration are those of rate_laws_and_prediction.py (total_flux,
eddy_viscosity, diffusion, calibration_from, predict, score), used unchanged.

1. Turbulent-Prandtl-number profile of the present Re_tau = 180 DNS as a baseline for the Nusselt number.
   Pr_t(y+) = nu_t/alpha_t with nu_t = -<uv>/(dU/dy) and alpha_t = -<v theta>/(dT/dy), from the uniform-heat-flux
   scalar (mean of R1-R6, lower wall). Its mean temperature is read from the same moments as its flux, with the same
   orientation (<u theta> > 0) and normalization, so that the scale cancels in alpha_t. The profile is used on
   1 <= y+ <= 90 (y/h = 0.5 at Re_tau = 180; beyond it both gradients fall towards zero at the centreline and the
   ratio is ill-conditioned), and held at its value at y+ = 1 below and at y+ = 90 above; this continuation was
   fixed before any target was scored. For a target, dT/dy = Pr Q/(1 + Pr nu_t/Pr_t), as in the constant-Pr_t
   baseline of rate_laws_and_prediction.py (form 'PRT'), with Pr_t(y+) in place of 0.85. Check: the same code with
   Pr_t = 0.85 everywhere returns that baseline case by case. Sensitivity: the profile held beyond y+ = 60 instead of 90.
2. The algebraic form of Abe & Suga (2001, eq. 19), <u_i theta> = -(C/eps)<u_i u_k><u_k v> dT/dy, coupled with the
   mean-temperature equation like the other forms: <v theta> = -(C/eps)(<uv>^2 + <vv>^2) dT/dy enters the heat
   balance, and <u theta> = -(C/eps)<uv>(<uu> + <vv>) dT/dy. C is the coefficient fitted at Re_tau = 180 to the
   uniform-heat-flux scalar of the long-wave run (results/quadratic_form.json, runs.long_waves.coefficient).
3. The two-constant closure (form 'CONST') with its constants as printed: three decimals (c_x = 2.256, c_y = 0.968,
   transport coefficients 0.825, 0.755) and rounded to two decimals, with the transport coefficients rounded half up
   (0.83, 0.76) and, separately, half down (0.82, 0.75); the unrounded constants reproduce the table of
   rate_laws_and_prediction.json.
4. Per-target band of the 24 variants of the robustness test of rate_laws_and_prediction.py (form 'SHEAR'; eight
   calibration cases; profiles held beyond y+ = 40, 60, 90), for the figure; its overall range reproduces that test.
5. For Figure 10(a): the streamwise-flux profiles of the forms 'CONST' and 'BUDGET' (calibration present180) on every
   target, which rate_laws_and_prediction.py does not export (npz '<target>__CONST__qx', '<target>__BUDGET__qx'; the
   quadratic form as '<target>__quad_qx'); their peak errors are recomputed against its table (profiles_check).

Outputs: results/prediction_baselines.{json,md,npz}.
"""
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402
import rate_laws_and_prediction as PRED  # noqa: E402
from closure_classes import Calibration  # noqa: E402

PR = C.PR
PRT_LO, PRT_HI, PRT_HI_ALT = 1.0, 90.0, 60.0
POINTS = (1, 2, 5, 10, 15, 20, 30, 40, 60, 90)


def own_with_temperature():
    acc = []
    for _, run in C.realizations():
        f = run.cases(keys=['F1_A'])['F1_A']; m = run.lower
        sg = 1.0 if np.sum(run.hc[m] * f['q'][0][m].real) > 0 else -1.0
        acc.append(dict(y=run.yp[m], U=f['U'][m], uv=f['R'][0, 1][m], qx=sg * f['q'][0][m].real, qy=sg * f['q'][1][m].real,
                        T=sg * np.real(f['T'][m])))
    d = {k: np.mean([a[k] for a in acc], axis=0) for k in acc[0]}
    o = np.argsort(d['y'])
    return {k: v[o] for k, v in d.items()}


def prt_profile(d, hi=PRT_HI):
    y = d['y']
    S = np.gradient(d['U'], y); G = np.gradient(d['T'], y)
    with np.errstate(divide='ignore', invalid='ignore'):
        nut = -d['uv'] / S; alt = -d['qy'] / G; prt = nut / alt
    sel = (y >= PRT_LO) & (y <= hi)
    ys, ps = y[sel], prt[sel]
    assert np.all(np.isfinite(ps)) and np.all(ps > 0), 'Pr_t must be positive and finite on the chosen range'
    return ys, ps, dict(nu_t=nut, alpha_t=alt, prt=prt, dTdy=G, dUdy=S)


def prt_of(ys, ps):
    return lambda yq: np.interp(np.clip(yq, ys[0], ys[-1]), ys, ps)   # held at the end values outside


def predict_prt(d, prt):
    """Form 'PRT' with Pr_t(y+): mean temperature from the heat balance, GGDH streamwise flux as in rate_laws_and_prediction.py."""
    y = d['y']; yy = np.r_[0.0, y]
    nut = PRED.eddy_viscosity(d); Q = PRED.total_flux(d)
    p = prt(y) if callable(prt) else np.full_like(y, prt)
    dT = PR * Q / (1.0 + PR * nut / p)
    Fy = -(nut / p) * dT
    Fx = -0.3 * d['k'] / d['eps'] * d['uv'] * dT
    dTT = np.r_[PR, dT]
    T = np.cumsum(0.5 * (dTT[1:] + dTT[:-1]) * np.diff(yy))
    return T, Fx, Fy


def predict_quad(d, c):
    y = d['y']; yy = np.r_[0.0, y]
    Q = PRED.total_flux(d)
    aq = c / d['eps'] * (d['uv'] ** 2 + d['vv'] ** 2)
    dT = PR * Q / (1.0 + PR * aq)
    Fy = -aq * dT
    Fx = -c / d['eps'] * d['uv'] * (d['uu'] + d['vv']) * dT
    dTT = np.r_[PR, dT]
    T = np.cumsum(0.5 * (dTT[1:] + dTT[:-1]) * np.diff(yy))
    return T, Fx, Fy


def predict_const(d, cx, cy, sigma):
    """Form 'CONST' with given constants (the branch of rate_laws_and_prediction.predict, constants as arguments)."""
    y = d['y']; yy = np.r_[0.0, y]
    S = np.gradient(d['U'], y); nut = PRED.eddy_viscosity(d); Q = PRED.total_flux(d)
    rx = cx * d['eps'] / d['uu']
    ry = cy * d['vv'] / np.maximum(nut, 1e-12)
    mol = 0.5 * (1.0 + 1.0 / PR)
    Ay = np.diag(ry + PR * d['vv']) - PRED.diffusion(y, nut / sigma[1] + mol, 'zero')
    Ay[-1, :] = 0.0; Ay[-1, -1] = 1.0
    rhs = -PR * d['vv'] * Q; rhs[-1] = 0.0
    Fy = np.linalg.solve(Ay, rhs)
    dT = PR * (Q + Fy)
    Ax = np.diag(rx) - PRED.diffusion(y, nut / sigma[0] + mol, 'symmetric')
    Fx = np.linalg.solve(Ax, -d['uv'] * dT - Fy * S)
    dTT = np.r_[PR, dT]
    T = np.cumsum(0.5 * (dTT[1:] + dTT[:-1]) * np.diff(yy))
    return T, Fx, Fy


def rng(vals):
    return [float(min(vals)), float(max(vals))]


def main():
    D = DB.load_all()
    rate_laws = json.loads((C.OUT / 'rate_laws_and_prediction.json').read_text())
    arch = rate_laws['prediction']['table']
    own = PRED.own_dns()
    r1 = C.realization(C.SEEDS[0])
    sig = Calibration(r1, r1.cases(keys=['F1_A'])['F1_A']).sigma
    out, npz = {}, {}

    # 1. the turbulent-Prandtl-number profile of the present DNS
    dt = own_with_temperature()
    ys, ps, raw = prt_profile(dt)
    ys2, ps2, _ = prt_profile(dt, PRT_HI_ALT)
    fprt, fprt60 = prt_of(ys, ps), prt_of(ys2, ps2)
    out['prt_profile'] = dict(
        source='present DNS, Re_tau = 180, uniform-heat-flux scalar, mean of six realizations, lower wall',
        continuation=f'profile on {PRT_LO:g} <= y+ <= {PRT_HI:g}; held at its value at y+ = {PRT_LO:g} below and at y+ = {PRT_HI:g} above (fixed before scoring); sensitivity: held beyond y+ = {PRT_HI_ALT:g}',
        at={str(p): float(fprt(np.array([p]))[0]) for p in POINTS}, range_on_profile=rng(ps),
        range_5_to_90=rng(ps[(ys >= 5) & (ys <= 90)]))
    npz.update(prt_y=ys, prt=ps, prt_y_all=dt['y'], prt_all=raw['prt'])
    flat, prof, prof60, quad, const, refit = {}, {}, {}, {}, {}, {}
    cq = json.loads((C.OUT / 'quadratic_form.json').read_text())['runs']['long_waves']['coefficient']
    cal = PRED.calibration_from(own['F1_A'], sigma=sig)
    sel = lambda lo, hi, key: float(np.mean(np.interp(np.linspace(lo, hi, 40), cal['y'], cal[key])))
    exact = (sel(5.0, 30.0, 'cx'), sel(20.0, min(90.0, cal['top']), 'cyS'), list(sig))
    variants = {'unrounded': exact, 'three_decimals': (2.256, 0.968, [0.825, 0.755]),
                'two_decimals_transport_half_up': (2.26, 0.97, [0.83, 0.76]),
                'two_decimals_transport_half_down': (2.26, 0.97, [0.82, 0.75]),
                'two_decimals_rate_constants_only': (2.26, 0.97, list(sig))}
    for name, d in D.items():
        s = PRED.score(d, *predict_prt(d, 0.85))
        flat[name] = dict(nusselt_error=s['nusselt_error'], archived=arch[f'{name}|PRT']['nusselt_error'],
                          difference=s['nusselt_error'] - arch[f'{name}|PRT']['nusselt_error'])
        prof[name] = PRED.score(d, *predict_prt(d, fprt))
        prof60[name] = PRED.score(d, *predict_prt(d, fprt60))
        T, Fx, Fy = predict_quad(d, cq)
        quad[name] = PRED.score(d, T, Fx, Fy)
        npz[f'{name}__quad_qx'] = Fx; npz[f'{name}__quad_T'] = T
        npz[f'{name}__prt_profile_T'] = predict_prt(d, fprt)[0]
        const[name] = {v: PRED.score(d, *predict_const(d, *variants[v])) for v in variants}
        const[name]['archived'] = arch[f'{name}|present180|CONST']
        for form in ('CONST', 'BUDGET'):                    # profiles for Fig. 10(a); rate_laws_and_prediction exports SHEAR and PRT only
            T_, Fx_, Fy_ = PRED.predict(d, cal, form)
            npz[f'{name}__{form}__qx'] = Fx_
            refit[f'{name}|{form}'] = PRED.score(d, T_, Fx_, Fy_)['qx_peak'] - arch[f'{name}|present180|{form}']['qx_peak']
    out['profiles_check'] = dict(note='present180 CONST and BUDGET profiles written to the npz; peak error recomputed minus the table of rate_laws_and_prediction.json',
                                 largest_abs_difference=float(max(abs(v) for v in refit.values())))
    out['prt_flat_085_check'] = dict(largest_abs_difference=float(max(abs(v['difference']) for v in flat.values())), cases=flat)
    out['prt_profile_baseline'] = dict(cases={n: dict(nusselt_error=v['nusselt_error'], centreline_T=v['centreline_T'], qy=v['qy'])
                                              for n, v in prof.items()},
                                       nusselt_error_range=rng([v['nusselt_error'] for v in prof.values()]),
                                       centreline_T_range=rng([v['centreline_T'] for v in prof.values()]),
                                       sensitivity_held_beyond_60=dict(nusselt_error_range=rng([v['nusselt_error'] for v in prof60.values()])))
    # which is closer, case by case (printed whichever it is)
    closer = {}
    for n in D:
        e = dict(two_constants=abs(arch[f'{n}|present180|CONST']['nusselt_error']), prt_constant=abs(arch[f'{n}|PRT']['nusselt_error']),
                 prt_profile=abs(prof[n]['nusselt_error']), coefficient_profiles=abs(arch[f'{n}|present180|SHEAR']['nusselt_error']))
        closer[n] = dict(abs_errors=e, closest=min(e, key=e.get))
    count = {k: sum(1 for v in closer.values() if v['closest'] == k) for k in ('two_constants', 'prt_constant', 'prt_profile', 'coefficient_profiles')}
    out['nusselt_comparison'] = dict(cases=closer, closest_count=count,
                                     ranges=dict(two_constants=rng([arch[f'{n}|present180|CONST']['nusselt_error'] for n in D]),
                                                 coefficient_profiles=rng([arch[f'{n}|present180|SHEAR']['nusselt_error'] for n in D]),
                                                 budget_rates=rng([arch[f'{n}|present180|BUDGET']['nusselt_error'] for n in D]),
                                                 prt_constant=rng([arch[f'{n}|PRT']['nusselt_error'] for n in D]),
                                                 prt_profile=out['prt_profile_baseline']['nusselt_error_range']))
    out['quadratic_form'] = dict(coefficient=cq, coefficient_source='quadratic_form.json: runs.long_waves.coefficient',
                                 cases={n: dict(qx_peak=v.get('qx_peak'), qx_inner=v.get('qx_inner'), nusselt_error=v['nusselt_error'], qy=v['qy'])
                                        for n, v in quad.items()},
                                 qx_peak_range=rng([v['qx_peak'] for v in quad.values()]),
                                 qx_inner_range=rng([v['qx_inner'] for v in quad.values()]),
                                 nusselt_error_range=rng([v['nusselt_error'] for v in quad.values()]))
    cr = {}
    for v in variants:
        cr[v] = dict(constants=dict(c_x=variants[v][0], c_y=variants[v][1], transport=variants[v][2]),
                     nusselt_error_range=rng([const[n][v]['nusselt_error'] for n in D]),
                     qx_peak_range=rng([const[n][v]['qx_peak'] for n in D]))
    cr['largest_difference_unrounded_vs_archived_nusselt'] = float(max(abs(const[n]['unrounded']['nusselt_error'] - const[n]['archived']['nusselt_error']) for n in D))
    out['two_constant_rounding'] = cr
    # 4. the 24 variants of the robustness test, per target
    sources = {'present': (own['F1_A'], sig)}
    sources.update({n: (D[n], None) for n in PRED.BUDGET_CASES})
    band = {n: dict(nusselt=[], peak=[]) for n in D}
    for hold in (40, 60, 90):
        for cname, (base, sg) in sources.items():
            c = PRED.calibration_from(base, sigma=sg); c['top'] = min(hold, c['top'])
            for n, d in D.items():
                s = PRED.score(d, *PRED.predict(d, c, 'SHEAR'))
                band[n]['nusselt'].append(s['nusselt_error']); band[n]['peak'].append(s['qx_peak'])
    out['variants_24'] = dict(form='SHEAR', per_target={n: dict(nusselt_error=rng(v['nusselt']), qx_peak=rng(v['peak'])) for n, v in band.items()},
                              overall=dict(nusselt_error=rng([x for v in band.values() for x in v['nusselt']]),
                                           qx_peak=rng([x for v in band.values() for x in v['peak']])))
    out['targets'] = {n: dict(re=float(d['re']), source=str(d.get('source', '')), eps_source=str(d.get('eps_source', ''))) for n, d in D.items()}
    C.dump(C.OUT / 'prediction_baselines.json', dict(definition=__doc__, **out))
    np.savez_compressed(C.OUT / 'prediction_baselines.npz', **npz)
    p = lambda r: f'{100*r[0]:+.1f} to {100*r[1]:+.1f}%'
    L = ['# Baselines and variants on the twelve uniformly heated targets', '',
         f"- Pr_t profile of the present DNS: {out['prt_profile']['continuation']}; values " +
         ', '.join(f"{k}: {v:.3f}" for k, v in out['prt_profile']['at'].items()) + '.',
         f"- Check, Pr_t = 0.85 through this code against rate_laws_and_prediction.json: largest difference in the Nusselt error {out['prt_flat_085_check']['largest_abs_difference']:.2e}.",
         f"- Nusselt-number error over the twelve targets: two rate constants {p(out['nusselt_comparison']['ranges']['two_constants'])}; "
         f"coefficient profiles {p(out['nusselt_comparison']['ranges']['coefficient_profiles'])}; constant Pr_t = 0.85 {p(out['nusselt_comparison']['ranges']['prt_constant'])}; "
         f"Pr_t profile of the present DNS {p(out['nusselt_comparison']['ranges']['prt_profile'])} (held beyond y+ = 60: {p(out['prt_profile_baseline']['sensitivity_held_beyond_60']['nusselt_error_range'])}).",
         f"- Closest of the four, case by case: {json.dumps(count)}.",
         f"- Quadratic form (C = {cq:.4f}) coupled in the scalar: peak <u theta> {p(out['quadratic_form']['qx_peak_range'])}, profile 5-100 {out['quadratic_form']['qx_inner_range'][0]:.3f}-{out['quadratic_form']['qx_inner_range'][1]:.3f}, Nusselt {p(out['quadratic_form']['nusselt_error_range'])}.",
         '- Two-constant closure, Nusselt-number error by rounding of its constants: ' +
         '; '.join(f"{v}: {p(cr[v]['nusselt_error_range'])}" for v in variants) +
         f" (unrounded against rate_laws_and_prediction.json: {cr['largest_difference_unrounded_vs_archived_nusselt']:.1e}).",
         f"- 24 variants (SHEAR): Nusselt {p(out['variants_24']['overall']['nusselt_error'])}, peak {p(out['variants_24']['overall']['qx_peak'])}."]
    (C.OUT / 'prediction_baselines.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
