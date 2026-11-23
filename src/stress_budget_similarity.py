"""Where the constants of the two rate laws come from: similarity of the heat-flux budgets to the budgets of the
Reynolds stresses.

Near the wall the temperature fluctuation follows the streamwise velocity fluctuation (Kim & Moin 1989; Antonia,
Abe & Kawamura 2009). If theta' = a u' held exactly, each term that removes <u theta> would follow from the budget
of <uu>, and each term that removes <v theta> from the budget of <uv>, with no adjustable constant:

    dissipation of <u theta>   (nu + alpha) <d_k u d_k theta>  =  a (1 + 1/Pr)/2  eps_11
    pressure term of <u theta>          -<theta d_x p>          =  a phi_11 / 2
    dissipation of <v theta>   (nu + alpha) <d_k v d_k theta>  =  a (1 + 1/Pr)/2  eps_12
    pressure term of <v theta>          -<theta d_y p>          =  a (-<u d_y p>)   (close to the pressure term of <uv>)

with eps_11, phi_11 the dissipation and pressure strain of <uu>, and eps_12 the dissipation of <uv>. This module
tests each line against the heat-flux budgets, in units of eps/<uu> for the streamwise component:

    measured     c_d = eps_x/<u theta> <uu>/eps        c_p = -Pi_x/<u theta> <uu>/eps        c_x = c_d + c_p
    similarity   s_d = (1 + 1/Pr)/2 eps_11/eps         s_p = -phi_11/(2 eps)

and, for the wall-normal component, the measured rate against the rate at which pressure and dissipation remove
the Reynolds shear stress, r_uv = (pressure term + dissipation of -<uv>)/(-<uv>).

Cases: Kawamura (Re_tau = 180, 395, 640; own velocity budgets), Hoyas group (500, 1000, 2000, 5000; velocity budgets
of Lee & Moser 2015 at the nearest Reynolds number), the present DNS (Re_tau = 180; Lee & Moser 180), all at
Pr = 0.71; and the Kawamura cases at Pr = 0.025 to 10 (Re_tau = 180, 395).

Outputs: results/stress_budget_similarity.{json,md,npz}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402

PTS = (5, 10, 15, 20, 30, 40, 60, 100, 150)
NEAR = (5, 10, 15, 20, 30)
BUDGET_CASES = ('K180', 'K395', 'K640', 'H500', 'H1000', 'H2000', 'H5000')


def terms(d):
    pr = d['pr']
    with np.errstate(divide='ignore', invalid='ignore'):
        unit = d['uu'] / d['eps']
        out = dict(c_d=-d['Dxd'] / d['qx'] * unit, c_p=-d['Dxp'] / d['qx'] * unit,
                   s_d=0.5 * (1 + 1 / pr) * (-d['uu_diss']) / d['eps'], s_p=-d['uu_pres'] / (2 * d['eps']))
        out['c_x'] = out['c_d'] + out['c_p']
        out['s_x'] = out['s_d'] + out['s_p']
        out['s_x2'] = out['s_d'] + 2 * out['s_p']
        out['r_uu'] = (-d['uu_diss'] - d['uu_pres']) / d['eps']          # removal rate of <uu> itself, no Prandtl factor
        ruv = (-d['uv_pres'] - d['uv_diss']) / (-d['uv'])
        out['r_y'] = -d['Dy'] / d['qy']
        out['r_uv'] = ruv
        out['ratio_y'] = out['r_y'] / ruv
        out['y_d'] = (-d['Dyd'] / d['qy']) / ruv            # dissipation share of the wall-normal rate, over r_uv
        out['y_p'] = (-d['Dyp'] / d['qy']) / ruv
        out['uv_diss_share'] = -d['uv_diss'] / (-d['uv_pres'] - d['uv_diss'])
    return out


def present():
    """Uniform-heat-flux scalar of the present DNS (mean of R1-R6) with the velocity budgets of Lee & Moser 180."""
    acc = []
    for _, run in C.realizations():
        f = run.cases(keys=['F1_A'])['F1_A']; m = run.lower
        sg = 1.0 if np.sum(run.hc[m] * f['q'][0][m].real) > 0 else -1.0
        R = f['R']
        acc.append(dict(y=run.yp[m], qx=sg * f['q'][0][m].real, qy=sg * f['q'][1][m].real, uu=R[0, 0][m], vv=R[1, 1][m], uv=R[0, 1][m],
                        Dx=sg * C.removal(f, 0)[m].real / run.re, Dy=sg * C.removal(f, 1)[m].real / run.re,
                        Dxd=-sg * f['epsilon'][0][m].real / run.re, Dyd=-sg * f['epsilon'][1][m].real / run.re))
    d = {k: np.mean([a[k] for a in acc], axis=0) for k in acc[0]}
    d['Dxp'], d['Dyp'] = d['Dx'] - d['Dxd'], d['Dy'] - d['Dyd']
    lm, b = C.lee_moser('0180'), DB.lee_moser_budgets_cached('0180')
    d['eps'] = np.interp(d['y'], lm['y'], lm['eps'])
    for key in ('uu_diss', 'uu_pres', 'uv_prod', 'uv_pres', 'uv_diss'):
        d[key] = np.interp(d['y'], b['y'], b[key])
    d.update(re=180.0, pr=C.PR)
    return d


def at(d, a, p):
    return float(np.interp(p, d['y'], a)) if p < 0.5 * d['re'] else None


def main():
    D = DB.load_all()
    cases = {n: D[n] for n in BUDGET_CASES}
    cases['present'] = present()
    T = {n: terms(d) for n, d in cases.items()}
    tables = {key: {n: [at(cases[n], T[n][key], p) for p in PTS] for n in cases}
              for key in ('c_x', 's_x', 's_x2', 'c_d', 's_d', 'c_p', 's_p', 'ratio_y', 'y_d', 'y_p', 'uv_diss_share')}
    rng = lambda vals: [float(np.min(vals)), float(np.max(vals))]
    near = lambda fn: rng([fn(n, p) for n in cases for p in NEAR])
    v = lambda key, n, p: at(cases[n], T[n][key], p)
    summary = dict(
        dissipation_measured_over_similarity=near(lambda n, p: v('c_d', n, p) / v('s_d', n, p)),
        pressure_measured_over_similarity=near(lambda n, p: v('c_p', n, p) / v('s_p', n, p)),
        total_measured_over_similarity=near(lambda n, p: v('c_x', n, p) / v('s_x', n, p)),
        total_measured_over_similarity_with_twice_the_pressure_term=near(lambda n, p: v('c_x', n, p) / v('s_x2', n, p)),
        dissipation_share_of_streamwise_rate=near(lambda n, p: v('c_d', n, p) / v('c_x', n, p)),
        eps11_over_eps=near(lambda n, p: v('s_d', n, p) / (0.5 * (1 + 1 / cases[n]['pr']))),
        wall_normal_rate_over_shear_stress_rate=dict(
            near_wall_10_to_30=rng([v('ratio_y', n, p) for n in cases for p in (10, 15, 20, 30)]),
            from_40_to_150=rng([v('ratio_y', n, p) for n in cases for p in (40, 60, 100, 150) if v('ratio_y', n, p) is not None])))
    summary['rate_over_removal_rate_of_uu_itself'] = near(lambda n, p: v('c_x', n, p) / v('r_uu', n, p))
    summary['pressure_term_over_full_pressure_strain'] = near(lambda n, p: v('c_p', n, p) / (2 * v('s_p', n, p)))
    # the same flow from different schemes and grids (Kawamura), and the effect of borrowing the dissipation rate
    alternatives = []
    for re, label, d in DB.load_alternatives():
        t = terms(d)
        alternatives.append(dict(re=re, label=label, uu_peak=float(d['uu'].max()), flux_peak=float(d['qx'].max()),
                                 c_x=[at(d, t['c_x'], p) for p in NEAR], expression=[at(d, t['s_x2'], p) for p in NEAR]))
    k180 = D['K180']; lm = C.lee_moser('0180')
    borrowed = np.interp(k180['y'], lm['y'], lm['eps'])
    summary['coefficient_change_when_the_dissipation_rate_is_borrowed_K180'] = [float(np.interp(p, k180['y'], k180['eps'] / borrowed) - 1) for p in NEAR]
    # Prandtl number
    P = DB.load_prandtl()
    prandtl = {}
    for (re, pr), d in sorted(P.items()):
        if 'Dxd' not in d or 'uu_diss' not in d:
            continue
        t = terms(d)
        prandtl[f'{re}|{pr}'] = {key: [at(d, t[key], p) for p in NEAR] for key in ('c_x', 's_x', 's_x2', 'c_d', 's_d', 'c_p', 's_p', 'ratio_y')}
    C.dump(C.OUT / 'stress_budget_similarity.json', dict(definition=__doc__, points=PTS, near=NEAR, tables=tables, summary=summary, prandtl=prandtl, alternatives=alternatives))
    profiles = {}
    for n, d in cases.items():                                 # full profiles for the figure
        profiles[f'{n}__y'] = d['y']
        for key in ('c_x', 's_x', 's_x2', 'c_d', 's_d', 'c_p', 's_p', 'ratio_y'):
            profiles[f'{n}__{key}'] = np.nan_to_num(T[n][key], nan=0.0, posinf=0.0, neginf=0.0)
    np.savez_compressed(C.OUT / 'stress_budget_similarity.npz', **profiles)

    names = list(cases)
    L = ['# Where the constants of the rate laws come from: velocity-temperature similarity', '',
         'Pr = 0.71. K: Kawamura (own velocity budgets); H: Hoyas group (velocity budgets of Lee & Moser 2015 at the nearest',
         'Reynolds number); present: the Re_tau = 180 DNS of this study (velocity budgets of Lee & Moser 180). Streamwise quantities are in',
         'units of eps/<uu>.', '']

    def block(title, key, digits=2):
        out = [f'## {title}', '', '| y+ | ' + ' | '.join(names) + ' |', '|---|' + '---|' * len(names)]
        for j, p in enumerate(PTS):
            if all(tables[key][n][j] is None for n in names):
                continue
            out.append(f'| {p} | ' + ' | '.join('' if tables[key][n][j] is None else f'{tables[key][n][j]:.{digits}f}' for n in names) + ' |')
        return out + ['']

    L += block('Streamwise rate, measured: c_x = r_x <uu>/eps', 'c_x')
    L += block('Similarity estimate without any constant: (1 + 1/Pr)/2 eps_11/eps - phi_11/(2 eps)', 's_x')
    L += block('Dissipation part, measured', 'c_d')
    L += block('Dissipation part, similarity: (1 + 1/Pr)/2 eps_11/eps', 's_d')
    L += block('Pressure part, measured', 'c_p')
    L += block('Pressure part, similarity: -phi_11/(2 eps)', 's_p')
    L += block('The estimate with the full pressure strain of <uu>, (1 + 1/Pr)/2 eps_11/eps - phi_11/eps (an empirical observation)', 's_x2')
    L += block('Wall-normal rate over the rate at which pressure and dissipation remove the Reynolds shear stress', 'ratio_y')
    L += block('Dissipation part of the wall-normal rate, over the shear-stress rate', 'y_d')
    L += block('Share of dissipation in the removal of the shear stress', 'uv_diss_share')
    s = summary
    f = lambda r: f'{r[0]:.2f} to {r[1]:.2f}'
    L += ['## Summary for 5 <= y+ <= 30, all eight cases', '',
          f"- dissipation part, measured over similarity: {f(s['dissipation_measured_over_similarity'])}",
          f"- pressure part, measured over similarity: {f(s['pressure_measured_over_similarity'])}",
          f"- total, measured over similarity: {f(s['total_measured_over_similarity'])}",
          f"- total, measured over the estimate with twice the pressure term: {f(s['total_measured_over_similarity_with_twice_the_pressure_term'])}",
          f"- share of dissipation in the streamwise rate: {f(s['dissipation_share_of_streamwise_rate'])}",
          f"- eps_11/eps: {f(s['eps11_over_eps'])}",
          f"- wall-normal rate over shear-stress rate: {f(s['wall_normal_rate_over_shear_stress_rate']['near_wall_10_to_30'])} for 10 <= y+ <= 30, "
          f"{f(s['wall_normal_rate_over_shear_stress_rate']['from_40_to_150'])} for 40 <= y+ <= 150", '',
          f"- measured rate over the removal rate of <uu> itself, (eps_11 - phi_11)/<uu>, with no Prandtl factor: {f(s['rate_over_removal_rate_of_uu_itself'])}",
          f"- pressure term over the full pressure strain of <uu>: {f(s['pressure_term_over_full_pressure_strain'])}",
          '- change of the coefficient of Kawamura 180 when its dissipation rate is replaced by that of Lee & Moser 180 (y+ = 5, 10, 15, 20, 30): '
          + ', '.join(f'{100 * x:+.1f}%' for x in s['coefficient_change_when_the_dissipation_rate_is_borrowed_K180']), '',
          '## The same flow from different schemes and grids (Kawamura, Pr = 0.71): peaks and coefficient at y+ = 5, 10, 15, 20, 30', '',
          '| Re_tau | data set | peak <uu>+ | peak <u theta>+ | measured c_x | expression from the <uu> budget |', '|---|---|---|---|---|---|'] + [
          f"| {a['re']} | {a['label']} | {a['uu_peak']:.2f} | {a['flux_peak']:.2f} | " + ', '.join(f'{x:.2f}' for x in a['c_x']) + ' | ' + ', '.join(f'{x:.2f}' for x in a['expression']) + ' |'
          for a in alternatives] + ['',
          '## Other Prandtl numbers (Kawamura): measured c_x | similarity | with twice the pressure term, at y+ = 5, 10, 15, 20, 30', '',
          '| Re_tau | Pr | measured | similarity | twice the pressure term | dissipation part measured/similarity |', '|---|---|---|---|---|---|']
    for key, t in prandtl.items():
        re, pr = key.split('|')
        g = lambda k: ', '.join(f'{x:.2f}' for x in t[k])
        L.append(f"| {re} | {pr} | {g('c_x')} | {g('s_x')} | {g('s_x2')} | " + ', '.join(f'{a / b:.2f}' for a, b in zip(t['c_d'], t['s_d'])) + ' |')
    text = '\n'.join(L) + '\n'
    (C.OUT / 'stress_budget_similarity.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
