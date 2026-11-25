"""The ninth budget database and the rate profiles of Figure 3.

The ninth database is Kasagi, Tomita & Kuroda (1992): DNS of a channel with uniform wall heat flux on both walls,
Re_tau = 150, Pr = 0.71 (THTLAB files CH122_PG.WL1, thermal, and CH12__PG.WL1, its velocity field, downloaded into
reference_data/kasagi_thtlab/ by `python3 -I data/fetch_public_data.py kasagi`). The files are read with
src/kasagi_format.py, which checks the table headers and establishes the sign of each heat-flux budget from the
published moments. As for the other third-party files, only an isolated interpreter opens them; the analysis then
reads the parsed arrays:

    python3 -I src/kasagi_database.py --parse   # THTLAB files -> reference_data/kasagi_cache.npz
    python3 src/kasagi_database.py              # analysis -> results/kasagi_database.{json,md,npz}

Definitions are those of stress_budget_similarity.py (`stress_budget_similarity.terms`), applied unchanged:
  c_x   = r_x <uu>/eps with r_x = -(pressure term + dissipation of <u theta>)/<u theta>, eps the dissipation rate of k
          from the file's own k budget (the ninth database uses its own dissipation rate);
  s_x2  = [(1 + 1/Pr)/2 eps_11 - phi_11]/eps, the rate formed from the <uu> budget in units of eps/<uu>, with eps_11
          the dissipation magnitude and phi_11 the signed pressure strain of <uu> (THTLAB velocity table "uu budget");
  ratio_y = r_y / r_uv, the wall-normal rate over the rate at which pressure and dissipation remove -<uv>;
  c_y   = r_y nu_t/<vv> (the shear-stress time scale of rate_laws_and_prediction.py), nu_t = -<uv>/(dU/dy);
and the budget residual of <u theta> (the database publishes none; P + Pi + eps + N, as kasagi_format.load_kasagi_case
computes it) over the removal term |Pi + eps| at the grid points of 5 <= y+ <= 30.

The module also writes the rate profiles of all nine databases on wall and local scales against y+ and y/h (the eight
of stress_budget_similarity.py recomputed with its own inputs, the present DNS with the dissipation rate of Lee &
Moser 2015 as there) and the envelope and spreads quoted in the paper: min and max of c_x over 5 <= y+ <= 30 with and
without the ninth, the factor max/min, and the spread between databases at one height (max/min - 1, the method
`spread_of` of rate_laws_and_prediction.py) for <uu>/eps, k/eps and wall units. The eight recomputed tables are
checked against stress_budget_similarity.json.

Outputs: reference_data/kasagi_cache.npz (parsed third-party arrays, not tracked) and
results/kasagi_database.{json,md,npz}.
"""
from pathlib import Path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import public_databases as DB  # noqa: E402  (paths only; it opens no file on import)
CACHE = DB.REFERENCE / 'kasagi_cache.npz'
if '--parse' not in sys.argv:
    import channel_moments as C  # noqa: E402
    from stress_budget_similarity import terms, PTS, NEAR, BUDGET_CASES  # noqa: E402
    from rate_laws_and_prediction import scalings, spread_of, eddy_viscosity  # noqa: E402

THERMAL, VELOCITY = 'CH122_PG.WL1', 'CH12__PG.WL1'
LAYERS = (('5-30', 5, 30), ('20-60', 20, 60), ('100-0.3Re', 100, None))


def _col(tab, y, j):
    a = tab['array']
    return np.interp(y, a[:, 0], a[:, j])


def parse():
    """Isolated stage: read the THTLAB files and store the ninth database as plain arrays."""
    import kasagi_format as kio
    d, meta = kasagi_case(kio, kio)
    arrays = {k: np.asarray(v) for k, v in d.items() if not isinstance(v, str)}
    arrays.update({f'str__{k}': np.array(v) for k, v in d.items() if isinstance(v, str)})
    arrays['meta_json'] = np.array(json.dumps(meta))
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE, **arrays)
    print('parsed', THERMAL, VELOCITY, '->', CACHE.name, json.dumps(meta['checks']))


def cached_case():
    z = np.load(CACHE, allow_pickle=False)
    d = {}
    for k in z.files:
        if k == 'meta_json':
            continue
        if k.startswith('str__'):
            d[k[5:]] = str(z[k])
        else:
            v = z[k]; d[k] = float(v) if v.ndim == 0 else v
    return d, json.loads(str(z['meta_json']))


def kasagi_case(kio, reader):
    """The ninth database in the dictionary form of public_databases (wall units, <u theta> > 0, <v theta> < 0)."""
    c = reader.load_kasagi_case(THERMAL)
    assert c['status'] == 'ok', c
    ve = kio.load_file(VELOCITY); vt = ve['tables']
    y = c['y']
    uu_tab, uv_tab, k_tab = vt[5], vt[8], vt[9]
    assert uu_tab['columns'][:3] == ['Diss', 'Prod', 'p_strain'], uu_tab['header']
    assert uv_tab['columns'][:4] == ['Diss', 'Prod', 'p_strain', 'Pres_diff'], uv_tab['header']
    assert k_tab['columns'][:2] == ['Diss', 'Prod'], k_tab['header']
    uu_diss, uu_prod, uu_pres = (_col(uu_tab, y, j) for j in (1, 2, 3))
    uv_diss, uv_prod, uv_strain, uv_pdiff = (_col(uv_tab, y, j) for j in (1, 2, 3, 4))
    sg = 1.0 if uv_prod[int(np.argmax(np.abs(uv_prod)))] > 0 else -1.0   # budget of -<uv>: production positive
    checks = {}
    m = (y >= 5) & (y <= 30)
    # the <uu> table is the budget of <uu> itself: its production is -2<uv> dU/dy
    checks['uu_production_over_minus_2uv_dUdy'] = [float(v) for v in (uu_prod[m] / (-2 * c['uv'][m] * c['dUdy'][m]))[[0, -1]]]
    # its dissipation, with those of <vv> and <ww>, is twice the dissipation of k
    vv_diss, ww_diss = _col(vt[6], y, 1), _col(vt[7], y, 1)
    checks['half_trace_of_dissipation_over_k_dissipation'] = [float(v) for v in ((0.5 * (uu_diss + vv_diss + ww_diss) / (-c['eps']))[m])[[0, -1]]]
    # sign of the flux and its budget as kasagi_format.load_kasagi_case established them
    checks['budget_sign_uT'] = int(c['budget_sign_uT']); checks['budget_sign_vT'] = int(c['budget_sign_vT'])
    checks['pressure_convention'] = c['pressure_convention']['budget_column_lists']
    d = dict(re=float(c['Re_tau']), pr=float(c['Pr']), y=y, T=c['T'], U=c['U'], uu=c['uu'], vv=c['vv'], ww=c['ww'], uv=c['uv'],
             k=c['k'], qx=c['uT'], qy=c['vT'], eps=c['eps'],
             Px=c['P_uT'], Dx=c['Phi_uT'] + c['eps_uT'], Dxd=c['eps_uT'], Dxp=c['Phi_uT'], Tx=c['N_uT'], Resx=c['Res_uT'],
             Py=c['P_vT'], Dy=c['Phi_vT'] + c['eps_vT'], Dyd=c['eps_vT'], Dyp=c['Phi_vT'], Ty=c['N_vT'], Resy=c['Res_vT'],
             uu_diss=uu_diss, uu_pres=uu_pres, uv_prod=sg * uv_prod, uv_diss=sg * uv_diss, uv_pres=sg * (uv_strain + uv_pdiff),
             heating='flux', source='Kasagi, Tomita & Kuroda (1992), THTLAB CH122_PG.WL1 with CH12__PG.WL1',
             eps_source='own k budget (CH12__PG.WL1)', budget_source='own velocity budgets (CH12__PG.WL1)')
    assert np.all(d['qx'][m] > 0) and np.all(d['qy'][m] < 0), 'orientation'
    meta = dict(sha256_thermal=c['sha256_thermal'], sha256_flow=c['sha256_flow'], reference=c['reference'],
                re_tau=d['re'], pr=d['pr'], thermal_bc=c['thermal_bc'], checks=checks)
    return d, meta


def present():
    """Present DNS (uniform-heat-flux scalar, mean of R1-R6) with the velocity budgets and eps of Lee & Moser 180:
    the fields of stress_budget_similarity.present, plus U, <ww> and k (as rate_laws_and_prediction.own_dns) for the
    wall-normal coefficient and the k/eps scale."""
    acc = []
    for _, run in C.realizations():
        f = run.cases(keys=['F1_A'])['F1_A']; m = run.lower
        sg = 1.0 if np.sum(run.hc[m] * f['q'][0][m].real) > 0 else -1.0
        R = f['R']
        acc.append(dict(y=run.yp[m], U=f['U'][m], qx=sg * f['q'][0][m].real, qy=sg * f['q'][1][m].real, uu=R[0, 0][m],
                        vv=R[1, 1][m], ww=R[2, 2][m], uv=R[0, 1][m],
                        Dx=sg * C.removal(f, 0)[m].real / run.re, Dy=sg * C.removal(f, 1)[m].real / run.re,
                        Dxd=-sg * f['epsilon'][0][m].real / run.re, Dyd=-sg * f['epsilon'][1][m].real / run.re))
    d = {k: np.mean([a[k] for a in acc], axis=0) for k in acc[0]}
    d['Dxp'], d['Dyp'] = d['Dx'] - d['Dxd'], d['Dy'] - d['Dyd']
    d['k'] = 0.5 * (d['uu'] + d['vv'] + d['ww'])
    lm, b = C.lee_moser('0180'), DB.lee_moser_budgets_cached('0180')
    d['eps'] = np.interp(d['y'], lm['y'], lm['eps'])
    for key in ('uu_diss', 'uu_pres', 'uv_prod', 'uv_pres', 'uv_diss'):
        d[key] = np.interp(d['y'], b['y'], b[key])
    d.update(re=180.0, pr=C.PR, source='present DNS', eps_source='Lee & Moser (2015) 0180', budget_source='Lee & Moser (2015) 0180')
    return d


def at(d, a, p):
    return float(np.interp(p, d['y'], a)) if p < 0.5 * d['re'] else None


def profiles_of(d):
    t = terms(d)
    s = scalings(d)
    nut = eddy_viscosity(d)
    with np.errstate(divide='ignore', invalid='ignore'):
        out = dict(y=d['y'], y_over_h=d['y'] / d['re'], c_x=t['c_x'], s_x2=t['s_x2'], measured_over_expression=t['c_x'] / t['s_x2'],
                   c_x_on_k=s['x k/eps'], rate_x_wall_units_1e3=s['x wall units (x1e3)'], ratio_y=t['ratio_y'],
                   c_y=s['y nu_t/<vv>'], rate_y_wall_units_1e3=s['y wall units (x1e3)'], nu_t=nut)
    return out


def main():
    D = DB.load_all()
    ninth, meta = cached_case()
    cases = {n: D[n] for n in BUDGET_CASES}
    cases['present'] = present()
    cases['Kasagi150'] = ninth
    T = {n: terms(d) for n, d in cases.items()}
    tables = {key: {n: [at(cases[n], T[n][key], p) for p in PTS] for n in cases}
              for key in ('c_x', 's_x2', 'c_d', 's_d', 'c_p', 's_p', 'ratio_y')}
    # the eight of stress_budget_similarity.py, recomputed here, against its tables
    similarity = json.loads((C.OUT / 'stress_budget_similarity.json').read_text())
    worst = 0.0
    for key in ('c_x', 's_x2', 'ratio_y'):
        for n in [*BUDGET_CASES, 'present']:
            for a, b in zip(similarity['tables'][key][n], tables[key][n]):
                if a is not None and b is not None:
                    worst = max(worst, abs(a - b))
    names9 = [*BUDGET_CASES, 'present', 'Kasagi150']
    near = lambda key, names: [at(cases[n], T[n][key], p) for n in names for p in NEAR]
    cx9, cx8 = near('c_x', names9), near('c_x', names9[:-1])
    ratio = lambda names: [at(cases[n], T[n]['c_x'], p) / at(cases[n], T[n]['s_x2'], p) for n in names for p in NEAR]
    y = ninth['y']; m = (y >= 5) & (y <= 30)
    removal = np.abs(ninth['Dx'][m])
    residual = dict(definition='|P + Pi + eps + N| of <u theta> over |Pi + eps| at the grid points with 5 <= y+ <= 30',
                    y_plus=[float(v) for v in y[m]], over_removal=[float(v) for v in np.abs(ninth['Resx'][m]) / removal])
    residual['range'] = [min(residual['over_removal']), max(residual['over_removal'])]
    interior = residual['over_removal'][1:-1] if len(residual['over_removal']) > 2 else residual['over_removal']
    residual['range_interior_points'] = [min(interior), max(interior)]
    spreads = {}
    for title in ('x <uu>/eps', 'x k/eps', 'x wall units (x1e3)', 'y nu_t/<vv>', 'y wall units (x1e3)'):
        for layer, lo, hi in LAYERS:
            for group, names in (('nine', names9), ('eight', names9[:-1])):
                spreads[f'{title}|{layer}|{group}'] = spread_of([cases[n] for n in names], lambda d: scalings(d)[title], lo, hi)
    one_height = {}
    for p in NEAR:
        v9 = [at(cases[n], T[n]['c_x'], p) for n in names9]
        one_height[str(p)] = dict(nine=max(v9) / min(v9) - 1, eight=max(v9[:-1]) / min(v9[:-1]) - 1)
    across_layer = {n: max(at(cases[n], T[n]['c_x'], p) for p in NEAR) / min(at(cases[n], T[n]['c_x'], p) for p in NEAR) for n in names9}
    summary = dict(
        c_x_buffer_nine=[min(cx9), max(cx9)], c_x_buffer_eight=[min(cx8), max(cx8)],
        c_x_buffer_factor_nine=max(cx9) / min(cx9), c_x_buffer_factor_eight=max(cx8) / min(cx8),
        c_x_largest_departure_from_2p3_nine=[min(cx9) / 2.3 - 1, max(cx9) / 2.3 - 1],
        measured_over_expression_buffer_eight=[min(ratio(names9[:-1])), max(ratio(names9[:-1]))],
        measured_over_expression_buffer_ninth=[min(ratio(['Kasagi150'])), max(ratio(['Kasagi150']))],
        measured_over_expression_buffer_nine=[min(ratio(names9)), max(ratio(names9))],
        expression_buffer_ninth=[min(near('s_x2', ['Kasagi150'])), max(near('s_x2', ['Kasagi150']))],
        ratio_y_10_to_60_ninth=[min(v for v in (at(ninth, T['Kasagi150']['ratio_y'], p) for p in (10, 15, 20, 30, 40, 60)) if v is not None),
                                max(v for v in (at(ninth, T['Kasagi150']['ratio_y'], p) for p in (10, 15, 20, 30, 40, 60)) if v is not None)],
        spread_between_databases_at_one_height=one_height,
        c_x_variation_across_the_buffer_layer_per_database=across_layer,
        largest_difference_from_similarity_tables_for_the_eight=worst)
    out = dict(definition=__doc__, points=PTS, near=NEAR, ninth=meta, tables=tables, residual_ninth=residual,
               spreads=spreads, summary=summary,
               databases={n: dict(re=float(cases[n]['re']), source=str(cases[n].get('source', '')),
                                  eps_source=str(cases[n].get('eps_source', '')),
                                  budget_source=str(cases[n].get('budget_source', 'own velocity budgets'))) for n in names9})
    C.dump(C.OUT / 'kasagi_database.json', out)
    prof = {}
    for n in names9:
        for key, v in profiles_of(cases[n]).items():
            prof[f'{n}__{key}'] = np.asarray(v, float)
        prof[f'{n}__re'] = np.array(float(cases[n]['re']))
    # spread profiles between the nine databases at each height, three scalings of the streamwise rate
    grid = np.geomspace(3.0, 1500.0, 80)
    for title, key in (('x <uu>/eps', 'uu'), ('x k/eps', 'k'), ('x wall units (x1e3)', 'wall')):
        sp = []
        for p in grid:
            v = [np.interp(p, cases[n]['y'], scalings(cases[n])[title]) for n in names9 if p < 0.5 * cases[n]['re']]
            sp.append(max(v) / min(v) - 1 if len(v) >= 3 else np.nan)
        prof[f'spread__{key}'] = np.array(sp)
    prof['spread__y'] = grid
    np.savez_compressed(C.OUT / 'kasagi_database.npz', **prof)
    f = lambda v: 'n/a' if v is None else f'{v:.3f}'
    L = ['# The ninth budget database (Kasagi, Tomita & Kuroda 1992, Re_tau = 150) and the rate profiles of Fig. 3', '',
         'Written by `python3 -I src/kasagi_database.py --parse` (THTLAB files, isolated interpreter) and `python3 src/kasagi_database.py`. Definitions of stress_budget_similarity.py; the ninth database uses its own dissipation rate and velocity budgets.', '',
         '| y+ | ' + ' | '.join(str(p) for p in NEAR) + ' |', '|---|' + '---|' * len(NEAR),
         '| c_x (ninth) | ' + ' | '.join(f(v) for v in tables['c_x']['Kasagi150'][:len(NEAR)]) + ' |',
         '| expression s_x2 (ninth) | ' + ' | '.join(f(v) for v in tables['s_x2']['Kasagi150'][:len(NEAR)]) + ' |',
         '| ratio_y (ninth) | ' + ' | '.join(f(v) for v in tables['ratio_y']['Kasagi150'][:len(NEAR)]) + ' |', '',
         f"- c_x over 5 <= y+ <= 30: nine databases {summary['c_x_buffer_nine'][0]:.3f}-{summary['c_x_buffer_nine'][1]:.3f} (factor {summary['c_x_buffer_factor_nine']:.3f}); "
         f"eight {summary['c_x_buffer_eight'][0]:.3f}-{summary['c_x_buffer_eight'][1]:.3f} (factor {summary['c_x_buffer_factor_eight']:.3f}).",
         f"- measured over expression: eight {summary['measured_over_expression_buffer_eight'][0]:.4f}-{summary['measured_over_expression_buffer_eight'][1]:.4f}; "
         f"ninth {summary['measured_over_expression_buffer_ninth'][0]:.4f}-{summary['measured_over_expression_buffer_ninth'][1]:.4f}; "
         f"nine {summary['measured_over_expression_buffer_nine'][0]:.4f}-{summary['measured_over_expression_buffer_nine'][1]:.4f}.",
         f"- residual of the <u theta> budget over removal, ninth, 5 <= y+ <= 30: {100*residual['range'][0]:.4f}-{100*residual['range'][1]:.4f}% "
         f"(interior points {100*residual['range_interior_points'][0]:.4f}-{100*residual['range_interior_points'][1]:.4f}%).",
         f"- spread between databases at one height, y+ = 20: nine {100*one_height['20']['nine']:.1f}%, eight {100*one_height['20']['eight']:.1f}%.",
         f"- eight recomputed against stress_budget_similarity.json: largest difference {worst:.2e}.",
         f"- reader checks: {json.dumps(meta['checks'])}"]
    (C.OUT / 'kasagi_database.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    parse() if '--parse' in sys.argv else main()
