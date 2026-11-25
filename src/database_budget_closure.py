"""Closure of the budgets behind the comparison of the streamwise removal rate with the rate formed from the <uu>
budget, and how precisely they fix a departure of one from the other (Table II, Figure 3).

Two stages, so that the third-party files are opened only by an isolated interpreter (as in public_databases.py and
kasagi_database.py):
    python3 -I src/database_budget_closure.py --parse   # tables of the third-party files -> reference_data/budget_tables_cache.npz
    python3 src/database_budget_closure.py              # analysis -> results/database_budget_closure.{json,md}

1. Residual of the <u theta> budget over the removal term: |sum of every term of the <u theta> budget| over
   |pressure terms + dissipation|, the definition kasagi_database.py uses for the ninth database, on each database's
   own grid at the points with 5 <= y+ <= 30 (the range of Table II and of the 0.92-1.04 envelope) and 5 <= y+ <= 60
   (the band), and at the five heights of Table II (y+ = 5, 10, 15, 20, 30; residual and removal interpolated
   linearly to the height, then divided).
  Kawamura et al. (Re_tau = 180, 395, 640): budget table ut+ of public_databases.KAWAMURA_FILES (Prod, Diss,
      Temp_p_grad, Turb_Diff, Mole_Diff, Res); removal term Diss + Temp_p_grad; the published Res is checked against
      the sum of the five published terms;
  Hoyas group (Alcantara-Avila et al.; Re_tau = 500, 1000, 2000, 5000): the balance files .ut of
      public_databases.HOYAS_FILES (prod, T-diff, V-diff, p-strain, p-diff, dissip, bal); removal term p-strain +
      p-diff + dissip; the published bal is checked against the sum of the six published terms;
  Kasagi, Tomita & Kuroda (Re_tau = 150): reference_data/kasagi_cache.npz (Resx = P + Pi + eps + N, as
      kasagi_format.load_kasagi_case computes it; the database publishes no residual), removal term Dx; equal to
      residual_ninth of kasagi_database.json;
  present DNS (Re_tau = 180, mean of R1-R6, uniform-heat-flux scalar): budget180 of fig02_validation_profiles.npz
      (residual = the stored budget_residual; removal term = pressure term + dissipation), as Figure 2(f).

2. Departure (the values of Table II, kasagi_database.json): measured over expression, c_x/s_x2, at the five heights;
   departure |c_x/s_x2 - 1| and its signed value. `resolved` and its synonym `exceeds_scalar_residual` say only that
   the departure is larger than the residual of the <u theta> budget at its height. That is one inequality on one
   budget; it does not establish that the departure is a property of the flow.

3. The same comparison on the denominator of the departure, and the two further checks a departure would need before
   it could be read physically:
  * <u theta> residual as a change of the ratio: if the imbalance Res (the sum of all terms) were attributed to the
    removal term D, the measured rate -D/q would change by Res/q, so the ratio by rho_s (c_x/s_x2), rho_s = -Res/D
    (signed, independent of the sign convention of the flux; positive raises the measured rate). This change is exact,
    not a linearization: the measured rate is linear in the removal term;
  * the <uu> budget behind the expression, where the database's own velocity budgets are used (Kawamura 180, 395, 640
    and the ninth database): rho_u = Res_uu/E with E = (1 + 1/Pr)/2 eps_11 - phi_11 the weighted stress removal (the
    numerator of the expression) and Res_uu the sum of all terms of the <uu> budget (Kawamura's published Res, checked
    against its terms; for the ninth the sum of the five published terms Diss, Prod, p_strain, Turb_diff, Visc_diff).
    Attributed to the pressure strain the imbalance changes E to E(1 + rho_u), attributed to the dissipation to
    E(1 + W rho_u), W = (1 + 1/Pr)/2 = 1.204; the ratio R = c_x/s_x2 = measured/E then becomes R/(1 + rho_u) or
    R/(1 + W rho_u). Both finite changes are written, signed: stress_residual_on_ratio_change = R/(1 + W rho_u) - R
    (the assignment to the dissipation, the larger of the two in magnitude because W > 1; it is the one used below) and
    stress_residual_on_ratio_change_to_pressure_strain = R/(1 + rho_u) - R. Their linear part, |rho_u| W R
    (stress_residual_on_ratio_linear), is a first-order sensitivity, not a bound on the finite change: where
    rho_u < 0 the finite change is the larger (Kasagi et al., y+ = 30: 0.00247085 against 0.00246430), and the count
    below is also written with the linear part (exceeds_both_residuals_linear). The four Hoyas cases and the present
    DNS borrow the velocity budgets of Lee & Moser (2015) at the nearest Reynolds number: their stress side cannot be
    checked against the same flow, and is reported as borrowed;
  * the same flow from other schemes and grids (Kawamura, Re_tau = 180 and 395: second-order A, fourth-order C and
    fourth-order D, the last being the primary data set of Table II; public_databases.ALTERNATIVE_SETS): the signed
    departures of the three data sets at each height (c_x and the expression of each set with its own dissipation
    rate and velocity budgets, as written in stress_budget_similarity.json:alternatives, and checked here against
    their ratio) and their spread (largest minus smallest). Each data set's own <u theta> and <uu> residuals are
    written beside it.
A departure exceeds both residuals where |dep| > |rho_s| R + |R/(1 + W rho_u) - R| (each residual taken as the finite
change of the ratio it causes when assigned to the removal term); it exceeds the scheme spread where |dep| is larger
than the spread of the three data sets at its height. The record interprets the 0.92-1.04 envelope over databases and
heights; an individual departure is not interpreted.

Outputs: reference_data/budget_tables_cache.npz (parse stage; third-party tables, not tracked) and
results/database_budget_closure.{json,md}.
"""
from pathlib import Path
import json
import sys
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import public_databases as DB  # noqa: E402  (paths and the Kawamura reader; it opens no file on import)
import channel_moments as C  # noqa: E402  (paths only)

RES = C.OUT
CACHE = DB.REFERENCE / 'budget_tables_cache.npz'

ORDER = ['Kasagi150', 'K180', 'present', 'K395', 'H500', 'K640', 'H1000', 'H2000', 'H5000']
RANGES = {'5_30': (5.0, 30.0), '5_60': (5.0, 60.0)}
PR = 0.71
WEIGHT = 0.5 * (1 + 1 / PR)                      # Prandtl weight on the dissipation of <uu>
OWN_STRESS = ('Kasagi150', 'K180', 'K395', 'K640')
PRIMARY_LABEL = 'fourth-order D'                  # the data set of KAWAMURA_FILES at Re_tau = 180 and 395
UT_COLS = ('y+', 'Prod', 'Diss', 'Temp_p_grad', 'Turb_Diff', 'Mole_Diff', 'Res')
UU_COLS = ('y+', 'Prod', 'Diss', 'vel_p_grad', 'Turb_Diff', 'Mole_Diff', 'Res')
KASAGI_VELOCITY = 'CH12__PG.WL1'
KASAGI_UU_COLS = ('y+', 'Diss', 'Prod', 'p_strain', 'Turb_diff', 'Visc_diff')


# ------------------------------------------------------------------------------------------------- parse stage
def _kawamura_table(name, prefix, cols):
    c, a = DB._table(DB.kawamura_format.parse(DB.KAWAMURA / name), prefix)
    assert tuple(c) == cols, (name, prefix, c)
    return np.asarray(a, float)


def parse():
    """Isolated stage: the budget tables of the third-party files, stored as plain arrays."""
    arrays = {}
    for re in (180, 395, 640):
        thermal, velocity = DB.KAWAMURA_FILES[re]
        arrays[f'K{re}__ut'] = _kawamura_table(thermal, 'budget:ut+', UT_COLS)
        arrays[f'K{re}__uu'] = _kawamura_table(velocity, 'budget:uu+', UU_COLS)
    for j, (thermal, velocity, re, label) in enumerate(DB.ALTERNATIVE_SETS):
        arrays[f'ALT{j}__ut'] = _kawamura_table(thermal, 'budget:ut+', UT_COLS)
        arrays[f'ALT{j}__uu'] = _kawamura_table(velocity, 'budget:uu+', UU_COLS)
    with zipfile.ZipFile(DB.HOYAS_ZIP) as z:
        for re, (prof, bal, lm, re_true) in DB.HOYAS_FILES.items():
            b = DB._numeric_table(z.read(bal + '.ut').decode('latin-1'))
            arrays[f'H{re}__ut'] = b[b[:, 0] <= 1.0 + 1e-9]          # lower half, as public_databases.hoyas
    import kasagi_format as kio
    t = kio.load_file(KASAGI_VELOCITY)['tables'][5]                    # the <uu> budget of the ninth database
    assert tuple(t['columns']) == KASAGI_UU_COLS[1:], t['columns']
    arrays['Kasagi150__uu'] = np.asarray(t['array'], float)
    np.savez_compressed(CACHE, **arrays)
    print('parsed', len(arrays), 'tables ->', CACHE.name)


# ------------------------------------------------------------------------------------------------- analysis
def _z():
    if not CACHE.exists():
        raise FileNotFoundError(f'{CACHE} missing: run `python3 -I src/database_budget_closure.py --parse` first')
    return np.load(CACHE, allow_pickle=False)


def _ut(a):
    col = lambda n: a[:, UT_COLS.index(n)]
    total = sum(col(n) for n in UT_COLS[1:6])
    return dict(y=col('y+'), residual=col('Res'), removal=col('Diss') + col('Temp_p_grad'),
                published_minus_sum=float(np.max(np.abs(col('Res') - total))))


def _uu(a):
    """<uu> budget: y, Res_uu (published, checked against the terms) and E = W eps_11 - phi_11 (eps_11 = -Diss)."""
    col = lambda n: a[:, UU_COLS.index(n)]
    total = sum(col(n) for n in UU_COLS[1:6])
    return dict(y=col('y+'), residual=col('Res'), weighted_removal=WEIGHT * (-col('Diss')) - col('vel_p_grad'),
                published_minus_sum=float(np.max(np.abs(col('Res') - total))))


def kawamura(re, z):
    thermal = DB.KAWAMURA_FILES[re][0]
    d = _ut(z[f'K{re}__ut'])
    d.update(re=float(re), source=f'kawamura_poiseuille/{thermal} (budget:ut+)',
             uu=_uu(z[f'K{re}__uu']), velocity_budget='own',
             uu_source=f'kawamura_poiseuille/{DB.KAWAMURA_FILES[re][1]} (budget:uu+)')
    return d


def hoyas(re, z):
    prof, bal, lm, re_true = DB.HOYAS_FILES[re]
    b = z[f'H{re}__ut']
    total = b[:, 2:8].sum(axis=1)
    return dict(y=b[:, 1], residual=b[:, 8], removal=b[:, 5] + b[:, 6] + b[:, 7],
                published_minus_sum=float(np.max(np.abs(b[:, 8] - total))), re=float(re_true),
                source=f'hoyas_thermal_channel/Database.zip:{bal}.ut', uu=None,
                velocity_budget=f'borrowed: Lee & Moser (2015), Re_tau = {DB.LEE_MOSER_RE[lm]:g}')


def kasagi(z):
    c = np.load(DB.REFERENCE / 'kasagi_cache.npz', allow_pickle=False)
    a = z['Kasagi150__uu']
    y, diss, prod, strain, tdiff, vdiff = (a[:, j] for j in range(6))
    uu = dict(y=y, residual=diss + prod + strain + tdiff + vdiff, weighted_removal=WEIGHT * (-diss) - strain,
              published_minus_sum=None)
    return dict(y=np.array(c['y']), residual=np.array(c['Resx']), removal=np.array(c['Dx']), published_minus_sum=None,
                re=float(c['re']), source='kasagi_cache.npz (Resx, Dx)', uu=uu, velocity_budget='own',
                uu_source=f'kasagi_thtlab/{KASAGI_VELOCITY} (uu budget: Diss, Prod, p_strain, Turb_diff, Visc_diff)')


def present():
    d = np.load(RES / 'fig02_validation_profiles.npz', allow_pickle=False)
    return dict(y=np.array(d['budget180__y']), residual=np.array(d['budget180__residual']),
                removal=np.array(d['budget180__pressure'] + d['budget180__dissipation']), published_minus_sum=None,
                re=180.0, source='results/fig02_validation_profiles.npz (budget180)', uu=None,
                velocity_budget='borrowed: Lee & Moser (2015), Re_tau = 182.088',
                # the stored residual is storage + advection minus the other terms: minus the sum of all terms
                residual_sign=-1.0)


def _at(y, a, p):
    o = np.argsort(y)
    return float(np.interp(p, y[o], a[o]))


def scalar_signed(d, p):
    """rho_s = -Res/D at the height (Res = sum of all terms of the <u theta> budget, D the removal)."""
    sign = d.get('residual_sign', 1.0)
    return -sign * _at(d['y'], d['residual'], p) / _at(d['y'], d['removal'], p)


def stress_signed(uu, p):
    return None if uu is None else _at(uu['y'], uu['residual'], p) / _at(uu['y'], uu['weighted_removal'], p)


def stress_changes(rho_u, ratio):
    """Changes of the ratio R = measured/E when the <uu> imbalance rho_u E is assigned to the dissipation (E' = E(1 +
    W rho_u), the finite change used) or to the pressure strain (E' = E(1 + rho_u)), and the linear part |rho_u| W R."""
    if rho_u is None:
        return dict(stress_residual_on_ratio_change=None, stress_residual_on_ratio_change_to_pressure_strain=None,
                    stress_residual_on_ratio_linear=None)
    return dict(stress_residual_on_ratio_change=ratio / (1.0 + WEIGHT * rho_u) - ratio,
                stress_residual_on_ratio_change_to_pressure_strain=ratio / (1.0 + rho_u) - ratio,
                stress_residual_on_ratio_linear=abs(rho_u) * WEIGHT * ratio)


def scheme_sets(z, similarity):
    """The Kawamura data sets of the same two flows: departures and residuals of each, at the five heights."""
    near = similarity['near']
    out = []
    for j, ((thermal, velocity, re, label), alt) in enumerate(zip(DB.ALTERNATIVE_SETS, similarity['alternatives'])):
        assert alt['re'] == re and alt['label'] == label, (alt['re'], alt['label'], re, label)
        ut, uu = _ut(z[f'ALT{j}__ut']), _uu(z[f'ALT{j}__uu'])
        ratio = [c / e for c, e in zip(alt['c_x'], alt['expression'])]
        y = ut['y']; m = (y >= 5) & (y <= 30)
        over = np.abs(ut['residual'][m]) / np.abs(ut['removal'][m])
        rows = []
        for p, r in zip(near, ratio):
            rho_s = -_at(ut['y'], ut['residual'], p) / _at(ut['y'], ut['removal'], p)
            rho_u = stress_signed(uu, p)
            rows.append(dict(y_plus=p, measured_over_expression=r, departure_signed=r - 1, scalar_residual_signed=rho_s,
                             scalar_residual_on_ratio=rho_s * r, stress_residual_over_weighted_removal=rho_u,
                             **stress_changes(rho_u, r)))
        out.append(dict(re=re, label=label, primary=label == PRIMARY_LABEL, thermal=thermal, velocity=velocity,
                        c_x=alt['c_x'], expression=alt['expression'], measured_over_expression=ratio,
                        measured_over_expression_range=[min(ratio), max(ratio)],
                        scalar_residual_range_5_30=[float(over.min()), float(over.max())],
                        published_minus_sum_ut=ut['published_minus_sum'], published_minus_sum_uu=uu['published_minus_sum'],
                        heights=rows))
    return out


def main():
    kasagi_record = json.loads((RES / 'kasagi_database.json').read_text())
    similarity = json.loads((RES / 'stress_budget_similarity.json').read_text())
    pts, near = kasagi_record['points'], kasagi_record['near']
    assert list(near) == list(similarity['near'])
    idx = [pts.index(p) for p in near]
    z = _z()
    loaders = dict(Kasagi150=lambda: kasagi(z), present=present, **{f'K{r}': (lambda r=r: kawamura(r, z)) for r in (180, 395, 640)},
                   **{f'H{r}': (lambda r=r: hoyas(r, z)) for r in (500, 1000, 2000, 5000)})
    sets = scheme_sets(z, similarity)
    by_re = {re: [s for s in sets if s['re'] == re] for re in (180, 395)}
    out, rows = {}, []
    for db in ORDER:
        d = loaders[db]()
        o = np.argsort(d['y']); y, res, rem = d['y'][o], np.abs(d['residual'][o]), np.abs(d['removal'][o])
        ratio = res / rem
        rec = dict(Re_tau=d['re'], source=d['source'], published_residual_minus_sum_of_terms=d['published_minus_sum'])
        for key, (lo, hi) in RANGES.items():
            m = (y >= lo) & (y <= hi)
            rec[f'range_{key}'] = [float(ratio[m].min()), float(ratio[m].max())]
            rec[f'points_{key}'] = int(m.sum())
        m = (y >= 5) & (y <= 30)
        rec['y_plus_5_30'] = [float(v) for v in y[m]]
        rec['over_removal_5_30'] = [float(v) for v in ratio[m]]
        rec['velocity_budget'] = d['velocity_budget']
        if d['uu'] is not None:
            rec['uu_budget_source'] = d['uu_source']
            rec['uu_published_residual_minus_sum_of_terms'] = d['uu']['published_minus_sum']
        heights = []
        for p, i in zip(near, idx):
            r_h = float(np.interp(p, y, res) / np.interp(p, y, rem))
            ratio_h = kasagi_record['tables']['c_x'][db][i] / kasagi_record['tables']['s_x2'][db][i]
            dep = abs(ratio_h - 1.0)
            rho_s = scalar_signed(d, p)
            rho_u = stress_signed(d['uu'], p)
            h = dict(y_plus=p, residual_over_removal=r_h, measured_over_expression=ratio_h, departure=dep,
                     resolved=bool(dep > r_h), exceeds_scalar_residual=bool(dep > r_h), departure_signed=ratio_h - 1.0,
                     scalar_residual_signed=rho_s, scalar_residual_on_ratio=rho_s * ratio_h,
                     stress_residual_over_weighted_removal=rho_u, **stress_changes(rho_u, ratio_h))
            h['exceeds_both_residuals'] = (None if rho_u is None else
                                           bool(dep > abs(h['scalar_residual_on_ratio']) + abs(h['stress_residual_on_ratio_change'])))
            h['exceeds_both_residuals_linear'] = (None if rho_u is None else
                                                  bool(dep > abs(h['scalar_residual_on_ratio']) + h['stress_residual_on_ratio_linear']))
            if db in ('K180', 'K395'):
                rs = by_re[int(d['re'])]
                k = near.index(p)
                deps = {s['label']: s['heights'][k]['departure_signed'] for s in rs}
                prim = [s for s in rs if s['primary']][0]['heights'][k]['departure_signed']
                assert abs(prim - h['departure_signed']) < 1e-12, (db, p, prim, h['departure_signed'])
                spread = max(deps.values()) - min(deps.values())
                h['scheme'] = dict(departures_signed=deps, spread=spread, spread_at_least_departure=bool(spread >= dep),
                                   same_sign_in_all_three=bool(all(np.sign(v) == np.sign(h['departure_signed']) for v in deps.values())))
                h['exceeds_residuals_and_scheme_spread'] = bool(h['exceeds_both_residuals'] and dep > spread)
            else:
                h['scheme'] = None
                h['exceeds_residuals_and_scheme_spread'] = None
            heights.append(h)
        rec['heights'] = heights
        out[db] = rec
        rows.append((db, rec))
    kas = out['Kasagi150']['over_removal_5_30']
    kasagi_residual = kasagi_record['residual_ninth']['over_removal']
    assert len(kas) == len(kasagi_residual) and max(abs(a - b) for a, b in zip(kas, kasagi_residual)) < 1e-12, 'Kasagi residual as in kasagi_database.json'
    pairs = [(db, h) for db, rec in rows for h in rec['heights']]
    unresolved = [dict(database=db, y_plus=h['y_plus'], departure=h['departure'], residual=h['residual_over_removal'])
                  for db, h in pairs if not h['resolved']]
    dep_10_20 = [h['departure'] for db, h in pairs if 10 <= h['y_plus'] <= 20 and out[db]['Re_tau'] >= 390]
    ratio_10_20 = [h['measured_over_expression'] for db, h in pairs if 10 <= h['y_plus'] <= 20 and out[db]['Re_tau'] >= 390]
    unres_dep = [u['departure'] for u in unresolved]
    own = [(db, h) for db, h in pairs if h['stress_residual_over_weighted_removal'] is not None]
    borrowed = sorted({db for db, h in pairs if h['stress_residual_over_weighted_removal'] is None}, key=ORDER.index)
    schemed = [(db, h) for db, h in pairs if h['scheme'] is not None]
    passing = [dict(database=db, y_plus=h['y_plus'], departure_signed=h['departure_signed'], scheme_spread=h['scheme']['spread'])
               for db, h in schemed if h['exceeds_residuals_and_scheme_spread']]
    scheme_summary = {}
    for db in ('K180', 'K395'):
        hs = out[db]['heights']
        scheme_summary[db] = dict(
            heights=near, spread=[h['scheme']['spread'] for h in hs],
            departures_signed={lab: [h['scheme']['departures_signed'][lab] for h in hs] for lab in hs[0]['scheme']['departures_signed']},
            primary_departure_signed=[h['departure_signed'] for h in hs],
            spread_at_least_departure=sum(h['scheme']['spread_at_least_departure'] for h in hs),
            largest_spread=max(h['scheme']['spread'] for h in hs),
            measured_over_expression_other_sets=[min(min(s['measured_over_expression']) for s in by_re[int(out[db]['Re_tau'])] if not s['primary']),
                                                 max(max(s['measured_over_expression']) for s in by_re[int(out[db]['Re_tau'])] if not s['primary'])])
    summary = dict(pairs=len(pairs), resolved=len(pairs) - len(unresolved), unresolved=unresolved,
                   largest_residual_5_30=max(rec['range_5_30'][1] for _, rec in rows),
                   largest_published_minus_sum_kawamura=max(out[f'K{r}']['published_residual_minus_sum_of_terms'] for r in (180, 395, 640)),
                   largest_published_minus_sum_hoyas=max(out[f'H{r}']['published_residual_minus_sum_of_terms'] for r in (500, 1000, 2000, 5000)),
                   departure_10_20_re_tau_ge_395=[min(dep_10_20), max(dep_10_20)],
                   measured_over_expression_10_20_re_tau_ge_395=[min(ratio_10_20), max(ratio_10_20)],
                   unresolved_departure_range=[min(unres_dep), max(unres_dep)] if unres_dep else None,
                   unresolved_heights=sorted({u['y_plus'] for u in unresolved}),
                   residual_10_20_re_tau_ge_395_max=max(h['residual_over_removal'] for db, h in pairs
                                                        if 10 <= h['y_plus'] <= 20 and out[db]['Re_tau'] >= 390))
    summary.update(
        what_the_count_is='database-height pairs (nine databases, five heights) whose departure |c_x/s_x2 - 1| is larger '
                          'than the residual of the <u theta> budget over its removal at that height; one inequality on one '
                          'budget, not a test that the departure belongs to the flow',
        exceeds_scalar_residual=len(pairs) - len(unresolved),
        own_velocity_budget_databases=[db for db in ORDER if db in OWN_STRESS],
        own_velocity_budget_pairs=len(own),
        exceeds_both_residuals=sum(bool(h['exceeds_both_residuals']) for _, h in own),
        not_exceeding_both_residuals=[dict(database=db, y_plus=h['y_plus']) for db, h in own if not h['exceeds_both_residuals']],
        exceeds_both_residuals_linear=sum(bool(h['exceeds_both_residuals_linear']) for _, h in own),
        stress_change_definition='each residual is taken as the finite change of the ratio R = c_x/s_x2 it causes when assigned '
                                 'to the removal: the <u theta> imbalance to the measured removal, rho_s R (exact, the rate '
                                 'is linear in the removal); the <uu> imbalance to the dissipation, R/(1 + W rho_u) - R with '
                                 'W = (1 + 1/Pr)/2 (the larger of the two assignments, W > 1); exceeds_both_residuals_linear '
                                 'uses the first-order part |rho_u| W R instead',
        stress_change_finite_over_linear_range=[min(abs(h['stress_residual_on_ratio_change']) / h['stress_residual_on_ratio_linear'] for _, h in own),
                                                max(abs(h['stress_residual_on_ratio_change']) / h['stress_residual_on_ratio_linear'] for _, h in own)],
        stress_change_example_kasagi_y30=[dict(finite=h['stress_residual_on_ratio_change'], linear=h['stress_residual_on_ratio_linear'],
                                               stress_residual_over_weighted_removal=h['stress_residual_over_weighted_removal'])
                                          for db, h in own if db == 'Kasagi150' and h['y_plus'] == 30][0],
        borrowed_velocity_budget_databases=borrowed,
        borrowed_velocity_budget_pairs=sum(1 for db, h in pairs if db in borrowed),
        stress_residual_over_weighted_removal_max=max(abs(h['stress_residual_over_weighted_removal']) for _, h in own),
        stress_residual_over_weighted_removal_max_by_database={db: max(abs(h['stress_residual_over_weighted_removal']) for d2, h in own if d2 == db)
                                                               for db in ORDER if db in OWN_STRESS},
        scheme=scheme_summary,
        scheme_pairs=len(schemed),
        scheme_spread_at_least_departure=sum(h['scheme']['spread_at_least_departure'] for _, h in schemed),
        exceeds_residuals_and_scheme_spread=passing,
        interpretation=(f'the measured-over-expression agreement is an envelope over databases and heights; an individual '
                        f'departure is not interpreted: where three Kawamura data sets of one flow can be compared, their spread '
                        f'is at least the departure of the primary set in {sum(h["scheme"]["spread_at_least_departure"] for _, h in schemed)} '
                        f'of {len(schemed)} pairs, and {len(borrowed)} of the {len(ORDER)} databases borrow the velocity budgets'))
    out_json = dict(definition=__doc__, heights=near, databases=out, scheme_sets=sets, summary=summary)
    (RES / 'database_budget_closure.json').write_text(json.dumps(out_json, indent=1) + '\n')
    pc = lambda v, nd=2: '--' if v is None else f'{100 * v:+.{nd}f}'
    L = ['# Closure of the budgets of the nine databases, and the precision of a departure from the expression', '',
         'Written by `python3 -I src/database_budget_closure.py --parse` (third-party tables) and '
         '`python3 src/database_budget_closure.py`. Residual over removal = |sum of all terms of the <u theta> budget| / '
         '|pressure terms + dissipation|; departure = c_x / rate from the <uu> budget - 1 (kasagi_database.json), signed. '
         '"Exceeds" below means only that the departure is larger than the <u theta>-budget residual at its height; '
         'it does not make the departure a property of the flow (sections 2 and 3 of the definition).', '',
         '## 1. Residual of the <u theta> budget and the departure at the five heights of Table II', '',
         '| Database | Re_tau | velocity budgets | residual 5<=y+<=30 (%) | max 5<=y+<=60 (%) | ' +
         ' | '.join(f'y+={p}: departure / residual (%)' for p in near) + ' |',
         '|---|---|---|---|---|' + '---|' * len(near)]
    for db, rec in rows:
        r0, r1 = rec['range_5_30']
        vb = 'own' if rec['velocity_budget'] == 'own' else 'borrowed'
        L.append(f"| {db} | {rec['Re_tau']:.0f} | {vb} | {100 * r0:.2f}-{100 * r1:.2f} | {100 * rec['range_5_60'][1]:.2f} | " +
                 ' | '.join(f"{100 * h['departure_signed']:+.1f} / {100 * h['residual_over_removal']:.2f}"
                            f"{'' if h['resolved'] else ' (within the residual)'}" for h in rec['heights']) + ' |')
    L += ['', f"Departure larger than the <u theta>-budget residual at its height: {summary['exceeds_scalar_residual']} of "
              f"{summary['pairs']} database-height pairs; within it: " +
          (', '.join(f"{u['database']} at y+ = {u['y_plus']}" for u in unresolved) or 'none') + '.',
          f"Published residual columns against the sum of the published terms: at most {summary['largest_published_minus_sum_kawamura']:.1e} "
          f"(Kawamura et al., <u theta>) and {summary['largest_published_minus_sum_hoyas']:.1e} (Hoyas group), in wall units.", '',
          '## 2. The same comparison on the denominator of the departure (per cent of the expression rate)', '',
          'Columns at each height: signed departure; <u theta> residual as the change of the ratio, rho_s c_x/s_x2 (exact); '
          '<uu> residual as the finite change of the ratio when it is assigned to the dissipation, R/(1 + W rho_u) - R with '
          'R = c_x/s_x2 and W = (1 + 1/Pr)/2, signed (own velocity budgets only; its linear part |rho_u| W R is in the JSON).', '',
          '| Database | ' + ' | '.join(f'y+={p}' for p in near) + ' |', '|---|' + '---|' * len(near)]
    for db, rec in rows:
        cells = []
        for h in rec['heights']:
            st = '--' if h['stress_residual_on_ratio_change'] is None else pc(h['stress_residual_on_ratio_change'])
            mark = '' if h['exceeds_both_residuals'] is None else (' (exceeds both)' if h['exceeds_both_residuals'] else ' (within)')
            cells.append(f"{pc(h['departure_signed'], 1)} / {pc(h['scalar_residual_on_ratio'])} / {st}{mark}")
        L.append(f'| {db} | ' + ' | '.join(cells) + ' |')
    L += ['', f"Own velocity budgets ({', '.join(summary['own_velocity_budget_databases'])}): the departure exceeds both "
              f"residuals in {summary['exceeds_both_residuals']} of {summary['own_velocity_budget_pairs']} pairs with the finite change "
          f"({summary['exceeds_both_residuals_linear']} with its linear part); the <uu> "
              f"residual is at most {100 * summary['stress_residual_over_weighted_removal_max']:.2f}% of the weighted stress removal. "
              f"Borrowed velocity budgets (Lee & Moser 2015): {', '.join(summary['borrowed_velocity_budget_databases'])} "
              f"({summary['borrowed_velocity_budget_pairs']} pairs), whose stress side cannot be checked against the same flow.", '',
          '## 3. The same flow from three Kawamura data sets (signed departure, per cent; fourth-order D is the primary set)', '',
          '| Re_tau | data set | ' + ' | '.join(f'y+={p}' for p in near) + ' | <u theta> residual 5<=y+<=30 (%) |',
          '|---|---|' + '---|' * len(near) + '---|']
    for s in sets:
        r0, r1 = s['scalar_residual_range_5_30']
        L.append(f"| {s['re']} | {s['label']} | " + ' | '.join(f"{100 * h['departure_signed']:+.2f}" for h in s['heights']) +
                 f' | {100 * r0:.2f}-{100 * r1:.2f} |')
    for db in ('K180', 'K395'):
        sc = scheme_summary[db]
        L.append(f"| {db[1:]} | spread (largest - smallest) | " + ' | '.join(f'{100 * v:.2f}' for v in sc['spread']) + ' | |')
    L += ['', f"Spread of the three data sets at least as large as the primary departure: {summary['scheme_spread_at_least_departure']} "
              f"of {summary['scheme_pairs']} pairs (Kawamura 180: {scheme_summary['K180']['spread_at_least_departure']} of 5; "
              f"395: {scheme_summary['K395']['spread_at_least_departure']} of 5). Pairs exceeding both residuals and the scheme spread: " +
          (', '.join(f"{p['database']} at y+ = {p['y_plus']} ({100 * p['departure_signed']:+.1f}% against a spread of {100 * p['scheme_spread']:.1f}%)"
                     for p in passing) or 'none') + '.',
          f"Measured over expression in the two other data sets: {scheme_summary['K180']['measured_over_expression_other_sets'][0]:.2f}-"
          f"{scheme_summary['K180']['measured_over_expression_other_sets'][1]:.2f} (180), "
          f"{scheme_summary['K395']['measured_over_expression_other_sets'][0]:.2f}-{scheme_summary['K395']['measured_over_expression_other_sets'][1]:.2f} (395).", '',
          'Reading: ' + summary['interpretation'] + '.']
    (RES / 'database_budget_closure.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    parse() if '--parse' in sys.argv else main()
