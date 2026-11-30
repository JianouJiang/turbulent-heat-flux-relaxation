"""Signs, extrema, rankings and recounts behind statements of the paper, from the moments and the results files with
the definitions of the analyses (nothing typed in).

    python3 src/sign_and_ranking_checks.py            -> results/sign_and_ranking_checks.json

1. bulk_signs. For every bulk-heated case (prescribed profiles m = 1-8 and the free-mean volumetric source) of every
   run of Table I: the band rate ratio of the streamwise flux measured on the force-form removal, R(D), and with the
   force-form imbalance counted as removal, R(A - N) (`response_profiles.signed_rate_ratios`, the conventional rate
   of the run's uniform-heat-flux scalar F1_A, `conventional_rate.bounded`); and their sampling uncertainty from
   DRAWS resamplings of the run's blocks (`channel_moments.block_weights`, seed SEED, the draws of
   prediction_scores.py), one set of block weights per draw for the case and its conventional reference together,
   with the 2.5-97.5 percentile interval of each ratio and the half-width of the interval of R(D) (for the two scored
   runs it must equal prediction_scores_<run>.json:rate_bootstrap_x, asserted). The sign of R - 1 of a case is called
   resolved when the percentile interval of R(D) excludes one (sampling) and R(A - N) - 1 has the same sign as
   R(D) - 1 (budget); otherwise the reason is written ('sampling', 'budget' or both). R1-R6 are six realizations;
   each is resampled on its own blocks.
2. local_extrema. The local ratio Re r_c / r0 of the streamwise flux at the heights of the lower-wall band
   5 <= y+ <= 60 that the gap mask keeps (`response_profiles.case_profile`, local_ratio_shown_x), for every modulated
   case of every run of Table I, recomputed here; for the runs whose values response_profiles.json and
   long_run_profiles_<run>.json store, the recomputation must equal the stored values (asserted; the extremum of
   m = 1-2 over those runs alone is given too). Extrema by family (m = 1-2, source, all profiles, heated
   wall) over every run, with the case where each occurs, and one cell of the half-size box (small_box, m = 1,
   kh = 2, y+ = 9.45061).
3. slow_supply. The phase of the slow pressure of the streamwise flux relative to -q_x at kh = 2, Re_tau = 180, for
   all eight prescribed profiles and the heated wall, at the retained heights of Fig. 4 (response_profiles.npz
   kh2__<case>__shown_x__all, the mask in all six realizations; y+ >= 1 as Fig. 4 draws), with the extremes over the
   six realizations (removal_relaxation.npz <case>__phase_slow_x__min/max): the heights at which every profile
   supplies streamwise flux in every realization (beyond +90 degrees), the lowest height from which every profile
   removes it at every retained height up to the top of the band, and the heated wall.
4. fig7_selection. The short-wave sample of Fig. 10(a) and of its macros (src/numbers/numbers_fig07.py: RUNS, SHORT,
   lam): the cases of the two runs with lambda+ <= SHORT, joined by run and scalar between the quadratic form
   (quadratic_form.json) and the two-constant closure (prediction_scores_<run>.json), the key sets asserted equal;
   the extrema of both amplitude ratios on the joined sample; the other runs of Table I with cases at the same
   wavelengths; and a control on the wavenumber sweep of R6 (all its modulated cases): the quadratic form fitted to
   that run's own uniform-heat-flux scalar (`quadratic_form.basis`, the fit of quadratic_form.py) and the
   two-constant closure (`predictions.ConstantCalibration`, `closure_classes.rel_solve`, as the recorded predictions
   solve it), each given the case's DNS mean temperature, scored on the streamwise band amplitude over the DNS.
5. ranking. Over the rows of the recorded ranking statement (both components of every modulated case with
   kh >= 0.25; prediction_scores_<run>.json, the five closures of prediction_scores.APRIORI): the rows where the
   closure with the conventional rate profiles (REL-CONV) does not have the smallest error, and on those rows the
   pairwise comparison of the two-constant closure (REL-CONST) with REL-CONV and the closure with the smallest error
   of the five; for the run at 180, the first 36 h/u_tau and all 72 h/u_tau at 395. The loss counts must equal those
   of the statements scored as worded (prediction_statements_<run>.json, closures_smallest_of_five; asserted).
6. unweighted_nine. The measured streamwise rate over the removal rate of <uu> itself, without the Prandtl factor,
   c_x / r_uu with r_uu = s_d/W + 2 s_p = (eps_11 - phi_11)/eps and W = (1 + 1/Pr)/2 (the definitions of
   stress_budget_similarity.py: s_d = W eps_11/eps, s_p = -phi_11/(2 eps)), from the component tables of
   kasagi_database.json for all nine databases at y+ = 5, 10, 15, 20, 30; the eight databases of
   stress_budget_similarity.json must reproduce its summary.rate_over_removal_rate_of_uu_itself (asserted).
7. budget_pairs. The comparison of database_budget_closure.json behind '18 of 20': for each database with its own
   velocity budgets and each of the five heights, the departure |c_x/s_x2 - 1| against the sum of the magnitudes of
   the two finite changes of the ratio R = c_x/s_x2 when the residual of the <u theta> budget (|rho_s| R) and that of
   the <uu> budget (R/(1 + W rho_u) - R) are counted as removal (database_budget_closure.json; recount asserted
   equal).
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent / 'numbers')]
import channel_moments as C  # noqa: E402
from response_profiles import case_profile, signed_rate_ratios  # noqa: E402
from conventional_rate import bounded  # noqa: E402

DRAWS, SEED = 60, 20261123
OUT = C.OUT / 'sign_and_ranking_checks.json'
TABLE_I = (  # (Table I row, run directories)
    ('R1--R6', [f'realization_{s - 707100}' for s in C.SEEDS]),
    ('R7, double precision', ['realization_7_double']),
    ('R1, dense wall set', ['wall_twelve_wavenumbers']),
    ('R1, long waves', ['long_waves']),
    ('R1, refined grid', ['wall_twelve_wavenumbers_fine_grid']),
    ('R6, wavenumber sweep', ['wavenumber_sweep']),
    ('new, half-size box', ['small_box']),
    ('new, second Re_tau', ['re_tau_395']),
)
REALIZATION = {f'realization_{s - 707100}': f'R{s - 707100}' for s in C.SEEDS}


def J(name):
    return json.loads((C.OUT / name).read_text())


def family(n):
    if n.startswith('wall'):
        return 'wall'
    if n.startswith('src'):
        return 'source'
    return 'm' + n[3]                                   # dev1 ... dev8, dev1_k0p5 ...


def lam(k, re):
    return 2 * math.pi * re / k


# ---------------------------------------------------------------------------------------------------------------
# 1. signs of R - 1
# ---------------------------------------------------------------------------------------------------------------
def signed_x(run, cs, n):
    conv = bounded(run, cs['F1_A'], 0)
    r_d, r_an, change, e, D = signed_rate_ratios(run, cs[n], 0, conv)
    w = run.band(); idx = w > 0
    return r_d, r_an, change, float(C.norm(w[idx], e[idx]) / C.norm(w[idx], D[idx]))


def bulk_signs():
    rows, hw_check = [], {}
    for label, dirs in TABLE_I:
        for d in dirs:
            run = C.Run(C.RUNS / d)
            cs = run.cases()
            names = sorted(n for n, f in cs.items() if f['k'] > 0 and family(n) != 'wall')
            if not names:
                continue
            keys = names + ['F1_A']
            meas = {n: signed_x(run, cs, n) for n in names}
            rng = np.random.default_rng(SEED)
            draws = {n: [] for n in names}
            for _ in range(DRAWS):
                cb = run.cases(C.block_weights(run, rng), keys=keys)
                for n in names:
                    r_d, r_an, _, _ = signed_x(run, cb, n)
                    draws[n].append((r_d, r_an))
            for n in names:
                r_d, r_an, change, res = meas[n]
                v = np.array(draws[n])
                lo, hi = np.nanpercentile(v[:, 0], [2.5, 97.5])
                lo2, hi2 = np.nanpercentile(v[:, 1], [2.5, 97.5])
                samp = bool(lo > 1.0 or hi < 1.0)
                budget = bool(np.sign(r_d - 1.0) == np.sign(r_an - 1.0))
                reason = [] if (samp and budget) else (['sampling'] if not samp else []) + (['budget'] if not budget else [])
                rows.append(dict(row=label, run=d, realization=REALIZATION.get(d), case=n, family=family(n),
                                 kh=float(cs[n]['k']), Re_tau=run.re, lambda_plus=lam(cs[n]['k'], run.re), nblock=run.nblock,
                                 R=r_d, R_residual_as_removal=r_an, change=change, residual_force_over_removal=res,
                                 interval=[float(lo), float(hi)], half_width=float(0.5 * (hi - lo)),
                                 interval_residual_as_removal=[float(lo2), float(hi2)],
                                 sampling_resolved=samp, same_sign_residual_as_removal=budget,
                                 resolved=bool(samp and budget), reason=reason))
            if d in ('long_waves', 're_tau_395'):
                b = J(f'prediction_scores_{d}.json')['cases']
                hw_check[d] = max(abs(r['half_width'] - b[r['case']]['rate_bootstrap_x']) for r in rows if r['run'] == d)
                assert hw_check[d] < 1e-12, (d, hw_check[d])
                assert all(abs(r['R'] - b[r['case']]['rate_over_conventional_x']) < 1e-12 for r in rows if r['run'] == d)
    dep = lambda r: abs(r['R'] - 1.0)                       # noqa: E731
    unres = [r for r in rows if not r['resolved']]
    res = [r for r in rows if r['resolved']]
    headline = [r for r in rows if r['run'] not in ('realization_7_double', 'small_box')]   # the population of nClBulkPct
    summary = dict(
        n_cases=len(rows), n_resolved=len(res), n_unresolved=len(unres),
        unresolved=[dict(run=r['run'], realization=r['realization'], case=r['case'], kh=r['kh'], Re_tau=r['Re_tau'], R=r['R'],
                         R_residual_as_removal=r['R_residual_as_removal'], interval=r['interval'], reason=r['reason'],
                         residual_force_over_removal=r['residual_force_over_removal']) for r in unres],
        largest_unresolved_departure=max(map(dep, unres)) if unres else None,
        smallest_resolved_departure=min(map(dep, res)) if res else None,
        largest_departure=max(map(dep, rows)),
        largest_departure_headline_population=max(map(dep, headline)),
        n_headline_population=len(headline),
        largest_departure_other_runs=max(dep(r) for r in rows if r not in headline),
        change_range=[min(r['change'] for r in rows), max(r['change'] for r in rows)],
        every_change_positive=all(r['change'] > 0 for r in rows),
        residual_range=[min(r['residual_force_over_removal'] for r in rows), max(r['residual_force_over_removal'] for r in rows)],
        half_width_range=[min(r['half_width'] for r in rows), max(r['half_width'] for r in rows)],
        by_run={d: dict(n=sum(r['run'] == d for r in rows), resolved=sum(r['resolved'] for r in rows if r['run'] == d),
                        residual_range=[min(r['residual_force_over_removal'] for r in rows if r['run'] == d),
                                        max(r['residual_force_over_removal'] for r in rows if r['run'] == d)],
                        half_width_range=[min(r['half_width'] for r in rows if r['run'] == d), max(r['half_width'] for r in rows if r['run'] == d)],
                        departure_max=max(dep(r) for r in rows if r['run'] == d),
                        change_range=[min(r['change'] for r in rows if r['run'] == d), max(r['change'] for r in rows if r['run'] == d)])
                for d in dict.fromkeys(r['run'] for r in rows)},
        half_width_check_against_prediction_scores=hw_check)
    return dict(draws=DRAWS, seed=SEED, percentiles=[2.5, 97.5], cases=rows, summary=summary)


# ---------------------------------------------------------------------------------------------------------------
# 2. local extrema over every run of Table I
# ---------------------------------------------------------------------------------------------------------------
def local_extrema():
    profiles = J('response_profiles.json')
    bx = {d: J(f'long_run_profiles_{d}.json')['cases'] for d in ('long_waves', 're_tau_395')}
    rows, stored_diff = [], 0.0
    cell = None
    for label, dirs in TABLE_I:
        for d in dirs:
            run = C.Run(C.RUNS / d); cs = run.cases()
            for n in sorted(x for x, f in cs.items() if f['k'] > 0):
                s, a = case_profile(run, cs, n)
                shown = s['local_ratio_shown_x']
                ref = None                                   # the value stored by response_profiles or long_run_profiles, if any
                if d in REALIZATION and n in profiles['kh2']:
                    ref = profiles['kh2'][n]['per_realization'][REALIZATION[d]]['local_ratio_shown_x']
                elif d in profiles['wavenumber'] and n in profiles['wavenumber'][d]:
                    ref = profiles['wavenumber'][d][n]['local_ratio_shown_x']
                elif d in bx and n in bx[d]:
                    ref = bx[d][n]['local_ratio_shown_x']
                if ref is not None and shown is not None:
                    stored_diff = max(stored_diff, abs(ref[0] - shown[0]), abs(ref[1] - shown[1]))
                rows.append(dict(row=label, run=d, realization=REALIZATION.get(d), case=n, family=family(n), kh=float(cs[n]['k']),
                                 Re_tau=run.re, shown=shown, unmasked=s['local_ratio_unmasked_x'], band_ratio=s['band_ratio_x'],
                                 in_profile_selection=ref is not None))
                if d == 'small_box' and n == 'dev1_k2':
                    m = run.lower; yp = run.yp[m]
                    j = int(np.argmin(np.abs(yp - 9.45061)))
                    q = np.abs(cs[n]['q'][0][m]); band = (yp >= 5) & (yp <= 60)
                    cell = dict(run=d, case=n, y_plus=float(yp[j]), local_ratio=float(a['local_ratio_x'][j]),
                                shown=bool(a['shown_x'][j]), abs_q_over_band_max=float(q[j] / q[band].max()),
                                band_ratio=s['band_ratio_x'], equals_run_maximum=bool(abs(a['local_ratio_x'][j] - shown[1]) < 1e-12))
    assert stored_diff < 1e-12, stored_diff

    def ext(pred, which):
        v = [r for r in rows if pred(r) and r['shown'] is not None]
        r = min(v, key=lambda t: t['shown'][0]) if which == 'min' else max(v, key=lambda t: t['shown'][1])
        return dict(value=r['shown'][0] if which == 'min' else r['shown'][1], run=r['run'], realization=r['realization'],
                    case=r['case'], kh=r['kh'], Re_tau=r['Re_tau'], n_cases=len(v), runs=sorted({t['run'] for t in v}))
    pops = {'m12_every_run': lambda r: r['family'] in ('m1', 'm2'),
            'm12_profile_selection': lambda r: r['family'] in ('m1', 'm2') and r['in_profile_selection'],
            'source_every_run': lambda r: r['family'] == 'source',
            'profiles_every_run': lambda r: r['family'].startswith('m'),
            'wall_every_run': lambda r: r['family'] == 'wall'}
    return dict(cases=rows, half_box_cell=cell, recomputed_equals_stored=stored_diff,
                extrema={p: dict(min=ext(f, 'min'), max=ext(f, 'max')) for p, f in pops.items()},
                runs_with_m12=sorted({r['row'] for r in rows if r['family'] in ('m1', 'm2')}),
                runs_with_source=sorted({r['row'] for r in rows if r['family'] == 'source'}))


# ---------------------------------------------------------------------------------------------------------------
# 3. slow pressure next to the wall, all eight profiles
# ---------------------------------------------------------------------------------------------------------------
def slow_supply():
    removal = np.load(C.OUT / 'removal_relaxation.npz'); pr = np.load(C.OUT / 'response_profiles.npz')
    yp = removal['y_plus']; assert np.allclose(yp, pr['kh2__y_plus'])
    top = 60.5
    prof = [f'dev{m}' for m in range(1, 9)]
    keep = {c: pr[f'kh2__{c}__shown_x__all'].astype(bool) & (yp >= 1.0) & (yp <= top) for c in prof + ['wall_dev']}
    lo = {c: removal[f'{c}__phase_slow_x__min'] for c in prof + ['wall_dev']}
    hi = {c: removal[f'{c}__phase_slow_x__max'] for c in prof + ['wall_dev']}
    supply = {c: keep[c] & (lo[c] > 90.0) for c in prof}                    # every realization beyond +90
    remove = {c: keep[c] & (lo[c] > -90.0) & (hi[c] < 90.0) for c in prof + ['wall_dev']}
    common_keep = np.all([keep[c] for c in prof], axis=0)
    common_supply = np.all([supply[c] | ~keep[c] for c in prof], axis=0) & common_keep
    j_sup = np.where(common_supply)[0]
    assert list(j_sup) == list(range(j_sup[0], j_sup[-1] + 1)), 'supply heights not contiguous'
    # lowest height from which every profile removes at every retained height up to the top of the band
    all_remove = np.all([remove[c] | ~keep[c] for c in prof], axis=0) & common_keep
    j_from = None
    for j in range(len(yp)):
        if yp[j] > top:
            break
        if all(all_remove[jj] or not common_keep[jj] for jj in range(j, len(yp)) if yp[jj] <= top) and all_remove[j]:
            j_from = j
            break
    between = [int(j) for j in range(j_sup[-1] + 1, j_from)]
    straddle = {float(yp[j]): {c: ('supplies' if lo[c][j] > 90 else 'removes' if hi[c][j] < 90 else 'straddles') for c in prof} for j in between}
    lowest_retained = {c: float(yp[np.where(keep[c])[0].min()]) for c in prof}
    below_common = {c: [float(yp[j]) for j in np.where(supply[c])[0] if j < j_sup[0]] for c in prof}
    wall_keep = keep['wall_dev']
    return dict(height_range=[1.0, top], realizations=6,
                supply_common_heights=[float(yp[j]) for j in j_sup],
                supply_phase_range_deg=[float(min(lo[c][j] for c in prof for j in j_sup)), float(max(hi[c][j] for c in prof for j in j_sup))],
                supply_at_lower_retained_heights=below_common, lowest_retained_height=lowest_retained,
                transition_heights=straddle,
                remove_from_height=float(yp[j_from]),
                remove_phase_range_at_that_height_deg=[float(min(lo[c][j_from] for c in prof)), float(max(hi[c][j_from] for c in prof))],
                remove_phase_range_from_there_deg=[float(min(lo[c][(yp >= yp[j_from]) & keep[c]].min() for c in prof)),
                                                   float(max(hi[c][(yp >= yp[j_from]) & keep[c]].max() for c in prof))],
                retained_heights_from_there=int(np.sum(common_keep & (yp >= yp[j_from]))),
                wall_removes_at_every_retained_height=bool(np.all(remove['wall_dev'][wall_keep])),
                wall_phase_range_deg=[float(lo['wall_dev'][wall_keep].min()), float(hi['wall_dev'][wall_keep].max())],
                drawn_profiles_macro_heights=[float(x) for x in (2.2096050, 3.3960071)])


# ---------------------------------------------------------------------------------------------------------------
# 4. the sample of Fig. 10(a) and the R6 control
# ---------------------------------------------------------------------------------------------------------------
def fig7_selection():
    import numbers_fig07 as F7
    quadform = J('quadratic_form.json')
    bs = {tag: J(f'prediction_scores_{tag}.json')['cases'] for tag, _ in F7.RUNS}
    joined, keysets = [], {}
    for tag, re_ in F7.RUNS:
        qa = {n for n, c in quadform['runs'][tag]['cases'].items() if F7.lam(c['kh'], re_) <= F7.SHORT}
        qb = {n for n, c in bs[tag].items() if F7.lam(c['kh'], re_) <= F7.SHORT}
        assert qa == qb, (tag, qa ^ qb)
        keysets[tag] = sorted(qa)
        for n in sorted(qa):
            ca, cb = quadform['runs'][tag]['cases'][n], bs[tag][n]
            assert abs(ca['kh'] - cb['kh']) < 1e-12
            assert abs(ca['rel_const_amplitude_x'] - cb['REL-CONST|amplitude_x']) < 1e-12
            joined.append(dict(run=tag, case=n, kh=ca['kh'], lambda_plus=F7.lam(ca['kh'], re_), quad=ca['amp_x'], rel_const=cb['REL-CONST|amplitude_x']))
    rng = lambda k: [min(r[k] for r in joined), max(r[k] for r in joined)]   # noqa: E731
    # other runs of Table I with cases at the same wavelengths (not in the sample)
    lo_l, hi_l = rng('lambda_plus')
    others = []
    for label, dirs in TABLE_I:
        for d in dirs:
            if d in dict(F7.RUNS):
                continue
            meta = json.loads((C.RUNS / d / 'result.json').read_text())
            re_ = float(meta.get('Re_tau', 180.0))
            ks = sorted({float(s['kf']) for s in meta['specs'] if float(s['kf']) > 0})
            inside = [k for k in ks if lo_l - 1e-6 <= lam(k, re_) <= hi_l + 1e-6]
            if inside:
                others.append(dict(row=label, run=d, kh_inside=inside))
    # R6 control: the quadratic form and the two-constant closure on the wavenumber sweep, both given the DNS mean temperature
    from quadratic_form import basis
    from closure_classes import Calibration, rel_solve
    from predictions import ConstantCalibration, inputs
    run = C.Run(C.RUNS / 'wavenumber_sweep'); cs = run.cases()
    fu = cs['F1_A']; eps, eps_source = C.epsilon_of(run, fu)
    w = run.band(); idx = w > 0; ww = w[idx]
    ax, ay = basis(run, fu, eps)
    coef = (C.inner(ww, ax[idx], fu['q'][0][idx]) + C.inner(ww, ay[idx], fu['q'][1][idx])) / (C.inner(ww, ax[idx], ax[idx]) + C.inner(ww, ay[idx], ay[idx]))
    cal = Calibration(run, fu); const = ConstantCalibration(cal, fu['R'], eps)
    r6 = {}
    for n in sorted(x for x, f in cs.items() if f['k'] > 0):
        f = cs[n]
        bx, _ = basis(run, f, eps)
        qx, _ = rel_solve(run, inputs(f), const)
        m = f['q'][0]
        r6[n] = dict(kh=float(f['k']), lambda_plus=lam(f['k'], run.re), quad=float(C.norm(ww, coef * bx[idx]) / C.norm(ww, m[idx])),
                     rel_const=float(C.norm(ww, qx[idx]) / C.norm(ww, m[idx])), quad_error=C.rel(ww, coef * bx[idx], m[idx]),
                     rel_const_error=C.rel(ww, qx[idx], m[idx]))
    return dict(selection=dict(runs=[t for t, _ in F7.RUNS], short_lambda_plus_max=F7.SHORT, keys=keysets,
                               n_by_run={t: len(v) for t, v in keysets.items()}, n=len(joined)),
                joined=joined, quad_range=rng('quad'), rel_const_range=rng('rel_const'), lambda_plus_range=[lo_l, hi_l],
                other_runs_at_these_wavelengths=others,
                r6_sweep=dict(run='wavenumber_sweep', coefficient=float(coef), dissipation_source=eps_source, cases=r6,
                              in_selection=False))


# ---------------------------------------------------------------------------------------------------------------
# 5. the five-closure ranking
# ---------------------------------------------------------------------------------------------------------------
def ranking():
    from prediction_scores import APRIORI
    out = {}
    for tag in ('long_waves', 're_tau_395_blocks_1_16', 're_tau_395'):
        rows = J(f'prediction_scores_{tag}.json')['cases']
        el = [(n, c) for n in sorted(rows) if rows[n]['kh'] >= 0.25 for c in 'xy']
        losses = []
        for n, c in el:
            err = {m: rows[n][f'{m}|error_{c}'] for m in APRIORI}
            best = min(APRIORI, key=lambda m: err[m])
            if best != 'REL-CONV':
                losses.append(dict(case=n, component=c, kh=rows[n]['kh'], best=best, errors=err,
                                   rel_const_below_rel_conv=bool(err['REL-CONST'] < err['REL-CONV'])))
        lit = [x for x in J(f'prediction_statements_{tag}.json')['checks'] if x['key'] == 'closures_smallest_of_five']
        assert len(lit) == 1 and lit[0]['n'] == len(el) and len(lit[0]['misses']) == len(losses), (tag, lit[0]['n'], len(el), len(lit[0]['misses']), len(losses))
        assert sorted((m[0], m[1], m[2]) for m in lit[0]['misses']) == sorted((r['case'], r['component'], r['best']) for r in losses)
        winners = {}
        for r in losses:
            winners[r['best']] = winners.get(r['best'], 0) + 1
        out[tag] = dict(rows=len(el), losses=len(losses), rel_const_closer_than_rel_conv=sum(r['rel_const_below_rel_conv'] for r in losses),
                        five_way_winners=winners, not_rel_const=[r for r in losses if r['best'] != 'REL-CONST'],
                        literal_losses=len(lit[0]['misses']))
    return out


# ---------------------------------------------------------------------------------------------------------------
# 6. the unweighted ratio over nine databases; 7. the budget pairs of database_budget_closure.json
# ---------------------------------------------------------------------------------------------------------------
def unweighted_nine():
    kasagi_db, similarity = J('kasagi_database.json'), J('stress_budget_similarity.json')
    t, near, pts = kasagi_db['tables'], kasagi_db['near'], kasagi_db['points']
    W = 0.5 * (1 + 1 / C.PR)
    vals = []
    for db in t['c_x']:
        for p in near:
            j = pts.index(p)
            cx, sd, sp = t['c_x'][db][j], t['s_d'][db][j], t['s_p'][db][j]
            vals.append(dict(database=db, y_plus=p, ratio=cx / (sd / W + 2 * sp)))
    eight = [v['ratio'] for v in vals if v['database'] != 'Kasagi150']
    ref8 = similarity['summary']['rate_over_removal_rate_of_uu_itself']
    assert abs(min(eight) - ref8[0]) < 1e-12 and abs(max(eight) - ref8[1]) < 1e-12, (min(eight), max(eight), ref8)
    lo, hi = min(vals, key=lambda v: v['ratio']), max(vals, key=lambda v: v['ratio'])
    return dict(W=W, n=len(vals), databases=len(t['c_x']), heights=near, min=lo, max=hi,
                eight_databases=[min(eight), max(eight)], kasagi=[v for v in vals if v['database'] == 'Kasagi150'])


def budget_pairs():
    budgets = J('database_budget_closure.json')
    rows = []
    for db, d in budgets['databases'].items():
        for h in d.get('heights', []):
            if h.get('exceeds_both_residuals') is None:
                continue
            scal = abs(h['scalar_residual_signed']) * h['measured_over_expression']      # |rho_s| R, exact (database_budget_closure.py, item 3)
            assert abs(scal - abs(h['scalar_residual_on_ratio'])) < 1e-15
            stress = abs(h['stress_residual_on_ratio_change'])                          # |R/(1 + W rho_u) - R|
            dep = abs(h['measured_over_expression'] - 1)
            assert abs(dep - h['departure']) < 1e-15
            rows.append(dict(database=db, y_plus=h['y_plus'], ratio=h['measured_over_expression'], departure=dep, scalar_change=scal,
                             stress_change=stress, exceeds=bool(dep > scal + stress), recorded=bool(h['exceeds_both_residuals'])))
    assert all(r['exceeds'] == r['recorded'] for r in rows), [r for r in rows if r['exceeds'] != r['recorded']]
    s = budgets['summary']
    assert len(rows) == s['own_velocity_budget_pairs'] and sum(r['exceeds'] for r in rows) == s['exceeds_both_residuals']
    return dict(n=len(rows), exceeds=sum(r['exceeds'] for r in rows), databases=sorted({r['database'] for r in rows}),
                not_exceeding=[r for r in rows if not r['exceeds']], rows=rows)


def main():
    out = dict(definition=__doc__)
    out['unweighted_nine'] = unweighted_nine()
    out['budget_pairs'] = budget_pairs()
    out['ranking'] = ranking()
    out['slow_supply'] = slow_supply()
    out['fig7_selection'] = fig7_selection()
    out['local_extrema'] = local_extrema()
    out['bulk_signs'] = bulk_signs()
    C.dump(OUT, out)
    s = out['bulk_signs']['summary']
    print('bulk cases', s['n_cases'], 'resolved', s['n_resolved'], 'unresolved', [(u['run'], u['case'], round(u['R'], 6), u['reason']) for u in s['unresolved']])
    print('local m12 every run', out['local_extrema']['extrema']['m12_every_run'])
    print('wrote', OUT)


if __name__ == '__main__':
    main()
