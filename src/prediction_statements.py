"""The recorded statements of the comparisons with recorded predictions, each clause scored as worded on all its rows.

    python3 src/prediction_statements.py      ->  results/prediction_statements_<run>.{json,md} and a summary on stdout

Runs: long_waves (Re_tau = 180), re_tau_395_blocks_1_16 (Re_tau = 395, the first 36 h/u_tau, the first comparison)
and re_tau_395 (the same realization averaged over 72 h/u_tau). Read-only on its inputs: the recorded predictions
data/dns_moments/recorded_predictions/predictions_<run>.json (the statements, their endpoints and the scores of the
uniform members), whose SHA-256 digests are checked against data/dns_moments_manifest.json and against the digests
stored in the score file; results/prediction_scores_<run>.json (the case rows and the checks of prediction_scores.py);
and, for the first two runs, data/first_scoring/prediction_scores_<run>.first_scoring.json, the checks written by
the earlier version of the scorer with which these two comparisons were first scored (its case rows are those of
the present scorer; its checks accepted either relaxation closure as the one with the smallest error, added 0.03 to
both ends of the closure-error interval and left the volumetric source out of that interval).

Every check of prediction_scores.py is restated as the predicate of the clause it scores, evaluated on every
eligible row at full precision (no allowance the wording does not give); the tally is the count of predicates that
hold. For the closure-error interval the volumetric source is an eligible case with its uniform partner F1_B. Three
readings of that clause are reported: all eligible rows (the literal outcome, which prediction_scores.py gives), the
rows the first scoring used (the source left out) with the exact endpoints, and the first scoring's own check (0.03
added to both ends). Entries that the score files mark "not recorded, for information" are listed and never counted.
The case rows of the first scoring and of the score file are compared to round-off (relative 1e-9).

Also importable: evaluate(results_directory) returns the per-run dictionaries.
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import channel_moments as C  # noqa: E402

FIVE = ('REL-CONV', 'REL-CONST', 'ALG', 'GGDH-PUB', 'EDD-PRT')
RUNS = ('long_waves', 're_tau_395_blocks_1_16', 're_tau_395')
FIRST_SCORED = ('long_waves', 're_tau_395_blocks_1_16')   # runs scored first with the earlier scorer; re_tau_395 (72 h) has none
FIRST_DIR = C.ROOT / 'data' / 'first_scoring'
MANIFEST = C.ROOT / 'data' / 'dns_moments_manifest.json'


def partner(n):
    """Uniform member of a modulated case, as removal_relaxation.partner and the prediction file name it."""
    if n.startswith('wall'):
        return 'wall_ref'
    if n.startswith('src'):
        return 'F1_B'
    return 'ref' + n.split('_k')[0][3:]


def recorded_digests():
    """SHA-256 digests of the recorded prediction files, as recorded in data/dns_moments_manifest.json."""
    return json.loads(MANIFEST.read_text())['recorded_predictions']['files']


def equal_rows(a, b, rtol=1e-9):
    """Two score files' case rows equal to round-off: same keys and strings, numbers within rtol."""
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(equal_rows(a[k], b[k], rtol) for k in a)
    if isinstance(a, (list, tuple)):
        return isinstance(b, (list, tuple)) and len(a) == len(b) and all(equal_rows(x, y, rtol) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, float):
        return a == b or abs(a - b) <= rtol * max(abs(a), abs(b))
    return a == b


def family(n):
    return n.split('_k')[0]


def evaluate(RESULTS_DIR, first_dir=None):
    digests = recorded_digests()
    first_dir = first_dir or FIRST_DIR
    result = {}
    for run in RUNS:
        h_npz = hashlib.sha256((C.RECORDED / f'predictions_{run}.npz').read_bytes()).hexdigest()
        h_json = hashlib.sha256((C.RECORDED / f'predictions_{run}.json').read_bytes()).hexdigest()
        P = json.loads((C.RECORDED / f'predictions_{run}.json').read_text())
        S = json.loads((RESULTS_DIR / f'prediction_scores_{run}.json').read_text())
        rows, um, iv = S['cases'], P['uniform_members'], P['intervals']
        F = json.loads((first_dir / f'prediction_scores_{run}.first_scoring.json').read_text()) if run in FIRST_SCORED else None
        same_rows = equal_rows(F['cases'], S['cases']) if F else None    # the two scorers differ in their checks only
        info = [c for c in S['checks'] if c['statement'].startswith('not recorded, for information')]
        recorded = [c for c in S['checks'] if not c['statement'].startswith('not recorded, for information')]
        hashes_ok = (h_npz == digests[f'predictions_{run}.npz']) and (h_json == digests[f'predictions_{run}.json']) \
            and S['prediction_hashes'] == dict(npz=h_npz, json=h_json) and P['written_before_analysis'] is True
        checks = []          # one entry per check of the scorer, in the scorer's order, plus the two unscored clauses

        def add(key, clause, predicate, eligible, misses, archived=None, extra=None):
            checks.append(dict(key=key, clause=clause, predicate=predicate, n=len(eligible), misses=misses,
                               held=(not misses) if eligible else None, archived=archived, **(extra or {})))

        first = {c['statement']: c for c in F['checks']} if F else {}
        for c in recorded:
            st = c['statement']
            if st.startswith('band rate over conventional, streamwise, prescribed profiles'):
                own = [um['ref' + n.split('_k')[0][3:]]['rate_over_conventional_x'] for n in rows if n.startswith('dev')]
                lo, hi = min(min(own), 1.13) - 0.03, max(max(own), 1.13) + 0.03
                el = [n for n in rows if n.startswith('dev')]
                miss = [(n, 'x', rows[n]['rate_over_conventional_x'], lo, hi) for n in el if not lo <= rows[n]['rate_over_conventional_x'] <= hi]
                add('rate_prescribed_pooled', iv['rate_over_conventional_x']['prescribed_profiles']['statement'],
                    f'every prescribed case inside the pooled envelope [{lo:.6f}, {hi:.2f}] of the wording', el, miss, c['met'],
                    dict(archived_interval=c['interval']))
            elif st.startswith('each prescribed-profile case between its own uniform member'):
                el = [n for n in rows if n.startswith('dev')]
                miss = []
                for n in el:
                    u = um['ref' + n.split('_k')[0][3:]]['rate_over_conventional_x']
                    lo, hi = min(u, 1.13) - 0.03, max(u, 1.13) + 0.03
                    v = rows[n]['rate_over_conventional_x']
                    if not lo <= v <= hi:
                        miss.append((n, 'x', v, lo, hi))
                add('rate_prescribed_per_case', iv['rate_over_conventional_x']['prescribed_profiles']['statement'],
                    'each prescribed case inside [min(own uniform, 1.13) - 0.03, max(own uniform, 1.13) + 0.03]', el, miss, c['met'])
            elif st.startswith('band rate over conventional, streamwise, heated wall'):
                lo, hi = iv['rate_over_conventional_x']['heated_wall']['interval']
                el = [n for n in rows if n.startswith('wall')]
                miss = [(n, 'x', rows[n]['rate_over_conventional_x'], lo, hi) for n in el if not lo <= rows[n]['rate_over_conventional_x'] <= hi]
                add('rate_heated_wall', iv['rate_over_conventional_x']['heated_wall']['statement'], f'inside [{lo:.6f}, {hi}]', el, miss, c['met'])
            elif st.startswith('band rate over conventional, streamwise, volumetric source'):
                lo, hi = iv['rate_over_conventional_x']['volumetric_source']['interval']
                el = [n for n in rows if n.startswith('src')]
                miss = [(n, 'x', rows[n]['rate_over_conventional_x'], lo, hi) for n in el if not lo <= rows[n]['rate_over_conventional_x'] <= hi]
                add('rate_source', iv['rate_over_conventional_x']['volumetric_source']['statement'], f'inside [{lo}, {hi}]', el, miss, c['met'])
            elif st.startswith('wall-unit collapse of '):
                q = st.split('collapse of ')[1].split(' with')[0]
                key = {'rate_over_conventional_x': ('rate_over_conventional_x', 'collapse_rate_x', 'tolerance_rate'),
                       'rate_over_conventional_y': ('rate_over_conventional_y', 'collapse_rate_y', 'tolerance_rate'),
                       'gain_x': ('gain_x', 'collapse_gain_x', 'tolerance_gain'),
                       'lag_x': ('lag_x', 'collapse_lag_x', 'tolerance_lag_deg')}[q]
                tol = P['wall_unit_collapse'][key[2]]
                el = [n for n in rows if rows[n].get(key[1]) is not None]
                miss = [(n, q, rows[n][key[0]], rows[n][key[1]], tol) for n in el if abs(rows[n][key[0]] - rows[n][key[1]]) > tol]
                add(f'collapse_{q}', P['wall_unit_collapse']['statement'], f'|value - Re_tau = 180 value at the same k+| <= {tol}', el, miss, c['met'])
            elif st.startswith('flux rebuilt from the measured drive, streamwise error, kh >= 1'):
                lo, hi = iv['rebuilt_from_drive_error_x']['interval_kh_1_and_above']
                el = [n for n in rows if rows[n]['kh'] >= 1]
                miss = [(n, 'x', rows[n]['rebuilt_error_x'], lo, hi) for n in el if not lo <= rows[n]['rebuilt_error_x'] <= hi]
                add('rebuilt_kh_ge_1', 'interval_kh_1_and_above (recorded endpoints)', f'inside [{lo}, {hi}]', el, miss, c['met'])
            elif st.startswith('flux rebuilt from the measured drive, streamwise error, kh < 1'):
                lo, hi = iv['rebuilt_from_drive_error_x']['interval_below_kh_1']
                el = [n for n in rows if rows[n]['kh'] < 1]
                miss = [(n, 'x', rows[n]['rebuilt_error_x'], lo, hi) for n in el if not lo <= rows[n]['rebuilt_error_x'] <= hi]
                add('rebuilt_kh_lt_1', 'interval_below_kh_1 (recorded endpoints)', f'inside [{lo}, {hi}]', el, miss, c['met'])
            elif st.startswith('wall heat flux from the coupled relaxation closure'):
                ta, tp = iv['wall_heat_flux']['amplitude_tolerance'], iv['wall_heat_flux']['phase_tolerance_deg']
                el = [n for n in rows if n.startswith('wall')]
                miss = [(n, 'wall', rows[n]['wall']['REL-CONV']['amplitude_ratio'], rows[n]['wall']['REL-CONV']['phase_difference'])
                        for n in el if abs(rows[n]['wall']['REL-CONV']['amplitude_ratio'] - 1) > ta or abs(rows[n]['wall']['REL-CONV']['phase_difference']) > tp]
                add('wall_flux_rel_conv', iv['wall_heat_flux']['statement'].split(';')[0], f'|amplitude ratio - 1| <= {ta} and |phase| <= {tp} deg at every wavenumber', el, miss, c['met'])
            elif st.startswith('the solution without turbulent flux departs'):
                walls = sorted((rows[n]['kh'], n) for n in rows if n.startswith('wall'))[::-1]           # from short to long waves
                dep = [(n, abs(rows[n]['wall']['LAM']['amplitude_ratio'] - 1)) for _, n in walls]
                miss = [(b[0], 'wall', a[1], b[1]) for a, b in zip(dep, dep[1:]) if b[1] < a[1]]
                add('wall_flux_lam_departs', iv['wall_heat_flux']['statement'].split(';')[1].strip(),
                    '|LAM amplitude ratio - 1| does not fall as the wave lengthens', [n for _, n in walls], miss, c['met'])
            elif st.startswith('REL-CONV has the smallest error of the five closures'):
                el = sorted(n for n in rows if rows[n]['kh'] >= 0.25)
                miss = []
                for n in el:
                    for comp in 'xy':
                        best = min(FIVE, key=lambda m: rows[n][f'{m}|error_{comp}'])
                        if best != 'REL-CONV':
                            miss.append((n, comp, best, rows[n][f'REL-CONV|error_{comp}'], rows[n][f'{best}|error_{comp}']))
                f0 = [x for x in F['checks'] if x['statement'].startswith('relaxation with advection has the smallest error')][0] if F else None
                add('closures_smallest_of_five', iv['closures']['statement'].split(', and its error')[0],
                    'REL-CONV has the smallest error of the five, both components, every modulated case with kh >= 0.25',
                    [(n, comp) for n in el for comp in 'xy'], miss, c['met'], dict(first_scoring=f0['met'], first_statement=f0['statement']) if f0 else None)
            elif st.startswith('without advection the error is at least twice'):
                el = [(n, comp) for n in rows if rows[n]['kh'] >= 1 for comp in 'xy']
                miss = [(n, comp, rows[n][f'ALG|error_{comp}'] / rows[n][f'REL-CONV|error_{comp}']) for n, comp in el
                        if rows[n][f'ALG|error_{comp}'] / rows[n][f'REL-CONV|error_{comp}'] < 2]
                add('closures_alg_factor_two', iv['closures']['statement'].split('; ')[1],
                    'ALG error / REL-CONV error >= 2, both components, every case with kh >= 1', el, miss, c['met'])
            elif st == 'error of REL-CONV between its error on the uniform member and 0.35':
                el = [(n, comp) for n in sorted(rows) if rows[n]['kh'] >= 0.25 for comp in 'xy']
                rowsout, miss, miss_scorer_rows, scorer_rows = [], [], [], []
                for n, comp in el:
                    v, eu = rows[n][f'REL-CONV|error_{comp}'], um[partner(n)][f'REL-CONV|error_{comp}']
                    lo, hi = min(eu, 0.35), max(eu, 0.35)
                    ok = lo <= v <= hi
                    rowsout.append(dict(case=n, component=comp, partner=partner(n), error=v, partner_error=eu, held=ok,
                                        below_by=(lo - v) if v < lo else 0.0, above_by=(v - hi) if v > hi else 0.0))
                    if not ok:
                        miss.append((n, comp, v, eu, 'below' if v < lo else 'above', (lo - v) if v < lo else (v - hi)))
                    if not n.startswith('src'):
                        scorer_rows.append((n, comp))
                        if not ok:
                            miss_scorer_rows.append((n, comp))
                f0 = [x for x in F['checks'] if x['statement'].startswith('error of REL-CONV between its error on the uniform member and 0.35, within 0.03')][0] if F else None
                add('closures_interval', iv['closures']['statement'].split(', and ')[1].split(';')[0],
                    'min(uniform-partner error, 0.35) <= REL-CONV error <= max(uniform-partner error, 0.35), exact endpoints, '
                    'both components, every modulated case with kh >= 0.25 (source included, partner F1_B)', el, miss, c['met'],
                    dict(rows=rowsout, scorer_rows_n=len(scorer_rows), scorer_rows_misses=miss_scorer_rows,
                         **(dict(first_scoring=f0['met'], first_n=f0['n'], first_allowance_misses=sorted(f0['outside'])) if f0 else {}),
                         corrected_scorer_outside=sorted(c['outside']), source_rows=[r for r in rowsout if r['case'].startswith('src')]))
            else:
                raise SystemExit(f'unmapped archived check: {st!r}')
        # ---- the two clauses the scorer did not score
        fam = {}
        for n, r in rows.items():
            fam.setdefault(family(n), []).append((r['kh'], n, r['rebuilt_error_x']))
        falls = []
        for f_, v in sorted(fam.items()):
            v.sort(reverse=True)                                                   # from short to long waves
            falls += [(f_, a[0], b[0], a[2], b[2]) for a, b in zip(v, v[1:]) if b[2] < a[2]]
        add('rebuilt_trend', iv['rebuilt_from_drive_error_x']['statement'].split(', because')[0],
            'within each family with at least two waves the rebuilt error does not fall as the wave lengthens',
            [f_ for f_, v in fam.items() if len(v) > 1], falls, None)
        checks.append(dict(key='rebuilt_second_clause', clause=iv['rebuilt_from_drive_error_x']['statement'].split('; ')[1],
                           predicate='names no number for the departure of the rate: underspecified, not scored', n=0, misses=[],
                           held=None, archived=None))
        scored = [c for c in checks if c['held'] is not None]
        agree = all(c['held'] == c['archived'] for c in checks if c['archived'] is not None)
        result[run] = dict(hashes_ok=hashes_ok, same_rows_as_first_scoring=same_rows,
                           archived_met=sum(c['met'] for c in recorded), archived_n=len(recorded),
                           first_met=sum(c['met'] for c in F['checks']) if F else None, first_n=len(F['checks']) if F else None,
                           information=[dict(statement=c['statement'], n=c['n'], outside=c['outside']) for c in info],
                           literal_agrees_with_corrected_scorer=agree,
                           checks=checks, held=sum(c['held'] for c in scored), scored=len(scored),
                           unscored=[c['key'] for c in checks if c['held'] is None])
    return result


def fmt_miss(m):
    return '(' + ', '.join(f'{x:.6f}' if isinstance(x, float) else str(x) for x in m) + ')'


def _plain(x):
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    return x


def write_outputs(RESULTS_DIR, res):
    for run, R in res.items():
        (RESULTS_DIR / f'prediction_statements_{run}.json').write_text(json.dumps(_plain(dict(
            definition=__doc__, run=run, recorded_digests={k: v for k, v in recorded_digests().items() if k.startswith(f'predictions_{run}.')},
            **R)), indent=1, default=str) + '\n')
        L = [f'# Recorded statements of {run}, scored as worded on every eligible row', '',
             f'Prediction digests equal to those recorded in data/dns_moments_manifest.json and to the score file, written before analysis: '
             f'{R["hashes_ok"]}. Case rows of the first scoring equal to those of the score file: '
             f'{R["same_rows_as_first_scoring"]}.', '',
             f'Scorer (prediction_scores.py): {R["archived_met"]} of {R["archived_n"]} recorded checks met. '
             + (f'First scoring: {R["first_met"]} of {R["first_n"]}. ' if R['first_met'] is not None else 'No first scoring for this run. ')
             + f'Enumerated predicates as worded: {R["held"]} '
             f'of {R["scored"]} held (the recorded checks plus the trend clause); not scored: {", ".join(R["unscored"]) or "none"}. '
             f'The literal predicate equals the scorer on every recorded check: {R["literal_agrees_with_corrected_scorer"]}.', '']
        for x in R['information']:
            L.append(f'Not counted (marked "not recorded, for information" in the score file): "{x["statement"]}" ({x["n"]} rows).')
        L += ['', '| # | Clause (verbatim) | Eligible rows | Predicate (recorded endpoints) | As worded | Scorer | First scoring | Rows outside (case, component, value, bound) |',
              '|---|---|---|---|---|---|---|---|']
        for i, c in enumerate(R['checks']):
            out = 'not scored' if c['held'] is None else ('held' if c['held'] else '**failed**')
            arch = '' if c['archived'] is None else ('met' if c['archived'] else 'not met')
            first = '' if 'first_scoring' not in c else ('met' if c['first_scoring'] else 'not met')
            miss = '; '.join(fmt_miss(m) for m in c['misses'][:12]) + (' …' if len(c['misses']) > 12 else '')
            L.append(f'| {i} | {c["clause"]} | {c["n"]} | {c["predicate"]} | {out} | {arch} | {first} | {miss} |')
        (RESULTS_DIR / f'prediction_statements_{run}.md').write_text('\n'.join(L) + '\n')


def main():
    RESULTS_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else C.OUT
    res = evaluate(RESULTS_DIR)
    for run, R in res.items():
        print(f'== {run}')
        print(f'   prediction digests equal to those of data/dns_moments_manifest.json and to the score file; written before analysis: {R["hashes_ok"]}')
        print(f'   case rows of the first scoring equal to those of the score file: {R["same_rows_as_first_scoring"]}')
        print(f'   scorer: {R["archived_met"]} of {R["archived_n"]} recorded checks met')
        if R['first_met'] is not None:
            print(f'   first scoring (data/first_scoring/): {R["first_met"]} of {R["first_n"]} checks met')
        else:
            print('   no first scoring for this run (scored only with the present scorer)')
        for x in R['information']:
            print(f'   entry not counted (the score file marks it "not recorded, for information"): {x["statement"]!r}; {x["n"]} rows, exceptions {x["outside"]}')
        for i, c in enumerate(R['checks']):
            out = 'not scored' if c['held'] is None else ('held' if c['held'] else 'FAILED')
            arch = '' if c['archived'] is None else f"; scorer: {'met' if c['archived'] else 'not met'}"
            if 'first_scoring' in c:
                arch += f"; first scoring: {'met' if c['first_scoring'] else 'not met'}"
            print(f'   [{i:2d}] {c["key"]}: {out} on {c["n"]} eligible rows{arch}')
            print(f'        clause: "{c["clause"]}"')
            print(f'        predicate: {c["predicate"]}')
            for m in c['misses']:
                print(f'        miss {fmt_miss(m)}')
            if c['key'] == 'closures_interval':
                print(f'        all eligible rows: {len(c["misses"])} of {c["n"]} outside')
                print(f'        rows the first scoring used (source left out), exact endpoints: {len(c["scorer_rows_misses"])} of {c["scorer_rows_n"]} outside')
                if 'first_n' in c:
                    print(f'        first scoring (0.03 added to both ends, source left out): {len(c["first_allowance_misses"])} of {c["first_n"]} outside {c["first_allowance_misses"]}')
                print(f'        scorer: {len(c["corrected_scorer_outside"])} of {c["n"]} outside {c["corrected_scorer_outside"]}')
                for r in c['source_rows']:
                    print(f'        source row {r["case"]}|{r["component"]}: error {r["error"]:.7f}, partner {r["partner"]} {r["partner_error"]:.7f}, '
                          f'{"inside" if r["held"] else "outside"}' + (f', below the lower end by {r["below_by"]:.7f}' if r['below_by'] else ''))
        print(f'   literal predicate equals the scorer on every recorded check: {R["literal_agrees_with_corrected_scorer"]}')
        print(f'   enumerated predicates held: {R["held"]} of {R["scored"]} scored (the recorded checks plus the trend clause); not scored: {R["unscored"]}')
    write_outputs(RESULTS_DIR, res)
    return res


if __name__ == '__main__':
    main()
