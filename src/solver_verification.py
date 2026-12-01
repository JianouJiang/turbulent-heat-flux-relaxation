"""Summarize the dated solver verification measurements on the CPU and NVIDIA A100, and evaluate the closure with measured DNS terms. Each row is a recorded execution. Tests on the exported solver can be rerun with tests/solver/."""
from pathlib import Path
import hashlib
import json

import channel_moments as C

HERE = Path(__file__).resolve().parent
NODE = HERE.parent
V = NODE / 'data' / 'verification'
RESULTS_DIR = C.OUT

WHAT = {   # suite: (what it checks, in the paper's words)
    'dns_channel_response': 'spatial operators and the step of the velocity solver: second-order accuracy of the wall-normal '
                            'second-derivative operators (interior truncation and solution), the tridiagonal solve, the laminar '
                            'Poiseuille fixed point, a discretely divergence-free velocity after the fractional step, the exact '
                            'shift of the complex envelope of a streamwise-periodic scalar, closure of the mean scalar balance, '
                            'conservation of kinetic energy by the convective operator, and the initial condition',
    'multiscalar': 'the scalar solver: the velocity is unchanged by the scalars it carries, packing of several scalars, equal '
                   'scalars stay equal, conduction and uniform-source profiles against their exact solutions, the wall '
                   'conditions, the volume mean under a flux condition, and the designed set of scalars',
    'pressure_split': 'the decomposition of the pressure into rapid, slow and harmonic (Stokes) parts: the parts add to the '
                      'pressure of the solver, the rapid part vanishes without mean shear and is linear in it, the harmonic '
                      'part satisfies Laplace\'s equation and carries the wall condition, second-order convergence of the '
                      'Neumann Laplacian, and agreement of the tridiagonal and dense solves',
    'controlled_step_double': 'the step used by every production run (with the control source of the prescribed profiles): '
                              'with the control off it equals the base step in all seven fields; with it on, the plane mean of '
                              'the controlled scalar stays at its prescribed profile and the six other fields are unchanged; '
                              'double precision',
    'controlled_step_single': 'the same three checks in single precision',
}
KEY_VALUES = {   # (suite, check name) -> label of the quantity printed from the record
    ('dns_channel_response', 'centre_lap SOLUTION order >= 1.9 (supraconvergence)'): 'observed order of the solution error',
    ('dns_channel_response', 'batched Thomas solve'): 'largest residual of the tridiagonal solve',
    ('dns_channel_response', 'laminar Poiseuille fixed point'): 'largest relative error of the laminar fixed point',
    ('dns_channel_response', 'discrete divergence free'): '|div u|/|u| after a step',
    ('pressure_split', 'A1_split_is_exact'): 'rapid plus slow part against the pressure of the solver',
    ('pressure_split', 'A6_stokes_is_harmonic'): 'Laplacian of the harmonic part',
    ('pressure_split', 'A10_neumann_laplacian_second_order'): 'observed order of the Neumann Laplacian',
    ('multiscalar', 'V1_velocity_bit_identical'): 'velocity with scalars minus velocity without, after 12 steps',
    ('multiscalar', 'V4_dirichlet_conduction'): 'conduction profile against its exact solution',
    ('controlled_step_double', 'S1_production_step_equals_base_step'): 'control off: largest difference from the base step, 7 fields, 20 steps',
}

# copied from the record of the production solver on the CPU; the numbers inside each record string are parsed below

OPERATOR_VALUES = {
    ('dns_channel_response', 'centre_lap interior truncation order >= 1.9'): 'observed order of the interior truncation error of the cell-centre second-derivative operator',
    ('dns_channel_response', 'centre_lap truncation in the wall-adjacent row is first order, and is reported'): 'truncation error of the cell-centre second-derivative operator in the row next to the wall, against the interior',
}
NUM = r'([0-9]+\.[0-9]+(?:e[-+][0-9]+)?)'
PARSE = {   # check name -> (regex on the record's value string, names of its groups in order)
    'centre_lap interior truncation order >= 1.9': (r'observed order ' + NUM + r' \(interior max rel err ' + NUM + r' -> ' + NUM + r'\)',
                                                    ('order', 'error_coarse', 'error_fine')),
    'centre_lap SOLUTION order >= 1.9 (supraconvergence)': (r'observed order ' + NUM + r' \(max solution error ' + NUM + r' -> ' + NUM + r'\)',
                                                            ('order', 'error_coarse', 'error_fine')),
    'centre_lap truncation in the wall-adjacent row is first order, and is reported': (r'boundary max rel err ' + NUM + r' vs interior ' + NUM,
                                                                                        ('wall_row', 'interior')),
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def checks_of(record):
    j = json.loads(record.read_text())
    rows = j if isinstance(j, list) else j['checks']
    out = []
    for c in rows:
        name = c.get('name') or c.get('check')
        ok = str(c.get('pass_', c.get('passed'))) == 'True'
        out.append(dict(name=name, passed=ok, value=c.get('value', c.get('detail')), limit=c.get('limit', c.get('target'))))
    meta = {} if isinstance(j, list) else {k: j[k] for k in ('device', 'precision', 'steps', 'torch', 'gpu') if k in j}
    return out, meta


def main():
    S = json.loads((V / 'SUMMARY.json').read_text())
    production = S['production_source_sha256']
    campaign = {}
    for tag in ('long_waves', 're_tau_395', 'wall_twelve_wavenumbers_fine_grid', 'small_box'):
        hashes = json.loads((C.DATA / tag / 'result.json').read_text())['hashes']
        campaign[tag] = {name: hashes.get(name) == digest for name, digest in production.items()}
    if not all(all(checks.values()) for checks in campaign.values()):
        raise ValueError("Production source digest differs from the archived run record")
    rows = []
    for r in S['cpu']:
        rec = V / r['record']
        chk, meta = checks_of(rec)
        rows.append(dict(suite=r['suite'], solver=r['target'], device='CPU', precision=meta.get('precision', 'double'),
                         passed=r['passed'], total=r['total'], record=str(rec.relative_to(NODE)), record_sha256=sha(rec),
                         modules_ok=r['modules_ok'], note=r.get('note'), checks=chk, recount_passed=sum(c['passed'] for c in chk),
                         rerun=(r.get('rerun') or {}).get('note')))
    for r in S['gpu']['rows']:
        rec = V / r['record']
        chk, meta = checks_of(rec)
        rows.append(dict(suite=r['suite'], solver=r['target'], device='GPU (NVIDIA A100)', precision=meta.get('precision', 'double'),
                         passed=r['passed'], total=r['total'], record=str(rec.relative_to(NODE)), record_sha256=sha(rec),
                         modules_ok=S['gpu']['all_ran_production'], checks=chk, recount_passed=sum(c['passed'] for c in chk)))
    for row in rows:
        assert row['recount_passed'] == row['passed'], row['suite']
    suites = {}
    for s, what in WHAT.items():
        mine = [r for r in rows if r['suite'] == s]
        suites[s] = dict(what=what, checks=mine[0]['total'], runs=[f"{r['solver']} solver, {r['device']}, {r['precision']}: {r['passed']}/{r['total']}" for r in mine],
                         all_passed=all(r['passed'] == r['total'] for r in mine))
    key = {}
    for (s, name), label in KEY_VALUES.items():
        prod = next(r for r in rows if r['suite'] == s and r['solver'] == 'production' and r['device'] == 'CPU')
        c = next(c for c in prod['checks'] if c['name'] == name)
        key[f'{s}|{name}'] = dict(label=label, value=c['value'], limit=c['limit'], passed=c['passed'])
    import re
    operator_values = {}
    for (s, name), label in OPERATOR_VALUES.items():
        prod = next(r for r in rows if r['suite'] == s and r['solver'] == 'production' and r['device'] == 'CPU')
        c = next(c for c in prod['checks'] if c['name'] == name)
        operator_values[f'{s}|{name}'] = dict(label=label, value=c['value'], limit=c['limit'], passed=c['passed'])
    parsed = {}
    for name, (rx, groups) in PARSE.items():
        prod = next(r for r in rows if r['suite'] == 'dns_channel_response' and r['solver'] == 'production' and r['device'] == 'CPU')
        c = next(c for c in prod['checks'] if c['name'] == name)
        m = re.search(rx, str(c['value']))
        assert m, (name, c['value'])
        parsed[f'dns_channel_response|{name}'] = dict(zip(groups, (float(g) for g in m.groups())), record_value=c['value'], passed=c['passed'])
    counts = {}
    for s in WHAT:
        counts[s] = {f"{r['solver']}|{'GPU' if r['device'].startswith('GPU') else 'CPU'}|{r['precision']}": dict(passed=r['passed'], total=r['total'])
                     for r in rows if r['suite'] == s}
    reruns = [dict(suite=r['suite'], solver=r['solver'], device=r['device'], note=r['rerun']) for r in rows if r.get('rerun')]
    a4 = json.loads((RESULTS_DIR / 'closure_classes.json').read_text())['kh2']
    allx = {k.split('|')[0]: v['error_x']['median'] for k, v in a4.items() if k.endswith('|+ALL')}
    ally = {k.split('|')[0]: v['error_y']['median'] for k, v in a4.items() if k.endswith('|+ALL')}
    gate = json.loads((RESULTS_DIR / 'wall_heat_flux.json').read_text())['coupled']['consistency_check']
    closure_code = dict(
        measured_terms=dict(what='pointwise flux reconstruction from DNS velocity statistics and mean temperature, measured complex local rates, '
                                 'measured turbulent and molecular transport, and measured wall-normal flux in streamwise shear production (-S q_y): relative profile error over 5 <= y+ <= 60, kh = 2, '
                                 'medians over R2-R6, nine cases', source="closure_classes.json, kh2, class '+ALL'", streamwise=dict(min=min(allx.values()), max=max(allx.values())),
                            wall_normal=dict(min=min(ally.values()), max=max(ally.values())), n_cases=len(allx)),
        coupled=dict(what='the coupled mean-temperature solver given the DNS fluxes returns the DNS mean temperature: largest relative '
                          'error over the heated-wall waves of the dense wall set', source='wall_heat_flux.json, coupled/gate', value=gate))
    out = dict(definition=__doc__, summary_file=dict(file='data/verification/SUMMARY.json', sha256=sha(V / 'SUMMARY.json')),
               date=S['date'], all_passed=S['all_passed'], production_sources_matched_runs=campaign, gpu=dict(name=S['gpu']['gpu'], env=S['gpu']['env']),
               n_rows=len(rows), n_rows_cpu=len(S['cpu']), n_rows_gpu=len(S['gpu']['rows']), rows=rows, suites=suites, key_values=key,
               export_comparison=S['export_comparison'], closure_code=closure_code,
               operator_checks=dict(key_values=operator_values, parsed=parsed, counts=counts, reruns=reruns, n_checks_distinct=sum(v['checks'] for v in suites.values()),
                           n_executions=sum(r['total'] for r in rows), n_executions_gpu=sum(r['total'] for r in rows if r['device'].startswith('GPU'))),
               inputs=dict(a4='results/closure_classes.json', a4_sha256=sha(RESULTS_DIR / 'closure_classes.json'),
                           a5='results/wall_heat_flux.json', a5_sha256=sha(RESULTS_DIR / 'wall_heat_flux.json')))
    C.OUT.mkdir(parents=True, exist_ok=True)
    (C.OUT / 'solver_verification.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
    L = ['# Verification of the solver (29 November 2026) and of the closure code', '',
         f"{len(rows)} records ({len(S['cpu'])} on the CPU, {len(S['gpu']['rows'])} on an NVIDIA A100); all passed: {S['all_passed']}.", '',
         '| Suite | What it checks | Checks | Where it ran: passed |', '|---|---|---|---|']
    for s, v in suites.items():
        L.append(f"| {s} | {v['what']} | {v['checks']} | {'; '.join(v['runs'])} |")
    L += ['', '| Quantity (production solver, CPU) | Value | Limit |', '|---|---|---|']
    for k, v in key.items():
        L.append(f"| {v['label']} | {v['value']} | {v['limit']} |")
    m, c = closure_code['measured_terms'], closure_code['coupled']
    L += ['', f"Closure code: {m['what']}. Streamwise error {m['streamwise']['min']:.4f}-{m['streamwise']['max']:.4f}, "
          f"wall-normal {m['wall_normal']['min']:.4f}-{m['wall_normal']['max']:.4f} ({m['n_cases']} cases). With both DNS fluxes the maximum relative temperature error over the dense wall set is {c['value']:.2e}."]
    L += ['', '## Wall-normal operator convergence', '', '| Quantity (production solver, CPU) | Value |', '|---|---|']
    for k, v in operator_values.items():
        L.append(f"| {v['label']} | {v['value']} |")
    for k, v in parsed.items():
        L.append(f"| parsed from '{k.split('|', 1)[1]}' | " + ', '.join(f'{g} = {x:g}' for g, x in v.items() if g not in ('record_value', 'passed')) + ' |')
    L += ['', f"Distinct checks {sum(v['checks'] for v in suites.values())}; executions {sum(r['total'] for r in rows)} "
          f"(on the GPU {sum(r['total'] for r in rows if r['device'].startswith('GPU'))}).", '']
    for s, cs in counts.items():
        L.append(f"- {s}: " + '; '.join(f'{k} {v["passed"]}/{v["total"]}' for k, v in cs.items()))
    L += [''] + [f"- rerun: {r['suite']}, {r['solver']}, {r['device']}: {r['note']}" for r in reruns]
    (C.OUT / 'solver_verification.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
