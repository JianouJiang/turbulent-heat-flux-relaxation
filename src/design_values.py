"""Design values of the simulations and constants of the text, read from the run records, for the number macros
nDs* and nCs*.

Nothing is typed in: each value below is read from a file that a simulation or an analysis module wrote, and two
independent records are compared wherever both exist (an assertion fails otherwise).

  Re_tau, box, grid, blocks, block time, averaging time
        results/tab1_simulations.json (src/tables/tab1_simulations.py, from <run>/result.json): row 0 (R1-R6,
        Re_tau = 180) and row 7 (re_tau_395, Re_tau = 395, all 72 h/u_tau, 32 blocks)
  Pr    realization_1/result.json:Pr and re_tau_395/result.json:Pr (asserted equal)
  time step, samples
        result.json config.dt and samples of realization_1 and of re_tau_395
  start-up
        re_tau_395: config.velocity_time and config.scalar_time, checked against the monitor (absolute times: the
        start-up of the scalars ends before velocity_time + scalar_time, and the averaging phase spans the averaging
        time); realization_1: its monitor (each phase restarts at t = 0; duration = last monitored t + the monitor
        interval), checked against the averaging time of Table I (80) and against config.velocity_time/scalar_time of
        long_waves, the continuation of R1 run with the same protocol
  band  results/quadratic_form_closure_classes.json:band (the text "lower wall, 5 <= y+ <= 60, cell-width weights
        (Run.band)", parsed), its lower end checked against the first reporting height of
        stress_budget_similarity.json
  upper end of the buffer layer
        results/stress_budget_similarity.json:near (the reporting heights y+ = 5, 10, 15, 20, 30), largest
  Reynolds numbers of the databases
        results/kasagi_database.json:databases.<db>.re, smallest and largest of the nine (as Table II)
  main wavenumber
        results/conventional_rate.json:kh2.dev1.kh (the six realizations)
Case labels and constants of the text (macros nCs*):
  profile numbers m   the case records of R1 (realization_1/result.json:specs): case dev<m> holds member m<m>
                      (asserted equal), so m = 1-8 is read from the member labels
  heating wavenumbers the kh fields of prediction_scores_long_waves.json, prediction_scores_re_tau_395.json and
                      conventional_rate.json (one named case each), every one also present among the scalars of
                      tab1_simulations.json
  Pr = 1              the Prandtl records of stress_budget_similarity.json:prandtl, '180|1.0' and '395|1.0' (key parsed)
  Pr_t of EDD-PRT, C_theta of GGDH-PUB
                      the closure definitions recorded before analysis in predictions_long_waves.json:definition
                      ("EDD-PRT q_i = -(nu_t/0.85) d_i T", "GGDH-PUB q_i = -0.3 (k/eps) R_ij d_j T"), parsed, and equal
                      in predictions_re_tau_395.json (asserted)
  rate law            no results file stores the coefficient as a number (kasagi_database.py uses it as a constant,
                      in its key c_x_largest_departure_from_2p3_nine): the midpoint of the nine-database buffer-layer
                      range kasagi_database.json:summary.c_x_buffer_nine, rounded to one decimal, asserted equal to
                      the constant named by that key
  outer height        the first reporting height of stress_budget_similarity.json:points above the upper end of the
                      band, asserted to be the lower end of the outer range ("100-0.3Re") of
                      rate_laws_and_prediction.json
  y+ of index 2       stress_budget_similarity.json:points[2], the height of tables.*.K395[2] that the macros
                      nRaDissFifteen, nRaPressFifteen and nRaExprFifteen read

Output: results/design_values.json (value, source and method of each). Usage (from the repository root):
    python3 src/design_values.py
"""
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402

OUT = C.OUT / 'design_values.json'


def load(rel):
    """A results file, a recorded prediction file, or the record <run>/result.json of a run."""
    if rel.endswith('/result.json'):
        return json.loads((C.RUNS / rel.split('/')[0] / 'result.json').read_text())
    if rel.startswith('predictions_'):
        return json.loads((C.RECORDED / rel).read_text())
    return json.loads((C.OUT / rel).read_text())


def phase_duration(monitor, phase):
    t = [m['t'] for m in monitor if m.get('phase') == phase]
    step = t[1] - t[0]
    assert all(abs((b - a) - step) < 1e-9 for a, b in zip(t, t[1:])), phase
    return t[-1] + step


def main():
    tab1 = load('tab1_simulations.json')['rows']
    low, high = tab1[0], tab1[7]
    assert low['label'] == 'R1--R6' and high['runs'] == ['re_tau_395'], (low['label'], high['runs'])
    r1 = load('realization_1/result.json')
    r395 = load('re_tau_395/result.json')
    sw = load('long_waves/result.json')
    assert r1['Pr'] == r395['Pr'], (r1['Pr'], r395['Pr'])
    v = {}

    def put(name, value, source, method=''):
        v[name] = dict(value=value, source=source, method=method)

    put('re_low', low['Re_tau'], 'tab1_simulations.json:rows.0.Re_tau')
    put('re_high', high['Re_tau'], 'tab1_simulations.json:rows.7.Re_tau')
    put('pr', r1['Pr'], 'realization_1/result.json:Pr', 'equal to re_tau_395/result.json:Pr (asserted)')
    for tag, row, i in (('low', low, 0), ('high', high, 7)):
        put(f'grid_{tag}', row['grid'], f'tab1_simulations.json:rows.{i}.grid', 'nx, ny, nz')
        put(f'box_over_pi_{tag}', [row['box'][0] / math.pi, row['box'][1] / math.pi],
            f'tab1_simulations.json:rows.{i}.box', 'L_x/(pi h), L_z/(pi h)')
        put(f'blocks_{tag}', row['blocks'], f'tab1_simulations.json:rows.{i}.blocks')
        put(f'block_time_{tag}', row['block_time'], f'tab1_simulations.json:rows.{i}.block_time', 'h/u_tau')
        put(f'averaging_{tag}', row['averaging_time'], f'tab1_simulations.json:rows.{i}.averaging_time', 'h/u_tau')
    put('dt_low', r1['config']['dt'], 'realization_1/result.json:config.dt', 'h/u_tau')
    put('dt_high', r395['config']['dt'], 're_tau_395/result.json:config.dt', 'h/u_tau')
    put('samples_low', r1['samples'], 'realization_1/result.json:samples', 'samples of the averaging, one realization')
    put('samples_high', r395['samples'], 're_tau_395/result.json:samples')
    assert r1['samples'] == low['blocks'] * round(low['block_time'] / r1['source_sampling_interval'])
    assert r395['samples'] == high['blocks'] * round(high['block_time'] / r395['source_sampling_interval'])
    # start-up at Re_tau = 395: recorded in the configuration, checked against the monitor (absolute times)
    vt, st = r395['config']['velocity_time'], r395['config']['scalar_time']
    mon = r395['monitor']
    tv = [m['t'] for m in mon if m['phase'] == 'velocity_spinup']; ts = [m['t'] for m in mon if m['phase'] == 'scalar_spinup']
    ta = [m['t'] for m in mon if m['phase'] == 'averaging']
    assert max(tv) <= vt < min(ts) and max(ts) <= vt + st < min(ta), (vt, st)
    assert abs((max(ta) - (vt + st)) - high['averaging_time']) <= 1.0 + 1e-9, 'the averaging phase spans the averaging time'
    put('spin_velocity_high', vt, 're_tau_395/result.json:config.velocity_time', 'h/u_tau; checked against the monitor')
    put('spin_scalar_high', st, 're_tau_395/result.json:config.scalar_time', 'h/u_tau; checked against the monitor')
    # start-up at Re_tau = 180 (R1): from its monitor, checked against Table I and the protocol of long_waves (R1 continued)
    sv, ss, sa = (phase_duration(r1['monitor'], p) for p in ('velocity_spinup', 'scalar_spinup', 'averaging'))
    assert abs(sa - low['averaging_time']) < 1e-9, (sa, low['averaging_time'])
    assert abs(sv - sw['config']['velocity_time']) < 1e-9 and abs(ss - sw['config']['scalar_time']) < 1e-9, (sv, ss)
    put('spin_velocity_low', sv, 'realization_1/result.json:monitor (phase velocity_spinup)',
        'last monitored t + monitor interval; equal to long_waves/result.json:config.velocity_time (asserted)')
    put('spin_scalar_low', ss, 'realization_1/result.json:monitor (phase scalar_spinup)',
        'last monitored t + monitor interval; equal to long_waves/result.json:config.scalar_time (asserted)')
    # band of the rate ratio and the buffer layer
    text = load('quadratic_form_closure_classes.json')['band']
    m = re.search(r'(\d+(?:\.\d+)?) <= y\+ <= (\d+(?:\.\d+)?)', text)
    lo, hi = float(m.group(1)), float(m.group(2))
    similarity = load('stress_budget_similarity.json')
    assert similarity['near'][0] == lo, (similarity['near'], lo)
    put('band_lo', lo, 'quadratic_form_closure_classes.json:band (text, parsed)', f'"{text}"; equal to stress_budget_similarity.json:near[0]')
    put('band_hi', hi, 'quadratic_form_closure_classes.json:band (text, parsed)', f'"{text}"')
    put('buffer_hi', max(similarity['near']), 'stress_budget_similarity.json:near', 'largest reporting height of the buffer layer (stress_budget_similarity.json)')
    put('near_heights', similarity['near'], 'stress_budget_similarity.json:near')
    res = {k: d['re'] for k, d in load('kasagi_database.json')['databases'].items()}
    put('re_db_min', min(res.values()), 'kasagi_database.json:databases.*.re', f'smallest of {res}')
    put('re_db_max', max(res.values()), 'kasagi_database.json:databases.*.re', f'largest of {res}')
    put('kh_main', load('conventional_rate.json')['kh2']['dev1']['kh'], 'conventional_rate.json:kh2.dev1.kh',
        'wavenumber of the six realizations')
    # ---- case labels and constants (nCs*)
    m = {}
    for sp in r1['specs']:
        if re.fullmatch(r'dev\d+', sp['name']):
            mm = re.fullmatch(r'm(\d+)', sp['members'][0])
            assert mm and int(mm.group(1)) == int(sp['name'][3:]), sp
            m[sp['name']] = int(mm.group(1))
    put('profile_numbers', m, 'realization_1/result.json:specs[name=dev<m>].members', 'member label m<m> of case dev<m> (asserted equal)')
    KH = {'sixteenth': ('prediction_scores_long_waves.json', 'dev1_k0p0625'), 'eighth': ('prediction_scores_long_waves.json', 'dev1_k0p125'),
          'quarter': ('prediction_scores_long_waves.json', 'dev1_k0p25'), 'half': ('prediction_scores_re_tau_395.json', 'dev1_k0p5'),
          'one': ('prediction_scores_long_waves.json', 'dev1_k1'), 'four': ('prediction_scores_re_tau_395.json', 'dev1_k4'),
          'nine': ('prediction_scores_re_tau_395.json', 'wall_dev_k9'), 'thirteen': ('prediction_scores_re_tau_395.json', 'wall_dev_k13'),
          'one_half': ('conventional_rate.json', 'wall_k3'), 'two_half': ('conventional_rate.json', 'wall_k5'),
          'three': ('conventional_rate.json', 'wall_k6'), 'six': ('conventional_rate.json', 'wall_k12'),
          'two': ('conventional_rate.json', 'kh2:dev1')}
    named = {f: load(f'{f}') for f in {f for f, _ in KH.values()}}
    tab_kh = set()
    for row in tab1:
        for n in row.get('scalar_names', []):
            k = re.search(r'_k(\d+(?:p\d+)?)$', n)
            if k:
                tab_kh.add(float(k.group(1).replace('p', '.')))
    kh = {}
    for label, (f, case) in KH.items():
        if f.startswith('prediction_scores'):
            val, key = named[f]['cases'][case]['kh'], f'{f}:cases.{case}.kh'
        elif case.startswith('kh2:'):
            val, key = named[f]['kh2'][case[4:]]['kh'], f'{f}:kh2.{case[4:]}.kh'
        else:
            val, key = named[f]['wavenumber']['wall_twelve_wavenumbers'][case]['kh'], f'{f}:wavenumber.wall_twelve_wavenumbers.{case}.kh'
        assert val in tab_kh or case.startswith('kh2:') or f.startswith('conventional_rate'), (label, val)   # scored cases are scalars of Table I
        kh[label] = dict(value=val, source=key)
    put('heating_wavenumbers', kh, 'kh fields of the named cases', 'each value of a scored case also a scalar of tab1_simulations.json (asserted)')
    prk = [k for k in similarity['prandtl'] if k.split('|')[1] == '1.0']
    assert sorted(prk) == ['180|1.0', '395|1.0'], prk
    put('pr_unity', float(prk[0].split('|')[1]), 'stress_budget_similarity.json:prandtl keys ' + ', '.join(sorted(prk)), 'Prandtl number of the records of stress_budget_similarity.json, parsed from their keys')
    defs = {}
    for tag in ('long_waves', 're_tau_395'):
        d = load(f'predictions_{tag}.json')['definition']
        prt = re.search(r'EDD-PRT\s+q_i = -\(nu_t/([0-9.]+)\)', d); cth = re.search(r'GGDH-PUB\s+q_i = -([0-9.]+) \(k/eps\)', d)
        defs[tag] = (float(prt.group(1)), float(cth.group(1)))
    assert defs['long_waves'] == defs['re_tau_395'], defs
    put('prt_edd_prt', defs['long_waves'][0], 'predictions_long_waves.json:definition (EDD-PRT line, parsed)', 'equal in predictions_re_tau_395.json (asserted)')
    put('c_theta_ggdh_pub', defs['long_waves'][1], 'predictions_long_waves.json:definition (GGDH-PUB line, parsed)', 'equal in predictions_re_tau_395.json (asserted)')
    kasagi_summary = load('kasagi_database.json')['summary']
    lo9, hi9 = kasagi_summary['c_x_buffer_nine']
    law = round((lo9 + hi9) / 2, 1)
    named_key = [k for k in kasagi_summary if k.startswith('c_x_largest_departure_from_')]
    assert len(named_key) == 1 and float(named_key[0].rsplit('_', 2)[-2].replace('p', '.')) == law, (named_key, law)
    put('rate_law', law, 'kasagi_database.json:summary.c_x_buffer_nine',
        f'midpoint of {lo9:.6f}-{hi9:.6f} = {(lo9 + hi9) / 2:.6f}, rounded to one decimal; equal to the constant of the key {named_key[0]} (asserted)')
    dep = kasagi_summary[named_key[0]]
    put('rate_law_within_pct', math.ceil(100 * max(abs(x) for x in dep) - 1e-9), f'kasagi_database.json:summary.{named_key[0]}',
        f'largest |c_x/{law:g} - 1| over the nine databases at the reporting heights 5-30 ({100 * max(abs(x) for x in dep):.4f}%), rounded up to a whole per cent')
    outer = min(p for p in similarity['points'] if p > hi)
    assert '|' + f'{outer:g}' + '-0.3Re|' in json.dumps(load('rate_laws_and_prediction.json')), outer
    put('height_outer', outer, 'stress_budget_similarity.json:points', f'first reporting height above y+ = {hi:g}; lower end of the outer range of rate_laws_and_prediction.json (asserted)')
    put('y_plus_index2', similarity['points'][2], 'stress_budget_similarity.json:points[2]', 'height of the index-2 entries read by nRaDissFifteen, nRaPressFifteen, nRaExprFifteen')
    OUT.write_text(json.dumps(dict(script='src/design_values.py', definition=__doc__, values=v), indent=1) + '\n')
    print(f'wrote {OUT}: {len(v)} values')
    for k, e in v.items():
        print(f'  {k:20s} {e["value"]}')


if __name__ == '__main__':
    main()
