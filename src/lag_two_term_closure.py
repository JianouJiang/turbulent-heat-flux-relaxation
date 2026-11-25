"""Lag splits of each realization at kh = 2 and the closure of the two-term chain behind total production.

lag_decomposition.py writes two chains of band means of local streamwise phase differences, each with one weight,
so that its terms add within a realization:
  behind shear production, weight W = w|q_x||p_S|:
      lag_behind_shear_production = shear_against_total_production + transport_part_shear_weight + factor_shear_weight
      (lag_decomposition.json stores the difference as closure_of_split);
  behind total production, weight W = w|q_x||drive|:
      lag_behind_production_x = transport_part_x + factor_x
      (this module writes closure_two_term = left side minus the sum of the two terms).
Phase differences are wrapped to [-180, 180) degrees (`channel_moments.wrap`). The last term of each chain is the band
mean of arg(drive) - arg(q_x), the phase of the drive relative to the flux; with r_c = -D/q the budget gives
(ikU + r_c) q = drive - storage, so it equals the phase of ikU + r_c up to the finite-sample storage.

The kh = 2 values are recomputed for each of R1-R6 and R7 with `lag_decomposition.stats`; the medians over R1-R6 are
compared with lag_decomposition.json (largest difference written). The wavenumber sweep and the heated wall at
twelve wavenumbers have one realization each, so their two-term closure is computed from lag_decomposition.json.
Output: results/lag_two_term_closure.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from removal_relaxation import partner  # noqa: E402
from lag_decomposition import stats  # noqa: E402

KEYS = ('lag_behind_shear_production', 'shear_against_total_production', 'transport_part_shear_weight', 'factor_shear_weight',
        'closure_of_split', 'lag_behind_production_x', 'transport_part_x', 'factor_x', 'factor_uniform_local_rate_x',
        'factor_uniform_band_rate_x')


def main():
    archived = json.loads((C.OUT / 'lag_decomposition.json').read_text())
    per = {}
    for label, run in C.realizations(include_double=True):
        cases = run.cases(); w = run.band()
        for name in C.MODULATED:
            s = stats(run, cases[name], cases[partner(name)], w)
            row = {k: s[k] for k in KEYS}
            row['closure_two_term'] = s['lag_behind_production_x'] - (s['transport_part_x'] + s['factor_x'])
            per.setdefault(name, {})[label] = row
    kh2, worst = {}, dict(three=0.0, two=0.0, archive=0.0)
    for name, rows in per.items():
        six = [rows[f'R{j}'] for j in range(1, 7)]
        e = dict(per_realization=rows)
        for key in KEYS + ('closure_two_term',):
            e[key] = C.summarize([r[key] for r in six])
            if key in archived['kh2'][name]:
                d = abs(e[key]['median'] - archived['kh2'][name][key]['median'])
                worst['archive'] = max(worst['archive'], d)
        e['sum_of_medians_three_term'] = sum(e[k]['median'] for k in ('shear_against_total_production', 'transport_part_shear_weight', 'factor_shear_weight'))
        e['sum_of_medians_two_term'] = e['transport_part_x']['median'] + e['factor_x']['median']
        worst['three'] = max(worst['three'], max(abs(r['closure_of_split']) for r in rows.values()))
        worst['two'] = max(worst['two'], max(abs(r['closure_two_term']) for r in rows.values()))
        kh2[name] = e
    sweeps = {}
    for directory, block in archived['wavenumber'].items():
        sweeps[directory] = {}
        for name, r in block.items():
            v = lambda k: r[k]['value']
            sweeps[directory][name] = dict(kh=r['kh'], lag_behind_production_x=v('lag_behind_production_x'), transport_part_x=v('transport_part_x'),
                                           factor_x=v('factor_x'), closure_two_term=v('lag_behind_production_x') - (v('transport_part_x') + v('factor_x')),
                                           closure_of_split=v('closure_of_split'))
            worst['two'] = max(worst['two'], abs(sweeps[directory][name]['closure_two_term']))
    out = dict(definition=__doc__, kh2=kh2, wavenumber=sweeps,
               largest_closure=dict(three_term_deg=worst['three'], two_term_deg=worst['two'],
                                    largest_difference_of_recomputed_median_from_archive=worst['archive']))
    C.dump(C.OUT / 'lag_two_term_closure.json', out)
    print(json.dumps(out['largest_closure'], indent=1))
    for name in C.MODULATED:
        e = kh2[name]
        print(f"{name:9s} shear chain {e['lag_behind_shear_production']['median']:7.3f} = {e['shear_against_total_production']['median']:+.3f} "
              f"{e['transport_part_shear_weight']['median']:+.3f} {e['factor_shear_weight']['median']:+.3f}; total chain "
              f"{e['lag_behind_production_x']['median']:7.3f} = {e['transport_part_x']['median']:+.3f} {e['factor_x']['median']:+.3f}; "
              f"closures {max(abs(r['closure_of_split']) for r in e['per_realization'].values()):.1e} {max(abs(r['closure_two_term']) for r in e['per_realization'].values()):.1e}")


if __name__ == '__main__':
    main()
