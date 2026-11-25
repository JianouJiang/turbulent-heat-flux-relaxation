"""Removal-rate coefficients of the present DNS with its own accumulated dissipation rate.

The later runs accumulate the dissipation rate of k (`eps_k`, used by `channel_moments.epsilon_of`), so the
coefficient of the streamwise removal rate of the uniform-heat-flux scalar, c_x = r_x <uu>/eps, and that of the
wall-normal rate, c_y = r_y nu_t/<vv>, need no dissipation rate from another simulation:

  * long_waves                         Re_tau = 180, continuation of R1;
  * wall_twelve_wavenumbers_fine_grid  Re_tau = 180, refined grid;
  * small_box                          Re_tau = 180, box of half the size;
  * re_tau_395_blocks_1_16             Re_tau = 395, blocks 1-16 (36 h/u_tau), whose uniform-heat-flux scalar was
                                       still approaching its stationary state; its removal rate is a ratio of terms
                                       of the same scalar;
  * re_tau_395                         Re_tau = 395, blocks 1-32 (72 h/u_tau), the full sample.

The definitions are those of the validation modules, applied unchanged: the range over the grid points of
5 <= y+ <= 30 is `short_run_validation.rate_law` (which wrote the refined-grid and small-box ranges of
results/short_run_validation.json); the values at y+ = 5, 10, ..., 150 are `re_tau_395_validation.own_coefficients`
(which wrote rates.cx_present of results/validation_re_tau_395*.json). Both are recomputed here and compared with
those files (key `checks`). The full profiles against y+ and y/h, lower wall, are written for Figure 3.

Outputs: results/own_dissipation_rates.{json,npz}.
"""
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from short_run_validation import rate_law  # noqa: E402
from re_tau_395_validation import own_coefficients, PTS  # noqa: E402

RUNS = (('long_waves', 'Re_tau = 180, continuation of R1'), ('wall_twelve_wavenumbers_fine_grid', 'Re_tau = 180, refined grid'),
        ('small_box', 'Re_tau = 180, small box'), ('re_tau_395_blocks_1_16', 'Re_tau = 395, blocks 1-16 (36 h/u_tau)'),
        ('re_tau_395', 'Re_tau = 395, blocks 1-32 (72 h/u_tau)'))


def main():
    out, prof = {}, {}
    short = json.loads((C.OUT / 'short_run_validation.json').read_text())
    first_half = json.loads((C.OUT / 'validation_re_tau_395_blocks_1_16.json').read_text())
    full = json.loads((C.OUT / 'validation_re_tau_395.json').read_text())
    for tag, label in RUNS:
        run = C.Run(C.RUNS / tag)
        f = run.cases(keys=['F1_A'])['F1_A']
        law = rate_law(run, {'F1_A': f})
        (cx, cy), src = own_coefficients(run, f)
        eps, _ = C.epsilon_of(run, f)
        m = run.lower; y = run.yp[m]
        S = np.gradient(f['U'][m], y)
        nut = np.clip(-f['R'][0, 1][m] * S / (S ** 2 + 1e-12), 0, None)
        with np.errstate(divide='ignore', invalid='ignore'):
            cxp = (C.local_rate(f, 0).real * f['R'][0, 0] / eps)[m]
            cyp = (C.local_rate(f, 1).real[m] / run.re) * nut / f['R'][1, 1][m]
        o = np.argsort(y)
        prof[f'{tag}__y'] = y[o]; prof[f'{tag}__y_over_h'] = y[o] / run.re
        prof[f'{tag}__c_x'] = cxp[o]; prof[f'{tag}__c_y'] = cyp[o]; prof[f'{tag}__re'] = np.array(run.re)
        out[tag] = dict(label=label, re_tau=run.re, dissipation=src, c_x_grid_range_5_30=law['range'],
                        c_x_at=dict(zip(map(str, PTS), cx)), c_y_at=dict(zip(map(str, PTS), cy)),
                        c_x_at_range_5_30=[min(cx[:5]), max(cx[:5])])
    checks = {}
    for tag, key, sub in (('wall_twelve_wavenumbers_fine_grid', 'fine_grid', 'fine'), ('small_box', 'small_box', 'small')):
        ref = short[key][sub]['rate_law']['range']
        checks[tag] = dict(archived=ref, here=out[tag]['c_x_grid_range_5_30'],
                           largest_difference=float(np.max(np.abs(np.subtract(ref, out[tag]['c_x_grid_range_5_30'])))))
    checks['re_tau_395_blocks_1_16'] = dict(archived=first_half['rates']['cx_present'], here=[out['re_tau_395_blocks_1_16']['c_x_at'][str(p)] for p in PTS],
                                      largest_difference=float(np.max(np.abs(np.subtract(first_half['rates']['cx_present'],
                                                                [out['re_tau_395_blocks_1_16']['c_x_at'][str(p)] for p in PTS])))))
    checks['re_tau_395'] = dict(archived=full['rates']['cx_present'], here=[out['re_tau_395']['c_x_at'][str(p)] for p in PTS],
                              largest_difference=float(np.max(np.abs(np.subtract(full['rates']['cx_present'],
                                                        [out['re_tau_395']['c_x_at'][str(p)] for p in PTS])))))
    C.dump(C.OUT / 'own_dissipation_rates.json', dict(definition=__doc__, points=PTS, runs=out, checks=checks))
    np.savez_compressed(C.OUT / 'own_dissipation_rates.npz', **prof)
    for tag, _ in RUNS:
        r = out[tag]
        print(f"{tag:18s} c_x 5-30 grid {r['c_x_grid_range_5_30'][0]:.6f}-{r['c_x_grid_range_5_30'][1]:.6f}; at points {r['c_x_at_range_5_30'][0]:.4f}-{r['c_x_at_range_5_30'][1]:.4f} ({r['dissipation']})")
    print(json.dumps(checks)[:600])


if __name__ == '__main__':
    main()
