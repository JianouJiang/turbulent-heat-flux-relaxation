"""Spread between the nine budget databases of the two removal rates on their local scales and in wall units, at one
height, against y+ and against y/h (Figure 3(h)).

kasagi_database.py stores the spread profiles of the streamwise rate on three scales against y+ (spread__uu,
spread__k, spread__wall): at each height of a fixed grid, max/min - 1 over the databases whose half height exceeds it,
when at least three do. This module applies the same rule, unchanged, to the profiles that kasagi_database.npz stores
for every database (c_x, c_x_on_k, rate_x_wall_units_1e3, c_y, rate_y_wall_units_1e3 against y and y_over_h), and
  * checks that it reproduces the three streamwise spread profiles of kasagi_database.npz (largest difference written;
    it must be below 1e-12: the stored c_x comes from the terms of stress_budget_similarity.py and the spread from the
    scalings of rate_laws_and_prediction.py, equal to round-off);
  * adds the wall-normal rate on its local scale <vv>/nu_t (c_y = r_y nu_t/<vv>) and in wall units;
  * adds the same five spreads against y/h, on a grid of y/h from 0.002 to 0.45 with the same rule (a database enters
    at y/h below one half).
The maximum of each spread over 5 <= y+ <= 30 (inner grid) is written beside the layer spreads of kasagi_database.json
(spreads, obtained with `rate_laws_and_prediction.spread_of`; the two need not agree to the last digit because the
heights differ). The heights of the inner grid inside 5 <= y+ <= 30 are written too (plotted_heights_5_30): Figure
3(h) draws the spreads on them, and its caption quotes the maxima over them (max_over_5_30_inner_grid), not the values
of kasagi_database.json on its own 25 heights.

Also written, the support of every range that Figure 3 states (fig03_supports): the extrema of the plotted profiles
over each database's own grid points (y+ below half its Re_tau, as Figure 3 draws them), with the database and height
of each extremum, beside the same statistic at the reporting heights (tables of kasagi_database.json and
stress_budget_similarity.json):
  * c_x and the measured rate over the rate from the <uu> budget, 5 <= y+ <= 30: on the grid points of the nine, and
    at the five heights of kasagi_database.json:summary (the values of Table II);
  * the variation across the layer (max/min - 1 over databases and heights) of c_x on <uu>/eps and of c_x k/<uu>, the
    coefficient on eps/k: on the grid points of the nine, at the five heights for the nine (each profile interpolated
    linearly in y+), and at the five heights for the eight of rate_laws_and_prediction.json:rate_laws.tables;
  * the wall-normal rate over the removal rate of -<uv> (ratio_y), 10 <= y+ <= 60 and 100 <= y+ <= 150: on the grid
    points of the nine, and at the reporting heights of stress_budget_similarity.json (10, 15, 20, 30, 40, 60;
    100, 150) for its eight databases.

Outputs: results/rate_spreads.{json,npz}.
"""
from pathlib import Path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import channel_moments as C  # noqa: E402  (paths only)

RES = C.OUT
NAMES = ['K180', 'K395', 'K640', 'H500', 'H1000', 'H2000', 'H5000', 'present', 'Kasagi150']   # the nine of kasagi_database.py
SCALES = (('uu', 'c_x', 'streamwise rate on <uu>/eps'), ('k', 'c_x_on_k', 'streamwise rate on k/eps'),
          ('wall', 'rate_x_wall_units_1e3', 'streamwise rate in wall units'),
          ('vv_nut', 'c_y', 'wall-normal rate on <vv>/nu_t'), ('wall_y', 'rate_y_wall_units_1e3', 'wall-normal rate in wall units'))
INNER = np.geomspace(3.0, 1500.0, 80)          # the grid of kasagi_database.npz
OUTER = np.geomspace(0.002, 0.45, 80)


def extremes(z, key, lo, hi):
    """Smallest and largest value of a profile of Fig. 3 over the grid points with lo <= y+ <= hi of the nine databases,
    each where y+ is below half its Re_tau (as Fig. 3 draws it), with the database and the height of each extremum."""
    small = large = None
    for n in NAMES:
        y, v, re = z[f'{n}__y'], z[f'{n}__{key}'], float(z[f'{n}__re'])
        m = (y >= lo) & (y <= hi) & (y < 0.5 * re) & np.isfinite(v)
        if not m.any():
            continue
        j = np.where(m)[0]
        a, b = j[np.argmin(v[j])], j[np.argmax(v[j])]
        if small is None or v[a] < small[0]:
            small = (float(v[a]), n, float(y[a]))
        if large is None or v[b] > large[0]:
            large = (float(v[b]), n, float(y[b]))
    return dict(min=small[0], min_at=dict(database=small[1], y_plus=small[2]),
                max=large[0], max_at=dict(database=large[1], y_plus=large[2]))


def at_heights(z, key, names, heights):
    """Each database's profile interpolated linearly in y+ to the given heights."""
    out = []
    for n in names:
        y, v = z[f'{n}__y'], z[f'{n}__{key}']
        o = np.argsort(y)
        out += [float(x) for x in np.interp(heights, y[o], v[o])]
    return out


def supports(z, kasagi, similarity, rate_laws):
    near = list(kasagi['near'])
    pts = list(similarity['points'])
    tb = similarity['tables']['ratio_y']
    at8 = lambda lo, hi: [v for db in tb for i, p in enumerate(pts) if lo <= p <= hi and i < len(tb[db]) and tb[db][i] is not None
                          for v in [tb[db][i]]]
    k9_grid = [float(v) for n in NAMES for y, v, re in [(z[f'{n}__y'], z[f'{n}__c_x_on_k'], float(z[f'{n}__re']))]
               for v in v[(y >= 5) & (y <= 30) & (y < 0.5 * re) & np.isfinite(v)]]
    k9_near = at_heights(z, 'c_x_on_k', NAMES, near)
    t7 = rate_laws['rate_laws']['tables']['x k/eps']
    k8_near = [t7[db][i] for db in t7 for i in range(len(near))]
    cx_grid = extremes(z, 'c_x', 5, 30)
    var = lambda v: max(v) / min(v) - 1
    return dict(
        reporting_heights_streamwise=near,
        reporting_heights_wall_normal=[p for p in pts if 10 <= p <= 60],
        reporting_heights_wall_normal_outer=[p for p in pts if 100 <= p <= 150],
        c_x_5_30_grid=cx_grid,
        c_x_5_30_reporting_heights_nine=kasagi['summary']['c_x_buffer_nine'],
        measured_over_expression_5_30_grid=extremes(z, 'measured_over_expression', 5, 30),
        measured_over_expression_5_30_reporting_heights_nine=kasagi['summary']['measured_over_expression_buffer_nine'],
        c_x_variation_5_30_grid_nine=cx_grid['max'] / cx_grid['min'] - 1,
        c_x_variation_5_30_reporting_heights_nine=kasagi['summary']['c_x_buffer_nine'][1] / kasagi['summary']['c_x_buffer_nine'][0] - 1,
        c_x_on_k_variation_5_30_grid_nine=var(k9_grid),
        c_x_on_k_variation_5_30_reporting_heights_nine=var(k9_near),
        c_x_on_k_variation_5_30_reporting_heights_eight_rate_laws=var(k8_near),
        ratio_y_10_60_grid=extremes(z, 'ratio_y', 10, 60),
        ratio_y_10_60_reporting_heights_eight=[min(at8(10, 60)), max(at8(10, 60))],
        ratio_y_100_150_grid=extremes(z, 'ratio_y', 100, 150),
        ratio_y_100_150_reporting_heights_eight=[min(at8(100, 150)), max(at8(100, 150))])


def spread(z, key, grid, coord):
    out = []
    for p in grid:
        v = []
        for n in NAMES:
            re = float(z[f'{n}__re'])
            limit = 0.5 * re if coord == 'y' else 0.5
            if p < limit:
                v.append(np.interp(p, z[f'{n}__{coord}'], z[f'{n}__{key}']))
        out.append(max(v) / min(v) - 1 if len(v) >= 3 else np.nan)
    return np.array(out)


def main():
    z = np.load(RES / 'kasagi_database.npz', allow_pickle=False)
    kasagi = json.loads((RES / 'kasagi_database.json').read_text())
    similarity = json.loads((RES / 'stress_budget_similarity.json').read_text())
    rate_laws = json.loads((RES / 'rate_laws_and_prediction.json').read_text())
    assert np.array_equal(z['spread__y'], INNER)
    arrays = dict(y_plus=INNER, y_over_h=OUTER)
    check = {}
    for tag, key, _ in SCALES:
        arrays[f'inner__{tag}'] = spread(z, key, INNER, 'y')
        arrays[f'outer__{tag}'] = spread(z, key, OUTER, 'y_over_h')
        if f'spread__{tag}' in z.files:
            ref = z[f'spread__{tag}']
            both = np.isfinite(ref) & np.isfinite(arrays[f'inner__{tag}'])
            assert np.array_equal(np.isfinite(ref), np.isfinite(arrays[f'inner__{tag}']))
            check[tag] = float(np.max(np.abs(ref[both] - arrays[f'inner__{tag}'][both])))
    assert all(v < 1e-12 for v in check.values()), check     # c_x from the similarity terms, the spread from the scalings: round-off only
    m = (INNER >= 5) & (INNER <= 30)
    layer = {tag: float(np.nanmax(arrays[f'inner__{tag}'][m])) for tag, _, _ in SCALES}
    kasagi_layer = {'uu': kasagi['spreads']['x <uu>/eps|5-30|nine'], 'k': kasagi['spreads']['x k/eps|5-30|nine'],
                 'wall': kasagi['spreads']['x wall units (x1e3)|5-30|nine'], 'vv_nut': kasagi['spreads']['y nu_t/<vv>|5-30|nine'],
                 'wall_y': kasagi['spreads']['y wall units (x1e3)|5-30|nine']}
    mo = (OUTER >= 0.05) & (OUTER <= 0.3)
    outer_layer = {tag: float(np.nanmax(arrays[f'outer__{tag}'][mo])) for tag, _, _ in SCALES}
    out = dict(definition=__doc__, names=NAMES, scales={tag: label for tag, _, label in SCALES},
               reproduces_kasagi_spread_profiles_largest_difference=check,
               max_over_5_30_inner_grid=layer, plotted_heights_5_30=[float(v) for v in INNER[m]],
               kasagi_layer_spread_5_30=kasagi_layer,
               max_over_y_over_h_0p05_0p3_outer_grid=outer_layer, fig03_supports=supports(z, kasagi, similarity, rate_laws))
    (RES / 'rate_spreads.json').write_text(json.dumps(out, indent=1) + '\n')
    np.savez_compressed(RES / 'rate_spreads.npz', **arrays)
    print('reproduces the spread profiles of kasagi_database.npz, largest difference:', check)
    for tag, _, label in SCALES:
        print(f'{label:34s} max over 5<=y+<=30 {100 * layer[tag]:6.1f}% (kasagi_database.json layer {100 * kasagi_layer[tag]:6.1f}%); '
              f'max over 0.05<=y/h<=0.3 {100 * outer_layer[tag]:6.1f}%')
    for key, v in out['fig03_supports'].items():
        print(f'{key}: {v}')


if __name__ == '__main__':
    main()
