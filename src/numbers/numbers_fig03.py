"""Numbers printed with Figure 3 (removal rates under uniform heating, nine databases), from
results/kasagi_database.json (kasagi_database.py) and, for the present DNS with its own dissipation rate (drawn
separately from the envelope), results/own_dissipation_rates.json.

The tables of kasagi_database.json reproduce those of stress_budget_similarity.json for the eight databases
(largest difference 0); the ninth is Kasagi, Tomita & Kuroda (1992). s_d is the weighted dissipation
(1 + 1/Pr)/2 eps_11/eps, s_p = -phi_11/(2 eps), s_x2 = s_d + 2 s_p; index 2 is y+ = 15.

Supports. The ranges of c_x and of the measured over the budget rate are the values at the five reporting heights of
kasagi_database.json (key near, printed through nRaHeights); the five spreads of panel (h) are the maxima over the
heights at which panel (h) draws them, 5 <= y+ <= 30 on the plotted grid of kasagi_database.json
(rate_spreads.json:max_over_5_30_inner_grid), not the layer spreads of kasagi_database.json on its own 25 heights
(35.6% and 28.2% there for the streamwise rate in wall units and the wall-normal rate on <vv>/nu_t, against 34.8%
and 26.9% plotted).
"""
F = 'kasagi_database.json'
OWN = 'own_dissipation_rates.json'
SP = 'rate_spreads.json'
pct = lambda v: f'{100 * v:.1f}'
heights = lambda v: ', '.join(str(int(x)) for x in v[:-1]) + ' and ' + str(int(v[-1]))

ENTRIES = [
    dict(name='nRaHeights', file=F, key='near', fmt=heights,
         note='the five reporting heights y+ of kasagi_database.json and Table II at which nRaCxNine and nRaRatioNine are taken (text: "5, 10, 15, 20 and 30")'),
    dict(name='nRaCxNine', file=F, key='summary/c_x_buffer_nine', fmt='{:.2f}',
         note='c_x at the five reporting heights y+ = 5, 10, 15, 20, 30, nine databases (range)'),
    dict(name='nRaFactorNine', file=F, key='summary/c_x_buffer_factor_nine', fmt='{:.2f}',
         note='largest over smallest c_x in 5 <= y+ <= 30, nine databases'),
    dict(name='nRaRatioNine', file=F, key='summary/measured_over_expression_buffer_nine', fmt='{:.2f}',
         note='measured rate over the rate from the <uu> budget at the five reporting heights y+ = 5, 10, 15, 20, 30, nine databases (range)'),
    dict(name='nRaRatioNinth', file=F, key='summary/measured_over_expression_buffer_ninth', fmt='{:.2f}',
         note='same, Kasagi et al. 1992 alone (range)'),
    dict(name='nRaDissFifteen', file=F, key='tables/s_d/K395/2', fmt='{:.3f}',
         note='weighted dissipation (1+1/Pr)/2 eps_11/eps, Kawamura 395, y+ = 15'),
    dict(name='nRaPressFifteen', file=F, key=lambda d: -2 * d['tables']['s_p']['K395'][2], fmt='{:.3f}',
         note='signed pressure strain phi_11/eps, Kawamura 395, y+ = 15'),
    dict(name='nRaExprFifteen', file=F, key='tables/s_x2/K395/2', fmt='{:.3f}',
         note='rate from the <uu> budget in units of eps/<uu>, Kawamura 395, y+ = 15'),
    dict(name='nRaSpreadUu', file=SP, key='max_over_5_30_inner_grid/uu', fmt=pct,
         note='largest spread (max/min - 1) of r_x between nine databases at one plotted height of Fig. 3(h), on <uu>/eps, 5 <= y+ <= 30 (%)'),
    dict(name='nRaSpreadK', file=SP, key='max_over_5_30_inner_grid/k', fmt=pct,
         note='same, on k/eps (%)'),
    dict(name='nRaSpreadWall', file=SP, key='max_over_5_30_inner_grid/wall', fmt=pct,
         note='same, in wall units (%; 35.6 on the 25 heights of kasagi_database.json)'),
    dict(name='nRaSpreadCy', file=SP, key='max_over_5_30_inner_grid/vv_nut', fmt=pct,
         note='largest spread of the wall-normal rate between nine databases at one plotted height of Fig. 3(h), on <vv>/nu_t (c_y), 5 <= y+ <= 30 (%; 28.2 on the 25 heights of kasagi_database.json)'),
    dict(name='nRaSpreadCyWall', file=SP, key='max_over_5_30_inner_grid/wall_y', fmt=pct,
         note='same, wall-normal rate in wall units (%)'),
    # the present DNS with its own dissipation rate, drawn separately from the nine-database envelope (Fig. 3(a, e))
    dict(name='nRaOwnOneEighty', file=OWN, key=lambda d: tuple(d['runs']['long_waves']['c_x_grid_range_5_30']), fmt='{:.2f}',
         note='c_x over the grid points of 5 <= y+ <= 30, present DNS at Re_tau = 180 with its own dissipation rate (long_waves, continuation of R1) (range)'),
    dict(name='nRaOwnThreeNineFive', file=OWN, key=lambda d: tuple(d['runs']['re_tau_395']['c_x_grid_range_5_30']), fmt='{:.2f}',
         note='same, present DNS at Re_tau = 395 with its own dissipation rate (re_tau_395, blocks 1-32, 72 h/u_tau) (range); at 72 h its maximum 2.4226 lies above the nine-database envelope maximum 2.4073 (2.459 at 36 h)'),
]
