# Consistency check of the published closures (readings from the published figure)

## Quadratic form: our fitted coefficient against Fig. 8 of Abe and Suga (2001), case 2 (Re_tau = 180, Pr = 0.71)

What is compared. OURS: one coefficient C per run, fitted by least squares to both flux components of the uniform-heat-flux scalar over 5 <= y+ <= 60 (quadratic_form.json, runs/<run>/coefficient); and, like for like with their figure, the pointwise coefficient from each flux component separately on Kawamura's DNS at Re_tau = 180, Pr = 0.71 (quadratic_form.json, databases/K180). THEIRS: the pointwise coefficient of their Eq. (19) with tau_theta = k/eps deduced from <u theta> and from <v theta> in their Fig. 8 (p. 24) for their case 2 (LES, uniform internal source), digitized from the published plot over the windows below; a reading of a plot, not printed values. Same basis and normalisation (src/quadratic_form.py, basis).

| Nominal window | <u theta>, accepted columns (min-max) | <v theta>, accepted columns (min-max) |
|---|---|---|
| 0.05 <= y/delta <= 0.6 (beyond the near-wall rise) | 0.51-0.84 | 0.51-0.63 |
| 0.0278 <= y/delta <= 0.3333 (5 <= y+ <= 60 at Re_tau = 180) | 0.51-0.84 | 0.51-0.80 |
| 0.2 <= y/delta <= 0.6 | 0.72-0.84 | 0.58-0.63 |

Abscissa ticks found at y/delta = 0.199, 0.399, 0.499 (on tenths of the axis: True); first digitized column y/delta = 0.038; a common reading is assigned where the curves merge, at some columns out to y/delta = 0.117.

- from_u_theta, sampled in the DNS fitting band: first and last accepted columns at y+ = 6.9153, 59.9322.
- from_v_theta, sampled in the DNS fitting band: first and last accepted columns at y+ = 6.9153, 59.9322.
The plotted coefficient rises steeply wallward of those columns within the fitting band.
All comparisons below use the accepted columns in 0.0278 <= y/delta <= 0.3333 (5 <= y+ <= 60 at Re_tau = 180).

- long_waves: C = 0.6150: lower third of the range 0.51-0.84 (position 0.32); <v theta> values 0.51-0.80
- re_tau_395: C = 0.6043: lower third of the range 0.51-0.84 (position 0.29); <v theta> values 0.51-0.80
- re_tau_395_blocks_1_16: C = 0.5976: lower third of the range 0.51-0.84 (position 0.26); <v theta> values 0.51-0.80

Pointwise coefficient on Kawamura's DNS, Re_tau = 180 (y+: from <u theta> / from <v theta>): 5: 1.66 / 1.70; 10: 0.53 / 0.56; 15: 0.51 / 0.53; 20: 0.59 / 0.57; 30: 0.74 / 0.62; 40: 0.81 / 0.59; 60: 0.74 / 0.50. The second row gives the accepted plot readings inside the DNS fitting interval.

## Gradient diffusion

The two coded branches implement the Daly–Harlow form ({'a4_GGDH_PUB': True, 'a6_PRT_streamwise': True}). The reciprocal of Launder’s c_1theta = 3.2 is 0.3125, which rounds to the implemented 0.3.
Abe and Suga’s Fig. 7 gives a wall-normal coefficient near 0.3 for y/delta >= 0.1, and a streamwise coefficient more than 3 times as large.
Our streamwise peak divided by DNS ranges from 0.306 to 0.320 on 12 uniformly heated targets. Our uniform-control band amplitude ratios are long_waves 0.286, re_tau_395 0.302.
