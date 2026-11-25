"""The signed balance of both heat-flux components, term by term (Section S3 of the Supplemental Material).

Whether pressure and dissipation remove the streamwise and wall-normal fluxes is answered only in part by the fraction
of heights over which a term opposes the flux (`removal_relaxation.signs`): that fraction gives neither the size of
the term nor the closure of the budget. This module therefore reduces every term of the heat-flux budget (Eq. (1) of
the paper) for named cases with one linear functional, so that the reduced terms add exactly.

Cases: realization R1 (seed 707101) at Re_tau = 180, heating wavenumber kh = 2, the prescribed profile m = 1 (dev1)
and the periodically heated wall (wall_dev), both non-zero components i = x, y; the same reduction for R2-R6 gives
the range of the imbalance. Terms (complex amplitudes of exp(ikx), from channel_moments.heat_flux_budget):

  A_i  = storage + advection, the measured left side of Eq. (1) ('storage_advection');
         advection = U dq_i/dx + V dq_i/dy = ik U q_i + V dq_i/dy (V, the plane mean of v, vanishes to round-off);
         storage   = A_i - advection, the time derivative over the averaging window, from the accumulated products
                     of the fields with their time derivatives;
  P_i  = production: by the mean temperature gradient, -<u_i u_j> dT/dx_j ('gradient_production'), and by the mean
         velocity gradient, -q_j dU_i/dx_j (for x the shear production p_S = -S q_y; for y it vanishes);
  T_i  = turbulent transport ('D_t') and molecular transport ('D_m');
  F_i  = covariance of the source with the velocity ('F');
  D_i  = removal term in the force form (channel_moments.removal): pressure force of the rapid, slow and harmonic
         pressures (rapid + slow = volume + wall-reflection parts, checked to round-off) and minus the
         cross-dissipation;
  e_i  = A_i - P_i - T_i - F_i - D_i, the imbalance of the force-form budget (as response_profiles.signed_rate_ratios).

Reduction over the band 5 <= y+ <= 60 of the lower wall with the cell-width weights w of channel_moments.Run.band:
      c(X) = <q_i, X>_w / N_i,   <a, b>_w = sum w conj(a) b,   N_i = -Re <q_i, D_i>_w  (> 0),
so Re c(D_i) = -1 and, by linearity, c(storage) + c(advection) = c(P_i) + c(T_i) + c(F_i) + c(D_i) + c(e_i) in real
and imaginary parts (checked to round-off). Re c(X) is the signed contribution of X to the decay of the band norm of
q_i in units of the band removal: positive supplies flux, negative removes it; Re c(part) of a removal part is minus
its share of the band removal (`share_*` of removal_relaxation.json, there as a median over R1-R6). Im c(X) is the part
of X a quarter-wave out of phase with the flux; c(advection) = ik sum w U |q_i|^2 / N_i is imaginary because U is real.
Also: the profile norms ||e_i||_w/||D_i||_w of the force-form imbalance and ||res_i||_w/||D_i||_w of the stored
residual (pressure scrambling plus pressure diffusion in place of the pressure force), over the same band.

Sign fractions (the statistic of `removal_relaxation.signs`, Table S4), recomputed here from the same moments with the
mask and the weights written out, so that the recipe printed in the Supplemental Material is checked:
  cells of the lower half-channel with  SIGN_YPLUS_MIN < y+ < SIGN_RE_FRACTION Re_tau;  a removal part X opposes the
  flux q_i at a cell where Re(conj(q_i) X) < 0; the two fractions of removal_relaxation.py weight the opposing cells
  by the cell width dy ('height') and by dy |q_i|^2 ('flux_weighted'); a third weighting, dy |q_i|, is computed only to
  show that the weighting changes the numbers. For every case at kh = 2 and its uniform member, both components and
  the five parts (rapid, slow, harmonic, dissipation, total), the fractions of R1-R6 are compared with the median, min
  and max of removal_relaxation.json (opposes_flux) and must agree to 1e-12; `removal_relaxation.signs` itself is
  also called on the same cases and must give the same numbers.

Outputs: results/signed_balance.{json,md}.
Usage:  python3 src/signed_balance.py
"""
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import removal_relaxation as REMOVAL  # noqa: E402

SIGN_YPLUS_MIN = 0.5
SIGN_RE_FRACTION = 0.98
SIGN_PARTS = ('rapid', 'slow', 'harmonic', 'dissipation', 'total')
CASES = ('dev1', 'wall_dev')
COMP = ((0, 'x'), (1, 'y'))
ROWS = ('storage', 'advection', 'production_gradient', 'production_velocity', 'transport_turbulent',
        'transport_molecular', 'source', 'rapid', 'slow', 'harmonic', 'dissipation', 'imbalance')
LEFT = ('storage', 'advection')
TOL = 1e-10


def terms(run, f, key, i):
    """Every term of the heat-flux budget for flux component i of one case (lower and upper half; profiles over y)."""
    q = f['q'][i]
    V = run.moments(key)['u'][1]                        # plane mean of v: zero to round-off in the channel
    adv = 1j * f['k'] * f['U'] * q + V * C.gradient(q, run.y)
    A = f['storage_advection'][i]
    P = f['pressure']
    t = dict(storage=A - adv, advection=adv,
             production_gradient=f['gradient_production'][i],
             production_velocity=f['mean_velocity_production_other'][i] + (f['p_s'] if i == 0 else 0.0),
             transport_turbulent=f['D_t'][i], transport_molecular=f['D_m'][i], source=f['F'][i],
             rapid=P['r']['force'][i], slow=P['s']['force'][i], harmonic=P['h']['force'][i], dissipation=-f['epsilon'][i])
    D = C.removal(f, i)
    assert np.max(np.abs(t['rapid'] + t['slow'] + t['harmonic'] + t['dissipation'] - D)) <= TOL * np.max(np.abs(D))
    assert np.max(np.abs(C.production(f, i) - t['production_gradient'] - t['production_velocity'])) <= TOL * np.max(np.abs(D))
    t['imbalance'] = A - sum(t[n] for n in ROWS[2:11])
    return t, q, D, float(np.max(np.abs(V)))


def reduce_case(run, f, key, i):
    w = run.band(); idx = w > 0
    t, q, D, vmax = terms(run, f, key, i)
    N = -float(np.real(np.sum(w * np.conj(q) * D)))
    assert N > 0
    c = {n: complex(np.sum(w * np.conj(q) * t[n]) / N) for n in ROWS}
    left = c['storage'] + c['advection']
    right = sum(c[n] for n in ROWS[2:])
    assert abs(left - right) <= 1e-9, (left, right)
    removal = sum(c[n] for n in ('rapid', 'slow', 'harmonic', 'dissipation'))
    assert abs(removal.real + 1.0) <= 1e-12
    res = f['budget_residual'][i]
    out = dict(case=key, component='xy'[i], kh=float(f['k']), N=N, band_rate=N / float(np.sum(w * np.abs(q) ** 2)),
               terms={n: dict(real=v.real, imag=v.imag) for n, v in c.items()},
               removal=dict(real=removal.real, imag=removal.imag),
               left_minus_right=abs(left - right),
               imbalance_force_over_removal=float(C.norm(w[idx], t['imbalance'][idx]) / C.norm(w[idx], D[idx])),
               residual_stored_over_removal=float(C.norm(w[idx], res[idx]) / C.norm(w[idx], D[idx])),
               max_abs_plane_mean_v=vmax)
    return out


def sign_fractions(run, f):
    """The fractions of `removal_relaxation.signs`, with the mask and the weights written out (and the dy|q| weighting
    beside them)."""
    m = run.lower & (run.yp > SIGN_YPLUS_MIN) & (run.yp < SIGN_RE_FRACTION * run.re)
    dy = run.hc[m]
    out = {}
    for i, c in COMP:
        q = f['q'][i][m]
        parts = dict(C.removal_parts(f, i), total=C.removal(f, i))
        for name in SIGN_PARTS:
            opp = np.real(np.conj(q) * parts[name][m]) < 0
            for tag, wt in (('height', dy), ('flux_weighted', dy * np.abs(q) ** 2), ('magnitude_weighted', dy * np.abs(q))):
                out[f'{name}_{c}_{tag}'] = float(np.sum(wt * opp) / np.sum(wt))
    return out


def main():
    out = dict(definition=__doc__, band=[5.0, 60.0], realization_table='R1', cases=list(CASES), rows=list(ROWS),
               R1={}, R1_R6={},
               sign_mask=dict(y_plus_min=SIGN_YPLUS_MIN, re_tau_fraction_max=SIGN_RE_FRACTION,
                              opposes='Re(conj(q_i) X) < 0', weights=dict(height='dy', flux_weighted='dy |q_i|^2',
                                                                          magnitude_weighted='dy |q_i| (not used by removal_relaxation.py)'),
                              statistic='per case, component and part: min, median and max over R1-R6'))
    per, signs = {}, {}
    sign_cases = C.UNIFORM + C.MODULATED
    for label, run in C.realizations():
        cs = run.cases(keys=list(sign_cases))
        for key in CASES:
            for i, c in COMP:
                r = reduce_case(run, cs[key], key, i)
                per.setdefault(f'{key}|{c}', {})[label] = r
                if label == 'R1':
                    out['R1'][f'{key}|{c}'] = r
        for key in sign_cases:
            mine = sign_fractions(run, cs[key])
            theirs = REMOVAL.signs(run, cs[key])
            for k, v in theirs.items():
                assert abs(mine[k] - v) <= 1e-12, (label, key, k, mine[k], v)
            signs.setdefault(key, {})[label] = mine
        print(f'{label}: done', flush=True)
    archived = json.loads((C.OUT / 'removal_relaxation.json').read_text())['opposes_flux']
    sign_summary, n_compared = {}, 0
    for key, rows in signs.items():
        sign_summary[key] = {}
        for k in rows['R1']:
            s = C.summarize([rows[f'R{j}'][k] for j in range(1, 7)])
            sign_summary[key][k] = s
            if not k.endswith('magnitude_weighted'):
                a = archived[key][k]
                assert all(abs(s[t] - a[t]) <= 1e-12 for t in ('median', 'min', 'max')), (key, k, s, a)
                n_compared += 1
    out['signs'] = sign_summary
    out['signs_agree_with_removal_relaxation'] = dict(statistics_compared=n_compared, tolerance=1e-12, agree=True)
    for name, rows in per.items():
        summary = {}
        for q in ('imbalance_force_over_removal', 'residual_stored_over_removal'):
            summary[q] = C.summarize([r[q] for r in rows.values()])
        for part in ('real', 'imag'):
            summary[f'imbalance_projection_{part}'] = C.summarize([r['terms']['imbalance'][part] for r in rows.values()])
        summary['band_rate'] = C.summarize([r['band_rate'] for r in rows.values()])
        out['R1_R6'][name] = summary
    C.dump(C.OUT / 'signed_balance.json', out)
    lines = ['# Signed balance of both heat-flux components (R1, Re_tau = 180, kh = 2)', '',
             'c(X) = <q_i, X>_w / N_i over 5 <= y+ <= 60 (lower wall, cell-width weights), N_i = -Re <q_i, D_i>_w; '
             'Re c(removal) = -1. Left: storage + advection; right: the other rows. Force form of the pressure term.', '']
    head = '| term | ' + ' | '.join(f'{k} {c} (Re, Im)' for k in CASES for _, c in COMP) + ' |'
    lines += [head, '|' + '---|' * (1 + len(CASES) * 2)]
    for n in ROWS:
        cells = []
        for key in CASES:
            for _, c in COMP:
                v = out['R1'][f'{key}|{c}']['terms'][n]
                cells.append(f"{v['real']:+.4f}, {v['imag']:+.4f}")
        lines.append(f'| {n} | ' + ' | '.join(cells) + ' |')
    lines += ['', '| case | band rate (u_tau/h) | ||e||/||D|| force | ||res||/||D|| stored | R1-R6 range, force | R1-R6 range, stored |',
              '|---|---|---|---|---|---|']
    for name, s in out['R1_R6'].items():
        r1 = out['R1'][name]
        lines.append(f"| {name} | {r1['band_rate']:.4f} | {r1['imbalance_force_over_removal']:.6f} | "
                     f"{r1['residual_stored_over_removal']:.6f} | {s['imbalance_force_over_removal']['min']:.6f}-"
                     f"{s['imbalance_force_over_removal']['max']:.6f} | {s['residual_stored_over_removal']['min']:.6f}-"
                     f"{s['residual_stored_over_removal']['max']:.6f} |")
    lines += ['', '## Sign fractions (removal_relaxation.signs), recomputed with the mask and weights written out', '',
              f"Mask: lower half, {SIGN_YPLUS_MIN} < y+ < {SIGN_RE_FRACTION} Re_tau; opposes: Re(conj(q_i) X) < 0. "
              f"{n_compared} statistics (median, min, max over R1-R6 of the dy and dy|q|^2 fractions) agree with "
              'removal_relaxation.json to 1e-12; removal_relaxation.signs gives the same numbers on every case.', '',
              '| case, part, component | dy: min-max | dy|q|: min | dy|q|^2: min |', '|---|---|---|---|']
    for key, part, c in (('wall_dev', 'rapid', 'y'), ('wall_dev', 'harmonic', 'y'), ('ref8', 'total', 'y'), ('dev1', 'rapid', 'y')):
        s = sign_summary[key]
        lines.append(f"| {key}, {part}, {c} | {s[f'{part}_{c}_height']['min']:.6f}-{s[f'{part}_{c}_height']['max']:.6f} | "
                     f"{s[f'{part}_{c}_magnitude_weighted']['min']:.6f} | {s[f'{part}_{c}_flux_weighted']['min']:.6f} |")
    (C.OUT / 'signed_balance.md').write_text('\n'.join(lines) + '\n')
    print('wrote results/signed_balance.{json,md}')


if __name__ == '__main__':
    main()
