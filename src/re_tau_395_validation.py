"""Validation of the run at Re_tau = 395 (`re_tau_395`, or a range of its blocks) on its uniform members only.

    python3 src/re_tau_395_validation.py <run> [scalar spin-up time before the first block, h/u_tau; default 12]

    python3 src/re_tau_395_validation.py re_tau_395
    python3 src/re_tau_395_validation.py re_tau_395_blocks_1_16
    python3 src/re_tau_395_validation.py re_tau_395_blocks_17_32 48      (also _17_24 48, _25_32 66, _25_28 66, _29_32 75)

Nothing of a modulated case is read here (their predictions were recorded first, predictions.py).

1. Velocity statistics against Moser, Kim & Mansour (1999, Re_tau = 392) and Kawamura (Re_tau = 395): largest
   difference over 1 <= y+ <= 0.95 Re_tau divided by the peak of the reference; the two references against each
   other for scale. Dissipation rate of k (accumulated in the run) against Kawamura's.
2. The uniform-heat-flux scalar against Kawamura (Pr = 0.71): mean temperature and both fluxes. The scalar started
   from zero <spin-up> h/u_tau before the first block of the run, so its mean is still approaching the stationary
   state: the run mean, the last block and the stationary profiles from a fit with one decay time
   (`short_run_validation.extrapolate`) are each compared. The bulk temperature of every block is written (the
   stationarity test of late_stationarity.py reads it).
3. Removal rates of the uniform-heat-flux scalar (ratios of terms of the same scalar, not affected by the approach
   to the stationary state): r_x <uu>/eps and r_y nu_t/<vv> at y+ = 5 ... 150, beside Kawamura at Re_tau = 395 and
   the six realizations at Re_tau = 180, and for the first and second halves of the blocks; the rate formed from the
   <uu> budget is in stress_budget_similarity.py.
4. Stationarity of every uniform member (bulk mean of the first block over the last), and closure of their
   heat-flux budgets.

Outputs: results/validation_<run>.{json,md}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402
from short_run_validation import budget_closure, extrapolate, peak_difference, uniform_profiles  # noqa: E402

PTS = (5, 10, 15, 20, 30, 40, 60, 100, 150)
KEYS_V = ('U', 'uu', 'vv', 'ww', 'uv')
KEYS_T = ('T', 'qx', 'qy')
MKM = DB.MOSER_KIM_MANSOUR
trapezoid = getattr(np, 'trapezoid', None) or np.trapz        # name of the rule in NumPy 2 and 1


def moser1999():
    """Mean velocity and Reynolds stresses of Moser, Kim & Mansour (1999) at Re_tau = 392, in wall units."""
    for name in ('chan395.means', 'chan395.reystress'):
        if not (MKM / name).is_file():
            raise FileNotFoundError(f'{MKM / name} is missing: run `python3 -I data/fetch_public_data.py moser_kim_mansour` first')
    a = np.loadtxt(MKM / 'chan395.means'); b = np.loadtxt(MKM / 'chan395.reystress')
    return dict(y=a[:, 1], U=a[:, 2], uu=b[:, 2], vv=b[:, 3], ww=b[:, 4], uv=b[:, 5], re=392.24)


def coefficients(y, rate_x, rate_y, uu, vv, uv, U, eps):
    """c_x = r_x <uu>/eps and c_y = r_y nu_t/<vv> at fixed wall distances (all inputs in wall units on y)."""
    S = np.gradient(U, y)
    nut = np.clip(-uv * S / (S ** 2 + 1e-12), 0, None)
    with np.errstate(divide='ignore', invalid='ignore'):
        cx = rate_x * uu / eps; cy = rate_y * nut / vv
    return [float(np.interp(p, y, np.nan_to_num(cx))) for p in PTS], [float(np.interp(p, y, np.nan_to_num(cy))) for p in PTS]


def own_coefficients(run, f):
    m = run.lower; y = run.yp[m]
    eps, src = C.epsilon_of(run, f)
    rx = C.local_rate(f, 0).real[m] / run.re; ry = C.local_rate(f, 1).real[m] / run.re
    return coefficients(y, rx, ry, f['R'][0, 0][m], f['R'][1, 1][m], f['R'][0, 1][m], f['U'][m], eps[m] / run.re), src


def main(tag, spin=12.0):
    spin = float(spin)
    run = C.Run(C.RUNS / tag)
    uniform = sorted(n for n in run.keys if run.k[n] == 0)
    names = []
    for key in uniform:
        names += [n for n, _ in run.members(key)]
    cases = run.cases(keys=names)
    fu = cases['F1_A']
    D = DB.load_all(); kaw = D['K395']; mkm = moser1999()
    top = 0.95 * run.re
    p = uniform_profiles(run, cases)
    out = dict(definition=__doc__, run=tag, Re_tau=run.re, grid=run.metadata['grid'], samples=run.metadata['samples'], blocks=run.nblock,
               averaging_time=run.nblock * run.metadata['block_time'], subset=run.metadata.get('block_subset'),
               bulk_velocity=float(np.sum(run.hc * fu['U']) / np.sum(run.hc)), wall_shear=float(run.nu * fu['U'][0] / (run.y[0] + 1.0)),
               centreline_velocity=float(p['U'][-1]))
    # ---- 1. velocity
    out['velocity'] = dict(
        against_moser1999={k: peak_difference(p, mkm, k, hi=top) for k in KEYS_V},
        against_kawamura={k: peak_difference(p, kaw, k, hi=top) for k in KEYS_V},
        kawamura_against_moser1999={k: peak_difference(kaw, mkm, k, hi=top) for k in KEYS_V},
        dissipation_against_kawamura=peak_difference(p, kaw, 'eps', hi=top), dissipation_source=p['eps_source'],
        peaks=dict(present={k: float(np.max(np.abs(p[k]))) for k in KEYS_V}, moser1999={k: float(np.max(np.abs(mkm[k]))) for k in KEYS_V},
                   kawamura={k: float(np.max(np.abs(kaw[k]))) for k in KEYS_V}),
        at_points={k: dict(present=[float(np.interp(q, p['y'], p[k])) for q in PTS], moser1999=[float(np.interp(q, mkm['y'], mkm[k])) for q in PTS],
                           kawamura=[float(np.interp(q, kaw['y'], kaw[k])) for q in PTS]) for k in KEYS_V})
    # ---- 2. the uniform-heat-flux scalar
    tau, eq, blocks = extrapolate(run, spin)
    bulk = [float(trapezoid(b['T'], b['y']) / b['y'][-1]) for b in blocks]
    out['uniform_heat_flux_scalar'] = dict(
        spin_up_time=spin, bulk_temperature_by_block=bulk, first_block_over_last=bulk[0] / bulk[-1], fitted_decay_time=tau,
        run_mean_against_kawamura={k: peak_difference(p, kaw, k, hi=top) for k in KEYS_T},
        last_block_against_kawamura={k: peak_difference(blocks[-1], kaw, k, hi=top) for k in KEYS_T},
        stationary_fit_against_kawamura={k: peak_difference(eq, kaw, k, hi=top) for k in KEYS_T},
        peaks=dict(run_mean={k: float(np.max(np.abs(p[k]))) for k in KEYS_T}, last_block={k: float(np.max(np.abs(blocks[-1][k]))) for k in KEYS_T},
                   stationary_fit={k: float(np.max(np.abs(eq[k]))) for k in KEYS_T}, kawamura={k: float(np.max(np.abs(kaw[k]))) for k in KEYS_T}),
        stationary_fit_over_kawamura_at_points={k: [float(np.interp(q, eq['y'], eq[k]) / np.interp(q, kaw['y'], kaw[k])) for q in PTS] for k in KEYS_T})
    # ---- 3. removal rates
    (cx, cy), src = own_coefficients(run, fu)
    rk = DB.rates(kaw); kx, ky = coefficients(kaw['y'], rk[0], rk[1], kaw['uu'], kaw['vv'], kaw['uv'], kaw['U'], kaw['eps'])
    r180 = [own_coefficients(r, r.cases(keys=['F1_A'])['F1_A'])[0] for _, r in C.realizations()]
    x180 = np.array([c[0] for c in r180]); y180 = np.array([c[1] for c in r180])
    late = np.r_[np.zeros(run.nblock - run.nblock // 2), np.ones(run.nblock // 2)] / (run.nblock // 2)
    early = np.r_[np.ones(run.nblock // 2), np.zeros(run.nblock - run.nblock // 2)] / (run.nblock // 2)
    halves = [own_coefficients(run, run.cases(wt, keys=['F1_A'])['F1_A'])[0] for wt in (early, late)]
    out['rates'] = dict(points=list(PTS), dissipation_source=src, cx_present=cx, cy_present=cy, cx_kawamura395=kx, cy_kawamura395=ky,
                        cx_re180_min=x180.min(0).tolist(), cx_re180_max=x180.max(0).tolist(), cy_re180_min=y180.min(0).tolist(), cy_re180_max=y180.max(0).tolist(),
                        cx_first_half=halves[0][0], cx_second_half=halves[1][0], cy_first_half=halves[0][1], cy_second_half=halves[1][1])
    # ---- 4. stationarity and budgets of the uniform members
    stat = {}
    for key in uniform:
        th = run.data['block__' + key + '__theta']; m = run.lower
        v = [float(np.sum(run.hc[m] * np.abs(th[b][m])) / np.sum(run.hc[m])) for b in range(run.nblock)]
        stat[key] = dict(first_over_last=v[0] / v[-1], min_over_max=min(v) / max(v))
    out['stationarity'] = stat
    out['budget_residual_over_removal'] = budget_closure(run, cases, [n for n in names if np.any(np.abs(cases[n]['q'][1][run.band() > 0]) > 0)])
    C.dump(C.OUT / f'validation_{tag}.json', out)

    pc = lambda d, keys: ' | '.join(f'{100 * d[k]:.1f}%' for k in keys)
    v = out['velocity']; u = out['uniform_heat_flux_scalar']; r = out['rates']
    L = [f'# Validation of {tag} (Re_tau = {run.re:.0f}), uniform members', '',
         f"Grid {run.metadata['grid']['nx']} x {run.metadata['grid']['ny']} x {run.metadata['grid']['nz']}; {out['samples']} samples in {out['blocks']} blocks, "
         f"{out['averaging_time']:.1f} h/u_tau; bulk velocity {out['bulk_velocity']:.3f}, centreline {out['centreline_velocity']:.2f}, wall shear {out['wall_shear']:.4f}.", '',
         '## 1. Velocity: largest difference over 1 <= y+ <= 0.95 Re_tau, divided by the peak of the reference', '',
         '| comparison | ' + ' | '.join(KEYS_V) + ' |', '|---|' + '---|' * len(KEYS_V),
         f"| present against Moser et al. (1999) | {pc(v['against_moser1999'], KEYS_V)} |", f"| present against Kawamura | {pc(v['against_kawamura'], KEYS_V)} |",
         f"| Kawamura against Moser et al. (1999) | {pc(v['kawamura_against_moser1999'], KEYS_V)} |", '',
         f"Dissipation rate of k ({v['dissipation_source']}) against Kawamura: {100 * v['dissipation_against_kawamura']:.1f}% of the peak.", '',
         '| peak | ' + ' | '.join(KEYS_V) + ' |', '|---|' + '---|' * len(KEYS_V)]
    for lab in ('present', 'moser1999', 'kawamura'):
        L.append(f'| {lab} | ' + ' | '.join(f"{v['peaks'][lab][k]:.3f}" for k in KEYS_V) + ' |')
    L += ['', '## 2. Uniform-heat-flux scalar against Kawamura (Pr = 0.71)', '',
          f"Bulk temperature by block: {', '.join(f'{b:.2f}' for b in u['bulk_temperature_by_block'])} (first over last {u['first_block_over_last']:.3f}); fitted decay time {u['fitted_decay_time']:.1f} h/u_tau.", '',
          '| estimate | ' + ' | '.join(KEYS_T) + ' | peaks |', '|---|' + '---|' * (len(KEYS_T) + 1)]
    for lab, key in (('run mean', 'run_mean'), ('last block', 'last_block'), ('stationary state from the fit', 'stationary_fit')):
        L.append(f"| {lab} | {pc(u[key + '_against_kawamura'], KEYS_T)} | " + ', '.join(f"{u['peaks'][key][k]:.2f}" for k in KEYS_T) + ' |')
    L.append('| Kawamura | | | | ' + ', '.join(f"{u['peaks']['kawamura'][k]:.2f}" for k in KEYS_T) + ' |')
    L += ['', 'Stationary fit over Kawamura at y+ = ' + ', '.join(str(q) for q in PTS) + ':', '']
    for k in KEYS_T:
        L.append(f"- {k}: " + ', '.join(f'{x:.3f}' for x in u['stationary_fit_over_kawamura_at_points'][k]))
    L += ['', f"## 3. Removal rates of the uniform-heat-flux scalar (dissipation rate: {r['dissipation_source']})", '',
          '| y+ | ' + ' | '.join(str(q) for q in PTS) + ' |', '|---|' + '---|' * len(PTS)]
    fmt = lambda a: ' | '.join(f'{x:.2f}' for x in a)
    L += [f"| r_x <uu>/eps, present | {fmt(r['cx_present'])} |", f"| first half of the blocks | {fmt(r['cx_first_half'])} |", f"| second half | {fmt(r['cx_second_half'])} |",
          f"| Kawamura, Re_tau = 395 | {fmt(r['cx_kawamura395'])} |",
          '| Re_tau = 180, six runs | ' + ' | '.join(f'{a:.2f}–{b:.2f}' for a, b in zip(r['cx_re180_min'], r['cx_re180_max'])) + ' |',
          f"| r_y nu_t/<vv>, present | {fmt(r['cy_present'])} |", f"| first half of the blocks | {fmt(r['cy_first_half'])} |", f"| second half | {fmt(r['cy_second_half'])} |",
          f"| Kawamura, Re_tau = 395 | {fmt(r['cy_kawamura395'])} |",
          '| Re_tau = 180, six runs | ' + ' | '.join(f'{a:.2f}–{b:.2f}' for a, b in zip(r['cy_re180_min'], r['cy_re180_max'])) + ' |']
    L += ['', '## 4. Uniform members: stationarity (|mean|, first block over last; min over max) and budget residual over removal (x, y)', '']
    L.append('; '.join(f"{k}: {s['first_over_last']:.3f}, {s['min_over_max']:.3f}" for k, s in stat.items()))
    L.append('')
    L.append('; '.join(f'{n}: {100 * a:.2f}%, {100 * b:.2f}%' for n, (a, b) in out['budget_residual_over_removal'].items()))
    (C.OUT / f'validation_{tag}.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main(*sys.argv[1:3])
