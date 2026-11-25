"""Validation of the two shorter runs: the heated wall on a finer grid, and a box of half the size.

`wall_twelve_wavenumbers_fine_grid`: the heated wall at the twelve wavenumbers kh = 0.5, 1, ..., 6 on the grid
     256 x 288 x 192, against the same cases on the grid 192 x 216 x 160 (`wall_twelve_wavenumbers`): the
     sensitivity to the grid (key `fine_grid` of the output).
`small_box`: a new realization in a box 2 pi h x pi h (half the size of the other boxes in both directions) with
     m = 1, m = 6 and the heated wall at kh = 0.5 (a wave twice the box length, carried as an envelope), 1 and 2,
     against the same cases in the box 4 pi h x 2 pi h (`wavenumber_sweep`; kh = 2 also in R1-R6): whether a wave
     longer than the box, carried as an envelope, is the same as that wave resolved in a box that contains it (key
     `small_box`).

Checks, for both runs:
  1. state of the run (divergence, pressure identity, CFL number, samples);
  2. velocity statistics and the uniform-heat-flux scalar against Kawamura (Re_tau = 180, Pr = 0.71), Lee & Moser
     (2015) and the six realizations R1-R6: largest difference over 1 <= y+ <= 170 divided by the peak of the
     reference (`peak_difference`);
  3. closure of the heat-flux budgets: norm of the budget residual over the norm of the removal term, 5 <= y+ <= 60
     (`budget_closure`);
  4. the modulated cases against their counterparts: wall heat flux, flux profiles, band rate over the conventional
     rate, flux rebuilt from its drive with the conventional rate. Every difference is set beside the sampling
     scatter of the two runs (resampling of the blocks of each run) and, at kh = 2, beside the spread over R1-R6.
The uniform-heat-flux scalar of the fine-grid run started from zero shortly before the averaging; `extrapolate`
estimates its stationary profiles with one decay time and compares them with the stationary scalar of the earlier
run on the same grid (`timestep_fine_grid`).

Outputs: results/short_run_validation.{json,md}.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402
from wall_heat_flux import wall_flux  # noqa: E402
from conventional_rate import analyse  # noqa: E402

BOOT = 100
YLO, YHI = 1.0, 170.0
TOL_PROFILE, TOL_BUDGET = 0.03, 0.02


# ---------------------------------------------------------------------------------------------------------------
def uniform_profiles(run, cases=None):
    """Lower-wall half of the velocity statistics and of the uniform-heat-flux scalar, in wall units."""
    f = (cases or run.cases(keys=['F1_A']))['F1_A']
    m = run.lower; R = f['R']
    sgn = 1.0 if np.sum(run.hc[m] * f['q'][0][m].real) > 0 else -1.0
    eps, src = C.epsilon_of(run, f)
    return dict(y=run.yp[m], U=f['U'][m], uu=R[0, 0][m], vv=R[1, 1][m], ww=R[2, 2][m], uv=R[0, 1][m],
                T=sgn * f['T'][m].real, qx=sgn * f['q'][0][m].real, qy=sgn * f['q'][1][m].real,
                eps=eps[m] / run.re, eps_source=src)


def peak_difference(a, b, key, lo=YLO, hi=YHI):
    """max |a - b| / max |b| over lo <= y+ <= hi, b interpolated to the grid of a."""
    sel = (a['y'] >= lo) & (a['y'] <= hi)
    ref = np.interp(a['y'][sel], b['y'], b[key])
    return float(np.max(np.abs(a[key][sel] - ref)) / np.max(np.abs(ref)))


def budget_closure(run, cases, names):
    w = run.band(); idx = w > 0; out = {}
    for n in names:
        f = cases[n]
        out[n] = [float(C.norm(w[idx], f['budget_residual'][i][idx]) / C.norm(w[idx], C.removal(f, i)[idx])) for i in (0, 1)]
    return out


def stationarity(run):
    """Bulk mean of the uniform-heat-flux scalar in each block (lower half), to detect an unfinished spin-up."""
    th = run.data['block__F1__theta']; m = run.lower
    return [float(np.sum(run.hc[m] * th[b][m].real) / np.sum(run.hc[m])) for b in range(run.nblock)]


def extrapolate(run, start):
    """Stationary profiles of the uniform-heat-flux scalar from a run whose mean was still approaching them.

    The scalar is linear, so the departure from the stationary state decays as the slowest mode: each block obeys
    X_b(y) = X(y) - A(y) exp(-t_b/tau) with one tau for T, <u theta> and <v theta>. tau by search, X and A by
    least squares. `start` is the time of scalar spin-up before averaging.
    """
    blocks = []
    for b in range(run.nblock):
        w = np.zeros(run.nblock); w[b] = 1.0
        blocks.append(uniform_profiles(run, run.cases(w, keys=['F1_A'])))
    t = start + run.metadata['block_time'] * (np.arange(run.nblock) + 0.5)
    best = None
    for tau in np.arange(4.0, 40.0, 0.25):
        e = np.exp(-t / tau); A = np.stack([np.ones_like(e), -e], 1); res = 0.0; sol = {}
        for k in ('T', 'qx', 'qy'):
            X = np.stack([q[k] for q in blocks]); c = np.linalg.lstsq(A, X, rcond=None)[0]; sol[k] = c[0]
            res += np.sum((A @ c - X) ** 2) / np.sum(X ** 2)
        if best is None or res < best[0]:
            best = (res, float(tau), sol)
    eq = dict(blocks[0]); eq.update(best[2])
    return best[1], eq, blocks


def rate_law(run, cases):
    """r_x <uu>/eps of the uniform-heat-flux scalar over 5 <= y+ <= 30, and the band rates of both components."""
    f = cases['F1_A']; eps, src = C.epsilon_of(run, f); m = run.lower; y = run.yp[m]
    law = (C.local_rate(f, 0).real * f['R'][0, 0] / eps)[m]; sel = (y >= 5) & (y <= 30); w = run.band()
    return dict(range=[float(law[sel].min()), float(law[sel].max())], at_10_15_20=[float(v) for v in np.interp([10, 15, 20], y, law)],
                dissipation=src, band_rate=[float(C.band_rate(w, f, i).real) for i in (0, 1)])


def compare_flux(run_a, fa, run_b, fb, i):
    """Flux profile of a against b over the band of b: relative difference, amplitude ratio, phase (degrees)."""
    w = run_b.band(); idx = w > 0; yb = run_b.yp[idx]
    m = run_a.lower; ya = run_a.yp[m]; qa = np.asarray(fa['q'][i][m], complex)
    q = np.interp(yb, ya, qa.real) + 1j * np.interp(yb, ya, qa.imag)
    ref = np.asarray(fb['q'][i][idx], complex)
    z = np.sum(w[idx] * q * np.conj(ref)) / np.sum(w[idx] * abs(ref) ** 2)
    return dict(difference=C.rel(w[idx], q, ref), amplitude=float(abs(z)), phase=float(np.angle(z) * C.DEG))


def self_scatter(run, names, repetitions=BOOT, seed=20261123):
    """Sampling scatter of one run: relative rms departure of block-resampled profiles and scalars from the mean."""
    rng = np.random.default_rng(seed)
    w = run.band(); idx = w > 0
    keys = list(names) + ['F1_A', 'wall_ref', 'ref1', 'ref6']
    base = run.cases(keys=keys)
    stat0 = analyse(run, base, names)
    acc = {n: dict(qx=[], qy=[], amp=[], ph=[], Rx=[], Ry=[], ex=[], ey=[]) for n in names}
    for _ in range(repetitions):
        cs = run.cases(C.block_weights(run, rng), keys=keys)
        st = analyse(run, cs, names)
        for n in names:
            a = acc[n]
            a['qx'].append(C.rel(w[idx], cs[n]['q'][0][idx], base[n]['q'][0][idx]))
            a['qy'].append(C.rel(w[idx], cs[n]['q'][1][idx], base[n]['q'][1][idx]))
            if n.startswith('wall'):
                H = wall_flux(run, cs[n]); a['amp'].append(abs(H)); a['ph'].append(np.angle(H) * C.DEG)
            a['Rx'].append(st[n]['over_conventional_x']); a['Ry'].append(st[n]['over_conventional_y'])
            a['ex'].append(st[n]['rebuilt_conventional_x']['error']); a['ey'].append(st[n]['rebuilt_conventional_y']['error'])
    out = {}
    for n in names:
        a = acc[n]
        half = lambda v: float(0.5 * (np.percentile(v, 97.5) - np.percentile(v, 2.5))) if len(v) else None  # noqa: E731
        out[n] = dict(qx=float(np.sqrt(np.mean(np.square(a['qx'])))), qy=float(np.sqrt(np.mean(np.square(a['qy'])))),
                      amplitude=half(a['amp']), phase=half(a['ph']), rate_x=half(a['Rx']), rate_y=half(a['Ry']),
                      rebuilt_x=half(a['ex']), rebuilt_y=half(a['ey']))
    return out, stat0, base


def quad(a, b):
    return float(np.hypot(a, b))


# ---------------------------------------------------------------------------------------------------------------
def uniform_section(label, run, cases, kaw, lm, ensemble, members):
    p = uniform_profiles(run, cases)
    row = dict(grid=[run.metadata['grid'][k] for k in ('nx', 'ny', 'nz')], box=[run.metadata['grid']['lx'], run.metadata['grid']['lz']],
               samples=run.metadata['samples'], blocks=run.nblock, averaging_time=run.nblock * run.metadata['block_time'],
               CFL_max=run.metadata['CFL_max'], divergence_max=run.metadata['evolution_divergence_max'],
               pressure_identity_max=run.metadata['pressure_identity_max'], resumes=len(run.metadata.get('resumes', [])),
               bulk_velocity=float(np.sum(run.hc * cases['F1_A']['U']) / np.sum(run.hc)), dissipation_source=p['eps_source'])
    row['against_kawamura'] = {k: peak_difference(p, kaw, k) for k in ('U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy')}
    row['against_lee_moser'] = {k: peak_difference(p, lm, k) for k in ('uu', 'vv', 'ww', 'eps')}
    row['against_production_mean'] = {k: peak_difference(p, ensemble, k) for k in ('U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy')}
    row['production_members_against_their_mean'] = {k: [min(peak_difference(q, ensemble, k) for q in members),
                                                        max(peak_difference(q, ensemble, k) for q in members)]
                                                    for k in ('U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy')}
    row['production_mean_against_kawamura'] = {k: peak_difference(ensemble, kaw, k) for k in ('U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy')}
    f = cases['F1_A']
    st = stationarity(run)
    row['uniform_heat_flux_scalar_bulk_by_block'] = st
    row['first_block_over_last'] = float(st[0] / st[-1])
    row['rate_law'] = rate_law(run, cases)
    row['wall_shear'] = float(run.nu * f['U'][0] / (run.y[0] + 1.0))
    return row, p


def main():
    out = dict(definition=__doc__, tolerances=dict(profile=TOL_PROFILE, budget=TOL_BUDGET))
    kaw = DB.load_all()['K180']
    lm = dict(C.lee_moser('0180'))
    members = [uniform_profiles(run) for _, run in C.realizations()]
    grid = members[0]['y']
    ensemble = {k: np.mean([np.interp(grid, q['y'], q[k]) for q in members], axis=0) for k in members[0] if k not in ('y', 'eps_source')}
    ensemble['y'] = grid

    # =========================== refined grid ===========================
    fine = C.Run(C.RUNS / 'wall_twelve_wavenumbers_fine_grid'); base = C.Run(C.RUNS / 'wall_twelve_wavenumbers')
    walls = sorted([n for n in fine.keys if n.startswith('wall_k')], key=lambda n: fine.k[n])
    sf, af, cf = self_scatter(fine, walls); sb, ab, cb = self_scatter(base, walls)
    cfa = fine.cases(); cba = base.cases()
    fine_rec = dict()
    fine_rec['fine'], pf = uniform_section('fine', fine, cfa, kaw, lm, ensemble, members)
    fine_rec['base'], pb = uniform_section('base', base, cba, kaw, lm, ensemble, members)
    fine_rec['fine_against_base_uniform'] = {k: peak_difference(pf, pb, k) for k in ('U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy')}
    fine_rec['budget_closure'] = dict(fine=budget_closure(fine, cfa, ['F1_A', 'wall_ref'] + walls), base=budget_closure(base, cba, ['F1_A', 'wall_ref'] + walls))
    Hu_f, Hu_b = abs(wall_flux(fine, cfa['wall_ref'])), abs(wall_flux(base, cba['wall_ref']))
    fine_rec['uniform_wall_heat_flux'] = dict(fine=float(Hu_f), base=float(Hu_b), ratio=float(Hu_f / Hu_b))
    rows = []
    for n in walls:
        Hf, Hb = wall_flux(fine, cfa[n]), wall_flux(base, cba[n])
        r = dict(name=n, kh=fine.k[n], amplitude_ratio=float(abs(Hf) / abs(Hb)), phase_difference=float(np.angle(Hf / Hb) * C.DEG),
                 amplitude_scatter=quad(sf[n]['amplitude'] / abs(Hf), sb[n]['amplitude'] / abs(Hb)), phase_scatter=quad(sf[n]['phase'], sb[n]['phase']),
                 phase_fine=float(np.angle(Hf) * C.DEG), phase_base=float(np.angle(Hb) * C.DEG))
        for i, c in ((0, 'x'), (1, 'y')):
            r[f'flux_{c}'] = compare_flux(fine, cfa[n], base, cba[n], i)
            r[f'flux_{c}_scatter'] = quad(sf[n][f'q{c}'], sb[n][f'q{c}'])
            r[f'rate_{c}'] = [af[n][f'over_conventional_{c}'], ab[n][f'over_conventional_{c}']]
            r[f'rate_{c}_scatter'] = quad(sf[n][f'rate_{c}'], sb[n][f'rate_{c}'])
            r[f'raw_rate_{c}'] = [af[n][f'rate_{c}'], ab[n][f'rate_{c}']]
            r[f'rebuilt_{c}'] = [af[n][f'rebuilt_conventional_{c}']['error'], ab[n][f'rebuilt_conventional_{c}']['error']]
            r[f'rebuilt_{c}_scatter'] = quad(sf[n][f'rebuilt_{c}'], sb[n][f'rebuilt_{c}'])
        rows.append(r)
    fine_rec['wavenumbers'] = rows
    ref_fine = C.Run(C.RUNS / 'timestep_fine_grid'); ref_base = C.Run(C.RUNS / 'timestep_base')
    pr_f, pr_b = uniform_profiles(ref_fine), uniform_profiles(ref_base)
    tau, eq, blocks = extrapolate(fine, float(fine.metadata['config']['scalar_time']))
    fine_rec['spin_up_test'] = dict(reference='uniform-heat-flux scalar of the earlier run on the same refined grid, stationary',
                               time_constant=tau,
                               mean_of_run={k: peak_difference(pf, pr_f, k) for k in ('T', 'qx', 'qy')},
                               last_block={k: peak_difference(blocks[-1], pr_f, k) for k in ('T', 'qx', 'qy')},
                               extrapolated={k: peak_difference(eq, pr_f, k) for k in ('T', 'qx', 'qy')},
                               reference_rate_law=rate_law(ref_fine, ref_fine.cases(keys=['F1_A'])),
                               reference_rate_law_production_grid=rate_law(ref_base, ref_base.cases(keys=['F1_A'])))
    out['fine_grid'] = fine_rec

    # =========================== small box and the envelope ===========================
    small = C.Run(C.RUNS / 'small_box'); large = C.Run(C.RUNS / 'wavenumber_sweep')
    names = sorted([n for n in small.keys if '_k' in n], key=lambda n: (n.split('_k')[0], small.k[n]))
    ss, as_, _ = self_scatter(small, names); sl, al, _ = self_scatter(large, names)
    csa = small.cases(); cla = large.cases()
    box_rec = dict(specs_identical={n: small.specs[n] == large.specs[n] for n in names})
    box_rec['small'], ps = uniform_section('small', small, csa, kaw, lm, ensemble, members)
    box_rec['large'], pl = uniform_section('large', large, cla, kaw, lm, ensemble, members)
    box_rec['budget_closure'] = dict(small=budget_closure(small, csa, ['F1_A', 'wall_ref'] + names), large=budget_closure(large, cla, ['F1_A', 'wall_ref'] + names))
    # spread over the six production realizations at kh = 2
    spread = {}
    stem_of = {'dev1_k2': 'dev1', 'dev6_k2': 'dev6', 'wall_dev_k2': 'wall_dev'}
    per = []
    for _, run in C.realizations():
        cs = run.cases(keys=list(stem_of.values()) + ['F1_A', 'ref1', 'ref6', 'wall_ref'])
        st = analyse(run, cs, list(stem_of.values()))
        per.append((run, cs, st))
    for new, old in stem_of.items():
        d = dict()
        for c in 'xy':
            d[f'rate_{c}'] = [min(st[old][f'over_conventional_{c}'] for _, _, st in per), max(st[old][f'over_conventional_{c}'] for _, _, st in per)]
            d[f'rebuilt_{c}'] = [min(st[old][f'rebuilt_conventional_{c}']['error'] for _, _, st in per), max(st[old][f'rebuilt_conventional_{c}']['error'] for _, _, st in per)]
            i = 'xy'.index(c)
            pair = [compare_flux(ra, ca[old], rb, cb_[old], i)['difference'] for a, (ra, ca, _) in enumerate(per) for b, (rb, cb_, _) in enumerate(per) if a != b]
            d[f'flux_{c}_pairwise'] = [float(min(pair)), float(np.median(pair)), float(max(pair))]
            vs = [compare_flux(large, cla[new], rb, cb_[old], i)['difference'] for rb, cb_, _ in per]
            d[f'flux_{c}_large_box_sweep_against_R'] = [float(min(vs)), float(max(vs))]
            vs = [compare_flux(small, csa[new], rb, cb_[old], i)['difference'] for rb, cb_, _ in per]
            d[f'flux_{c}_small_box_against_R'] = [float(min(vs)), float(max(vs))]
        if old == 'wall_dev':
            H = [wall_flux(r, c[old]) for r, c, _ in per]
            d['wall_amplitude'] = [float(min(abs(h) for h in H)), float(max(abs(h) for h in H))]
            d['wall_phase'] = [float(min(np.angle(h) * C.DEG for h in H)), float(max(np.angle(h) * C.DEG for h in H))]
        spread[new] = d
    box_rec['production_realizations_kh2'] = spread
    rows = []
    for n in names:
        r = dict(name=n, kh=small.k[n], wavelength_over_small_box=float(2 * np.pi / small.k[n] / small.metadata['grid']['lx']))
        for i, c in ((0, 'x'), (1, 'y')):
            r[f'flux_{c}'] = compare_flux(small, csa[n], large, cla[n], i)
            r[f'flux_{c}_scatter'] = quad(ss[n][f'q{c}'], sl[n][f'q{c}'])
            r[f'rate_{c}'] = [as_[n][f'over_conventional_{c}'], al[n][f'over_conventional_{c}']]
            r[f'rate_{c}_scatter'] = quad(ss[n][f'rate_{c}'], sl[n][f'rate_{c}'])
            r[f'rebuilt_{c}'] = [as_[n][f'rebuilt_conventional_{c}']['error'], al[n][f'rebuilt_conventional_{c}']['error']]
            r[f'rebuilt_{c}_scatter'] = quad(ss[n][f'rebuilt_{c}'], sl[n][f'rebuilt_{c}'])
            r[f'gain_{c}'] = [as_[n][f'gain_{c}'], al[n][f'gain_{c}']]
            r[f'lag_{c}'] = [as_[n][f'lag_behind_drive_{c}'], al[n][f'lag_behind_drive_{c}']]
        if n.startswith('wall'):
            Hs, Hl = wall_flux(small, csa[n]), wall_flux(large, cla[n])
            r.update(amplitude_ratio=float(abs(Hs) / abs(Hl)), phase_difference=float(np.angle(Hs / Hl) * C.DEG),
                     amplitude_scatter=quad(ss[n]['amplitude'] / abs(Hs), sl[n]['amplitude'] / abs(Hl)), phase_scatter=quad(ss[n]['phase'], sl[n]['phase']))
        rows.append(r)
    box_rec['cases'] = rows
    box_rec['uniform_members'] = {n: {c: compare_flux(small, csa[n], large, cla[n], i) for i, c in ((0, 'x'), (1, 'y'))} for n in ('F1_A', 'ref1', 'ref6', 'wall_ref')}
    out['small_box'] = box_rec
    C.dump(C.OUT / 'short_run_validation.json', out)

    # =========================== text ===========================
    L = ['# Validation of the two shorter runs (refined grid, small box)', '',
         'Differences of profiles are the largest difference over 1 <= y+ <= 170 divided by the peak of the reference. '
         '"Scatter" is the sampling scatter of the two runs combined (block bootstrap, 95% half-width for scalars, rms for profiles).', '']
    keys = ('U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy')
    L += ['## 1. Runs', '', '| run | grid | box (h) | averaging (h/u_tau) | blocks | CFL max | divergence max | bulk velocity | wall shear |', '|---|---|---|---|---|---|---|---|---|']
    for lab, r in (('refined grid', fine_rec['fine']), ('production grid, same cases', fine_rec['base']), ('small box', box_rec['small']), ('production box sweep', box_rec['large'])):
        L.append(f"| {lab} | {'x'.join(str(v) for v in r['grid'])} | {r['box'][0]:.2f} x {r['box'][1]:.2f} | {r['averaging_time']:.0f} | {r['blocks']} | {r['CFL_max']:.2f} | {r['divergence_max']:.1e} | {r['bulk_velocity']:.3f} | {r['wall_shear']:.4f} |")
    L += ['', '## 2. Uniform heating: velocity statistics and the uniform-heat-flux scalar', '',
          '| comparison | ' + ' | '.join(keys) + ' |', '|---|' + '---|' * len(keys)]
    def line(lab, d):
        return f'| {lab} | ' + ' | '.join(f'{100 * d[k]:.1f}%' for k in keys) + ' |'
    L.append(line('six production runs (mean) against Kawamura', fine_rec['fine']['production_mean_against_kawamura']))
    L.append('| one production run against the mean of six (range) | ' + ' | '.join(f"{100 * fine_rec['fine']['production_members_against_their_mean'][k][0]:.1f}-{100 * fine_rec['fine']['production_members_against_their_mean'][k][1]:.1f}%" for k in keys) + ' |')
    for lab, r in (('refined grid', fine_rec['fine']), ('production grid, same cases', fine_rec['base']), ('small box', box_rec['small']), ('production box sweep', box_rec['large'])):
        L.append(line(f'{lab} against Kawamura', r['against_kawamura']))
        L.append(line(f'{lab} against the mean of six', r['against_production_mean']))
    L.append(line('refined grid against production grid', fine_rec['fine_against_base_uniform']))
    L += ['', '| run | against Lee & Moser: uu | vv | ww | dissipation rate (source) | uniform-heat-flux scalar, first block over last | r_x<uu>/eps, 5<=y+<=30 | band rate x, y | budget residual / removal, F1 (x, y) |', '|---|---|---|---|---|---|---|---|---|']
    for lab, r, bc in (('refined grid', fine_rec['fine'], fine_rec['budget_closure']['fine']), ('production grid, same cases', fine_rec['base'], fine_rec['budget_closure']['base']),
                       ('small box', box_rec['small'], box_rec['budget_closure']['small']), ('production box sweep', box_rec['large'], box_rec['budget_closure']['large'])):
        a = r['against_lee_moser']
        L.append(f"| {lab} | {100 * a['uu']:.1f}% | {100 * a['vv']:.1f}% | {100 * a['ww']:.1f}% | {100 * a['eps']:.1f}% ({r['dissipation_source']}) | {r['first_block_over_last']:.3f} | {r['rate_law']['range'][0]:.3f}-{r['rate_law']['range'][1]:.3f} | {r['rate_law']['band_rate'][0]:.3f}, {r['rate_law']['band_rate'][1]:.3f} | {100 * bc['F1_A'][0]:.2f}%, {100 * bc['F1_A'][1]:.2f}% |")
    L += ['', '## 3. The heated wall at twelve wavenumbers, refined grid against production grid', '',
          f"Uniform wall heat flux, refined over production: {fine_rec['uniform_wall_heat_flux']['ratio']:.4f}.", '',
          '| kh | wall heat flux amplitude ratio (scatter) | phase difference, deg (scatter) | <u theta> difference (scatter) | <v theta> difference (scatter) | rate/conventional x: fine, base (scatter) | y: fine, base (scatter) | budget residual fine x, y |', '|---|---|---|---|---|---|---|---|']
    for r in fine_rec['wavenumbers']:
        bc = fine_rec['budget_closure']['fine'][r['name']]
        L.append(f"| {r['kh']:.1f} | {r['amplitude_ratio']:.4f} ({r['amplitude_scatter']:.4f}) | {r['phase_difference']:+.2f} ({r['phase_scatter']:.2f}) | {r['flux_x']['difference']:.3f} ({r['flux_x_scatter']:.3f}) | {r['flux_y']['difference']:.3f} ({r['flux_y_scatter']:.3f}) | "
                 f"{r['rate_x'][0]:.3f}, {r['rate_x'][1]:.3f} ({r['rate_x_scatter']:.3f}) | {r['rate_y'][0]:.3f}, {r['rate_y'][1]:.3f} ({r['rate_y_scatter']:.3f}) | {100 * bc[0]:.2f}%, {100 * bc[1]:.2f}% |")
    t = fine_rec['spin_up_test']
    L += ['', 'Removal rates themselves (not divided by the conventional rate), refined over production grid: '
          + '; '.join(f"kh {r['kh']:.1f}: x {r['raw_rate_x'][0] / r['raw_rate_x'][1]:.3f}, y {r['raw_rate_y'][0] / r['raw_rate_y'][1]:.3f}" for r in fine_rec['wavenumbers']) + '.', '',
          f"Uniform-heat-flux scalar of the refined run: its mean was still rising during the averaging (15 h/u_tau of spin-up; first block over last {fine_rec['fine']['first_block_over_last']:.3f}). "
          f"Against the stationary scalar of the earlier refined-grid run (T, <u theta>, <v theta>): mean of the run "
          + ', '.join(f"{100 * t['mean_of_run'][k]:.1f}%" for k in ('T', 'qx', 'qy')) + '; last block ' + ', '.join(f"{100 * t['last_block'][k]:.1f}%" for k in ('T', 'qx', 'qy'))
          + f"; extrapolated with one decay time (fitted {t['time_constant']:.1f} h/u_tau) " + ', '.join(f"{100 * t['extrapolated'][k]:.1f}%" for k in ('T', 'qx', 'qy'))
          + f". Its removal rate is not affected: band rate x, y {fine_rec['fine']['rate_law']['band_rate'][0]:.3f}, {fine_rec['fine']['rate_law']['band_rate'][1]:.3f} against {t['reference_rate_law']['band_rate'][0]:.3f}, {t['reference_rate_law']['band_rate'][1]:.3f} "
          f"in the stationary run on the same grid (production grid: {t['reference_rate_law_production_grid']['band_rate'][0]:.3f}, {t['reference_rate_law_production_grid']['band_rate'][1]:.3f})."]
    L += ['', '## 4. Small box against production box', '',
          'Uniform members, small box against production box (difference, amplitude ratio): ' + '; '.join(f"{n}: <u theta> {d['x']['difference']:.3f}, {d['x']['amplitude']:.3f}; <v theta> {d['y']['difference']:.3f}, {d['y']['amplitude']:.3f}" for n, d in box_rec['uniform_members'].items()) + '.', '',
          '| case | kh | wavelength / small box | <u theta> difference (scatter) | amplitude, phase | <v theta> difference (scatter) | amplitude, phase | rate/conventional x: small, large (scatter) | y: small, large (scatter) | rebuilt error x: small, large | y: small, large |', '|---|---|---|---|---|---|---|---|---|---|---|']
    for r in box_rec['cases']:
        L.append(f"| {r['name'].split('_k')[0]} | {r['kh']:.1f} | {r['wavelength_over_small_box']:.1f} | {r['flux_x']['difference']:.3f} ({r['flux_x_scatter']:.3f}) | {r['flux_x']['amplitude']:.3f}, {r['flux_x']['phase']:+.1f} | "
                 f"{r['flux_y']['difference']:.3f} ({r['flux_y_scatter']:.3f}) | {r['flux_y']['amplitude']:.3f}, {r['flux_y']['phase']:+.1f} | {r['rate_x'][0]:.3f}, {r['rate_x'][1]:.3f} ({r['rate_x_scatter']:.3f}) | "
                 f"{r['rate_y'][0]:.3f}, {r['rate_y'][1]:.3f} ({r['rate_y_scatter']:.3f}) | {r['rebuilt_x'][0]:.3f}, {r['rebuilt_x'][1]:.3f} | {r['rebuilt_y'][0]:.3f}, {r['rebuilt_y'][1]:.3f} |")
    L += ['', 'Heated wall, wall heat flux, small box over production box:', '', '| kh | amplitude ratio (scatter) | phase difference, deg (scatter) |', '|---|---|---|']
    for r in box_rec['cases']:
        if 'amplitude_ratio' in r:
            L.append(f"| {r['kh']:.1f} | {r['amplitude_ratio']:.4f} ({r['amplitude_scatter']:.4f}) | {r['phase_difference']:+.2f} ({r['phase_scatter']:.2f}) |")
    L += ['', 'Spread over the six production realizations at kh = 2 (same quantities):', '',
          '| case | rate/conventional x | y | rebuilt error x | y | <u theta> pairwise difference (min, median, max) | <v theta> pairwise | small box against each R: <u theta> | <v theta> | production-box sweep against each R: <u theta> | <v theta> |', '|---|---|---|---|---|---|---|---|---|---|---|']
    for n, d in spread.items():
        L.append(f"| {n} | {d['rate_x'][0]:.3f}-{d['rate_x'][1]:.3f} | {d['rate_y'][0]:.3f}-{d['rate_y'][1]:.3f} | {d['rebuilt_x'][0]:.3f}-{d['rebuilt_x'][1]:.3f} | {d['rebuilt_y'][0]:.3f}-{d['rebuilt_y'][1]:.3f} | "
                 + ', '.join(f'{v:.3f}' for v in d['flux_x_pairwise']) + ' | ' + ', '.join(f'{v:.3f}' for v in d['flux_y_pairwise']) + f" | {d['flux_x_small_box_against_R'][0]:.3f}-{d['flux_x_small_box_against_R'][1]:.3f} | {d['flux_y_small_box_against_R'][0]:.3f}-{d['flux_y_small_box_against_R'][1]:.3f} | "
                 f"{d['flux_x_large_box_sweep_against_R'][0]:.3f}-{d['flux_x_large_box_sweep_against_R'][1]:.3f} | {d['flux_y_large_box_sweep_against_R'][0]:.3f}-{d['flux_y_large_box_sweep_against_R'][1]:.3f} |")
    L += ['', 'Budget residual over removal (x, y), small box: ' + '; '.join(f"{n} {100 * v[0]:.2f}%, {100 * v[1]:.2f}%" for n, v in box_rec['budget_closure']['small'].items())]
    (C.OUT / 'short_run_validation.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
