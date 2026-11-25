"""Profiles of Figure 2 (validation against independent DNS) and the validation numbers recomputed from them.

The validation records (short_run_validation.json, validation_re_tau_395.json) store peak differences and values at
fixed heights; this module writes the full profiles they were computed from, with the same functions:
`short_run_validation.uniform_profiles` (velocity statistics and the uniform-heat-flux scalar in wall units, lower
wall, <u theta> > 0) and `short_run_validation.extrapolate` (the fit of the Re_tau = 395 scalar with one decay time,
spin-up 12 h/u_tau, as in validation_re_tau_395.json), and the reference profiles of the validation (Lee & Moser 2015
at Re_tau = 180, Moser, Kim & Mansour 1999 at 395, Kawamura at 180 and 395).

  Re_tau = 180: mean of the six production realizations (R1-R6) and the fine-grid run
  (wall_twelve_wavenumbers_fine_grid);
  Re_tau = 395: blocks 1-32 of re_tau_395 (72 h/u_tau): run mean, last block, stationary fit; and the late profiles of
  the uniform-heat-flux scalar, blocks 17-32 (re_tau_395_blocks_17_32) and 25-32 (re_tau_395_blocks_25_32), with the
  outcome of the stationarity test of the late blocks (late_stationarity_re_tau_395.json: both windows drift, so the
  fit with one decay time on blocks 1-32 is kept);
  <u theta> budget of the present DNS at Re_tau = 180 (mean of R1-R6, uniform-heat-flux scalar): production, pressure
  term (force form), dissipation, turbulent and molecular transport, source covariance and the residual
  (`budget_residual` of the moments), in wall units; Kawamura 180's production, pressure term, dissipation and
  turbulent transport beside it.

Metric of every check (the 3% profile criterion of the validation, `short_run_validation.peak_difference`): the largest
absolute difference between the two profiles over the comparison range, the reference interpolated to the points of
the present profile, divided by the largest absolute value of the reference over the same points. It is not the
difference between the two peaks; that is written separately (`peaks`: largest value of the present profile over the
largest value of the reference, minus one, both over the same points, and over the reference's own points). Also
written, with the same functions: the single production-grid continuation of R1 (wall_twelve_wavenumbers, the 5.0% of
short_run_validation.json), the Re_tau = 395 scalar of the mean of blocks 1-32 and of its last block (equal to
validation_re_tau_395.json), and the list of every check above the tolerance at full precision (`misses`).

Output: results/fig02_validation_profiles.npz (the profiles of the present DNS; the reference profiles are
third-party data and are not written, `reference_profiles` reads them for fig02_validation.py) and .json (the checks).
"""
from pathlib import Path
import json
import sys

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]   # this folder and src/
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402
from short_run_validation import uniform_profiles, extrapolate, peak_difference, TOL_PROFILE, YLO, YHI  # noqa: E402
from re_tau_395_validation import moser1999  # noqa: E402

KEYS = ('y', 'U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy')
SECOND_RE = 're_tau_395'          # the full 72 h/u_tau sample (blocks 1-32)


def peak_ratio(a, b, key, lo=YLO, hi=YHI):
    """Largest |value| of a over the largest |value| of b, minus one, both over lo <= y+ <= hi: on the points of a
    (b interpolated there, as peak_difference) and on b's own points."""
    sel = (a['y'] >= lo) & (a['y'] <= hi)
    ref = np.interp(a['y'][sel], b['y'], b[key])
    selb = (np.asarray(b['y']) >= lo) & (np.asarray(b['y']) <= hi)
    pa = np.max(np.abs(a[key][sel]))
    return dict(on_present_points=float(pa / np.max(np.abs(ref)) - 1.0),
                on_reference_points=float(pa / np.max(np.abs(np.asarray(b[key])[selb])) - 1.0),
                present_peak=float(pa), reference_peak_interpolated=float(np.max(np.abs(ref))),
                reference_peak_native=float(np.max(np.abs(np.asarray(b[key])[selb]))))


def sorted_profile(p):
    o = np.argsort(p['y'])
    return {k: np.asarray(p[k])[o] for k in KEYS}


def budget_180():
    acc = []
    for _, run in C.realizations():
        f = run.cases(keys=['F1_A'])['F1_A']; m = run.lower
        sg = 1.0 if np.sum(run.hc[m] * f['q'][0][m].real) > 0 else -1.0
        s = lambda a: sg * np.real(a[0][m]) / run.re if np.ndim(a) > 1 else sg * np.real(a[m]) / run.re
        eps = sg * np.real(f['epsilon'][0][m]) / run.re
        sink = sg * np.real(C.removal(f, 0)[m]) / run.re
        acc.append(dict(y=run.yp[m], production=sg * np.real(C.production(f, 0)[m]) / run.re, pressure=sink + eps,
                        dissipation=-eps, turbulent_transport=s(f['D_t']), molecular_transport=s(f['D_m']),
                        source_covariance=s(f['F']), storage_advection=s(f['storage_advection']),
                        residual=s(f['budget_residual'])))
    d = {k: np.mean([a[k] for a in acc], axis=0) for k in acc[0]}
    o = np.argsort(d['y'])
    return {k: v[o] for k, v in d.items()}


def reference_profiles():
    """The reference profiles of the validation, read from the public databases at run time (third-party data, never
    written to results/): Kawamura at Re_tau = 180 and 395 (K180__*, K395__*: velocity statistics, the
    uniform-heat-flux scalar and its <u theta> budget, from the parsed cache), Lee & Moser (2015) at Re_tau = 180
    (LM180__*) and Moser, Kim & Mansour (1999) at Re_tau = 395 (MKM395__*), in wall units."""
    ref = {}
    D = DB.load_all()
    for name in ('K180', 'K395'):
        for k in ('y', 'U', 'uu', 'vv', 'ww', 'uv', 'T', 'qx', 'qy', 'Px', 'Dxd', 'Dxp', 'Tx'):
            ref[f'{name}__{k}'] = np.asarray(D[name][k])
    lm_files = [DB.LEE_MOSER / f'LM_Channel_0180_{kind}_prof.dat' for kind in ('vel_fluc', 'mean')]
    missing = [str(f) for f in lm_files if not f.is_file()]
    if missing:
        sys.exit('missing: ' + ', '.join(missing) + '; run `python3 -I data/fetch_public_data.py lee_moser` first')
    lmf = np.loadtxt(lm_files[0], comments='%')
    lmm = np.loadtxt(lm_files[1], comments='%')
    ref.update({'LM180__y': lmf[:, 1], 'LM180__uu': lmf[:, 2], 'LM180__vv': lmf[:, 3], 'LM180__ww': lmf[:, 4],
                'LM180__uv': lmf[:, 5], 'LM180__U': np.interp(lmf[:, 1], lmm[:, 1], lmm[:, 2])})
    mkm = moser1999()
    for k in ('y', 'U', 'uu', 'vv', 'ww', 'uv'):
        ref[f'MKM395__{k}'] = np.asarray(mkm[k])
    return ref


def main():
    out, npz = {}, {}
    # Re_tau = 180, production grid: mean of the six realizations
    profs = [sorted_profile(uniform_profiles(run)) for _, run in C.realizations()]
    p180 = {k: np.mean([p[k] for p in profs], axis=0) for k in KEYS}
    for k in KEYS:
        npz[f'p180__{k}'] = p180[k]
    fine = sorted_profile(uniform_profiles(C.Run(C.RUNS / 'wall_twelve_wavenumbers_fine_grid')))
    for k in ('y', 'U', 'uu', 'vv', 'ww', 'uv'):
        npz[f'fine180__{k}'] = fine[k]
    # Re_tau = 395, blocks 1-32 (the full 72 h/u_tau sample)
    run = C.Run(C.RUNS / SECOND_RE)
    mean395 = sorted_profile(uniform_profiles(run))
    tau, fit, blocks = extrapolate(run, 12.0)
    fit395, last395 = sorted_profile(fit), sorted_profile(blocks[-1])
    for tag, p in (('p395', mean395), ('fit395', fit395), ('last395', last395)):
        for k in KEYS:
            npz[f'{tag}__{k}'] = p[k]
    out['re395'] = dict(fitted_decay_time=tau, blocks=int(run.nblock), spin_up=12.0, run=SECOND_RE)
    # late profiles of the uniform-heat-flux scalar: blocks 17-32 and 25-32, each a data set made by
    # src/block_subset.py from re_tau_395 (block_subset recorded in its result.json)
    late = {}
    for tag, d in (('late395', 're_tau_395_blocks_17_32'), ('late2395', 're_tau_395_blocks_25_32')):
        late[tag] = sorted_profile(uniform_profiles(C.Run(C.RUNS / d)))
        for k in KEYS:
            npz[f'{tag}__{k}'] = late[tag][k]
    # references (third-party data: used here and drawn by fig02_validation.py, not written to results/)
    ref = reference_profiles()
    mkm = moser1999()
    # budget of <u theta>, present DNS at 180
    b = budget_180()
    for k, v in b.items():
        npz[f'budget180__{k}'] = v
    sel = (b['y'] >= 5) & (b['y'] <= 60)
    removal = np.abs(b['pressure'] + b['dissipation'])
    out['budget180'] = dict(residual_over_removal_max_5_60=float(np.max(np.abs(b['residual'][sel]) / removal[sel])),
                            residual_norm_over_removal_norm_5_60=float(np.sqrt(np.sum(b['residual'][sel] ** 2) / np.sum(removal[sel] ** 2))))
    # the validation numbers of the validation records, recomputed from these profiles (checks)
    ref180 = dict(y=ref['LM180__y'], **{k: ref[f'LM180__{k}'] for k in ('U', 'uu', 'vv', 'ww', 'uv')})
    out['checks'] = dict(
        production_grid_vs_lee_moser={k: peak_difference(p180, ref180, k) for k in ('U', 'uu', 'vv', 'ww', 'uv')},
        refined_grid_vs_lee_moser={k: peak_difference(fine, ref180, k) for k in ('U', 'uu', 'vv', 'ww', 'uv')},
        re395_vs_moser1999={k: peak_difference(mean395, dict(mkm), k, 1.0, 375.0) for k in ('U', 'uu', 'vv', 'ww', 'uv')},
        re395_fit_vs_kawamura={k: peak_difference(fit395, dict(y=ref['K395__y'], **{k2: ref[f'K395__{k2}'] for k2 in ('T', 'qx', 'qy')}), k, 1.0, 0.95 * 395)
                               for k in ('T', 'qx', 'qy')},
        re180_scalar_vs_kawamura={k: peak_difference(p180, dict(y=ref['K180__y'], **{k2: ref[f'K180__{k2}'] for k2 in ('T', 'qx', 'qy')}), k, 1.0, 170.0)
                                  for k in ('T', 'qx', 'qy')})
    # ---- the samples named, the scalar of the second run before the fit, peaks, misses
    k395 = dict(y=ref['K395__y'], **{k2: ref[f'K395__{k2}'] for k2 in ('T', 'qx', 'qy')})
    cont = sorted_profile(uniform_profiles(C.Run(C.RUNS / 'wall_twelve_wavenumbers')))
    out['checks']['production_continuation_vs_lee_moser'] = {k: peak_difference(cont, ref180, k) for k in ('U', 'uu', 'vv', 'ww', 'uv')}
    out['checks']['re395_mean_vs_kawamura'] = {k: peak_difference(mean395, k395, k, 1.0, 0.95 * 395) for k in ('T', 'qx', 'qy')}
    out['checks']['re395_last_block_vs_kawamura'] = {k: peak_difference(last395, k395, k, 1.0, 0.95 * 395) for k in ('T', 'qx', 'qy')}
    out['checks']['re395_late_17_32_vs_kawamura'] = {k: peak_difference(late['late395'], k395, k, 1.0, 0.95 * 395) for k in ('T', 'qx', 'qy')}
    out['checks']['re395_late_25_32_vs_kawamura'] = {k: peak_difference(late['late2395'], k395, k, 1.0, 0.95 * 395) for k in ('T', 'qx', 'qy')}
    b1v = json.loads((C.OUT / f'validation_{SECOND_RE}.json').read_text())['uniform_heat_flux_scalar']
    b1late = {t: json.loads((C.OUT / f'validation_{d}.json').read_text())['uniform_heat_flux_scalar']
              for t, d in (('late395', 're_tau_395_blocks_17_32'), ('late2395', 're_tau_395_blocks_25_32'))}
    out['late_stationarity'] = json.loads((C.OUT / 'late_stationarity_re_tau_395.json').read_text())
    b2v = json.loads((C.OUT / 'short_run_validation.json').read_text())['fine_grid']['base']['against_lee_moser']
    agree = dict(re395_mean=max(abs(out['checks']['re395_mean_vs_kawamura'][k] - b1v['run_mean_against_kawamura'][k]) for k in ('T', 'qx', 'qy')),
                 re395_last_block=max(abs(out['checks']['re395_last_block_vs_kawamura'][k] - b1v['last_block_against_kawamura'][k]) for k in ('T', 'qx', 'qy')),
                 re395_fit=max(abs(out['checks']['re395_fit_vs_kawamura'][k] - b1v['stationary_fit_against_kawamura'][k]) for k in ('T', 'qx', 'qy')),
                 production_continuation_uu=abs(out['checks']['production_continuation_vs_lee_moser']['uu'] - b2v['uu']),
                 re395_late_17_32=max(abs(out['checks']['re395_late_17_32_vs_kawamura'][k] - b1late['late395']['run_mean_against_kawamura'][k]) for k in ('T', 'qx', 'qy')),
                 re395_late_25_32=max(abs(out['checks']['re395_late_25_32_vs_kawamura'][k] - b1late['late2395']['run_mean_against_kawamura'][k]) for k in ('T', 'qx', 'qy')))
    assert max(agree.values()) < 1e-12, agree
    out['agreement_with_validation_files'] = agree
    out['samples'] = dict(
        production_grid_vs_lee_moser='Re_tau = 180, mean of the six production realizations R1-R6 (192 x 216 x 160), 1 <= y+ <= 170',
        refined_grid_vs_lee_moser='Re_tau = 180, refined grid 256 x 288 x 192 (continuation of R1, six blocks), 1 <= y+ <= 170',
        production_continuation_vs_lee_moser='Re_tau = 180, one production-grid continuation of R1 (wall_twelve_wavenumbers, 16 blocks), 1 <= y+ <= 170',
        re395_vs_moser1999='Re_tau = 395, mean of blocks 1-32 (72 h/u_tau), 1 <= y+ <= 375, against Moser, Kim & Mansour (1999)',
        re180_scalar_vs_kawamura='Re_tau = 180, mean of R1-R6, uniform-heat-flux scalar, 1 <= y+ <= 170, against Kawamura 180',
        re395_mean_vs_kawamura='Re_tau = 395, mean of blocks 1-32 of the uniform-heat-flux scalar, which started 12 h/u_tau before the averaging',
        re395_last_block_vs_kawamura='Re_tau = 395, block 32 alone',
        re395_fit_vs_kawamura='Re_tau = 395, extrapolation of blocks 1-32 to the stationary state with one decay time (short_run_validation.extrapolate)',
        re395_late_17_32_vs_kawamura='Re_tau = 395, mean of blocks 17-32 (re_tau_395_blocks_17_32), still drifting by the stationarity test',
        re395_late_25_32_vs_kawamura='Re_tau = 395, mean of blocks 25-32 (re_tau_395_blocks_25_32), still drifting by the stationarity test')
    mkm_ref = dict(y=ref['MKM395__y'], **{k: ref[f'MKM395__{k}'] for k in ('U', 'uu', 'vv', 'ww', 'uv')})
    out['peaks'] = dict(uu_production_grid_vs_lee_moser=peak_ratio(p180, ref180, 'uu'),
                        uu_refined_grid_vs_lee_moser=peak_ratio(fine, ref180, 'uu'),
                        uu_re395_vs_moser1999=peak_ratio(mean395, mkm_ref, 'uu', 1.0, 375.0),
                        ww_re395_vs_moser1999=peak_ratio(mean395, mkm_ref, 'ww', 1.0, 375.0),
                        vv_re395_vs_moser1999=peak_ratio(mean395, mkm_ref, 'vv', 1.0, 375.0))
    out['tolerance_profile'] = TOL_PROFILE
    out['misses'] = [dict(check=c, quantity=k, value=v) for c, vals in out['checks'].items() for k, v in vals.items() if v > TOL_PROFILE]
    np.savez_compressed(C.OUT / 'fig02_validation_profiles.npz', **npz)
    C.dump(C.OUT / 'fig02_validation_profiles.json', dict(definition=__doc__, **out))
    print(json.dumps(out, indent=1)[:2500])


if __name__ == '__main__':
    main()
