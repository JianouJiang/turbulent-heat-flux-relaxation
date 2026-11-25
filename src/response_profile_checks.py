"""Checks of the gap rule of the local-ratio profiles and of the three streamwise phase statistics that the figures
print.

1. Gap rule (`response_profiles.gap_mask`). For every profile that response_profiles.py and long_run_profiles.py
   write - the nine pairs at kh = 2 in each of R1-R6, the wavenumber sweep, the heated wall at twelve wavenumbers,
   and every modulated and uniform scalar of the long-wave run (long_waves) and of the run at Re_tau = 395 (its first
   36 h/u_tau, re_tau_395_blocks_1_16, and the full 72 h/u_tau, re_tau_395) - and for every reference whose mask is
   drawn (q_x, q_y, and the shear production p_S of the streamwise flux), the mask is recomputed
     * from the complex profile as it is: it must equal the mask stored in response_profiles.npz or
       long_run_profiles_<run>.npz;
     * after multiplying the profile by exp(i phi), phi in PHASES (a shift of the heating wave along the stream):
       the mask must not change.
   Two cases of the long-wave run, profile m = 4, as examples of the rule: at kh = 0.25 the pair of samples around the
   near-zero of the complex flux (closest point of the segment and its parameter t*), at kh = 1 the two heights
   y+ = 56.6 and 58.5, where |q_x| is not small, with |q_x| over its band maximum and the local ratio. Heated wall,
   wavenumber sweep, kh = 2 and 4: share of the band left out by cell width and by flux weight w|q_x|^2.
2. Streamwise phases of the drive relative to the flux, heated wall at kh = 2 (R1-R6, medians and ranges):
     * shear-production chain of lag_decomposition.py: sum_y W wrap(arg drive - arg q_x) / sum_y W, W = w|q_x||p_S|;
     * total-production chain of lag_decomposition.py: the same mean with W = w|q_x||drive|;
     * response lag of conventional_rate.py: arg sum_y w conj(q_x) drive (the phase of the band inner product).
   Each is recomputed here with `channel_moments` and compared with lag_two_term_closure.json and
   conventional_rate.json. Locally, by the budget, (ikU + r_c) q_x = drive - storage, so arg(drive/q_x) equals
   arg(ikU + r_c) only where the finite-sample storage is small; its band size ||storage||_w/||drive||_w is written
   beside the phases.
3. Rapid pressure of the streamwise flux, m = 6, kh = 2, at the grid point nearest y+ = 12.7 (profiles of
   removal_relaxation.npz, mean over R1-R6 of the local wrapped phase, with the range): relative to minus the shear
   production (whether it opposes the shear production) and relative to minus the flux (whether it removes or
   supplies flux: beyond +-90 degrees it supplies flux); with the band values of removal_relaxation.json.
Outputs: results/response_profile_checks.{json,md}.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from response_profiles import gap_mask, closest_to_zero, left_out, GAP_FRACTION  # noqa: E402

PHASES = (np.pi / 6, np.pi / 3, np.pi / 2, 1.0, 2.5, np.pi)
RUNS_LONG = ('long_waves', 're_tau_395_blocks_1_16', 're_tau_395')


def references(f, k):
    out = [('x', f['q'][0]), ('y', f['q'][1])]
    if k > 0:
        out.append(('shear_production', f['p_s']))
    return out


def storage_share(run, cases, names):
    """Band norm of the finite-sample storage of the streamwise flux budget over that of the drive, per case:
    storage = (storage + advection) - ikUq, so that (ikU + r_c) q_x = drive - storage at every height."""
    w = run.band(); out = {}
    for name in names:
        f = cases[name]
        if f['k'] == 0:
            continue
        q = f['q'][0]
        st = f['storage_advection'][0] - 1j * f['k'] * f['U'] * q
        out[name] = C.norm(w, st) / C.norm(w, C.drive(f, 0))
    return out


def three_phases(run, f):
    """The three band statistics of the phase of the drive relative to the flux (deg)."""
    w = run.band(); q, pS, dr = f['q'][0], f['p_s'], C.drive(f, 0)
    return dict(mean_local_shear_weight=C.mean_phase(w * np.abs(q) * np.abs(pS), dr, q),
                mean_local_drive_weight=C.mean_phase(w * np.abs(q) * np.abs(dr), dr, q),
                inner_product=float(np.angle(np.sum(w * np.conj(q) * dr)) * C.DEG))


def profile_checks(label, run, cases, names, stored, masks=None):
    """Mask checks for the named cases of one run; stored(name, ref) returns the stored mask or None; masks, if a
    dict, collects the present masks by (case, reference)."""
    m = run.lower; yp = run.yp[m]; band = (yp >= 5) & (yp <= 60)
    rows = []
    for name in names:
        f = cases[name]
        for ref, prof in references(f, f['k']):
            q = prof[m]
            new0, _ = gap_mask(yp, q, band)
            if masks is not None:
                masks.setdefault((name, ref), []).append(new0)
            inv = all(np.array_equal(gap_mask(yp, q * np.exp(1j * p), band)[0], new0) for p in PHASES)
            st = stored(name, ref)
            rows.append(dict(set=label, case=name, reference=ref, kh=float(f['k']), new_invariant=bool(inv),
                             equals_stored=None if st is None else bool(np.array_equal(st.astype(bool), new0)),
                             shown_new=int(new0[band].sum()), band_points=int(band.sum())))
    return rows


def long_wave_examples(run, cases, bx):
    """The gap rule on profile m = 4 of the long-wave run at kh = 0.25 and 1 (streamwise flux)."""
    m = run.lower; yp = run.yp[m]; band = (yp >= 5) & (yp <= 60)
    out = {}
    q = cases['dev4_k0p25']['q'][0][m]; amax = np.abs(q)[band].max()
    j = int(np.argmin([closest_to_zero(q[i], q[i + 1])[0] if closest_to_zero(q[i], q[i + 1])[1] is not None and 0 < closest_to_zero(q[i], q[i + 1])[1] < 1 else np.inf
                       for i in range(len(q) - 1)]))
    dist, t = closest_to_zero(q[j], q[j + 1])
    show, reasons = gap_mask(yp, q, band)
    out['kh0p25'] = dict(segment_y_plus=[float(yp[j]), float(yp[j + 1])], closest_point_over_band_max=float(dist / amax), t=float(t),
                         abs_q_over_band_max_at_ends=[float(abs(q[j]) / amax), float(abs(q[j + 1]) / amax)],
                         left_out=[[float(yp[i]), reasons[i]] for i in np.where(band & ~show)[0]],
                         band_ratio_x=bx['cases']['dev4_k0p25']['band_ratio_x'])
    q = cases['dev4_k1']['q'][0][m]; amax = np.abs(q)[band].max()
    ratio = bx['_arrays']['dev4_k1__local_ratio_x']
    show, _ = gap_mask(yp, q, band)
    pair = [int(np.argmin(np.abs(yp - v))) for v in (56.63, 58.51)]
    dist, t = closest_to_zero(q[pair[0]], q[pair[1]])
    out['kh1'] = dict(y_plus=[float(yp[i]) for i in pair], abs_q_over_band_max=[float(abs(q[i]) / amax) for i in pair],
                      local_ratio=[float(ratio[i]) for i in pair], shown_now=[bool(show[i]) for i in pair],
                      segment_closest_point_over_band_max=float(dist / amax), segment_t=float(t),
                      band_ratio_x=bx['cases']['dev4_k1']['band_ratio_x'])
    return out


def lag_statistics(per_case):
    """kh = 2, nine pairs: the three phases of the drive relative to the flux, per realization (per_case[name][label]),
    medians and ranges over R1-R6, checked against lag_two_term_closure.json and conventional_rate.json."""
    lag_record = json.loads((C.OUT / 'lag_two_term_closure.json').read_text())['kh2']
    conventional_record = json.loads((C.OUT / 'conventional_rate.json').read_text())['kh2']
    out, diff = {}, 0.0
    for name, per in per_case.items():
        summ = {key: C.summarize([r[key] for r in per.values()]) for key in next(iter(per.values()))}
        archived = dict(mean_local_shear_weight=lag_record[name]['factor_shear_weight']['median'], mean_local_drive_weight=lag_record[name]['factor_x']['median'],
                        inner_product=conventional_record[name]['lag_behind_drive_x']['median'])
        diff = max(diff, max(abs(summ[k]['median'] - v) for k, v in archived.items()))
        out[name] = dict(per_realization=per, summary=summ)
    assert diff < 1e-9, diff
    return dict(cases=out, archived=dict(mean_local_shear_weight='lag_two_term_closure.json:kh2.<case>.factor_shear_weight',
                                         mean_local_drive_weight='lag_two_term_closure.json:kh2.<case>.factor_x',
                                         inner_product='conventional_rate.json:kh2.<case>.lag_behind_drive_x',
                                         largest_difference_of_medians=diff))


def rapid_pressure():
    z = np.load(C.OUT / 'removal_relaxation.npz', allow_pickle=False)
    removal_record = json.loads((C.OUT / 'removal_relaxation.json').read_text())['kh2']['dev6']
    yp = z['y_plus']; j = int(np.argmin(np.abs(yp - 12.7)))
    g = lambda key: dict(mean=float(z[f'dev6__{key}__mean'][j]), min=float(z[f'dev6__{key}__min'][j]), max=float(z[f'dev6__{key}__max'][j]))
    return dict(y_plus=float(yp[j]), relative_to_minus_shear_production=g('phase_rapid_vs_shear'), relative_to_minus_flux=g('phase_rapid_x'),
                band_relative_to_minus_shear_production=removal_record['phase_rapid_vs_shear_x_force'], band_relative_to_minus_flux=removal_record['phase_rapid_x_force'])


def main():
    rows = []
    pr = np.load(C.OUT / 'response_profiles.npz', allow_pickle=False)
    kh2_masks, phases, storage = {}, {}, {}
    for label, run in C.realizations():
        cases = run.cases()
        # kh2 masks are stored over R1-R6 (median, min, max and __all, shown in every realization): compared below
        rows += profile_checks(f'kh2:{label}', run, cases, C.MODULATED, lambda n, r: None, kh2_masks)
        sh = storage_share(run, cases, C.MODULATED)
        for name in C.MODULATED:
            phases.setdefault(name, {})[label] = dict(three_phases(run, cases[name]), storage_over_drive=sh[name])
    kh2_all = [np.array_equal(np.all(v, axis=0), pr[f'kh2__{n}__shown_{r}__all'].astype(bool)) for (n, r), v in kh2_masks.items()]
    for directory in ('wavenumber_sweep', 'wall_twelve_wavenumbers'):
        run = C.Run(C.RUNS / directory); cases = run.cases()
        names = [n for n, f in cases.items() if f['k'] > 0]
        key = lambda n, r, d=directory: pr.get(f'{d}__{n}__shown_{r}')
        rows += profile_checks(directory, run, cases, names, key)
        storage[directory] = storage_share(run, cases, names)
    controls = None
    for tag in RUNS_LONG:
        run = C.Run(C.RUNS / tag); cases = run.cases()
        bxj = json.loads((C.OUT / f'long_run_profiles_{tag}.json').read_text())
        bxz = dict(np.load(C.OUT / f'long_run_profiles_{tag}.npz', allow_pickle=False))
        names = list(bxj['cases']) + list(bxj['uniform'])
        rows += profile_checks(tag, run, cases, names, lambda n, r, z=bxz: z.get(f'{n}__shown_{r}'))
        storage[tag] = storage_share(run, cases, list(bxj['cases']))
        if tag == 'long_waves':
            bxj['_arrays'] = bxz
            controls = long_wave_examples(run, cases, bxj)
    sw = json.loads((C.OUT / 'response_profiles.json').read_text())['wavenumber']['wavenumber_sweep']
    wall = {k: dict(cell_width=sw[f'wall_dev_k{k}']['gap_fraction_of_band_x'], flux_weight=sw[f'wall_dev_k{k}']['gap_norm_weight_fraction_x'])
            for k in ('2', '4')}
    def summarize(rs, kh2_all=kh2_all):
        return dict(profiles=len(rs), new_rule_invariant=sum(r['new_invariant'] for r in rs),
                    compared_with_stored=sum(r['equals_stored'] is not None for r in rs) + len(kh2_all),
                    equal_to_stored=sum(bool(r['equals_stored']) for r in rs if r['equals_stored'] is not None) + sum(kh2_all),
                    kh2_masks_shown_in_every_realization_compared=len(kh2_all),
                    phases_tested=[float(p) for p in PHASES])
    # `summary`: the profiles the figures and tables draw, where the run at Re_tau = 395 is its full 72 h/u_tau sample
    # (re_tau_395); `summary_all_sets` adds its first 36 h/u_tau (re_tau_395_blocks_1_16)
    shown = [r for r in rows if not r['set'].startswith('re_tau_395_blocks_1_16')]
    summary = summarize(shown)
    summary['sets'] = 'drawn: kh2 R1-R6, wavenumber_sweep, wall_twelve_wavenumbers, long_waves, re_tau_395 (72 h; re_tau_395_blocks_1_16 left out)'
    summary_all_sets = summarize(rows)
    summary_all_sets['sets'] = 'every set, the 36 h record re_tau_395_blocks_1_16 included'
    assert summary_all_sets['new_rule_invariant'] == summary_all_sets['profiles'], 'mask depends on the phase origin'
    assert summary_all_sets['equal_to_stored'] == summary_all_sets['compared_with_stored'], 'stored masks differ from the rule'
    assert summary['new_rule_invariant'] == summary['profiles'], 'mask depends on the phase origin'
    assert summary['equal_to_stored'] == summary['compared_with_stored'], 'stored masks differ from the rule'
    lag = lag_statistics(phases)
    kh2_storage = [r['storage_over_drive'] for per in phases.values() for r in per.values()]
    storage_summary = dict(kh2_largest=max(kh2_storage), **{f'{k}_largest': max(v.values()) for k, v in storage.items()},
                           largest=max([max(kh2_storage)] + [max(v.values()) for v in storage.values()]))
    out = dict(definition=__doc__, gap_fraction=GAP_FRACTION, summary=summary, summary_all_sets=summary_all_sets, long_waves_profile_4=controls, heated_wall_left_out=wall,
               lag_heated_wall_kh2=dict(per_realization=lag['cases']['wall_dev']['per_realization'], summary=lag['cases']['wall_dev']['summary'],
                                        archived=lag['archived']),
               lag_kh2_all_pairs=lag, storage_over_drive=dict(summary=storage_summary, sweeps_and_long_runs=storage),
               rapid_pressure_m6=rapid_pressure(), profiles=rows)
    C.dump(C.OUT / 'response_profile_checks.json', out)
    s, b, lag_wall, rp = summary, controls, out['lag_heated_wall_kh2'], out['rapid_pressure_m6']
    L = ['# Gap rule and streamwise phase statistics: checks', '',
         'Written by `python3 src/response_profile_checks.py`.', '',
         '## Gap rule', '',
         f"- Profiles checked (case x reference, every displayed set): {s['profiles']}; mask unchanged by a common phase factor "
         f"exp(i phi), phi = " + ', '.join(f'{p:.4f}' for p in PHASES) + f": {s['new_rule_invariant']} of {s['profiles']}.",
         f"- Masks equal to those stored in response_profiles.npz and long_run_profiles_<run>.npz: {s['equal_to_stored']} of {s['compared_with_stored']} compared "
         f"(at kh = 2 the stored mask of each case is the one shown in all six realizations: {s['kh2_masks_shown_in_every_realization_compared']} of them)."]
    k025, k1 = b['kh0p25'], b['kh1']
    L += ['', '## Long-wave run, profile m = 4 (long_waves)', '',
          f"- kh = 0.25: segment y+ = {k025['segment_y_plus'][0]:.2f}-{k025['segment_y_plus'][1]:.2f}, closest point "
          f"{100 * k025['closest_point_over_band_max']:.3f}% of the band maximum of |q_x| at t* = {k025['t']:.3f}; |q_x| at its ends "
          f"{100 * k025['abs_q_over_band_max_at_ends'][0]:.2f}% and {100 * k025['abs_q_over_band_max_at_ends'][1]:.2f}%; left out: "
          + ', '.join(f'{y:.2f} ({why})' for y, why in k025['left_out']) + f"; band ratio {k025['band_ratio_x']:.5f}.",
          f"- kh = 1: y+ = {k1['y_plus'][0]:.3f} and {k1['y_plus'][1]:.3f}, |q_x| {100 * k1['abs_q_over_band_max'][0]:.2f}% and "
          f"{100 * k1['abs_q_over_band_max'][1]:.2f}% of its band maximum, local ratio {k1['local_ratio'][0]:.3f} and {k1['local_ratio'][1]:.3f}; "
          f"shown {k1['shown_now']}; closest point of the segment between them {100 * k1['segment_closest_point_over_band_max']:.2f}%.",
          '', '## Heated wall, wavenumber sweep: share of the band left out', '']
    for k, v in wall.items():
        L.append(f"- kh = {k}: cell width {v['cell_width']:.4f}, flux weight w|q_x|^2 {v['flux_weight']:.5f}")
    L += ['', '## Heated wall, kh = 2: phase of the drive relative to the flux (deg; median and range over R1-R6)', '']
    names = dict(mean_local_shear_weight='mean of the wrapped local phases, weight w|q_x||p_S| (shear-production chain)',
                 mean_local_drive_weight='mean of the wrapped local phases, weight w|q_x||drive| (total-production chain)',
                 inner_product='argument of sum w conj(q_x) drive (response lag)',
                 storage_over_drive='band norm of the finite-sample storage over that of the drive')
    for key, text in names.items():
        v = lag_wall['summary'][key]
        L.append(f"- {text}: {v['median']:.4f} [{v['min']:.4f}, {v['max']:.4f}]")
    L.append(f"- equal to the medians of lag_two_term_closure.json and conventional_rate.json (all nine pairs) to {lag_wall['archived']['largest_difference_of_medians']:.1e}")
    ss = out['storage_over_drive']['summary']
    L += ['', '## Finite-sample storage of the streamwise budget, band norm over that of the drive (largest per set)', '',
          '- ' + '; '.join(f"{k.replace('_largest', '')} {100 * v:.3f}%" for k, v in ss.items() if k != 'largest') + f"; overall {100 * ss['largest']:.3f}%",
          '', '| pair (kh = 2) | mean local, weight w|q_x||p_S| | mean local, weight w|q_x||drive| | argument of the inner product |', '|---|---|---|---|']
    for name, e in out['lag_kh2_all_pairs']['cases'].items():
        g = lambda k: f"{e['summary'][k]['median']:.3f}"
        L.append(f"| {name} | {g('mean_local_shear_weight')} | {g('mean_local_drive_weight')} | {g('inner_product')} |")
    L += ['', '## Rapid pressure of the streamwise flux, m = 6, kh = 2 (profiles of removal_relaxation.npz, mean [range] over R1-R6)', '',
          f"- y+ = {rp['y_plus']:.3f}: relative to minus the shear production {rp['relative_to_minus_shear_production']['mean']:+.2f} "
          f"[{rp['relative_to_minus_shear_production']['min']:+.2f}, {rp['relative_to_minus_shear_production']['max']:+.2f}]; relative to minus the flux "
          f"{rp['relative_to_minus_flux']['mean']:+.2f} [{rp['relative_to_minus_flux']['min']:+.2f}, {rp['relative_to_minus_flux']['max']:+.2f}]",
          f"- band (removal_relaxation.json, median): relative to minus the shear production {rp['band_relative_to_minus_shear_production']['median']:+.2f}, "
          f"relative to minus the flux {rp['band_relative_to_minus_flux']['median']:+.2f}"]
    (C.OUT / 'response_profile_checks.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
