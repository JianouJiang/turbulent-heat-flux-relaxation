"""Profiles and band quantities of every case of the long-wave run and of the run at Re_tau = 395, beyond the scores.

    python3 src/long_run_profiles.py [long_waves re_tau_395_blocks_1_16 re_tau_395]

prediction_scores.py scores these runs against their recorded predictions; this module writes, with the same
definitions and the same data, the per-case quantities that the scores do not store. For every modulated case of
the run's recorded prediction file (data/dns_moments/recorded_predictions/predictions_<run>.json: modulated_cases)
and every uniform member:
  * the band rate ratio R on the original weights (must equal rate_over_conventional_x/y of
    results/prediction_scores_<run>.json, asserted);
  * the local ratio Re r_c/r0 and the local phase on the lower half of the grid (y+ and y/h), |q| and the gap mask of
    `response_profiles.gap_mask` (|q| below GAP_FRACTION of its band maximum, and the two ends of a segment between
    adjacent complex samples whose point closest to zero is inside the segment and nearer to zero than that;
    unchanged by a common phase factor); the unmasked extrema and the displayed range; the share of the band left out
    by cell width and by flux weight w|q|^2;
  * the band phase of the removal term relative to -q (argument of the complex band rate) and the part that no real
    rate can represent, ||Im(r_c) q||_w/||D||_w (as in removal_relaxation.py);
  * the budget residual in its two pressure forms (`response_profiles.residual_terms`): the stored residual (pressure
    scrambling plus pressure diffusion) over the removal, ||res||_w/||D||_w, which must equal
    `short_run_validation.budget_closure` (asserted), and the imbalance e = A - N - D of the force-form budget the rate
    uses (A = storage + advection, N = production + transport + source covariance, D = force-form removal),
    ||e||_w/||D||_w; the band rate ratio evaluated on D (measured, scored) and on A - N (the imbalance counted as
    removal), and their difference R(A - N) - R(D) = -Re<q, e>_w / sum w|q|^2 r0 (positive: the ratio rises);
  * the flux rebuilt from production and transport summed term by term, (P + T)/(ikU + r0), and with the source
    covariance, (P + T + F)/(ikU + r0), beside the rebuild from the drive (must equal rebuilt_error of the scores).
Band 5 <= y+ <= 60 of the heated-wall side; conventional rate r0 of the uniform-heat-flux scalar F1_A of the same
run, as in conventional_rate.py and prediction_scores.py. re_tau_395_blocks_1_16 is the first 36 h/u_tau of the run
at Re_tau = 395 (blocks 1-16), re_tau_395 the full 72 h/u_tau (blocks 1-32).

For a run whose predictions recorded a comparison at equal k+ with Re_tau = 180 (wall_unit_collapse of the recorded
predictions, the runs at Re_tau = 395), `collapse_sensitivity` rebuilds that Re_tau = 180 reference exactly as
predictions.reference_curves and predictions.collapse built it (the same runs, family rule, k+ rounded to 1e-9 with
duplicates averaged, linear interpolation in log k+), once from the measured ratios R(D), which must reproduce the
recorded values (asserted), and once from R(A - N); per case it writes the recorded value, the measured R(D) and
R(A - N), the reference with the imbalance counted as removal, the measured difference R(D) - recorded and the
difference with the imbalance counted as removal on both sides. This is a sensitivity of the measured difference
between the two Reynolds numbers; the recorded predictions and their scores use R(D) only.

Outputs: results/long_run_profiles_<run>.{json,npz}.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from response_profiles import case_profile, signed_rate_ratios, GAP_FRACTION  # noqa: E402
from conventional_rate import bounded  # noqa: E402
from predictions import REFERENCE_RUNS, family  # noqa: E402
from short_run_validation import budget_closure  # noqa: E402

RUNS = ('long_waves', 're_tau_395_blocks_1_16', 're_tau_395')
COMP = ((0, 'x'), (1, 'y'))


def reference_rates():
    """The Re_tau = 180 reference of the recorded comparison at equal k+ (predictions.reference_curves: same
    runs, family rule, k+ rounded to 1e-9, duplicates averaged in the order of the runs), for the measured band rate
    ratio R(D) and for R(A - N), both components."""
    curves = {}
    for d in REFERENCE_RUNS:
        if not (C.RUNS / d / 'result.json').exists():
            continue
        run = C.Run(C.RUNS / d); cs = run.cases()
        conv = [bounded(run, cs['F1_A'], i) for i, _ in COMP]
        for n, f in cs.items():
            if f['k'] == 0:
                continue
            rec = dict(kplus=f['k'] / run.re)
            for i, c in COMP:
                r_d, r_an, _, _, _ = signed_rate_ratios(run, f, i, conv[i])
                rec[f'rate_{c}'], rec[f'rate_{c}_residual_as_removal'] = r_d, r_an
            curves.setdefault(family(n), []).append(rec)
    keys = ('rate_x', 'rate_y', 'rate_x_residual_as_removal', 'rate_y_residual_as_removal')
    out = {}
    for fam, rows in curves.items():
        rows.sort(key=lambda r: r['kplus'])
        kp = sorted({round(r['kplus'], 9) for r in rows})
        out[fam] = dict(kplus=kp, **{key: [float(np.mean([r[key] for r in rows if round(r['kplus'], 9) == k])) for k in kp] for key in keys})
    return out


def interpolate(curves, name, kplus, key):
    """predictions.collapse for one key: the family's curve, or m = 1 for another prescribed profile."""
    c = curves.get(family(name)) or (curves.get('dev1') if family(name).startswith('dev') else None)
    if c is None:
        return None
    return float(np.interp(np.log(kplus), np.log(np.array(c['kplus'])), np.array(c[key])))


def collapse_sensitivity(meta, run, cases, out):
    """Sensitivity of the measured difference between the two Reynolds numbers to counting the force-form imbalance as
    removal on both sides; the recorded reference is reproduced first."""
    wu = meta.get('wall_unit_collapse')
    if not wu:
        return None
    curves = reference_rates()
    rows, largest = {}, 0.0
    for n, s in out['cases'].items():
        rec = wu['cases'].get(n)
        if rec is None:
            continue
        kplus = cases[n]['k'] / run.re
        assert abs(kplus - rec['kplus']) < 1e-15, (n, kplus, rec['kplus'])
        row = dict(kh=s['kh'], kplus=kplus, family_used=rec['family_used'], inside_range=rec['inside_range'])
        for _, c in COMP:
            recorded = rec[f'rate_{c}']
            ref_d = interpolate(curves, n, kplus, f'rate_{c}')
            ref_an = interpolate(curves, n, kplus, f'rate_{c}_residual_as_removal')
            largest = max(largest, abs(ref_d - recorded))
            meas_d, meas_an = s[f'band_ratio_{c}'], s[f'rate_ratio_residual_as_removal_{c}']
            row[c] = dict(recorded=recorded, reference_rebuilt=ref_d, reference_residual_as_removal=ref_an,
                          reference_change=ref_an - ref_d, measured=meas_d, measured_residual_as_removal=meas_an,
                          measured_change=meas_an - meas_d, difference_measured=meas_d - recorded,
                          difference_residual_as_removal_both=meas_an - ref_an)
        rows[n] = row
    assert largest < 1e-12, f'rebuilt reference differs from the recorded one by {largest}'
    return dict(definition='Recorded: predictions_<run>.json:wall_unit_collapse.cases.<case>.rate_<c> (the Re_tau = 180 '
                           'reference at the same k+, recorded before the comparison). reference_rebuilt: the same reference '
                           'rebuilt here from the measured ratios R(D) (must equal recorded). reference_residual_as_removal: '
                           'the reference built from R(A - N). difference_measured = R(D) - recorded (what was scored); '
                           'difference_residual_as_removal_both = R(A - N) - reference_residual_as_removal (the force-form '
                           'imbalance counted as removal at both Reynolds numbers): a sensitivity, not a score.',
                reference_runs=list(REFERENCE_RUNS), largest_difference_rebuilt_minus_recorded=largest,
                tolerance_rate=wu['tolerance_rate'], cases=rows)


def main(tags):
    for tag in tags:
        meta = json.loads((C.RECORDED / f'predictions_{tag}.json').read_text())
        scores = json.loads((C.OUT / f'prediction_scores_{tag}.json').read_text())['cases']
        run = C.Run(C.RUNS / tag); cases = run.cases()
        names = list(meta['modulated_cases'])
        uniform = [n for n, f in cases.items() if f['k'] == 0]
        closure = budget_closure(run, cases, names + uniform)
        out = dict(definition=__doc__, run=tag, Re_tau=run.re, gap_fraction=GAP_FRACTION, cases={}, uniform={})
        arrays = dict(y_plus=run.yp[run.lower], y_over_h=run.y[run.lower] + 1.0)
        checks = []
        for n in names + uniform:
            s, a = case_profile(run, cases, n)
            for i, c in ((0, 'x'), (1, 'y')):
                s[f'budget_closure_{c}'] = closure[n][i]
                assert abs(closure[n][i] - s[f'residual_over_removal_{c}']) < 1e-12, (tag, n, c)
            if n in scores:
                for c in 'xy':
                    d1 = abs(s[f'band_ratio_{c}'] - scores[n][f'rate_over_conventional_{c}'])
                    d2 = abs(s[f'rebuilt_drive_{c}']['error'] - scores[n][f'rebuilt_error_{c}'])
                    checks.append(dict(case=n, component=c, band_ratio_difference=d1, rebuilt_difference=d2))
                    assert d1 < 1e-12 and d2 < 1e-12, (tag, n, c, d1, d2)
            (out['cases'] if n in names else out['uniform'])[n] = s
            for key, v in a.items():
                arrays[f'{n}__{key}'] = v
        sens = collapse_sensitivity(meta, run, cases, out)
        if sens is not None:
            out['collapse_sensitivity'] = sens
        out['consistency_with_prediction_scores'] = dict(n=len(checks), largest_band_ratio_difference=max(c['band_ratio_difference'] for c in checks),
                                                largest_rebuilt_difference=max(c['rebuilt_difference'] for c in checks))
        C.dump(C.OUT / f'long_run_profiles_{tag}.json', out)
        np.savez_compressed(C.OUT / f'long_run_profiles_{tag}.npz', **arrays)
        print(f'{tag}: {len(names)} modulated, {len(uniform)} uniform; consistency {out["consistency_with_prediction_scores"]}')
        for n in names:
            s = out['cases'][n]
            print(f"  {n:18s} kh={s['kh']:<7} R={s['band_ratio_x']:.5f} phase={s['band_phase_x']:+6.2f} quad={s['quadrature_x']:.3f} "
                  f"res={100 * s['residual_over_removal_x']:.3f}%/{100 * s['residual_force_over_removal_x']:.3f}% R(A-N)={s['rate_ratio_residual_as_removal_x']:.5f} change={s['change_residual_as_removal_x']:+.5f} "
                  f"unmasked={s['local_ratio_unmasked_x'][0]:.2f}..{s['local_ratio_unmasked_x'][1]:.2f} shown={s['local_ratio_shown_x']} "
                  f"rebuilt d/PT/PTF={s['rebuilt_drive_x']['error']:.6f}/{s['rebuilt_production_transport_x']['error']:.6f}/{s['rebuilt_production_transport_source_x']['error']:.6f}")


if __name__ == '__main__':
    main(sys.argv[1:] or RUNS)
