"""Wall-normal profiles of the local removal rate under streamwise-periodic heating, with the neighbourhood of a
near-zero of the flux left out and shown as a gap.

Definitions, as in conventional_rate.py (whose functions `bounded` and `analyse` are used unchanged):
  * local complex rate r_c(y) = -D_i/q_i (`channel_moments.local_rate`, force form);
  * conventional rate r0(y): the real local rate of the uniform-heat-flux scalar F1_A of the same velocity field,
    bounded to [0, 3 x its band rate] (`conventional_rate.bounded`);
  * local ratio Re r_c / r0 and local phase arg r_c (the phase of the removal term from exact anti-phase with the
    flux);
  * band 5 <= y+ <= 60 of the heated (lower) wall with cell-width weights (`Run.band`); band value of the ratio
    R = Re[-<q, D>/<q, q>] / (sum w|q|^2 r0 / sum w|q|^2) on the full, unmasked weights (`over_conventional` of
    conventional_rate.py).

Gap rule (GAP_FRACTION below). The local ratio divides by q, so it is poorly conditioned where the complex flux is
close to zero; a height is left out of the displayed local ratio when
  (a) |q_i| < GAP_FRACTION x max over the band of |q_i| ('small'), or
  (b) it is one end of a segment between two adjacent grid points, q_j -> q_{j+1} (the straight line between the two
      complex samples), whose point closest to zero lies strictly inside the segment (0 < t* < 1) at a distance below
      GAP_FRACTION x the band maximum of |q_i| ('near zero between samples'): the flux passes close to zero between
      the two samples, although neither sample is small.
Both tests use only moduli and distances in the complex plane, so the mask does not change when q is multiplied by a
common phase factor exp(i phi), that is, when the heating wave is shifted along the stream (the local ratio itself is
unchanged by such a shift; response_profile_checks.py tests the invariance). A zero-length segment (repeated sample)
has no interior point; a vanishing or non-finite band maximum leaves nothing shown. GAP_FRACTION = 0.05: there the
removal term must be known to better than 1 % of its band maximum for the local ratio to be known to 20 %, which is
the size of the budget residual (0.3-1 % of the removal term for the bulk cases, several per cent for the heated wall
at short waves). The band value is not affected: it uses all heights with their weights. The unmasked extrema over
the band and the displayed (masked) range are both written, and what is left out is measured two ways:
gap_fraction_of_band (cell width: the sum of w over the left-out heights over its sum over the band) and
gap_norm_weight_fraction (flux weight: the sum of w|q|^2 over the left-out heights over its sum over the band).

Also written, for each case: the flux rebuilt from production and transport summed term by term,
    q_PT = (P + T)/(ikU + r0)  and  q_PTF = (P + T + F)/(ikU + r0),
beside the rebuild of conventional_rate.py from the drive (storage + advection - removal = P + T + F + budget
residual), scored the same way (relative profile error over the band, amplitude ratio and phase of the band inner
product); the budget residual in its two pressure forms (`residual_terms`): the stored residual (pressure scrambling
plus pressure diffusion) and the imbalance e = A - N - D of the force-form budget the rate is computed from
(A = storage + advection, N = production + transport + source covariance, D = force-form removal term), each over
the norm of the removal term; and the band rate ratio evaluated twice, on D (the measured ratio, which is scored) and
on A - N (the imbalance counted as removal), with their difference R(A - N) - R(D) = -Re<q, e>_w / sum w|q|^2 r0.

The same gap rule is applied to the shear production p_S = -S q_y of the streamwise flux, the reference of the phase
of the rapid pressure (arrays abs_shear_production, shown_shear_production).

Cases: the nine pairs at kh = 2 in each of R1-R6 (profiles per realization, with median, min and max), the
wavenumber sweep (m = 1, m = 6, heated wall at kh = 0.5-4) and the heated wall at twelve wavenumbers (kh = 0.5-6).
Outputs: results/response_profiles.{json,npz}. Profiles are on the lower half of the grid, with y+ and y/h (distance
from the lower wall over the half-height).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from conventional_rate import bounded, analyse  # noqa: E402

GAP_FRACTION = 0.05
COMP = ((0, 'x'), (1, 'y'))


def closest_to_zero(a, b):
    """Point of the segment a -> b (complex) closest to zero: (distance, t*) with t* the segment parameter, or
    (None, None) for a zero-length segment."""
    d = b - a
    length2 = float(np.real(d * np.conj(d)))
    if not np.isfinite(length2) or length2 == 0.0:
        return None, None
    t = -float(np.real(np.conj(a) * d)) / length2
    return float(abs(a + t * d)), t


def gap_mask(yp, q, band):
    """True where the local ratio is shown. yp, q: lower-half arrays ordered from the wall; band: bool array.

    (a) |q| < GAP_FRACTION x band maximum of |q|: 'small'; (b) both ends of a segment between adjacent samples whose
    point closest to zero is strictly inside it and nearer to zero than GAP_FRACTION x the band maximum: 'near zero
    between samples'. Invariant under q -> q exp(i phi)."""
    q = np.asarray(q, complex)
    n = len(q)
    a = np.abs(q)
    amax = float(a[band].max()) if np.any(band) else float('nan')
    if not np.isfinite(amax) or amax <= 0.0:
        return np.zeros(n, bool), np.array(['no reference'] * n, dtype=object)
    tol = GAP_FRACTION * amax
    finite = np.isfinite(a)
    show = finite & (a >= tol)
    reasons = np.where(~finite, 'not finite', np.where(~show, 'small', '')).astype(object)
    for j in range(n - 1):
        if not (finite[j] and finite[j + 1]):
            continue
        dist, t = closest_to_zero(q[j], q[j + 1])
        if dist is not None and 0.0 < t < 1.0 and dist < tol:
            show[j] = show[j + 1] = False
            reasons[j] = reasons[j] or 'near zero between samples'
            reasons[j + 1] = reasons[j + 1] or 'near zero between samples'
    return show, reasons


def left_out(w_m, q_m, band, show):
    """What the mask leaves out of the band: (cell-width fraction, flux-weight fraction w|q|^2)."""
    out = band & ~show
    wq = w_m * np.abs(q_m) ** 2
    return float(np.sum(w_m[out]) / np.sum(w_m[band])), float(np.sum(wq[out]) / np.sum(wq[band]))


def signed_rate_ratios(run, f, i, conv):
    """Band rate ratio evaluated twice on the same band, flux and conventional rate.

    A = storage + advection (f['storage_advection']), N = production + transport + source covariance, D = the
    force-form removal term (channel_moments.removal: pressure force minus cross-dissipation), e = A - N - D the
    imbalance of that budget. With B = sum w |q|^2 r0 and R(X) = -Re sum w conj(q) X / B:
      R(D)      the measured band rate ratio (equal to over_conventional of conventional_rate.py and to band_ratio);
      R(A - N)  the ratio when the imbalance is counted as removal, D' = D + e = A - N, which closes the budget.
    Returns (R(D), R(A - N), -Re sum w conj(q) e / B, e, D); the third equals R(A - N) - R(D) by linearity."""
    w = run.band()
    q = f['q'][i]
    D = C.removal(f, i)
    A = f['storage_advection'][i]
    N = C.production(f, i) + C.transport(f, i) + f['F'][i]
    e = A - N - D
    B = float(np.sum(w * np.abs(q) ** 2 * conv))
    ratio = lambda X: -float(np.real(np.sum(w * np.conj(q) * X))) / B  # noqa: E731
    return ratio(D), ratio(A - N), -float(np.real(np.sum(w * np.conj(q) * e))) / B, e, D


def residual_terms(run, f, i, conv, band_ratio=None):
    """Budget imbalance of flux component i in its two pressure forms, and the change of the band rate ratio if the
    force-form imbalance were counted as removal.

      residual_over_removal          the stored residual (channel_moments.heat_flux_budget: storage + advection minus
                                     production, transport, source covariance, cross-dissipation and the pressure
                                     scrambling plus pressure diffusion terms), ||res||_w / ||D||_w; the quantity
                                     short_run_validation.budget_closure computes (scrambling-plus-diffusion form);
      residual_force_over_removal    ||e||_w / ||D||_w with e = A - N - D in the force form, the budget the rate uses;
      rate_ratio_residual_as_removal R(A - N), evaluated directly;
      change_residual_as_removal     R(A - N) - R(D) = -Re sum w conj(q) e / sum w |q|^2 r0 (asserted to 1e-12):
                                     positive when counting the imbalance as removal raises the ratio.
    The two residuals differ by the discrete product rule of the pressure terms: along the stream (spectral derivative)
    they agree to round-off; across the channel (finite differences) they differ. The scored ratio is R(D)."""
    w = run.band(); idx = w > 0
    res = f['budget_residual'][i]
    r_d, r_an, change_ip, e, D = signed_rate_ratios(run, f, i, conv)
    change = r_an - r_d
    assert abs(change - change_ip) <= 1e-12, (change, change_ip)
    if band_ratio is not None:
        assert abs(r_d - band_ratio) <= 1e-12, (r_d, band_ratio)
    return dict(residual_over_removal=float(C.norm(w[idx], res[idx]) / C.norm(w[idx], D[idx])),
                residual_force_over_removal=float(C.norm(w[idx], e[idx]) / C.norm(w[idx], D[idx])),
                rate_ratio_residual_as_removal=float(r_an),
                change_residual_as_removal=float(change))


def rebuild_with(run, f, i, rate, drive):
    """conventional_rate.rebuild with a given right-hand side in place of the drive (same scores)."""
    w = run.band(); idx = w > 0
    q = drive / (1j * f['k'] * f['U'] + rate)
    ref = f['q'][i]
    z = np.sum(w[idx] * q[idx] * np.conj(ref[idx])) / np.sum(w[idx] * abs(ref[idx]) ** 2)
    return dict(error=C.rel(w[idx], q[idx], ref[idx]), amplitude=float(abs(z)), phase=float(np.angle(z) * C.DEG))


def case_profile(run, cases, name, conventional='F1_A'):
    """Profiles, gap masks and band numbers of one case; returns (scalars, arrays)."""
    f, fc = cases[name], cases[conventional]
    m = run.lower; yp = run.yp[m]; yh = run.y[m] + 1.0
    band = (yp >= 5) & (yp <= 60)
    w = run.band()
    scal, arr = dict(kh=float(f['k']), Re_tau=run.re, k_plus=float(f['k']) / run.re), {}
    for i, c in COMP:
        conv = bounded(run, fc, i)
        loc = C.local_rate(f, i)
        with np.errstate(divide='ignore', invalid='ignore'):
            ratio = loc.real / conv
        q = f['q'][i]
        show, reasons = gap_mask(yp, q[m], band)
        ratio_m, phase_m = ratio[m], np.angle(loc[m]) * C.DEG
        fin = band & np.isfinite(ratio_m)
        rb = C.band_rate(w, f, i)
        wq = w * np.abs(q) ** 2
        scal[f'band_ratio_{c}'] = float(rb.real / (np.sum(wq * conv) / np.sum(wq)))
        scal[f'band_phase_{c}'] = float(np.angle(rb) * C.DEG)
        with np.errstate(invalid='ignore'):
            scal[f'quadrature_{c}'] = float(C.norm(w, np.nan_to_num(loc.imag) * q) / C.norm(w, C.removal(f, i)))
        scal[f'local_ratio_unmasked_{c}'] = [float(np.nanmin(ratio_m[fin])), float(np.nanmax(ratio_m[fin]))]
        sh = fin & show
        scal[f'local_ratio_shown_{c}'] = [float(ratio_m[sh].min()), float(ratio_m[sh].max())] if sh.any() else None
        scal[f'local_phase_shown_{c}'] = [float(phase_m[sh].min()), float(phase_m[sh].max())] if sh.any() else None
        gaps = [(float(yp[j]), reasons[j]) for j in np.where(band & ~show)[0]]
        scal[f'gap_heights_{c}'] = gaps
        width_share, norm_share = left_out(w[m], q[m], band, show)
        scal[f'gap_fraction_of_band_{c}'] = width_share
        scal[f'gap_norm_weight_fraction_{c}'] = norm_share
        scal[f'min_abs_q_over_band_max_{c}'] = float(np.abs(q[m])[band].min() / np.abs(q[m])[band].max())
        seg = [closest_to_zero(q[m][j], q[m][j + 1]) for j in range(len(yp) - 1)]
        inner_seg = [(dd, j) for j, (dd, t) in enumerate(seg) if dd is not None and 0.0 < t < 1.0 and (band[j] or band[j + 1])]
        if inner_seg:
            dd, j = min(inner_seg)
            scal[f'closest_approach_to_zero_{c}'] = dict(over_band_max=float(dd / np.abs(q[m])[band].max()),
                                                         between_y_plus=[float(yp[j]), float(yp[j + 1])], t=float(seg[j][1]))
        else:
            scal[f'closest_approach_to_zero_{c}'] = None
        scal.update({f'{k}_{c}': v for k, v in residual_terms(run, f, i, conv, scal[f'band_ratio_{c}']).items()})
        if f['k'] > 0:
            P, T, F = C.production(f, i), C.transport(f, i), f['F'][i]
            scal[f'rebuilt_drive_{c}'] = rebuild_with(run, f, i, conv, C.drive(f, i))
            scal[f'rebuilt_production_transport_{c}'] = rebuild_with(run, f, i, conv, P + T)
            scal[f'rebuilt_production_transport_source_{c}'] = rebuild_with(run, f, i, conv, P + T + F)
        arr[f'local_ratio_{c}'] = ratio_m
        arr[f'local_phase_{c}'] = phase_m
        arr[f'abs_q_{c}'] = np.abs(q[m])
        arr[f'shown_{c}'] = show
        if i == 0 and f['k'] > 0:
            # the same rule for the shear production p_S = -S q_y, the reference of the rapid-pressure phase (Fig. 4)
            show_ps, _ = gap_mask(yp, f['p_s'][m], band)
            arr['abs_shear_production'] = np.abs(f['p_s'][m])
            arr['shown_shear_production'] = show_ps
            width_share, norm_share = left_out(w[m], f['p_s'][m], band, show_ps)
            scal['gap_fraction_of_band_shear_production'] = width_share
            scal['gap_norm_weight_fraction_shear_production'] = norm_share
    return scal, arr


def main():
    out, arrays = dict(definition=__doc__, gap_fraction=GAP_FRACTION, kh2={}, wavenumber={}), {}
    # nine pairs at kh = 2, six realizations
    per = {}
    for label, run in C.realizations():
        cases = run.cases()
        conventional_result = analyse(run, cases, C.MODULATED)
        for name in C.MODULATED:
            s, a = case_profile(run, cases, name)
            assert abs(s['band_ratio_x'] - conventional_result[name]['over_conventional_x']) < 1e-12, (label, name)
            assert abs(s['rebuilt_drive_x']['error'] - conventional_result[name]['rebuilt_conventional_x']['error']) < 1e-12
            per.setdefault(name, []).append((label, s, a))
        arrays['kh2__y_plus'] = run.yp[run.lower]; arrays['kh2__y_over_h'] = run.y[run.lower] + 1.0
    for name, rows in per.items():
        e = dict(realizations=[r[0] for r in rows], per_realization={r[0]: r[1] for r in rows})
        for key in rows[0][2]:
            stack = np.array([r[2][key] for r in rows], float)
            arrays[f'kh2__{name}__{key}__median'] = np.nanmedian(stack, axis=0)
            arrays[f'kh2__{name}__{key}__min'] = np.nanmin(stack, axis=0)
            arrays[f'kh2__{name}__{key}__max'] = np.nanmax(stack, axis=0)
            if key.startswith('shown'):
                arrays[f'kh2__{name}__{key}__all'] = np.all(stack.astype(bool), axis=0)
        out['kh2'][name] = e
    for directory in ('wavenumber_sweep', 'wall_twelve_wavenumbers'):
        run = C.Run(C.RUNS / directory); cases = run.cases()
        names = [n for n, f in cases.items() if f['k'] > 0]
        conventional_result = analyse(run, cases, names)
        block = {}
        for name in names:
            s, a = case_profile(run, cases, name)
            assert abs(s['band_ratio_x'] - conventional_result[name]['over_conventional_x']) < 1e-12, (directory, name)
            assert abs(s['rebuilt_drive_x']['error'] - conventional_result[name]['rebuilt_conventional_x']['error']) < 1e-12
            block[name] = s
            for key, v in a.items():
                arrays[f'{directory}__{name}__{key}'] = v
        arrays[f'{directory}__y_plus'] = run.yp[run.lower]; arrays[f'{directory}__y_over_h'] = run.y[run.lower] + 1.0
        out['wavenumber'][directory] = block
    C.dump(C.OUT / 'response_profiles.json', out)
    np.savez_compressed(C.OUT / 'response_profiles.npz', **arrays)
    for directory, block in out['wavenumber'].items():
        for name, s in sorted(block.items(), key=lambda kv: (kv[0].rstrip('0123456789p._'), kv[1]['kh'])):
            print(f"{directory}:{name} kh={s['kh']}: band {s['band_ratio_x']:.3f}, unmasked {s['local_ratio_unmasked_x'][0]:.2f}..{s['local_ratio_unmasked_x'][1]:.2f}, "
                  f"shown {s['local_ratio_shown_x']}, gaps {len(s['gap_heights_x'])}, rebuilt drive/PT/PTF "
                  f"{s['rebuilt_drive_x']['error']:.4f}/{s['rebuilt_production_transport_x']['error']:.4f}/{s['rebuilt_production_transport_source_x']['error']:.4f}")


if __name__ == '__main__':
    main()
