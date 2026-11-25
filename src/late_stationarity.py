"""Is the uniform-heat-flux scalar of the run at Re_tau = 395 stationary in the late blocks of its averaging?

    python3 src/late_stationarity.py        (after src/block_subset.py --all and src/re_tau_395_validation.py on the
                                             late ranges; reads results/validation_re_tau_395_blocks_*.json)

The uniform-heat-flux scalar F1_A of `re_tau_395` started from zero 12 h/u_tau before the averaging, and its mean
was still approaching the stationary state during the first 16 blocks. Whether its late blocks can be used as a
stationary sample is decided by the test below, applied first to blocks 17-32 (halves 17-24 and 25-32) and, if that
window drifts, to the shorter window 25-32 (halves 25-28 and 29-32).

1. Profile test. For each of T+, <u theta>+ and <v theta>+ (lower wall, `short_run_validation.uniform_profiles`)
   the largest difference between the means of the two halves over 1 <= y+ <= 0.95 Re_tau, divided by the peak of
   the profile of Kawamura et al. at Re_tau = 395 (largest |value| over all its points): delta, with its sign
   (first half minus second half) and its height; and the scatter s of that difference at the same height, the
   standard error of the difference of the two half means from the blocks of each half,
   s = [var_1/n_1 + var_2/n_2]^(1/2) / peak with the sample variances var_j of the n_j block profiles.
2. Bulk test. The bulk temperature of the first block of the window over that of its last is at least 0.99
   (results/validation_<window>.json: uniform_heat_flux_scalar.first_block_over_last), and the mean bulk temperature
   of the first half is within 1% of that of the second half (from bulk_temperature_by_block of the same file).
3. Outcome. Stationary: delta <= 0.01 and s <= 0.01 for all three profiles, and the bulk test passes. Drifting:
   delta > max(0.01, 2 s) for any of the three, or the bulk test fails. Unresolved: every other outcome (s > 0.01
   without a drift larger than 2 s, or 0.01 < delta <= 2 s).

Output: results/late_stationarity_re_tau_395.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
import public_databases as DB  # noqa: E402
from short_run_validation import uniform_profiles  # noqa: E402

KEYS = ('T', 'qx', 'qy')
TOLERANCE = 0.01                  # largest admissible difference of the half-window profiles and of their scatter
BULK_FIRST_OVER_LAST = 0.99
BULK_HALVES = 0.01
WINDOWS = (('blocks_17_32', 're_tau_395_blocks_17_32', 're_tau_395_blocks_17_24', 're_tau_395_blocks_25_32'),
           ('blocks_25_32', 're_tau_395_blocks_25_32', 're_tau_395_blocks_25_28', 're_tau_395_blocks_29_32'))


def block_profiles(run):
    """The profiles of the uniform-heat-flux scalar in each block of a run."""
    out = []
    for b in range(run.nblock):
        w = np.zeros(run.nblock); w[b] = 1.0
        out.append(uniform_profiles(run, run.cases(w, keys=['F1_A'])))
    return out


def profile_test(first, second, kawamura):
    p1, p2 = uniform_profiles(first), uniform_profiles(second)
    blocks_first, blocks_second = block_profiles(first), block_profiles(second)
    y = p1['y']; sel = (y >= 1.0) & (y <= 0.95 * first.re)
    out = {}
    for k in KEYS:
        peak = float(np.max(np.abs(kawamura[k])))
        d = (p1[k] - p2[k])[sel]; j = int(np.argmax(np.abs(d)))
        X1 = np.stack([q[k][sel] for q in blocks_first]); X2 = np.stack([q[k][sel] for q in blocks_second])
        se = np.hypot(X1.std(0, ddof=1) / np.sqrt(len(blocks_first)), X2.std(0, ddof=1) / np.sqrt(len(blocks_second)))
        out[k] = dict(delta=float(abs(d[j]) / peak), scatter=float(se[j] / peak), y_plus=float(y[sel][j]), signed=float(d[j] / peak))
    return out


def bulk_test(window):
    u = json.loads((C.OUT / f'validation_{window}.json').read_text())['uniform_heat_flux_scalar']
    b = np.array(u['bulk_temperature_by_block']); n = len(b) // 2
    first_over_last, halves = float(u['first_block_over_last']), float(b[:n].mean() / b[n:].mean())
    return dict(first_over_last=first_over_last, halves_ratio=halves,
                passes=bool(first_over_last >= BULK_FIRST_OVER_LAST and abs(halves - 1.0) <= BULK_HALVES))


def outcome(prof, bulk):
    if all(v['delta'] <= TOLERANCE and v['scatter'] <= TOLERANCE for v in prof.values()) and bulk['passes']:
        return 'stationary'
    if any(v['delta'] > max(TOLERANCE, 2 * v['scatter']) for v in prof.values()) or not bulk['passes']:
        return 'drifting'
    return 'unresolved'


def main():
    kawamura = DB.load_all()['K395']
    out = dict(rule='stationarity test of the late blocks of the uniform-heat-flux scalar at Re_tau = 395: profile test of '
                    'T, <u theta> and <v theta> between the two halves of the window (difference and its scatter over the '
                    'Kawamura 395 peak, tolerance 0.01), bulk test (first block over last at least 0.99, half-window means '
                    'within 1%); applied to blocks 17-32 and then to blocks 25-32')
    for key, window, first, second in WINDOWS:
        prof = profile_test(C.Run(C.RUNS / first), C.Run(C.RUNS / second), kawamura)
        bulk = bulk_test(window)
        out[key] = dict(profile_test=prof, bulk_test=bulk, outcome=outcome(prof, bulk))
        if out[key]['outcome'] == 'stationary':
            break
    stationary = [k for k, *_ in WINDOWS if out.get(k, {}).get('outcome') == 'stationary']
    out['decision'] = (f'the late window {stationary[0]} is stationary: its profiles are the stationary sample' if stationary else
                       'both late windows drift or are unresolved: the stationary profiles of the uniform-heat-flux scalar are '
                       'those of the fit with one decay time on blocks 1-32, with the measured discrepancy of the late profiles beside it')
    C.dump(C.OUT / 'late_stationarity_re_tau_395.json', out)
    for key, *_ in WINDOWS:
        if key in out:
            r = out[key]
            print(key, r['outcome'], {k: (round(v['delta'], 4), round(v['scatter'], 4)) for k, v in r['profile_test'].items()}, r['bulk_test'])
    print(out['decision'])


if __name__ == '__main__':
    main()
