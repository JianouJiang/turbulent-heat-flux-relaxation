"""A data set made of a range of whole blocks of a run, in the format of a completed run.

    python3 src/block_subset.py <source run> <destination run> <first block> <last block> ["note"]
    python3 src/block_subset.py --all        # the six ranges of re_tau_395 that the analyses read

Blocks are numbered from 1. The run at Re_tau = 395 (`re_tau_395`) was averaged over 32 blocks of 2.25 h/u_tau;
its predictions were recorded and first compared with the first 16 blocks (36 h/u_tau, `re_tau_395_blocks_1_16`),
before the averaging was continued to 72 h/u_tau. The later ranges are those of the stationarity test of the
uniform-heat-flux scalar (late_stationarity.py). `mean__*` of the new file is the mean of the chosen blocks;
`block__*` holds the chosen blocks; the samples of the time series (`times`, `tap__*`) are cut to the same range,
and everything else is copied. result.json is copied with run_complete set and with the block range and the
SHA-256 of the source recorded. The new run is written to data/derived_moments/<destination run>/
(HEATFLUX_DERIVED_MOMENTS), where `channel_moments.RUNS` finds it.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402


RANGES = (('re_tau_395', 're_tau_395_blocks_1_16', 1, 16, 'first 36 h/u_tau of averaging, the sample of the first comparison with the recorded predictions'),
          ('re_tau_395', 're_tau_395_blocks_17_32', 17, 32, 'late blocks for the uniform-heat-flux scalar'),
          ('re_tau_395', 're_tau_395_blocks_17_24', 17, 24, 'first half of the late blocks'),
          ('re_tau_395', 're_tau_395_blocks_25_32', 25, 32, 'second half of the late blocks; the shorter late window'),
          ('re_tau_395', 're_tau_395_blocks_25_28', 25, 28, 'first half of the shorter late window'),
          ('re_tau_395', 're_tau_395_blocks_29_32', 29, 32, 'second half of the shorter late window'))


def main(src, dst, first, last, note=''):
    src, dst = C.RUNS / src, C.DERIVED / dst
    first, last = int(first), int(last)
    z = np.load(src / 'raw_moments.npz', allow_pickle=False)
    meta = json.loads((src / 'result.json').read_text())
    nb = len(z['block_counts'])
    if not 1 <= first <= last <= nb:
        sys.exit(f'{src} holds {nb} whole blocks; asked for {first}-{last}')
    counts = z['block_counts'][first - 1:last]
    if np.any(counts != counts[0]):
        sys.exit('blocks of unequal size')
    per = int(counts[0])
    out = {}
    for name in z.files:
        if name.startswith('block__'):
            b = z[name][first - 1:last]
            out[name] = b
            out['mean__' + name[len('block__'):]] = b.mean(axis=0)
        elif name.startswith('mean__'):
            continue
        elif name == 'block_counts':
            out[name] = counts
        elif name == 'times':
            out[name] = z[name][(first - 1) * per:last * per]
        elif name.startswith('tap__'):
            out[name] = z[name][(first - 1) * per:last * per]
        else:
            out[name] = z[name]
    missing = [n for n in z.files if n.startswith('mean__') and n not in out]
    if missing:
        sys.exit(f'means without blocks: {missing[:3]}')
    dst.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dst / 'raw_moments.npz', **out)
    sha = {n: hashlib.sha256((src / n).read_bytes()).hexdigest() for n in ('raw_moments.npz', 'result.json')}
    meta.update(run_complete=True, samples=int(counts.sum()), blocks=int(len(counts)),
                block_subset=dict(source=src.name, first_block=first, last_block=last, source_blocks_available=nb,
                                  source_sha256=sha, source_run_complete=bool(meta.get('run_complete')), note=note,
                                  averaging_time=float(len(counts) * meta['block_time'])))
    for key in ('CFL_max', 'evolution_divergence_max', 'observer_divergence_max', 'pressure_identity_max'):
        meta.setdefault(key, None)
    C.dump(dst / 'result.json', meta)
    print(json.dumps(dict(destination=dst.name, blocks=[first, last], samples=int(counts.sum()),
                          averaging_time=meta['block_subset']['averaging_time'], arrays=len(out)), indent=1))


if __name__ == '__main__':
    if sys.argv[1:] == ['--all']:
        for row in RANGES:
            main(*row)
    else:
        main(*sys.argv[1:6])
