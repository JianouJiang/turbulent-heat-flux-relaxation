#!/usr/bin/env python3
"""Download the accumulated moments of the simulations of this study and check every byte against its SHA-256.

    python3 -I data/fetch_dns_moments.py                    # all 21 runs and the recorded predictions, 2.2 GB
    python3 -I data/fetch_dns_moments.py re_tau_395 small_box   # only these runs
    python3 -I data/fetch_dns_moments.py --list               # what is available, with sizes
    python3 -I data/fetch_dns_moments.py --check              # verify runs already under data/dns_moments/

The files are assets of the release `data-v1` of this repository, one tar file per run. Each is downloaded, its
digest compared with `data/dns_moments_manifest.json`, unpacked into `data/dns_moments/<run>/` (or the directory
named by HEATFLUX_DNS_MOMENTS), and the digests of the two files inside compared again. A file with another digest
is deleted and reported. If the plain download is refused (while the repository is private), the GitHub command-line
tool is used when it is installed and logged in: `gh release download data-v1 -R <repository>`.

Run it with `-I` (isolated mode): the downloaded archives are data from the network.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'data' / 'dns_moments_manifest.json'
REPOSITORY = 'JianouJiang/turbulent-heat-flux-relaxation'
TAG = 'data-v1'
DEST = Path(os.environ.get('HEATFLUX_DNS_MOMENTS', ROOT / 'data' / 'dns_moments'))


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def download(asset, target):
    url = f'https://github.com/{REPOSITORY}/releases/download/{TAG}/{asset}'
    try:
        with urllib.request.urlopen(url, timeout=120) as r, open(target, 'wb') as f:
            shutil.copyfileobj(r, f, 1 << 22)
        return True
    except Exception as exc:
        if shutil.which('gh'):
            res = subprocess.run(['gh', 'release', 'download', TAG, '-R', REPOSITORY, '-p', asset, '-O', str(target), '--clobber'],
                                 capture_output=True, text=True)
            if res.returncode == 0:
                return True
            print(f'  {asset}: download refused ({exc}); gh: {res.stderr.strip()[:200]}')
        else:
            print(f'  {asset}: download refused ({exc}); install and log in to the GitHub command-line tool, or download it by hand from {url}')
        return False


def unpack(tar_path, entry):
    """Unpack one run's tar file, refusing any member outside its run directory.

    The recorded predictions are stored in the release under the working names of the runs; each file is given the
    name of the manifest that carries its SHA-256."""
    name = Path(entry['asset']).stem
    with tarfile.open(tar_path) as t:
        for m in t.getmembers():
            p = Path(m.name)
            if p.is_absolute() or '..' in p.parts or p.parts[0] != name or not (m.isfile() or m.isdir()):
                raise ValueError(f'unexpected member {m.name!r} in {tar_path.name}')
        t.extractall(DEST)
    if 'files' in entry:
        by_digest = {s: f for f, s in entry['files'].items()}
        for p in sorted((DEST / name).iterdir()):
            if p.is_file() and p.name not in entry['files']:
                target = by_digest.get(sha256(p))
                if target is not None:
                    p.replace(DEST / name / target)
    return DEST / name


def check_run(name, entry):
    d = DEST / name
    if name == 'recorded_predictions':
        return all((d / f).exists() and sha256(d / f) == s for f, s in entry['files'].items())
    return ((d / 'raw_moments.npz').exists() and sha256(d / 'raw_moments.npz') == entry['raw_moments_sha256']
            and (d / 'result.json').exists() and sha256(d / 'result.json') == entry['result_json_sha256'])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('runs', nargs='*')
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--check', action='store_true')
    a = ap.parse_args()
    manifest = json.loads(MANIFEST.read_text())
    runs = a.runs or list(manifest)
    unknown = [r for r in runs if r not in manifest]
    if unknown:
        sys.exit(f'unknown run(s): {unknown}; available: {list(manifest)}')
    if a.list:
        for r, e in manifest.items():
            print(f"{r:36s} {e['asset_bytes'] / 1e6:8.1f} MB" + (f"   Re_tau {e['Re_tau']:.0f}, {e['samples']} samples in {e['blocks']} blocks" if 'Re_tau' in e else ''))
        print(f"total {sum(e['asset_bytes'] for e in manifest.values()) / 1e9:.2f} GB")
        return
    DEST.mkdir(parents=True, exist_ok=True)
    failed = []
    for r in runs:
        e = manifest[r]
        if check_run(r, e):
            print(f'  {r}: present and verified')
            continue
        if a.check:
            print(f'  {r}: missing or different'); failed.append(r); continue
        tmp = DEST / (e['asset'] + '.part')
        print(f"  {r}: downloading {e['asset_bytes'] / 1e6:.1f} MB")
        if not download(e['asset'], tmp):
            failed.append(r); tmp.unlink(missing_ok=True); continue
        if sha256(tmp) != e['asset_sha256']:
            print(f'  {r}: digest differs from the manifest; file deleted'); failed.append(r); tmp.unlink(); continue
        try:
            unpack(tmp, e)
        finally:
            tmp.unlink(missing_ok=True)
        if check_run(r, e):
            print(f'  {r}: verified')
        else:
            print(f'  {r}: unpacked files differ from the manifest'); failed.append(r)
    if failed:
        sys.exit(f'not available or not verified: {failed}')
    print(f'all {len(runs)} verified under {DEST}')


if __name__ == '__main__':
    main()
