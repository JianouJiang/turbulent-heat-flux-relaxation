"""Check the baseline closure scores against their original release digests and the enlarged comparison. Recompute the heated-wall two-constant scores independently for the five test realizations, and check the calibration recipe."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

import channel_moments as C

HERE = Path(__file__).resolve().parent
NODE = HERE.parent
sys.path.insert(0, str(HERE))
RESULTS_DIR = C.OUT
ARCHIVED = {'closure_classes.json': 'da7f51664c406609cf90bb08c3d7a8c3a6876b5ce8c113407ff64e30b9154dec', 'closure_classes.md': 'c8c9c22efb03654003e34e324cc047b586fcc050506bfa7120518192cb5b6af4'}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def leaves(d, path=''):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaves(v, f'{path}/{k}')
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from leaves(v, f'{path}/{i}')
    else:
        yield path, d


def main(reference_sha):
    import closure_classes as CLASSES
    from removal_relaxation import partner
    from predictions import CONST, ConstantCalibration
    old_path, new_path = RESULTS_DIR / 'closure_classes.json', C.OUT / 'closure_classes_extended.json'
    actual = {name: sha(RESULTS_DIR / name) for name in reference_sha}
    out = {'R1': dict(passed=actual == reference_sha, sha256_release=reference_sha, sha256_rerun=actual)}
    # R2, R3
    old = json.loads(old_path.read_text()); new = json.loads(new_path.read_text())
    lo = dict(leaves({k: old[k] for k in ('kh2', 'other_wavenumbers', 'one_case_calibration')}))
    ln = dict(leaves({k: new[k] for k in ('kh2', 'other_wavenumbers', 'one_case_calibration')}))
    differ = [p for p, v in lo.items() if p not in ln or not (ln[p] == v or (isinstance(v, float) and np.isnan(v) and np.isnan(ln[p])))]
    numeric = sum(isinstance(v, (int, float)) and not isinstance(v, bool) for v in lo.values())
    out['R2'] = dict(passed=not differ, legacy_leaves=len(lo), numeric_legacy_leaves=numeric, differing=differ[:20], n_differing=len(differ))
    extra = sorted({p.split('/')[2] for p in ln if p not in lo})
    allowed = all(k.endswith('|REL-CONST') for k in extra)
    n_kh2 = sum(1 for k in extra if k in new['kh2']); n_other = sum(1 for k in extra if k in new['other_wavenumbers'])
    n_other_cases = len({k.split('|')[0] for k in old['other_wavenumbers']})
    out['R3'] = dict(passed=allowed and n_kh2 == 9 and n_other == n_other_cases, new_keys=len(extra), kh2_new=n_kh2,
                     other_new=n_other, other_cases=n_other_cases, examples=extra[:5])
    # R4: independent recomputation of the heated wall at kh = 2
    rows = []
    for seed in C.REALIZATIONS[1:]:
        run = C.realization(seed); cs = run.cases(keys=['wall_dev', partner('wall_dev')])
        f, fu = cs['wall_dev'], cs[partner('wall_dev')]
        eps, _ = C.epsilon_of(run, f)
        cp = CLASSES.Calibration(run, fu)
        rows.append(CLASSES.score(run, f, *CLASSES.rel_solve(run, f, ConstantCalibration(cp, f['R'], eps)), run.band()))
    med = {k: float(np.median([r[k] for r in rows])) for k in rows[0]}
    written = {k: new['kh2']['wall_dev|REL-CONST'][k]['median'] for k in med}
    out['R4'] = dict(passed=all(med[k] == written[k] for k in med), recomputed=med, written=written)
    # R5
    rec = json.loads((RESULTS_DIR / 'closure_constants_recipe.json').read_text())
    info = new.get('two_constant_class', {})
    ok5 = (info.get('constants') == dict(c_x=CONST['cx'], c_y=CONST['cy'], sigma_x=CONST['sigma'][0], sigma_y=CONST['sigma'][1])
           and round(rec['rate_constants']['c_x']['value'], 3) == CONST['cx'] and round(rec['rate_constants']['c_y']['value'], 3) == CONST['cy']
           and round(rec['transport_coefficients']['sigma_x'], 3) == CONST['sigma'][0] and round(rec['transport_coefficients']['sigma_y'], 3) == CONST['sigma'][1]
           and 'R1-R6' in info.get('calibration_sample', {}).get('rate_constants', '') and 'R1' in info.get('calibration_sample', {}).get('transport_coefficients', ''))
    out['R5'] = dict(passed=bool(ok5), recorded=info, recipe=dict(c_x=rec['rate_constants']['c_x']['value'], c_y=rec['rate_constants']['c_y']['value'],
                                                                   sigma_x=rec['transport_coefficients']['sigma_x'], sigma_y=rec['transport_coefficients']['sigma_y']))
    out['all_passed'] = all(v['passed'] for v in out.values() if isinstance(v, dict))
    out['classes_unchanged_to_the_last_digit'] = out['R2']['passed'] and out['R1']['passed']
    out['definition'] = __doc__
    out['files'] = dict(legacy=old_path.name, legacy_sha256=sha(old_path), extended=new_path.name,
                        extended_sha256=sha(new_path))
    (C.OUT / 'closure_regression.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
    for k in ('R1', 'R2', 'R3', 'R4', 'R5'):
        v = out[k]
        print(('PASS' if v['passed'] else 'FAIL'), k, json.dumps({a: b for a, b in v.items() if a not in ('passed', 'recorded')}, default=float)[:400])
    print('ALL PASSED' if out['all_passed'] else 'REGRESSION FAILED')
    sys.exit(0 if out['all_passed'] else 1)


if __name__ == '__main__':
    main(ARCHIVED)
