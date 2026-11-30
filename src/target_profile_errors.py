"""Read the errors of the three relaxation variants on the twelve independent uniform-heating targets. Report the streamwise profile error over 5 <= y+ <= 100, the peak error, and the Nusselt-number error."""
from pathlib import Path
import hashlib
import json

import channel_moments as C

HERE = Path(__file__).resolve().parent
NODE = HERE.parent
SRC = C.OUT / 'rate_laws_and_prediction.json'
VARIANTS = (('CONST', 'two rate constants'), ('SHEAR', 'coefficient profiles c(y+)'), ('BUDGET', 'rates from the velocity budgets'))
KEYS = ('qx_inner', 'qx_peak', 'nusselt_error')


def main():
    table = json.loads(SRC.read_text())['prediction']['table']
    targets = sorted({k.split('|')[0] for k in table}, key=lambda n: (n[0], int(''.join(ch for ch in n if ch.isdigit()))))
    assert len(targets) == 12, targets
    per = {t: {v: {k: table[f'{t}|present180|{v}'][k] for k in KEYS} for v, _ in VARIANTS} for t in targets}
    ranges = {v: {k: dict(min=min(per[t][v][k] for t in targets), max=max(per[t][v][k] for t in targets),
                          argmin=min(targets, key=lambda t: per[t][v][k]), argmax=max(targets, key=lambda t: per[t][v][k]))
                  for k in KEYS} for v, _ in VARIANTS}
    closer = {k: sum(abs(per[t]['SHEAR'][k]) < abs(per[t]['CONST'][k]) for t in targets) for k in ('qx_inner', 'qx_peak')}
    out = dict(definition=__doc__, source=dict(file='results/rate_laws_and_prediction.json', sha256=hashlib.sha256(SRC.read_bytes()).hexdigest()),
               variants=dict(VARIANTS), targets=targets, per_target=per, ranges=ranges,
               coefficient_profiles_closer_than_two_constants=dict(targets=closer, of=len(targets)))
    C.OUT.mkdir(parents=True, exist_ok=True)
    (C.OUT / 'target_profile_errors.json').write_text(json.dumps(out, indent=1) + '\n')
    L = ['# Streamwise profile error over 5 <= y+ <= 100 on the twelve targets (calibration: present DNS, Re_tau = 180)', '',
         '| target | ' + ' | '.join(lab for _, lab in VARIANTS) + ' |', '|---|' + '---|' * len(VARIANTS)]
    for t in targets:
        L.append(f'| {t} | ' + ' | '.join(f"{100 * per[t][v]['qx_inner']:.1f} %" for v, _ in VARIANTS) + ' |')
    L.append('| range | ' + ' | '.join(f"{100 * ranges[v]['qx_inner']['min']:.1f}-{100 * ranges[v]['qx_inner']['max']:.1f} %" for v, _ in VARIANTS) + ' |')
    L += ['', f"Coefficient profiles closer than the two constants: profile error {closer['qx_inner']} of 12, peak {closer['qx_peak']} of 12."]
    (C.OUT / 'target_profile_errors.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
