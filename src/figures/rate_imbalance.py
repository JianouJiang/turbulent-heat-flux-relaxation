"""Summarize the shift of the removal-rate ratio when the force-form budget imbalance is counted as removal in Figure 6(a)."""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault('MPLBACKEND', 'Agg')
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fig06_second_re as F  # noqa: E402

OUT = F.S.RESULTS / 'rate_imbalance.json'


def main():
    rows, _ = F.collect()
    groups = {'bulk': [r for r in rows if r['fam'] != 'wall'], 'wall': [r for r in rows if r['fam'] == 'wall']}
    out = dict(definition='R(A - N) - R(D) for every point of Fig. 6(a): the band rate ratio with the imbalance of the '
                          'force-form flux budget counted as removal, minus the measured ratio (long_run_profiles_<run>.json and '
                          'response_profiles.json: rate_ratio_residual_as_removal_x; conventional_rate.json and prediction_scores_<run>.json: '
                          'the ratio); points as fig06_second_re.collect() returns them',
               n_points=len(rows), groups={})
    for g, sel in groups.items():
        d = [(r['alt'] - r['R'], r) for r in sel]
        assert all(x > 0 for x, _ in d), g
        lo = min(d, key=lambda t: t[0]); hi = max(d, key=lambda t: t[0])
        def where(t):
            x, r = t
            return dict(change=x, source=r['src'], family=r['fam'], kh=r['kh'], Re_tau=r['re'], name=r.get('name'))
        out['groups'][g] = dict(n=len(sel), min=lo[0], max=hi[0], min_at=where(lo), max_at=where(hi),
                                by_source={s: dict(n=len([x for x, r in d if r['src'] == s]),
                                                   min=min([x for x, r in d if r['src'] == s]),
                                                   max=max([x for x, r in d if r['src'] == s]))
                                           for s in sorted({r['src'] for r in sel})})
    OUT.write_text(json.dumps(out, indent=1) + '\n')
    print(f"wrote {OUT}: bulk {out['groups']['bulk']['min']:.5f}-{out['groups']['bulk']['max']:.5f} "
          f"({out['groups']['bulk']['n']} points), heated wall {out['groups']['wall']['min']:.5f}-{out['groups']['wall']['max']:.5f} "
          f"({out['groups']['wall']['n']} points)")


if __name__ == '__main__':
    main()
