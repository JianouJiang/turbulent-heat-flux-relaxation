"""Table III: response of the streamwise heat flux to streamwise-periodic heating, by family, Reynolds number and
wavelength group.

Reads results/*.json and the recorded predictions (data/dns_moments/recorded_predictions/) and writes
  results/tab3_response.json        every printed value with its source file and key
  output/tables/tab3_response.tex   REVTeX tabular body for a page-wide table* (generated; do not edit)

Families: prescribed profiles m = 1 and 2, prescribed profiles m = 3-8, the volumetric source with a free mean, the
heated wall. Within a family the rows are the Reynolds numbers and, at each, the wavelength groups lambda+ = 2 pi
Re_tau/kh of the data sets: at Re_tau = 180 the six realizations at kh = 2 (conventional_rate.json: median, and the
range over the realizations in a second line), the wavenumber sweep kh = 0.5-4, the long-wave run kh = 0.0625-2 and
the heated wall at twelve wavenumbers kh = 0.5-6; at Re_tau = 395 the run re_tau_395, blocks 1-32 (72 h/u_tau; the
first 36 h/u_tau, re_tau_395_blocks_1_16, have their own files and are not drawn in this table). Groups are split
where a statement recorded beforehand changes (kh = 1 for the rebuilt error) and, for the heated wall, at
lambda+ = 400 (the short waves where its band ratio falls below one). Each cell is the range over the cases of the
row.

Columns (streamwise flux, band 5 <= y+ <= 60):
  R            band removal rate over the flux-weighted conventional rate (conventional_rate.json:over_conventional_x;
               prediction_scores_<run>.json:rate_over_conventional_x);
  half-width   95% block-bootstrap half-width of R of one run (prediction_scores_<run>.json:rate_bootstrap_x; nearest
               rounding of the observed range); for the wavenumber sweep (kh <= 2) and the heated wall at twelve
               wavenumbers instead an upper bound "<=", the scatter of two runs combined in quadrature
               (short_run_validation.json:small_box.cases / fine_grid.wavenumbers, rate_x_scatter), rounded outward
               (up) at two significant digits and checked to cover every source value of its row (sig2_up); none for
               the six realizations, whose range is printed instead;
  local ratio  Re r_c(y)/r0(y): extremes over all heights, and the range outside the gaps (heights where |q_x| is
               below the gap fraction of its band maximum, and the two ends of a segment between adjacent heights on
               which the complex amplitude passes closer to zero than that: response_profiles.gap_mask, unchanged by
               a shift of the heating wave; response_profiles.json, long_run_profiles_<run>.json). The band columns
               use every height with its cell-width weight; the gaps change only the local column;
  residual     budget residual over removal, per cent (residual_over_removal_x of the same files);
  rebuilt      relative profile error of the flux rebuilt from its drive with the conventional rate;
  gain, lag    ||q||/||drive/r0|| and lag of the flux behind its drive (degrees).
Statements recorded beforehand (predictions_<run>.json, scored in prediction_scores_<run>.json:checks; an entry whose
statement starts "not recorded, for information" is never counted): a line "recorded" with the bound and its
outcome, "held" or the number of cases outside. The row outcomes are checked against the cases that the scorer lists
outside.

Every numeral of the fragment (the cells, the wavenumbers and wavelengths of each row, the bounds recorded beforehand
and the counts outside them, the profile numbers m and Reynolds numbers of the family lines, and the numbers of the
foot) is printed as a macro \\nTbThree...{} of numbers.tex: the unrounded value(s) of each macro and its format are
stored under "cells" of tab3_response.json and written to numbers.tex by src/numbers/numbers_tables.py. The "printed"
fields of tab3_response.json keep the printed text of each cell.

Usage (from the repository root):  python3 src/tables/tab3_response.py [--tex-out FILE]
"""
import argparse
import json
import math
import re as regex          # 're' is the Reynolds number in the loops below
import statistics
import sys
from decimal import Decimal, ROUND_CEILING
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from table_format import Cell, Cells, SLOT, expand, letters  # noqa: E402
import channel_moments as C  # noqa: E402
REV = C.OUT
OUT_JSON = REV / 'tab3_response.json'
OUT_TEX = C.OUTPUT / 'tables' / 'tab3_response.tex'
NCOL = 10
SECOND_RE = 're_tau_395'          # second Reynolds number: blocks 1-32 (72 h/u_tau); the first 36 h are re_tau_395_blocks_1_16

_cache = {}


def load(name):
    """A results file, or a file of predictions recorded before analysis (read from C.RECORDED)."""
    if name not in _cache:
        _cache[name] = json.loads(((C.RECORDED if name.startswith('predictions_') else REV) / name).read_text())
    return _cache[name]


def get(name, path):
    d = load(name)
    for p in path:
        d = d[p]
    return d


def src(name, path, value=None):
    v = get(name, path) if value is None else value
    return dict(file=name, key='.'.join(str(p) for p in path), value=v)


# ---------------------------------------------------------------------------------------------------------------
# formatting
# ---------------------------------------------------------------------------------------------------------------
def num(v, d):
    s = f'{v:.{d}f}'
    if s.startswith('-'):
        return '$-$' + s[1:]
    return s


def rng(values, d, paren=False):
    lo, hi = min(values), max(values)
    a, b = num(lo, d), num(hi, d)
    if a == b:
        t = a
    elif lo < 0 or hi < 0:
        t = f'{a} to {b}'
    else:
        t = f'{a}--{b}'
    return f'({t})' if paren else t


def sig2(v):
    """Two significant digits, trailing zeros kept (0.0060, 0.011, 0.020)."""
    r = float(f'{v:.2g}')                              # rounded first, so that 0.0995 gives 0.10
    d = max(0, 1 - math.floor(math.log10(abs(r))))
    return f'{v:.{d}f}'


def sig2_up(v):
    """Upper bound at two significant digits, rounded OUTWARD (up): 0.01809101 -> 0.019, 0.00853290 -> 0.0086,
    0.01144908 -> 0.012, 0.0198862 -> 0.020. Decimal arithmetic on the shortest repr of the float, so a value that
    prints exactly at two digits is not pushed up; the printed bound is asserted >= the value."""
    assert v > 0, v
    x = Decimal(repr(v))
    e = x.adjusted()                                   # exponent of the leading digit
    r = x.quantize(Decimal(1).scaleb(e - 1), rounding=ROUND_CEILING)
    if r.adjusted() > e:                               # 0.0996 -> 0.100: keep two significant digits (0.10)
        r = r.quantize(Decimal(1).scaleb(e), rounding=ROUND_CEILING)
    out = format(r, 'f')
    assert float(out) >= v, (v, out)
    return out


def rng_sig(values):
    a, b = sig2(min(values)), sig2(max(values))
    return a if a == b else f'{a}--{b}'


def lam(re, kh):
    return 2 * math.pi * re / kh


def fmt_lam(v):
    n = int(round(v))
    return f'{n // 1000}\\,{n % 1000:03d}' if n >= 10000 else str(n)


def fmt_kh(khs):
    ks = sorted(set(khs))
    g = lambda v: f'{v:g}'  # noqa: E731
    if len(ks) == 1:
        return g(ks[0])
    if len(ks) == 2:
        return ', '.join(g(k) for k in ks)
    return f'{g(ks[0])}--{g(ks[-1])}'


# ---------------------------------------------------------------------------------------------------------------
# data sets
# ---------------------------------------------------------------------------------------------------------------
def reynolds(run_dir):
    for r in load('tab1_simulations.json')['rows']:
        if run_dir in r['runs']:
            return r['Re_tau'], src('tab1_simulations.json', ['rows', load('tab1_simulations.json')['rows'].index(r), 'Re_tau'])
    raise KeyError(run_dir)


def six_realizations(names):
    """conventional_rate.json at kh = 2 over R1-R6: medians (main line) and ranges over the realizations (second line)."""
    CONVENTIONAL, AP = 'conventional_rate.json', 'response_profiles.json'
    re, re_src = reynolds('realization_1')
    main, sub, sources = {}, {}, {'Re_tau': re_src}
    cases = []
    for n in names:
        e = get(CONVENTIONAL, ['kh2', n]); per = get(AP, ['kh2', n, 'per_realization'])
        labels = sorted(per)
        kh = 2.0
        case = dict(name=n, kh=kh)
        for key, conv_key in (('R', 'over_conventional_x'), ('gain', 'gain_x'), ('lag', 'lag_behind_drive_x')):
            case[key] = (e[conv_key]['median'], e[conv_key]['min'], e[conv_key]['max'])
            sources.setdefault(key, []).append(src(CONVENTIONAL, ['kh2', n, conv_key]))
        er = e['rebuilt_conventional_x']['error']
        case['err'] = (er['median'], er['min'], er['max'])
        sources.setdefault('err', []).append(src(CONVENTIONAL, ['kh2', n, 'rebuilt_conventional_x', 'error']))
        import statistics
        for key, pkey, j in (('loc_lo', 'local_ratio_unmasked_x', 0), ('loc_hi', 'local_ratio_unmasked_x', 1),
                             ('shown_lo', 'local_ratio_shown_x', 0), ('shown_hi', 'local_ratio_shown_x', 1)):
            v = [per[r][pkey][j] for r in labels]
            case[key] = (statistics.median(v), min(v), max(v))
            sources.setdefault(key, []).extend(src(AP, ['kh2', n, 'per_realization', r, pkey, j]) for r in labels)
        v = [100 * per[r]['residual_over_removal_x'] for r in labels]
        case['res'] = (statistics.median(v), min(v), max(v))
        sources.setdefault('res', []).extend(src(AP, ['kh2', n, 'per_realization', r, 'residual_over_removal_x']) for r in labels)
        cases.append(case)
    first = lambda key: [c[key][0] for c in cases]  # noqa: E731
    lo = lambda key: [c[key][1] for c in cases]  # noqa: E731
    hi = lambda key: [c[key][2] for c in cases]  # noqa: E731
    main = dict(R=rng(first('R'), 3), hw='--', loc=rng(first('loc_lo') + first('loc_hi'), 2), shown=rng(first('shown_lo') + first('shown_hi'), 2),
                res=rng(first('res'), 2), err=rng(first('err'), 3), gain=rng(first('gain'), 2), lag=rng(first('lag'), 1))
    sub = dict(R=rng(lo('R') + hi('R'), 3, True), hw='', loc=rng(lo('loc_lo') + hi('loc_hi'), 2, True), shown=rng(lo('shown_lo') + hi('shown_hi'), 2, True),
               res=rng(lo('res') + hi('res'), 2, True), err=rng(lo('err') + hi('err'), 3, True), gain=rng(lo('gain') + hi('gain'), 2, True),
               lag=rng(lo('lag') + hi('lag'), 1, True))
    span = lambda v: [min(v), max(v)]  # noqa: E731
    cells = dict(R=Cell(SLOT, (span(first('R')), 'rng', 3)), hw='--', loc=Cell(SLOT, (span(first('loc_lo') + first('loc_hi')), 'rng', 2)),
                 shown=Cell(SLOT, (span(first('shown_lo') + first('shown_hi')), 'rng', 2)), res=Cell(SLOT, (span(first('res')), 'rng', 2)),
                 err=Cell(SLOT, (span(first('err')), 'rng', 3)), gain=Cell(SLOT, (span(first('gain')), 'rng', 2)), lag=Cell(SLOT, (span(first('lag')), 'rng', 1)))
    sub_cells = {key: Cell('(' + SLOT + ')', (span(lo(a) + hi(b)), 'rng', d)) for key, a, b, d in
                 (('R', 'R', 'R', 3), ('loc', 'loc_lo', 'loc_hi', 2), ('shown', 'shown_lo', 'shown_hi', 2), ('res', 'res', 'res', 2),
                  ('err', 'err', 'err', 3), ('gain', 'gain', 'gain', 2), ('lag', 'lag', 'lag', 1))}
    sub_cells['hw'] = ''
    return dict(re=re, kh=[2.0] * len(names), n=len(names), main=main, sub=sub, sub_label='range', cases=cases, sources=sources,
                cells=cells, sub_cells=sub_cells, names=list(names))


def single_conventional(run_dir, names, scatter=None):
    """One run analysed by conventional_rate.py (wavenumber sweep, or the heated wall at twelve wavenumbers)."""
    CONVENTIONAL, AP = 'conventional_rate.json', 'response_profiles.json'
    re, re_src = reynolds(run_dir)
    sources = {'Re_tau': re_src}
    vals = {k: [] for k in ('R', 'loc', 'shown', 'res', 'err', 'gain', 'lag', 'hw')}
    khs, hw_khs = [], []
    for n in names:
        p = ['wavenumber', run_dir, n]
        e = get(CONVENTIONAL, p); pr = get(AP, p)
        khs.append(e['kh'])
        for key, path in (('R', ['over_conventional_x']), ('err', ['rebuilt_conventional_x', 'error']), ('gain', ['gain_x']), ('lag', ['lag_behind_drive_x'])):
            vals[key].append(get(CONVENTIONAL, p + path)); sources.setdefault(key, []).append(src(CONVENTIONAL, p + path))
        vals['loc'] += pr['local_ratio_unmasked_x']; vals['shown'] += pr['local_ratio_shown_x']
        vals['res'].append(100 * pr['residual_over_removal_x'])
        for key, pkey in (('loc', 'local_ratio_unmasked_x'), ('shown', 'local_ratio_shown_x'), ('res', 'residual_over_removal_x')):
            sources.setdefault(key, []).append(src(AP, p + [pkey]))
        if scatter:
            section, field = scatter
            lst = get('short_run_validation.json', section)
            hit = [(i, c) for i, c in enumerate(lst) if c['name'] == (n if field == 'name' else n)]
            if hit:
                i, c = hit[0]
                assert abs(c['rate_x'][1] - get(CONVENTIONAL, p + ['over_conventional_x'])) < 1e-9, (run_dir, n)   # same run, same case
                vals['hw'].append(c['rate_x_scatter']); sources.setdefault('hw', []).append(src('short_run_validation.json', section + [i, 'rate_x_scatter']))
                hw_khs.append(e['kh'])
    bound = None
    if vals['hw']:
        b = sig2_up(max(vals['hw']))
        assert all(float(b) >= v for v in vals['hw']), (run_dir, names, b, vals['hw'])    # the bound covers its row
        bound = dict(kind='upper bound: scatter of two runs combined in quadrature, rounded outward at two significant digits',
                     printed=b, source_values=vals['hw'], source_max=max(vals['hw']), covers_every_source=True)
    main = dict(R=rng(vals['R'], 3), hw=('$\\le$' + bound['printed']) if bound else '--', loc=rng(vals['loc'], 2), shown=rng(vals['shown'], 2),
                res=rng(vals['res'], 2), err=rng(vals['err'], 3), gain=rng(vals['gain'], 2), lag=rng(vals['lag'], 1))
    cells = {key: Cell(SLOT, ([min(vals[key]), max(vals[key])], 'rng', d)) for key, d in
             (('R', 3), ('loc', 2), ('shown', 2), ('res', 2), ('err', 3), ('gain', 2), ('lag', 1))}
    cells['hw'] = Cell('$\\le$' + SLOT, (max(vals['hw']), 'sig2_up')) if bound else '--'
    return dict(re=re, kh=khs, n=len(names), main=main, sources=sources, hw_cases=len(vals['hw']), hw_bound=bound,
                cells=cells, names=list(names), hw_khs=hw_khs)


def single_scored(tag, names):
    """A run scored against its recorded predictions (prediction_scores_<run>.json, long_run_profiles_<run>.json)."""
    S, X = f'prediction_scores_{tag}.json', f'long_run_profiles_{tag}.json'
    re, re_src = reynolds(tag)
    sources = {'Re_tau': re_src}
    vals = {k: [] for k in ('R', 'loc', 'shown', 'res', 'err', 'gain', 'lag', 'hw')}
    khs = []
    for n in names:
        c = get(S, ['cases', n]); x = get(X, ['cases', n])
        khs.append(c['kh'])
        for key, skey in (('R', 'rate_over_conventional_x'), ('hw', 'rate_bootstrap_x'), ('err', 'rebuilt_error_x'), ('gain', 'gain_x'), ('lag', 'lag_x')):
            vals[key].append(c[skey]); sources.setdefault(key, []).append(src(S, ['cases', n, skey]))
        vals['loc'] += x['local_ratio_unmasked_x']; vals['shown'] += x['local_ratio_shown_x']; vals['res'].append(100 * x['residual_over_removal_x'])
        for key, xkey in (('loc', 'local_ratio_unmasked_x'), ('shown', 'local_ratio_shown_x'), ('res', 'residual_over_removal_x')):
            sources.setdefault(key, []).append(src(X, ['cases', n, xkey]))
    main = dict(R=rng(vals['R'], 3), hw=rng_sig(vals['hw']), loc=rng(vals['loc'], 2), shown=rng(vals['shown'], 2), res=rng(vals['res'], 2),
                err=rng(vals['err'], 3), gain=rng(vals['gain'], 2), lag=rng(vals['lag'], 1))
    cells = {key: Cell(SLOT, ([min(vals[key]), max(vals[key])], 'rng', d)) for key, d in
             (('R', 3), ('loc', 2), ('shown', 2), ('res', 2), ('err', 3), ('gain', 2), ('lag', 1))}
    cells['hw'] = Cell(SLOT, ([min(vals['hw']), max(vals['hw'])], 'rng_sig'))
    row = dict(re=re, kh=khs, n=len(names), main=main, sources=sources, cells=cells, names=list(names))
    row['recorded'], row['outcome'], row['recorded_detail'], row['recorded_cells'] = recorded(tag, names)
    return row


# ---------------------------------------------------------------------------------------------------------------
# statements recorded beforehand
# ---------------------------------------------------------------------------------------------------------------
def scored_checks(tag):
    """Checks of the scorer that count: every entry except those recorded=False or 'not recorded, ...'."""
    out = []
    for i, c in enumerate(get(f'prediction_scores_{tag}.json', ['checks'])):
        if c.get('recorded', True) is False or c['statement'].startswith('not recorded'):
            continue
        out.append((i, c))
    return out


def family(n):
    return 'wall' if n.startswith('wall') else ('source' if n.startswith('src') else 'prescribed')


def recorded(tag, names):
    P, S = f'predictions_{tag}.json', f'prediction_scores_{tag}.json'
    iv = get(P, ['intervals']); cases = get(S, ['cases'])
    rec, out, detail = {}, {}, []
    parts = {}                                     # the bound of each column as a template and its numbers
    fam = family(names[0])

    def outcome(key, bad, statement_sources):
        out[key] = 'held' if not bad else f'{len(bad)}/{len(names)} out'
        detail.append(dict(column=key, bound=rec[key], outside=sorted(bad), sources=statement_sources))
        t, ps = parts[key]
        parts[key] = Cell(t + ' held', *ps) if not bad else Cell(t + ', ' + SLOT + ' out', *ps, ([len(bad), len(names)], 'outof'))

    # band rate ratio: the interval at Re_tau = 180, the wall-unit collapse at the second Reynolds number
    wu = get(P, []).get('wall_unit_collapse')
    if wu:
        tol = wu['tolerance_rate']
        rec['R'] = f'$\\pm${tol:g}'
        parts['R'] = ('$\\pm$' + SLOT, [(tol, 'g')])
        bad = [n for n in names if wu['cases'][n] and wu['cases'][n]['inside_range'] and abs(cases[n]['rate_over_conventional_x'] - wu['cases'][n]['rate_x']) > tol]
        outcome('R', bad, [src(P, ['wall_unit_collapse', 'tolerance_rate'])] + [src(P, ['wall_unit_collapse', 'cases', n, 'rate_x']) for n in names])
        for key, stat, tkey, ckey, fmtv in (('gain', 'gain_x', 'tolerance_gain', 'gain_x', '{:g}'), ('lag', 'lag_x', 'tolerance_lag_deg', 'lag_x', '{:g}')):
            tol = wu[tkey]; rec[key] = '$\\pm$' + fmtv.format(tol)
            assert fmtv == '{:g}'; parts[key] = ('$\\pm$' + SLOT, [(tol, 'g')])
            bad = [n for n in names if wu['cases'][n] and wu['cases'][n]['inside_range'] and abs(cases[n][stat] - wu['cases'][n][ckey]) > tol]
            outcome(key, bad, [src(P, ['wall_unit_collapse', tkey])] + [src(P, ['wall_unit_collapse', 'cases', n, ckey]) for n in names])
    else:
        sect = {'prescribed': 'prescribed_profiles', 'wall': 'heated_wall', 'source': 'volumetric_source'}[fam]
        lo, hi = iv['rate_over_conventional_x'][sect]['interval']
        rec['R'] = f'{lo:.2f}--{hi:.2f}'
        parts['R'] = (SLOT, [([lo, hi], 'rng_f', 2)])
        bad = [n for n in names if not lo <= cases[n]['rate_over_conventional_x'] <= hi]
        outcome('R', bad, [src(P, ['intervals', 'rate_over_conventional_x', sect, 'interval'])])
    # rebuilt error: one interval for kh >= 1, another below
    kh = {cases[n]['kh'] >= 1 for n in names}
    assert len(kh) == 1, names
    which = 'interval_kh_1_and_above' if kh.pop() else 'interval_below_kh_1'
    lo, hi = iv['rebuilt_from_drive_error_x'][which]
    rec['err'] = f'{lo:.2f}--{hi:.2f}'
    parts['err'] = (SLOT, [([lo, hi], 'rng_f', 2)])
    bad = [n for n in names if not lo <= cases[n]['rebuilt_error_x'] <= hi]
    outcome('err', bad, [src(P, ['intervals', 'rebuilt_from_drive_error_x', which])])
    return rec, out, detail, parts


def cross_check(tag, rows):
    """Union of the row failures must equal the cases the scorer lists outside, statement by statement."""
    found = {}
    for r in rows:
        for d in r.get('recorded_detail', []):
            found.setdefault(d['column'], set()).update(d['outside'])
    table = dict(R=set(), err=set(), gain=set(), lag=set())
    for i, c in scored_checks(tag):
        s = c['statement']; bad = set(c.get('outside') or {})
        if s.startswith('band rate over conventional, streamwise') or s.startswith('wall-unit collapse of rate_over_conventional_x'):
            table['R'] |= bad
        elif s.startswith('flux rebuilt from the measured drive, streamwise error'):
            table['err'] |= bad
        elif s.startswith('wall-unit collapse of gain_x'):
            table['gain'] |= bad
        elif s.startswith('wall-unit collapse of lag_x'):
            table['lag'] |= bad
    for key in table:
        assert found.get(key, set()) == table[key], (tag, key, found.get(key), table[key])
    return {k: sorted(v) for k, v in table.items()}


def other_statements(tag):
    """Scored statements on R not shown in the table columns (interval at 395, own uniform member, wall-normal collapse)."""
    out = []
    for i, c in scored_checks(tag):
        s = c['statement']
        if s.startswith(('each prescribed-profile case', 'wall-unit collapse of rate_over_conventional_y')) or \
                (get(f'predictions_{tag}.json', []).get('wall_unit_collapse') and s.startswith('band rate over conventional, streamwise')):
            out.append(dict(statement=s, met=c['met'], source=src(f'prediction_scores_{tag}.json', ['checks', i, 'met'])))
    return out


# ---------------------------------------------------------------------------------------------------------------
def build():
    sweep = ('wavenumber_sweep', [f'dev1_k{k}' for k in ('0p5', '1', '2', '4')], [f'dev6_k{k}' for k in ('0p5', '1', '2', '4')],
             [f'wall_dev_k{k}' for k in ('0p5', '1', '2', '4')])
    SMALL_BOX_CASES = (['small_box', 'cases'], 'name'); FINE_GRID_CASES = (['fine_grid', 'wavenumbers'], 'name')
    groups = [
        ('Prescribed profiles $m = 1$ and 2', 180, [
            ('six', six_realizations(['dev1', 'dev2'])),
            ('sweep', single_conventional('wavenumber_sweep', sweep[1], SMALL_BOX_CASES)),
            ('long', single_scored('long_waves', ['dev1_k1', 'dev2_k1'])),
            ('long', single_scored('long_waves', ['dev1_k0p0625', 'dev1_k0p125', 'dev1_k0p25', 'dev1_k0p75', 'dev2_k0p25']))]),
        ('Prescribed profiles $m = 1$ and 2', 395, [
            ('second', single_scored(SECOND_RE, ['dev1_k1', 'dev1_k2', 'dev1_k4', 'dev2_k4'])),
            ('second', single_scored(SECOND_RE, ['dev1_k0p5']))]),
        ('Prescribed profiles $m = 3$--8', 180, [
            ('six', six_realizations([f'dev{m}' for m in range(3, 9)])),
            ('sweep', single_conventional('wavenumber_sweep', sweep[2], SMALL_BOX_CASES)),
            ('long', single_scored('long_waves', [f'dev{m}_k1' for m in range(3, 9)])),
            ('long', single_scored('long_waves', [f'dev{m}_k0p25' for m in range(3, 9)])),
            ('example', single_scored('long_waves', ['dev4_k0p25']))]),
        ('Volumetric source with a free mean', 180, [
            ('long', single_scored('long_waves', ['src_k1', 'src_k2'])),
            ('long', single_scored('long_waves', ['src_k0p25']))]),
        ('Volumetric source with a free mean', 395, [
            ('second', single_scored(SECOND_RE, ['src_k2', 'src_k4']))]),
        ('Heated wall', 180, [
            ('six', six_realizations(['wall_dev'])),
            ('sweep', single_conventional('wavenumber_sweep', sweep[3], SMALL_BOX_CASES)),
            ('long', single_scored('long_waves', ['wall_dev_k0p0625', 'wall_dev_k0p125', 'wall_dev_k0p25'])),
            ('dense', single_conventional('wall_twelve_wavenumbers', [f'wall_k{j}' for j in range(1, 6)], FINE_GRID_CASES)),
            ('dense', single_conventional('wall_twelve_wavenumbers', [f'wall_k{j}' for j in range(6, 13)], FINE_GRID_CASES))]),
        ('Heated wall', 395, [
            ('second', single_scored(SECOND_RE, ['wall_dev_k1', 'wall_dev_k2', 'wall_dev_k4'])),
            ('second', single_scored(SECOND_RE, ['wall_dev_k0p5'])),
            ('second', single_scored(SECOND_RE, ['wall_dev_k9', 'wall_dev_k13']))]),
    ]
    return groups


COLW = dict(R='Rate', hw='Hw', loc='Loc', shown='Shown', res='Res', err='Err', gain='Gain', lag='Lag')
COLD = dict(R='band rate ratio R (band removal rate over the flux-weighted conventional rate)',
            hw='95% block-bootstrap half-width of R (or an upper bound: the scatter of two runs in quadrature, rounded up)',
            loc='local ratio Re r_c/r_0, extremes over all heights of the band', shown='local ratio Re r_c/r_0 outside the gaps',
            res='budget residual over the removal, per cent', err='relative profile error of the flux rebuilt from its drive with the conventional rate',
            gain='gain ||q||/||G/r_0||', lag='lag of the flux behind its drive, degrees')


def keys_of(sources):
    """'file:key' of every source of a cell (in order, without repeats)."""
    out = []
    for x in sources if isinstance(sources, list) else [sources]:
        t = f"{x['file']}:{x['key']}"
        if t not in out:
            out.append(t)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--tex-out', type=Path, default=OUT_TEX, help='where to write the fragment (default: %(default)s)')
    args = ap.parse_args()
    groups = build()
    checks = {tag: cross_check(tag, [r for _, re, rows in groups for kind, r in rows if r['re'] == (180 if tag == 'long_waves' else 395)
                                     and 'recorded' in r and kind != 'example']) for tag in ('long_waves', SECOND_RE)}
    gap = get('response_profiles.json', ['gap_fraction'])
    iv180 = get('predictions_long_waves.json', ['intervals', 'rate_over_conventional_x'])
    iv395 = get(f'predictions_{SECOND_RE}.json', ['intervals', 'rate_over_conventional_x'])
    others = {tag: other_statements(tag) for tag in ('long_waves', SECOND_RE)}
    assert all(o['met'] for v in others.values() for o in v), others
    hours = get('tab1_simulations.json', ['rows', 7, 'averaging_time'])
    blocks = get('tab1_simulations.json', ['rows', 7, 'blocks'])
    assert get('tab1_simulations.json', ['rows', 7, 'runs']) == [SECOND_RE]
    dv = get('design_values.json', ['values'])
    mnum = lambda n: dv['profile_numbers']['value'][n.split('_')[0]]  # noqa: E731   profile number m of a scalar

    T = Cells('nTbThree')
    pairs = []                                     # (line with macros, line as printed), checked below
    cols = ('R', 'hw', 'loc', 'shown', 'res', 'err', 'gain', 'lag')
    L = ['% Generated by src/tables/tab3_response.py from results/*.json; do not edit.',
         '% Every numeral is a macro of numbers.tex (src/numbers/numbers_tables.py from tab3_response.json:cells).',
         '\\scriptsize', '\\setlength{\\tabcolsep}{1.65pt}',   # The narrower columns accommodate the indented rows.
         '\\begin{tabular}{@{}lr' + 'l' * 8 + '@{}}', '\\hline\\hline',
         ' & & Band rate & Half-width & Local ratio, & Local ratio, & Budget & Flux & Gain & Lag behind \\\\',
         '$kh$ & $\\lambda^+$ & ratio $R$ & of $R$ & all heights & outside gaps & imbalance (\\%) & error & (drive) & drive (deg) \\\\',
         '\\hline']
    rows_json = []
    li = 0
    for title, re, rows in groups:
        rc = 'R' + letters(li); li += 1
        assert {r['re'] for _, r in rows} == {re}, (title, re)
        where = f'Table III, {title.replace("$", "")}, Re_tau = {re:g}'
        ms = sorted({mnum(n) for _, r in rows for n in r['names'] if n.startswith('dev')})
        if ms:
            assert ms == list(range(ms[0], ms[-1] + 1)), ms
            head = title.split(' $m')[0] + ' $m = ' + SLOT + '$' + (' and ' if len(ms) == 2 else '--') + SLOT
            tcell = T.cell(rc + 'M', Cell(head, (ms[0], 'str'), (ms[-1], 'str')), note=f'{where}: profile numbers m of the family (lowest, highest)',
                           sources=['design_values.json:values.profile_numbers'])
        else:
            tcell = title
        rcell = T.put(rc + 'Re', rows[0][1]['re'], 'g', note=f'{where}: friction Reynolds number of the family line', sources=keys_of(rows[0][1]['sources']['Re_tau']))
        old = f'\\multicolumn{{{NCOL}}}{{@{{}}l}}{{\\textit{{{title}, $Re_\\tau = {re:g}$}}}} \\\\'
        new = f'\\multicolumn{{{NCOL}}}{{@{{}}l}}{{\\textit{{{tcell}, $Re_\\tau = {rcell}$}}}} \\\\'
        pairs.append((new, old)); L.append(new)
        for kind, r in rows:
            rc = 'R' + letters(li); li += 1
            khs = r['kh']; lams = [lam(r['re'], k) for k in khs]
            lam_txt = fmt_lam(min(lams)) if fmt_lam(min(lams)) == fmt_lam(max(lams)) else f'{fmt_lam(min(lams))}--{fmt_lam(max(lams))}'
            head = f'{fmt_kh(khs)} & {lam_txt}'
            row_where = f'{where}, row kh = {fmt_kh(khs)} ({kind}: {", ".join(r["names"])})'
            if kind == 'example':
                head = '\\multicolumn{2}{@{}l}{\\hspace{1em}$m = 4$ alone}'
                assert len(r['names']) == 1
                head_new = ('\\multicolumn{2}{@{}l}{\\hspace{1em}$m = ' + T.put(rc + 'M', mnum(r['names'][0]), 'str', note=f'{row_where}: profile number m of the example row',
                                                                              sources=['design_values.json:values.profile_numbers']) + '$ alone}')
            else:
                head_new = (T.put(rc + 'Kh', sorted(set(khs)), 'kh_group', note=f'{row_where}: heating wavenumbers kh of the row', sources=[f'{x}' for x in keys_of(r['sources'].get('R', []))][:1] or ['design'])
                            + ' & ' + T.put(rc + 'Lam', [min(lams), max(lams)], 'lam', note=f'{row_where}: wavelengths lambda+ = 2 pi Re_tau/kh (smallest, largest)',
                                            sources=keys_of(r['sources']['Re_tau'])))
            old = head + ' & ' + ' & '.join(r['main'][c] for c in cols) + ' \\\\'
            new = head_new + ' & ' + ' & '.join(T.cell(rc + COLW[c], r['cells'][c], note=f'{row_where}: {COLD[c]}' + (', medians over the six realizations, range over the cases' if kind == 'six' else ', range over the cases'),
                                                       sources=keys_of(r['sources'].get(c, []))) for c in cols) + ' \\\\'
            pairs.append((new, old)); L.append(new)
            if 'sub' in r:
                rc = 'R' + letters(li); li += 1
                old = f'\\multicolumn{{2}}{{@{{}}l}}{{\\hspace{{1em}}{r["sub_label"]}}} & ' + ' & '.join(r['sub'][c] for c in cols) + ' \\\\'
                new = f'\\multicolumn{{2}}{{@{{}}l}}{{\\hspace{{1em}}{r["sub_label"]}}} & ' + ' & '.join(
                    T.cell(rc + COLW[c], r['sub_cells'][c], note=f'{row_where}: {COLD[c]}, range over the six realizations and the cases', sources=keys_of(r['sources'].get(c, []))) for c in cols) + ' \\\\'
                pairs.append((new, old)); L.append(new)
            if 'recorded' in r and kind != 'example':
                rc = 'R' + letters(li); li += 1
                rec, out = r['recorded'], r['outcome']
                cell = lambda c: '' if c not in rec else (f'{rec[c]} {out[c]}' if out[c] == 'held' else f'{rec[c]}, {out[c]}')  # noqa: E731
                r['printed_recorded'] = {c: cell(c) for c in cols if c in rec}
                det = {d['column']: d for d in r['recorded_detail']}
                old = '\\multicolumn{2}{@{}l}{\\hspace{1em}recorded} & ' + ' & '.join(cell(c) for c in cols) + ' \\\\'
                new = '\\multicolumn{2}{@{}l}{\\hspace{1em}recorded} & ' + ' & '.join(
                    '' if c not in rec else T.cell(rc + 'Rec' + COLW[c], r['recorded_cells'][c],
                                                   note=f'{row_where}: {COLD[c]}, the bound recorded beforehand' + ('' if out[c] == 'held' else ' and the number of cases outside it of the cases of the row'),
                                                   sources=keys_of(det[c]['sources'])) for c in cols) + ' \\\\'
                pairs.append((new, old)); L.append(new)
            rows_json.append(dict(family=title, Re_tau=re, kind=kind, kh=khs, wavelength_plus=[min(lams), max(lams)], n=r['n'], cases=[c['name'] for c in r.get('cases', [])] or None,
                                  printed=r['main'], printed_realization_range=r.get('sub'), printed_recorded=r.get('printed_recorded'),
                                  recorded=r.get('recorded'), outcome=r.get('outcome'),
                                  recorded_detail=r.get('recorded_detail'), half_width_bound=r.get('hw_bound'), sources=r['sources']))
    p180 = iv180['prescribed_profiles']['interval']; p395 = iv395['prescribed_profiles']['interval']; s395 = iv395['volumetric_source']['interval']
    tol_rate = get(f'predictions_{SECOND_RE}.json', ['wall_unit_collapse', 'tolerance_rate'])
    note = ('Streamwise flux, $5 \\le y^+ \\le 60$; ranges over the cases of each row ($kh = 0.5$--4: $m = 1$, $m = 6$, heated wall). '
            'Six realizations: medians, and their range below. Recorded: bound recorded beforehand and its outcome. Half-width: 95\\% block-bootstrap half-width of one run; '
            '$\\le$: instead an upper bound, the scatter of two runs combined in quadrature, rounded up (none at $kh = 4$ in rows $kh = 0.5$--4). '
            f'Gaps: heights where $|\\langle u\\theta\\rangle|$ is below {100 * gap:g}\\% of its band maximum, and the two heights between which its complex amplitude passes closer to zero than that; band values use every height with its cell-width weight. Budget imbalance: per cent of removal by band profile norm. '
            '$\\pm$: around the $Re_\\tau = 180$ value at the same $k^+$; $k/n$ out: cases outside the recorded bound. '
            f'Also recorded and held at $Re_\\tau = 395$: $R$ of the prescribed profiles in {p395[0]:.2f}--{p395[1]:.2f} and of the source in '
            f'{s395[0]:.2f}--{s395[1]:.2f}, the wall-normal $R$ within $\\pm${tol_rate:g}; '
            'at both $Re_\\tau$, $R$ of each prescribed profile between that of its own uniform member and 1.13 (within 0.03). '
            f'$Re_\\tau = 395$: {hours:g} $h/u_\\tau$ of averaging ({blocks} blocks).')
    # the numbers of the foot, each from its file
    sweep_rows = [r for _, _, rows in groups for kind, r in rows if kind == 'sweep']
    sweep_kh = sorted(set(sweep_rows[0]['kh']))
    assert all(sorted(set(r['kh'])) == sweep_kh for r in sweep_rows)
    no_hw = sorted(set(sweep_kh) - set(sweep_rows[0]['hw_khs']))
    assert len(no_hw) == 1 and all(sorted(set(r['kh']) - set(r['hw_khs'])) == no_hw for r in sweep_rows), no_hw
    m_sweep = [mnum(r['names'][0]) for r in sweep_rows if r['names'][0].startswith('dev')]
    assert len(m_sweep) == 2 and not sweep_rows[2]['names'][0].startswith('dev'), m_sweep
    tc = get('text_constants.json', ['conventions'])
    assert tc['half_width_percentiles'] == [2.5, 97.5] and 'np.nanpercentile(v, [2.5, 97.5])' in (HERE.parent / 'channel_moments.py').read_text(), \
        'the half-width of R (channel_moments.bootstrap, used by prediction_scores) is the 95% half-width of text_constants.json'
    own = []
    for tag in ('long_waves', SECOND_RE):
        for i, c in scored_checks(tag):
            m = regex.fullmatch(r'each prescribed-profile case between its own uniform member and ([0-9.]+), within ([0-9.]+)', c['statement'])
            if m:
                own.append((float(m.group(1)), float(m.group(2)), f'prediction_scores_{tag}.json:checks.{i}.statement'))
    assert len(own) == 2 and own[0][:2] == own[1][:2], own
    re_lo = get('tab1_simulations.json', ['rows', 0, 'Re_tau']); re_hi = get('tab1_simulations.json', ['rows', 7, 'Re_tau'])
    F = lambda name, v, kind, *a, note, sources: T.put('Foot' + name, v, kind, *a, note='Table III, foot: ' + note, sources=sources)  # noqa: E731
    blo = F('BandLo', dv['band_lo']['value'], 'g', note='lower end of the band of the streamwise flux, y+', sources=['design_values.json:values.band_lo'])
    bhi = F('BandHi', dv['band_hi']['value'], 'g', note='upper end of the band, y+', sources=['design_values.json:values.band_hi'])
    klo = F('SweepKhLo', sweep_kh[0], 'g', note='smallest kh of the wavenumber-sweep rows (kh = 0.5-4)', sources=['conventional_rate.json:wavenumber.wavenumber_sweep.*.kh'])
    khi = F('SweepKhHi', sweep_kh[-1], 'g', note='largest kh of the wavenumber-sweep rows', sources=['conventional_rate.json:wavenumber.wavenumber_sweep.*.kh'])
    mone = F('SweepMOne', m_sweep[0], 'str', note='profile number of the first prescribed profile of the sweep', sources=['design_values.json:values.profile_numbers'])
    msix = F('SweepMTwo', m_sweep[1], 'str', note='profile number of the second prescribed profile of the sweep', sources=['design_values.json:values.profile_numbers'])
    lvl = F('Level', tc['half_width_percent'], 'g', note='coverage of the block-bootstrap interval behind the half-width, per cent (2.5-97.5 percentiles, channel_moments.bootstrap)', sources=['text_constants.json:conventions.half_width_percent'])
    knh = F('SweepKhNoScatter', no_hw[0], 'g', note='the wavenumber of the sweep rows without a two-run scatter (the small-box run covers kh = 0.5, 1, 2)', sources=['short_run_validation.json:small_box.cases'])
    gp = F('Gap', 100 * gap, 'g', note='gap fraction of the local ratio, per cent of the band maximum of |q_x|', sources=['response_profiles.json:gap_fraction'])
    rlo = F('ReLow', re_lo, 'g', note='Reynolds number of the reference of the recorded collapse', sources=['tab1_simulations.json:rows.0.Re_tau'])
    rhi = F('ReHigh', re_hi, 'g', note='second Reynolds number', sources=['tab1_simulations.json:rows.7.Re_tau'])
    pp = F('ProfInterval', list(p395), 'rng_f', 2, note='interval of R of the prescribed profiles recorded beforehand at Re_tau = 395', sources=[f'predictions_{SECOND_RE}.json:intervals.rate_over_conventional_x.prescribed_profiles.interval'])
    ss = F('SrcInterval', list(s395), 'rng_f', 2, note='interval of R of the volumetric source recorded beforehand at Re_tau = 395', sources=[f'predictions_{SECOND_RE}.json:intervals.rate_over_conventional_x.volumetric_source.interval'])
    tl = F('TolRate', tol_rate, 'g', note='tolerance of the recorded collapse of the wall-normal R', sources=[f'predictions_{SECOND_RE}.json:wall_unit_collapse.tolerance_rate'])
    ou = F('OwnUpper', own[0][0], 'g', note='upper end recorded for R of each prescribed profile (between its own uniform member and this value)', sources=[o[2] for o in own])
    ow = F('OwnWithin', own[0][1], 'g', note='allowance of that recorded statement', sources=[o[2] for o in own])
    hrs = F('Hours', hours, 'g', note='averaging time at Re_tau = 395, h/u_tau', sources=['tab1_simulations.json:rows.7.averaging_time'])
    blk = F('Blocks', blocks, 'str', note='blocks of the averaging at Re_tau = 395', sources=['tab1_simulations.json:rows.7.blocks'])
    note_new = (f'Streamwise flux, ${blo} \\le y^+ \\le {bhi}$; ranges over the cases of each row ($kh = {klo}$--{khi}: $m = {mone}$, $m = {msix}$, heated wall). '
                'Six realizations: medians, and their range below. Recorded: bound recorded beforehand and its outcome. Half-width: ' + lvl + '\\% block-bootstrap half-width of one run; '
                f'$\\le$: instead an upper bound, the scatter of two runs combined in quadrature, rounded up (none at $kh = {knh}$ in rows $kh = {klo}$--{khi}). '
                f'Gaps: heights where $|\\langle u\\theta\\rangle|$ is below {gp}\\% of its band maximum, and the two heights between which its complex amplitude passes closer to zero than that; band values use every height with its cell-width weight. Budget imbalance: per cent of removal by band profile norm. '
                f'$\\pm$: around the $Re_\\tau = {rlo}$ value at the same $k^+$; $k/n$ out: cases outside the recorded bound. '
                f'Also recorded and held at $Re_\\tau = {rhi}$: $R$ of the prescribed profiles in {pp} and of the source in '
                f'{ss}, the wall-normal $R$ within $\\pm${tl}; '
                f'at both $Re_\\tau$, $R$ of each prescribed profile between that of its own uniform member and {ou} (within {ow}). '
                f'$Re_\\tau = {rhi}$: {hrs} $h/u_\\tau$ of averaging ({blk} blocks).')
    old = f'\\multicolumn{{{NCOL}}}{{@{{}}p{{\\dimexpr\\textwidth-2pt\\relax}}@{{}}}}{{{note}}} \\\\'
    new = f'\\multicolumn{{{NCOL}}}{{@{{}}p{{\\dimexpr\\textwidth-2pt\\relax}}@{{}}}}{{{note_new}}} \\\\'
    pairs.append((new, old))
    L += ['\\hline', new, '\\hline\\hline', '\\end{tabular}']
    texts = {k: v['text'] for k, v in T.cells.items()}
    for new, old in pairs:                      # the macros print exactly the text of the table
        assert expand(new, texts) == old, (new, old)
    # Separate heating families with a rule. Indent their rows and the range and example subrows.
    fam = '\\multicolumn{%d}{@{}l}{\\textit{' % NCOL
    sub = '\\multicolumn{2}{@{}l}{\\hspace{1em}'
    LL, seen = [], 0
    for x in L:
        if x.startswith(fam):
            if seen:
                LL.append('\\hline')
            seen += 1
            LL.append(x)
        elif x.startswith(sub):
            LL.append(x.replace(sub, '\\multicolumn{2}{@{}l}{\\hspace{2em}', 1))
        elif x.startswith('\\nTbThreeR'):
            LL.append('\\hspace{1em}' + x)
        else:
            LL.append(x)
    assert seen == len(groups) and len(LL) == len(L) + len(groups) - 1
    L = LL
    args.tex_out.parent.mkdir(parents=True, exist_ok=True)
    args.tex_out.write_text('\n'.join(L) + '\n')
    out = dict(script='src/tables/tab3_response.py', definition=__doc__, gap_fraction=src('response_profiles.json', ['gap_fraction']),
               rows=rows_json, recorded_cross_check=checks, other_recorded_statements=others,
               note_sources=dict(p180=src('predictions_long_waves.json', ['intervals', 'rate_over_conventional_x', 'prescribed_profiles', 'interval']),
                                 p395=src(f'predictions_{SECOND_RE}.json', ['intervals', 'rate_over_conventional_x', 'prescribed_profiles', 'interval']),
                                 s395=src(f'predictions_{SECOND_RE}.json', ['intervals', 'rate_over_conventional_x', 'volumetric_source', 'interval']),
                                 hours=src('tab1_simulations.json', ['rows', 7, 'averaging_time']),
                                 blocks=src('tab1_simulations.json', ['rows', 7, 'blocks'])),
               cells=T.cells)
    OUT_JSON.write_text(json.dumps(out, indent=1) + '\n')
    print(f'wrote {OUT_JSON} and {args.tex_out}: {len(rows_json)} rows, {len(T.cells)} macros')
    print('\n'.join(expand(x, texts) for x in L))


if __name__ == '__main__':
    main()
