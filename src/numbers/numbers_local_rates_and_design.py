"""Numbers of the local removal rate by population, of the Prandtl check, of the matched-wave example of the wall
heat flux, of the DNS phase half-widths, and the design values and case labels of the simulations. Read by
src/numbers/write_numbers.py; nothing is typed in. The run at Re_tau = 395 is re_tau_395, blocks 1-32 (72 h/u_tau).
Observed extrema are rounded to nearest; bounds introduced by "at most" or "within" are rounded outward.
Full-precision values and the case where each extreme occurs are in the notes (computed from the same files when the
registry is loaded).

  nLr*  local removal rate over the conventional rate, Re r_c(y)/r0(y), streamwise, 5 <= y+ <= 60, at the heights that
        survive the gap mask (local_ratio_shown_x; for these populations the unmasked extremes are the same except for
        the heated wall, given separately), by population and Reynolds number:
          prescribed profiles m = 1-2 at Re_tau = 180: the six realizations at kh = 2 (each realization separately,
            response_profiles.json:kh2.dev1|dev2.per_realization), the wavenumber sweep (m = 1, kh = 0.5-4) and the
            long-wave run (long_run_profiles_long_waves.json, m = 1 and 2); at 395: long_run_profiles_re_tau_395.json,
            m = 1 and 2;
          volumetric source: long_run_profiles_long_waves.json src_* and long_run_profiles_re_tau_395.json src_*;
          heated wall: response_profiles.json kh2.wall_dev (six realizations), the wavenumber sweep, the twelve
            wavenumbers (wall_twelve_wavenumbers) and the long waves at 180; long_run_profiles_re_tau_395.json
            wall_dev_* at 395.
        Suffix Prosp: the same over the first 36 h/u_tau (re_tau_395_blocks_1_16) in place of re_tau_395.
  nPc*  Prandtl check (stress_budget_similarity.json:prandtl, Kawamura et al. at Re_tau = 180 and 395, the five
        reporting heights y+ = 5, 10, 15, 20, 30): measured coefficient over the rate formed from the <uu> budget,
        c_x / s_x2 (the denominator is the budget rate), observed extrema and the largest |ratio - 1| rounded up to a
        whole per cent.
  nMw*  matched-wave example of the wall heat flux (wall_flux_phase.json, model over DNS, same DNS wall flux):
        Re_tau = 395 kh = 1 (72 h) and Re_tau = 180 production grid kh = 0.5 (the continuation of R1 of
        wall_heat_flux.py, where the two-constant closure is not computed; its relaxation closure REL is given
        instead), DNS amplitude half-width of the run (block bootstrap, per cent of the DNS amplitude), EDD-PRT minus
        LAM in percentage points, and the conduction solution LAM over the runs Fig. 8 draws: first sampled wavelength
        outside the 3% band of numbers_fig08.amp_exceed, largest departure at the shorter sampled waves.
  nEr*  DNS phase half-width of each run (largest over its waves, rounded outward at two significant digits) and the
        refined-grid pairs (phase lead of LAM and the DNS half-width of the same wave).
  nDs*  design values, from results/design_values.json (src/design_values.py).
  nCs*  case labels and constants of the text, from design_values.json (sources and methods recorded there).
"""
import json
import math
import sys
from decimal import Decimal, ROUND_CEILING
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE.parent) not in sys.path:
    sys.path.insert(0, str(HERE.parent))
import channel_moments as C  # noqa: E402

REV = C.OUT
DV = 'design_values.json'
PROFILES_JSON = 'response_profiles.json'
BW = 'wall_flux_phase.json'
SIMILARITY = 'stress_budget_similarity.json'


def _j(name):
    return json.loads((REV / name).read_text())


def sig2_up(v):
    """two significant digits rounded outward (up), as tab3_response.sig2_up"""
    x = Decimal(repr(float(v)))
    e = x.adjusted()
    r = x.quantize(Decimal(1).scaleb(e - 1), rounding=ROUND_CEILING)
    if r.adjusted() > e:
        r = r.quantize(Decimal(1).scaleb(e), rounding=ROUND_CEILING)
    out = format(r, 'f')
    assert float(out) >= v, (v, out)
    return out


def ceil_pct(v):
    return f'{math.ceil(v - 1e-9):d}'


# ---------------------------------------------------------------------------------------------------------------
# local removal rate over the conventional rate, by population
# ---------------------------------------------------------------------------------------------------------------
def family(n):
    if n.startswith('wall'):
        return 'wall'
    if n.startswith('src'):
        return 'source'
    if n.startswith('dev') and n[3] in '12' and (len(n) == 4 or n[4] == '_'):
        return 'm12'
    return None


def local_points(prof, p180, p395, high_tag, key='local_ratio_shown_x'):
    """(population, Re_tau, where, smallest, largest) for every case of the populations of the module docstring."""
    rows = []
    for m, e in prof['kh2'].items():
        if family(m):
            for r, v in e['per_realization'].items():
                rows.append((family(m), 180, f'response_profiles kh2 {m} {r} (kh = {v["kh"]:g})', v[key][0], v[key][1]))
    for blk, cases in prof['wavenumber'].items():
        for n, v in cases.items():
            if family(n):
                rows.append((family(n), 180, f'response_profiles {blk} {n} (kh = {v["kh"]:g})', v[key][0], v[key][1]))
    for px, re_, tag in ((p180, 180, 'long_waves'), (p395, 395, high_tag)):
        for n, v in px['cases'].items():
            if family(n):
                rows.append((family(n), re_, f'long_run_profiles_{tag} {n} (kh = {v["kh"]:g})', v[key][0], v[key][1]))
    return rows


def extreme(pop, re_, which, key='local_ratio_shown_x', high_tag='re_tau_395'):
    def f(files):
        rows = [r for r in local_points(*files, high_tag, key) if r[0] == pop and (re_ is None or r[1] == re_)]
        return min(r[3] for r in rows) if which == 'min' else max(r[4] for r in rows)
    return f


def where(pop, re_, which, key='local_ratio_shown_x', high_tag='re_tau_395'):
    files = (_j(PROFILES_JSON), _j('long_run_profiles_long_waves.json'), _j(f'long_run_profiles_{high_tag}.json'))
    rows = [r for r in local_points(*files, high_tag, key) if r[0] == pop and (re_ is None or r[1] == re_)]
    r = min(rows, key=lambda t: t[3]) if which == 'min' else max(rows, key=lambda t: t[4])
    return f'{r[3] if which == "min" else r[4]:.6f} at {r[2]}, Re_tau = {r[1]} ({len(rows)} cases)'


POP = {'m12': ('MOneTwo', 'prescribed profiles m = 1-2'), 'source': ('Src', 'volumetric source'), 'wall': ('Wall', 'heated wall')}
RE = {180: 'OneEighty', 395: 'ThreeNineFive', None: ''}
ENTRIES = []
for _pop, (_tag, _label) in POP.items():
    for _re, _rtag in RE.items():
        for _which, _w in (('min', 'Min'), ('max', 'Max')):
            for _high, _suffix in (('re_tau_395', ''), ('re_tau_395_blocks_1_16', 'Prosp')):
                if _suffix and _re == 180:
                    continue                                    # the 180 populations do not depend on the 395 sample
                ENTRIES.append(dict(
                    name=f'nLr{_tag}{_rtag}{_w}{_suffix}',
                    file=[PROFILES_JSON, 'long_run_profiles_long_waves.json', f'long_run_profiles_{_high}.json'],
                    key=extreme(_pop, _re, _which, high_tag=_high), fmt='{:.2f}',
                    note=(f'local ratio outside the gaps, {_label}, ' + (f'Re_tau = {_re}' if _re else 'both Re_tau') +
                          f', {"smallest" if _which == "min" else "largest"} (observed, nearest): ' +
                          where(_pop, _re, _which, high_tag=_high) + (' [36 h record]' if _suffix else ' [395: 72 h]'))))
for _which, _w in (('min', 'Min'), ('max', 'Max')):
    ENTRIES.append(dict(
        name=f'nLrWallAllHeights{_w}', file=[PROFILES_JSON, 'long_run_profiles_long_waves.json', 'long_run_profiles_re_tau_395.json'],
        key=extreme('wall', None, _which, key='local_ratio_unmasked_x'), fmt='{:.2f}',
        note=('local ratio of the heated wall at every height of the band (gaps included), both Re_tau, ' +
              ('smallest' if _which == 'min' else 'largest') + ': ' + where('wall', None, _which, key='local_ratio_unmasked_x'))))


# ---------------------------------------------------------------------------------------------------------------
# Prandtl check: measured rate over the rate from the <uu> budget
# ---------------------------------------------------------------------------------------------------------------
PR_KEYS = {'PrUnity': '1.0', 'PrBase': '0.71'}          # labels of the records stress_budget_similarity.json:prandtl '<Re>|<Pr>'


def pr_ratios(d, prs):
    out = []
    for key, t in d['prandtl'].items():
        re_, pr = key.split('|')
        if pr in prs:
            for i, (c, s) in enumerate(zip(t['c_x'], t['s_x2'])):
                out.append((c / s, f'Re_tau = {re_}, Pr = {pr}, y+ = {d["near"][i]:g}'))
    assert len(out) == 10 * len(prs), len(out)          # two Reynolds numbers x five heights per Prandtl number
    return out


def pr_note(prs, what):
    r = pr_ratios(_j(SIMILARITY), prs)
    lo, hi = min(r), max(r)
    dev = max(r, key=lambda t: abs(t[0] - 1))
    return {'min': f'{lo[0]:.6f} at {lo[1]}', 'max': f'{hi[0]:.6f} at {hi[1]}',
            'within': f'largest |ratio - 1| = {100 * abs(dev[0] - 1):.4f}% at {dev[1]}; inverse there {1 / dev[0]:.6f}'}[what]


for _tag, _prs in (('PrUnity', ('1.0',)), ('PrBase', ('0.71',)), ('', ('0.71', '1.0'))):
    _lab = 'Pr = ' + ' and '.join(_prs)
    ENTRIES += [
        dict(name=f'nPc{_tag}Min', file=SIMILARITY, key=lambda d, p=_prs: min(r for r, _ in pr_ratios(d, p)), fmt='{:.2f}',
             note=f'Prandtl check, {_lab}: measured c_x over the budget rate s_x2 (denominator the budget rate), Kawamura 180 and 395, '
                  f'y+ = 5-30, smallest: ' + pr_note(_prs, 'min')),
        dict(name=f'nPc{_tag}Max', file=SIMILARITY, key=lambda d, p=_prs: max(r for r, _ in pr_ratios(d, p)), fmt='{:.2f}',
             note=f'same, largest: ' + pr_note(_prs, 'max')),
        dict(name=f'nPc{_tag}WithinPct', file=SIMILARITY, key=lambda d, p=_prs: 100 * max(abs(r - 1) for r, _ in pr_ratios(d, p)), fmt=ceil_pct,
             note=f'"measured within ... % of the budget rate", {_lab}, rounded up: ' + pr_note(_prs, 'within')),
    ]


# ---------------------------------------------------------------------------------------------------------------
# matched-wave example of the wall heat flux; DNS phase half-widths of every run
# ---------------------------------------------------------------------------------------------------------------
def wave(d, run, name):
    return d['runs'][run]['waves'][name]


MATCH = {'High': ('re_tau_395', 'wall_dev_k1', 'REL-CONST', 'Re_tau = 395, kh = 1 (72 h)'),
         'Low': ('wall_twelve_wavenumbers', 'wall_k1', 'REL', 'Re_tau = 180, production grid, kh = 0.5 (wall_heat_flux.py; REL, the two-constant closure is not computed for this run)')}
for _tag, (_run, _case, _rel, _lab) in MATCH.items():
    ENTRIES += [
        dict(name=f'nMw{_tag}Lam', file=BW, key=f'runs/{_run}/waves/{_case}/models/LAM/amplitude_ratio', fmt='{:.3f}',
             note=f'matched wave, {_lab}: conduction with the DNS mean velocity (LAM), amplitude over the DNS'),
        dict(name=f'nMw{_tag}EddPrt', file=BW, key=f'runs/{_run}/waves/{_case}/models/EDD-PRT/amplitude_ratio', fmt='{:.3f}',
             note=f'same wave: coupled eddy diffusivity with the recorded Pr_t (EDD-PRT), amplitude over the DNS'),
        dict(name=f'nMw{_tag}Rel', file=BW, key=f'runs/{_run}/waves/{_case}/models/{_rel}/amplitude_ratio', fmt='{:.3f}',
             note=f'same wave: coupled relaxation closure {_rel}, amplitude over the DNS'),
        dict(name=f'nMw{_tag}EddMinusLamPts', file=BW, key=lambda d, r=_run, c=_case: 100 * (wave(d, r, c)['models']['EDD-PRT']['amplitude_ratio'] - wave(d, r, c)['models']['LAM']['amplitude_ratio']),
             fmt='{:.1f}', note=f'same wave: EDD-PRT minus LAM, percentage points of the DNS amplitude'),
        dict(name=f'nMw{_tag}LamDevPct', file=BW, key=lambda d, r=_run, c=_case: 100 * abs(wave(d, r, c)['models']['LAM']['amplitude_ratio'] - 1), fmt='{:.2f}',
             note=f'same wave: |LAM - 1|, per cent'),
        dict(name=f'nMw{_tag}DnsAmpHwPct', file=BW, key=lambda d, r=_run, c=_case: 100 * wave(d, r, c)['dns_amplitude_half_width'] / wave(d, r, c)['dns_amplitude'],
             fmt='{:.2f}', note=f'same wave: DNS amplitude half-width of its own run (95% block bootstrap), per cent of the DNS amplitude'),
        dict(name=f'nMw{_tag}Lambda', file=BW, key=f'runs/{_run}/waves/{_case}/wavelength_plus', fmt='{:.0f}', note=f'same wave: wavelength in wall units'),
    ]


def _fig08():
    import importlib.util
    spec = importlib.util.spec_from_file_location('numbers_fig08_copy', HERE / 'numbers_fig08.py')
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


F8 = _fig08()


def lam_first_outside(d, plotted=None):
    plotted = plotted or F8.PLOTTED
    out = [(e['wavelength_plus'], t) for t, e in F8.waves(d, plotted) if abs(e['models']['LAM']['amplitude_ratio'] - 1) > F8.amp_exceed.__defaults__[-1]]
    return min(out)


def lam_short_dev(d, plotted=None):
    plotted = plotted or F8.PLOTTED
    first = lam_first_outside(d, plotted)[0]
    return max((100 * abs(e['models']['LAM']['amplitude_ratio'] - 1), e['wavelength_plus'], t) for t, e in F8.waves(d, plotted) if e['wavelength_plus'] < first)


PLOTTED_PROSP = tuple('re_tau_395_blocks_1_16' if t == 're_tau_395' else t for t in F8.PLOTTED)
_bw = _j(BW)
ENTRIES += [
    dict(name='nMwLamFirstOutside', file=BW, key=lambda d: lam_first_outside(d)[0], fmt='{:.0f}',
         note=f'shortest sampled wavelength at which LAM leaves the {100 * F8.amp_exceed.__defaults__[-1]:g}% band, runs of Fig. 8 '
              f'({", ".join(F8.PLOTTED)}): {lam_first_outside(_bw)[0]:.2f} ({lam_first_outside(_bw)[1]}); numbers_fig08.nWhLambdaLong is the same rounded to 100'),
    dict(name='nMwLamShortDevMax', file=BW, key=lambda d: lam_short_dev(d)[0], fmt='{:.2f}',
         note='largest |LAM - 1| (per cent) at the shorter sampled waves, same runs: {:.4f}% at lambda+ = {:.1f} ({}) [72 h]'.format(*lam_short_dev(_bw))),
    dict(name='nMwLamShortDevMaxProsp', file=BW, key=lambda d: lam_short_dev(d, PLOTTED_PROSP)[0], fmt='{:.2f}',
         note='same with the 36 h record in place of re_tau_395: {:.4f}% at lambda+ = {:.1f} ({})'.format(*lam_short_dev(_bw, PLOTTED_PROSP))),
]


def run_hw(d, run):
    return max((e['dns_phase_half_width'], e['kh']) for e in d['runs'][run]['waves'].values())


ER_RUNS = {'Prod': ('wall_twelve_wavenumbers', 'production grid, twelve wavenumbers'), 'Sweep': ('wavenumber_sweep', 'production grid, continuation of R6'),
           'Long': ('long_waves', 'production grid, long waves'), 'Fine': ('wall_twelve_wavenumbers_fine_grid', 'refined grid'),
           'HalfBox': ('small_box', 'half-size box'), 'High': ('re_tau_395', 'Re_tau = 395, 72 h'),
           'HighProsp': ('re_tau_395_blocks_1_16', 'Re_tau = 395, 36 h record')}
for _tag, (_run, _lab) in ER_RUNS.items():
    ENTRIES.append(dict(name=f'nErHw{_tag}Max', file=BW, key=lambda d, r=_run: run_hw(d, r)[0], fmt=sig2_up,
                        note=f'DNS phase half-width of the run {_run} ({_lab}; {_bw["runs"][_run]["blocks"]} blocks), largest over its waves, '
                             f'rounded outward at two significant digits: {run_hw(_bw, _run)[0]:.5f} deg at kh = {run_hw(_bw, _run)[1]:g}'))
for _tag, _case in (('Long', 'wall_k1'), ('Short', 'wall_k2')):
    ENTRIES += [
        dict(name=f'nErFineLead{_tag}', file=BW, key=f'runs/wall_twelve_wavenumbers_fine_grid/waves/{_case}/models/LAM/phase_difference', fmt='{:.2f}',
             note=f'refined grid, {_case} (lambda+ = {wave(_bw, "wall_twelve_wavenumbers_fine_grid", _case)["wavelength_plus"]:.0f}): LAM minus DNS phase (lead), '
                  f'{wave(_bw, "wall_twelve_wavenumbers_fine_grid", _case)["models"]["LAM"]["phase_difference"]:.5f} deg'),
        dict(name=f'nErFineHw{_tag}', file=BW, key=f'runs/wall_twelve_wavenumbers_fine_grid/waves/{_case}/dns_phase_half_width', fmt='{:.3f}',
             note=f'same wave: DNS phase half-width of the refined-grid run, {wave(_bw, "wall_twelve_wavenumbers_fine_grid", _case)["dns_phase_half_width"]:.5f} deg'),
        dict(name=f'nErFineLambda{_tag}', file=BW, key=f'runs/wall_twelve_wavenumbers_fine_grid/waves/{_case}/wavelength_plus', fmt='{:.0f}', note='same wave: wavelength in wall units'),
    ]


# ---------------------------------------------------------------------------------------------------------------
# design values (nDs*) and case labels / constants (nCs*), from design_values.json
# ---------------------------------------------------------------------------------------------------------------
def pi_text(v):
    return r'\pi' if abs(v - 1) < 1e-9 else f'{v:g}\\pi'


def dv(key, sub=None):
    def f(d):
        x = d['values'][key]['value']
        return x if sub is None else x[sub]
    return f


GRID = lambda v: r'\ensuremath{\times}'.join(str(int(x)) for x in v)  # noqa: E731
BOX = lambda v: '\\ensuremath{' + pi_text(v[0]) + r' h\times ' + pi_text(v[1]) + ' h}'  # noqa: E731
G = '{:g}'
DS = [('nDsReLow', 're_low', '{:.0f}', 'Re_tau of R1-R6 (and of every Re_tau = 180 run)'), ('nDsReHigh', 're_high', '{:.0f}', 'Re_tau of re_tau_395'),
      ('nDsPr', 'pr', G, 'molecular Prandtl number of every present scalar'),
      ('nDsBandLo', 'band_lo', G, 'lower end of the band 5 <= y+ <= 60 (and of the buffer layer)'), ('nDsBandHi', 'band_hi', G, 'upper end of the band'),
      ('nDsBufHi', 'buffer_hi', G, 'upper end of the buffer layer of the database comparison (reporting heights y+ = 5-30)'),
      ('nDsReDbMin', 're_db_min', '{:.0f}', 'smallest Re_tau of the nine budget databases (Kasagi et al.)'),
      ('nDsReDbMax', 're_db_max', '{:.0f}', 'largest Re_tau of the nine budget databases (as printed in Table II)'),
      ('nDsKhMain', 'kh_main', G, 'kh of the six realizations'),
      ('nDsGridLow', 'grid_low', GRID, 'grid of R1-R6 (nx x ny x nz)'), ('nDsGridHigh', 'grid_high', GRID, 'grid of re_tau_395'),
      ('nDsBoxLow', 'box_over_pi_low', BOX, 'box of R1-R6, L_x x L_z'), ('nDsBoxHigh', 'box_over_pi_high', BOX, 'box of re_tau_395'),
      ('nDsDt', 'dt_low', G, 'time step of R1-R6, h/u_tau'), ('nDsDtHigh', 'dt_high', G, 'time step of re_tau_395, h/u_tau'),
      ('nDsAvgLow', 'averaging_low', G, 'averaging time of each of R1-R6, h/u_tau'), ('nDsAvgHigh', 'averaging_high', G, 'averaging time of re_tau_395 (72 h/u_tau)'),
      ('nDsBlocksLow', 'blocks_low', '{:d}', 'averaging blocks of each of R1-R6'), ('nDsBlocksHigh', 'blocks_high', '{:d}', 'averaging blocks of re_tau_395'),
      ('nDsBlockTimeLow', 'block_time_low', G, 'block duration, Re_tau = 180, h/u_tau'), ('nDsBlockTimeHigh', 'block_time_high', G, 'block duration, re_tau_395, h/u_tau'),
      ('nDsSamplesLow', 'samples_low', '{:d}', 'samples of the averaging of each of R1-R6'), ('nDsSamplesHigh', 'samples_high', '{:d}', 'samples of re_tau_395'),
      ('nDsSpinVelLow', 'spin_velocity_low', G, 'velocity spin-up of R1-R6, h/u_tau'), ('nDsSpinScalarLow', 'spin_scalar_low', G, 'scalar spin-up of R1-R6, h/u_tau'),
      ('nDsSpinVelHigh', 'spin_velocity_high', G, 'velocity spin-up of re_tau_395, h/u_tau'), ('nDsSpinScalarHigh', 'spin_scalar_high', G, 'scalar spin-up of re_tau_395, h/u_tau')]
_dv = _j(DV)['values']
for _name, _key, _fmt, _note in DS:
    ENTRIES.append(dict(name=_name, file=DV, key=dv(_key), fmt=_fmt, note=f'{_note} ({_dv[_key]["source"]}; {_dv[_key]["method"]})'.replace('; )', ')')))

for _name, _m in (('nCsMOne', 'dev1'), ('nCsMTwo', 'dev2'), ('nCsMFour', 'dev4'), ('nCsMSix', 'dev6'), ('nCsMEight', 'dev8')):
    ENTRIES.append(dict(name=_name, file=DV, key=dv('profile_numbers', _m), fmt='{:d}',
                        note=f'profile number m of case {_m} ({_dv["profile_numbers"]["source"]}; {_dv["profile_numbers"]["method"]})'))
for _name, _k in (('nCsKhSixteenth', 'sixteenth'), ('nCsKhEighth', 'eighth'), ('nCsKhQuarter', 'quarter'), ('nCsKhHalf', 'half'),
                  ('nCsKhOne', 'one'), ('nCsKhOneHalf', 'one_half'), ('nCsKhTwo', 'two'), ('nCsKhTwoHalf', 'two_half'), ('nCsKhThree', 'three'),
                  ('nCsKhFour', 'four'), ('nCsKhSix', 'six'), ('nCsKhNine', 'nine'), ('nCsKhThirteen', 'thirteen')):
    ENTRIES.append(dict(name=_name, file=DV, key=lambda d, k=_k: d['values']['heating_wavenumbers']['value'][k]['value'], fmt=G,
                        note=f'heating wavenumber kh, read from {_dv["heating_wavenumbers"]["value"][_k]["source"]}'))
for _name, _key, _fmt, _note in (
        ('nCsPrUnity', 'pr_unity', G, 'Prandtl number of the records of stress_budget_similarity.json at Pr = 1'),
        ('nCsPrtConst', 'prt_edd_prt', G, 'turbulent Prandtl number of EDD-PRT as recorded'),
        ('nCsCthetaPub', 'c_theta_ggdh_pub', G, 'C_theta of GGDH-PUB as recorded'),
        ('nCsRateLaw', 'rate_law', G, 'coefficient of the rate law r_x = c_x eps/<uu>'),
        ('nCsHeightOuter', 'height_outer', G, 'first height of the outer layer where c_x is reported'),
        ('nCsYPlusFifteen', 'y_plus_index2', G, 'y+ of the values nRaDissFifteen, nRaPressFifteen, nRaExprFifteen (equal in value to nFoYplus, the height of the Fig. 1 waveforms, which is another quantity from another file)')):
    # design_values.json also records rate_law_within_pct (7); no macro here: the text prints that number through its own macro
    ENTRIES.append(dict(name=_name, file=DV, key=dv(_key), fmt=_fmt, note=f'{_note} ({_dv[_key]["source"]}; {_dv[_key]["method"]})'.replace('; )', ')')))
