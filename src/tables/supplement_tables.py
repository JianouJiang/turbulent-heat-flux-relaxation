"""Tables and numbers of the Supplemental Material, Secs. S1-S8.

Every numeral of the table fragments output/tables/supp_*.tex and of the prose of the supplement is a macro
\\nSu...{} of numbers.tex. This producer reads the results files written by the analysis modules of src/ and stores,
under "cells" of results/supplement_tables.json, the unrounded value of each macro, its format
(src/tables/table_format.py), its sources (file:key) and a note; src/numbers/numbers_supplement.py turns every cell
into an entry of numbers.json.

Sources (results/ unless stated):
  S1  wall_heat_flux.json (sensitivity of the wall heat flux at kh = 2: restarts of R1 on three grids, with half the
      time step and in double precision; R1-R7 at kh = 2), short_run_validation.json (fine_grid: the refined grid
      against the production grid, heated wall at twelve wavenumbers; start-up of its uniform-heat-flux scalar);
  S2  fig02_validation_profiles.json (the checks printed with Fig. 2), short_run_validation.json (six realizations
      and the half-size box against Kawamura), validation_re_tau_395.json (Re_tau = 395, 32 blocks, against Moser,
      Kim & Mansour and Kawamura; the rates at nine heights);
  S3  removal_relaxation.json (opposes_flux: the fraction of the lower half-channel over which each part of the
      removal opposes the flux, smallest over R1-R6), signed_balance.json (the mask and weights of that fraction,
      recomputed from the moments and checked against removal_relaxation.json; the signed balance of both components
      of m = 1 and the heated wall at kh = 2, R1, every term of Eq. (1) reduced by one linear functional);
  S4  conventional_rate.json (each pair at kh = 2 against the conventional rate and against its own uniform member;
      the flux rebuilt from its drive), lag_decomposition.json (shear over total production by norm),
      closure_classes.json (the transport coefficients of each pair's uniform member, R2-R6),
      closure_constants_recipe.json and closure_input_checks.json (the coefficients of the recommended closure and
      the sensitivity to the wall-normal coefficient), prediction_scores_long_waves.json and
      prediction_scores_re_tau_395.json (every modulated case of the long-wave run of R1 and of the run at
      Re_tau = 395, all blocks) with prediction_statements_<run>.json (the cases outside a recorded bound);
  S5  stress_budget_similarity.json (prandtl: Kawamura's data sets at other Prandtl numbers; alternatives: three data
      sets of one flow);
  S6  short_run_validation.json (small_box: half-size box against production box), wall_flux_phase.json (kh2: the
      wall-heat-flux phase of the half-size box against the production-size box and R1-R6), the recorded predictions
      predictions_<run>.json (data/dns_moments/recorded_predictions/: the recorded thresholds) and
      prediction_statements_<run>.json (the recorded statements scored as worded: long_waves, re_tau_395_blocks_1_16 =
      blocks 1-16, re_tau_395 = blocks 1-32);
  S7  removal_time_scales.json (src/removal_time_scales.py: the two-term removal model with three time scales,
      calibrated on the uniform members of the prescribed-profile pairs of R1 and tested on R2-R6; pressure-force
      form), calibration_identifiability.json (the heated wall, split and sum fits), rate_laws_and_prediction.json and
      prediction_baselines.json (the twelve uniformly heated targets) with reference_data/databases_cache.npz (the
      source of each target's velocity budgets and dissipation rate);
  S8  wall_heat_flux.json (strip: Gaussian and raised-cosine strips by superposition of twelve harmonics;
      coupled.sigma_pair and sigma_one: the transport coefficients of the two calibrations of the coupled closures).

Outputs: results/supplement_tables.json and output/tables/supp_*.tex (generated; do not edit).
Usage (from the repository root):  python3 src/tables/supplement_tables.py
"""
from pathlib import Path
import hashlib
import json
import statistics
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from table_format import Cell, Cells, SLOT, letters  # noqa: E402
import channel_moments as CM  # noqa: E402
import public_databases as DB  # noqa: E402

RES = CM.OUT
OUT_JSON = RES / 'supplement_tables.json'
TEX = CM.OUTPUT / 'tables'

C = Cells('nSu')
FRAGMENTS = {}
READ = {}
WINDOW_DIFF = {}            # S6: rows outside that differ between the two averages at 395


def location(name):
    """(path, description) of an input: a results file, a recorded prediction file or the parsed public databases."""
    if name.startswith('predictions_'):
        return CM.RECORDED / name, f'data/dns_moments/recorded_predictions/{name}'
    if name == 'databases_cache.npz':
        return DB.CACHE, f'reference_data/{name}'
    return RES / name, f'results/{name}'


def load(name):
    path, label = location(name)
    if name not in READ:
        READ[name] = dict(path=label, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    if path.suffix == '.npz':
        return np.load(path, allow_pickle=False)
    return json.loads(path.read_text())


def run_record(key):
    """The run record results/<key>/result.json of a simulation in the data release, registered as an input."""
    path = CM.RUNS / key / 'result.json'
    name = f'{key}/result.json'
    if name not in READ:
        READ[name] = dict(path=f'data/dns_moments/{key}/result.json', sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    return json.loads(path.read_text())


def put(name, value, kind, *args, note='', src=None):
    return C.put(name, value, kind, *args, note=note, sources=[src] if src else [])


def pct(v):
    return 100.0 * v


def frag(name, header, body):
    text = ('% Generated by src/tables/supplement_tables.py; do not edit. Every numeral is a macro of numbers.tex\n'
            '% (src/numbers/numbers_supplement.py from results/supplement_tables.json:cells).\n' + header + body)
    FRAGMENTS[name] = text


def row(cells):
    return ' & '.join(cells) + r' \\' + '\n'


ROMAN = {1: 'One', 2: 'Two', 3: 'Three', 4: 'Four', 5: 'Five', 6: 'Six', 7: 'Seven', 8: 'Eight'}
PROFILES = [f'dev{m}' for m in range(1, 9)] + ['wall_dev']
UNIFORM = [f'ref{m}' for m in range(1, 9)] + ['wall_ref']


def label_case(case):
    """Row label of a case: profile number m (a macro) or the heated wall."""
    if case.startswith('wall'):
        return 'heated wall' if case == 'wall_dev' else 'heated wall, uniform'
    m = int(case[3:])
    macro = put(('M' if case.startswith('dev') else 'U') + ROMAN[m], m, 'str', note=f'profile number m of {case}')
    return f'$m={macro}$' + ('' if case.startswith('dev') else ', uniform')


_MACRO_M = {}


def mlabel(case):
    if case not in _MACRO_M:
        _MACRO_M[case] = label_case(case)
    return _MACRO_M[case]


# =================================================================================================================
# S1  numerical sensitivity
# =================================================================================================================
def s1():
    wallflux = load('wall_heat_flux.json')
    sens = wallflux['sensitivity']
    runs = [('grid_coarse', 'first'), ('grid_base', 'first'), ('grid_fine', 'first'),
            ('timestep_base', 'second'), ('timestep_fine_grid', 'second'),
            ('timestep_half', r'second, $\Delta t/2$'), ('precision_double', 'second, double')]
    body = ''
    for i, (key, label) in enumerate(runs):
        s = sens[key]; r = letters(i)
        src = f'wall_heat_flux.json:sensitivity.{key}'
        grid = C.cell(f'ASensGrid{r}', Cell(f'${SLOT}\\times{SLOT}\\times{SLOT}$', *[(n, 'str') for n in s['grid']]),
                      note=f'S1 Table: grid of {key}', sources=[src + '.grid'])
        body += row([label, grid, put(f'ASensAmp{r}', s['amplitude'], 'f', 5, note=f'S1: wall-heat-flux amplitude, {key}', src=src + '.amplitude'),
                     put(f'ASensPhase{r}', s['phase'], 'f', 2, note=f'S1: wall-heat-flux phase (deg), {key}', src=src + '.phase'),
                     put(f'ASensUni{r}', s['uniform'], 'f', 5, note=f'S1: uniform heated wall, wall heat flux, {key}', src=src + '.uniform')])
    six = [x for x in wallflux['kh2_realizations'] if x['label'] in {f'R{i}' for i in range(1, 7)}]
    assert len(six) == 6
    r7 = next(x for x in wallflux['kh2_realizations'] if x['label'] == 'R7')
    src = 'wall_heat_flux.json:kh2_realizations'
    amp = [x['amplitude'] for x in six]; ph = [x['phase'] for x in six]
    put('TxSixAmpMin', min(amp), 'f', 5, note='S1 text: R1-R6 wall-heat-flux amplitude, smallest', src=src)
    put('TxSixAmpMax', max(amp), 'f', 5, note='S1 text: R1-R6 amplitude, largest', src=src)
    put('TxSixPhaseMin', min(ph), 'f', 2, note='S1 text: R1-R6 phase, smallest (deg)', src=src)
    put('TxSixPhaseMax', max(ph), 'f', 2, note='S1 text: R1-R6 phase, largest (deg)', src=src)
    put('TxSevenAmp', r7['amplitude'], 'f', 5, note='S1 text: R7 (double precision) amplitude', src=src)
    put('TxSevenPhase', r7['phase'], 'f', 2, note='S1 text: R7 phase (deg)', src=src)
    allamp = [sens[k]['amplitude'] for k, _ in runs]
    allph = [sens[k]['phase'] for k, _ in runs]
    put('TxSensAmpSpreadPct', pct(max(allamp) / min(allamp) - 1.0), 'f', 1, note='S1 text: largest relative spread of the amplitude over the seven restarts (%)', src='wall_heat_flux.json:sensitivity')
    put('TxSensPhaseSpread', max(allph) - min(allph), 'f', 2, note='S1 text: spread of the phase over the seven restarts (deg)', src='wall_heat_flux.json:sensitivity')
    # All seven runs restart from the terminal velocity and scalars of R1. The release
    # identifies that state by its SHA-256 in the input configuration and run record.
    recs = {key: run_record(key) for key, _ in runs}
    shas = {r['checkpoint_sha256'] for r in recs.values()} | {r['config']['checkpoint_sha'] for r in recs.values()}
    assert shas == {'ac6f656eff228a9a362b00f36ef80c03f4b445bd83e8bbe3d67b810fe4423c04'}, shas
    phase_time = {k: {p: sum(1 for m in r['monitor'] if m['phase'] == p) * 2000 * r['config']['dt'] for p in ('equilibration', 'averaging')}
                  for k, r in recs.items()}
    assert all(abs(v['equilibration'] - 10.0) < 1e-9 and abs(v['averaging'] - 30.0) < 1e-9 for v in phase_time.values()), phase_time
    assert all(r['samples'] == 300 and r['Re_tau'] == 180.0 for r in recs.values())
    rsrc = [f'../{k}/result.json:monitor,config.dt' for k in recs]
    put('TxRestartDiscard', 10.0, 'g', note='S1 text: time each restart of Table S1 advances before averaging (h/u_tau): monitor records of the equilibration phase x 2000 steps x config.dt, every one of the seven', src=';'.join(rsrc))
    put('TxRestartAverage', 30.0, 'g', note='S1 text: averaging time of each restart of Table S1 (h/u_tau): monitor records of the averaging phase x 2000 x dt (300 samples)', src=';'.join(rsrc))
    coarse = recs['grid_coarse']; g = coarse['grid']
    assert (g['nx'], g['ny'], g['nz']) == (144, 162, 120)
    with np.load(CM.RUNS / 'grid_coarse' / 'raw_moments.npz', allow_pickle=False) as moments:
        hc = moments['hc']
    re_tau = coarse['Re_tau']
    sp = (re_tau * g['lx'] / g['nx'], re_tau * g['lz'] / g['nz'], re_tau * hc[0], re_tau * hc.max())
    csrc = 'data/dns_moments/grid_coarse/result.json:grid; data/dns_moments/grid_coarse/raw_moments.npz:hc'
    put('TxCoarseDx', sp[0], 'f', 1, note='S1 text: coarse restart grid 144 x 162 x 120, Delta x+ (collocation)', src=csrc)
    put('TxCoarseDz', sp[1], 'f', 2, note='S1 text: coarse grid, Delta z+ (collocation)', src=csrc)
    put('TxCoarseDyw', sp[2], 'f', 2, note='S1 text: coarse grid, Delta y+ of the wall cell (archived cell widths)', src=csrc)
    put('TxCoarseDyc', sp[3], 'f', 2, note='S1 text: coarse grid, Delta y+ of the centre cell', src=csrc)
    half = recs['timestep_half']
    assert half['config']['dt'] == 0.5 * recs['timestep_base']['config']['dt']
    put('TxHalfDtPlus', half['Re_tau'] * half['config']['dt'], 'f', 3, note='S1 text: time step of the half-step restart in wall units, Re_tau x config.dt', src='data/dns_moments/timestep_half/result.json:config.dt')
    # the other grids of Table S1 are grids a and b of Table I (same box, counts and stretching)
    tab1 = load('tab1_simulations.json')
    t1grids = {tuple(r['grid']) for r in tab1['rows']}
    assert all(tuple(r['grid'][c] for c in ('nx', 'ny', 'nz')) in t1grids for k, r in recs.items() if k != 'grid_coarse')
    head = (r'\begin{tabular}{@{}llccc@{}}' '\n' r'\hline\hline' '\n'
            r'Restart & Grid & $|\hat q_w|$ & Phase ($^\circ$) & Uniform \\' '\n' r'\hline' '\n')
    frag('supp_s1_sensitivity', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')

    b = load('short_run_validation.json')['fine_grid']
    bc = b['budget_closure']                       # stored residual (scrambling plus diffusion) over removal, [x, y]
    body = ''
    src = 'short_run_validation.json:fine_grid.wavenumbers'
    for i, w in enumerate(b['wavenumbers']):
        r = letters(i)
        fine, base = bc['fine'][w['name']], bc['base'][w['name']]       # joined on the case name (wall_k<n>)
        body += row([put(f'AFineKh{r}', w['kh'], 'g', note='S1 Table: kh', src=src),
                     put(f'AFineAmp{r}', w['amplitude_ratio'], 'f', 4, note='S1: wall-heat-flux amplitude, refined over production', src=src),
                     '$' + put(f'AFinePhase{r}', w['phase_difference'], 'signed', 2, note='S1: phase, refined minus production (deg)', src=src) + '$',
                     put(f'AFineQx{r}', w['flux_x']['difference'], 'f', 3, note='S1: <u theta> profile difference', src=src),
                     put(f'AFineQy{r}', w['flux_y']['difference'], 'f', 3, note='S1: <v theta> profile difference', src=src),
                     C.cell(f'AFineRx{r}', Cell(f'{SLOT} ({SLOT})', (w['rate_x'][0], 'f', 3), (w['rate_x'][1], 'f', 3)), note='S1: r_x/r_0 refined (production)', sources=[src]),
                     C.cell(f'AFineRy{r}', Cell(f'{SLOT} ({SLOT})', (w['rate_y'][0], 'f', 3), (w['rate_y'][1], 'f', 3)), note='S1: r_y/r_0 refined (production)', sources=[src]),
                     C.cell(f'AFineEx{r}', Cell(f'{SLOT} ({SLOT})', (w['rebuilt_x'][0], 'f', 3), (w['rebuilt_x'][1], 'f', 3)), note='S1: rebuilt error x refined (production)', sources=[src]),
                     C.cell(f'AFineResX{r}', Cell(f'{SLOT} ({SLOT})', (pct(fine[0]), 'f', 2), (pct(base[0]), 'f', 2)),
                            note=f"S1: {w['name']}, imbalance of the <u theta> budget over its removal, scrambling-plus-diffusion form, 5 <= y+ <= 60, refined (production) grid (%)",
                            sources=[f"short_run_validation.json:fine_grid.budget_closure.fine.{w['name']}[0]", f"short_run_validation.json:fine_grid.budget_closure.base.{w['name']}[0]"]),
                     C.cell(f'AFineResY{r}', Cell(f'{SLOT} ({SLOT})', (pct(fine[1]), 'f', 2), (pct(base[1]), 'f', 2)),
                            note=f"S1: {w['name']}, imbalance of the <v theta> budget over its removal, same form, refined (production) grid (%)",
                            sources=[f"short_run_validation.json:fine_grid.budget_closure.fine.{w['name']}[1]", f"short_run_validation.json:fine_grid.budget_closure.base.{w['name']}[1]"])])
    put('TxFineAmpScatter', max(w['amplitude_scatter'] for w in b['wavenumbers']), 'f', 4, note='S1: largest sampling scatter of the amplitude ratio', src=src)
    names = [w['name'] for w in b['wavenumbers']]
    assert len(names) == 12 and all(n in bc['fine'] and n in bc['base'] for n in names)
    rf = [pct(v) for n in names for v in bc['fine'][n]]; rb = [pct(v) for n in names for v in bc['base'][n]]
    for grid in ('fine', 'base'):
        for c in (0, 1):
            seq = [bc[grid][n][c] for n in names]
            assert all(a < b_ for a, b_ in zip(seq, seq[1:])), (grid, c, seq)
            assert all(bc['fine'][n][c] < bc['base'][n][c] for n in names)
    put('TxFineResFineMin', min(rf), 'f_floor', 2, note='S1: imbalance over removal, both fluxes, twelve wavenumbers, refined grid, smallest (%, rounded down)', src='short_run_validation.json:fine_grid.budget_closure.fine')
    put('TxFineResFineMax', max(rf), 'f_ceil', 2, note='S1: same, largest (%, rounded up)', src='short_run_validation.json:fine_grid.budget_closure.fine')
    put('TxFineResBaseMin', min(rb), 'f_floor', 2, note='S1: imbalance over removal, both fluxes, twelve wavenumbers, production grid, smallest (%, rounded down)', src='short_run_validation.json:fine_grid.budget_closure.base')
    put('TxFineResBaseMax', max(rb), 'f_ceil', 2, note='S1: same, largest (%, rounded up)', src='short_run_validation.json:fine_grid.budget_closure.base')
    # S1 text: the amplitude ratio lies within its own sampling scatter at every wavenumber but one, and the phase
    # difference has one sign and exceeds its scatter at every wavenumber, falling as the wave shortens
    out_amp = [w['kh'] for w in b['wavenumbers'] if abs(1.0 - w['amplitude_ratio']) > w['amplitude_scatter']]
    assert len(out_amp) == 1, out_amp
    put('TxFineAmpOutKh', out_amp[0], 'g', note='S1: the one wavenumber whose amplitude ratio lies outside its sampling scatter', src=src + '.amplitude_ratio, amplitude_scatter')
    ph = [w['phase_difference'] for w in b['wavenumbers']]
    assert all(v > 0 for v in ph) and all(abs(w['phase_difference']) > w['phase_scatter'] for w in b['wavenumbers'])
    assert all(a >= b_ for a, b_ in zip(ph, ph[1:]))
    put('TxFinePhaseMax', max(ph), 'f', 2, note='S1: largest phase difference, refined minus production (deg); positive and beyond its scatter at every wavenumber', src=src + '.phase_difference')
    put('TxFineQScatterMin', min(min(w['flux_x_scatter'], w['flux_y_scatter']) for w in b['wavenumbers']), 'f', 3, note='S1: smallest scatter of the flux differences', src=src)
    put('TxFineQScatterMax', max(max(w['flux_x_scatter'], w['flux_y_scatter']) for w in b['wavenumbers']), 'f', 3, note='S1: largest scatter of the flux differences', src=src)
    put('TxFineUniformRatio', b['uniform_wall_heat_flux']['ratio'], 'f', 3, note='S1: uniform heated wall, wall heat flux refined over production', src='short_run_validation.json:fine_grid.uniform_wall_heat_flux.ratio')
    raw = [w['raw_rate_x'][0] / w['raw_rate_x'][1] for w in b['wavenumbers']]
    put('TxFineRawMin', min(raw), 'f', 3, note='S1: band removal rate x refined over production, smallest', src=src + '.raw_rate_x')
    put('TxFineRawMax', max(raw), 'f', 3, note='S1: same, largest', src=src + '.raw_rate_x')
    raw_y = [w['raw_rate_y'][0] / w['raw_rate_y'][1] for w in b['wavenumbers']]
    put('TxFineRawYMin', min(raw_y), 'f', 3, note='S1: band removal rate y refined over production, smallest', src=src + '.raw_rate_y')
    put('TxFineRawYMax', max(raw_y), 'f', 3, note='S1: same, largest', src=src + '.raw_rate_y')
    sp = b['spin_up_test']; ssrc = 'short_run_validation.json:fine_grid.spin_up_test'
    put('TxSpinFirstLast', b['fine']['first_block_over_last'], 'f', 3, note='S1: refined run, uniform-heat-flux scalar, bulk temperature of the first block over the last', src='short_run_validation.json:fine_grid.fine.first_block_over_last')
    put('TxSpinTime', sp['time_constant'], 'f', 0, note='S1: fitted decay time (h/u_tau)', src=ssrc + '.time_constant')
    for q, nm in (('T', 'T'), ('qx', 'Qx'), ('qy', 'Qy')):
        put(f'TxSpinMean{nm}', pct(sp['mean_of_run'][q]), 'f', 1, note=f'S1: refined run mean of {q} against the stationary run (%)', src=ssrc + f'.mean_of_run.{q}')
        put(f'TxSpinFit{nm}', pct(sp['extrapolated'][q]), 'f', 1, note=f'S1: extrapolated {q} against the stationary run (%)', src=ssrc + f'.extrapolated.{q}')
    put('TxSpinRateX', b['fine']['rate_law']['band_rate'][0], 'f', 3, note='S1: band rate x of the drifting scalar (u_tau/h)', src='short_run_validation.json:fine_grid.fine.rate_law.band_rate')
    put('TxSpinRateY', b['fine']['rate_law']['band_rate'][1], 'f', 3, note='S1: band rate y of the drifting scalar', src='short_run_validation.json:fine_grid.fine.rate_law.band_rate')
    put('TxSpinRefX', sp['reference_rate_law']['band_rate'][0], 'f', 3, note='S1: band rate x of the stationary scalar on the same grid', src=ssrc + '.reference_rate_law.band_rate')
    put('TxSpinRefY', sp['reference_rate_law']['band_rate'][1], 'f', 3, note='S1: band rate y of the stationary scalar', src=ssrc + '.reference_rate_law.band_rate')
    head = (r'\begin{tabular}{@{}cccccccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & \multicolumn{2}{c}{Wall heat flux} & \multicolumn{2}{c}{Flux difference} & \multicolumn{5}{c}{Refined (production)} \\' '\n'
            r'$kh$ & Amplitude & Phase ($^\circ$) & $\langle u\theta\rangle$ & $\langle v\theta\rangle$ & $r_x/r_0$ & $r_y/r_0$ & Error, $x$ & $e_x$ (\%) & $e_y$ (\%) \\' '\n'
            r'\hline' '\n')
    frag('supp_s1_refined', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')


# =================================================================================================================
# S2  validation at both Reynolds numbers
# =================================================================================================================
def s2():
    f2 = load('fig02_validation_profiles.json')['checks']
    short = load('short_run_validation.json')
    v395 = load('validation_re_tau_395.json')
    VEL = ['U', 'uu', 'vv', 'ww', 'uv']; SCA = ['T', 'qx', 'qy']
    rows = [
        (r'R1--R6 / K', short['fine_grid']['base']['production_mean_against_kawamura'], VEL + SCA, 'short_run_validation.json:fine_grid.base.production_mean_against_kawamura'),
        (r'R1--R6 / LM', f2['production_grid_vs_lee_moser'], VEL, 'fig02_validation_profiles.json:checks.production_grid_vs_lee_moser'),
        (r'Refined grid / LM', f2['refined_grid_vs_lee_moser'], VEL, 'fig02_validation_profiles.json:checks.refined_grid_vs_lee_moser'),
        (r'Half-size box / K', short['small_box']['small']['against_kawamura'], VEL + SCA, 'short_run_validation.json:small_box.small.against_kawamura'),
        None,
        (r'All blocks / MKM', v395['velocity']['against_moser1999'], VEL, 'validation_re_tau_395.json:velocity.against_moser1999'),
        (r'All blocks / K', dict(v395['velocity']['against_kawamura'], **f2['re395_mean_vs_kawamura']), VEL + SCA, 'validation_re_tau_395.json:velocity.against_kawamura; fig02_validation_profiles.json:checks.re395_mean_vs_kawamura'),
        (r'K / MKM', v395['velocity']['kawamura_against_moser1999'], VEL, 'validation_re_tau_395.json:velocity.kawamura_against_moser1999'),
        (r'Scalar, last block / K', f2['re395_last_block_vs_kawamura'], SCA, 'fig02_validation_profiles.json:checks.re395_last_block_vs_kawamura'),
        (r'Scalar, second half / K', f2['re395_late_17_32_vs_kawamura'], SCA, 'fig02_validation_profiles.json:checks.re395_late_17_32_vs_kawamura'),
        (r'Scalar, last quarter / K', f2['re395_late_25_32_vs_kawamura'], SCA, 'fig02_validation_profiles.json:checks.re395_late_25_32_vs_kawamura'),
        (r'Scalar, extrapolated / K', f2['re395_fit_vs_kawamura'], SCA, 'fig02_validation_profiles.json:checks.re395_fit_vs_kawamura'),
    ]
    body = r'\multicolumn{9}{@{}l}{$Re_\tau=\nDsReLow$}\\' '\n'
    for i, item in enumerate(rows):
        if item is None:
            body += r'\multicolumn{9}{@{}l}{$Re_\tau=\nDsReHigh$, \nVaBlocks\ blocks}\\' '\n'
            continue
        label, d, keys, src = item
        r = letters(i)
        cells = [label]
        for q in VEL + SCA:
            cells.append(put(f'BVal{r}{q.capitalize()}', pct(d[q]), 'f', 1, note=f'S2 Table: {label}, {q} (% of the reference peak)', src=src)
                         if q in keys else '')
        body += row(cells)
    rt = v395['rates']; rsrc = 'validation_re_tau_395.json:rates'
    pts = rt['points']
    ix = [i for i, p in enumerate(pts) if 5 <= p <= 30]
    ratio = [rt['cx_present'][i] / rt['cx_kawamura395'][i] for i in ix]
    put('TxHighCxMin', min(rt['cx_present'][i] for i in ix), 'f', 2, note='S2: r_x<uu>/eps at Re_tau = 395, own DNS, 5 <= y+ <= 30, smallest', src=rsrc + '.cx_present')
    put('TxHighCxMax', max(rt['cx_present'][i] for i in ix), 'f', 2, note='S2: same, largest', src=rsrc + '.cx_present')
    put('TxHighCxRatioMin', min(ratio), 'f', 2, note='S2: own over Kawamura 395, smallest', src=rsrc)
    put('TxHighCxRatioMax', max(ratio), 'f', 2, note='S2: own over Kawamura 395, largest', src=rsrc)
    iy = [i for i, p in enumerate(pts) if 10 <= p <= 60]
    ry = [rt['cy_present'][i] / rt['cy_kawamura395'][i] for i in iy]
    put('TxHighCyRatioMin', min(ry), 'f', 2, note='S2: r_y nu_t/<vv>, own over Kawamura 395, 10 <= y+ <= 60, smallest', src=rsrc)
    put('TxHighCyRatioMax', max(ry), 'f', 2, note='S2: same, largest', src=rsrc)
    put('TxHighCxHeights', [pts[i] for i in ix], 'and_list', note='S2: the sampled heights y+ of the streamwise coefficient comparison at 395 (5 <= y+ <= 30)', src=rsrc + '.points')
    put('TxHighCyHeights', [pts[i] for i in iy], 'and_list', note='S2: the sampled heights y+ of the wall-normal coefficient ratio at 395 (10 <= y+ <= 60)', src=rsrc + '.points')
    beyond = [p for p in pts if p > 60]
    put('TxHighCyBeyond', rt['cy_present'][pts.index(beyond[-1])] / rt['cy_kawamura395'][pts.index(beyond[-1])], 'f', 2,
        note='S2: wall-normal coefficient, own over Kawamura 395, at the last sampled height (outside the compared heights)', src=rsrc)
    put('TxHighCyBeyondHeight', beyond[-1], 'g', note='S2: that height y+', src=rsrc + '.points')
    half = [abs(rt['cx_first_half'][i] / rt['cx_second_half'][i] - 1.0) for i in ix]
    put('TxHighHalvesPct', pct(max(half)), 'f_ceil', 1, note='S2: largest relative difference of r_x<uu>/eps between the first and second halves of the blocks, 5 <= y+ <= 30 (%); printed after "within", so rounded up', src=rsrc)
    put('TxHighDissPct', pct(v395['velocity']['dissipation_against_kawamura']), 'f', 1, note='S2: dissipation rate of k at 395 against Kawamura (% of peak)', src='validation_re_tau_395.json:velocity.dissipation_against_kawamura')
    res = v395['budget_residual_over_removal']
    vals = [v for k in res for v in res[k]]
    put('TxHighResMin', pct(min(vals)), 'f', 2, note='S2: budget residual over removal of the uniform members at 395, smallest (%)', src='validation_re_tau_395.json:budget_residual_over_removal')
    put('TxHighResMax', pct(max(vals)), 'f', 2, note='S2: same, largest (%)', src='validation_re_tau_395.json:budget_residual_over_removal')
    put('TxHighFirstLast', v395['uniform_heat_flux_scalar']['first_block_over_last'], 'f', 3, note='S2: bulk temperature of the uniform-heat-flux scalar, first block over last, 395', src='validation_re_tau_395.json:uniform_heat_flux_scalar.first_block_over_last')
    put('TxHighSpin', v395['uniform_heat_flux_scalar']['spin_up_time'], 'f', 0, note='S2: time between the start of that scalar and the averaging (h/u_tau)', src='validation_re_tau_395.json:uniform_heat_flux_scalar.spin_up_time')
    put('TxLowMembersMin', pct(min(v[0] for v in short['fine_grid']['base']['production_members_against_their_mean'].values())), 'f', 1,
        note='S2: one production realization against the mean of six, smallest of the largest differences (%)', src='short_run_validation.json:fine_grid.base.production_members_against_their_mean')
    put('TxLowMembersMax', pct(max(v[1] for v in short['fine_grid']['base']['production_members_against_their_mean'].values())), 'f', 1,
        note='S2: same, largest (%)', src='short_run_validation.json:fine_grid.base.production_members_against_their_mean')
    head = (r'\begin{tabular}{@{}lcccccccc@{}}' '\n' r'\hline\hline' '\n'
            r'Profiles / reference & $U$ & $\langle uu\rangle$ & $\langle vv\rangle$ & $\langle ww\rangle$ & $\langle uv\rangle$ & $T$ & $\langle u\theta\rangle$ & $\langle v\theta\rangle$ \\' '\n'
            r'\hline' '\n')
    frag('supp_s2_validation', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')


# =================================================================================================================
# S3  where each part of the removal opposes the flux; the signed balance of both components
# =================================================================================================================
SIGN_PARTS = ('total', 'rapid', 'slow', 'harmonic', 'dissipation')
BAL_ROWS = [('storage', r'Storage, $\partial q_i/\partial t$'), ('advection', r'Advection, $ikUq_i$'),
            ('production_gradient', r'Production by $\partial T/\partial x_j$'), ('production_velocity', r'Production by $S$, $p_S$'),
            ('transport_turbulent', 'Turbulent transport'), ('transport_molecular', 'Molecular transport'),
            ('source', 'Source covariance'), ('rapid', 'Rapid pressure'), ('slow', 'Slow pressure'),
            ('harmonic', 'Harmonic pressure'), ('dissipation', 'Cross-dissipation'), ('imbalance', r'Imbalance $e_i$')]


def s3():
    removal = load('removal_relaxation.json')['opposes_flux']
    balance = load('signed_balance.json')
    sg = balance['signs']
    assert balance['signs_agree_with_removal_relaxation']['agree']
    mask = balance['sign_mask']
    put('TxSignYplusMin', mask['y_plus_min'], 'g', note='S3: lower limit of the sign mask, y+ (removal_relaxation.signs; recomputed in signed_balance.py)', src='signed_balance.json:sign_mask.y_plus_min')
    put('TxSignReFraction', mask['re_tau_fraction_max'], 'g', note='S3: upper limit of the sign mask as a fraction of Re_tau', src='signed_balance.json:sign_mask.re_tau_fraction_max')
    body = ''
    order = UNIFORM + PROFILES
    for i, case in enumerate(order):
        r = letters(i)
        cells = [mlabel(case)]
        for comp in ('x', 'y'):
            for part in SIGN_PARTS:
                h = removal[case][f'{part}_{comp}_height']['min']; w = removal[case][f'{part}_{comp}_flux_weighted']['min']
                assert abs(sg[case][f'{part}_{comp}_height']['min'] - h) <= 1e-12 and abs(sg[case][f'{part}_{comp}_flux_weighted']['min'] - w) <= 1e-12
                src = f'removal_relaxation.json:opposes_flux.{case}.{part}_{comp}_(height, flux_weighted).min'
                cells.append(C.cell(f'COpp{r}{comp.upper()}{part.capitalize()}', Cell(f'{SLOT}/{SLOT}', (h, 'f', 2), (w, 'f', 3)),
                                    note=f'S3 Table: {case}, {part}, component {comp}: fraction of the lower half-channel over which it opposes the flux, weighted by dy / by dy|q|^2 (smallest over R1-R6, rounded)',
                                    sources=[src]))
        body += row(cells)
        if case == 'wall_ref':
            body += r'\hline' '\n'
    allc = [(c, comp) for c in order for comp in 'xy']
    tot_h = min(removal[c][f'total_{comp}_height']['min'] for c, comp in allc)
    tot_w = min(removal[c][f'total_{comp}_flux_weighted']['min'] for c, comp in allc)
    put('TxTotalHeightMin', tot_h, 'f_floor', 3, note='S3: smallest fraction (dy weight) over which the total removal opposes the flux, every case, both components, R1-R6 (rounded down)', src='removal_relaxation.json:opposes_flux.*.total_*_height.min')
    put('TxTotalWeightMin', tot_w, 'f_floor', 3, note='S3: smallest dy|q|^2-weighted fraction for the total removal (rounded down)', src='removal_relaxation.json:opposes_flux.*.total_*_flux_weighted.min')
    ds_h = min(removal[c][f'{part}_{comp}_height']['min'] for c, comp in allc for part in ('dissipation', 'slow'))
    ds_w = min(removal[c][f'{part}_{comp}_flux_weighted']['min'] for c, comp in allc for part in ('dissipation', 'slow'))
    put('TxDissSlowHeightMin', ds_h, 'f_floor', 2, note='S3: smallest dy-weighted fraction for dissipation or slow pressure, every case, both components (rounded down)', src='removal_relaxation.json:opposes_flux')
    put('TxDissSlowWeightMin', ds_w, 'f_floor', 2, note='S3: smallest dy|q|^2-weighted fraction for dissipation or slow pressure (rounded down)', src='removal_relaxation.json:opposes_flux')
    rx = min(removal[c]['rapid_x_height']['min'] for c in order)
    put('TxRapidXHeightMin', rx, 'f_floor', 2, note='S3: smallest dy-weighted fraction over which the rapid pressure opposes the streamwise flux, every case (rounded down)', src='removal_relaxation.json:opposes_flux.*.rapid_x_height.min')
    prof = PROFILES[:-1]
    mins = [removal[c]['rapid_y_height']['min'] for c in prof]
    put('TxRapidYProfMin', min(mins), 'f', 2, note='S3: prescribed profiles, rapid pressure, wall-normal flux: the smallest of the eight per-profile minima over R1-R6 (dy weight)', src='removal_relaxation.json:opposes_flux.dev*.rapid_y_height.min')
    put('TxRapidYProfMax', max(mins), 'f', 2, note='S3: the largest of the same eight minima', src='removal_relaxation.json:opposes_flux.dev*.rapid_y_height.min')
    put('TxRapidYProfReal', max(removal[c]['rapid_y_height']['max'] for c in prof), 'f', 2, note='S3: the largest single-realization fraction of the eight profiles (dy weight)', src='removal_relaxation.json:opposes_flux.dev*.rapid_y_height.max')
    wr = removal['wall_dev']['rapid_y_height']
    put('TxRapidYWallHeight', wr['min'], 'f', 3, note='S3: heated wall, rapid pressure, wall-normal flux: smallest dy-weighted fraction over R1-R6', src='removal_relaxation.json:opposes_flux.wall_dev.rapid_y_height.min')
    put('TxRapidYWallHeightMax', wr['max'], 'f', 3, note='S3: same, largest over R1-R6', src='removal_relaxation.json:opposes_flux.wall_dev.rapid_y_height.max')
    put('TxRapidYWallWeight', removal['wall_dev']['rapid_y_flux_weighted']['min'], 'f', 3, note='S3: same, dy|q|^2 weight, smallest over R1-R6', src='removal_relaxation.json:opposes_flux.wall_dev.rapid_y_flux_weighted.min')
    hy = removal['wall_dev']['harmonic_y_height']
    put('TxHarmYWallMin', hy['min'], 'f', 2, note='S3: heated wall, harmonic pressure, wall-normal flux, dy-weighted fraction, smallest over R1-R6', src='removal_relaxation.json:opposes_flux.wall_dev.harmonic_y_height.min')
    put('TxHarmYWallMax', hy['max'], 'f', 2, note='S3: same, largest over R1-R6', src='removal_relaxation.json:opposes_flux.wall_dev.harmonic_y_height.max')
    hx = [removal[c]['harmonic_x_height']['min'] for c in order]
    put('TxHarmXMin', min(hx), 'f', 2, note='S3: harmonic pressure, streamwise flux: smallest of the per-case minima (dy weight), every case', src='removal_relaxation.json:opposes_flux.*.harmonic_x_height.min')
    put('TxHarmXMax', max(hx), 'f', 2, note='S3: same, largest of the per-case minima', src='removal_relaxation.json:opposes_flux.*.harmonic_x_height.min')
    head = (r'\begin{tabular}{@{}lcccccccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & \multicolumn{5}{c}{Streamwise flux} & \multicolumn{5}{c}{Wall-normal flux} \\' '\n'
            r'Case & Total & Rapid & Slow & Harmonic & Dissipation & Total & Rapid & Slow & Harmonic & Dissipation \\' '\n' r'\hline' '\n')
    frag('supp_s3_signs', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')

    # the signed balance (signed_balance.json): R1, kh = 2, m = 1 and the heated wall, both components
    cols = [(k, c) for k in balance['cases'] for c in 'xy']
    assert [k for k, _ in cols] == ['dev1', 'dev1', 'wall_dev', 'wall_dev']
    body = ''
    for i, (key, label) in enumerate(BAL_ROWS):
        r = letters(i)
        cells = [label]
        for j, (case, c) in enumerate(cols):
            v = balance['R1'][f'{case}|{c}']['terms'][key]
            tag = 'ABCD'[j]
            for part, ptag in (('real', 'Re'), ('imag', 'Im')):
                cells.append('$' + put(f'BBal{r}{tag}{ptag}', v[part], 'signed0', 3,
                                       note=f'S3 Table: R1, {case}, component {c}, term {key}: {part} part of <q_i, X>_w / (-Re <q_i, D_i>_w), band 5 <= y+ <= 60',
                                       src=f'signed_balance.json:R1.{case}|{c}.terms.{key}.{part}') + '$')
        body += row(cells)
    body += r'\hline' '\n'
    cells = [r'Removal rate ($u_\tau/h$)']
    for j, (case, c) in enumerate(cols):
        d = balance['R1'][f'{case}|{c}']
        cells.append(r'\multicolumn{2}{c}{' + put(f'BBalRate{"ABCD"[j]}', d['band_rate'], 'f', 2, note=f'S3 Table: R1, {case}, {c}: band removal rate N_i / <q_i, q_i>_w (u_tau/h)', src=f'signed_balance.json:R1.{case}|{c}.band_rate') + '}')
    body += row(cells)
    cells = [r'$\|e_i\|_w/\|D_i\|_w$ (\%)']
    for j, (case, c) in enumerate(cols):
        d = balance['R1'][f'{case}|{c}']
        cells.append(r'\multicolumn{2}{c}{' + C.cell(f'BBalNorm{"ABCD"[j]}', Cell(f'{SLOT} ({SLOT})', (pct(d['imbalance_force_over_removal']), 'f', 2), (pct(d['residual_stored_over_removal']), 'f', 2)),
                                                    note=f'S3 Table: R1, {case}, {c}: profile norm of the imbalance over that of the removal, force form (scrambling-plus-diffusion form stored by the solver), %',
                                                    sources=[f'signed_balance.json:R1.{case}|{c}.imbalance_force_over_removal', f'signed_balance.json:R1.{case}|{c}.residual_stored_over_removal']) + '}')
    body += row(cells)
    head = (r'\begin{tabular}{@{}lcccccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & \multicolumn{4}{c}{$m=\nSuMOne$} & \multicolumn{4}{c}{Heated wall} \\' '\n'
            r' & \multicolumn{2}{c}{$i=x$} & \multicolumn{2}{c}{$i=y$} & \multicolumn{2}{c}{$i=x$} & \multicolumn{2}{c}{$i=y$} \\' '\n'
            r'Term of Eq.~\eqref{M-eq:budget} & $\Re$ & Im & $\Re$ & Im & $\Re$ & Im & $\Re$ & Im \\' '\n' r'\hline' '\n')
    frag('supp_s3_balance', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')
    # text: the imbalance over R1-R6, both forms, the four columns
    rr = balance['R1_R6']
    fo = [rr[k]['imbalance_force_over_removal'] for k in rr]; st = [rr[k]['residual_stored_over_removal'] for k in rr]
    pr = [rr[k][f'imbalance_projection_{q}'] for k in rr for q in ('real', 'imag')]
    put('TxBalForceMin', pct(min(x['min'] for x in fo)), 'f', 2, note='S3: force-form imbalance over removal, profile norm, four columns, R1-R6, smallest (%)', src='signed_balance.json:R1_R6.*.imbalance_force_over_removal')
    put('TxBalForceMax', pct(max(x['max'] for x in fo)), 'f', 2, note='S3: same, largest (%)', src='signed_balance.json:R1_R6.*.imbalance_force_over_removal')
    put('TxBalStoredMax', pct(max(x['max'] for x in st)), 'f_ceil', 2, note='S3: stored (scrambling-plus-diffusion) residual over removal, largest over the four columns and R1-R6 (%, rounded up: printed as an upper bound, "at most")', src='signed_balance.json:R1_R6.*.residual_stored_over_removal')
    put('TxBalProjMax', max(max(abs(x['min']), abs(x['max'])) for x in pr), 'f_ceil', 3, note='S3: largest |Re| or |Im| of the projected imbalance c(e), four columns, R1-R6 (rounded up)', src='signed_balance.json:R1_R6.*.imbalance_projection_*')
    w = balance['R1']['wall_dev|y']['terms']
    put('TxBalWallYRapid', w['rapid']['real'], 'f', 3, note='S3: R1 heated wall, wall-normal flux: Re c(rapid pressure) (positive: supplies)', src='signed_balance.json:R1.wall_dev|y.terms.rapid.real')
    put('TxBalWallYHarm', -w['harmonic']['real'], 'f', 3, note='S3: R1 heated wall, wall-normal flux: minus Re c(harmonic pressure), its share of the band removal', src='signed_balance.json:R1.wall_dev|y.terms.harmonic.real')


# =================================================================================================================
# =================================================================================================================
# S4  each pair against the conventional rate and its own uniform member; every modulated case of the long-wave run and
#     of the run at Re_tau = 395; transport coefficients
# =================================================================================================================
B_RUNS = (('long_waves', 'prediction_scores_long_waves.json', 'prediction_statements_long_waves.json'),
          ('re_tau_395', 'prediction_scores_re_tau_395.json', 'prediction_statements_re_tau_395.json'))
FAMILY_ORDER = ['wall_dev'] + [f'dev{m}' for m in range(1, 9)] + ['src']


def s4():
    conv = load('conventional_rate.json')['kh2']
    classes = load('closure_classes.json')['kh2']
    lag = load('lag_decomposition.json')['kh2']
    body = ''
    for i, case in enumerate(PROFILES):
        r = letters(i); d = conv[case]; s = classes[f'{case}|sigma']
        src9 = f'conventional_rate.json:kh2.{case}'; src4 = f'closure_classes.json:kh2.{case}|sigma'
        body += row([mlabel(case),
                     put(f'DPairRxConv{r}', d['over_conventional_x']['median'], 'f', 2, note=f'S4 Table: {case}, band rate x over the conventional rate (median R1-R6)', src=src9 + '.over_conventional_x.median'),
                     put(f'DPairRxOwn{r}', d['over_own_uniform_x']['median'], 'f', 2, note=f'S4: {case}, band rate x over its own uniform member', src=src9 + '.over_own_uniform_x.median'),
                     put(f'DPairRyConv{r}', d['over_conventional_y']['median'], 'f', 2, note=f'S4: {case}, band rate y over the conventional rate', src=src9 + '.over_conventional_y.median'),
                     put(f'DPairRyOwn{r}', d['over_own_uniform_y']['median'], 'f', 2, note=f'S4: {case}, band rate y over its own uniform member', src=src9 + '.over_own_uniform_y.median'),
                     put(f'DPairExOwn{r}', d['rebuilt_own_uniform_x']['error']['median'], 'f', 2, note=f'S4: {case}, flux x rebuilt with the bounded local rate of its own uniform member, error', src=src9 + '.rebuilt_own_uniform_x.error.median'),
                     put(f'DPairExConv{r}', d['rebuilt_conventional_x']['error']['median'], 'f', 2, note=f'S4: {case}, flux x rebuilt with the conventional rate, error', src=src9 + '.rebuilt_conventional_x.error.median'),
                     put(f'DPairEyOwn{r}', d['rebuilt_own_uniform_y']['error']['median'], 'f', 2, note=f'S4: {case}, flux y rebuilt with its own uniform member, error', src=src9 + '.rebuilt_own_uniform_y.error.median'),
                     put(f'DPairEyConv{r}', d['rebuilt_conventional_y']['error']['median'], 'f', 2, note=f'S4: {case}, flux y rebuilt with the conventional rate, error', src=src9 + '.rebuilt_conventional_y.error.median'),
                     put(f'DPairShear{r}', lag[case]['shear_over_total_production_norm']['median'], 'f', 2, note=f'S4: {case}, shear production over total production of the streamwise flux by norm over the band (median R1-R6)', src=f'lag_decomposition.json:kh2.{case}.shear_over_total_production_norm.median'),
                     put(f'DPairSx{r}', s['sigma_x']['median'], 'f', 2, note=f'S4: {case}, transport coefficient sigma_x of its uniform member (median R2-R6)', src=src4 + '.sigma_x.median'),
                     put(f'DPairSy{r}', s['sigma_y']['median'], 'f', 2, note=f'S4: {case}, transport coefficient sigma_y of its uniform member', src=src4 + '.sigma_y.median')])
    sx = [classes[f'{c}|sigma']['sigma_x']['median'] for c in PROFILES[:-1]]
    sy = [classes[f'{c}|sigma']['sigma_y']['median'] for c in PROFILES[:-1]]
    put('TxSigmaXMin', min(sx), 'f', 2, note='S4: sigma_x over the eight pairs, smallest', src='closure_classes.json:kh2.dev*|sigma')
    put('TxSigmaXMax', max(sx), 'f', 2, note='S4: sigma_x, largest', src='closure_classes.json:kh2.dev*|sigma')
    put('TxSigmaYMin', min(sy), 'f', 2, note='S4: sigma_y over the eight pairs, smallest', src='closure_classes.json:kh2.dev*|sigma')
    put('TxSigmaYMax', max(sy), 'f', 2, note='S4: sigma_y, largest', src='closure_classes.json:kh2.dev*|sigma')
    sh = lag['wall_dev']['shear_over_total_production_norm']
    put('TxShearWallMin', sh['min'], 'f', 3, note='S4: heated wall, shear over total production by norm, smallest over R1-R6', src='lag_decomposition.json:kh2.wall_dev.shear_over_total_production_norm.min')
    put('TxShearWallMax', sh['max'], 'f', 3, note='S4: same, largest over R1-R6', src='lag_decomposition.json:kh2.wall_dev.shear_over_total_production_norm.max')
    shp = [lag[c]['shear_over_total_production_norm'] for c in PROFILES[:-1]]
    put('TxShearProfMin', min(x['min'] for x in shp), 'f', 3, note='S4: eight prescribed profiles, shear over total production by norm, smallest over the 48 observations', src='lag_decomposition.json:kh2.dev*.shear_over_total_production_norm.min')
    put('TxShearProfMax', max(x['max'] for x in shp), 'f', 3, note='S4: same, largest over the 48 observations', src='lag_decomposition.json:kh2.dev*.shear_over_total_production_norm.max')
    rec = load('closure_constants_recipe.json')['transport_coefficients']
    put('TxSigmaRecX', rec['sigma_x'], 'f', 3, note='S4: sigma_x of the recommended closure (uniform-heat-flux scalar of R1)', src='closure_constants_recipe.json:transport_coefficients.sigma_x')
    put('TxSigmaRecY', rec['sigma_y'], 'f', 3, note='S4: sigma_y of the recommended closure', src='closure_constants_recipe.json:transport_coefficients.sigma_y')
    input_checks = load('closure_input_checks.json'); ssrc = 'closure_input_checks.json:sigma_y_sensitivity'
    tf = input_checks['transport_fit']
    assert abs(tf['sigma_y_channel_form'] - rec['sigma_y']) < 5e-4 and abs(tf['sigma_y_quotient'] - input_checks['sigma_y_sensitivity']['sigma_y_quotient']) < 1e-12
    put('TxSigmaRegular', tf['regularization_s0_squared'], 'g', note='S4: the regularization s0^2 of the channel eddy viscosity (units (u_tau/h)^2)', src='closure_input_checks.json:transport_fit.regularization_s0_squared')
    sigma_sens = input_checks['sigma_y_sensitivity']
    put('TxSigmaYQuotient', sigma_sens['sigma_y_quotient'], 'f', 3, note='S4: sigma_y from the same lower-half least-squares fit with the unregularized eddy viscosity -<uv>/S', src=ssrc + '.sigma_y_quotient')
    sm = sigma_sens['summary']
    put('TxSigmaSensCases', sm['n_cases'], 'str', note='S4: cases rescored with the other sigma_y', src=ssrc + '.summary.n_cases')
    put('TxSigmaSensAmpX', sm['amplitude_x_change_max'], 'f_ceil', 3, note='S4: largest change of the streamwise amplitude ratio (rounded up: the sentence prints every change as an upper bound)', src=ssrc + '.summary.amplitude_x_change_max')
    put('TxSigmaSensErrX', sm['error_x_change_max'], 'f_ceil', 3, note='S4: largest change of the streamwise error (rounded up; 0.030221 for profile 4 at kh = 0.25 had printed as 0.030)', src=ssrc + '.summary.error_x_change_max')
    put('TxSigmaSensAmpY', sm['amplitude_y_change_max'], 'f_ceil', 3, note='S4: largest change of the wall-normal amplitude ratio (rounded up)', src=ssrc + '.summary.amplitude_y_change_max')
    put('TxSigmaSensErrY', sm['error_y_change_max'], 'f_ceil', 3, note='S4: largest change of the wall-normal error (rounded up)', src=ssrc + '.summary.error_y_change_max')
    put('TxSigmaSensWallPct', pct(sm['wall_amplitude_change_max']), 'f_ceil', 2, note='S4: largest change of the wall-heat-flux amplitude (%, rounded up)', src=ssrc + '.summary.wall_amplitude_change_max')
    put('TxSigmaSensWallDeg', sm['wall_phase_change_max_deg'], 'f_ceil', 2, note='S4: largest change of the wall-heat-flux phase (deg, rounded up)', src=ssrc + '.summary.wall_phase_change_max_deg')
    put('TxSigmaSensPeakPts', sm['targets_peak_change_points'], 'f_ceil', 2, note='S4: largest change of the peak-flux error of the twelve targets (percentage points, rounded up at two decimals: 0.3016 for Kawamura 180 had printed as 0.3)', src=ssrc + '.summary.targets_peak_change_points')
    put('TxSigmaSensNuPts', sm['targets_nusselt_change_points'], 'f_ceil', 2, note='S4: largest change of the Nusselt error of the twelve targets (percentage points, rounded up at two decimals)', src=ssrc + '.summary.targets_nusselt_change_points')
    head = (r'\begin{tabular}{@{}lccccccccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & \multicolumn{4}{c}{Band rate over} & \multicolumn{4}{c}{Error of the flux rebuilt with} & & \multicolumn{2}{c}{Uniform member} \\' '\n'
            r'Case & $r_0$, $x$ & $r_b$, $x$ & $r_0$, $y$ & $r_b$, $y$ & $r_u$, $x$ & $r_0$, $x$ & $r_u$, $y$ & $r_0$, $y$ & $\|p_S\|/\|P_x\|$ & $\sigma_x$ & $\sigma_y$ \\' '\n'
            r'\hline' '\n')
    frag('supp_s4_pairs', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')

    # every modulated case of the long-wave run of R1 (Re_tau = 180) and of the run at Re_tau = 395 (all blocks); a
    # dagger marks a value outside its recorded bound (prediction_statements_<run>.json: rebuilt-error intervals,
    # collapse of the rate ratio).
    # Set as two blocks side by side in a full-width table: the left block holds the families wall, m = 1, ..., m = 6 of
    # the long waves, the right block the rest of them and the run at 395 (the split falls between two families).
    lines = []                                         # ('group', text) or ('row', [cells])
    nrow = 0
    for run, f_scores, f_lit in B_RUNS:
        sc = load(f_scores)['cases']; lit = load(f_lit)
        re_tau = 395.0 if run.startswith('re_tau_395') else 180.0
        out_rate = {m[0] for c in lit['checks'] if c['key'] == 'collapse_rate_over_conventional_x' and c['held'] is False for m in c['misses']}
        out_err = {m[0] for c in lit['checks'] if c['key'] in ('rebuilt_kh_ge_1', 'rebuilt_kh_lt_1') and c['held'] is False for m in c['misses']}
        tag = 'Lo' if re_tau == 180.0 else 'Hi'
        lines.append(('group', r'$Re_\tau=' + (r'\nDsReLow$, long waves of R1' if re_tau == 180.0 else r'\nDsReHigh$, all \nDsBlocksHigh\ blocks')))
        names = sorted(sc, key=lambda n: (FAMILY_ORDER.index(n.rsplit('_k', 1)[0]), sc[n]['kh']))
        assert len(names) == {180.0: 25, 395.0: 13}[re_tau]
        for n in names:
            c = sc[n]; fam = n.rsplit('_k', 1)[0]; r = letters(nrow); nrow += 1
            lab = 'wall' if fam == 'wall_dev' else ('source' if fam == 'src' else mlabel(fam))
            src = f'{f_scores}:cases.{n}'
            dag = lambda flag: r'$^\dagger$' if flag else ''
            lines.append(('row', [lab,
                         put(f'DCaseKh{tag}{r}', c['kh'], 'g', note=f'S4 cases: {run} {n}, kh', src=src + '.kh'),
                         put(f'DCaseLam{tag}{r}', 2 * np.pi * re_tau / c['kh'], 'big', note=f'S4 cases: {run} {n}, wavelength in wall units', src=src + '.kh'),
                         put(f'DCaseRx{tag}{r}', c['rate_over_conventional_x'], 'f', 3, note=f'S4 cases: {run} {n}, band rate ratio x', src=src + '.rate_over_conventional_x') + dag(n in out_rate),
                         put(f'DCaseRy{tag}{r}', c['rate_over_conventional_y'], 'f', 3, note=f'S4 cases: {run} {n}, band rate ratio y', src=src + '.rate_over_conventional_y'),
                         put(f'DCaseErr{tag}{r}', c['rebuilt_error_x'], 'f', 3, note=f'S4 cases: {run} {n}, error of the streamwise flux rebuilt from its drive with r_0', src=src + '.rebuilt_error_x') + dag(n in out_err),
                         put(f'DCaseGain{tag}{r}', c['gain_x'], 'f', 3, note=f'S4 cases: {run} {n}, gain', src=src + '.gain_x'),
                         put(f'DCaseLag{tag}{r}', c['lag_x'], 'f', 1, note=f'S4 cases: {run} {n}, lag behind the drive (deg)', src=src + '.lag_x')], fam))
        put(f'DCaseN{tag}', len(names), 'str', note=f'S4 cases: number of modulated cases of {run}', src=f_scores + ':cases')
    # split after the last row of family dev6 of the long waves; the right block opens with a continuation line
    cut = max(j for j, ln in enumerate(lines) if ln[0] == 'row' and ln[2] == 'dev6' and j < 30) + 1
    left = lines[:cut]
    right = [('group', r'$Re_\tau=\nDsReLow$, long waves of R1 (continued)')] + lines[cut:]
    assert all(len(x) == 3 for x in lines if x[0] == 'row') and sum(x[0] == 'row' for x in lines) == 38
    def side(ln, first):
        if ln is None:
            return ' & ' * 7
        if ln[0] == 'group':
            return r'\multicolumn{8}{' + (r'@{}l@{\qquad}' if first else r'l@{}') + r'}{' + ln[1] + '}'
        return ' & '.join(ln[1])
    body = ''
    for j in range(max(len(left), len(right))):
        body += side(left[j] if j < len(left) else None, True) + ' & ' + side(right[j] if j < len(right) else None, False) + r' \\' + '\n'
    hd = r'Case & $kh$ & $\lambda^+$ & $R_x$ & $R_y$ & Error & Gain & Lag ($^\circ$)'
    head = (r'\begin{tabular}{@{}lccccccc@{\qquad}lccccccc@{}}' '\n' r'\hline\hline' '\n'
            + hd + ' & ' + hd + r' \\' '\n' r'\hline' '\n')
    frag('supp_s4_cases', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')


# =================================================================================================================
# S5  other Prandtl numbers; three data sets of one flow
# =================================================================================================================
def s5():
    similarity = load('stress_budget_similarity.json')
    near = similarity['near']
    i10, i30 = near.index(10), near.index(30)
    body = ''
    for i, key in enumerate(similarity['prandtl']):
        re_tau, pr = key.split('|'); d = similarity['prandtl'][key]; r = letters(i)
        src = f'stress_budget_similarity.json:prandtl.{key}'
        body += row([put(f'EPrRe{r}', int(re_tau), 'str', note='S5 Table: Re_tau', src=src),
                     put(f'EPrPr{r}', float(pr), 'g', note='S5: Prandtl number', src=src),
                     put(f'EPrCxA{r}', d['c_x'][i10], 'f', 2, note=f'S5: measured c_x at y+ = 10, {key}', src=src + '.c_x'),
                     put(f'EPrExA{r}', d['s_x2'][i10], 'f', 2, note=f'S5: <uu>-budget expression at y+ = 10, {key}', src=src + '.s_x2'),
                     put(f'EPrCxB{r}', d['c_x'][i30], 'f', 2, note=f'S5: measured c_x at y+ = 30, {key}', src=src + '.c_x'),
                     put(f'EPrExB{r}', d['s_x2'][i30], 'f', 2, note=f'S5: <uu>-budget expression at y+ = 30, {key}', src=src + '.s_x2')])
    put('EPrHeightA', near[i10], 'str', note='S5: height y+ of the first column pair', src='stress_budget_similarity.json:near')
    put('EPrHeightB', near[i30], 'str', note='S5: height y+ of the second column pair', src='stress_budget_similarity.json:near')
    head = (r'\begin{tabular}{@{}cccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & & \multicolumn{2}{c}{$y^+=\nSuEPrHeightA$} & \multicolumn{2}{c}{$y^+=\nSuEPrHeightB$} \\' '\n'
            r'$Re_\tau$ & $Pr$ & $c_x$ & Budget & $c_x$ & Budget \\' '\n' r'\hline' '\n')
    frag('supp_s5_prandtl', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')
    body = ''
    for i, alt in enumerate(similarity['alternatives']):
        r = letters(i); src = f'stress_budget_similarity.json:alternatives.{i}'
        order, grid = alt['label'].split(' ')[0], alt['label'].split(' ')[-1]
        assert (order == 'second-order') == (grid == 'A'), alt['label']      # grid A: second order; C, D: fourth order
        name = grid
        body += row([put(f'EAltRe{r}', alt['re'], 'str', note='S5 Table: Re_tau of the data set', src=src),
                     name,
                     put(f'EAltUu{r}', alt['uu_peak'], 'f', 2, note='S5: peak <uu>+', src=src + '.uu_peak'),
                     put(f'EAltQx{r}', alt['flux_peak'], 'f', 2, note='S5: peak <u theta>+', src=src + '.flux_peak'),
                     put(f'EAltCxA{r}', alt['c_x'][i10], 'f', 2, note='S5: c_x at y+ = 10', src=src + '.c_x'),
                     put(f'EAltExA{r}', alt['expression'][i10], 'f', 2, note='S5: expression at y+ = 10', src=src + '.expression'),
                     put(f'EAltCxB{r}', alt['c_x'][i30], 'f', 2, note='S5: c_x at y+ = 30', src=src + '.c_x'),
                     put(f'EAltExB{r}', alt['expression'][i30], 'f', 2, note='S5: expression at y+ = 30', src=src + '.expression')])
    head = (r'\begin{tabular}{@{}clcccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & & & & \multicolumn{2}{c}{$y^+=\nSuEPrHeightA$} & \multicolumn{2}{c}{$y^+=\nSuEPrHeightB$} \\' '\n'
            r'$Re_\tau$ & Set & $\langle uu\rangle^+_{\max}$ & $\langle u\theta\rangle^+_{\max}$ & $c_x$ & Budget & $c_x$ & Budget \\' '\n' r'\hline' '\n')
    frag('supp_s5_datasets', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')


# =================================================================================================================
# S6  the half-size box and the wall-heat-flux phase there; the recorded statements, their predicates and outcomes
# =================================================================================================================
CASE_NAME = {'dev1': ('M', 1), 'dev6': ('M', 6), 'wall_dev': ('W', None)}


def s6():
    b = load('short_run_validation.json')['small_box']
    body = ''
    src = 'short_run_validation.json:small_box.cases'
    for i, c in enumerate(b['cases']):
        r = letters(i)
        fam = c['name'].rsplit('_k', 1)[0]
        lab = 'heated wall' if fam == 'wall_dev' else mlabel(fam)
        body += row([lab, put(f'FBoxKh{r}', c['kh'], 'g', note='S6 Table: kh', src=src),
                     put(f'FBoxLam{r}', c['wavelength_over_small_box'], 'g', note='S6: wavelength over the length of the half-size box', src=src),
                     C.cell(f'FBoxQx{r}', Cell(f'{SLOT} ({SLOT})', (c['flux_x']['difference'], 'f', 3), (c['flux_x_scatter'], 'f', 3)), note='S6: <u theta> difference (scatter)', sources=[src]),
                     C.cell(f'FBoxQy{r}', Cell(f'{SLOT} ({SLOT})', (c['flux_y']['difference'], 'f', 3), (c['flux_y_scatter'], 'f', 3)), note='S6: <v theta> difference (scatter)', sources=[src]),
                     C.cell(f'FBoxRx{r}', Cell(f'{SLOT} ({SLOT})', (c['rate_x'][0], 'f', 3), (c['rate_x'][1], 'f', 3)), note='S6: r_x/r_0 small (production box)', sources=[src]),
                     C.cell(f'FBoxRy{r}', Cell(f'{SLOT} ({SLOT})', (c['rate_y'][0], 'f', 3), (c['rate_y'][1], 'f', 3)), note='S6: r_y/r_0 small (production box)', sources=[src]),
                     C.cell(f'FBoxEx{r}', Cell(f'{SLOT} ({SLOT})', (c['rebuilt_x'][0], 'f', 3), (c['rebuilt_x'][1], 'f', 3)), note='S6: rebuilt error x small (production box)', sources=[src])])
    longw = [c[f'flux_{q}']['difference'] for c in b['cases'] for q in 'xy' if c['wavelength_over_small_box'] > 1.5]
    fitw = [c[f'flux_{q}']['difference'] for c in b['cases'] for q in 'xy' if c['wavelength_over_small_box'] <= 1.0]
    unif = [v[q]['difference'] for v in b['uniform_members'].values() for q in 'xy']
    for tag, vals, what in (('Long', longw, 'the wave twice the length of the half-size box'), ('Fit', fitw, 'the waves that fit in both boxes'),
                            ('Uni', unif, 'the uniform members')):
        put(f'TxBox{tag}Min', min(vals), 'f', 3, note=f'S6 text: smallest profile difference of either flux, half-size against production box, {what}', src='short_run_validation.json:small_box')
        put(f'TxBox{tag}Max', max(vals), 'f', 3, note=f'S6 text: largest, {what}', src='short_run_validation.json:small_box')
    lam = sorted({c['wavelength_over_small_box'] for c in b['cases']})
    put('TxBoxLongRatio', max(lam), 'g', note='S6: the longest wave of the half-size box in units of its length', src=src + '.wavelength_over_small_box')
    head = (r'\begin{tabular}{@{}lccccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & & & \multicolumn{2}{c}{Flux difference (scatter)} & \multicolumn{3}{c}{Half-size box (production box)} \\' '\n'
            r'Case & $kh$ & $\lambda/L_x$ & $\langle u\theta\rangle$ & $\langle v\theta\rangle$ & $r_x/r_0$ & $r_y/r_0$ & Error, $x$ \\' '\n'
            r'\hline' '\n')
    frag('supp_s6_box', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')
    # the wall-heat-flux phase of the heated wall at kh = 2 in the half-size box (wall_flux_phase.json, kh2)
    wp = load('wall_flux_phase.json')['kh2']; wsrc = 'wall_flux_phase.json:kh2'
    put('TxBoxWallPhaseDiff', wp['half_box_minus_production_size_box'], 'f', 3, note='S6: wall-heat-flux phase at kh = 2, half-size box minus production-size box of the same set (continuation of R6), deg', src=wsrc + '.half_box_minus_production_size_box')
    put('TxBoxWallPhaseRange', wp['range_R1_R6'], 'f', 3, note='S6: range of the same phase over R1-R6 (max minus min), deg', src=wsrc + '.range_R1_R6')
    put('TxBoxWallPhaseHw', wp['half_box_phase_half_width'], 'f', 3, note='S6: block-bootstrap half-width of the half-size-box phase, deg', src=wsrc + '.half_box_phase_half_width')
    put('TxBoxWallPhaseAbove', wp['half_box_minus_max_R1_R6'], 'f', 3, note='S6: half-size-box phase above the largest of R1-R6, deg', src=wsrc + '.half_box_minus_max_R1_R6')

    runs = [('long_waves', 'prediction_statements_long_waves.json'), ('re_tau_395_blocks_1_16', 'prediction_statements_re_tau_395_blocks_1_16.json'),
            ('re_tau_395', 'prediction_statements_re_tau_395.json')]
    lit = {run: load(f) for run, f in runs}
    pred = {run: load(f'predictions_{run}.json') for run, _ in runs}
    iv = pred['long_waves']['intervals']['rate_over_conventional_x']
    psrc = 'predictions_long_waves.json:intervals.rate_over_conventional_x'
    wlo, whi = iv['heated_wall']['interval']
    put('FLitWallLo', wlo, 'f', 2, note='S6 Table: recorded interval of the heated-wall rate ratio at kh < 0.5 (its uniform member minus the allowance)', src=psrc + '.heated_wall.interval[0]')
    put('FLitWallHi', whi, 'f', 2, note='S6 Table: same, upper end (the largest value at kh = 0.5-2.5 plus the allowance)', src=psrc + '.heated_wall.interval[1]')
    slo, shi = iv['volumetric_source']['interval']
    for run, _ in runs:                             # the same source interval recorded for every run
        assert pred[run]['intervals']['rate_over_conventional_x']['volumetric_source']['interval'] == [slo, shi]
    put('FLitSrcLo', slo, 'f', 2, note='S6 Table: recorded interval of the source rate ratio, lower end', src=psrc + '.volumetric_source.interval[0]')
    put('FLitSrcHi', shi, 'f', 2, note='S6 Table: same, upper end', src=psrc + '.volumetric_source.interval[1]')
    pooled = {run: next(c for c in lit[run]['checks'] if c['key'] == 'rate_prescribed_pooled') for run, _ in runs}
    lo_pool = [pred[run]['intervals']['rate_over_conventional_x']['prescribed_profiles']['interval'][0] for run, _ in runs]
    for run, _ in runs:
        assert abs(pooled[run]['archived_interval'][0] - pred[run]['intervals']['rate_over_conventional_x']['prescribed_profiles']['interval'][0]) < 1e-12
    put('FLitPoolLo', min(lo_pool), 'f', 2, note='S6 Table: lower end of the pooled envelope, smallest over the three records (own uniform members minus the allowance)', src='predictions_<run>.json:intervals.rate_over_conventional_x.prescribed_profiles.interval[0]')
    put('FLitPoolHi', max(lo_pool), 'f', 2, note='S6 Table: lower end of the pooled envelope, largest over the three records', src='predictions_<run>.json:intervals.rate_over_conventional_x.prescribed_profiles.interval[0]')
    LABEL = {
        'rate_prescribed_pooled': r'Streamwise $R$ of every prescribed profile between $R$ of its own uniform member and \nTbThreeFootOwnUpper, within \nTbThreeFootOwnWithin: on the envelope pooled over the profiles (lower end \nSuFLitPoolLo--\nSuFLitPoolHi)',
        'rate_prescribed_per_case': r'The same, case by case',
        'rate_heated_wall': r'Heated wall, $kh<\nCsKhHalf$: $R$ between that of its uniform member and the largest value at $kh=\nCsKhHalf$--\nReWallAboveKhMax, within \nTbThreeFootOwnWithin{} (\nSuFLitWallLo--\nSuFLitWallHi)',
        'rate_source': r'Volumetric source with a free mean: $R$ as for the prescribed profiles, within \nTbThreeFootOwnWithin{} (\nSuFLitSrcLo--\nSuFLitSrcHi)',
        'collapse_rate_over_conventional_x': r'Within $\pm$\nSeTolRate{} of $Re_\tau=\nDsReLow$ at the same $k^+$: streamwise $R$',
        'collapse_rate_over_conventional_y': r'The same, wall-normal $R$ ($\pm$\nSeTolRate)',
        'collapse_gain_x': r'The same, gain ($\pm$\nSeTolGain)',
        'collapse_lag_x': r'The same, lag behind the drive ($\pm$\nSeTolLag$^\circ$)',
        'rebuilt_kh_ge_1': r'Error of the rebuilt flux using the measured drive and $r_0$ in \nTbThreeRafRecErr, $kh\ge\nCsKhOne$',
        'rebuilt_kh_lt_1': r'The same in \nTbThreeRahRecErr, $kh<\nCsKhOne$',
        'wall_flux_rel_conv': r'Relaxation, rate profiles $r_0(y)$ (coupled): wall heat flux within \nTxWallTolPct\% and $\nTxWallTolDeg^\circ$',
        'wall_flux_lam_departs': r'Without turbulent flux the wall heat flux departs further from the DNS as the wave lengthens',
        'closures_smallest_of_five': r'That closure has the smallest error of the five, both fluxes, $kh\ge\nCsKhQuarter$',
        'closures_alg_factor_two': r'Without advection its error at least doubles, $kh\ge\nCsKhOne$',
        'closures_interval': r'Its error lies between its error on the uniform member and \nTxIntervalTop',
        'rebuilt_trend': r'The error of the rebuilt flux grows as the wave lengthens (not among the recorded checks)',
        'rebuilt_second_clause': r'It exceeds the departure of the rate from $r_0$ by no more than the error at $kh=\nCsKhHalf$; no measure of that departure is named (not scored)',
    }
    present = {c['key'] for run, _ in runs for c in lit[run]['checks']}
    assert present <= set(LABEL), present - set(LABEL)
    keys = [k for k in LABEL if k in present]       # the order of LABEL
    body = ''
    for i, key in enumerate(keys):
        r = letters(i)
        cells = [LABEL[key]]
        for j, (run, f) in enumerate(runs):
            c = next((x for x in lit[run]['checks'] if x['key'] == key), None)
            tag = ['A', 'B', 'C'][j]
            if c is None:
                cells.append('--'); continue
            src = f'{f}:checks[{key}]'
            if c['held'] is None:
                cells.append('not scored'); continue
            if key == 'rebuilt_trend':                  # misses are counted over pairs of adjacent waves, n over families
                cells.append('held' if c['held'] else 'failed'); continue
            if c['held']:
                cells.append(C.cell(f'FLit{r}{tag}', Cell(f'held ({SLOT})', (c['n'], 'str')), note=f'S6 Table: {run}, {key}: eligible rows', sources=[src]))
            else:
                cells.append(C.cell(f'FLit{r}{tag}', Cell(f'failed ({SLOT}/{SLOT})', (len(c['misses']), 'str'), (c['n'], 'str')),
                                    note=f'S6 Table: {run}, {key}: rows outside / eligible rows', sources=[src]))
        body += row(cells)
    for j, (run, f) in enumerate(runs):
        tag = ['A', 'B', 'C'][j]
        put(f'FLitMet{tag}', lit[run]['archived_met'], 'str', note=f'S6: {run}, recorded checks met (as scored by prediction_scores.py)', src=f'{f}:archived_met')
        put(f'FLitN{tag}', lit[run]['archived_n'], 'str', note=f'S6: {run}, recorded checks', src=f'{f}:archived_n')
    # the heated-wall collapse misses of the streamwise R at 395 on each average (main text Sec. IV C and Fig. 6(a))
    for j, (run, f) in enumerate(runs[1:]):
        c = next(x for x in lit[run]['checks'] if x['key'] == 'collapse_rate_over_conventional_x')
        khs = sorted(float(m[0].rsplit('_k', 1)[1].replace('p', '.')) for m in c['misses'])
        put('FLitCollapseKh' + 'AB'[j], khs, 'and_list', note=f'S6: {run}, kh of the heated-wall cases outside the collapse tolerance of the streamwise rate ratio', src=f'{f}:checks[collapse_rate_over_conventional_x].misses')
    # which rows outside changed between the first half and all blocks of the run at 395, compared by statement, case
    # and component (the identity of a miss is its text fields, and for the trend its family and pair of
    # wavenumbers), not by the totals alone
    def ident(key, m):
        return tuple(m[:3]) if key == 'rebuilt_trend' else tuple(x for x in m if isinstance(x, str))
    first, full = lit['re_tau_395_blocks_1_16'], lit['re_tau_395']
    added, removed = {}, {}
    for c in full['checks']:
        c0 = next(x for x in first['checks'] if x['key'] == c['key'])
        a = {ident(c['key'], m): m for m in c['misses']}; b = {ident(c['key'], m): m for m in c0['misses']}
        if set(a) - set(b):
            added[c['key']] = [a[i] for i in sorted(set(a) - set(b))]
        if set(b) - set(a):
            removed[c['key']] = [b[i] for i in sorted(set(b) - set(a))]
    # what S6 prints: no row outside on the first half is inside on all blocks; all blocks add exactly one row to each of
    # three statements, the heated-wall collapse at kh = 4 (FLitCollapseKh*), and two streamwise rows of m = 1 for the
    # closure with the conventional rate profiles (smallest error of five; error interval); every other row is the same
    assert not removed, removed
    assert sorted(added) == ['closures_interval', 'closures_smallest_of_five', 'collapse_rate_over_conventional_x'], added
    assert all(len(v) == 1 for v in added.values()), added
    lsrc = 'prediction_statements_re_tau_395.json:checks[{}].misses minus prediction_statements_re_tau_395_blocks_1_16.json:checks[{}].misses'
    rk = added['closures_smallest_of_five'][0]          # (case, component, closer closure, its error... see the scorer)
    assert rk[0] == 'dev1_k0p5' and rk[1] == 'x' and rk[2] == 'REL-CONST', rk
    put('FLitAddRankKh', float(rk[0].rsplit('_k', 1)[1].replace('p', '.')), 'g', note='S6: kh of the streamwise row of m = 1 added on all blocks to the misses of the smallest-of-five statement', src=lsrc.format('closures_smallest_of_five', 'closures_smallest_of_five'))
    put('FLitAddRankErr', rk[3], 'f', 3, note='S6: its error with the conventional rate profiles (all blocks)', src='prediction_statements_re_tau_395.json:checks[closures_smallest_of_five].misses[dev1_k0p5,x][3]')
    put('FLitAddRankBest', rk[4], 'f', 3, note='S6: the smaller error of the closure with two rate constants (REL-CONST) on the same row', src='prediction_statements_re_tau_395.json:checks[closures_smallest_of_five].misses[dev1_k0p5,x][4]')
    iv_ = added['closures_interval'][0]                 # (case, component, error, error on the uniform member, side, margin)
    assert iv_[0] == 'dev1_k1' and iv_[1] == 'x' and iv_[4] == 'above', iv_
    put('FLitAddIntKh', float(iv_[0].rsplit('_k', 1)[1].replace('p', '.')), 'g', note='S6: kh of the streamwise row of m = 1 added on all blocks to the misses of the error-interval statement', src=lsrc.format('closures_interval', 'closures_interval'))
    put('FLitAddIntErr', iv_[2], 'f', 3, note='S6: its error with the conventional rate profiles, above the top of the recorded interval (all blocks)', src='prediction_statements_re_tau_395.json:checks[closures_interval].misses[dev1_k1,x][2]')
    rb = {ident('rebuilt_kh_ge_1', m) for m in next(x for x in full['checks'] if x['key'] == 'rebuilt_kh_ge_1')['misses']}
    put('FLitSameRebuiltN', len(rb), 'str', note='S6: number of cases outside the recorded bound of the rebuilt error, the same on the first half and on all blocks', src='prediction_statements_re_tau_395*.json:checks[rebuilt_kh_ge_1].misses')
    WINDOW_DIFF.update(added={k: [list(map(str, m[:2])) for m in v] for k, v in added.items()}, removed=removed,
                       same_rebuilt=sorted(map(list, rb)))
    head = (r'\begin{tabular}{@{}p{0.62\textwidth}ccc@{}}' '\n' r'\hline\hline' '\n'
            r' & $Re_\tau=\nDsReLow$ & \multicolumn{2}{c@{}}{$Re_\tau=\nDsReHigh$} \\' '\n'
            r'Recorded statement & & first half & all blocks \\' '\n'
            r'\hline' '\n')
    frag('supp_s6_statements', head, body + r'\hline' '\n'
         + row([r'Recorded checks met', r'\nSuFLitMetA/\nSuFLitNA', r'\nSuFLitMetB/\nSuFLitNB', r'\nSuFLitMetC/\nSuFLitNC'])
         + r'\hline\hline' '\n' r'\end{tabular}' '\n')


# =================================================================================================================
# S7  time scales of the relaxation coefficient; twelve targets
# =================================================================================================================
def s7():
    lg = load('removal_time_scales.json')
    s = lg['summary']['heldout']['P']
    body = ''
    for i, case in enumerate(PROFILES):
        r = letters(i)
        cells = [mlabel(case)]
        for model, tag in (('fixed', 'Mech'), ('mixed', 'Mix'), ('thermal', 'Therm')):
            v = s[case][f'relL2_{model}']   # [min, median, max] over R2-R6
            cells.append(put(f'GTime{tag}{r}', v[1], 'f', 2, note=f'S7 Table: {case}, removal error with the {model} time scale (median R2-R6, pressure-force form)',
                             src=f'removal_time_scales.json:summary.heldout.P.{case}.relL2_{model}[1]'))
        body += row(cells)
    cells = ['uniform members']
    for model, tag in (('fixed', 'Mech'), ('mixed', 'Mix'), ('thermal', 'Therm')):
        v = [s[c][f'relL2_{model}'][1] for c in UNIFORM]
        cells.append(C.cell(f'GTimeUni{tag}', Cell(f'{SLOT}--{SLOT}', (min(v), 'f', 2), (max(v), 'f', 2)),
                            note=f'S7 Table: uniform members, removal error with the {model} time scale, range of the medians',
                            sources=[f'removal_time_scales.json:summary.heldout.P.ref*.relL2_{model}[1]']))
    body += r'\hline' '\n' + row(cells)
    head = (r'\begin{tabular}{@{}lccc@{}}' '\n' r'\hline\hline' '\n'
            r'Case & Mechanical & Mixed & Thermal \\' '\n' r'\hline' '\n')
    frag('supp_s7_timescales', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')
    # the heated wall under the split and sum fits of Sec. V C (calibration_identifiability.json: calibration on the
    # uniform scalars of R1, medians over R2-R6 at kh = 2): the ranking of the prescribed profiles reverses
    calib = load('calibration_identifiability.json')['kh2']
    for fit, ftag in (('SPLIT', 'Split'), ('SUM', 'Sum')):
        for q, qtag in (('removal', 'Removal'), ('flux', 'Flux')):
            put(f'GWall{ftag}{qtag}', calib[f'wall_dev|x|U|{fit}'][q]['median'], 'f', 3,
                note=f'S7: heated wall, kh = 2, {fit.lower()} fit on the uniform scalars of R1: {q} error (median R2-R6)', src=f'calibration_identifiability.json:kh2.wall_dev|x|U|{fit}.{q}.median')
    assert calib['wall_dev|x|U|SPLIT']['removal']['median'] > calib['wall_dev|x|U|SUM']['removal']['median']
    assert calib['wall_dev|x|U|SPLIT']['flux']['median'] > calib['wall_dev|x|U|SUM']['flux']['median']
    prof = [f'dev{m}' for m in range(1, 9)]
    assert all(calib[f'{c}|x|U|SPLIT']['removal']['median'] < calib[f'{c}|x|U|SUM']['removal']['median'] for c in prof)

    pred_table = load('rate_laws_and_prediction.json')['prediction']['table']
    tg = load('prediction_baselines.json')['targets']
    db = load('databases_cache.npz')
    order = ['K180', 'K395', 'K640', 'K1020', 'H500', 'H1000', 'H2000', 'H5000', 'R550', 'R1000', 'R2000', 'R4000']
    assert set(order) == set(tg)

    def supplier(t, key):
        """'own', or the friction Reynolds number of the Lee & Moser (2015) channel whose data the target is given."""
        label = str(db[f'{t}__{key}'])
        if label.startswith('own'):
            return 'own', None
        tag = label.rsplit(' ', 1)[1]
        assert label == f'Lee & Moser (2015) {tag}', label
        return 'LM', float(db[f'LMB{tag}__re'])
    own_b = [t for t in order if supplier(t, 'budget_source')[0] == 'own']
    own_e = [t for t in order if supplier(t, 'eps_source')[0] == 'own']
    assert own_b == ['K180', 'K395', 'K640'] and own_e == ['K180', 'K395', 'K640', 'K1020']
    put('GTgOwnBudgets', len(own_b), 'str', note='S7: number of targets with their own budgets of <uu> and -<uv>', src='databases_cache.npz:*__budget_source')
    put('GTgOwnEps', len(own_e), 'str', note='S7: number of targets with their own dissipation rate', src='databases_cache.npz:*__eps_source')
    put('GTgLmBudgets', len(order) - len(own_b), 'str', note='S7: number of targets given the budgets of Lee & Moser (2015)', src='databases_cache.npz:*__budget_source')
    body = ''
    for i, t in enumerate(order):
        r = letters(i)
        src = 'rate_laws_and_prediction.json:prediction.table'
        inputs = []
        for key, ktag in (('budget_source', 'B'), ('eps_source', 'E')):
            who, re_lm = supplier(t, key)
            inputs.append('own' if who == 'own' else put(f'GTgIn{ktag}{r}', re_lm, 'f', 0, note=f'S7 Table: target {t}, {key}: Re_tau of the Lee & Moser (2015) data used', src=f'databases_cache.npz:{t}__{key}; LMB*__re'))
        cells = [{'K': 'Kawamura', 'H': 'Hoyas group', 'R': 'Sapienza'}[t[0]],
                 put(f'GTgRe{r}', tg[t]['re'], 'f', 0, note=f'S7 Table: Re_tau of target {t}', src=f'prediction_baselines.json:targets.{t}.re'),
                 '/'.join(inputs),
                 put(f'GTgNu{r}', pred_table[f'{t}|present180|CONST']['nusselt_dns'], 'f', 1, note=f'S7: Nusselt number of target {t} (DNS)', src=src + f'.{t}|present180|CONST.nusselt_dns')]
        for form, tag in (('CONST', 'Const'), ('SHEAR', 'Prof'), ('BUDGET', 'Budget'), ('PRT', 'Grad')):
            k = f'{t}|PRT' if form == 'PRT' else f'{t}|present180|{form}'
            cells.append('$' + put(f'GTgPeak{tag}{r}', pct(pred_table[k]['qx_peak']), 'signed', 1, note=f'S7: target {t}, peak <u theta> error, form {form} (%)', src=f'{src}.{k}.qx_peak') + '$')

        for form, tag in (('CONST', 'Const'), ('SHEAR', 'Prof'), ('BUDGET', 'Budget')):
            k = f'{t}|present180|{form}'
            cells.append(put(f'GTgInner{tag}{r}', pct(pred_table[k]['qx_inner']), 'f', 1, note=f'S7: target {t}, <u theta> profile error over 5 <= y+ <= 100, form {form} (%)', src=f'{src}.{k}.qx_inner'))
        for form, tag in (('CONST', 'Const'), ('PRT', 'Prt')):
            k = f'{t}|PRT' if form == 'PRT' else f'{t}|present180|{form}'
            cells.append('$' + put(f'GTgNuErr{tag}{r}', pct(pred_table[k]['nusselt_error']), 'signed', 1, note=f'S7: target {t}, Nusselt error, form {form} (%)', src=f'{src}.{k}.nusselt_error') + '$')
        body += row(cells)
    head = (r'\begin{tabular}{@{}lcccccccccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & & & & \multicolumn{4}{c}{Peak $\langle u\theta\rangle$ error (\%)} & \multicolumn{3}{c}{Profile error (\%)} & \multicolumn{2}{c}{$Nu$ error (\%)} \\' '\n'
            r'Database & $Re_\tau$ & Inputs & $Nu$ & Constants & Profiles & Budgets & Gradient & Constants & Profiles & Budgets & Constants & $Pr_t$ \\' '\n'
            r'\hline' '\n')
    frag('supp_s7_targets', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')


# =================================================================================================================
# S8  strips by superposition
# =================================================================================================================
def s8():
    st = load('wall_heat_flux.json')['strip']
    # every closure but REL-ONE is calibrated on the uniform member of the heated wall in the dense wall set of R1
    # (src/wall_heat_flux.py: cal_one if cl == 'REL-ONE' else cal_pair); S8 says so
    names = [('REL', 'relaxation, rates of the uniform member'), ('REL-ONE', 'relaxation, rate profiles $r_0(y)$'), ('ALG', 'relaxation without advection'),
             ('EDD', 'eddy diffusivity, calibrated'), ('EDD-PRT', r'eddy diffusivity, $Pr_t=\nCsPrtConst$'), ('LAM', 'mean velocity, no turbulent flux')]
    body = ''
    for i, (key, label) in enumerate(names):
        r = letters(i)
        cells = [label]
        for strip, tag in (('gaussian', 'G'), ('raised_cosine', 'C')):
            d = st[strip]['closures'][key]; src = f'wall_heat_flux.json:strip.{strip}.closures.{key}'
            cells += [put(f'HStrip{tag}Err{r}', pct(d['error']), 'f', 2, note=f'S8 Table: {strip}, {key}, relative norm error of q_w(x) (%)', src=src + '.error'),
                      '$' + put(f'HStrip{tag}Peak{r}', pct(d['peak']), 'signed', 2, note=f'S8: {strip}, {key}, peak error (%)', src=src + '.peak') + '$',
                      '$' + put(f'HStrip{tag}Shift{r}', d['peak_shift_plus'], 'signed', 1, note=f'S8: {strip}, {key}, peak shift (wall units)', src=src + '.peak_shift_plus') + '$']
        body += row(cells)
    for tag, keys, what in (('Rel', ('REL', 'REL-ONE'), 'relaxation'), ('Alg', ('ALG',), 'without advection'),
                            ('Edd', ('EDD', 'EDD-PRT'), 'the two eddy diffusivities'), ('Lam', ('LAM',), 'no turbulent flux')):
        v = [pct(st[sname]['closures'][k]['error']) for sname in ('gaussian', 'raised_cosine') for k in keys]
        put(f'TxStrip{tag}Min', min(v), 'f', 1, note=f'S8 text: relative norm error of q_w(x), {what}, both strips, smallest (%)', src='wall_heat_flux.json:strip.*.closures')
        put(f'TxStrip{tag}Max', max(v), 'f', 1, note=f'S8 text: same, largest (%)', src='wall_heat_flux.json:strip.*.closures')
    cp = load('wall_heat_flux.json')['coupled']
    for key, tag, what in (('sigma_pair', 'Pair', "the uniform member of the heated wall in the dense wall set of R1"),
                           ('sigma_one', 'One', 'the uniform-heat-flux scalar of R1')):
        put(f'HSigma{tag}X', cp[key][0], 'f', 3, note=f'S8: sigma_x of the calibration on {what} (coupled closures, strips)', src=f'wall_heat_flux.json:coupled.{key}[0]')
        put(f'HSigma{tag}Y', cp[key][1], 'f', 3, note=f'S8: sigma_y of the same calibration', src=f'wall_heat_flux.json:coupled.{key}[1]')
    for strip, tag in (('gaussian', 'G'), ('raised_cosine', 'C')):
        src = f'wall_heat_flux.json:strip.{strip}'
        put(f'HStrip{tag}Repr', pct(st[strip]['wall_temperature_representation_error']), 'f', 2, note=f'S8: {strip}, wall temperature represented by twelve harmonics, error (% of the peak)', src=src + '.wall_temperature_representation_error')
        put(f'HStrip{tag}Last', pct(st[strip]['last_harmonic_effect']), 'f', 2, note=f'S8: {strip}, change of the DNS wall heat flux when the twelfth harmonic is dropped (%)', src=src + '.last_harmonic_effect')
        put(f'HStrip{tag}PeakPos', -st[strip]['peak_position_dns_plus'], 'f', 0, note=f'S8: {strip}, DNS peak upstream of the strip centre (wall units)', src=src + '.peak_position_dns_plus')
    head = (r'\begin{tabular}{@{}p{113pt}cccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & \multicolumn{3}{c}{Gaussian strip} & \multicolumn{3}{c}{Raised-cosine strip} \\' '\n'
            r'Closure & Error & Peak & Shift & Error & Peak & Shift \\' '\n' r'\hline' '\n')
    frag('supp_s8_strip', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')


# =================================================================================================================

# =================================================================================================================
def s1_verification():
    """The verification table of S1 and the numbers of its paragraph, from results/solver_verification.json
    (src/solver_verification.py, which reads only the records of data/verification/)."""
    v = load('solver_verification.json')
    src = 'solver_verification.json'
    rows = [('dns_channel_response', 'operators, velocity step'), ('multiscalar', 'scalar solver'),
            ('pressure_split', 'pressure split'), ('controlled_step_double', 'production step, double'),
            ('controlled_step_single', 'production step, single')]
    assert [s_ for s_, _ in rows] == list(v['suites']), list(v['suites'])
    cols = (('production|CPU', 'Prod'), ('export|CPU', 'Repo'), ('production|GPU', 'Gpu'))
    body = ''
    for i, (suite, label) in enumerate(rows):
        r = letters(i)
        cnt = v['operator_checks']['counts'][suite]
        cells = [label, put(f'AVerChecks{r}', v['suites'][suite]['checks'], 'str', note=f'S1 Table: checks of the suite {suite}', src=f'{src}:suites.{suite}.checks')]
        for key, tag in cols:
            hit = [(k, c) for k, c in cnt.items() if k.startswith(key + '|')]
            assert len(hit) <= 1, hit
            if not hit:
                cells.append('--'); continue
            k, c = hit[0]
            assert c['passed'] == c['total'] == v['suites'][suite]['checks'], (suite, k, c)
            cells.append(put(f'AVer{tag}{r}', c['passed'], 'str', note=f'S1 Table: suite {suite}, {k}: checks passed (of {c["total"]})', src=f'{src}:operator_checks.counts.{suite}.{k}.passed'))
        body += row(cells)
    head = (r'\begin{tabular}{@{}lcccc@{}}' '\n' r'\hline\hline' '\n'
            r' & & \multicolumn{3}{c}{Checks passed} \\' '\n'
            r' & & production & repository & production \\' '\n'
            r'Suite & Checks & CPU & CPU & GPU \\' '\n' r'\hline' '\n')
    frag('supp_s1_verification', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')
    p = v['operator_checks']['parsed']
    wall = p['dns_channel_response|centre_lap truncation in the wall-adjacent row is first order, and is reported']
    sol = p['dns_channel_response|centre_lap SOLUTION order >= 1.9 (supraconvergence)']
    trunc = p['dns_channel_response|centre_lap interior truncation order >= 1.9']
    assert wall['passed'] and sol['passed'] and trunc['passed'] and wall['interior'] == trunc['error_coarse']
    put('TxVerWallRowPct', pct(wall['wall_row']), 'f', 1, note='S1 text: relative truncation error of the cell-centre second-derivative operator in the row next to the wall (%)',
        src=f'{src}:operator_checks.parsed.dns_channel_response|centre_lap truncation in the wall-adjacent row is first order, and is reported.wall_row')
    put('TxVerInteriorPct', pct(wall['interior']), 'f', 3, note='S1 text: the same in the interior, on the same grid (%)',
        src=f'{src}:operator_checks.parsed.dns_channel_response|centre_lap truncation in the wall-adjacent row is first order, and is reported.interior')
    put('TxVerSolOrder', sol['order'], 'f', 2, note='S1 text: observed order of the solution error of the cell-centre second-derivative operator (not the Neumann Laplacian of the pressure split)',
        src=f'{src}:operator_checks.parsed.dns_channel_response|centre_lap SOLUTION order >= 1.9 (supraconvergence).order')
    put('TxVerTruncOrder', trunc['order'], 'f', 2, note='S1 text: observed order of its interior truncation error',
        src=f'{src}:operator_checks.parsed.dns_channel_response|centre_lap interior truncation order >= 1.9.order')
    put('TxVerReruns', len(v['operator_checks']['reruns']), 'str', note='S1 text: rows of the repository solver rerun after a fault of the test harness was fixed',
        src=f'{src}:operator_checks.reruns')
    assert all(x['solver'] == 'export' for x in v['operator_checks']['reruns'])
    campaign = v['production_sources_matched_runs']
    assert set(campaign) == {'small_box', 'wall_twelve_wavenumbers_fine_grid', 're_tau_395', 'long_waves'}
    assert all(all(checks.values()) for checks in campaign.values())


# =================================================================================================================

# =================================================================================================================
def s7_rcsens():
    """The sensitivity table of S7 and the numbers of its paragraph, from results/calibration_sensitivity.json
    (src/calibration_sensitivity.py: one variant at a time, design fixed before the run)."""
    d = load('calibration_sensitivity.json')
    src = 'calibration_sensitivity.json'
    V = d['variants']
    order = ['baseline', 'c_x over 5-20', 'c_x over 10-30', 'c_x over 5-40', 'c_y over 10-90', 'c_y over 30-90',
             'c_y over 20-60', 'sigma_x x 0.8', 'sigma_x x 1.2']
    assert list(V) == order, list(V)
    base = V['baseline']['constants']
    body = ''
    for i, name in enumerate(order):
        r = letters(i)
        x = V[name]; c = x['constants']; vs = f'{src}:variants.{name}'
        if name == 'baseline':
            label, value = 'as chosen', '--'
        elif name.startswith('c_x'):
            assert c['cy_interval'] == base['cy_interval'] and c['sigma_x_factor'] == 1.0
            label = C.cell(f'GRcLab{r}', Cell(f'$c_x$, {SLOT}--{SLOT}', (c['cx_interval'][0], 'g'), (c['cx_interval'][1], 'g')),
                           note=f'S7 Table: interval of c_x in y+, {name}', sources=[vs + '.constants.cx_interval'])
            value = put(f'GRcVal{r}', c['sweeps']['c_x'], 'f', 3, note=f'S7 Table: c_x, {name}', src=vs + '.constants.sweeps.c_x')
        elif name.startswith('c_y'):
            assert c['cx_interval'] == base['cx_interval'] and c['sigma_x_factor'] == 1.0
            label = C.cell(f'GRcLab{r}', Cell(f'$c_y$, {SLOT}--{SLOT}', (c['cy_interval'][0], 'g'), (c['cy_interval'][1], 'g')),
                           note=f'S7 Table: interval of c_y in y+, {name}', sources=[vs + '.constants.cy_interval'])
            value = put(f'GRcVal{r}', c['sweeps']['c_y'], 'f', 3, note=f'S7 Table: c_y, {name}', src=vs + '.constants.sweeps.c_y')
        else:
            assert c['cx_interval'] == base['cx_interval'] and c['cy_interval'] == base['cy_interval']
            label = C.cell(f'GRcLab{r}', Cell(f'$\\sigma_x\\times{SLOT}$', (c['sigma_x_factor'], 'g')),
                           note=f'S7 Table: factor on sigma_x, {name}', sources=[vs + '.constants.sigma_x_factor'])
            value = put(f'GRcVal{r}', c['sweeps']['sigma_x'], 'f', 3, note=f'S7 Table: sigma_x, {name}', src=vs + '.constants.sweeps.sigma_x')
        sw = x['wavelength_sweep']['short_wave_amplitude_x']
        t4 = [x['matched_cases'][k]['error_x'] for k in x['matched_cases']]
        pk = x['uniform_heating_targets']['qx_peak']; nu = x['uniform_heating_targets']['nusselt_error']
        cells = [label, value,
                 C.cell(f'GRcSw{r}', Cell(f'{SLOT}--{SLOT}', (sw['min'], 'f', 2), (sw['max'], 'f', 2)), note=f'S7 Table: {name}, streamwise band amplitude over DNS, short waves (lambda+ <= 1508.5), min and max', sources=[vs + '.wavelength_sweep.short_wave_amplitude_x']),
                 C.cell(f'GRcTab{r}', Cell(f'{SLOT}--{SLOT}', (min(t4), 'f', 2), (max(t4), 'f', 2)), note=f'S7 Table: {name}, streamwise profile error of the five cases of Table V, min and max', sources=[vs + '.matched_cases.*.error_x']),
                 C.cell(f'GRcPeak{r}', Cell(f'${SLOT}$, ${SLOT}$', (pct(pk['min']), 'signed', 1), (pct(pk['max']), 'signed', 1)), note=f'S7 Table: {name}, peak <u theta> error on the twelve targets, min and max (%)', sources=[vs + '.uniform_heating_targets.qx_peak']),
                 C.cell(f'GRcNu{r}', Cell(f'${SLOT}$, ${SLOT}$', (pct(nu['min']), 'signed', 1), (pct(nu['max']), 'signed', 1)), note=f'S7 Table: {name}, Nusselt error on the twelve targets, min and max (%)', sources=[vs + '.uniform_heating_targets.nusselt_error'])]
        body += row(cells) + (r'\hline' '\n' if name == 'baseline' else '')
    head = (r'\begin{tabular}{@{}lccccc@{}}' '\n' r'\hline\hline' '\n'
            r' & & Short & Table~\ref{M-tab:closures} & \multicolumn{2}{c}{\nSuTxRcTargets{} targets (\%)} \\' '\n'
            r'Variant & Value & waves & error & peak & $Nu$ \\' '\n' r'\hline' '\n')
    frag('supp_s7_rcsens', head, body + r'\hline\hline' '\n' r'\end{tabular}' '\n')
    # Use the reporting threshold on the unrounded signed maximum for each nonbaseline variant.
    var = [n for n in order if n != 'baseline']
    assert all(d['null_controls'][n]['passed'] for n in var if not n.startswith('c_y'))
    assert d['baseline_identity']['sweeps_exact']['passed'] and d['baseline_identity']['targets_direct_exact']['passed']
    sw_all = [V[n]['wavelength_sweep']['short_wave_amplitude_x'][e] for n in var for e in ('min', 'max')]
    put('TxRcSwMin', min(sw_all), 'f', 2, note='S7 text: smallest short-wave amplitude ratio over the eight variants', src=f'{src}:variants.*.wavelength_sweep.short_wave_amplitude_x.min')
    put('TxRcSwMax', max(sw_all), 'f', 2, note='S7 text: largest short-wave amplitude ratio over the eight variants', src=f'{src}:variants.*.wavelength_sweep.short_wave_amplitude_x.max')
    threshold = 0.07
    above = [n for n in var if V[n]['uniform_heating_targets']['qx_peak']['max'] > threshold]
    assert above == ['c_x over 10-30', 'c_y over 30-90', 'sigma_x x 1.2'], above
    put('TxRcVariantN', len(var), 'str', note='nonbaseline calibration variants', src=f'{src}:variants')
    put('TxRcTargets', len(d['per_case']['targets']['baseline']), 'str', note='uniformly heated targets', src=f'{src}:per_case.targets.baseline')
    put('TxRcPeakThreshold', pct(threshold), 'f', 1, note='specified reporting threshold for the largest signed peak error (%)',
        src='src/tables/supplement_tables.py:s7_rcsens.threshold')
    put('TxRcPeakAboveN', len(above), 'str', note='nonbaseline variants whose largest signed peak error exceeds 0.07 before rounding',
        src=f'{src}:variants.*.uniform_heating_targets.qx_peak.max')
    nu_c = [V[n]['uniform_heating_targets']['nusselt_error'][e] for n in var if n.startswith('c_y') for e in ('min', 'max')]
    put('TxRcNuMin', pct(min(nu_c)), 'signed', 1, note='S7 text: smallest Nusselt error over the variants of c_y (%)', src=f'{src}:variants.c_y*.uniform_heating_targets.nusselt_error.min')
    put('TxRcNuMax', pct(max(nu_c)), 'signed', 1, note='S7 text: largest Nusselt error over the variants of c_y (%)', src=f'{src}:variants.c_y*.uniform_heating_targets.nusselt_error.max')

    shift = max(abs(V[n]['uniform_heating_targets']['nusselt_error']['largest_change']) for n in var if n.startswith('c_y'))
    put('TxRcNuShift', pct(shift), 'f', 1, note='S7 text: largest change of one target\'s Nusselt error from its value with the chosen intervals, over the variants of c_y (percentage points)', src=f'{src}:variants.c_y*.uniform_heating_targets.nusselt_error.largest_change')
    sig = [n for n in var if n.startswith('sigma')]
    put('TxRcSigmaPct', pct(abs(V[sig[0]]['constants']['sigma_x_factor'] - 1.0)), 'f', 0, note='S7 text: sigma_x lowered and raised by this per cent', src=f'{src}:variants.sigma_x*.constants.sigma_x_factor')
    assert abs(V[sig[0]]['constants']['sigma_x_factor'] - 1.0) == abs(V[sig[1]]['constants']['sigma_x_factor'] - 1.0)


def main():
    for f in (s1, s2, s3, s4, s5, s6, s7, s8, s1_verification, s7_rcsens):
        f()
    TEX.mkdir(parents=True, exist_ok=True)
    for name, text in FRAGMENTS.items():
        (TEX / f'{name}.tex').write_text(text)
    payload = dict(producer='src/tables/supplement_tables.py', producer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   inputs=READ, fragments=sorted(FRAGMENTS), n_cells=len(C.cells), s6_window_difference=WINDOW_DIFF, cells=C.cells)
    OUT_JSON.write_text(json.dumps(payload, indent=1, ensure_ascii=False) + '\n')
    print(f'wrote {OUT_JSON} ({len(C.cells)} cells) and {len(FRAGMENTS)} fragments in {TEX}')


if __name__ == '__main__':
    main()
