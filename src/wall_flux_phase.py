"""Wall heat flux of the periodically heated wall in every run that Figure 8 draws: the DNS value with the block
resampling of its own run, both solutions without turbulent flux, and the coupled closures, joined on run, grid, kh
and closure in one sign convention.

DNS wall heat flux (`wall_heat_flux.wall_flux`): H = -alpha dT/dy at the lower wall, complex amplitude of exp(ikx)
per unit wall-temperature amplitude, from the first cell, q_w = -alpha (T_1 - 1)/(y_1 + 1).

Uncertainty of the DNS phase: the equal-duration blocks of the run are resampled with replacement, with the same
weights for every wave of the run (`channel_moments.block_weights`, generator seed 20261123 as in
`channel_moments.bootstrap`); for each resample the complex wall flux is recomputed from the block means of the
wall-adjacent temperature and its phase taken; the half-width is half the 2.5-97.5 percentile span. 200 resamples,
as in wall_heat_flux.py; the first 60 of the same sequence are also reported (the number of resamples of
prediction_scores.py). For wall_twelve_wavenumbers the 200-resample values reproduce
transfer_function.phase_bootstrap of results/wall_heat_flux.json exactly.

Convention of every comparison below: model over DNS for the amplitude (|H_model|/|H_DNS|) and model minus DNS for
the phase (arg H_model/H_DNS, degrees; positive: the model's wall heat flux leads the DNS). The transfer function of
wall_heat_flux.py stores DNS over the conduction solutions (over_leveque, over_laminar); these are inverted here.
The scores of the recorded predictions already store model over DNS (prediction_scores_<run>.json:
cases.wall_dev_*.wall.<model>). The two conduction solutions: 'SHEAR' the conduction solution in a linear shear
(Leveque; Lighthill 1950), amplitude alpha (-Ai'(0)/Ai(0)) (k Re_tau/alpha)^(1/3), phase +30 deg; 'LAM' the
mean-temperature equation with the DNS mean velocity of the same run and no turbulent flux
(`wall_heat_flux.Coupled.solve` with 'LAM'). Coupled closures: the coupled test of wall_heat_flux.py (production
grid, continuation of R1; REL, REL-ONE, ALG, EDD, EDD-PRT) and those of the scores of the recorded predictions
(REL-CONV, REL-CONST, ALG, EDD-PRT), with the coupled error of the interior streamwise and
wall-normal flux over 5 <= y+ <= 60.

Runs: wall_twelve_wavenumbers (grid 192 x 216 x 160, continuation of R1, 16 blocks), wall_twelve_wavenumbers_fine_grid
(grid 256 x 288 x 192, the same continuation, 6 blocks), wavenumber_sweep (continuation of R6), long_waves
(continuation of R1, long waves), re_tau_395_blocks_1_16 (Re_tau = 395, blocks 1-16), re_tau_395 (Re_tau = 395,
blocks 1-32, the full 72 h/u_tau), small_box (box of half the size), and the six realizations R1-R6 with R7 (double
precision) at kh = 2.
Output: results/wall_flux_phase.{json,md}.
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import channel_moments as C  # noqa: E402
from wall_heat_flux import Coupled, leveque  # noqa: E402

SEED = 20261123
DRAWS = 200
FIRST = 60
RUNS = (('wall_twelve_wavenumbers', 180, 'production grid, continuation of R1'),
        ('wall_twelve_wavenumbers_fine_grid', 180, 'refined grid, continuation of R1'),
        ('wavenumber_sweep', 180, 'production grid, continuation of R6'),
        ('long_waves', 180, 'production grid, continuation of R1, long waves'),
        ('re_tau_395_blocks_1_16', 395, 'Re_tau = 395, blocks 1-16'),
        ('re_tau_395', 395, 'Re_tau = 395, blocks 1-32 (the full 72 h/u_tau sample)'),
        ('small_box', 180, 'box of half the production size'))
WALL_LABELS = {'REL': 'REL', 'REL-ONE': 'REL-ONE', 'ALG': 'ALG', 'EDD': 'EDD', 'EDD-PRT': 'EDD-PRT', 'LAM': 'LAM'}
B_LABELS = ('REL-CONV', 'REL-CONST', 'ALG', 'EDD-PRT', 'LAM')


def walls_of(run):
    return sorted([n for n, k in run.k.items() if n.startswith('wall') and k != 0], key=lambda n: run.k[n])


def flux_from_first_cell(run, T_cell):
    return -run.alpha * (T_cell - 1.0) / (run.y[0] + 1.0)


def dns_and_bootstrap(run, names):
    H = {n: complex(flux_from_first_cell(run, run.data[f'mean__{n}__theta'][0])) for n in names}
    blocks = {n: run.data[f'block__{n}__theta'][:, 0] for n in names}
    rng = np.random.default_rng(SEED)
    phases = {n: [] for n in names}; amps = {n: [] for n in names}
    for _ in range(DRAWS):
        w = C.block_weights(run, rng)
        for n in names:
            h = flux_from_first_cell(run, np.tensordot(w, blocks[n], axes=(0, 0)))
            phases[n].append(float(np.angle(h) * C.DEG)); amps[n].append(float(abs(h)))
    out = {}
    for n in names:
        p, a = np.array(phases[n]), np.array(amps[n])
        half = lambda v: float(0.5 * np.diff(np.nanpercentile(v, [2.5, 97.5]))[0])
        out[n] = dict(H=H[n], phase=float(np.angle(H[n]) * C.DEG), amplitude=float(abs(H[n])),
                      phase_half_width=half(p), phase_half_width_first_60=half(p[:FIRST]),
                      amplitude_half_width=half(a), amplitude_half_width_first_60=half(a[:FIRST]))
    return out


def conduction(run, names):
    """Both solutions without turbulent flux on the run's own grid and mean velocity."""
    cp = Coupled(run, {})
    cal = SimpleNamespace(S=None)
    out = {}
    for n in names:
        k = run.k[n]
        f = dict(k=k, U=run.data[f'mean__{n}__u'][0], R=None)
        T, _, _ = cp.solve(f, 'LAM', cal)
        out[n] = dict(LAM=complex(flux_from_first_cell(run, T[0])), SHEAR=complex(leveque(run, k) * np.exp(1j * np.pi / 6)))
    return out


def ratio(model, dns):
    r = model / dns
    return dict(amplitude_ratio=float(abs(r)), phase_difference=float(np.angle(r) * C.DEG))


def main():
    wall_record = json.loads((C.OUT / 'wall_heat_flux.json').read_text())
    b = {tag: json.loads((C.OUT / f'prediction_scores_{tag}.json').read_text())['cases'] for tag in ('long_waves', 're_tau_395_blocks_1_16', 're_tau_395')}
    short = json.loads((C.OUT / 'short_run_validation.json').read_text())
    runs, rows = {}, []
    for tag, re, label in RUNS:
        run = C.Run(C.RUNS / tag)
        names = walls_of(run)
        dns = dns_and_bootstrap(run, names)
        cond = conduction(run, names)
        runs[tag] = dict(Re_tau=run.re, description=label, blocks=run.nblock, draws=DRAWS, first=FIRST, seed=SEED,
                         grid=[run.metadata['grid'][a] for a in ('nx', 'ny', 'nz')], lx=float(run.metadata['grid']['lx']), waves={})
        for n in names:
            k = run.k[n]; d = dns[n]
            entry = dict(kh=k, k_plus=k / run.re, wavelength_plus=2 * np.pi / k * run.re, dns_phase=d['phase'], dns_amplitude=d['amplitude'],
                         dns_phase_half_width=d['phase_half_width'], dns_phase_half_width_first_60=d['phase_half_width_first_60'],
                         dns_amplitude_half_width=d['amplitude_half_width'], models={})
            for m in ('SHEAR', 'LAM'):
                entry['models'][m] = ratio(cond[n][m], d['H'])
            if tag == 'wall_twelve_wavenumbers':
                for lab in WALL_LABELS:
                    t = wall_record['coupled']['table'][f'{n}|{lab}']
                    entry['models'].setdefault(lab, {}).update(wall_heat_flux_amplitude_ratio=t['wall_flux_amplitude'], wall_heat_flux_phase_difference=t['wall_flux_phase'],
                                                               interior_error_x=t['flux_x'], interior_error_y=t['flux_y'], complex_error=t['wall_flux_error'])
                    if lab != 'LAM':
                        entry['models'][lab].update(amplitude_ratio=t['wall_flux_amplitude'], phase_difference=t['wall_flux_phase'])
                tf = next(r for r in wall_record['transfer_function'] if abs(r['kh'] - k) < 1e-12)
                entry['wall_heat_flux_check'] = dict(phase_bootstrap=tf['phase_bootstrap'], laminar_minus_dns=tf['laminar_phase'] - tf['phase'],
                                         over_laminar=tf['over_laminar'], over_leveque=tf['over_leveque'])
            if tag in b:
                wall = b[tag][n]['wall']
                for lab in B_LABELS + ('Leveque',):
                    key = 'SHEAR' if lab == 'Leveque' else lab
                    entry['models'].setdefault(key, {}).update(scores_amplitude_ratio=wall[lab]['amplitude_ratio'], scores_phase_difference=wall[lab]['phase_difference'])
                    if lab not in ('Leveque', 'LAM'):
                        entry['models'][key].update(amplitude_ratio=wall[lab]['amplitude_ratio'], phase_difference=wall[lab]['phase_difference'],
                                                    interior_error_x=b[tag][n][f'coupled|{lab}|error_x'], interior_error_y=b[tag][n][f'coupled|{lab}|error_y'])
                entry['models']['LAM']['interior_error_x'] = b[tag][n]['coupled|LAM|error_x']
            runs[tag]['waves'][n] = entry
            for m, v in entry['models'].items():
                if 'amplitude_ratio' in v:
                    rows.append(dict(run=tag, Re_tau=run.re, grid='refined' if tag == 'wall_twelve_wavenumbers_fine_grid' else ('half box' if tag == 'small_box' else 'production'),
                                     kh=k, wavelength_plus=entry['wavelength_plus'], model=m, amplitude_ratio=v['amplitude_ratio'],
                                     phase_difference=v['phase_difference'], interior_error_x=v.get('interior_error_x'),
                                     dns_phase_half_width=entry['dns_phase_half_width']))
    # realizations at kh = 2 (wall_heat_flux.py) and the grid change
    six = wall_record['kh2_realizations']
    ph = [s['phase'] for s in six if s['label'] in ('R1', 'R2', 'R3', 'R4', 'R5', 'R6')]
    fine = next(wv for wv in short['fine_grid']['wavenumbers'] if wv['name'] == 'wall_k4')
    kh2 = dict(realization_phases=six, range_R1_R6=max(ph) - min(ph), min_R1_R6=min(ph), max_R1_R6=max(ph),
               fine_minus_base=fine['phase_difference'], fine_minus_base_recomputed=runs['wall_twelve_wavenumbers_fine_grid']['waves']['wall_k4']['dns_phase'] - runs['wall_twelve_wavenumbers']['waves']['wall_k4']['dns_phase'])
    small = runs['small_box']['waves']['wall_dev_k2']['dns_phase']
    large = runs['wavenumber_sweep']['waves']['wall_dev_k2']['dns_phase'] if 'wall_dev_k2' in runs['wavenumber_sweep']['waves'] else None
    kh2.update(half_box_phase=small, half_box_minus_production_size_box=None if large is None else small - large,
               half_box_minus_max_R1_R6=small - max(ph), half_box_phase_half_width=runs['small_box']['waves']['wall_dev_k2']['dns_phase_half_width'])
    # paired comparisons quoted in the paper
    def pick(tag, n, m):
        return runs[tag]['waves'][n]['models'][m]
    paired = dict(
        re180_kh2=dict(LAM=pick('wall_twelve_wavenumbers', 'wall_k4', 'LAM')['phase_difference'], REL=pick('wall_twelve_wavenumbers', 'wall_k4', 'REL')['phase_difference'],
                       ALG=pick('wall_twelve_wavenumbers', 'wall_k4', 'ALG')['phase_difference'], dns_half_width=runs['wall_twelve_wavenumbers']['waves']['wall_k4']['dns_phase_half_width']),
        re180_kh6=dict(LAM=pick('wall_twelve_wavenumbers', 'wall_k12', 'LAM')['phase_difference'], REL=pick('wall_twelve_wavenumbers', 'wall_k12', 'REL')['phase_difference'],
                       ALG=pick('wall_twelve_wavenumbers', 'wall_k12', 'ALG')['phase_difference']),
        re395_kh13=dict(LAM=pick('re_tau_395_blocks_1_16', 'wall_dev_k13', 'LAM')['phase_difference'],
                        REL_CONST=pick('re_tau_395_blocks_1_16', 'wall_dev_k13', 'REL-CONST')['phase_difference']),
        re395_long_kh13=dict(LAM=pick('re_tau_395', 'wall_dev_k13', 'LAM')['phase_difference'],
                             REL_CONST=pick('re_tau_395', 'wall_dev_k13', 'REL-CONST')['phase_difference'],
                             dns_half_width=runs['re_tau_395']['waves']['wall_dev_k13']['dns_phase_half_width']))
    out = dict(definition=__doc__, runs=runs, rows=rows, kh2=kh2, paired=paired)
    C.dump(C.OUT / 'wall_flux_phase.json', out)
    L = ['# Wall heat flux of the heated wall by run: DNS phase uncertainty of each run, conduction solutions and coupled closures', '',
         'Model over DNS (amplitude) and model minus DNS (phase, degrees; positive: the model leads). DNS half-width: block bootstrap of the same run, '
         f'{DRAWS} resamples (first {FIRST} in brackets), seed {SEED}.', '']
    for tag, r in runs.items():
        L += [f"## {tag}: {r['description']}, Re_tau = {r['Re_tau']:.0f}, grid {r['grid']}, {r['blocks']} blocks", '',
              '| kh | wavelength+ | DNS phase | DNS half-width | linear shear: amp, phase | mean velocity, no turbulent flux: amp, phase | coupled closures: amp, phase (interior x error) |',
              '|---|---|---|---|---|---|---|']
        for n, e in r['waves'].items():
            cl = '; '.join(f"{m} {v['amplitude_ratio']:.4f}, {v['phase_difference']:+.3f}" + (f" ({v['interior_error_x']:.2f})" if v.get('interior_error_x') is not None else '')
                           for m, v in e['models'].items() if m not in ('SHEAR', 'LAM') and 'amplitude_ratio' in v)
            L.append(f"| {e['kh']} | {e['wavelength_plus']:.0f} | {e['dns_phase']:.3f} | {e['dns_phase_half_width']:.5f} ({e['dns_phase_half_width_first_60']:.5f}) | "
                     f"{e['models']['SHEAR']['amplitude_ratio']:.4f}, {e['models']['SHEAR']['phase_difference']:+.3f} | "
                     f"{e['models']['LAM']['amplitude_ratio']:.4f}, {e['models']['LAM']['phase_difference']:+.3f} | {cl} |")
        L.append('')
    L += [f"kh = 2: R1-R6 range of the DNS phase {kh2['range_R1_R6']:.5f} deg ({kh2['min_R1_R6']:.3f}-{kh2['max_R1_R6']:.3f}); refined minus production grid "
          f"{kh2['fine_minus_base']:+.5f} deg (recomputed {kh2['fine_minus_base_recomputed']:+.5f}); half-size box {kh2['half_box_phase']:.3f} deg, "
          f"{kh2['half_box_minus_production_size_box']:+.3f} from the production-size box of the same set (continuation of R6), "
          f"{kh2['half_box_minus_max_R1_R6']:+.3f} above the R1-R6 maximum, its own half-width {kh2['half_box_phase_half_width']:.3f}.", '',
          f"Paired at Re_tau = 180, kh = 2: no turbulent flux {paired['re180_kh2']['LAM']:+.4f}, relaxation {paired['re180_kh2']['REL']:+.4f}, "
          f"without advection {paired['re180_kh2']['ALG']:+.4f}; kh = 6: {paired['re180_kh6']['LAM']:+.3f}, {paired['re180_kh6']['REL']:+.3f}, "
          f"{paired['re180_kh6']['ALG']:+.3f}; Re_tau = 395, kh = 13: no turbulent flux {paired['re395_kh13']['LAM']:+.4f}, two rate constants "
          f"{paired['re395_kh13']['REL_CONST']:+.4f}."]
    text = '\n'.join(L) + '\n'
    (C.OUT / 'wall_flux_phase.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
