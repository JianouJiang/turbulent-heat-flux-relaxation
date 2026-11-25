"""Table I: the simulations and the scalars each carries.

Reads the run records <run>/result.json (and the cell heights of raw_moments.npz) of every run the paper uses and
writes
  results/tab1_simulations.json        one row per run, every printed value with its source key
  output/tables/tab1_simulations.tex   REVTeX table body (generated; do not edit)

Rows: the six independent realizations at Re_tau = 180 (R1-R6, realization_1 ... realization_6), the realization in
double precision (R7, realization_7_double), the continuations of R1 (the heated wall at twelve wavenumbers,
wall_twelve_wavenumbers; the long waves, long_waves; the refined grid, wall_twelve_wavenumbers_fine_grid), the
continuation of R6 (wavenumber_sweep), the half-size box (small_box) and the realization at Re_tau = 395
(re_tau_395, all 32 blocks, 72 h/u_tau; its first 16 blocks are the data set re_tau_395_blocks_1_16). The averaging
time is blocks x block_time in h/u_tau. Scalars are named for what they are: uniform members, prescribed profiles m
(a source term that holds the plane-mean temperature at sin(m pi (y + h)/2h)), the heated wall, the volumetric source
with a free mean, and the uniform-heat-flux scalar.

Every numeral of the fragment (Re_tau, the box in multiples of pi h, the grid, the start-up and averaging times and
the number of blocks, the profile numbers m and the wavenumbers kh of the modulated scalars) is printed as a macro
\\nTbOne...{} of numbers.tex: the value of each macro and its format are stored under "cells" of
tab1_simulations.json and written to numbers.tex by src/numbers/numbers_tables.py. The labels R1-R7 name
realizations.

Set-up of the simulations, from the same run records:
  - grid spacing in wall units of each distinct grid, from the grid of the solver (src/solver/channel_response.py,
    Grid.build: tanh stretching of the cell faces, Fourier collocation points L/N apart; reproduced by
    `cell_heights` below), checked against the cell heights hc stored by the run (raw_moments.npz):
    Delta x+ = Re_tau L_x/N_x, Delta z+ = Re_tau L_z/N_z (collocation spacing; the two-thirds rule removes the upper
    third of the wavenumbers), Delta y+ of the wall cell and of the centre cell; each distinct grid is marked in the
    Grid column by a letter whose values the caption prints;
  - start-up: the development of the velocity (new realizations only) and then of the scalars before averaging, in
    h/u_tau: config.velocity_time and config.scalar_time where the run stored them, otherwise the number of monitor
    records of the phase times their interval (every 2000 steps; dt = 0.001: 2 h/u_tau), checked against the
    averaging time blocks x block_time on the same records; a continuation has no velocity phase;
  - the time step Delta t+ = Re_tau config.dt and the largest Courant number recorded (result.json CFL_max over the
    averaging samples, and the CFL of every monitor record, start-up included), over every run of a row and of the
    table.

Usage (from the repository root):  python3 src/tables/tab1_simulations.py [--tex-out FILE]
"""
from pathlib import Path
import argparse
import json
import re
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from table_format import Cells, Cell, SLOT, kh_set as fmt_kh, letters  # noqa: E402
import channel_moments as C  # noqa: E402
OUT_JSON = C.OUT / 'tab1_simulations.json'
OUT_TEX = C.OUTPUT / 'tables' / 'tab1_simulations.tex'

RUNS = [  # (label printed in the table, directories, description)
    ('R1--R6', [f'realization_{i}' for i in range(1, 7)], ''),          # six independent realizations
    ('R7', ['realization_7_double'], 'double precision'),       # a seventh, in double precision
    ('R1', ['wall_twelve_wavenumbers'], 'dense wall set'),                   # continuations of R1 and R6
    ('R1', ['long_waves'], 'long waves'),
    ('R1', ['wall_twelve_wavenumbers_fine_grid'], 'refined grid'),
    ('R6', ['wavenumber_sweep'], 'wavenumber sweep'),
    ('new', ['small_box'], 'half-size box'),                      # further independent realizations
    ('new', ['re_tau_395'], 'second $Re_\\tau$'),
]


def kh_of(name):
    m = re.match(r'wall_k(\d+)$', name)          # the dense heated-wall sets number their waves kh = N/2
    if m:
        return int(m.group(1)) / 2
    m = re.search(r'_k(\d+(?:p\d+)?)$', name)
    return float(m.group(1).replace('p', '.')) if m else None


def scalars(specs):
    """The modulated scalars of a run as printed (text) and as a Cell (template and numbers), the number of uniform
    scalars and the scalar names."""
    names = [s.get('name') if isinstance(s, dict) else s for s in (specs if isinstance(specs, list) else list(specs))]
    prof, wall, src = {}, [], []
    uniform = 0
    for n in names:
        if n.startswith('ref') or n == 'wall_ref' or n == 'F1':
            uniform += 1; continue
        k = kh_of(n)
        if n.startswith('dev'):
            m = int(re.match(r'dev(\d)', n).group(1))
            prof.setdefault(m, []).append(k if k is not None else 2.0)
        elif n.startswith('wall'):
            wall.append(k if k is not None else 2.0)
        elif n.startswith('src'):
            src.append(k)
    parts, cells = [], []                    # printed text; (template, numbers) of the same text
    if prof:
        groups = {}
        for m, ks in prof.items():
            groups.setdefault(fmt_kh(ks), (sorted(set(ks)), []))[1].append(m)
        for ks, (kvals, ms) in groups.items():
            ms = sorted(ms)
            if len(ms) == 1:
                mtxt, mt, mp = f'$m = {ms[0]}$', f'$m = {SLOT}$', [(ms[0], 'str')]
            elif ms == list(range(ms[0], ms[-1] + 1)):
                mtxt, mt, mp = f'$m = {ms[0]}$--${ms[-1]}$', f'$m = {SLOT}$--${SLOT}$', [(ms[0], 'str'), (ms[-1], 'str')]
            else:
                mtxt, mt, mp = '$m = ' + ', '.join(map(str, ms)) + '$', f'$m = {SLOT}$', [(ms, 'str_list')]
            parts.append(f'profiles {mtxt} at $kh = {ks}$')
            cells.append(('Prof', f'profiles {mt} at $kh = {SLOT}$', mp + [(kvals, 'kh_set')]))
    if wall:
        parts.append(f'heated wall at $kh = {fmt_kh(wall)}$')
        cells.append(('Wall', f'heated wall at $kh = {SLOT}$', [(sorted(set(wall)), 'kh_set')]))
    if src:
        parts.append(f'volumetric source at $kh = {fmt_kh(src)}$')
        cells.append(('Src', f'volumetric source at $kh = {SLOT}$', [(sorted(set(src)), 'kh_set')]))
    return '; '.join(parts), uniform, names, cells


MONITOR_STEPS = 2000                                     # the solver writes a monitor record every 2000 steps


def startup(d):
    """Development of the velocity and then of the scalars before averaging, h/u_tau (see the docstring)."""
    cfg = d['config']; dt = cfg['dt']
    count = {}
    for m in d['monitor']:
        count[m['phase']] = count.get(m['phase'], 0) + 1
    def phase(name, key):
        if name not in count:
            return 0.0
        return float(cfg[key]) if key in cfg else count[name] * MONITOR_STEPS * dt
    vel, sca = phase('velocity_spinup', 'velocity_time'), phase('scalar_spinup', 'scalar_time')
    avg = d['blocks'] * d['block_time']
    if 'average_time' not in cfg:                        # the monitor convention, checked on the averaging phase
        assert abs(count['averaging'] * MONITOR_STEPS * dt - avg) < 1e-9, (d['config'].get('tag'), count, avg)
    return vel, sca


def cell_heights(ny, stretch):
    """Heights of the ny cells of the solver's grid between the walls y = -1 and 1: faces at
    tanh(stretch (2j/ny - 1))/tanh(stretch), as src/solver/channel_response.Grid.build places them."""
    j = np.arange(ny + 1, dtype=np.float64)
    yf = np.tanh(stretch * (2.0 * j / ny - 1.0)) / np.tanh(stretch) if stretch > 0 else 2.0 * j / ny - 1.0
    yf[0], yf[-1] = -1.0, 1.0
    return yf[1:] - yf[:-1]


def spacing(run_dir, d):
    """Delta x+, Delta z+ (collocation points), Delta y+ of the wall cell and of the centre cell."""
    g, re_tau = d['grid'], d['Re_tau']
    hc = cell_heights(g['ny'], g['stretch'])
    stored = np.load(C.RUNS / run_dir / 'raw_moments.npz')['hc']
    assert stored.shape == hc.shape and np.max(np.abs(stored - hc)) < 1e-12, run_dir
    return (re_tau * g['lx'] / g['nx'], re_tau * g['lz'] / g['nz'], re_tau * hc[0], re_tau * hc.max(), g['stretch'])


def cfl_max(d):
    return max([d['CFL_max']] + [m['CFL'] for m in d['monitor']])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--tex-out', type=Path, default=OUT_TEX, help='where to write the fragment (default: %(default)s)')
    args = ap.parse_args()
    rows, mod_cells = [], []
    for label, dirs, desc in RUNS:
        d = json.loads((C.RUNS / dirs[0] / 'result.json').read_text())
        g = d['grid']
        spec_text, n_uniform, names, cells = scalars(d['specs'])
        members = [json.loads((C.RUNS / x / 'result.json').read_text()) for x in dirs]  # every run of a grouped row
        su = [startup(m) for m in members]; sp = [spacing(x, m) for x, m in zip(dirs, members)]
        assert len(set(su)) == 1 and all(np.allclose(sp[0], v, rtol=0, atol=1e-12) for v in sp), (label, su, sp)
        assert len({m['config']['dt'] for m in members}) == 1 and all(m['grid'] == g for m in members), label
        rows.append(dict(label=label, runs=dirs, description=desc, Re_tau=d['Re_tau'],
                         box=[g['lx'], g['lz']], grid=[g['nx'], g['ny'], g['nz']],
                         blocks=d['blocks'], block_time=d['block_time'], averaging_time=d['blocks'] * d['block_time'],
                         precision=d.get('precision', d['config'].get('precision', 'single')),
                         uniform_scalars=n_uniform, modulated=spec_text, scalar_names=names,
                         startup=dict(velocity=su[0][0], scalars=su[0][1]),
                         spacing=dict(dx_plus=sp[0][0], dz_plus=sp[0][1], dy_plus_wall=sp[0][2], dy_plus_centre=sp[0][3], stretch=sp[0][4]),
                         dt=d['config']['dt'], dt_plus=d['Re_tau'] * d['config']['dt'],
                         cfl_max=max(cfl_max(m) for m in members), cfl_max_by_run={x: cfl_max(m) for x, m in zip(dirs, members)},
                         sources=[f'{x}/result.json' for x in dirs]))
        mod_cells.append(cells)
    pi = 3.141592653589793
    T = Cells('nTbOne')
    L = ['% Generated by src/tables/tab1_simulations.py from <run>/result.json of the runs; do not edit.',
         '% Every numeral is a macro of numbers.tex (src/numbers/numbers_tables.py from tab1_simulations.json:cells).',
         '\\begin{tabular}{lrllccp{6.6cm}}', '\\hline\\hline',     # last column ragged right, rows end in \\tabularnewline
         'Simulation & $Re_\\tau$ & $L_x \\times L_z$ & Grid & Start-up & Averaging & Modulated scalars \\tabularnewline',
         ' & & & & $h/u_\\tau$ & $h/u_\\tau$ (blocks) & \\tabularnewline', '\\hline']
    # the distinct grids, lettered in order of appearance; their spacing is printed by the caption (macros below)
    grids = []
    for r in rows:
        key = tuple(round(v, 9) for v in r['spacing'].values())
        if key not in grids:
            grids.append(key)
    GRIDLETTER = 'abc'
    assert len(grids) <= len(GRIDLETTER), grids
    for i, (r, cells) in enumerate(zip(rows, mod_cells)):
        rc = 'R' + letters(i)
        name = r['label'] + (', ' + r['description'] if r['description'] else '')
        where = f"Table I, row {name!r} ({', '.join(r['runs'])})"
        src = r['sources'][0]
        lx, lz = r['box'][0] / pi, r['box'][1] / pi
        # the printed text, the check of the macros below
        num = lambda v: '' if abs(v - 1) < 1e-9 else f'{v:g}'  # noqa: E731
        box_old = f'${num(lx)}\\pi h \\times {num(lz)}\\pi h$'
        grid_old = f"${r['grid'][0]} \\times {r['grid'][1]} \\times {r['grid'][2]}$"
        avg_old = f"{r['averaging_time']:g} ({r['blocks']})"
        # the cells with macros
        bx = '' if abs(lx - 1) < 1e-9 else T.put(rc + 'Lx', lx, 'g', note=f'{where}: L_x/(pi h)', sources=[f'{src}:grid.lx'])
        bz = '' if abs(lz - 1) < 1e-9 else T.put(rc + 'Lz', lz, 'g', note=f'{where}: L_z/(pi h)', sources=[f'{src}:grid.lz'])
        box = f'${bx}\\pi h \\times {bz}\\pi h$'
        grid = '$' + ' \\times '.join(T.put(rc + ax, r['grid'][j], 'str', note=f'{where}: grid points N_{ax[-1].lower()}', sources=[f"{src}:grid.{ax.lower()}"])
                                         for j, ax in enumerate(('Nx', 'Ny', 'Nz'))) + '$'
        avg = (T.put(rc + 'Avg', r['averaging_time'], 'g', note=f'{where}: averaging time in h/u_tau (blocks x block_time)', sources=[f'{src}:blocks', f'{src}:block_time'])
               + ' (' + T.put(rc + 'Blocks', r['blocks'], 'str', note=f'{where}: blocks of the averaging', sources=[f'{src}:blocks']) + ')')
        # the grid letter (spacing in the caption) and the start-up column
        letter = GRIDLETTER[grids.index(tuple(round(v, 9) for v in r['spacing'].values()))]
        grid_old += f'$^{letter}$'; grid += f'$^{letter}$'
        su = r['startup']; ssrc = [f'{x}:config.scalar_time or monitor[scalar_spinup]' for x in r['sources']]
        sca = T.put(rc + 'SuSca', su['scalars'], 'g', note=f'{where}: start-up, development of the scalars before averaging (h/u_tau)', sources=ssrc)
        if su['velocity']:
            vel = T.put(rc + 'SuVel', su['velocity'], 'g', note=f'{where}: start-up, development of the velocity before the scalars start (h/u_tau)',
                        sources=[f'{x}:config.velocity_time or monitor[velocity_spinup]' for x in r['sources']])
            su_cell, su_old = f'{vel} + {sca}', f"{su['velocity']:g} + {su['scalars']:g}"
        else:
            su_cell, su_old = sca, f"{su['scalars']:g}"
        re_cell = T.put(rc + 'Re', r['Re_tau'], 'g', note=f'{where}: friction Reynolds number', sources=[f'{src}:Re_tau'])
        mods, mods_old, count = [], [], {}
        for word, template, parts in cells:
            count[word] = count.get(word, 0) + 1
            tag = word + (chr(ord('A') + count[word] - 1) if word == 'Prof' else '')
            c = Cell(template, *parts)
            mods_old.append(c.text())
            mods.append(T.cell(rc + tag, c, note=f'{where}: modulated scalars, {word.lower()} (profile numbers m and wavenumbers kh)', sources=[f'{src}:specs'] ))
        assert '; '.join(mods_old) == r['modulated'], (r['modulated'], mods_old)
        line_old = f"{name} & {r['Re_tau']:g} & {box_old} & {grid_old} & {su_old} & {avg_old} & \\raggedright {r['modulated']} \\tabularnewline"
        line = f"{name} & {re_cell} & {box} & {grid} & {su_cell} & {avg} & \\raggedright {'; '.join(mods)} \\tabularnewline"
        assert expand_line(line, T) == line_old, (line, line_old)
        L.append(line)
    L += ['\\hline\\hline', '\\end{tabular}']
    # the spacing of each lettered grid (caption of Table I), the time step and the largest Courant number
    # (Sec. II A); each from the rows that carry it
    for j, key in enumerate(grids):
        rs = [r for r in rows if tuple(round(v, 9) for v in r['spacing'].values()) == key]
        srcs = [f'{x}:grid (src/solver/channel_response.py Grid.build; raw_moments.npz:hc)' for r in rs for x in r['sources']]
        sp = rs[0]['spacing']; tag = 'Sp' + 'ABC'[j]
        for k, (field, fmt, what) in enumerate((('dx_plus', ('f', 1) if sp['dx_plus'] >= 10 else ('f', 2), 'Delta x+, collocation spacing'),
                                                ('dz_plus', ('f', 2), 'Delta z+, collocation spacing'),
                                                ('dy_plus_wall', ('f', 2), 'Delta y+ of the wall cell'),
                                                ('dy_plus_centre', ('f', 2), 'Delta y+ of the centre cell'),
                                                ('stretch', ('g',), 'tanh stretching parameter of the cell faces'))):
            if field == 'stretch' and j and sp['stretch'] == rows[0]['spacing']['stretch'] and rs[0]['Re_tau'] == rows[0]['Re_tau']:
                continue                                  # Sec. S1 prints one gamma per Reynolds number (asserted below)
            T.put(tag + ['Dx', 'Dz', 'Dyw', 'Dyc', 'Str'][k], sp[field], *fmt,
                  note=f'Table I caption, grid {GRIDLETTER[j]} ({", ".join(r["label"] + (", " + r["description"] if r["description"] else "") for r in rs)}): {what}', sources=srcs)
    for tag, sel in (('Low', lambda r: r['Re_tau'] == 180.0), ('High', lambda r: r['Re_tau'] == 395.0)):
        rs = [r for r in rows if sel(r)]
        assert len({r['dt_plus'] for r in rs}) == 1
        T.put('Dt' + tag, rs[0]['dt_plus'], 'sig3', note=f'Sec. II A: time step in wall units, Re_tau = {rs[0]["Re_tau"]:g} (Re_tau config.dt, every run)',
              sources=[f'{x}:config.dt' for r in rs for x in r['sources']])
    # the continuations restart their scalars on the last velocity field of R1 or R6, after the whole run (Sec. S1)
    cont = [(x, json.loads((C.RUNS / x).read_text())) for r in rows for x in r['sources']]
    cont = [(x, d) for x, d in cont if 'restart_time' in d]
    assert cont and len({d['restart_time'] for _, d in cont}) == 1 and {d['continuation_of_seed'] for _, d in cont} == {707101, 707106}, cont
    # Sec. S1 states one stretching parameter per Reynolds number, and that only the refined-grid continuation
    # is interpolated (every other continuation restarts on the grid of R1 and R6)
    assert len({r['spacing']['stretch'] for r in rows if r['Re_tau'] == 180.0}) == 1, 'Sec. S1: one gamma at Re_tau 180'
    regrid = [r['label'] + ', ' + r['description'] for r in rows
              if any('restart_time' in json.loads((C.RUNS / x).read_text()) for x in r['sources'])
              and tuple(round(v, 9) for v in r['spacing'].values()) != grids[0]]
    assert regrid == ['R1, refined grid'], regrid
    T.put('RestartT', cont[0][1]['restart_time'], 'g', note='Sec. S1: time of the velocity field of R1 or R6 on which every continuation restarts its scalars (h/u_tau; result.json restart_time)',
          sources=[f'{x}:restart_time' for x, _ in cont])
    T.put('CflMax', max(r['cfl_max'] for r in rows), 'f', 2, note='Sec. II A: largest Courant number recorded in any run of Table I (CFL_max over the averaging samples and every monitor record)',
          sources=[f'{x}:CFL_max, monitor[*].CFL' for r in rows for x in r['sources']])
    OUT_JSON.write_text(json.dumps(dict(script='src/tables/tab1_simulations.py', rows=rows, cells=T.cells), indent=1) + '\n')
    args.tex_out.parent.mkdir(parents=True, exist_ok=True)
    args.tex_out.write_text('\n'.join(L) + '\n')
    print(f'wrote {OUT_JSON} and {args.tex_out}: {len(rows)} rows, {len(T.cells)} macros')


def expand_line(line, T):
    from table_format import expand
    return expand(line, {k: v['text'] for k, v in T.cells.items()})


if __name__ == '__main__':
    main()
