"""Table V: matched comparison of four closures on the streamwise flux.

The quadratic algebraic form of Abe & Suga (2001) with one coefficient fitted per run (results/quadratic_form.json,
written by src/quadratic_form.py) beside three relaxation closures scored against the predictions recorded before
analysis (results/prediction_scores_<run>.json: REL-CONST, the two rate constants and two transport coefficients;
REL-CONV, the rate profiles r0(y) of the uniform-heat-flux scalar of the same run; ALG, the relaxation without
advection of the flux). Same cases, same velocity statistics, same band 5 <= y+ <= 60, streamwise component:
  * uniform heating (the uniform-heat-flux scalar of each run; quadratic_form.json:runs.<run>.uniform_control):
    amplitude ratio and relative profile error (no streamwise phase);
  * m = 1 at kh = 0.0625, Re_tau = 180 (the longest wave);
  * m = 1 at kh = 4, Re_tau = 395 (lambda+ = 620);
  * the heated wall at kh = 13, Re_tau = 395 (lambda+ = 191, the shortest wave).
Columns: band amplitude ratio ||q_model||/||q_DNS||, phase relative to the DNS (positive: the model leads), relative
profile error. Re_tau = 395 is the run re_tau_395, blocks 1-32 (72 h/u_tau); its first 36 h/u_tau,
re_tau_395_blocks_1_16, have their own entries in quadratic_form.json and
prediction_scores_re_tau_395_blocks_1_16.json. The table has one row per closure and one column group per case.
Outputs: results/tab4_closures.json and output/tables/tab4_closures.tex (generated; do not edit).

Every numeral of the fragment (the cells, and the profile number m, wavenumber kh, Reynolds number and wavelength
lambda+ of each column group) is printed as a macro \\nTbFour...{} of numbers.tex: the value of each macro and its
format are stored under "cells" of tab4_closures.json and written to numbers.tex by src/numbers/numbers_tables.py.

Usage (from the repository root):  python3 src/tables/tab4_closures.py [--tex-out FILE]
"""
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from table_format import Cell, Cells, SLOT, expand, letters  # noqa: E402
import channel_moments as C  # noqa: E402
RES = C.OUT
OUT_JSON = RES / 'tab4_closures.json'
OUT_TEX = C.OUTPUT / 'tables' / 'tab4_closures.tex'

SECOND_RE = 're_tau_395'          # second Reynolds number, 72 h/u_tau
RUNS = {'long_waves': 180, SECOND_RE: 395}
CASES = [('uniform', 'long_waves', None, 'uniform heating'),
         ('uniform', SECOND_RE, None, 'uniform heating'),
         ('case', 'long_waves', 'dev1_k0p0625', 'prescribed profile $m = 1$, $kh = 0.0625$'),
         ('case', SECOND_RE, 'dev1_k4', 'prescribed profile $m = 1$, $kh = 4$'),
         ('case', SECOND_RE, 'wall_dev_k13', 'heated wall, $kh = 13$')]
CLOSURES = [('QUAD', 'quadratic algebraic form'), ('REL-CONST', 'relaxation, two rate constants'),
            ('REL-CONV', 'relaxation, conventional rate profiles'), ('ALG', 'relaxation without advection')]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--tex-out', type=Path, default=OUT_TEX, help='where to write the fragment (default: %(default)s)')
    args = ap.parse_args()
    quad = json.loads((RES / 'quadratic_form.json').read_text())
    scores = {run: json.loads((RES / f'prediction_scores_{run}.json').read_text()) for run in RUNS}
    rows = []
    for kind, run, case, label in CASES:
        re_tau = RUNS[run]
        if kind == 'uniform':
            u = quad['runs'][run]['uniform_control']
            vals = {c: dict(amplitude=u[c]['amplitude_x'], phase=None, error=u[c]['error_x'],
                            key=f'quadratic_form.json:runs.{run}.uniform_control.{c}') for c, _ in CLOSURES}
            wavelength = None
        else:
            q = quad['runs'][run]['cases'][case]
            s = scores[run]['cases'][case]
            vals = {'QUAD': dict(amplitude=q['amp_x'], phase=q['phase_x'], error=q['x'],
                                 key=f'quadratic_form.json:runs.{run}.cases.{case}.(amp_x, phase_x, x)')}
            for c, _ in CLOSURES[1:]:
                vals[c] = dict(amplitude=s[f'{c}|amplitude_x'], phase=s[f'{c}|phase_x'], error=s[f'{c}|error_x'],
                               key=f'prediction_scores_{run}.json:cases.{case}.{c}|(amplitude_x, phase_x, error_x)')
            assert abs(q['const_x'] - s['REL-CONST|error_x']) < 1e-12, 'quadratic_form.json copies the scores of REL-CONST'
            wavelength = q['wavelength_plus']
        rows.append(dict(kind=kind, run=run, case=case, label=label, Re_tau=re_tau, wavelength_plus=wavelength,
                         closures=vals))
    # one row per closure and one column group per case, so that the table spans the page width in a few lines
    def big(x):
        return f'{x:,.0f}'.replace(',', '\\,')

    def head(r):
        lab = r['label'].replace('prescribed profile ', '').replace('uniform heating', 'uniform heating')
        return lab[0].upper() + lab[1:]

    def sub(r):
        t = f"$Re_\\tau = {r['Re_tau']}$"
        return t if r['wavelength_plus'] is None else t + f", $\\lambda^+ = {big(r['wavelength_plus'])}$"

    # the same two header lines with macros: m, kh and the Reynolds number from the files, lambda+ from quadratic_form.json
    T = Cells('nTbFour')
    tab1 = json.loads((RES / 'tab1_simulations.json').read_text())['rows']
    dv = json.loads((RES / 'design_values.json').read_text())['values']
    re_of = {run: [(i, x['Re_tau']) for i, x in enumerate(tab1) if x['runs'] == [run]][0] for run in RUNS}
    for run, re_tau in RUNS.items():
        assert re_of[run][1] == re_tau, (run, re_of[run], re_tau)       # the Reynolds number of each run, from Table I
    pairs = []

    def head_new(r, j):
        cc = 'C' + letters(j, 1).upper()
        where = f"Table V, column group {j + 1} ({r['label'].replace('$', '')}, {r['run']})"
        if r['kind'] == 'uniform':
            return 'Uniform heating'
        kh = scores[r['run']]['cases'][r['case']]['kh']
        ktxt = T.put(cc + 'Kh', kh, 'g', note=f'{where}: heating wavenumber kh', sources=[f"prediction_scores_{r['run']}.json:cases.{r['case']}.kh"])
        if r['case'].startswith('dev'):
            m = dv['profile_numbers']['value'][r['case'].split('_')[0]]
            return '$m = ' + T.put(cc + 'M', m, 'str', note=f'{where}: profile number m', sources=['design_values.json:values.profile_numbers']) + '$, $kh = ' + ktxt + '$'
        return 'Heated wall, $kh = ' + ktxt + '$'

    def sub_new(r, j):
        cc = 'C' + letters(j, 1).upper()
        where = f"Table V, column group {j + 1} ({r['label'].replace('$', '')}, {r['run']})"
        i, re_tau = re_of[r['run']]
        t = '$Re_\\tau = ' + T.put(cc + 'Re', re_tau, 'g', note=f'{where}: friction Reynolds number', sources=[f'tab1_simulations.json:rows.{i}.Re_tau']) + '$'
        if r['wavelength_plus'] is None:
            return t
        return t + ', $\\lambda^+ = ' + T.put(cc + 'Lam', r['wavelength_plus'], 'big', note=f'{where}: wavelength lambda+ = 2 pi Re_tau/kh',
                                                sources=[f"quadratic_form.json:runs.{r['run']}.cases.{r['case']}.wavelength_plus"]) + '$'

    widths = [2 if r['kind'] == 'uniform' else 3 for r in rows]
    head1_old = ' & ' + ' & '.join(f'\\multicolumn{{{w}}}{{c}}{{{head(r)}}}' for r, w in zip(rows, widths)) + ' \\\\'
    head1 = ' & ' + ' & '.join(f'\\multicolumn{{{w}}}{{c}}{{{head_new(r, j)}}}' for j, (r, w) in enumerate(zip(rows, widths))) + ' \\\\'
    head2_old = ' & ' + ' & '.join(f'\\multicolumn{{{w}}}{{c}}{{{sub(r)}}}' for r, w in zip(rows, widths)) + ' \\\\'
    head2 = ' & ' + ' & '.join(f'\\multicolumn{{{w}}}{{c}}{{{sub_new(r, j)}}}' for j, (r, w) in enumerate(zip(rows, widths))) + ' \\\\'
    pairs += [(head1, head1_old), (head2, head2_old)]
    L = ['% Generated by src/tables/tab4_closures.py from quadratic_form.json and prediction_scores_*.json; do not edit.',
         '% Every numeral is a macro of numbers.tex (src/numbers/numbers_tables.py from tab4_closures.json:cells).',
         '\\setlength{\\tabcolsep}{2.1pt}',
         '\\begin{tabular}{@{}l' + ''.join('@{\\hspace{0.8em}}' + 'r' * w for w in widths) + '@{}}', '\\hline\\hline',
         head1, head2,
         'Closure & ' + ' & '.join('amp. & error' if w == 2 else 'amp. & phase & error' for w in widths) + ' \\\\', '\\hline']
    short = {'QUAD': 'quadratic form', 'REL-CONST': 'two rate constants', 'REL-CONV': 'rate profiles',
             'ALG': 'without advection'}               # the caption in main.tex names each closure in full
    word = {'QUAD': 'Quad', 'REL-CONST': 'Const', 'REL-CONV': 'Conv', 'ALG': 'Alg'}

    # "rate profiles $r_0(y)$" (the table is Table V of the reordered paper). The cell notes keep the short names, and the
    # assertion below compares each printed row with the row printed before, with this one recorded difference.
    printed = {'QUAD': 'quadratic algebraic form', 'REL-CONST': 'relaxation, two rate constants',
               'REL-CONV': 'relaxation, rate profiles $r_0(y)$', 'ALG': 'relaxation without advection'}
    for c, name in CLOSURES:
        name = short[c]
        cells, cells_old = [], []
        for j, r in enumerate(rows):
            v = r['closures'][c]
            cc = word[c] + 'C' + letters(j, 1).upper()
            where = f"Table V, {short[c]}, column group {j + 1} ({r['label'].replace('$', '')}, {r['run']})"
            cells_old.append(f"{v['amplitude']:.2f}")
            cells.append(T.put(cc + 'Amp', v['amplitude'], 'f', 2, note=f'{where}: band amplitude ratio ||q_model||/||q_DNS||, streamwise', sources=[v['key']]))
            if r['kind'] != 'uniform':
                cells_old.append(f"${'+' if v['phase'] >= 0 else '-'}{abs(v['phase']):.1f}$")
                cells.append('$' + T.put(cc + 'Phase', v['phase'], 'signed', 1, note=f'{where}: phase relative to the DNS, degrees (positive: the closure leads)', sources=[v['key']]) + '$')
            cells_old.append(f"{v['error']:.2f}")
            cells.append(T.put(cc + 'Err', v['error'], 'f', 2, note=f'{where}: relative profile error over the band, streamwise', sources=[v['key']]))
        pairs.append((f"{printed[c]} & " + ' & '.join(cells) + ' \\\\', f"{printed[c]} & " + ' & '.join(cells_old) + ' \\\\'))
        L.append(pairs[-1][0])
    L += ['\\hline\\hline', '\\end{tabular}']
    texts = {k: v['text'] for k, v in T.cells.items()}
    for new, old in pairs:                      # the macros print exactly the text of the table
        assert expand(new, texts) == old, (new, old)
    assert list(printed) == [k for k, _ in CLOSURES]  # Table IV names in score-row order
    OUT_JSON.write_text(json.dumps(dict(script='src/tables/tab4_closures.py', rows=rows, cells=T.cells), indent=1) + '\n')
    args.tex_out.parent.mkdir(parents=True, exist_ok=True)
    (args.tex_out.parent / 'tab_closuredefs.tex').write_bytes((HERE / 'tab_closuredefs.tex').read_bytes())
    args.tex_out.write_text('\n'.join(L) + '\n')
    print(f'wrote {OUT_JSON} and {args.tex_out}: {len(rows)} cases x {len(CLOSURES)} closures, {len(T.cells)} macros')


if __name__ == '__main__':
    main()
