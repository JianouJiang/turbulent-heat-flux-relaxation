"""Table II: the streamwise removal rate under uniform heating in the nine databases.

Reads results/kasagi_database.json, which carries the eight databases of stress_budget_similarity.py (checked there
against stress_budget_similarity.json, largest difference 0) and the ninth (Kasagi, Tomita & Kuroda 1992,
Re_tau = 150), and writes
  results/tab2_databases.json        one row per database, every printed value with its source key
  output/tables/tab2_databases.tex   REVTeX tabular body (generated; do not edit)

Columns: Re_tau; the source of the dissipation rate and of the velocity budgets; c_x = r_x <uu>/eps at y+ = 5, 10,
15, 20 and 30; the rate formed from the <uu> budget, [(1 + 1/Pr) eps_11/2 - phi_11]/<uu> in units of eps/<uu>
(`s_x2` of stress_budget_similarity.py; the unit is printed in the column head), over 5 <= y+ <= 30; the measured
rate over that rate over 5 <= y+ <= 30; the residual of the <u theta> budget of each database over its removal
(|sum of all terms| / |pressure terms + dissipation|) on the database's own grid with 5 <= y+ <= 30, in per cent.

Below each Kawamura row at Re_tau = 180 and 395 the two other data sets of the same flow (second-order scheme on
grid A, fourth-order scheme on grid C; the primary row is the fourth-order scheme on grid D) are printed with the
same columns, so that the effect of the scheme and grid stands beside the departures of the primary data set
(stress_budget_similarity.json:alternatives through database_budget_closure.json:scheme_sets). The "All nine" row is
over the nine primary rows only.

The residual column is read from results/database_budget_closure.json (src/database_budget_closure.py), which also
sets it, height by height, beside the departure of the measured rate from the rate formed from the <uu> budget. The
residual is that of the <u theta> budget only.

Every numeral of the fragment (Re_tau, the Reynolds number of a borrowed Lee & Moser database, the heights of the
c_x columns and of the range 5 <= y+ <= 30, and every cell) is printed as a macro \\nTbTwo...{} of numbers.tex: the
value of each macro and its format are stored under "cells" of tab2_databases.json and written to numbers.tex by
src/numbers/numbers_tables.py.

Usage (from the repository root):  python3 src/tables/tab2_databases.py [--tex-out FILE]
"""
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from table_format import Cells, Cell, SLOT, expand, letters  # noqa: E402
import channel_moments as C  # noqa: E402
RES = C.OUT
OUT_JSON = RES / 'tab2_databases.json'
OUT_TEX = C.OUTPUT / 'tables' / 'tab2_databases.tex'

ORDER = ['Kasagi150', 'K180', 'present', 'K395', 'H500', 'K640', 'H1000', 'H2000', 'H5000']
AA = r"Alc\'antara-\'Avila et al."
NAMES = {'Kasagi150': r'Kasagi, Tomita \& Kuroda', 'K180': 'Kawamura et al.', 'K395': 'Kawamura et al.',
         'K640': 'Kawamura et al.', 'H500': AA, 'H1000': AA, 'H2000': AA, 'H5000': AA, 'present': 'present'}
# the Kawamura primary rows are the fourth-order scheme on grid D (Re_tau = 180, 395) and B (640); the two other data
# sets of the same flow are printed below the primary row by their grid (A: second-order scheme; C: fourth-order)
SET_NAMES = {'second-order A': r'\quad grid A', 'fourth-order C': r'\quad grid C'}
RR = '\\raggedright '                         # ragged right inside the p columns (REVTeX loads no array package)


def source(text):
    """'own k budget' -> 'own'; 'Lee & Moser (2015) 0550' -> 'Lee \\& Moser 550'."""
    if text.startswith('own'):
        return 'own'
    if text.startswith('Lee & Moser'):
        return f'Lee \\& Moser {int(text.split()[-1])}'
    return text


def main():
    kasagi = json.loads((RES / 'kasagi_database.json').read_text())
    budgets = json.loads((RES / 'database_budget_closure.json').read_text())
    near = kasagi['near']
    pts = kasagi['points']
    idx = [pts.index(p) for p in near]
    rows = []
    for db in ORDER:
        meta = kasagi['databases'][db]
        cx = [kasagi['tables']['c_x'][db][i] for i in idx]
        sx = [kasagi['tables']['s_x2'][db][i] for i in idx]
        ratio = [c / s for c, s in zip(cx, sx)]
        rows.append(dict(database=db, name=NAMES[db], Re_tau=meta['re'], eps_source=meta['eps_source'],
                         budget_source=meta['budget_source'], y_plus=near, c_x=cx, expression=sx,
                         expression_range=[min(sx), max(sx)], measured_over_expression=[min(ratio), max(ratio)],
                         residual_5_30=budgets['databases'][db]['range_5_30'],
                         keys=dict(c_x=f'kasagi_database.json:tables.c_x.{db}[{idx[0]}:{idx[-1] + 1}]',
                                   expression=f'kasagi_database.json:tables.s_x2.{db}[{idx[0]}:{idx[-1] + 1}]',
                                   residual=f'database_budget_closure.json:databases.{db}.range_5_30')))
    sets = []
    for j, st in enumerate(budgets['scheme_sets']):
        if st['primary']:
            continue
        ratio = st['measured_over_expression']
        sets.append(dict(database=f"K{st['re']}", label=st['label'], name=SET_NAMES[st['label']], Re_tau=float(st['re']),
                         eps_source='own k budget', budget_source='own velocity budgets', y_plus=near, c_x=st['c_x'],
                         expression=st['expression'], expression_range=[min(st['expression']), max(st['expression'])],
                         measured_over_expression=[min(ratio), max(ratio)], residual_5_30=st['scalar_residual_range_5_30'],
                         keys=dict(c_x=f'database_budget_closure.json:scheme_sets[{j}].c_x (stress_budget_similarity.json:alternatives)',
                                   expression=f'database_budget_closure.json:scheme_sets[{j}].expression',
                                   residual=f'database_budget_closure.json:scheme_sets[{j}].scalar_residual_range_5_30')))
    res = kasagi['residual_ninth']['over_removal']
    summary = dict(c_x_nine=kasagi['summary']['c_x_buffer_nine'], c_x_eight=kasagi['summary']['c_x_buffer_eight'],
                   measured_over_expression_nine=kasagi['summary']['measured_over_expression_buffer_nine'],
                   residual_ninth_over_removal=[min(res), max(res)],
                   residual_nine_over_removal=[min(r['residual_5_30'][0] for r in rows), max(r['residual_5_30'][1] for r in rows)],
                   other_kawamura_data_sets_measured_over_expression=[min(r['measured_over_expression'][0] for r in sets),
                                                                      max(r['measured_over_expression'][1] for r in sets)])
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--tex-out', type=Path, default=OUT_TEX, help='where to write the fragment (default: %(default)s)')
    args = ap.parse_args()
    T = Cells('nTbTwo')
    KASAGI, BUDGETS = 'kasagi_database.json', 'database_budget_closure.json'
    # header: the heights of the c_x columns and the range of the rate from the <uu> budget (the same five heights)
    heights = T.put('Heights', list(near), 'str_list', note='Table II header: the heights y+ of the five c_x columns', sources=[f'{KASAGI}:near'])
    ylo = T.put('ExprYLo', near[0], 'str', note='Table II header: lowest height of the range of the rate from the <uu> budget', sources=[f'{KASAGI}:near'])
    yhi = T.put('ExprYHi', near[-1], 'str', note='Table II header: highest height of the range of the rate from the <uu> budget', sources=[f'{KASAGI}:near'])
    head_old = (RR + 'Database & $Re_\\tau$ & $\\varepsilon$ & Velocity budgets & \\multicolumn{' + str(len(near)) +
                '}{c}{$c_x$ at $y^+ = ' + ', '.join(str(p) for p in near) + '$} & ' + RR + 'Rate from the $\\langle uu\\rangle$ budget '
                '($\\varepsilon/\\langle uu\\rangle$), $5 \\le y^+ \\le 30$ & ' + RR +
                'Measured rate over that rate & ' + RR + 'Residual of the $\\langle u\\theta\\rangle$ budget (\\% of its removal) \\tabularnewline')
    head = (RR + 'Database & $Re_\\tau$ & $\\varepsilon$ & Velocity budgets & \\multicolumn{' + str(len(near)) +
            '}{c}{$c_x$ at $y^+ = ' + heights + '$} & ' + RR + 'Rate from the $\\langle uu\\rangle$ budget '
            '($\\varepsilon/\\langle uu\\rangle$), $' + ylo + ' \\le y^+ \\le ' + yhi + '$ & ' + RR +
            'Measured rate over that rate & ' + RR + 'Residual of the $\\langle u\\theta\\rangle$ budget (\\% of its removal) \\tabularnewline')
    L = ['% Generated by src/tables/tab2_databases.py from results/kasagi_database.json and '
         'database_budget_closure.json; do not edit.',
         '% Every numeral is a macro of numbers.tex (src/numbers/numbers_tables.py from tab2_databases.json:cells).',
         '\\begin{tabular}{p{2.3cm}rll' + 'r' * len(near) + 'p{1.6cm}p{1.6cm}p{1.6cm}}', '\\hline\\hline', head, '\\hline']
    checks = [(head, head_old)]

    def src_cell(text, rc, col, where, key):
        """'own' stays a word; 'Lee & Moser (2015) 0550' prints 'Lee \\& Moser ' and the macro of 550."""
        if text.startswith('Lee & Moser'):
            return T.cell(rc + col, Cell('Lee \\& Moser ' + SLOT, (int(text.split()[-1]), 'str')),
                          note=f'{where}: Reynolds number of the Lee & Moser (2015) database whose {col.lower()} it uses', sources=[key])
        return source(text)

    def line(r, name, rc):
        where = f"Table II, row {name.replace(chr(92), '')!r} (Re_tau = {r['Re_tau']:.0f})"
        k = r['keys']
        cells = ' & '.join(T.put(rc + 'Cx' + chr(ord('A') + j), v, 'f', 2, note=f"{where}: c_x = r_x<uu>/eps at y+ = {near[j]}", sources=[k['c_x']])
                           for j, v in enumerate(r['c_x']))
        e = T.put(rc + 'Expr', list(r['expression_range']), 'rng_f', 2, note=f'{where}: range of the rate from the <uu> budget, in eps/<uu>, at the five heights', sources=[k['expression']])
        m = T.put(rc + 'Ratio', list(r['measured_over_expression']), 'rng_f', 2, note=f'{where}: range of the measured rate over the rate from the <uu> budget at the five heights', sources=[k['c_x'], k['expression']])
        s0, s1 = r['residual_5_30']
        res = T.put(rc + 'Res', [100 * s0, 100 * s1], 'rng_f', 2, note=f'{where}: range of the residual of the <u theta> budget over its removal, 5 <= y+ <= 30, per cent', sources=[k['residual']])
        meta_key = f"{KASAGI}:databases.{r['database']}"
        re_cell = T.put(rc + 'Re', r['Re_tau'], 'f', 0, note=f'{where}: friction Reynolds number', sources=[f'{meta_key}.re'] if 'scheme_sets' not in k['c_x'] else [k['c_x'].split('.c_x')[0] + '.re'])
        eps = src_cell(r['eps_source'], rc, 'Eps', where, f'{meta_key}.eps_source')
        bud = src_cell(r['budget_source'], rc, 'Bud', where, f'{meta_key}.budget_source')
        new = f"{RR}{name} & {re_cell} & {eps} & {bud} & {cells} & {e} & {m} & {res} \\tabularnewline"
        cells_old = ' & '.join(f'{v:.2f}' for v in r['c_x'])
        e0, e1 = r['expression_range']; m0, m1 = r['measured_over_expression']
        old = (f"{RR}{name} & {r['Re_tau']:.0f} & {source(r['eps_source'])} & {source(r['budget_source'])} & {cells_old} & "
               f"{e0:.2f}--{e1:.2f} & {m0:.2f}--{m1:.2f} & {100 * s0:.2f}--{100 * s1:.2f} \\tabularnewline")
        checks.append((new, old))
        return new
    i = 0
    for r in rows:
        L.append(line(r, r['name'], 'R' + letters(i))); i += 1
        for st in sets:
            if st['database'] == r['database']:
                L.append(line(st, st['name'], 'R' + letters(i))); i += 1
    c0, c1 = summary['c_x_nine']; q0, q1 = summary['measured_over_expression_nine']; s0, s1 = summary['residual_nine_over_removal']
    allc = T.put('AllCx', [c0, c1], 'rng_f', 2, note='Table II, row All nine: range of c_x over the nine primary databases at the five heights', sources=[f'{KASAGI}:summary.c_x_buffer_nine'])
    allq = T.put('AllRatio', [q0, q1], 'rng_f', 2, note='Table II, row All nine: range of the measured rate over the rate from the <uu> budget, nine primary databases', sources=[f'{KASAGI}:summary.measured_over_expression_buffer_nine'])
    alls = T.put('AllRes', [100 * s0, 100 * s1], 'rng_f', 2, note='Table II, row All nine: range of the residual of the <u theta> budget over its removal, per cent, nine primary rows', sources=[f'{BUDGETS}:databases.*.range_5_30'])
    last = f'All nine & & & & \\multicolumn{{{len(near)}}}{{c}}{{{allc}}} & & {allq} & {alls} \\tabularnewline'
    last_old = (f'All nine & & & & \\multicolumn{{{len(near)}}}{{c}}{{{c0:.2f}--{c1:.2f}}} & & {q0:.2f}--{q1:.2f} & '
                f'{100 * s0:.2f}--{100 * s1:.2f} \\tabularnewline')
    checks.append((last, last_old))
    L += ['\\hline', last, '\\hline\\hline', '\\end{tabular}']
    texts = {k: v['text'] for k, v in T.cells.items()}
    for new, old in checks:                      # the macros print exactly the text of the table
        assert expand(new, texts) == old, (new, old)
    OUT_JSON.write_text(json.dumps(dict(script='src/tables/tab2_databases.py', rows=rows, other_data_sets=sets, summary=summary,
                                        note=__doc__.split('\n\n')[-3].strip(), cells=T.cells), indent=1) + '\n')
    args.tex_out.parent.mkdir(parents=True, exist_ok=True)
    args.tex_out.write_text('\n'.join(L) + '\n')
    print(f'wrote {OUT_JSON} and {args.tex_out}: {len(rows)} rows and {len(sets)} other data sets, {len(T.cells)} macros; '
          f'c_x {c0:.3f}-{c1:.3f}, measured/expression {q0:.3f}-{q1:.3f}')


if __name__ == '__main__':
    main()
