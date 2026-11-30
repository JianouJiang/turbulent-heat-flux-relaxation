"""Registry of the numbers generated for Tables I, II, III and V of the paper.

Every numeral of the four table fragments output/tables/tab1_simulations.tex, tab2_databases.tex,
tab3_response.tex and tab4_closures.tex is a macro \\nTbOne..., \\nTbTwo..., \\nTbThree... or \\nTbFour... of
numbers.tex. Each table script (src/tables/tab1_simulations.py, tab2_databases.py, tab3_response.py,
tab4_closures.py) stores, under "cells" of its JSON output in results/, the unrounded value(s) of each macro, its
format, its sources (file:key) and a note; this module turns every cell into one entry of numbers.json, whose text
src/numbers/write_numbers.py computes from the stored value with the format function the table script used
(`table_format.render`). Run the four table scripts before src/numbers/write_numbers.py.
"""
from functools import partial
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
for _p in (HERE.parent, HERE.parent / 'tables'):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import channel_moments as C  # noqa: E402
import table_format  # noqa: E402

RESULTS = C.OUT
TABLES = ['tab1_simulations.json', 'tab2_databases.json', 'tab3_response.json', 'tab4_closures.json']

ENTRIES = []
for _file in TABLES:
    _cells = json.loads((RESULTS / _file).read_text())['cells']
    for _name, _cell in _cells.items():
        _src = '; '.join(_cell.get('sources', [])[:3]) + (' ...' if len(_cell.get('sources', [])) > 3 else '')
        ENTRIES.append(dict(name=_name, file=_file, key=f'cells/{_name}/value', fmt=partial(table_format.render, _cell['fmt']),
                            note=_cell['note'] + (f' [from {_src}]' if _src else '')))
