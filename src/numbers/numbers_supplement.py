"""Registry of the numbers printed in the Supplemental Material.

Every numeral of the supplement and of its table fragments output/tables/supp_*.tex is a macro \\nSu...{} of
numbers.tex (or a macro of the main text). The script src/tables/supplement_tables.py stores, under "cells" of
results/supplement_tables.json, the unrounded value(s) of each macro, its format (src/tables/table_format.py), its
sources (file:key) and a note; this module turns every cell into one entry of numbers.json, whose text
src/numbers/write_numbers.py computes from the stored value with the format function of the table script. Run
src/tables/supplement_tables.py before src/numbers/write_numbers.py.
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
FILE = 'supplement_tables.json'

ENTRIES = []
_cells = json.loads((RESULTS / FILE).read_text())['cells']
for _name, _cell in _cells.items():
    _src = '; '.join(_cell.get('sources', [])[:3]) + (' ...' if len(_cell.get('sources', [])) > 3 else '')
    ENTRIES.append(dict(name=_name, file=FILE, key=f'cells/{_name}/value', fmt=partial(table_format.render, _cell['fmt']),
                        note=_cell['note'] + (f' [from {_src}]' if _src else '')))
