"""Formats of the numbers printed in the tables, shared by the table producers and src/numbers/numbers_tables.py.

Every numeral of a table fragment (output/tables/tab*.tex, output/tables/supp_*.tex) is printed as a macro
\\n<Name>{} of numbers.tex. The producer of a table (src/tables/tab1_simulations.py, tab2_databases.py,
tab3_response.py, tab4_closures.py, supplement_tables.py) stores, for each macro, under "cells" of its JSON output in
results/:

    cells[<name>] = dict(value=<number or list of numbers, unrounded>, fmt=dict(kind=<kind>, args=[...]),
                         text=<the printed text>, note=<what it is>, sources=[<file:key>, ...])

and the registries src/numbers/numbers_tables.py and numbers_supplement.py turn each cell into an entry of
numbers.json whose text is render(fmt, value): the text of a macro is computed from its value by the same function
the producer uses to print the table, so that the fragment with its macros expanded prints exactly the numbers of the
table (the producers check this).

A cell of a table may hold literal text around its numbers ('$\\le$0.020', '0.02--0.18, 1/4 out'): a producer writes
such a cell as a template with SLOT for each number (Cell below); only the numbers become macros.
"""
import math
import re
from decimal import Decimal, ROUND_CEILING

SLOT = '@@'                                  # placeholder of one macro inside a cell template
NAME = re.compile(r'^n[A-Z][A-Za-z]*$')      # the macro names of src/numbers/write_numbers.py (no digits)


# ---------------------------------------------------------------------------------------------------------------
# the formats (each prints the text of the tables exactly)
# ---------------------------------------------------------------------------------------------------------------
def num(v, d):
    """Table III: fixed decimals, a minus sign set as $-$."""
    s = f'{v:.{d}f}'
    if s.startswith('-'):
        return '$-$' + s[1:]
    return s


def rng(values, d):
    """Table III: the range of the values at d decimals; one number if both ends print alike; 'a to b' if either is
    negative, otherwise 'a--b'."""
    lo, hi = min(values), max(values)
    a, b = num(lo, d), num(hi, d)
    if a == b:
        return a
    if lo < 0 or hi < 0:
        return f'{a} to {b}'
    return f'{a}--{b}'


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
    """Table III: the range at two significant digits (nearest rounding)."""
    a, b = sig2(min(values)), sig2(max(values))
    return a if a == b else f'{a}--{b}'


def fmt_lam(v):
    """A wavelength in wall units, nearest integer, a thin space after the thousands above 9999."""
    n = int(round(v))
    return f'{n // 1000}\\,{n % 1000:03d}' if n >= 10000 else str(n)


def lam_range(values):
    """Table III: the wavelengths of a row, lambda+ = 2 pi Re_tau/kh (smallest and largest)."""
    a, b = fmt_lam(min(values)), fmt_lam(max(values))
    return a if a == b else f'{a}--{b}'


def kh_group(khs):
    """Table III: the wavenumbers of a row: one, two ('a, b') or a range ('a--b')."""
    ks = sorted(set(khs))
    if len(ks) == 1:
        return f'{ks[0]:g}'
    if len(ks) == 2:
        return ', '.join(f'{k:g}' for k in ks)
    return f'{ks[0]:g}--{ks[-1]:g}'


def kh_set(values):
    """Table I: the wavenumbers of a scalar family; an arithmetic set of five or more by its first two members and
    the last."""
    v = sorted(set(values))
    if len(v) >= 5 and all(abs((v[i + 1] - v[i]) - (v[1] - v[0])) < 1e-12 for i in range(len(v) - 1)):
        return f'{v[0]:g}, {v[1]:g}, \\ldots, {v[-1]:g}'
    return ', '.join(f'{x:g}' for x in v)


def big(x):
    """Table IV: an integer with a thin space between thousands (18\\,096)."""
    return f'{x:,.0f}'.replace(',', '\\,')


def signed(v, d):
    """Table IV: a phase with its sign (+12.9, -8.5), set inside $...$ by the fragment."""
    return f"{'+' if v >= 0 else '-'}{abs(v):.{d}f}"


def f_floor(v, d):
    """A lower bound at d decimals, rounded DOWN (outward for a smallest value): 0.905421 -> 0.905 (d = 3), 0.90 (d = 2).
    Decimal arithmetic on the shortest repr, so a value that prints exactly is kept; asserted <= the value."""
    from decimal import ROUND_FLOOR
    out = format(Decimal(repr(v)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_FLOOR), 'f')
    assert float(out) <= v, (v, out)
    return out


def f_ceil(v, d):
    """An upper bound at d decimals, rounded UP (outward for a largest value); asserted >= the value."""
    out = format(Decimal(repr(v)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_CEILING), 'f')
    assert float(out) >= v, (v, out)
    return out


def and_list(v):
    """A list of heights or labels in words: [5, 10, 15] -> '5, 10 and 15'."""
    items = [f'{x:g}' if isinstance(x, (int, float)) else str(x) for x in v]
    return items[0] if len(items) == 1 else ', '.join(items[:-1]) + ' and ' + items[-1]


def signed0(v, d):
    """A signed entry of a balance, set inside $...$ by the fragment: +0.912, -1.000, and 0.000 without a sign when it
    rounds to zero at d decimals (so that no -0.000 is printed)."""
    s = f'{abs(v):.{d}f}'
    if float(s) == 0.0:
        return s
    return ('+' if v > 0 else '-') + s


RENDER = {
    'g': lambda v: f'{v:g}',
    'f_floor': f_floor,
    'f_ceil': f_ceil,
    'and_list': and_list,
    'signed0': signed0,
    'str': lambda v: str(v),
    'f': lambda v, d: f'{v:.{d}f}',
    'num': num,
    'rng': rng,
    'rng_f': lambda v, d: f'{v[0]:.{d}f}--{v[1]:.{d}f}',
    'rng_sig': rng_sig,
    'sig2_up': sig2_up,
    'lam': lam_range,
    'kh_group': kh_group,
    'kh_set': kh_set,
    'str_list': lambda v: ', '.join(str(x) for x in v),
    'big': big,
    'signed': signed,
    'outof': lambda v: f'{int(v[0])}/{int(v[1])}',
    'sig3': lambda v: f'{v:.3g}',                      # three significant digits, trailing zeros dropped (0.18, 0.178)
}


def render(fmt, value):
    """The printed text of one macro: fmt = dict(kind=..., args=[...]) as stored in a table's JSON cells."""
    return RENDER[fmt['kind']](value, *fmt.get('args', []))


# ---------------------------------------------------------------------------------------------------------------
# cells of a table
# ---------------------------------------------------------------------------------------------------------------
class Cell:
    """A printed table cell: a template with SLOT for each number, and the numbers as (value, kind, *args)."""

    def __init__(self, template, *parts):
        assert template.count(SLOT) == len(parts), (template, parts)
        self.template, self.parts = template, list(parts)

    def text(self):
        """The cell as printed before the macros (each SLOT filled with its rendered number)."""
        out = self.template
        for value, kind, *args in self.parts:
            out = out.replace(SLOT, render(dict(kind=kind, args=list(args)), value), 1)
        return out


def letters(i, width=2):
    """0 -> 'aa', 1 -> 'ab', ..., 26 -> 'ba': a row code made of letters (macro names carry no digits)."""
    out = ''
    for _ in range(width):
        out = chr(ord('a') + i % 26) + out
        i //= 26
    assert i == 0, 'too many rows'
    return out


class Cells:
    """The macros of one table. put() registers one number and returns its macro as printed in the fragment;
    cell() does so for every SLOT of a Cell. Names are prefix + name (+ 'A', 'B', ... for a cell of several
    numbers)."""

    def __init__(self, prefix):
        self.prefix, self.cells = prefix, {}

    def put(self, name, value, kind, *args, note='', sources=None):
        full = self.prefix + name
        assert NAME.match(full), full
        assert full not in self.cells, f'duplicate table macro {full}'
        fmt = dict(kind=kind, args=list(args))
        self.cells[full] = dict(value=value, fmt=fmt, text=render(fmt, value), note=note, sources=list(sources or []))
        return '\\' + full + '{}'

    def cell(self, name, c, note='', sources=None):
        """The fragment text of Cell c: its template with a macro in place of each number."""
        if isinstance(c, str):                          # a literal cell without numbers ('--', '')
            assert not re.search(r'\d', c), c
            return c
        out = c.template
        many = len(c.parts) > 1
        for j, (value, kind, *args) in enumerate(c.parts):
            sub = name + (chr(ord('A') + j) if many else '')
            out = out.replace(SLOT, self.put(sub, value, kind, *args, note=note, sources=sources), 1)
        return out


def expand(tex, texts):
    """Replace every macro \\n<Name> (with an optional {}) of the table fragment by its text (texts: name -> text)."""
    return re.sub(r'\\(n[A-Z][A-Za-z]*)(\{\})?', lambda m: texts[m.group(1)], tex)
