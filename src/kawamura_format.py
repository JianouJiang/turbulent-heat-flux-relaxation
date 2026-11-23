"""Reader of the text files of the Kawamura laboratory channel-flow DNS database (Tokyo University of Science).

Source: http://www.rs.tus.ac.jp/~t2lab/db/poi/poi.html
Terms, quoted from every file header: "The data base may be used without
notification to the author's laboratory with reference given below."  The files
are not redistributed with this repository; data/fetch_public_data.py downloads them.

The files are plain text with named tables.  A table is introduced either by a
line beginning "Budget of <name> :" followed by a column header, or, inside
section 5, by a bare column header line whose first token is "j".  Data rows
follow until the first line that is not numeric.

Nothing in this module computes a physical quantity; it only parses.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

_NUM = re.compile(r"^\s*[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?\s")


def _is_data_row(line: str) -> bool:
    if not line.strip():
        return False
    toks = line.split()
    if len(toks) < 2:
        return False
    for t in toks:
        try:
            float(t.replace("D", "E").replace("d", "e"))
        except ValueError:
            return False
    return True


def _read_rows(lines, start):
    rows = []
    i = start
    while i < len(lines):
        if _is_data_row(lines[i]):
            rows.append([float(t.replace("D", "E").replace("d", "e")) for t in lines[i].split()])
            i += 1
        elif rows:
            break
        else:
            i += 1
            if i - start > 5:
                break
    if not rows:
        return np.zeros((0, 0)), i
    width = max(len(r) for r in rows)
    rows = [r for r in rows if len(r) == width]
    return np.asarray(rows, dtype=float), i


def parse(path):
    """Return {table_name: (column_names, array)}.

    Statistics tables from section 5 are named after their column header, e.g.
    'stats:y+,t_mean+,t_rms+,ut+'.  Budget tables are named 'budget:<quantity>'.
    """
    text = Path(path).read_text(errors="replace")
    lines = text.splitlines()
    tables = {}
    i = 0
    pending_budget = None
    while i < len(lines):
        line = lines[i]
        m = re.match(r"^\s*Budget of\s+(\S+)\s*:", line)
        if m:
            pending_budget = m.group(1).strip()
            i += 1
            continue
        toks = line.split()
        looks_like_header = (
            len(toks) >= 2
            and not _is_data_row(line)
            and any(t.startswith("y+") or t == "y+" for t in toks)
        )
        if looks_like_header:
            cols = [t.rstrip(".") for t in toks]
            arr, j = _read_rows(lines, i + 1)
            if arr.size:
                if pending_budget is not None:
                    name = f"budget:{pending_budget}"
                    pending_budget = None
                else:
                    name = "stats:" + ",".join(cols)
                # a budget table has no 'j' index column; a stats table does
                if len(cols) == arr.shape[1] - 1 and cols[0] != "j":
                    cols = ["j"] + cols
                tables[name] = (cols, arr)
                i = j
                continue
        i += 1
    return tables


def scalar_meta(path):
    """Re_tau and Pr as declared in section 4 of the file.

    Section 4 only: the reference list in section 2 contains sentences such as
    "through DNS up to Re_tau = 640", which a whole-file search picks up in
    preference to the case's own value.
    """
    text = Path(path).read_text(errors="replace")
    cut = text.find("4. Conditions")
    section4 = text[cut:] if cut >= 0 else text
    out = {}
    m = re.search(r"Re_tau\s*=\s*([0-9.eE+-]+)", section4)
    if m:
        out["Re_tau_declared"] = float(m.group(1))
    m = re.search(r"^\s*Pr\s*=\s*([0-9.eE+-]+)", section4, flags=re.M)
    if m:
        out["Pr_declared"] = float(m.group(1))
    m = re.search(r"Re_bulk\s*=\s*([0-9.eE+-]+)", text)
    if m:
        out["Re_bulk"] = float(m.group(1))
    m = re.search(r"^\s*Nu\s*=\s*([0-9.eE+-]+)", text, flags=re.M)
    if m:
        out["Nu"] = float(m.group(1))
    m = re.search(r"thermal boundary condition is ([^.]+)\.", text)
    if m:
        out["thermal_bc"] = " ".join(m.group(1).split())
    return out


def get(tables, *keywords):
    """First table whose name contains every keyword."""
    for name, (cols, arr) in tables.items():
        if all(k in name for k in keywords):
            return cols, arr
    return None, None


def column(tables, table_keywords, col_name):
    cols, arr = get(tables, *table_keywords)
    if cols is None:
        return None
    for k, c in enumerate(cols):
        if c == col_name:
            return arr[:, k]
    return None
