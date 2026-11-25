"""Reader of the channel-flow DNS database of the Kasagi laboratory (THTLAB, University of Tokyo).

Kasagi, Tomita & Kuroda (1992): DNS of a plane channel with uniform heat flux on both walls, Re_tau = 150,
Pr = 0.71; thermal file CH122_PG.WL1 and the file of its velocity field CH12__PG.WL1. The files are plain text
wrapped in a little HTML. Each table starts with a header line whose first two fields are `j` and `y+`, followed by
rows `j  y+  v1 v2 ...`. Several table titles of the original are images that did not survive as text, so the
tables are addressed by their order within the file and by their column names, and the identification is checked
against the physics: the sign convention of each heat-flux budget is established from the published moments
(`detect_budget_sign`), and the grouping of the pressure terms of the wall-normal budget is decided from the data.

The licence of the files reads: "All rights are reserved by the computors of each data base. No part of the data
described herein may be represented or otherwise used in any form without fully referring to this data base and the
literature cited at the end of the data base." The files are not redistributed with this repository;
data/fetch_public_data.py downloads them into reference_data/kasagi_thtlab/.
"""
import hashlib
import html
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import public_databases  # noqa: E402

RAW = public_databases.KASAGI

Y_PLUS_MIN = 30.0                      # band of the sign detection: 30 <= y+ <= 0.3 Re_tau
Y_DELTA_MAX = 0.3
SIGN_DETECTION_MAX_RELERR = 0.15       # a budget whose sign cannot be established to this accuracy is refused

KASAGI_THERMAL = {
    'CH122_PG.WL1': {'Pr': 0.71, 'ref': 'Kasagi, Tomita & Kuroda 1992'},
    'CH122_PG.WL2': {'Pr': 0.025, 'ref': 'Kasagi & Ohtsubo 1993'},
}
KASAGI_VELOCITY = 'CH12__PG.WL1'       # named by the thermal files themselves

_HDR = re.compile(r'^\s*j\s+y\+\s*(?P<cols>.*)$')
_NUM = re.compile(r'^\s*(\d+)\s+([-+0-9.eEdD]+)((?:\s+[-+0-9.eEdD]+)*)\s*$')


def strip_html(text):
    return html.unescape(re.sub(r'<[^>]*>', '', text))


def read(path):
    return strip_html(Path(path).read_text(encoding='latin-1'))


def _tofloat(tok):
    try:
        return float(tok.replace('D', 'E').replace('d', 'e'))
    except ValueError:
        return np.nan


def tables(text):
    """Every `j y+ ...` table of the file, in order of appearance.

    Returns a list of dicts with `header` (the column string), `columns` (its whitespace-split names, often
    incomplete because the original used images for symbols), `array` of shape (n, 1 + ncols) whose first column is
    y+, and `line` (the 1-based line number of the header)."""
    out = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        m = _HDR.match(lines[i])
        if not m:
            i += 1
            continue
        rows, j = [], i + 1
        while j < len(lines):
            mn = _NUM.match(lines[j])
            if not mn:
                if lines[j].strip() == '':
                    j += 1
                    continue
                break
            rows.append([_tofloat(mn.group(2))] + [_tofloat(t) for t in mn.group(3).split()])
            j += 1
        if len(rows) >= 20:
            width = max(len(r) for r in rows)
            arr = np.full((len(rows), width), np.nan)
            for r, row in enumerate(rows):
                arr[r, :len(row)] = row
            out.append({'header': m.group('cols').strip(), 'columns': m.group('cols').split(), 'array': arr,
                        'line': i + 1, 'n_rows': len(rows), 'n_cols': width})
        i = max(j, i + 1)
    return out


def meta(text):
    """Re_tau, Pr and provenance, read from the condition block of the file."""
    d = {}
    m = re.search(r'Re_tau\s*=\s*[^=]*=\s*([0-9.]+)', text)
    if m:
        d['Re_tau_declared'] = float(m.group(1))
    m = re.search(r'^\s*Pr\s*=\s*([0-9.]+)\s*$', text, re.M)
    if m:
        d['Pr_declared'] = float(m.group(1))
    m = re.search(r'Re_bulk\s*=\s*[^=]*=\s*([0-9.]+)', text)
    if m:
        d['Re_bulk'] = float(m.group(1))
    m = re.search(r'Code Number:\s*(\S+)', text)
    if m:
        d['code_number'] = m.group(1)
    m = re.search(r'Computors:\s*(.+)', text)
    if m:
        d['computors'] = m.group(1).strip()
    m = re.search(r'Test Case:\s*(.+)', text)
    if m:
        d['test_case'] = m.group(1).strip()
    d['thermal_bc'] = ('uniform wall heat flux on both walls' if 'iso-flux' in text or 'iso flux' in text
                       else 'not stated in the file header')
    return d


def load_file(name):
    p = RAW / name
    if not p.is_file():
        raise FileNotFoundError(f'{p} is missing: run `python3 -I data/fetch_public_data.py kasagi` first')
    txt = read(p)
    return {'name': name, 'path': p, 'text': txt, 'meta': meta(txt), 'tables': tables(txt)}


def detect_budget_sign(P_file, P_from_moments, band):
    """+1 if the tabulated budget is that of the signed quantity, -1 if of its negative, decided by which choice
    reproduces the production computed from the published second moments; the relative error of the better choice
    is returned so that a case whose convention cannot be established is refused."""
    sc = np.max(np.abs(np.asarray(P_from_moments)[band]))
    if not np.isfinite(sc) or sc <= 0:
        return 0, float('nan')
    e_plus = float(np.max(np.abs((P_file - P_from_moments)[band])) / sc)
    e_minus = float(np.max(np.abs((-P_file - P_from_moments)[band])) / sc)
    return (1, e_plus) if e_plus <= e_minus else (-1, e_minus)


def _col(tab, y, j):
    """Column j (1-based among the value columns) of a table, on the grid y."""
    a = tab['array']
    return np.interp(y, a[:, 0], a[:, j])


def load_kasagi_case(name):
    """Profiles and heat-flux budgets of one thermal file with its velocity partner, in wall units.

    The five terms of each flux budget (production P, transport N, pressure term Phi, dissipation eps, imbalance
    Res = P + Phi + eps + N; the archive publishes no residual) carry the sign established from the moments. The
    whole temperature-pressure-gradient correlation is grouped with the dissipation and the pressure diffusion with
    the transport: the thermal file CH122_PG.WL1 lists the full correlation in the pressure column of its wall-normal
    budget, CH122_PG.WL2 the scrambling part only, and which of the two a file lists is decided from the data."""
    th = load_file(name)
    ve = load_file(KASAGI_VELOCITY)
    tt, vt_ = th['tables'], ve['tables']

    t_mean, t_rms = tt[0], tt[1]
    ut_tab, vt_tab, diff_tab = tt[4], tt[5], tt[6]
    bud_ut, bud_vt, bud_pres = tt[9], tt[10], tt[11]
    if 'u_rms*t_rms' not in ut_tab['header'] or 'v_rms*t_rms' not in vt_tab['header']:
        raise SystemExit(f'{name}: heat-flux correlation tables not where expected')
    if 'T-dp/dx' not in bud_ut['header'] or 't-dp/dy' not in bud_vt['header']:
        raise SystemExit(f'{name}: flux-budget tables not where expected')
    if bud_pres['header'].split()[:3] != ['t-dp/dy', 'p.Diff.', 'p-dt/dy']:
        raise SystemExit(f'{name}: pressure-split table not where expected')

    y = t_mean['array'][:, 0]
    T = t_mean['array'][:, 1]
    trms = _col(t_rms, y, 1)
    uT = _col(ut_tab, y, 1)
    vT = -_col(vt_tab, y, 1)              # the table publishes -<vt>+
    alfa_t = _col(diff_tab, y, 2)

    vel, shear = vt_[0], vt_[1]
    if 'u_rms' not in vel['header'] or '-uv' not in shear['header']:
        raise SystemExit('velocity tables not where expected')
    U = _col(vel, y, 1)
    uu = _col(vel, y, 2) ** 2
    vv = _col(vel, y, 3) ** 2
    ww = _col(vel, y, 4) ** 2
    uv = -_col(shear, y, 1)
    k = 0.5 * (uu + vv + ww)
    kbud = vt_[9]
    if kbud['columns'][:2] != ['Diss', 'Prod']:
        raise SystemExit('k budget not where expected')
    eps = -_col(kbud, y, 1)               # the Diss column is negative

    Re_tau = float(th['meta']['Re_tau_declared'])
    Pr = KASAGI_THERMAL[name]['Pr']
    if abs(Pr - float(th['meta'].get('Pr_declared', Pr))) > 1e-9:
        raise SystemExit(f'{name}: Prandtl number disagrees with the file header')

    dUdy = (1.0 - y / Re_tau) + uv        # exact total-stress identity
    dTdy_fd = np.gradient(T, y, edge_order=2)
    dTdy_alfa = np.where(alfa_t != 0, -vT / np.where(alfa_t == 0, 1.0, alfa_t), np.nan)

    band = (y >= Y_PLUS_MIN) & (y <= Y_DELTA_MAX * Re_tau)
    if band.sum() < 5:
        band = (y >= Y_PLUS_MIN) & (y <= 0.5 * Re_tau)

    P_u_file = _col(bud_ut, y, 1)
    P_v_file = _col(bud_vt, y, 1)
    s_u, e_u = detect_budget_sign(P_u_file, -uv * dTdy_fd - vT * dUdy, band)
    s_v, e_v = detect_budget_sign(P_v_file, -vv * dTdy_fd, band)
    if s_u == 0 or s_v == 0 or not (e_u < SIGN_DETECTION_MAX_RELERR and e_v < SIGN_DETECTION_MAX_RELERR):
        return {'case': name, 'status': 'budget_sign_not_established', 'sign_relerr_uT': e_u, 'sign_relerr_vT': e_v}

    P_uT = s_u * P_u_file
    eps_uT = s_u * _col(bud_ut, y, 2)
    Phi_uT = s_u * _col(bud_ut, y, 3)
    N_uT = s_u * (_col(bud_ut, y, 4) + _col(bud_ut, y, 5))
    P_vT = s_v * P_v_file
    eps_vT = s_v * _col(bud_vt, y, 2)
    Phi_vT = s_v * _col(bud_vt, y, 3)
    N_vT = s_v * (_col(bud_vt, y, 4) + _col(bud_vt, y, 5))
    Res_uT = P_uT + Phi_uT + eps_uT + N_uT

    # the pressure table splits t-dp/dy = p.Diff + p-dt/dy: the full correlation is pressure diffusion (transport)
    # plus pressure scrambling; which of the two the budget column lists is decided from the data
    p_full = s_v * _col(bud_pres, y, 1)
    p_diff_vT = s_v * _col(bud_pres, y, 2)
    p_scr = s_v * _col(bud_pres, y, 3)
    sc = float(np.max(np.abs(Phi_vT[band])))
    d_full = float(np.max(np.abs((Phi_vT - p_full)[band])) / sc)
    d_scr = float(np.max(np.abs((Phi_vT - p_scr)[band])) / sc)
    split_closure = float(np.max(np.abs((p_full - p_diff_vT - p_scr)[band])) / sc)
    if min(d_full, d_scr) > 0.10 or max(d_full, d_scr) < 3.0 * min(d_full, d_scr):
        return {'case': name, 'status': 'pressure_convention_not_established',
                'distance_to_full': d_full, 'distance_to_scrambling': d_scr}
    budget_lists = 'full_correlation' if d_full < d_scr else 'scrambling_only'
    if budget_lists == 'scrambling_only':
        Phi_vT_full, N_vT_full = Phi_vT + p_diff_vT, N_vT - p_diff_vT
    else:
        Phi_vT_full, N_vT_full = Phi_vT, N_vT
    Phi_vT_scr, N_vT_scr = Phi_vT_full - p_diff_vT, N_vT_full + p_diff_vT
    Phi_vT, N_vT = Phi_vT_full, N_vT_full
    Res_vT = P_vT + Phi_vT + eps_vT + N_vT

    return {
        'case': name, 'status': 'ok', 'database': 'kasagi_thtlab',
        'laboratory': 'University of Tokyo (Kasagi laboratory), THTLAB',
        'flow_partner': KASAGI_VELOCITY, 'velocity_simulation': KASAGI_VELOCITY,
        'reference': KASAGI_THERMAL[name]['ref'],
        'numerical_method': 'Fourier x Fourier x Chebyshev-tau spectral',
        'Re_tau': Re_tau, 'Re_tau_declared': Re_tau, 'Pr': Pr, 'Re_bulk': th['meta'].get('Re_bulk'),
        'thermal_bc': 'uniform heat flux on both walls',
        'budget_sign_uT': int(s_u), 'budget_sign_vT': int(s_v),
        'sign_detection_relerr_uT': e_u, 'sign_detection_relerr_vT': e_v,
        'sha256_thermal': hashlib.sha256(th['path'].read_bytes()).hexdigest(),
        'sha256_flow': hashlib.sha256(ve['path'].read_bytes()).hexdigest(),
        'y': y, 'band': band, 'T': T, 'trms': trms, 'U': U, 'uu': uu, 'vv': vv, 'ww': ww, 'uv': uv, 'k': k,
        'uT': uT, 'vT': vT, 'dUdy': dUdy, 'dTdy_fd': dTdy_fd, 'dTdy_alfa': dTdy_alfa, 'alfa_t': alfa_t, 'eps': eps,
        'P_uT': P_uT, 'N_uT': N_uT, 'Phi_uT': Phi_uT, 'eps_uT': eps_uT, 'Res_uT': Res_uT,
        'P_vT': P_vT, 'N_vT': N_vT, 'Phi_vT': Phi_vT, 'eps_vT': eps_vT, 'Res_vT': Res_vT,
        'Phi_vT_scrambling_only': Phi_vT_scr, 'N_vT_pressure_diffusion': p_diff_vT,
        'N_vT_scrambling_grouping': N_vT_scr,
        'pressure_convention': {
            'budget_column_lists': budget_lists,
            'relative_distance_to_full_correlation': d_full,
            'relative_distance_to_scrambling_part': d_scr,
            'split_identity_closes_to': split_closure,
            'canonical_grouping': 'the whole temperature-pressure-gradient correlation is grouped with the dissipation',
        },
    }
