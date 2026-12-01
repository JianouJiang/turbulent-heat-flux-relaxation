"""Scripted checks of the ten figures (output/figures/figNN_*.pdf, written by src/figures/figNN_*.py).

    python3 src/figures/check_figures.py [--out DIR] [--captions DIR]
        -> DIR/figure_checks.{json,md} (default DIR: the figure folder); exit status 1 if any check fails

For every figure:
  1. printed width: the PDF page is one REVTeX 4.2 column (246 pt) or the page width (510 pt) (pdfinfo);
  2. vector: no raster image inside the PDF (pdfimages -list), fonts embedded (pdffonts);
  3. legends clear of data: the record figNN_*.checks.json written by figure_style.save, which tests every legend box
     against every drawn line segment, marker, scatter point, error bar and filled band, clipped to its axes;
  4. text at caption size: every visible text element at 9 pt (same record), and none outside the canvas;
  5. labels: the text of the PDF (pdftotext) holds none of the closure acronyms and case keys of the scripts
     (REL-CONST, dev1, wall_dev, ...) and none of the words the paper does not use for these quantities;
  6. ordinate coverage: a figure script may write into its record an 'ordinate_coverage' entry (every retained value
     of every drawn curve compared with its axis limits, and the sign thresholds inside the axis); if present it must
     report all_inside, and for the figures of COVERAGE_REQUIRED it must be present. The legend check clips artists to
     their axes and cannot see a curve cut off by an axis limit; this check can;
  7. text fit: the record's 'text_fit' entry written by src/figures/text_fit.py must report passed: no text or legend
     whose ink comes within 1 pt of another text, a legend, a frame or a tick mark, within 2 pt of data, or within
     3 pt of a panel letter, and no text or legend anchored in a panel that crosses its frame.
The figure captions are part of the manuscript, not of this repository. When a folder of captions figNN.tex is given
(--captions or HEATFLUX_CAPTIONS), three caption checks are added: the caption has under 150 words after the number
macros are expanded from results/numbers.json and every macro it uses is defined there; it holds none of the labels
of check 5; and every numeral typed in it outside a macro or a citation is a design value or a count listed for that
figure in CAPTION_DESIGN_VALUES, with the reason (a measured result typed by hand fails).
"""
from pathlib import Path
import argparse
import json
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]   # this folder and src/
import figure_style as S  # noqa: E402

FIGDIR = S.FIGDIR
NUMBERS = S.RESULTS / 'numbers.json'
COVERAGE_REQUIRED = {'04': 'the caption reads the sign of each part from the +-90 degree thresholds',
                     '03': 'panel (d) draws every selected height inside the displayed abscissa (no ceiling cuts the departure)'}

SEARCHED = ['generalization', 'generalize', 'generalisation', 'alignment', 'projection', 'projected', 'rotated',
            'rotation', 'A_P', 'cos Φ', 'return term', 'matched-profile', 'target profile withheld',
            'refinement restart', 'transfer error', 'sink', 'held-out', 'frozen']
INTERNAL = ['REL-CONST', 'REL-CONV', 'REL-ONE', 'REL-LAW', 'REL', 'ALG', 'QUAD', 'EDD-PRT', 'EDD', 'GGDH-PUB', 'LAM',
            'R1', 'R2', 'R3', 'R4', 'R5', 'R6', 'R7', 'F1_A', 'F1_B', 'wall_dev', 'wall_ref', 'kh2', 'TODO', 'placeholder']
INTERNAL_RE = [r'\bdev\d', r'\bref\d', r'\bsrc_k', r'_k\d', r'\bk0p\d']
EXCEPTIONS = [r'generalized gradient-diffusion hypothesis', r'heat sink']
INFLECT = r'(?:s|es|ed|d|ing)?'
OLD_LABEL_RE = r'conventional\s+rate\s+profiles?'      # check 11 (DC2)
WIDTHS = {'column': 246.0 * 72 / 72.27, 'page': 510.0 * 72 / 72.27}   # TeX points (1/72.27 in) as PDF points (1/72 in)


def old_label(text):
    """Check 11: occurrences of the old closure label, white space normalised and hyphenated line breaks joined."""
    t = re.sub(r'-\s*\n\s*', '', text)
    t = re.sub(r'\s+', ' ', t)
    return [m.group(0) for m in re.finditer(OLD_LABEL_RE, t, flags=re.I)]


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True).stdout


# Table I calls the first physical realization R1. Permit its three printed uses
# in the approved scale, velocity-slice caption and named long-wave run only.
PRINTED_REALIZATION = {('01', 'drawing'): 'Shared R1 slice',
                       ('01', 'caption'): 'centred on the R1 velocity slice',
                       ('07', 'caption'): 'long-wave R1 at'}


def vocabulary(text, location=None):
    phrase = PRINTED_REALIZATION.get(location)
    t = text.replace(phrase, phrase.replace('R1', 'first realization')) if phrase else text
    for e in EXCEPTIONS:
        t = re.sub(e, ' ', t, flags=re.I)
    t = re.sub(r'“[^”]*”', ' ', t)           # quotations of other authors are exempt
    hits = []
    for w in SEARCHED:
        pat = r'(?<![\w-])' + re.escape(w).replace(r'\ ', r'\s+') + INFLECT + r'(?![\w-])'
        hits += [m.group(0) for m in re.finditer(pat, t, flags=re.I)]
    internal = []
    for w in INTERNAL:
        pat = r'(?<![\w-])' + re.escape(w) + r'(?![\w-])'
        internal += [m.group(0) for m in re.finditer(pat, t)]
    for pat in INTERNAL_RE:
        internal += [m.group(0) for m in re.finditer(pat, t)]
    return hits, internal


# Numerals that may be typed in a caption: design values of the simulations (Reynolds numbers, wavenumbers, heights,
# profile indices, averaging blocks), recorded tolerances and published constants, and counts. Anything else must be
# a macro of results/numbers.json. Filled per figure; the reason is printed in the report.
CAPTION_DESIGN_VALUES = {
    '01': {'180': 'design: Re_tau = 180 of the production runs', '2': 'design: heating wavenumber kh = 2',
           '1': 'design: prescribed profile index m = 1',

           '0': 'symbol: subscript of the conventional rate r_0; design: kh = 0, uniform heating (panel (a), DC20)'},
    '02': {'180': 'design: Re_tau = 180 of the production runs', '395': 'design: Re_tau = 395 of the second run',
           '1': 'design: first averaging block of the second run (blocks 1 to the stated number)',
           '5': 'design: lower edge of the band 5 <= y+ <= 60', '60': 'design: upper edge of the band 5 <= y+ <= 60',
           '17': 'design: first late block of the second run', '32': 'design: last block of the second run'},
    '03': {'5000': 'database label: Re_tau = 5000 case of the Hoyas group', '11': 'symbol: tensor index of phi_11',
           '395': 'design: Re_tau = 395 (database label of the worked example and of the second run)',
           '15': 'design: reporting height y+ = 15 of the worked example', '5': 'design: lower edge of the layer 5 <= y+ <= 30',
           '30': 'design: upper edge of the layer 5 <= y+ <= 30', '180': 'design: Re_tau = 180 of the production runs',
           '36': 'design: the first 36 h/u_tau of averaging of the second run'},
    '04': {'2': 'design: heating wavenumber kh = 2', '180': 'design: Re_tau = 180 of the production runs',
           '1': 'design: prescribed profile index m = 1',
           '90': 'definition of the sign test: beyond +-90 degrees from minus the flux a part supplies flux',
           '6': 'design: prescribed profile index m = 6', '5': 'design: lower edge of the band 5 <= y+ <= 60',
           '60': 'design: upper edge of the band 5 <= y+ <= 60'},
    '05': {'180': 'design: Re_tau = 180 of the production runs', '4': 'design: prescribed profile index m = 4',
           '2': 'design: heating wavenumber kh = 2'},
    '06': {'395': 'design: Re_tau = 395 of the second run', '180': 'design: Re_tau = 180 of the production runs',
           '95': 'definition: 95% block-bootstrap half-width', '9': 'design: heating wavenumber kh = 9',
           '13': 'design: heating wavenumber kh = 13', '1': 'recorded statement: the bound written for kh >= 1',
           '36': 'design: the first 36 h/u_tau of averaging of the second run'},
    '07': {'180': 'design: Re_tau = 180 of the production runs', '395': 'design: Re_tau = 395 of the second run',
           '5': 'design: lower edge of the band 5 <= y+ <= 60 (and profile index m = 5)', '60': 'design: upper edge of the band 5 <= y+ <= 60',
           '2': 'design: heating wavenumber kh = 2',
           '1': 'unit: exponent of m s^-1 in the friction velocity of the mm axis'},
    '08': {'95': 'definition: 95% DNS phase half-width', '180': 'design: Re_tau = 180 of the production runs',
           '2': 'design: heating wavenumber kh = 2',
           '0': 'symbol: subscript of r_0 in the closure label "the rate profiles r_0(y)"'},
    '09': {'2': 'design: heating wavenumber kh = 2', '4': 'design: heating wavenumber kh = 4'},
    '10': {'180': 'design: Re_tau = 180 of the calibration runs', '5000': 'database label: highest Re_tau of the targets',
           '0.3': 'published constant C_theta = 0.3 of gradient diffusion', '0.85': 'published constant Pr_t = 0.85',
           '24': 'design: 24 variants by construction (eight calibration cases times three holding heights)',
           '90': 'design: height y+ = 90 beyond which the profiles are held', '60': 'design: alternative holding height y+ = 60'},
}


def typed_numerals(caption):
    """Numerals in a caption outside number macros, citations and labels: [(numeral, context)]."""
    t = re.sub(r'(?<!\\)%.*', ' ', caption)
    t = re.sub(r'\\n[A-Z][A-Za-z]*', ' MACRO ', t)
    t = re.sub(r'\\(?:cite[tp]?|citealp|ref|label|eqref)\{[^}]*\}', ' CITE ', t)
    # The conventional rate's zero subscript identifies a variable. Other numerals remain under test.
    t = re.sub(r'(?<![A-Za-z])r_0(?![A-Za-z0-9])', ' LOCALRATE ', t)
    out = []
    for m in re.finditer(r'(?<![A-Za-z\\])\d+(?:[.,]\d+)?', t):
        out.append((m.group(0), re.sub(r'\s+', ' ', t[max(0, m.start() - 30):m.end() + 12])))
    return out


def expand(caption, numbers):
    used = re.findall(r'\\(n[A-Z][A-Za-z]*)', caption)
    missing = sorted({u for u in used if u not in numbers})
    text = re.sub(r'\\(n[A-Z][A-Za-z]*)', lambda m: numbers.get(m.group(1), {}).get('text', '??'), caption)
    return text, sorted(set(used)), missing


def words(tex):
    t = re.sub(r'(?<!\\)%.*', ' ', tex)
    t = re.sub(r'\$[^$]*\$', ' X ', t)                     # an inline formula counts as one word
    t = re.sub(r'\\(?:ensuremath|emph|textit|textbf|mathrm|text)\{([^{}]*)\}', r'\1', t)
    t = re.sub(r'\\[A-Za-z]+\*?(\[[^\]]*\])?', ' ', t)
    t = re.sub(r'[{}~]', ' ', t)
    return [w for w in t.split() if re.search(r'[A-Za-z0-9]', w)]


def first_sentence(tex):
    t = re.sub(r'\s+', ' ', tex.strip())
    m = re.search(r'(.+?[.;])(\s|$)', t)
    return m.group(1) if m else t[:200]


def check_figure(pdf, numbers, capdir=None, captions_final=False):
    name = pdf.stem
    num = re.match(r'fig(\d\d)', name).group(1)
    side = json.loads((FIGDIR / f'{name}.checks.json').read_text()) if (FIGDIR / f'{name}.checks.json').exists() else None
    info = run(['pdfinfo', str(pdf)])
    m = re.search(r'Page size:\s+([\d.]+) x ([\d.]+) pts', info)
    w, h = (float(m.group(1)), float(m.group(2))) if m else (None, None)
    kind = min(WIDTHS, key=lambda k: abs(WIDTHS[k] - w)) if w else None
    width_ok = w is not None and abs(WIDTHS[kind] - w) < 0.6          # within 0.6 PDF point of 246 or 510 TeX points
    images = [l for l in run(['pdfimages', '-list', str(pdf)]).splitlines()[2:] if l.strip()]
    fonts = [l for l in run(['pdffonts', str(pdf)]).splitlines()[2:] if l.strip()]
    fonts_embedded = all(' yes ' in f'{l} ' for l in fonts) if fonts else True
    text = run(['pdftotext', '-raw', str(pdf), '-'])
    hits, internal = vocabulary(text, (num, 'drawing'))
    pdf_old = old_label(text)
    cap_path = capdir / f'fig{num}.tex' if capdir is not None else None
    cap = cap_path.read_text() if cap_path is not None and cap_path.exists() else ''
    cap_text, used, missing = expand(cap, numbers)
    cap_words = len(words(cap_text))
    cap_hits, cap_internal = vocabulary(cap_text, (num, 'caption'))
    allowed = CAPTION_DESIGN_VALUES.get(num, {})
    typed = typed_numerals(cap)
    typed_unlisted = [dict(numeral=v, context=c) for v, c in typed if v not in allowed]
    r = dict(figure=name, pdf=S._shown(pdf), width_pt=w, height_pt=h, width_kind=kind, width_ok=width_ok,
             raster_images=len(images), fonts_embedded=fonts_embedded,
             legends_clear=bool(side and side['legends_clear']),
             legend_details=[l for l in (side or {}).get('legends', []) if not l['clear']],
             text_at_caption_size=bool(side and side['text']['all_at_caption_size']),
             text_sizes_pt=(side or {}).get('text', {}).get('sizes_pt'),
             text_outside_canvas=(side or {}).get('text', {}).get('outside_canvas'),
             pdf_searched_words=hits, pdf_internal_labels=internal, pdf_old_closure_label=pdf_old,
             caption_old_closure_label=old_label(cap_text) if cap else [], captions_final=captions_final,
             caption=cap_path.name if cap else None, caption_words=cap_words,
             caption_under_150=bool(cap) and cap_words < 150, caption_macros=used, caption_macros_missing=missing,
             caption_searched_words=cap_hits, caption_internal_labels=cap_internal,
             caption_first_sentence=first_sentence(cap_text) if cap else '',
             caption_typed_numerals=[dict(numeral=v, reason=allowed.get(v, '')) for v, _ in typed],
             caption_typed_unlisted=typed_unlisted,
             text_fit=(side or {}).get('text_fit', {}).get('passed') if (side or {}).get('text_fit') else None,
             text_fit_contacts=[f"{c['kind']}: {c['first']} x {c['second']}" for c in (side or {}).get('text_fit', {}).get('conflicts', [])]
             + [f"outside its panel: {c['item']}" for c in (side or {}).get('text_fit', {}).get('panel_box', [])],
             statement=(side or {}).get('statement', ''), pending_panels=(side or {}).get('pending_panels', []),
             sources=(side or {}).get('sources', []))
    cov = (side or {}).get('ordinate_coverage')
    r['ordinate_coverage'] = None if cov is None else dict(
        all_inside=bool(cov.get('all_inside')), thresholds_inside=bool(cov.get('thresholds_inside', True)),
        curves=len(cov.get('panels', [])), outside=[f"({c['panel']}) {c['curve']}" for c in cov.get('panels', []) if not c.get('inside')],
        margin_fraction=cov.get('margin_fraction'))
    r['ordinate_coverage_required'] = num in COVERAGE_REQUIRED
    fails = []
    for key, label in (('width_ok', 'printed width'), ('fonts_embedded', 'fonts embedded'),
                       ('legends_clear', 'legends clear of data'), ('text_at_caption_size', 'text at 9 pt')):
        if not r[key]:
            fails.append(label)
    if capdir is not None and not r['caption_under_150']:
        fails.append('caption under 150 words' if cap else f'no caption {cap_path.name} in the caption folder')
    if r['text_fit'] is None:
        fails.append('no text-fit record (figure saved before src/figures/text_fit.py)')
    elif not r['text_fit']:
        fails.append(f"text fit: {len(r['text_fit_contacts'])} contacts {r['text_fit_contacts'][:3]}")
    if r['raster_images']:
        fails.append(f'{r["raster_images"]} raster image(s)')
    if r['text_outside_canvas']:
        fails.append('text outside canvas')
    if hits or cap_hits:
        fails.append(f'words not used for these quantities {sorted(set(hits + cap_hits))}')
    if internal or cap_internal:
        fails.append(f'internal labels {sorted(set(internal + cap_internal))}')
    if pdf_old:
        fails.append(f'old closure label in the figure file {pdf_old}')
    if captions_final and r['caption_old_closure_label']:
        fails.append(f"old closure label in the caption {r['caption_old_closure_label']}")
    if missing:
        fails.append(f'undefined macros {missing}')
    if typed_unlisted:
        fails.append(f'typed numerals not listed as design values {[u["numeral"] for u in typed_unlisted]}')
    if side is None:
        fails.append('no checks record (figure not saved through figure_style.save)')
    if r['ordinate_coverage'] is None and r['ordinate_coverage_required']:
        fails.append('no ordinate-coverage record (required for this figure)')
    elif r['ordinate_coverage'] is not None and not (r['ordinate_coverage']['all_inside'] and r['ordinate_coverage']['thresholds_inside']):
        fails.append(f"ordinate cuts off retained data {r['ordinate_coverage']['outside']} or a threshold")
    r['fails'] = fails
    r['pass'] = not fails
    return r


def main():
    ap = argparse.ArgumentParser(description='checks of the figures in the figure folder')
    ap.add_argument('--out', default=None, help='folder of figure_checks.{json,md} (default: the figure folder)')
    ap.add_argument('--captions', default=os.environ.get('HEATFLUX_CAPTIONS'),
                    help='folder of the captions figNN.tex (optional; the captions are not part of the repository)')
    ap.add_argument('--captions-final', action='store_true', help='check closure terminology in the supplied captions')
    args = ap.parse_args()
    capdir = Path(args.captions) if args.captions else None
    numbers = json.loads(NUMBERS.read_text())['entries'] if NUMBERS.exists() else {}
    pdfs = sorted(p for p in FIGDIR.glob('fig[0-9][0-9]_*.pdf'))
    rows = [check_figure(p, numbers, capdir, args.captions_final) for p in pdfs]
    found = {re.match(r'fig(\d\d)', p.stem).group(1) for p in pdfs}
    missing_figs = [f'{i:02d}' for i in range(1, 11) if f'{i:02d}' not in found]
    out = Path(args.out) if args.out else FIGDIR; out.mkdir(parents=True, exist_ok=True)
    payload = dict(script='src/figures/check_figures.py', captions_checked=capdir is not None, figures=rows,
                   missing_figures=missing_figs, all_pass=all(r['pass'] for r in rows) and not missing_figs)
    (out / 'figure_checks.json').write_text(json.dumps(payload, indent=1, ensure_ascii=False) + '\n')
    L = ['# Figure checks (src/figures/check_figures.py)', '',
         '| Figure | Width | Vector, fonts | Legends clear | Text 9 pt | Text fit | Caption words | Labels (PDF + caption) | Pending panels | Result |',
         '|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        voc = 'clean' if not (r['pdf_searched_words'] or r['caption_searched_words'] or r['pdf_internal_labels'] or r['caption_internal_labels']) else \
            f"{sorted(set(r['pdf_searched_words'] + r['caption_searched_words'] + r['pdf_internal_labels'] + r['caption_internal_labels']))}"
        L.append(f"| {r['figure']} | {r['width_kind']} ({r['width_pt'] * 72.27 / 72:.1f} TeX pt) | {'no raster' if not r['raster_images'] else str(r['raster_images']) + ' raster'}, "
                 f"{'embedded' if r['fonts_embedded'] else 'NOT embedded'} | {'yes' if r['legends_clear'] else 'NO'} | "
                 f"{'yes' if r['text_at_caption_size'] else r['text_sizes_pt']} | {'yes' if r['text_fit'] else 'NO'} | {r['caption_words']} | {voc} | "
                 f"{'; '.join(r['pending_panels']) or 'none'} | {'PASS' if r['pass'] else 'FAIL: ' + '; '.join(r['fails'])} |")
    if missing_figs:
        L += ['', f'Figures not produced: {", ".join(missing_figs)}.']
    L += ['', '## Old closure label "conventional rate profiles"', '',
          f"Captions {'fail' if args.captions_final else 'are checked when supplied'}.", '']
    for r in rows:
        L.append(f"- **{r['figure']}**: figure file {len(r['pdf_old_closure_label'])}, caption {len(r['caption_old_closure_label'])}")
    L += ['', '## Numerals typed in the captions (design values and counts; every measured number is a macro)', '']
    for r in rows:
        listed = '; '.join(f"{t['numeral']} ({t['reason'] or 'NOT LISTED'})" for t in r['caption_typed_numerals']) or 'none'
        L.append(f"- **{r['figure']}**: {listed}")
    L += ['', '## Ordinate coverage (check 6: every retained value of every drawn curve inside its axis, thresholds inside)', '']
    for r in rows:
        oc = r['ordinate_coverage']
        if oc is None:
            L.append(f"- **{r['figure']}**: {'NO RECORD (required)' if r['ordinate_coverage_required'] else 'no record (not required)'}")
        else:
            L.append(f"- **{r['figure']}**: {oc['curves']} curves, all inside: {oc['all_inside']}, thresholds inside: {oc['thresholds_inside']}, "
                     f"margin {oc['margin_fraction']} of the axis span; outside: {oc['outside'] or 'none'}")
    L += ['', '## What each figure shows, and the first sentence of its caption (when captions are checked)', '']
    for r in rows:
        L += [f"- **{r['figure']}** — {r['statement']}"] + ([f"  - caption opens: {r['caption_first_sentence']}"] if r['caption'] else [])
    (out / 'figure_checks.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L[:len(rows) + 6]))
    print('ALL PASS' if payload['all_pass'] else 'SOME CHECKS FAIL')
    sys.exit(0 if payload['all_pass'] else 1)


if __name__ == '__main__':
    main()
