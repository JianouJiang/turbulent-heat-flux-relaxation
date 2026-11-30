"""Text-fit check of the figures: no text may overflow its panel box or touch a tick label, another text, the frame
or the data.

The rule is tested on the drawn matplotlib figure by ink, not by layout boxes: every item is drawn alone on an empty
canvas of the figure's size at FIT_DPI and its ink pixels are kept; two items conflict when their ink comes closer
than the clearance. The items are

  text    every drawn text element that is not part of a legend: tick labels (of every axes, including secondary
          axes and colour bars), axis labels, titles, panel letters, annotations and other in-panel texts;
  legend  every legend, drawn whole (its texts, markers and line samples): a legend may not collide with itself;
  frame   the visible spines and drawn tick marks of one axes;
  data    every visible line, collection, patch and image of an axes, and the arrows of annotations; artists given the
          gid 'background' (full-width reference bands, the grey gap band) are not counted.

Pairs tested: text and legend against every other text and legend, against every frame and against every data item
(an annotation's text is not tested against its own arrow). In addition, a text or legend anchored inside an axes
with a visible frame must lie inside that frame (its layout box within FIT_BOX_TOL_PT of the frame): the panel-box
rule. Tick labels outside the view interval are not drawn by matplotlib and are not counted.

    text_fit(fig) -> dict(conflicts=[...], panel_box=[...], n_text, n_legend, n_frame, n_data, dpi, clearance_pt,
                          passed)

Called by figure_style.save, which writes the result into the record <name>.checks.json beside the figure under
'text_fit'; src/figures/check_figures.py fails a figure whose text fit did not pass.
"""
import re

import numpy as np
from matplotlib.legend import Legend
from matplotlib.text import Annotation, Text
from scipy import ndimage

FIT_DPI = 300.0          # resolution of the ink test (dots per inch)
FIT_CLEAR_PT = 1.0       # required clearance between the ink of a text and another text, a legend or a frame (pt);
                         # at 0.5 pt a curve that visibly touches a parenthesis of Fig. 1(c) passes (gap 2 px at 300 dpi)
FIT_CLEAR_DATA_PT = 2.0  # ... between a text or legend and data: the word 'gap' of Fig. 5(a) visibly touches its
                         # curve at about 1 pt from it
FIT_CLEAR_LETTER_PT = 3.0  # ... between a panel letter and any other text or legend: a letter 1.5 pt above a tick
                         # label (10^1 below '(b)' of Fig. 10) visibly sits on it
FIT_TEXT_ALPHA = 0.3     # a pixel is ink of a text or legend if its alpha exceeds this
FIT_OTHER_ALPHA = 0.1    # ... of a frame or data item
FIT_MIN_PIXELS = 3       # pixels of contact counted as a conflict (single anti-aliasing pixels are not)
FIT_BOX_TOL_PT = 0.5     # panel-box rule tolerance (pt)


def _all_axes(fig):
    out = []

    def add(ax):
        if ax in out:
            return
        out.append(ax)
        for c in getattr(ax, 'child_axes', []):
            add(c)
    for ax in fig.axes:
        add(ax)
    return out


def _axes_drawn(ax):
    return ax.get_visible() and ax.axison


def _ticks_in_view(axis):
    lo, hi = sorted(axis.get_view_interval())
    span = hi - lo
    for tick in axis.get_major_ticks() + axis.get_minor_ticks():
        loc = tick.get_loc()
        yield tick, loc is not None and (lo - 1e-9 * span <= loc <= hi + 1e-9 * span)


def _axis_texts(ax):
    """Texts drawn by the two axes of ax: (drawn, not drawn) sets of ids."""
    drawn, undrawn = set(), set()
    axes_on = _axes_drawn(ax)
    for axis in (ax.xaxis, ax.yaxis):
        for t in (axis.label, axis.offsetText):
            (drawn if axes_on and axis.get_visible() else undrawn).add(id(t))
        for tick, inview in _ticks_in_view(axis):
            for t in (tick.label1, tick.label2):
                (drawn if axes_on and axis.get_visible() and inview and tick.get_visible() else undrawn).add(id(t))
    return drawn, undrawn


def _names(fig, axes):
    names = {}
    for i, ax in enumerate(axes):
        letter = next((t.get_text().strip() for t in ax.texts if re.fullmatch(r'\([a-z]\)', t.get_text().strip())), None)
        ylab = ax.get_ylabel().replace('\n', ' ')[:28]
        names[ax] = f'axes {i}' + (f' {letter}' if letter else '') + (f' [{ylab}]' if ylab else '')
    return names


def _text_role(t, fig, axes, names):
    for a in axes:   # tick labels and axis labels carry no .axes in matplotlib 3.10: search every axis

        if t is a.xaxis.label:
            return f'x label of {names[a]}'
        if t is a.yaxis.label:
            return f'y label of {names[a]}'
        for axis, which in ((a.xaxis, 'x'), (a.yaxis, 'y')):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if t is tick.label1 or t is tick.label2:
                    return f'{which} tick label of {names[a]}'
    return 'figure text' if t.axes is None else f'text in {names.get(t.axes, "axes")}'


def _ink(renderer, draw, thr):
    """Draw one item alone; return (x0, y0, mask) of its ink, cropped to the ink, in buffer rows (top down)."""
    renderer.clear()
    draw(renderer)
    alpha = np.asarray(renderer.buffer_rgba())[..., 3]
    ink = alpha > int(round(thr * 255))
    rows = np.flatnonzero(ink.any(axis=1))
    if rows.size == 0:
        return None
    cols = np.flatnonzero(ink.any(axis=0))
    y0, y1, x0, x1 = rows[0], rows[-1] + 1, cols[0], cols[-1] + 1
    return (int(x0), int(y0), ink[y0:y1, x0:x1].copy())


def _contact(a, b, r):
    """Number of ink pixels of b within r pixels of the ink of a."""
    ax0, ay0, am = a
    bx0, by0, bm = b
    x0, y0 = max(ax0 - r, bx0), max(ay0 - r, by0)
    x1, y1 = min(ax0 + am.shape[1] + r, bx0 + bm.shape[1]), min(ay0 + am.shape[0] + r, by0 + bm.shape[0])
    if x1 <= x0 or y1 <= y0:
        return 0
    # a, padded by r, on the region
    pad = np.zeros((y1 - y0 + 2 * r, x1 - x0 + 2 * r), bool)
    sx0, sy0 = x0 - r, y0 - r                     # origin of the padded region
    ix0, iy0 = max(ax0, sx0), max(ay0, sy0)
    ix1, iy1 = min(ax0 + am.shape[1], x1 + r), min(ay0 + am.shape[0], y1 + r)
    if ix1 > ix0 and iy1 > iy0:
        pad[iy0 - sy0:iy1 - sy0, ix0 - sx0:ix1 - sx0] = am[iy0 - ay0:iy1 - ay0, ix0 - ax0:ix1 - ax0]
    yy, xx = np.ogrid[-r:r + 1, -r:r + 1]
    dil = ndimage.binary_dilation(pad, structure=(xx * xx + yy * yy) <= r * r)[r:r + (y1 - y0), r:r + (x1 - x0)]
    reg = bm[y0 - by0:y1 - by0, x0 - bx0:x1 - bx0]
    return int(np.count_nonzero(dil & reg))


def text_fit(fig):
    """Run the ink test on fig (already laid out); returns the report described in the module docstring."""
    dpi0 = fig.dpi
    fig.set_dpi(FIT_DPI)
    try:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        return _text_fit(fig, renderer)
    finally:
        fig.set_dpi(dpi0)
        fig.canvas.draw()


def _text_fit(fig, renderer):
    H = int(renderer.height)
    px = lambda pt: max(1, int(round(pt * FIT_DPI / 72.0)))  # noqa: E731
    r_text, r_data, r_letter = px(FIT_CLEAR_PT), px(FIT_CLEAR_DATA_PT), px(FIT_CLEAR_LETTER_PT)
    r = max(r_text, r_data, r_letter)
    tol = FIT_BOX_TOL_PT * FIT_DPI / 72.0
    axes = _all_axes(fig)
    names = _names(fig, axes)
    drawn_axis, undrawn_axis = set(), set()
    for ax in axes:
        d, u = _axis_texts(ax)
        drawn_axis |= d
        undrawn_axis |= u
    legends = [l for l in fig.findobj(Legend) if l.get_visible()]
    legend_children = set()
    for leg in legends:
        for t in list(leg.texts) + [leg.get_title()]:
            legend_children.add(id(t))
    items = []      # dict(kind, name, ink, bbox, anchor_ax, obj, letter)

    def visible_chain(t):
        ax = t.axes
        return t.get_visible() and (ax is None or ax.get_visible())

    # texts
    for t in fig.findobj(Text):
        if id(t) in legend_children or id(t) in undrawn_axis:
            continue
        if not visible_chain(t) or not t.get_text().strip():
            continue
        if isinstance(t, Annotation):
            def draw(rr, t=t):
                Text.draw(t, rr)
        else:
            def draw(rr, t=t):
                t.draw(rr)
        ink = _ink(renderer, draw, FIT_TEXT_ALPHA)
        if ink is None:
            continue
        bb = t.get_window_extent(renderer)
        anchor_ax = None
        if t.axes is not None and id(t) not in drawn_axis and _frame_visible(t.axes):
            try:   # the anchor of the text (for an annotation, of its text, xyann in its text coordinates)
                xy = t.get_transform().transform(t.get_unitless_position())
            except Exception:  # noqa: BLE001
                xy = None
            if xy is not None and _inside(t.axes.bbox, xy, 1.0):
                anchor_ax = t.axes
        items.append(dict(kind='text', name=f"text '{t.get_text().strip()[:30]}' ({_text_role(t, fig, axes, names)})",
                          ink=ink, bbox=bb, anchor_ax=anchor_ax, obj=t,
                          letter=bool(re.fullmatch(r'\([a-z]\)', t.get_text().strip()))))
    # legends
    for i, leg in enumerate(legends):
        ink = _ink(renderer, leg.draw, FIT_TEXT_ALPHA)
        if ink is None:
            continue
        bb = leg.get_window_extent(renderer)
        parent = leg.axes if leg.axes is not None and leg.axes in axes else None
        anchor_ax = parent if parent is not None and _frame_visible(parent) and _inside(parent.bbox, ((bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2), 1.0) else None
        first = next((t.get_text() for t in leg.texts), '')[:24]
        where = names[parent] if parent is not None else 'figure'
        items.append(dict(kind='legend', name=f"legend {i} ('{first}...', {where})", ink=ink, bbox=bb, anchor_ax=anchor_ax, obj=leg))
    n_text = sum(1 for it in items if it['kind'] == 'text')
    n_legend = len(items) - n_text
    others = []
    # frames
    for ax in axes:
        if not _axes_drawn(ax):
            continue

        def draw(rr, ax=ax):
            for sp in ax.spines.values():
                if sp.get_visible():
                    sp.draw(rr)
            for axis in (ax.xaxis, ax.yaxis):
                if not axis.get_visible():
                    continue
                for tick, inview in _ticks_in_view(axis):
                    if inview and tick.get_visible():
                        for ln in (tick.tick1line, tick.tick2line):
                            if ln.get_visible():
                                ln.draw(rr)
        ink = _ink(renderer, draw, FIT_OTHER_ALPHA)
        if ink is not None:
            others.append(dict(kind='frame', name=f'frame and tick marks of {names[ax]}', ink=ink, obj=ax))
    # data
    for ax in axes:
        if not ax.get_visible():
            continue
        arts = list(ax.lines) + list(ax.collections) + list(ax.patches) + list(ax.images)
        for a in arts:
            if not a.get_visible() or a.get_gid() == 'background' or (a.get_alpha() is not None and a.get_alpha() == 0):
                continue
            ink = _ink(renderer, a.draw, FIT_OTHER_ALPHA)
            if ink is not None:
                lab = a.get_label() if a.get_label() and not a.get_label().startswith('_') else type(a).__name__
                others.append(dict(kind='data', name=f'data {lab[:40]} ({names[ax]})', ink=ink, obj=a))
        for t in ax.texts:
            if isinstance(t, Annotation) and t.arrow_patch is not None and t.get_visible():
                ink = _ink(renderer, t.arrow_patch.draw, FIT_OTHER_ALPHA)
                if ink is not None:
                    others.append(dict(kind='data', name=f'annotation arrow ({names[ax]})', ink=ink, obj=t.arrow_patch,
                                       annotation=t))
    for a in list(fig.lines) + list(fig.patches):
        if a.get_visible() and a.get_gid() != 'background':
            ink = _ink(renderer, a.draw, FIT_OTHER_ALPHA)
            if ink is not None:
                others.append(dict(kind='data', name=f'figure artist {type(a).__name__}', ink=ink, obj=a))
    n_frame = sum(1 for o in others if o['kind'] == 'frame')
    n_data = len(others) - n_frame

    def boxes_near(a, b, r):
        ax0, ay0, am = a['ink']
        bx0, by0, bm = b['ink']
        return not (ax0 - r > bx0 + bm.shape[1] or bx0 > ax0 + am.shape[1] + r or
                    ay0 - r > by0 + bm.shape[0] or by0 > ay0 + am.shape[0] + r)

    conflicts = []
    textish = items
    for i, a in enumerate(textish):
        for b in textish[i + 1:]:
            rr = r_letter if (a.get('letter') or b.get('letter')) else r_text
            if boxes_near(a, b, rr):
                n = _contact(a['ink'], b['ink'], rr)
                if n >= FIT_MIN_PIXELS:
                    conflicts.append(dict(kind=f"{a['kind']}-{b['kind']}", first=a['name'], second=b['name'], pixels=n,
                                          clearance_pt=round(rr * 72.0 / FIT_DPI, 2)))
        for o in others:
            if o.get('annotation') is not None and o['annotation'] is a.get('obj'):
                continue
            rr = r_data if o['kind'] == 'data' else r_text
            if boxes_near(a, o, rr):
                n = _contact(a['ink'], o['ink'], rr)
                if n >= FIT_MIN_PIXELS:
                    conflicts.append(dict(kind=f"{a['kind']}-{o['kind']}", first=a['name'], second=o['name'], pixels=n,
                                          clearance_pt=round(rr * 72.0 / FIT_DPI, 2)))
    panel_box = []
    for it in items:
        ax = it['anchor_ax']
        if ax is None:
            continue
        bb, fb = it['bbox'], ax.bbox
        over = max(fb.x0 - bb.x0, bb.x1 - fb.x1, fb.y0 - bb.y0, bb.y1 - fb.y1)
        if over > tol:
            panel_box.append(dict(item=it['name'], frame=names[ax], overflow_pt=round(over * 72.0 / FIT_DPI, 2)))
    return dict(dpi=FIT_DPI, clearance_pt=FIT_CLEAR_PT, clearance_data_pt=FIT_CLEAR_DATA_PT,
                clearance_letter_pt=FIT_CLEAR_LETTER_PT, min_pixels=FIT_MIN_PIXELS, box_tolerance_pt=FIT_BOX_TOL_PT,
                n_text=n_text, n_legend=n_legend, n_frame=n_frame, n_data=n_data, canvas_px=[int(renderer.width), H],
                conflicts=conflicts, panel_box=panel_box, passed=not conflicts and not panel_box)


def _frame_visible(ax):
    return _axes_drawn(ax) and any(sp.get_visible() for sp in ax.spines.values())


def _inside(bbox, xy, margin):
    return bbox.x0 + margin < xy[0] < bbox.x1 - margin and bbox.y0 + margin < xy[1] < bbox.y1 - margin
