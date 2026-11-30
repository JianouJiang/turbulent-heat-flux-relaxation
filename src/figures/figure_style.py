"""Shared style, saving and self-checks of the figures of the paper (src/figures/figNN_*.py).

Every figure is drawn at its printed size: one column of REVTeX 4.2 two-column (246 pt) or the page width
(510 pt), so that all text is at caption size (REVTeX sets captions in \\small, 9 pt for a 10 pt paper). The PDF is
vector with embedded TrueType fonts, so that its text can be extracted with pdftotext.

`save(fig, name, ...)` writes output/figures/<name>.pdf (HEATFLUX_OUTPUT, or the folder named by HEATFLUX_FIGURES)
and beside it a record <name>.checks.json with the result of four checks run on the drawn figure:
  * legend clearance: for every legend, the number of drawn data elements (line segments, markers, scatter
    points, error bars, filled bands) whose displayed extent intersects the legend box, after clipping each to its
    axes. Artists given the gid 'background' (full-width reference bands) are reported but not counted;
  * text size: the font size of every visible text element (tick labels, axis labels, legends, annotations);
  * text inside the canvas: every visible text element lies inside the figure;
  * text fit by ink (text_fit.py): no text touches another text, a frame or the data, and no text leaves its panel.
src/figures/check_figures.py collects the records of all figures.

Colour: a categorical palette checked for colour-vision-deficiency separation of adjacent pairs (the first three
slots for all pairs). Beyond three series a marker shape or line style is always added, and a legend is always
present, so that identity never rests on colour alone. Magnitudes (the Reynolds number) use one sequential hue.

Results are read from results/ (HEATFLUX_RESULTS) through `load_json` and `load_npz`.
"""
from pathlib import Path
import json
import os
import sys

os.environ.setdefault('MPLBACKEND', 'Agg')
import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import colors as mcolors  # noqa: E402
from matplotlib.collections import Collection, LineCollection, PathCollection, PolyCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Polygon, Rectangle  # noqa: E402
from matplotlib.text import Text  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
SRC = HERE.parent
ROOT = SRC.parent
for _p in (str(SRC), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import channel_moments as C  # noqa: E402

RESULTS = C.OUT
# HEATFLUX_FIGURES writes the PDF and its record elsewhere, for example to compare a changed script with the
# figures already made
FIGDIR = Path(os.environ['HEATFLUX_FIGURES']) if os.environ.get('HEATFLUX_FIGURES') else C.OUTPUT / 'figures'

PT = 1 / 72.27
COLUMN = 246 * PT          # inches, REVTeX 4.2 \columnwidth (two-column)
PAGE = 510 * PT            # inches, REVTeX 4.2 \textwidth
FONT = 9.0                 # pt, caption size

INK = '#0b0b0b'
INK2 = '#52514e'
MUTED = '#8a8985'
GRID = '#dcdcd8'
BAND = '#e9e9e6'
SERIES = ('#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948')
MARKERS = ('o', 's', '^', 'D', 'v', 'P', 'X', '<')
LINESTYLES = ('-', '--', '-.', ':', (0, (5, 1.5, 1, 1.5, 1, 1.5)), (0, (1, 1)))


# Closure colours and markers are shared across all panels. Each closure also has a legend entry.
CLOSURES = {
    'DNS': ('DNS', INK, 'o'),
    'REL-CONST': ('relaxation, two rate constants', '#2a78d6', 'o'),
    'REL-CONV': (r'relaxation, rate profiles $r_0(y)$', '#f87966', 's'),
    'REL-ONE': (r'relaxation, rate profiles $r_0(y)$', '#f87966', 's'),
    # The coefficient profiles c(y+) and uniform-heating rate profiles r0(y) are separate variants.
    'COEF-PROF': (r'relaxation, coefficient profiles $c(y^+)$', '#ac731a', 'd'),
    'REL': ('relaxation, rates of the uniform member', '#16b09b', '^'),
    'REL-LAW': (r'relaxation, rate $2.3\,\varepsilon/\langle uu\rangle$', '#16b09b', 'v'),
    'REL-BUDGET': ('relaxation, rates from the velocity budgets', '#16b09b', '^'),
    'ALG': ('relaxation without advection', '#853900', 'D'),
    'QUAD': ('quadratic algebraic form', '#c182fc', 'X'),
    'GGDH': ('gradient diffusion, calibrated', '#cc177d', 'h'),
    'GGDH-0.3': (r'gradient diffusion, $C_\theta = 0.3$', '#cc177d', 'P'),
    'EDD': ('eddy diffusivity, calibrated', '#6f1fa7', '<'),
    'EDD-PRT': (r'eddy diffusivity, $Pr_t = 0.85$', '#6f1fa7', '>'),
    'EDD-PRTPROF': (r'eddy diffusivity, $Pr_t$ profile', '#106f4c', '<'),
    'LAM': ('mean velocity, no turbulent flux', INK2, 'x'),
    'SHEAR': ('conduction in a linear shear', MUTED, '+'),
}
# Scalar families: the heated wall and the volumetric source are physical heating; the prescribed profiles a device.
FAMILIES = {
    'm1': ('$m = 1$', SERIES[0], 'o'),
    'm6': ('$m = 6$', SERIES[1], 's'),
    'wall': ('heated wall', SERIES[7], 'D'),
    'source': ('volumetric source', SERIES[2], '^'),
    'other': ('other profiles', MUTED, '.'),
}


def sequential(n, lo=0.38, hi=0.95):
    """n steps of one hue (blue), light to dark, for an ordered magnitude such as Re_tau."""
    cmap = plt.get_cmap('Blues')
    return [mcolors.to_hex(cmap(v)) for v in np.linspace(lo, hi, n)]


def setup():
    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': ['STIXGeneral', 'DejaVu Serif'], 'mathtext.fontset': 'stix',
        'font.size': FONT, 'axes.labelsize': FONT, 'axes.titlesize': FONT, 'xtick.labelsize': FONT,
        'ytick.labelsize': FONT, 'legend.fontsize': FONT, 'figure.titlesize': FONT,
        'legend.title_fontsize': FONT,
        'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'text.color': INK,
        'xtick.color': INK2, 'ytick.color': INK2, 'xtick.labelcolor': INK, 'ytick.labelcolor': INK,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
        'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.size': 1.6, 'ytick.minor.size': 1.6,
        'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
        'lines.linewidth': 1.0, 'lines.markersize': 3.6, 'lines.markeredgewidth': 0.7,
        'legend.frameon': False, 'legend.handlelength': 1.8, 'legend.handletextpad': 0.4,
        'legend.borderaxespad': 0.3, 'legend.labelspacing': 0.25, 'legend.columnspacing': 0.9,
        'axes.grid': False, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 600,
        'figure.dpi': 150, 'axes.prop_cycle': matplotlib.cycler(color=list(SERIES)),
    })


setup()


LETTER_DX = -2.0   # pt: right edge of a panel letter from the left frame
LETTER_DY = 7.5    # pt: bottom of a panel letter above the top frame, clear of a y tick label at the top of the axis


def panel_label(ax, letter, dx=LETTER_DX, dy=LETTER_DY):
    """'(a)' above the upper-left corner of the axes, at caption size.

    The letter is placed by an offset in points from the corner, not by a fraction of the axes, so that it stands
    clear of the top tick label of the y axis in every panel; src/figures/text_fit.py checks it.
    """
    from matplotlib.transforms import ScaledTranslation
    tr = ax.transAxes + ScaledTranslation(dx / 72.0, dy / 72.0, ax.figure.dpi_scale_trans)
    return ax.text(0.0, 1.0, f'({letter})', transform=tr, ha='right', va='bottom', fontsize=FONT)


def empty_panel(ax, message):
    """A panel whose data are not available: drawn empty and marked with a message."""
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linestyle((0, (3, 2))); s.set_edgecolor(MUTED)
    ax.text(0.5, 0.5, message, transform=ax.transAxes, ha='center', va='center', fontsize=FONT, color=INK2,
            wrap=True)


def background(artist):
    """Mark a full-width reference band or line as background, so that the legend check does not count it."""
    try:
        artist.set_gid('background')
    except AttributeError:
        for a in artist:
            a.set_gid('background')
    return artist


# ---------------------------------------------------------------------------------------------------------------
# checks

def _clip_segment(p, q, box):
    """Liang-Barsky clip of segment pq to box (x0, y0, x1, y1); returns the clipped segment or None."""
    x0, y0, x1, y1 = box
    dx, dy = q[0] - p[0], q[1] - p[1]
    t0, t1 = 0.0, 1.0
    for pp, qq in ((-dx, p[0] - x0), (dx, x1 - p[0]), (-dy, p[1] - y0), (dy, y1 - p[1])):
        if pp == 0:
            if qq < 0:
                return None
        else:
            t = qq / pp
            if pp < 0:
                if t > t1:
                    return None
                t0 = max(t0, t)
            else:
                if t < t0:
                    return None
                t1 = min(t1, t)
    return (p[0] + t0 * dx, p[1] + t0 * dy), (p[0] + t1 * dx, p[1] + t1 * dy)


def _bbox_tuple(bb, pad=0.0):
    return (bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad)


def _segments_hit(xy, clip, box):
    n = 0
    for p, q in zip(xy[:-1], xy[1:]):
        if not (np.all(np.isfinite(p)) and np.all(np.isfinite(q))):
            continue
        c = _clip_segment(p, q, clip)
        if c is not None and _clip_segment(c[0], c[1], box) is not None:
            n += 1
    return n


def _points_hit(xy, clip, box, radius):
    n = 0
    bx = (box[0] - radius, box[1] - radius, box[2] + radius, box[3] + radius)
    for p in xy:
        if not np.all(np.isfinite(p)):
            continue
        if clip[0] <= p[0] <= clip[2] and clip[1] <= p[1] <= clip[3] and bx[0] <= p[0] <= bx[2] and bx[1] <= p[1] <= bx[3]:
            n += 1
    return n


def _polygon_hit(xy, clip, box):
    """Filled polygon against the box: an edge crossing, a vertex inside, or the box centre inside the polygon."""
    if len(xy) < 3:
        return 0
    closed = np.vstack([xy, xy[:1]])
    if _segments_hit(closed, clip, box):
        return 1
    from matplotlib.path import Path as MPath
    cx, cy = 0.5 * (box[0] + box[2]), 0.5 * (box[1] + box[3])
    inside_clip = clip[0] <= cx <= clip[2] and clip[1] <= cy <= clip[3]
    return int(inside_clip and MPath(closed).contains_point((cx, cy)))


def _data_artists(fig):
    for ax in fig.axes:
        clip = _bbox_tuple(ax.bbox)
        for a in list(ax.lines) + list(ax.collections) + list(ax.patches):
            if not a.get_visible():
                continue
            yield ax, clip, a


def legend_overlaps(fig, renderer):
    legends = [ax.get_legend() for ax in fig.axes if ax.get_legend() is not None] + list(fig.legends)
    report = []
    for li, leg in enumerate(legends):
        bb = leg.get_window_extent(renderer)
        box = _bbox_tuple(bb, pad=-1.0)  # one display unit inside the legend box
        hits, ignored = [], []
        for ax, clip, a in _data_artists(fig):
            label = a.get_label() or type(a).__name__
            n = 0
            if isinstance(a, Line2D):
                xy = a.get_transform().transform(np.column_stack([a.get_xdata(orig=False), a.get_ydata(orig=False)]).astype(float))
                if a.get_linestyle() not in ('None', 'none', '', ' '):
                    n += _segments_hit(xy, clip, box)
                if a.get_marker() not in (None, 'None', 'none', '', ' '):
                    n += _points_hit(xy, clip, box, 0.5 * a.get_markersize() * fig.dpi / 72.0)
            elif isinstance(a, LineCollection):
                for seg in a.get_segments():
                    xy = a.get_transform().transform(np.asarray(seg, float))
                    n += _segments_hit(xy, clip, box)
            elif isinstance(a, PathCollection):
                off = a.get_offset_transform().transform(np.asarray(a.get_offsets(), float))
                sizes = a.get_sizes() if len(a.get_sizes()) else [20.0]
                n += _points_hit(off, clip, box, 0.5 * np.sqrt(float(np.max(sizes))) * fig.dpi / 72.0)
            elif isinstance(a, (PolyCollection, Collection)):
                for path in a.get_paths():
                    xy = a.get_transform().transform(path.vertices)
                    n += _polygon_hit(xy, clip, box)
            elif isinstance(a, Patch):
                xy = a.get_transform().transform(a.get_path().vertices)
                n += _polygon_hit(xy, clip, box)
            if n:
                (ignored if a.get_gid() == 'background' else hits).append(dict(artist=str(label)[:60], elements=int(n)))
        report.append(dict(legend=li, box=[round(float(v), 1) for v in _bbox_tuple(bb)], overlapping=hits,
                           background_only=ignored, clear=not hits))
    return report


def _undrawn_tick_labels(fig):
    """Tick labels at locations outside the view interval exist as visible Text objects but are not drawn."""
    skip = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            span = hi - lo
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                loc = tick.get_loc()
                if loc is None or not (lo - 1e-9 * span <= loc <= hi + 1e-9 * span):
                    skip.update({id(tick.label1), id(tick.label2)})
    return skip


def text_report(fig, renderer):
    sizes, outside = [], []
    W, H = fig.bbox.width, fig.bbox.height
    skip = _undrawn_tick_labels(fig)
    for t in fig.findobj(Text):
        if id(t) in skip or not t.get_visible() or not t.get_text().strip():
            continue
        s = float(t.get_fontsize()); sizes.append(s)
        try:
            bb = t.get_window_extent(renderer)
        except RuntimeError:
            continue
        if bb.x0 < -0.5 or bb.y0 < -0.5 or bb.x1 > W + 0.5 or bb.y1 > H + 0.5:
            outside.append(t.get_text()[:40])
    return dict(n_text=len(sizes), sizes_pt=sorted(set(round(s, 2) for s in sizes)),
                all_at_caption_size=all(abs(s - FONT) < 0.01 for s in sizes), outside_canvas=outside)


def all_text(fig):
    skip = _undrawn_tick_labels(fig)
    return [t.get_text() for t in fig.findobj(Text) if id(t) not in skip and t.get_visible() and t.get_text().strip()]


def save(fig, name, width, sources=(), statement='', pending=()):
    """Draw, check and write output/figures/<name>.pdf and beside it the record <name>.checks.json.

    width: COLUMN or PAGE (inches); the figure must have been created at that width.
    sources: results files read (relative to results/ or to the repository), recorded with their SHA-256.
    statement: what the figure shows, in one sentence (recorded beside the checks).
    pending: panels drawn empty because their data are not available.
    """
    import hashlib
    FIGDIR.mkdir(parents=True, exist_ok=True)
    w, h = fig.get_size_inches()
    assert abs(w - width) < 1e-6, f'figure width {w:.3f} in differs from the printed width {width:.3f} in'
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    checks = dict(figure=name, width_in=round(w, 4), height_in=round(h, 4),
                  width_kind='column' if abs(width - COLUMN) < 1e-6 else 'page',
                  legends=legend_overlaps(fig, renderer), text=text_report(fig, renderer),
                  figure_text=all_text(fig), statement=statement, pending_panels=list(pending))
    checks['legends_clear'] = all(item['clear'] for item in checks['legends'])
    # text fit by ink (text_fit.py); run last: it redraws the figure at its own resolution and restores the
    # resolution of the figure before the PDF is written
    from text_fit import text_fit
    checks['text_fit'] = text_fit(fig)
    src = []
    for s in sources:
        p = Path(s)
        if not p.is_absolute():
            p = RESULTS / s if (RESULTS / s).exists() else ROOT / s
        src.append(dict(file=_shown(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None))
    checks['sources'] = src
    out = FIGDIR / f'{name}.pdf'
    fig.savefig(out, format='pdf', metadata={'Creator': f'src/figures/{Path(sys.argv[0]).name}', 'Producer': None})
    (FIGDIR / f'{name}.checks.json').write_text(json.dumps(checks, indent=1) + '\n')
    plt.close(fig)
    status = 'legends clear' if checks['legends_clear'] else 'LEGEND OVERLAPS DATA'
    tf = checks['text_fit']
    status += '; text fit ' + ('PASS' if tf['passed'] else f"FAIL ({len(tf['conflicts'])} contacts, {len(tf['panel_box'])} outside the panel box)")
    size = 'text at 9 pt' if checks['text']['all_at_caption_size'] else f"TEXT SIZES {checks['text']['sizes_pt']}"
    print(f'{_shown(out)}: {w:.3f} x {h:.3f} in; {status}; {size}; outside canvas {checks["text"]["outside_canvas"]}')
    return checks


def _shown(p):
    """A path as printed and recorded: results/<name> for a results file, relative to the repository otherwise,
    and without the directories for a file elsewhere (a redirected results or output folder)."""
    p = Path(p)
    try:
        return 'results/' + str(p.resolve().relative_to(Path(RESULTS).resolve()))
    except ValueError:
        pass
    try:
        return str(p.resolve().relative_to(ROOT))
    except ValueError:
        return p.name


def load_json(name):
    return json.loads((RESULTS / name).read_text())


def load_recorded(name):
    """A file of the predictions recorded before analysis (data/dns_moments/recorded_predictions/)."""
    return json.loads((C.RECORDED / name).read_text())


def load_npz(name):
    return dict(np.load(RESULTS / name, allow_pickle=False))
