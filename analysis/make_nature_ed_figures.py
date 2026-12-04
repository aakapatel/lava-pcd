"""Extended Data items for the Nature initial submission (plan/13, Step 4).

Ten items (plus ed8, now a main figure), each a PDF plus a 300 dpi PNG in analysis_out_v10/figures_nature/:

    ed1_site_photos              skylights, interior, FPV frames (rasters)
    ed2_platform_architecture    platform photo, behaviour tree (vector redraw)
    ed3_planner_behaviour        planner screenshots (rasters)
    ed4_deployments              placeholder only (--only ed4); the real item
                                 comes from make_nature_ed4_deployments.py
    ed5_registration_consistency registration validation + consistency screen
    ed6_centreline_morphometry   centreline, sections, sinuosity, aspect ratio
    ed7_dem_validation           ArcticDEM check + orbital-quality profile
    ed8_survey1970               the 1970 survey and the road crossing (now main-text
                                 Fig. 4: make_nature_figures.fig4 calls it with
                                 stem "fig4_survey1970"; not in ITEMS any more)
    ed9_geometry_profiles        ED Fig. 6: centreline plan, cross-section
                                 geometry, overburden profile (file stem
                                 ed9_ is ED Fig. 6; see the manifest)
    ed_table1_missions           mission summary of the two long flights
    ed_table2_planner_params     platform configuration + planner parameters

Nature style for Extended Data (not restyled by the journal): 180 mm wide,
<= 170 mm tall, Nimbus Sans (Helvetica clone) throughout, 7 pt text, 6 pt
ticks, bold 8 pt panel letters, no titles inside panels (the legend carries
the description), RGB. Tables are rendered as images with booktabs rules.

Data: every number comes from analysis_out_v9/ (paper run), the legacy
analysis_out/ transforms that the v9 registration panel already compares
against, analysis_out_ed/mission_evidence.json (mission table) and
analysis_out/planner_params.json (planner table). Plotting code follows the
v9 panel functions in make_ed_figures.py, make_dem_validation_figure.py,
survey1970_compare.figure() and make_figures.fig_morphometry(); the loaders
and geometry helpers are imported from those modules, not copied.

Run (repo root):
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python \
        analysis/make_nature_ed_figures.py [--only ed5,ed_table1]
"""
from __future__ import annotations

import csv
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# The v9 (orthometric) run is the paper run; the imported modules read their
# inputs from these variables at import time, so they are fixed before import.
os.environ.setdefault("ANALYSIS_OUT", str(ROOT / "analysis_out_v14"))
os.environ.setdefault("ROOF_DEM_PCD", "maps/aerial_isn16_ortho_dem.pcd")
os.environ.setdefault("EDFIG_SHELL_PCD", str(ROOT / "maps/flf_30cm_ed_ortho.pcd"))
os.environ.setdefault("EDFIG_SECT_PCD", str(ROOT / "maps/flf_10cm_ed_ortho.pcd"))
os.environ.setdefault("EDFIG_AERIAL_PCD", str(ROOT / "maps/aerial_isn16_ortho_10cm.pcd"))
os.environ.setdefault("SHOWCASE_TUBE_PCD", str(ROOT / "maps/flf_10cm_ed_ortho.pcd"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
from matplotlib.patches import Ellipse, Patch, Rectangle  # noqa: E402
from matplotlib.textpath import TextToPath  # noqa: E402
from PIL import Image  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import behaviour_tree as bt  # noqa: E402
import make_ed_figures as edf  # noqa: E402
import orbital_dem_test as odt  # noqa: E402
import survey1970_compare as s70  # noqa: E402
from make_figures import skylight_bands, load_roof  # noqa: E402

OUT = Path(os.environ["ANALYSIS_OUT"])
OUT_LEGACY = ROOT / "analysis_out"          # 4-DOF baseline + Ed transforms
OUT_ED = ROOT / "analysis_out_ed"           # mission_evidence.json
OUT10 = ROOT / "analysis_out_v10"           # ceiling_offset_stations.py outputs
FIGS = ROOT / "analysis_out_v10" / "figures_nature"
RASTERS = Path(os.environ.get("ED_RASTER_DIR", str(
    ROOT.parent / "_Nature__Autonomous_aerial_reconnaissance_of_a_basaltic_"
    "lava_tube_reveals_interior_morphology_and_roof_thickness_distribution_"
    "for_planetary_subsurface" / "figures")))
Image.MAX_IMAGE_PIXELS = None

MM = 1.0 / 25.4
W_MM = 180.0
ELEV = "Elevation (m a.s.l., ISH2004)"
if edf.ELEV_LABEL != "elevation (m a.s.l., ISH2004)":
    raise RuntimeError(f"unexpected datum label {edf.ELEV_LABEL!r}; "
                       "this script is written for the v9 orthometric run")
C = edf.C
CLASS_COLOUR = edf.CLASS_COLOUR
# matplotlib's own default categorical colours, used in place of the
# shared Okabe-Ito palette (C, CLASS_COLOUR) for the specific panels asked
# for in this pass: ED 4's lines and markers, ED 5's centreline, ED 6's
# survey comparisons and ED 7's baseline/HiRISE/LROC lines. C and
# CLASS_COLOUR are left as they are everywhere else, including the panels
# of this same item that were not named.
MPL = dict(blue="#1f77b4", orange="#ff7f0e", green="#2ca02c")
MPL_CYCLE = [MPL["blue"], MPL["orange"], MPL["green"], "#d62728", "#9467bd",
            "#8c564b", "#e377c2", "#7f7f7f"]
# the four station classes (cons_column_stat, cons_classification, both in
# ED 4), in matplotlib's default cycle instead of CLASS_COLOUR's Okabe-Ito
# greens/vermillion/pink
ED4_CLASS_COLOUR = {"intact": MPL["green"], "skylight": MPL["orange"],
                    "multipass": "#7f7f7f", "inconsistent": "#d62728"}
FONT = "Nimbus Sans"
# the overburden analysis' own systematic registration uncertainty, drawn
# as the +/-1.5 m band on Fig. 2c (make_nature_figures.ceiling_consistency_panel)
PN = json.loads((OUT / "paper_numbers.json").read_text())

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [FONT],
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.0, "ytick.major.size": 2.0,
    "xtick.major.pad": 2.0, "ytick.major.pad": 2.0,
    "axes.labelpad": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.handlelength": 1.5,
    "legend.borderaxespad": 0.3, "legend.handletextpad": 0.5,
    "lines.linewidth": 0.9,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": FONT,
    "mathtext.it": f"{FONT}:italic", "mathtext.bf": f"{FONT}:bold",
    "mathtext.default": "it", "mathtext.cal": FONT,
    "figure.dpi": 100, "savefig.dpi": 300,
})
LETTER_KW = dict(fontsize=8, fontweight="bold", ha="left", va="bottom")


# ----------------------------------------------------------------------
# generic helpers
# ----------------------------------------------------------------------
def new_fig(h_mm: float):
    if h_mm > 170.0 + 1e-6:
        raise ValueError(f"figure height {h_mm} mm exceeds 170 mm")
    return plt.figure(figsize=(W_MM * MM, h_mm * MM))


def ax_mm(fig, x, y, w, h):
    """Axes at (x, y) mm from the top-left corner, w x h mm."""
    fw, fh = fig.get_size_inches() / MM
    return fig.add_axes([x / fw, 1 - (y + h) / fh, w / fw, h / fh])


def load_png(name: str) -> np.ndarray:
    im = Image.open(RASTERS / name)
    if im.mode == "RGBA":            # flatten onto white; the PDF is RGB
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im, mask=im.split()[3])
        im = bg
    return np.asarray(im.convert("RGB"))


def letter_below_axes(fig, ax, h_mm, letter, desc=None):
    """Bold letter and regular descriptor just below one axes' own box
    (not the figure), on its own transform so a later fig.set_size_inches
    + _refit_axes carries them along with it. The baseline clears its own
    cap height (~2 mm at 8 pt)."""
    anchor = (0.0, -2.8 / h_mm)
    t = ax.text(*anchor, letter, transform=ax.transAxes, clip_on=False,
               va="baseline", **{k: v for k, v in LETTER_KW.items() if k != "va"})
    if desc:
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        x1_disp = t.get_window_extent(renderer=r).x1
        x_axes = ax.transAxes.inverted().transform((x1_disp + 1.0 * MM * fig.dpi, 0))[0]
        ax.text(x_axes, anchor[1], desc, transform=ax.transAxes, clip_on=False,
               fontsize=7, fontweight="normal", ha="left", va="baseline")


def image_panel(fig, name, x, y, w, h=None, letter=None, desc=None, min_dpi=300.0,
                max_dpi=600.0):
    """Place a raster at exact size (mm) and check its resolution. Rasters
    above max_dpi at the final size are resampled (Lanczos) to keep the PDF
    within upload limits; nothing is ever upsampled."""
    img = load_png(name)
    ph, pw = img.shape[:2]
    if h is None:
        h = w * ph / pw
    dpi = pw / (w * MM)
    if dpi < min_dpi:
        raise ValueError(f"{name}: {dpi:.0f} dpi at {w:.0f} mm (< {min_dpi})")
    if dpi > max_dpi:
        f = max_dpi / dpi
        img = np.asarray(Image.fromarray(img).resize(
            (int(round(pw * f)), int(round(ph * f))), Image.LANCZOS))
        dpi = img.shape[1] / (w * MM)
    ax = ax_mm(fig, x, y, w, h)
    ax.imshow(img, interpolation="none", aspect="auto")
    ax.set_axis_off()
    if letter:
        # below the raster, on white, never on the image (see letter_below_axes)
        letter_below_axes(fig, ax, h, letter, desc)
    print(f"    {name}: {w:.1f} x {h:.1f} mm, {dpi:.0f} dpi")
    return ax, h


def place_letters(fig, items):
    """items: (axes or [axes], letter, descriptor). Bold 8 pt letter and
    regular 7 pt descriptor, same baseline, at the bottom-left of each
    panel's tight bbox (ticks and axis labels included, so the pair
    clears an x-axis label when there is one). Call after layout is
    final."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fw, fh = fig.get_size_inches() * fig.dpi
    fw_in, fh_in = fig.get_size_inches()
    for item in items:
        ax, ch = item[0], item[1]
        desc = item[2] if len(item) > 2 else None
        axes = ax if isinstance(ax, (list, tuple)) else [ax]
        bb = None
        for a in axes:
            b = a.get_tightbbox(r)
            bb = b if bb is None else matplotlib.transforms.Bbox.union([bb, b])
        xb = bb.x0 / fw
        # the baseline must clear its own cap height (~2 mm at 8 pt bold)
        yb = bb.y0 / fh - 2.8 * MM / fh_in
        t = fig.text(xb, yb, ch, va="baseline", **{k: v for k, v in LETTER_KW.items()
                                                    if k != "va"})
        if desc:
            fig.canvas.draw()
            bb_l = t.get_window_extent(renderer=r)
            fig.text(bb_l.x1 / fw + 1.0 * MM / fw_in, yb, desc, fontsize=7,
                     fontweight="normal", ha="left", va="baseline")


def assert_letters_clear(fig, axes_list):
    """Every letter and descriptor placed by place_letters, and every
    in-panel annotation or text label (a median/RMS note, a "5% screen
    threshold" callout, and the like) drawn by any panel in axes_list,
    must sit clear of every OTHER axes' own tight bounding box (ticks,
    axis labels and its legend included, since a legend can sit outside
    the bare axes via bbox_to_anchor and still be real content nothing
    else may cover). A letter is placed just outside its own panel's
    tight bbox by construction, and an in-panel annotation is naturally
    inside its own panel's tight bbox, so neither ever trips the check
    against its own panel; any overlap this finds is a genuine collision
    with a neighbour. Call once, after place_letters, right before
    save()."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = []
    for ax in axes_list:
        bb = ax.get_tightbbox(renderer=r)
        leg = ax.get_legend()
        if leg is not None:
            bb = matplotlib.transforms.Bbox.union([bb, leg.get_window_extent(renderer=r)])
        boxes.append((ax, bb))
    bad = []
    # figure-level letters and descriptors: checked against every panel
    for t in fig.texts:
        tb = t.get_window_extent(renderer=r)
        for ax, bb in boxes:
            if matplotlib.transforms.Bbox.intersection(tb, bb) is not None:
                bad.append((t.get_text(), ax))
    # each panel's own in-panel annotations/labels: checked against every
    # OTHER panel (an annotation is expected, and allowed, to sit inside
    # the axes that drew it)
    for ax_owner in axes_list:
        for t in ax_owner.texts:
            tb = t.get_window_extent(renderer=r)
            for ax, bb in boxes:
                if ax is ax_owner:
                    continue
                if matplotlib.transforms.Bbox.intersection(tb, bb) is not None:
                    bad.append((t.get_text(), ax))
    if bad:
        raise ValueError(f"letter/descriptor/annotation overlaps an axes area: {bad}")


def freeze_layout(fig):
    fig.canvas.draw()
    fig.set_layout_engine("none")


def save(fig, stem: str):
    import figure_outer_grid as fog
    if os.environ.get("OUTER_REPORT"):
        fog.report_all(fig, label=f"{stem} ")
    FIGS.mkdir(parents=True, exist_ok=True)
    pdf, png = FIGS / f"{stem}.pdf", FIGS / f"{stem}.png"
    fig.savefig(pdf)
    fig.savefig(png, dpi=300, facecolor="white")
    Image.open(png).convert("RGB").save(png, dpi=(300, 300))   # RGB, no alpha
    plt.close(fig)
    w, h = fig.get_size_inches() / MM
    print(f"  {stem}: {w:.0f} x {h:.0f} mm -> {pdf.name}, {png.name}")


def layout(fig, w_pad=1.0, h_pad=4.5, top_mm=4.0, hspace=0.0, wspace=0.02):
    fh = fig.get_size_inches()[1] / MM
    fig.set_layout_engine("constrained")
    fig.get_layout_engine().set(w_pad=w_pad * MM, h_pad=h_pad * MM,
                                hspace=hspace, wspace=wspace,
                                rect=(0, 0, 1, 1 - top_mm / fh))


# ----------------------------------------------------------------------
# table renderer (booktabs look)
# ----------------------------------------------------------------------
_T2P = TextToPath()


def text_width_pt(s: str, size=7.0, bold=False) -> float:
    fp = FontProperties(family=FONT, size=size,
                        weight="bold" if bold else "normal")
    ismath = ("$" in s)
    w, _, _ = _T2P.get_text_width_height_descent(s, fp, ismath=ismath)
    return w


def wrap(s: str, width_pt: float, size=7.0) -> list[str]:
    words, lines, cur = s.split(" "), [], ""
    for w in words:
        t = (cur + " " + w).strip()
        if cur and text_width_pt(t, size) > width_pt:
            lines.append(cur); cur = w
        else:
            cur = t
    if cur:
        lines.append(cur)
    return lines


def draw_table(fig, x, y, w, header, rows, col_w, align=None,
               row_h=3.0, size=7.0, letter=None, section_rows=()):
    """Booktabs table at (x, y) mm, w mm wide. rows: list of cell lists;
    a row whose index is in section_rows is an italic full-width heading.
    Returns the table height in mm."""
    col_w = np.asarray(col_w, float) / np.sum(col_w) * w
    align = align or ["left"] * len(header)
    pad = 1.0                                       # mm inside a cell
    # wrap every cell first so the height is known
    wrapped = []
    for i, row in enumerate(rows):
        if i in section_rows:
            wrapped.append([[row[0]]] + [[""]] * (len(header) - 1)); continue
        wrapped.append([wrap(c, (cw - 2 * pad) * MM * 72, size)
                        for c, cw in zip(row, col_w)])
    n_lines = [max(len(c) for c in r) for r in wrapped]
    h = row_h * (1 + sum(n_lines)) + 2.0            # header + rows + rules
    ax = ax_mm(fig, x, y, w, h)
    ax.set_xlim(0, w); ax.set_ylim(h, 0); ax.set_axis_off()
    xs = np.concatenate([[0], np.cumsum(col_w)])

    def cell(cx, cy, txt, al, **kw):
        if al == "left":
            ax.text(cx + pad, cy, txt, ha="left", va="center", fontsize=size, **kw)
        elif al == "right":
            ax.text(cx - pad, cy, txt, ha="right", va="center", fontsize=size, **kw)
        else:
            ax.text(cx, cy, txt, ha="center", va="center", fontsize=size, **kw)

    def rule(yy, lw):
        ax.plot([0, w], [yy, yy], color="k", lw=lw, solid_capstyle="butt")

    yy = 0.3
    rule(yy, 0.75)
    yc = yy + row_h / 2 + 0.2
    for j, hd in enumerate(header):
        cx = xs[j] if align[j] == "left" else (xs[j + 1] if align[j] == "right"
                                                else (xs[j] + xs[j + 1]) / 2)
        cell(cx, yc, hd, align[j], fontweight="bold")
    yy += row_h + 0.4
    rule(yy, 0.5)
    for i, r in enumerate(wrapped):
        if i in section_rows:
            rule(yy, 0.5) if i > 0 else None
            cell(xs[0], yy + row_h / 2 + 0.2, r[0][0], "left", style="italic")
            yy += row_h
            continue
        for j, lines in enumerate(r):
            cx = xs[j] if align[j] == "left" else (
                xs[j + 1] if align[j] == "right" else (xs[j] + xs[j + 1]) / 2)
            for k, ln in enumerate(lines):
                cell(cx, yy + row_h * (k + 0.5) + 0.2, ln, align[j])
        yy += row_h * n_lines[i]
    yy += 0.4
    rule(yy, 0.75)
    if letter:
        ax.text(0.0, 1.0 + 0.8 / h, letter, transform=ax.transAxes,
                clip_on=False, **LETTER_KW)
    return h


# ----------------------------------------------------------------------
# ED 1: site photographs (rasters)
# ----------------------------------------------------------------------
# Scale bars on the photographs of panel a (reviewer, 2026-12-02). These are
# perspective photographs, so a bar holds at one depth only: each is derived
# from the robot's apparent size and drawn beside the robot. Reference
# dimension: rotor span about 0.8 m (Extended Data Fig. 2 legend). Pixel
# measurements were made by eye on enlarged crops of skylights.png
# (1740 x 616 px); x, y are source pixels.
#   centre photograph: the hovering robot is seen head-on; blade tip to blade
#     tip x = 1031 to 1144, 113 +/- 4 px, so 141 px per metre. The lidar cage
#     is 25 px wide and the motors 79 px apart in the same view.
#   left photograph: the robot stands on the floor; its cage is 20 px wide
#     (0.80 of the centre view, so a span of 90 px) and the stopped blades
#     reach x = 261 to 343 (82 px); the mean, 86 px, gives 108 px per metre.
#   right photograph: the hovering robot is small; cage 13 +/- 1.5 px wide
#     (0.52 of the centre view) and motors 42 px apart (0.53), so a span of
#     59 px and 73 px per metre.
# Uncertainty of the bar length: about 10% (centre), 15% (left), 20% (right),
# from the pixel measurement, the unknown heading of the robot and the
# rounded 0.8 m reference. Panels b (no robot, no measured feature
# identifiable) and c (wide-angle onboard camera) carry no bar.
ED1_SCALE_BARS = [    # (x centre, y of the bar, pixels per metre) in skylights.png
    (302.0, 581.0, 108.0),
    (1087.5, 329.0, 141.0),
    (1580.0, 281.0, 73.0),
]
ED1_BAR_LABEL = "approx. 1 m at the robot"


def photo_scale_bar(ax, src_w, xc, y, px_per_m, label=ED1_BAR_LABEL):
    """White 1 m bar with a thin dark outline, its label centred below, in
    the pixel frame of the source raster (src_w px wide; the displayed array
    may have been resampled by image_panel)."""
    k = ax.images[0].get_array().shape[1] / src_w
    halo = [pe.withStroke(linewidth=1.0, foreground="0.1")]
    x0, x1 = (xc - px_per_m / 2) * k, (xc + px_per_m / 2) * k
    ax.plot([x0, x1], [y * k, y * k], color="w", lw=1.4, solid_capstyle="butt",
            path_effects=[pe.withStroke(linewidth=2.4, foreground="0.1")],
            scalex=False, scaley=False, zorder=5)
    ax.annotate(label, (xc * k, y * k), xytext=(0, -2.5), textcoords="offset points",
                ha="center", va="top", fontsize=6, color="w", path_effects=halo,
                zorder=6)


def ed1_site_photos():
    """Three photo mosaics at ONE common width (author's request of
    2026-11-11, v13.3): the largest width at which the three rasters,
    stacked with the 4 mm top margin and 5.5 mm letter gaps, still fit
    the 170 mm page. Before v13.3 each mosaic was as wide as its own
    300 dpi floor allowed (140, 170 and 122 mm), so the three had
    different widths. At the common width the dpi floor is relaxed to
    250 dpi for the two smaller rasters; the resulting dpi of each is
    printed. All three sit at the common outer left edge (2 mm)."""
    names = ["skylights.png", "lava_tube_merged.png", "fpv_combo.png"]
    top, gap, x0 = 4.0, 5.5, 2.0
    aspects = []
    for n in names:
        ph, pw = load_png(n).shape[:2]
        aspects.append(ph / pw)
    w = (170.0 - top - 3 * gap) / sum(aspects)
    w = min(w, 176.0)
    print(f"    ed1: common width {w:.1f} mm (aspects "
          f"{', '.join(f'{a:.3f}' for a in aspects)})")
    fig = new_fig(170.0)
    y = top
    letters = [("a", "Skylights from inside"), ("b", "Interior surfaces"),
               ("c", "Onboard camera views")]
    for n, (letter, desc) in zip(names, letters):
        ax_, h = image_panel(fig, n, x0, y, w, letter=letter, desc=desc,
                             min_dpi=250.0)
        if n == "skylights.png":
            src_w = Image.open(RASTERS / n).size[0]
            if src_w != 1740:
                raise RuntimeError("skylights.png changed size; the scale-bar "
                                   "pixel measurements no longer apply")
            for xc, yb, ppm in ED1_SCALE_BARS:
                photo_scale_bar(ax_, src_w, xc, yb, ppm)
                print(f"    ed1 a: 1 m bar at x = {xc:.0f} px, {ppm:.0f} px "
                      f"= {ppm * w / src_w:.1f} mm on the page")
        y += h + gap
    if y > 170.0 + 1e-6:
        raise ValueError(f"ed1 content {y:.1f} mm exceeds 170 mm")
    # trim the page to the content in both directions (v13.3: no blank
    # column to the right of the mosaics); the tex places this file at
    # its own width, not through \fullfig, so it is not stretched back
    fig_w = x0 + w + 2.0
    print(f"    ed1: page trimmed to {fig_w:.1f} x {y:.1f} mm")
    fig.set_size_inches(fig_w * MM, y * MM)
    _refit_axes(fig, 170.0, y, W_MM, fig_w)
    save(fig, "ed1_site_photos")


def _refit_axes(fig, old_h, new_h, old_w=None, new_w=None):
    """Axes were placed against the old page height (and width, when
    given); rescale their fractional positions so they keep their mm
    positions on the new page."""
    if old_w is None or new_w is None:
        old_w = new_w = 1.0
    for ax in fig.axes:
        l, b, w, h = ax.get_position().bounds
        top = (1 - b - h) * old_h
        ax.set_position([l * old_w / new_w, 1 - (top + h * old_h) / new_h,
                         w * old_w / new_w, h * old_h / new_h])


# ----------------------------------------------------------------------
# ED 2: platform photo, behaviour tree (vector); platform table in ED Table 2
# ----------------------------------------------------------------------
def platform_rows():
    """ED Table 1 rows. Numeric cells that exist in a JSON are read from
    it; the descriptive cells and the surface-survey figures are transcribed
    from the manuscript (and were checked against the Metashape report)."""
    pp = json.load(open(OUT_LEGACY / "planner_params.json"))
    datum = json.load(open(OUT / "datum_transfer.json"))
    dz = abs(datum["nearest_neighbour"]["dz_new_minus_old"]["median"])
    vox = pp["mapping"]["tsdf_voxel_size_m"]
    ray = pp["mapping"]["max_ray_length_m"]
    rows = [
        ["Aerial platform and autonomy stack"],
        ["Airframe", "in-house quadrotor, about 0.8 m rotor span, roll cage"],
        ["Ranging sensor", "Ouster spinning 3D lidar (360° azimuth)"],
        ["Inertial sensing", "VectorNav IMU"],
        ["Onboard computer", "Intel NUC-class single-board computer (full autonomy stack)"],
        ["Flight controller", "Pixhawk Cube Orange (attitude stabilisation)"],
        ["Power", "lithium high-voltage (LiHV) battery"],
        ["Context camera", "first-person-view camera, separately powered, not used by autonomy"],
        ["State estimation", "DLIO lidar-inertial odometry, onboard, no external fix"],
        ["Mapping", f"hashed TSDF/ESDF volumetric map, {vox:g} m voxels, {ray:g} m ray integration"],
        ["Planning", "STAGE graph-based exploration (Supplementary Methods)"],
        ["Supervision", "behaviour tree (Extended Data Fig. 2b), onboard"],
        ["Surface photogrammetric survey"],
        ["Aircraft, camera", "senseFly eBee X RTK fixed wing, S.O.D.A. camera (10.6 mm, 5472 × 3648 px)"],
        ["Acquisition", "28 August 2025, 135 m above ground, 964 images, 2.08 km$^2$, no snow"],
        ["Processing", "Agisoft Metashape Professional 2.1.3; 7.43 million tie points, 0.48 px reprojection error"],
        ["Products", "dense cloud 6.99 × 10$^8$ points (3.08 cm ground sampling distance); DEM at 15.6 points m$^{\\mathrm{-2}}$; orthomosaic"],
        ["Georeferencing", "onboard GNSS with IceCORS real-time correction, camera stations to 9.5 cm; three ground control points (Trimble R8s), 14.0 cm total RMSE, 7.6 cm in height"],
        ["Reference frame", f"ISN2016 / Lambert 2016, orthometric heights (ISH2004 geoid); delivered ellipsoidal heights differ by {dz:.2f} m at the site"],
    ]
    return rows, (0, 12)


def ed2_platform_architecture():
    """a, the platform photograph (85 mm, so its baked labels print at about
    5 pt); the node key beside it. b, the behaviour tree redrawn as vectors
    from the Groot screenshot by behaviour_tree.py, full width."""
    fig = new_fig(170.0)
    y0 = 4.0
    _, ha = image_panel(fig, "shafterx2.png", 0, y0, 85.0, letter="a",
                        desc="Platform and sensors", max_dpi=350.0)
    st = bt.Style()
    axk = ax_mm(fig, 92.0, y0 + 2.0, 88.0, 16.0)
    axk.set_xlim(0, 88.0); axk.set_ylim(16.0, 0); axk.set_aspect("equal"); axk.set_axis_off()
    axk.text(0.0, 1.0, "Node types in b", fontsize=7, fontweight="bold", va="center")
    bt.draw_key(axk, 0.0, 5.0, st)
    y = y0 + ha + 4.5
    probe = bt.build(bt.TREE, st)
    tw, th, _ = bt.layout(probe, st)
    if tw > 180.0:
        raise ValueError(f"behaviour tree {tw:.1f} mm wide (> 180)")
    hb = th + 1.0
    axt = ax_mm(fig, 0, y, 180.0, hb)
    bt.render(axt, 180.0, hb, st, key=False)
    letter_below_axes(fig, axt, hb, "b", "Supervisory behaviour tree")
    print(f"    behaviour tree: {tw:.1f} x {th:.1f} mm (vector)")
    y += hb + 4.5
    if y > 170.0:
        raise ValueError(f"ed2 content {y:.1f} mm exceeds 170 mm")
    fig.set_size_inches(W_MM * MM, y * MM)
    _refit_axes(fig, 170.0, y)
    save(fig, "ed2_platform_architecture")


# ----------------------------------------------------------------------
# ED 3: planner behaviour (rasters)
# ----------------------------------------------------------------------
# burnt-in labels of the two ED 3 screenshots, erased and redrawn as 7 pt text
# (pixel boxes of the full-resolution arrays; see label_replace.py)
ED3_MASKS = {
    "inaccessible_frontier_instance.png": [
        (320, 4270, 2210, 4440),      # "Informative local frontier"
        (840, 4715, 2290, 5070),      # "Vertex leading to an inaccessible tube"
    ],
    "global_graph_views.png": [
        (3880, 70, 4690, 230),        # "Side view"
        (3880, 1065, 4690, 1270),     # "Top view"
    ],
}
ED3_TEXTS = {
    "inaccessible_frontier_instance.png": [
        dict(x=335, y=4430, s="Informative local frontier", ha="left", va="bottom"),
        dict(x=2290, y=4900, s="Vertex leading to\nan inaccessible tube", ha="right", va="center"),
    ],
    "global_graph_views.png": [
        dict(x=4677, y=79, s="Side view", ha="right", va="top"),
        dict(x=4677, y=1082, s="Top view", ha="right", va="top"),
    ],
}


def image_panel_labels(fig, name, x, y, w, h, masks, texts, arrows=(), max_dpi=450.0,
                       min_dpi=300.0):
    """Like image_panel, but erases the burnt-in labels in `masks` and draws
    `texts` (and `arrows`) as vector text in image-pixel coordinates."""
    import label_replace as lr
    img = load_png(name)
    ph, pw = img.shape[:2]
    for box in masks:
        img, n = lr.mask_whitish(img, box)
        print(f"    mask {name} box {box}: {n} px erased")
    dpi = pw / (w * MM)
    if dpi < min_dpi:
        raise ValueError(f"{name}: {dpi:.0f} dpi at {w:.1f} mm (< {min_dpi})")
    if dpi > max_dpi:
        f = max_dpi / dpi
        img = np.asarray(Image.fromarray(img).resize(
            (int(round(pw * f)), int(round(ph * f))), Image.LANCZOS))
    ax = ax_mm(fig, x, y, w, h)
    ax.imshow(img, extent=(0, pw, ph, 0), interpolation="none", aspect="auto")
    ax.set_xlim(0, pw)
    ax.set_ylim(ph, 0)
    ax.set_axis_off()
    lr.draw_labels(ax, texts, arrows)
    print(f"    {name}: {w:.1f} x {h:.1f} mm, {min(dpi, max_dpi):.0f} dpi embedded "
          f"({dpi:.0f} dpi native)")
    return ax


def ed3_planner_behaviour():
    """Two panels on one row at one height filling the outer column 2 to
    178 mm with a 2 mm gap: a frontier pruning (photo over graph), b rolling
    global graph (side over top view). Burnt-in labels are redrawn at 7 pt."""
    import figure_outer_grid as fog
    L_OUT, R_OUT, GAP, TOP, LET = 2.0, 178.0, 2.0, 3.0, 5.5
    na, nb = "inaccessible_frontier_instance.png", "global_graph_views.png"
    ia, ib = load_png(na).shape, load_png(nb).shape
    ra, rb = ia[1] / ia[0], ib[1] / ib[0]
    h = (R_OUT - L_OUT - GAP) / (ra + rb)
    H = TOP + h + LET
    fig = new_fig(H)
    ax_a = image_panel_labels(fig, na, L_OUT, TOP, ra * h, h, ED3_MASKS[na], ED3_TEXTS[na])
    ax_b = image_panel_labels(fig, nb, L_OUT + ra * h + GAP, TOP, rb * h, h,
                              ED3_MASKS[nb], ED3_TEXTS[nb])
    fog.assert_outer(fig, [("a", ax_a, L_OUT, L_OUT + ra * h),
                           ("b", ax_b, R_OUT - rb * h, R_OUT)], label="ed3 ")
    place_letters(fig, [(ax_a, "a", "Frontier pruning"), (ax_b, "b", "Rolling global graph")])
    print(f"    ed3: both panels {h:.1f} mm tall, figure 180 x {H:.1f} mm")
    save(fig, "ed3_planner_behaviour")


# ----------------------------------------------------------------------
# ED 4: placeholder
# ----------------------------------------------------------------------
def ed4_deployments():
    fig = new_fig(60.0)
    ax = ax_mm(fig, 0, 0, 180.0, 60.0)
    ax.set_axis_off()
    ax.add_patch(plt.Rectangle((0.002, 0.005), 0.996, 0.99, fill=False,
                               ec="0.6", lw=0.5, ls="--",
                               transform=ax.transAxes))
    ax.text(0.5, 0.5, "Extended Data Fig. 4: image to be supplied\n"
            "(deployments in two underground mines and a road tunnel)",
            ha="center", va="center", fontsize=9, color="0.5",
            transform=ax.transAxes)
    save(fig, "ed4_deployments")


def _tick_offset(tick, s_max, dy):
    """Station labels: first to the right, last to the right of the end
    (the centreline dives there and an overhead label crosses the curve),
    others above."""
    if tick == 0:
        return (2, dy)
    if tick + 50 > s_max:
        return (5, -2)
    return (0, dy)


def _tick_ha(tick, s_max):
    return "left" if (tick == 0 or tick + 50 > s_max) else "center"


# ----------------------------------------------------------------------
# ED 5: registration validation and consistency screen
# ----------------------------------------------------------------------
def reg_constellation(ax, rep, T):
    matched_aer = {p[1] for p in rep["landmark"]["inliers"]}
    cluster = []
    for h in rep["aerial_holes"]:
        cx, cy, _ = h["centroid"]
        if h["id"] not in matched_aer:
            continue
        cluster.append((cy, cx))
        ang = 90.0 - np.degrees(h.get("orientation", 0.0))
        ax.add_patch(Ellipse((cy, cx), 2 * max(h["semi_major"], 0.8),
                             2 * max(h["semi_minor"], 0.8), angle=ang,
                             fill=False, lw=1.0, edgecolor=MPL["orange"]))
        ax.annotate(f"S{sorted(matched_aer).index(h['id']) + 1}", (cy, cx),
                    xytext=(9, 0), textcoords="offset points", ha="left",
                    va="center", fontsize=7)
    th = np.array([h["centroid"] for h in rep["tube_holes"]])
    th_a = (T @ np.column_stack([th, np.ones(len(th))]).T).T[:, :3]
    ax.scatter(th_a[:, 1], th_a[:, 0], marker="+", s=40, lw=1.0,
               color=MPL["blue"], label="Interior rim centroid (registered)",
               zorder=5)
    ax.scatter([], [], marker="o", facecolor="none", edgecolor=MPL["orange"],
               s=40, label="Surface-model opening")
    ax.plot([], [], "x", color=C["flagged"], ms=4, ls="none",
            label="Rejected 4th detection (inset)")
    cl = np.array(cluster)
    ax.set_xlim(cl[:, 0].min() - 8, cl[:, 0].max() + 8)
    ax.set_ylim(cl[:, 1].min() - 10, cl[:, 1].max() + 15)
    ax.set_aspect("equal")
    ax.set_xlabel("Northing (m, local frame)")
    ax.set_ylabel("Easting (m)")
    ax.legend(loc="upper left", ncols=1)
    axi = ax.inset_axes([0.70, 0.05, 0.28, 0.30])
    rej = [h for h in rep["aerial_holes"] if h["id"] not in matched_aer]
    axi.scatter(cl[:, 0], cl[:, 1], s=6, color=C["surface"], lw=0)
    for h in rej:
        axi.plot([h["centroid"][1]], [h["centroid"][0]], "x", ms=4,
                 color=C["flagged"])
    axi.set_aspect("equal"); axi.margins(0.45)
    axi.set_xticks([]); axi.set_yticks([])
    for sp in axi.spines.values():
        sp.set_visible(True); sp.set_color("0.6"); sp.set_linewidth(0.5)


def reg_floor_hist(ax, val):
    """Floor seen through S3 against the interior floor (recomputed from the
    point clouds exactly as make_ed_figures.fig_registration does)."""
    from scipy.spatial import cKDTree
    from lava_pcd.io.pcd_reader import BinaryPcdReader
    aer_holes = json.load(open(OUT_LEGACY / "aerial_holes.json"))
    s3 = np.array(aer_holes["holes"][2]["centroid"])

    def load_near(p):
        parts = []
        with BinaryPcdReader(p) as r:
            for c in r.chunks():
                q = c[:, :3].astype(np.float64)
                parts.append(q[np.hypot(q[:, 0] - s3[0], q[:, 1] - s3[1]) < 5.0])
        return np.vstack(parts)

    aer = load_near(edf.AERIAL_PCD)
    tub = load_near(edf.SECT_PCD)
    surf = np.percentile(aer[:, 2], 90)
    a_in = aer[aer[:, 2] < surf - 3.0]
    txy = cKDTree(tub[:, :2])
    dz = []
    for p in a_in:
        idx = txy.query_ball_point(p[:2], 0.5)
        if len(idx) < 5:
            continue
        z = tub[idx, 2]
        dz.append(p[2] - np.median(z[z < np.percentile(z, 30)]))
    dz = np.array(dz)
    ax.hist(dz, bins=25, color=C["tube"], alpha=0.85)
    st = val["floor_through_skylight_s3"]
    ax.axvline(0, color="k", lw=0.6)
    ax.axvline(st["median_m"], color=C["skylight"], lw=0.9, ls="--")
    # top-left, not top-right: at top-right this sat close enough to the
    # next panel's y-axis label, across the gap between them, to collide
    # with it once that gap was narrowed to fit a wider panel c
    ax.annotate(f"median {st['median_m']:.2f} m\nRMS {st['rms_m']:.2f} m",
                (0.03, 0.95), xycoords="axes fraction", ha="left", va="top",
                fontsize=6, color="0.25")
    ax.set_xlabel("Floor offset at S3 (m)")
    ax.set_ylabel("Points")


def reg_ceiling_two_solutions(ax):
    from scipy.spatial import cKDTree
    base_rows = list(csv.DictReader(open(OUT_LEGACY / "roof_thickness.csv")))
    ed_rows = list(csv.DictReader(open(OUT / "roof_thickness.csv")))
    g = lambda rows, k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
    bx, by, bz = g(base_rows, "x"), g(base_rows, "y"), g(base_rows, "z_ceil")
    es, ex, ey = g(ed_rows, "s"), g(ed_rows, "x"), g(ed_rows, "y")
    ez, ed_dem = g(ed_rows, "z_ceil"), g(ed_rows, "z_dem")
    dist, idx = cKDTree(np.c_[bx, by]).query(np.c_[ex, ey])
    bz_m = np.where(dist < 2.0, bz[idx], np.nan)
    bz_m = bz_m + float(edf._DATUM.get("dz_applied_m", 0.0))
    ax.plot(es, ed_dem, lw=0.9, color=MPL["orange"], label="Surface DEM")
    ax.plot(es, bz_m, lw=0.9, color=MPL["green"],
            label="Ceiling, centroid match (vertical held to gravity)")
    ax.plot(es, ez, lw=0.9, color=MPL["blue"], label="Ceiling, slice registration")
    ax.set_ylabel(ELEV.replace(" (", "\n("))
    ax.set_xlabel("Distance along tube $s$ (m)")
    ax.set_ylim(None, np.nanmax(ed_dem) + 6.0)
    ax.legend(loc="upper left", ncols=3, columnspacing=1.0)


def _class_marker(cls):
    """The two rare classes get a larger, black-edged marker so they stay
    visible under a deuteranopia simulation (pink vs green collapses)."""
    if cls in ("inconsistent", "multipass"):
        return dict(s=12, lw=0.4, edgecolor="k", zorder=4)
    return dict(s=4, lw=0)


def load_column_stat_two():
    """The column statistic at the v9 stations under both registrations
    (analysis/column_stat_two_registrations.py, analysis_out_v10). The
    final-registration column must be the ghost_frac of the v9 roof table."""
    rows = list(csv.DictReader(open(OUT10 / "column_stat_two_registrations.csv")))
    g = lambda k: np.array([float(r[k]) for r in rows])
    return g("s"), g("frac_final"), g("frac_centroid")


def cons_column_stat(ax, s, ghost, klass):
    """Both registration solutions on one axis from zero: the centroid-matched
    solution as a line in the green of panel c, the final (slice)
    registration as the station dots coloured by class as in panel e."""
    s2, g_final, g_cen = load_column_stat_two()
    if not (np.array_equal(s2, s) and
            np.array_equal(np.isnan(g_final), np.isnan(ghost)) and
            np.nanmax(np.abs(g_final - ghost)) < 1e-9):
        raise RuntimeError("column_stat_two_registrations.csv does not match the "
                           "ghost_frac of the v9 roof table; rerun "
                           "analysis/column_stat_two_registrations.py")
    ax.plot(s2, g_cen, lw=0.9, color=MPL["green"], zorder=2)
    for cls, col in ED4_CLASS_COLOUR.items():
        m = klass == cls
        if m.any():
            kw = _class_marker(cls)
            kw["zorder"] = max(kw.get("zorder", 3), 3)
            # the dots sit on the axis at zero: drawn whole, not clipped
            ax.scatter(s[m], np.clip(ghost[m], 0, 1), color=col, clip_on=False, **kw)
    ax.axhline(0.05, color="k", lw=0.7, ls="--")
    ax.annotate("5% screen threshold", (0.99, 0.065),
                xycoords=("axes fraction", "data"), ha="right", va="bottom",
                fontsize=6, color="0.25")
    top = 0.1 * np.ceil(np.nanmax(g_cen) / 0.1 + 1e-9)
    ax.set_ylim(0, top)
    ax.legend([Line2D([], [], color=MPL["green"], lw=0.9),
               Line2D([], [], color=ED4_CLASS_COLOUR["intact"], marker="o", ms=2.2,
                      ls="none")],
              ["Centroid match", "Slice registration"],
              loc="upper right", ncols=1)
    print(f"    ed5 d: centroid max {np.nanmax(g_cen):.3f}, "
          f"{int(np.nansum(g_cen > 0.05))} stations above 0.05; final max "
          f"{np.nanmax(g_final):.3f}; y 0 to {top:.1f}")
    ax.set_ylabel("Returns above\nsurface (fraction)")
    ax.set_xlabel("Distance along tube $s$ (m)")


def cons_classification(ax, s, x, y, klass):
    to_uv = edf.principal_frame(np.column_stack([x, y]))
    u, v = to_uv(np.column_stack([x, y]))
    for cls, col in ED4_CLASS_COLOUR.items():
        m = klass == cls
        if m.any():
            ax.scatter(u[m], v[m], color=col, label=cls, **_class_marker(cls))
    for tick in range(0, int(s.max()) + 1, 50):
        j = int(np.argmin(np.abs(s - tick)))
        ax.annotate(f"{tick} m", (u[j], v[j]), fontsize=6, color="0.35",
                    xytext=_tick_offset(tick, s.max(), 6),
                    textcoords="offset points",
                    ha=_tick_ha(tick, s.max()))
    ax.set_aspect("equal")
    ax.margins(x=0.02, y=0.12)
    ax.set_xlabel("Along principal axis (m)")
    ax.set_ylabel("Across (m)")
    ax.legend(loc="lower left", ncols=4, markerscale=2.0, columnspacing=1.0)


RIM_LABEL = {"Entrance_cave": "Entrance", "S1S": "S1 south", "S1N": "S1 north",
             "S2S": "S2 south", "S2N": "S2 north", "S3S": "S3 south", "S3N": "S3 north"}
RIM_ORDER = ["Entrance_cave", "S1S", "S1N", "S2S", "S2N", "S3S", "S3N"]


def load_rim_groundtruth():
    """Birgir's tape measurements of 2026-09-15 against the registered model
    (analysis/skylight_groundtruth.py), in along-tube order."""
    gt = json.load(open(OUT / "skylight_groundtruth.json"))
    by = {p["point"]: p for p in gt["points"]}
    return [by[k] for k in RIM_ORDER], gt["summary"]


def _g(rec, key):
    v = rec.get(key)
    return np.nan if v is None else float(v)


def rim_thickness(ax, recs):
    """ED 5g: roof lip thickness at the seven rim points, tape vs lidar."""
    xi = np.arange(len(recs))
    tape = np.array([_g(r, "tape_upper") for r in recs])
    tape2 = np.array([_g(r, "tape_lower") for r in recs])
    for i in xi:
        ax.plot([i - 0.3, i + 0.3], [tape[i], tape[i]], color="k", lw=1.4,
                solid_capstyle="butt", zorder=3)
        if np.isfinite(tape2[i]):
            ax.plot([i - 0.3, i + 0.3], [tape2[i], tape2[i]], color="0.6", lw=1.0,
                    ls=(0, (2, 1)), solid_capstyle="butt", zorder=3)
    ax.plot([], [], color="k", lw=1.4, label="Tape, roof lip")
    ax.plot([], [], color="0.6", lw=1.0, ls=(0, (2, 1)), label="Tape, terrace behind the lip")
    ax.plot(xi, [_g(r, "tau_rim_flf") for r in recs], "o", ms=3.5, color=MPL_CYCLE[0],
            label="Lidar, offline map", zorder=4)
    ax.plot(xi, [_g(r, "tau_rim_slf") for r in recs], "^", ms=3.5, color=MPL_CYCLE[1],
            mfc="none", label="Lidar, second flight", zorder=4)
    ax.plot(xi, [_g(r, "tau_rim_tube") for r in recs], "s", ms=3.0, color=MPL_CYCLE[2],
            label="Lidar, onboard map", zorder=4)
    ax.plot(xi, [_g(r, "tau_flank_mean") for r in recs], "D", ms=3.0, color=MPL_CYCLE[3],
            label="Overburden $\\tau$, adjacent stations", zorder=4)
    ax.set_xticks(xi); ax.set_xticklabels([RIM_LABEL[r["point"]] for r in recs],
                                          rotation=30, ha="right")
    ax.set_ylabel("Roof thickness\nat the rim (m)")
    # y range from the data (reviewer, 2026-12-02): 0 to 4 m when every
    # plotted value fits, the terrace bars included, otherwise the next 0.5 m
    vmax = float(np.nanmax(np.r_[tape, tape2, [_g(r, k) for r in recs for k in (
        "tau_rim_flf", "tau_rim_slf", "tau_rim_tube", "tau_flank_mean")]]))
    top = 4.0 if vmax <= 4.0 else 0.5 * (np.floor(vmax / 0.5) + 1)
    ax.set_ylim(0, top)
    print(f"    ed5 f: data max {vmax:.2f} m, y 0 to {top:.1f} m")
    # legend above the axes, outside the data area entirely, as in Fig. 4's
    # along-tube panels, rather than inside at a corner where it can cover
    # the shortest bars once the panel itself is short
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncols=2,
              fontsize=5.5, columnspacing=0.8, handletextpad=0.4,
              labelspacing=0.25, borderaxespad=0.0)


def rim_floor(ax, recs):
    """ED 5h: rim-to-floor height at the rim points, tape vs lidar floor."""
    xi = np.arange(len(recs))
    tf = np.array([_g(r, "tape_floor") for r in recs])
    for i in xi:
        if np.isfinite(tf[i]):
            ax.plot([i - 0.3, i + 0.3], [tf[i], tf[i]], color="k", lw=1.4,
                    solid_capstyle="butt", zorder=3)
    ax.plot([], [], color="k", lw=1.4, label="Tape")
    ax.plot(xi, [_g(r, "floor_depth_flf") for r in recs], "o", ms=3.5, color=MPL_CYCLE[0],
            label="Lidar, offline", zorder=4)
    ax.plot(xi, [_g(r, "floor_depth_slf") for r in recs], "^", ms=3.5, color=MPL_CYCLE[1],
            mfc="none", label="Lidar, flight 2", zorder=4)
    ax.set_xticks(xi); ax.set_xticklabels([RIM_LABEL[r["point"]] for r in recs],
                                          rotation=30, ha="right")
    ax.set_ylabel("Rim-to-floor\nheight (m)")
    vmax = float(np.nanmax(np.r_[tf, [_g(r, k) for r in recs for k in
                                      ("floor_depth_flf", "floor_depth_slf")]]))
    top = 12.0 if vmax <= 12.0 else 0.5 * (np.floor(vmax / 0.5) + 1)
    ax.set_ylim(0, top)
    print(f"    ed5 g: data max {vmax:.2f} m, y 0 to {top:.1f} m")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncols=3,
              fontsize=5.5, columnspacing=0.8, handletextpad=0.3,
              handlelength=1.2, borderaxespad=0.0)


def overburden_plan(ax, background=None, sky_style="blue", panel_width_mm=None):
    """Overburden per one-metre cell over the DEM hillshade (or, if
    background is given, the true-colour orthomosaic), with the
    centreline and the three skylights. Drawn by
    make_merged_showcase_figure.panel_b; promoted here from Figure 3, which
    now carries the registered model itself. panel_width_mm is only used
    to print the orthomosaic background's own sampling dpi."""
    import make_merged_showcase_figure as msf
    fig = ax.figure
    before = set(fig.axes)
    msf.panel_b(ax, background=background, sky_style=sky_style,
               panel_width_mm=panel_width_mm)
    # panel_b appends its own colour bar with plt.colorbar(im, ax=ax), which
    # splits the gridspec cell and breaks the constrained layout of this
    # page; the bar is redrawn below as an inset instead
    for extra in set(fig.axes) - before - {ax}:
        extra.remove()
    im = ax.images[-1]
    crx, cry = msf.rot(msf.cx, msf.cy)
    ax.set_xlim(crx.min() - 20, crx.max() + 20)
    ax.set_ylim(cry.min() - 24, cry.max() + 15)
    # panel_b already gives the centreline, the station ticks and the
    # skylight rings/labels their own halo, sized for legibility against a
    # photo background, so only the generic font-size clamp applies here
    for txt in ax.texts:
        if txt.get_fontsize() > 7:
            txt.set_fontsize(7)
    lg = ax.get_legend()
    if lg is not None:
        lg.set_frame_on(True)
        lg.get_frame().set_facecolor("w")
        lg.get_frame().set_edgecolor("none")
        lg.get_frame().set_alpha(0.85)
    ax.add_patch(Rectangle((0.005, 0.755, ), 0.28, 0.24, transform=ax.transAxes,
                           fc="w", ec="none", alpha=0.85, zorder=4))
    cax = ax.inset_axes([0.03, 0.925, 0.22, 0.05], zorder=5)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal",
                      ticks=[0, 4, 8, 12, 16])
    cb.set_label("Overburden $\\tau$ (m)", fontsize=6.5, labelpad=2)
    cb.ax.tick_params(labelsize=6, pad=1.5)
    cb.outline.set_linewidth(0.4)


def ed5_registration_consistency():
    """Seven panels: the skylight constellation (new a, formerly Fig. 3a),
    the two registration solutions (b), the S3 floor offsets (c), the
    column consistency statistic (d), the station classification (e), and
    the two rim comparisons (f, g). The overburden plan view that used to
    open this item is now Figure 3a; the onboard-against-offline ceiling
    zones that used to close it are now Figure 2c."""
    rep = json.load(open(OUT / "registration_report.json"))
    val = json.load(open(OUT / "registration_validation.json"))
    s, x, y, z_dem, z_ceil, tau, ghost, klass = edf.load_roof()
    recs, _ = load_rim_groundtruth()
    T = np.array(json.load(open(OUT_LEGACY / "transform_ed_slice.json"))["matrix"])

    # Layout (v13.5), explicit mm boxes on the outer column 2 to 178 mm
    # (figure_outer_grid): row 1 a (constellation) and b (floor offsets) on
    # half the column each, same height; row 2 c (two registration solutions)
    # full width; row 3 d and e on half each, same height; row 4 f and g on
    # half each, same height, each with a 7 mm strip above its axes for its
    # legend. The equal-aspect panels a and e fill their boxes: their y range
    # is set from the box aspect after the horizontal fit, not letterboxed.
    # Reading order stays a to g, top to bottom, left to right.
    import figure_outer_grid as fog
    L_OUT, R_OUT, GAP = 2.0, 178.0, 4.0
    half = (R_OUT - L_OUT - GAP) / 2.0
    box_l, box_r = (L_OUT, L_OUT + half), (R_OUT - half, R_OUT)
    top_margin, gap, gap_de_fg, bottom_margin = 3.0, 12.0, 14.0, 10.0
    h1, h_c, h3 = 34.0, 20.0, 24.0
    gap_c_d = 17.0                       # c's label and letter, then d's own top strip
    h_fg_legend, h_fg_axes = 7.0, 28.0   # row 4: legend strip, then the axes

    fig = new_fig(170.0)
    y1 = top_margin
    ax_a = ax_mm(fig, box_l[0] + 12, y1, half - 14, h1)
    reg_constellation(ax_a, rep, T)
    ax_a.legend(loc="upper left", fontsize=5.0, ncols=1, handletextpad=0.3,
               borderaxespad=0.15, labelspacing=0.2)
    ax_b = ax_mm(fig, box_r[0] + 12, y1, half - 14, h1)
    reg_floor_hist(ax_b, val)
    y2 = y1 + h1 + gap
    ax_c = ax_mm(fig, 16.0, y2, 160.0, h_c)
    reg_ceiling_two_solutions(ax_c)
    y3 = y2 + h_c + gap_c_d
    ax_d = ax_mm(fig, box_l[0] + 12, y3, half - 14, h3)
    cons_column_stat(ax_d, s, ghost, klass)
    ax_e = ax_mm(fig, box_r[0] + 12, y3, half - 14, h3)
    cons_classification(ax_e, s, x, y, klass)
    y4 = y3 + h3 + gap_de_fg
    ax_f = ax_mm(fig, box_l[0] + 14, y4 + h_fg_legend, half - 16, h_fg_axes)
    rim_thickness(ax_f, recs)
    ax_g = ax_mm(fig, box_r[0] + 12, y4 + h_fg_legend, half - 14, h_fg_axes)
    rim_floor(ax_g, recs)
    for a_ in (ax_c, ax_d):
        a_.set_xlim(-5, 310)
    total = y4 + h_fg_legend + h_fg_axes + bottom_margin
    if total > 170.0:
        raise ValueError(f"ed5 content reaches {total:.1f} mm (> 170)")
    for lab in fig.axes:                       # capitalise labels like the other figures
        for get, set_ in ((lab.get_xlabel, lab.set_xlabel), (lab.get_ylabel, lab.set_ylabel)):
            tx = get()
            if tx and tx[0].islower():
                set_(tx[0].upper() + tx[1:])
    freeze_layout(fig)
    for ax_, box in ((ax_a, box_l), (ax_b, box_r), (ax_c, (L_OUT, R_OUT)),
                     (ax_d, box_l), (ax_e, box_r), (ax_f, box_l), (ax_g, box_r)):
        if ax_ in (ax_a, ax_e):
            ax_.set_aspect("auto")
        fog.fit_outer(fig, ax_, *box)
    # equal-aspect panels: y range from the fitted box aspect, centred on the
    # data, so the box is filled to its full width
    for ax_ in (ax_a, ax_e):
        pos = ax_.get_position()
        Wf, Hf = fig.get_size_inches() / MM
        wmm, hmm = pos.width * Wf, pos.height * Hf
        x0, x1 = ax_.get_xlim()
        y0, y1_ = ax_.get_ylim()
        need = (x1 - x0) * hmm / wmm
        if need < (y1_ - y0) - 1e-9:
            raise ValueError(f"box too short for the data: {need:.1f} < {y1_ - y0:.1f} data units")
        yc = 0.5 * (y0 + y1_)
        ax_.set_ylim(yc - need / 2, yc + need / 2)
        fog.fit_outer(fig, ax_, *(box_l if ax_ is ax_a else box_r))
    fog.assert_outer(fig, [("a", ax_a, *box_l), ("b", ax_b, *box_r),
                           ("c", ax_c, L_OUT, R_OUT), ("d", ax_d, *box_l),
                           ("e", ax_e, *box_r), ("f", ax_f, *box_l),
                           ("g", ax_g, *box_r)], label="ed4 ")
    print(f"  ed5: rows {h1:.0f}, {h_c:.0f}, {h3:.0f}, {h_fg_axes:.0f} mm; content to {total:.1f} mm")
    place_letters(fig, [(ax_a, "a", "Skylight constellation"),
                        (ax_b, "b", "Floor offset at S3"),
                        (ax_c, "c", "Two registration solutions"),
                        (ax_d, "d", "Column consistency statistic"),
                        (ax_e, "e", "Station classification"),
                        (ax_f, "f", "Rim roof thickness"),
                        (ax_g, "g", "Rim-to-floor height")])
    assert_letters_clear(fig, [ax_a, ax_b, ax_c, ax_d, ax_e, ax_f, ax_g])
    save(fig, "ed5_registration_consistency")


# ----------------------------------------------------------------------
# ED 6: centreline, sections, sinuosity, aspect ratio
# ----------------------------------------------------------------------
def ed6_centreline_morphometry():
    from scipy.spatial import cKDTree
    s, P, Tn = edf.load_centreline()
    _, s_all, x, y, _, _, _, klass = edf.load_roof()
    shell = edf.load_xyz(edf.SHELL_PCD, keep=350_000)
    bands = skylight_bands(s_all, klass)
    to_uv = edf.principal_frame(P[:, :2])
    su, sv = to_uv(shell)
    cu, cv = to_uv(P)

    fig = new_fig(170.0)
    gs = fig.add_gridspec(4, 6, height_ratios=[2.2, 1.0, 1.1, 1.0])

    # (a) plan view, (b) side view
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.scatter(su, sv, s=0.2, color=C["shell"], lw=0, rasterized=True)
    ax_a.plot(cu, cv, lw=1.2, color=MPL["blue"], label="L1-medial centreline")
    sky = klass == "skylight"
    # markers only: a line would bridge the intact gaps between the three
    # apertures and read as one continuous skylight reach
    ax_a.scatter(cu[sky], cv[sky], s=7, color=MPL["orange"], lw=0, zorder=4,
                 label="Skylight stations")
    for tick in range(0, int(s.max()) + 1, 50):
        j = int(np.argmin(np.abs(s - tick)))
        ax_a.annotate(f"{tick} m", (cu[j], cv[j]), fontsize=6, color="0.35",
                      xytext=_tick_offset(tick, s.max(), 7),
                      textcoords="offset points",
                      ha=_tick_ha(tick, s.max()))
    # station key carried over from the old ED 6a: Entrance at s = 0 and the
    # three skylight reaches S1 to S3 (nearest centreline station to each
    # surface opening in aerial_holes.json)
    holes = json.loads((OUT / "aerial_holes.json").read_text())["holes"][:3]
    rs_ = _roof_state()          # v9 roof table: the frame of aerial_holes.json
    for k_, h_ in enumerate(holes):
        i_ = int(np.argmin(np.hypot(rs_["x"] - h_["centroid"][0], rs_["y"] - h_["centroid"][1])))
        j_ = int(np.argmin(np.abs(s - rs_["s"][i_])))
        ax_a.annotate(f"S{k_ + 1}", (cu[j_], cv[j_]), xytext=(0, -9),
                      textcoords="offset points", fontsize=6.5, fontweight="bold",
                      color=MPL["orange"], ha="center")
    ax_a.annotate("Entrance", (cu[0], cv[0]), xytext=(2, -5), textcoords="offset points",
                  fontsize=6, ha="left", va="top", color="0.3")
    ax_a.set_aspect("equal")
    ax_a.set_xlim(cu.min() - 25, cu.max() + 25)
    ax_a.set_ylim(cv.min() - 12, cv.max() + 12)
    ax_a.set_ylabel("Across (m)")
    ax_a.legend(loc="upper left")

    ax_b = fig.add_subplot(gs[1, :], sharex=ax_a)
    ax_b.scatter(su, shell[:, 2], s=0.2, color=C["shell"], lw=0, rasterized=True)
    ax_b.plot(cu, P[:, 2], lw=1.2, color=MPL["blue"])
    ax_b.set_ylim(P[:, 2].min() - 15, P[:, 2].max() + 15)
    ax_b.set_xlabel("Along principal axis (m)")
    ax_b.set_ylabel(ELEV.replace(" (", "\n("))

    # (c-h) cross-section gallery from the 10 cm map
    SEC_C = "0.1"       # section-plane marks in a and b: near-black, thin
    cloud = edf.load_xyz(edf.SECT_PCD)
    tree = cKDTree(cloud)
    stations = [25, 75, 125, 175, 225, 275]
    morpho = {float(r["s"]): r for r in
              csv.DictReader(open(OUT / "morphometry.csv"))}
    sec_axes, secs = [], []
    for st in stations:
        j = int(np.argmin(np.abs(s - st)))
        stn, T = P[j], Tn[j]
        idx = tree.query_ball_point(stn, 20.0)
        d = cloud[idx] - stn
        sec = d[np.abs(d @ T) <= 0.375]
        uvec = np.cross(T, [0, 0, 1.0]); uvec = uvec / max(np.linalg.norm(uvec), 1e-6)
        vvec = np.cross(T, uvec)
        if vvec[2] < 0:
            vvec = -vvec
        secs.append((j, sec @ uvec, sec @ vvec))
        # the plane of this section in panels a and b (reviewer, 2026-12-02):
        # in plan, the trace of the plane, perpendicular to the centreline
        # tangent, 2 m longer at each end than the section's own extent; in
        # the side view, a vertical line at the station's along-axis position
        # over the section's height, 2 m longer at each end
        let = "cdefgh"[len(secs) - 1]
        u_lo, u_hi = np.percentile(sec @ uvec, [0.5, 99.5]) + np.array([-2.0, 2.0])
        ends = stn[None, :] + np.outer([u_lo, u_hi], uvec)
        eu, ev = to_uv(ends)
        ax_a.plot(eu, ev, color=SEC_C, lw=0.7, zorder=5, solid_capstyle="butt",
                  label="Section planes c to h" if len(secs) == 1 else None)
        k_top = int(np.argmax(ev))
        ax_a.annotate(let, (eu[k_top], ev[k_top]), xytext=(0, 1.5),
                      textcoords="offset points", ha="center", va="bottom",
                      fontsize=6.5, fontweight="bold", color=SEC_C, zorder=6)
        z_lo, z_hi = stn[2] + np.percentile(sec[:, 2], [0.5, 99.5]) + np.array([-2.0, 2.0])
        ax_b.plot([cu[j], cu[j]], [z_lo, z_hi], color=SEC_C, lw=0.7, zorder=5,
                  solid_capstyle="butt")
        ax_b.annotate(let, (cu[j], z_hi), xytext=(0, 1.5), textcoords="offset points",
                      ha="center", va="bottom", fontsize=6.5, fontweight="bold",
                      color=SEC_C, zorder=6)
        print(f"    ed6 section {let}: s = {s[j]:.0f} m, plan trace "
              f"{u_hi - u_lo:.1f} m, side line {z_hi - z_lo:.1f} m")
    ax_a.legend(loc="upper left")
    # one common frame for the six sections so their sizes compare directly
    hw = max(np.percentile(np.abs(u), 99.5) for _, u, _ in secs) + 1.0
    vlo = min(np.percentile(v, 0.5) for _, _, v in secs) - 1.0
    vhi = max(np.percentile(v, 99.5) for _, _, v in secs) + 1.0
    for i, (j, su_, sv_) in enumerate(secs):
        ax = fig.add_subplot(gs[2, i])
        ax.scatter(su_, sv_, s=0.4, color=MPL["blue"], lw=0, rasterized=True)
        row = morpho.get(round(float(s[j]), 4)) or \
            morpho.get(min(morpho, key=lambda k: abs(k - s[j])))
        area = f"{float(row['area']):.0f}" if row and row["area"] else "-"
        ax.set_aspect("equal")
        ax.set_xlim(-hw, hw); ax.set_ylim(vlo, vhi)
        ax.text(1.0, 1.02, f"$s$ = {s[j]:.0f} m, $A$ = {area} m$^2$",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=6,
                color="0.25")
        if i == 0:
            ax.set_ylabel("Height (m)")
        else:
            ax.tick_params(labelleft=False)
        ax.set_xlabel("Across (m)")
        sec_axes.append(ax)

    # (i) sinuosity over 50 m windows, (j) aspect ratio (as fig_morphometry)
    rows = list(csv.DictReader(open(OUT / "morphometry.csv")))
    ok = [r for r in rows if r["area"]]
    ms = np.array([float(r["s"]) for r in ok])
    eta = np.array([float(r["eta"]) for r in ok])
    Wn = 50
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    sinu = np.full(len(P), np.nan)
    for k in range(len(P)):
        lo, hi = max(0, k - Wn // 2), min(len(P) - 1, k + Wn // 2)
        if cum[hi] - cum[lo] >= 0.9 * Wn:
            sinu[k] = (cum[hi] - cum[lo]) / max(np.linalg.norm(P[hi] - P[lo]), 1e-6)
    ax_i = fig.add_subplot(gs[3, :3])
    ax_i.plot(np.arange(len(P)), sinu, lw=0.9, color=MPL["blue"])
    for lo, hi in bands:
        ax_i.axvspan(lo, hi, color=MPL["orange"], alpha=0.15, lw=0)
    ax_i.set_ylabel("Sinuosity\n(50 m window)")
    ax_i.set_xlabel("Distance along tube $s$ (m)")
    ax_j = fig.add_subplot(gs[3, 3:])
    for lo, hi in bands:
        ax_j.axvspan(lo, hi, color=MPL["orange"], alpha=0.15, lw=0)
    ax_j.plot(ms, eta, lw=0.9, color=MPL["blue"])
    ax_j.set_ylabel("Aspect ratio $\\eta$")
    ax_j.set_xlabel("Distance along tube $s$ (m)")
    for a in (ax_i, ax_j):
        a.set_xlim(-5, 310)

    layout(fig, h_pad=4.0, wspace=0.03)
    freeze_layout(fig)
    place_letters(fig, [(ax_a, "a", "Centreline plan view"),
                        (ax_b, "b", "Centreline side view")] +
                  [(ax, "cdefgh"[i], f"Section at {stations[i]} m")
                   for i, ax in enumerate(sec_axes)] +
                  [(ax_i, "i", "Sinuosity profile"),
                   (ax_j, "j", "Aspect ratio profile")])
    save(fig, "ed6_centreline_morphometry")


# ----------------------------------------------------------------------
# ED 7: surface model validation and orbital transfer test
# ----------------------------------------------------------------------
def ed7_dem_validation():
    import rasterio
    from pyproj import Transformer
    ORIGIN = np.array([479158.0, 7089826.0])
    val = json.loads((OUT / "national_dem_check.json").read_text())["arcticdem"]
    z, xmin, ymin, res = odt.load_dem()
    # the DEM cache is x-major: z[ix, iy] (HANDOFF_VERIFICATION rule)
    step = 4
    ix, iy = np.meshgrid(np.arange(0, z.shape[0], step),
                         np.arange(0, z.shape[1], step), indexing="ij")
    zz = z[ix, iy]
    ok = np.isfinite(zz)
    xs = ORIGIN[0] + xmin + ix[ok] * res
    ys = ORIGIN[1] + ymin + iy[ok] * res
    tr = Transformer.from_crs(32627, 3413, always_xy=True)
    bdx, bdy = val["best_shift_m"]
    X, Y = tr.transform(xs + bdx, ys + bdy)
    with rasterio.open(ROOT / "maps/national_dem_site.tif") as r:
        v = np.array([q[0] for q in r.sample(np.c_[X, Y])], dtype=np.float64)
        if r.nodata is not None:
            v[v == r.nodata] = np.nan
    v[np.abs(v) > 1e4] = np.nan
    m = np.isfinite(v)
    d = zz[ok][m] - v[m]
    d0 = d - np.median(d)

    fig = new_fig(150.0)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], width_ratios=[1.25, 1])
    ax_a = fig.add_subplot(gs[0, 0])
    sc = ax_a.scatter(xs[m] - ORIGIN[0], ys[m] - ORIGIN[1], c=d0, s=2.0,
                      cmap="RdBu_r", vmin=-1, vmax=1, lw=0, rasterized=True)
    ax_a.set_aspect("equal")
    ax_a.set_anchor("W")
    ax_a.set_xlabel("x (m, local frame)")
    ax_a.set_ylabel("y (m)")
    cax = ax_a.inset_axes([1.04, 0.1, 0.05, 0.8])
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("Photogrammetric surface minus ArcticDEM (m)")
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(width=0.5, length=2)

    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.hist(d0, bins=np.arange(-1.5, 1.55, 0.1), color=C["tube"], alpha=0.9)
    ax_b.axvline(0, color="k", lw=0.6)
    ax_b.annotate(f"std {val['std_raw_m']:.2f} m\n"
                  f"doming {val['doming_amplitude_m']:.2f} m\n"
                  f"tilt {val['tilt_m_per_km']:.2f} m km$^{{\\mathrm{{-1}}}}$",
                  (0.97, 0.95), xycoords="axes fraction", ha="right", va="top",
                  fontsize=6, color="0.25")
    ax_b.set_xlabel("Elevation difference (m)")
    ax_b.set_ylabel("Samples")

    rows = list(csv.DictReader(open(OUT / "roof_thickness.csv")))
    g = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
    s, x, y, zceil, tau0 = g("s"), g("x"), g("y"), g("z_ceil"), g("tau")
    it = np.array([r["class"] for r in rows]) == "intact"
    ax_c = fig.add_subplot(gs[1, :])
    o = np.argsort(s[it])
    ax_c.fill_between(s[it][o], tau0[it][o] - 1.5, tau0[it][o] + 1.5,
                      color=MPL["green"], alpha=0.15, lw=0,
                      label="Baseline ± $\\sigma_\\tau$")
    ax_c.plot(s[it][o], tau0[it][o], color=MPL["green"], lw=1.1,
              label="Drone surface model (baseline)")
    for name, grid, sig, col, ls in (
            ("HiRISE-like 1 m / 0.3 m", 1.0, 0.3, MPL["blue"], (0, (2, 1))),
            ("LROC-NAC-like 5 m / 1 m", 5.0, 1.0, MPL["orange"], "-")):
        rng = np.random.default_rng(104)
        zd = odt.degrade(z, res, grid, sig, 0.0, rng)
        zt = odt.sample(zd, xmin, ymin, res, x, y)
        taud = zt - zceil
        ax_c.plot(s[it][o], taud[it][o], lw=0.7, color=col, alpha=0.85, ls=ls,
                  label=name)
    ax_c.axhline(0, color="k", lw=0.5)
    ax_c.set_xlim(-5, 310)
    ax_c.set_xlabel("Distance along tube $s$ (m)")
    ax_c.set_ylabel("Overburden $\\tau$ (m)")
    ax_c.legend(ncols=2, loc="upper left")
    layout(fig, wspace=0.04)
    freeze_layout(fig)
    # outer-column alignment (figure_outer_grid): a and its colour bar in the
    # left half, b in the right half, c across; a keeps its equal aspect
    import figure_outer_grid as fog
    L_OUT, R_OUT, GAP = 2.0, 178.0, 4.0
    half = (R_OUT - L_OUT - GAP) / 2.0
    asp_a = (ax_a.get_ylim()[1] - ax_a.get_ylim()[0]) / (ax_a.get_xlim()[1] - ax_a.get_xlim()[0])
    ax_a.set_anchor("C")
    fog.fit_outer(fig, [ax_a, cb.ax], L_OUT, L_OUT + half, aspect_hw=asp_a)
    fog.fit_outer(fig, ax_b, R_OUT - half, R_OUT)
    fog.fit_outer(fig, ax_c, L_OUT, R_OUT)
    # a is now taller: rebuild the vertical budget in mm from the top (3 mm
    # margin, a, 14 mm for its label and letter, c at 44 mm, 12 mm below)
    H_old = fig.get_size_inches()[1] / MM
    pa = ax_a.get_position()
    h_a_mm = pa.height * H_old
    h_c_mm, top_mm, gap_mm, bot_mm = 44.0, 3.0, 14.0, 12.0
    H_new = top_mm + h_a_mm + gap_mm + h_c_mm + bot_mm
    assert H_new <= 170.0, H_new
    # the top of the a/b/colour-bar block stays 3 mm below the top edge
    y_blk_top = top_mm + 0.0
    old_a_top = 1 - pa.y1
    dy_mm = (old_a_top * H_old) - y_blk_top        # shift of the block upward
    fig.set_size_inches(W_MM * MM, H_new * MM)
    for axx in (ax_a, ax_b):          # the colour bar is an inset of ax_a and follows it
        q = axx.get_position()
        y1_mm_from_top = (1 - q.y1) * H_old - dy_mm
        axx.set_position([q.x0, 1 - (y1_mm_from_top + q.height * H_old) / H_new,
                          q.width, q.height * H_old / H_new])
    q = ax_c.get_position()
    ax_c.set_position([q.x0, bot_mm / H_new, q.width, h_c_mm / H_new])
    asp_a = (ax_a.get_ylim()[1] - ax_a.get_ylim()[0]) / (ax_a.get_xlim()[1] - ax_a.get_xlim()[0])
    fog.fit_outer(fig, [ax_a, cb.ax], L_OUT, L_OUT + half, aspect_hw=asp_a)
    fog.fit_outer(fig, ax_b, R_OUT - half, R_OUT)
    fog.fit_outer(fig, ax_c, L_OUT, R_OUT)
    fog.assert_outer(fig, [("a", [ax_a, cb.ax], L_OUT, L_OUT + half),
                           ("b", ax_b, R_OUT - half, R_OUT),
                           ("c", ax_c, L_OUT, R_OUT)], label="ed7 ")
    place_letters(fig, [([ax_a, cb.ax], "a", "DEM difference map"),
                        (ax_b, "b", "Difference distribution"),
                        (ax_c, "c", "Overburden under degraded DEM")])
    save(fig, "ed7_dem_validation")


# ----------------------------------------------------------------------
# ED 8: the 1970 survey and the road crossing
# ----------------------------------------------------------------------
def ed8_survey1970(stem: str = "ed8_survey1970"):
    from matplotlib.colors import LinearSegmentedColormap
    sv = json.load(open(OUT / "survey1970.json"))
    rc = json.load(open(OUT / "road_crossing.json"))
    G = np.load(OUT / "survey1970_georef.npz")
    Cl, s, sky, ms, mw, mh = s70.load_ours()
    road = s70.osm_road()
    shell = edf.load_xyz(edf.SHELL_PCD, keep=300_000)
    fig3 = s70.load_gray("ellis-4_upright.png")
    sim3 = s70.Sim(float(G["fig3_sim_s"]), G["fig3_sim_R"], G["fig3_sim_t"])
    xlim, ylim = (1130, 1440), (540, 930)
    # scan ink in a neutral dark tone (the v9 dark red paired with the green
    # medial line; Nature asks for no red/green pairs)
    ink = LinearSegmentedColormap.from_list(
        "ink", [(0.15, 0.15, 0.15, 1.0), (0.15, 0.15, 0.15, 0.0)])
    # matplotlib defaults C4, C5, C6 (purple, brown, pink) rather than C3
    # (red): the lidar-vs-map-sheet comparison already carries MPL["green"]
    # in these same panels, and Nature asked for no red/green pairs, so C3
    # is skipped here and only in this figure; line styles carry the
    # distinction regardless of hue
    cols = {"A_Munger_1954": MPL_CYCLE[4], "B_Cambridgeshire_1969": MPL_CYCLE[5],
            "C_SMCC_1970": MPL_CYCLE[6]}
    labels = {"A_Munger_1954": "Munger 1954",
              "B_Cambridgeshire_1969": "Cambridgeshire 1969",
              "C_SMCC_1970": "SMCC 1970 (Ellis fig. 4C)"}
    # line styles carry the distinction where the colours collapse under a
    # deuteranopia simulation (pink/green and orange/vermillion pairs)
    lss = {"A_Munger_1954": (0, (3, 1, 1, 1)),
           "B_Cambridgeshire_1969": (0, (3, 1.5)), "C_SMCC_1970": "-"}
    GREEN = MPL["green"]

    fig = new_fig(170.0)
    # Explicit outer grid, in mm of the figure: one outer column L..R; the
    # top block has three columns of equal OUTER width (tick labels and axis
    # labels included) with 4 mm gaps, panel e spans the same L..R. a and b
    # are equal-aspect, so their height follows from the fitted width.
    L_OUT, R_OUT, GAP = 2.0, 178.0, 4.0
    wcol = (R_OUT - L_OUT - 2 * GAP) / 3.0
    grid_cols = [(L_OUT + i * (wcol + GAP), L_OUT + i * (wcol + GAP) + wcol) for i in range(3)]
    top = 3.0
    asp = (ylim[1] - ylim[0]) / (xlim[1] - xlim[0])
    # (a) Fig. 3 plan warped onto the shell + centreline
    ax_a = ax_mm(fig, grid_cols[0][0] + 12, top, wcol - 14, (wcol - 14) * asp)
    ax_a.scatter(shell[:, 0], shell[:, 1], s=0.2, color=C["shell"], lw=0,
                 rasterized=True)
    plan = np.full_like(fig3, 255)
    plan[470:960, 380:2470] = fig3[470:960, 380:2470]
    w3, ext = s70.warp_raster(plan, sim3, xlim, ylim, res=0.3)
    ax_a.imshow(w3, extent=ext, origin="lower", cmap=ink, vmin=110, vmax=235,
                interpolation="bilinear", zorder=2)
    P3 = G["fig3_medial_local"]
    ax_a.plot(P3[:, 0], P3[:, 1], color=GREEN, lw=0.7, ls=":", zorder=3,
              label="Ellis fig. 3 medial (digitised)")
    ax_a.plot(road[:, 0], road[:, 1], color="0.25", lw=0.9, ls="--",
              label="Road (Route 39)")
    ax_a.plot(Cl[:, 0], Cl[:, 1], color=MPL["blue"], lw=1.1, label="Lidar centreline")
    ax_a.scatter(sky[:, 0], sky[:, 1], s=22, facecolor="none",
                 edgecolor=MPL["orange"], lw=1.0, zorder=5, label="Skylights S1-S3")
    ax_a.set_xlim(*xlim); ax_a.set_ylim(*ylim); ax_a.set_aspect("equal")
    ax_a.set_xlabel("Local east (m)"); ax_a.set_ylabel("Local north (m)")
    ax_a.legend(loc="lower left", fontsize=5.5, frameon=True, framealpha=0.9,
                edgecolor="none", borderpad=0.3)

    # (b) the three Fig. 4 plans + map-sheet medial
    ax_b = ax_mm(fig, grid_cols[1][0] + 2, top, wcol - 4, (wcol - 4) * asp)
    ax_b.scatter(shell[:, 0], shell[:, 1], s=0.2, color=C["shell"], lw=0,
                 rasterized=True)
    ax_b.plot(road[:, 0], road[:, 1], color="0.25", lw=0.9, ls="--")
    for k in cols:
        P = G[f"fig4_{k}"]
        ax_b.plot(P[:, 0], P[:, 1], color=cols[k], lw=0.9, ls=lss[k],
                  label=f"{labels[k]}, RMS {sv['fig4_1971']['plans'][k]['fit']['rms_m']:.1f} m")
    Pm = G["map_medial_local"]
    ax_b.plot(Pm[:, 0], Pm[:, 1], color=GREEN, lw=0.9, marker="o", ms=1.8,
              markevery=8, label="SMCC 1970 map sheet, tie-point fit")
    ax_b.plot(Cl[:, 0], Cl[:, 1], color=MPL["blue"], lw=1.1, label="Lidar centreline")
    dp = G["map_danger"]
    ax_b.plot(dp[0], dp[1], marker="*", ms=7, color="k", ls="none",
              label="1970 'point of greatest danger'")
    ax_b.set_xlim(*xlim); ax_b.set_ylim(*ylim); ax_b.set_aspect("equal")
    ax_b.set_xlabel("Local east (m)")
    ax_b.tick_params(labelleft=False)
    ax_b.legend(loc="lower left", fontsize=5.5, frameon=True, framealpha=0.9,
                edgecolor="none", borderpad=0.3)

    # (c) offset vs distance
    ax_c = ax_mm(fig, grid_cols[2][0] + 12, top, wcol - 14, 20.0)      # refitted below
    ss, o, e = G["offsets_s"], G["offsets_m"], G["offsets_env"]
    ax_c.fill_between(ss, 0, np.maximum(e, 0), color="0.85",
                      label="Ellis 1970 stated 2% of distance")
    ax_c.plot(ss, o, "o-", ms=2.5, lw=0.9, color=GREEN,
              label="Map sheet 1970 vs lidar")
    for k in cols:
        P = G[f"fig4_{k}"]
        d4 = [s70.nearest_dist(Cl[int(np.argmin(np.abs(s - st)))][None], P)[0][0]
              for st in ss]
        ax_c.plot(ss, d4, lw=0.7, color=cols[k], alpha=0.9, ls=lss[k])
    ax_c.axvspan(0, 90, color=MPL["orange"], alpha=0.08, lw=0)
    ax_c.set_ylim(0, 45)
    ax_c.text(45, 1.01, "tie-point reach", ha="center", va="bottom",
              fontsize=5.5, color=MPL["orange"],
              transform=matplotlib.transforms.blended_transform_factory(
                  ax_c.transData, ax_c.transAxes))
    ax_c.set_xlabel("Distance along the lidar centreline (m)")
    ax_c.set_ylabel("Horizontal offset (m)")
    h, l = ax_c.get_legend_handles_labels()
    h += [Line2D([], [], color=cols[k], lw=0.7, ls=lss[k]) for k in cols]
    l += [labels[k] for k in cols]
    ax_c.legend(h, l, fontsize=5.5, loc="upper right", frameon=True,
                framealpha=0.95, edgecolor="none", borderpad=0.3)

    # (d) width comparison
    ax_d = ax_mm(fig, grid_cols[2][0] + 12, top + 30.0, wcol - 14, 20.0)  # refitted below
    rows = list(csv.DictReader(open(OUT / "survey1970_widths.csv")))
    ws = np.array([float(r["s"]) for r in rows])
    wl = np.array([float(r["width_lidar_m"]) for r in rows])
    w70 = np.array([float(r["width_1970_m"]) for r in rows])
    use = np.array([r["usable"] == "True" for r in rows])
    ax_d.plot(ws, wl, color=MPL["blue"], lw=1.0, label="Lidar (p1-p99 extent)")
    ax_d.plot(ws[use], w70[use], ".", ms=3, color=GREEN, label="1970 map sheet walls")
    wc = sv["width_comparison"]["ratio_1970_over_lidar"]
    ax_d.set_ylim(0, None)
    ax_d.annotate(f"1970/lidar median {wc['median']:.2f}\n"
                  f"(p10-p90 {wc['p10']:.2f}-{wc['p90']:.2f})",
                  (0.03, 0.72), xycoords="axes fraction", ha="left", va="top",
                  fontsize=6, color="0.25")
    ax_d.set_xlabel("Distance along the lidar centreline (m)")
    ax_d.set_ylabel("Passage width (m)")
    ax_d.legend(loc="upper left", fontsize=5.5)

    # (e) road-crossing long section
    ax = ax_mm(fig, L_OUT + 14, top + 90.0, R_OUT - L_OUT - 16, 40.0)   # refitted below
    cells = rc["cells"]
    sa = np.array([c["s"] for c in cells])
    rrows = list(csv.DictReader(open(OUT / "roof_thickness.csv")))
    rs = np.array([float(r["s"]) for r in rrows])
    rdem = np.array([float(r["z_dem"]) for r in rrows])
    rce = np.array([float(r["z_ceil"]) for r in rrows])
    m = (rs >= 250) & (rs < sa.min())
    ax.plot(np.r_[rs[m], sa], np.r_[rdem[m], [c["dem_cache"] for c in cells]],
            color=MPL["orange"], lw=1.1, label="Surface DEM (0.5 m cache)")
    ax.plot(sa, [c["dem_geotiff"] for c in cells], color=MPL["orange"], lw=0.7,
            ls=":", label="Surface DEM (6 cm GeoTIFF)")
    mc = rs >= 250
    ax.plot(rs[mc], rce[mc], color=MPL["blue"], lw=1.1, label="Ceiling, surveyed stations")
    # floor of the surveyed stations (reviewer, 2026-12-02: both halves show
    # the same quantities): z_floor of morphometry.csv, the 1st percentile of
    # each station's section, which is the floor of the long section in
    # Fig. 3b (make_merged_showcase_figure.panel_c) and the same statistic as
    # the floor_p1 of the cells beyond the survey end
    mrows = list(csv.DictReader(open(OUT / "morphometry.csv")))
    mfs = np.array([float(r["s"]) for r in mrows])
    mfz = np.array([float(r["z_floor"]) if r["z_floor"] else np.nan for r in mrows])
    mf = (mfs >= 250) & (mfs <= rc["survey_end_s"])
    ax.plot(mfs[mf], mfz[mf], color=MPL["blue"], lw=0.6)
    print(f"    {stem} e: surveyed floor {np.nanmin(mfz[mf]):.2f} to "
          f"{np.nanmax(mfz[mf]):.2f} m, {int(mf.sum())} stations")
    mcol = {"flf": MPL["blue"], "tube": MPL_CYCLE[4], "slf": MPL_CYCLE[5]}
    mlab = {"flf": "FAST-LIO", "tube": "DLIO", "slf": "second flight"}
    mmk = {"flf": "o", "tube": "s", "slf": "^"}
    for mk in ("flf", "tube", "slf"):
        zc = np.array([c["maps"][mk]["ceiling_pipeline"] for c in cells], float)
        n = np.array([c["maps"][mk]["n_returns"] for c in cells])
        zs = np.array([c["maps"][mk]["ceiling_boot_std"] for c in cells], float)
        okc = np.isfinite(zc) & (sa > rc["survey_end_s"] - 1)
        ax.errorbar(sa[okc], zc[okc], yerr=np.nan_to_num(zs[okc]), fmt=mmk[mk],
                    ms=2.2, lw=0.6, color=mcol[mk], label=f"Ceiling, {mlab[mk]}")
        sp = okc & (n < 30)
        ax.plot(sa[sp], zc[sp], "o", ms=4.5, mfc="none", mec=mcol[mk], lw=0.5)
        ns = np.array([not (c["maps"][mk].get("roof_sampled", True) and
                            c["maps"][mk].get("pipeline_consistent", True))
                       for c in cells]) & okc
        ax.plot(sa[ns], zc[ns], "x", ms=4.5, color=mcol[mk], lw=0.7)
        fl = np.array([c["maps"][mk]["floor_p1"] for c in cells], float)
        ax.plot(sa[okc], fl[okc], ".", ms=2, color=mcol[mk], alpha=0.5)
    r0, r1 = rc["road"]["crest_band_s"]
    ax.axvspan(r0, r1, color="0.85", lw=0, label="Road embankment crest")
    crest_z = rc["road"]["embankment"]["cache"]["crest_m"]
    xr = (250, sa.max() + 5)
    ax.axhspan(crest_z - 12.0, crest_z - 5.5, xmin=(r0 - xr[0]) / (xr[1] - xr[0]),
               xmax=(r1 - xr[0]) / (xr[1] - xr[0]), color=MPL["orange"],
               alpha=0.18, lw=0,
               label="1970 estimate of roof depth below the road\n"
                     "(made about 90 m farther on)")
    ax.axvline(rc["survey_end_s"], color="k", lw=0.5, ls=":")
    ax.set_xlim(*xr)
    y_top = 186.0
    ax.set_ylim(np.floor(np.nanmin(mfz[mf])) - 1.0, y_top)
    ax.text(rc["survey_end_s"] - 0.8, y_top - 0.4, "survey end", fontsize=6,
            va="top", ha="right")
    # the two halves named (reviewer, 2026-12-02), each centred on its half
    ax.text(0.5 * (xr[0] + rc["survey_end_s"]), y_top - 0.4, "surveyed",
            fontsize=6, va="top", ha="center")
    ax.text(0.5 * (rc["survey_end_s"] + xr[1]), y_top - 0.4,
            "reconstructed from returns beyond the survey", fontsize=6,
            va="top", ha="center")
    ax.set_xlabel("Distance along the tube axis (m; beyond 301 m the "
                  "return-following axis)")
    ax.set_ylabel(ELEV)
    # key in the roof, between the surveyed ceiling and the surface: the
    # lower left now carries the surveyed floor
    hh, ll = ax.get_legend_handles_labels()
    i_ceil = ll.index("Ceiling, surveyed stations")
    hh.insert(i_ceil + 1, Line2D([], [], color=MPL["blue"], lw=0.6, marker=".", ms=3))
    ll.insert(i_ceil + 1, "Floor")
    ax.legend(hh, ll, fontsize=5.5, loc="center left", bbox_to_anchor=(0.0, 0.62),
              ncol=3, columnspacing=0.8, handlelength=1.4, handletextpad=0.5)
    ax_e = ax
    import figure_outer_grid as fog
    # horizontal fit first (a and b keep the data aspect), then the vertical
    # budget from a's fitted height: c and d share the block's height with
    # 12 mm between them for c's label and letter; e sits 12 mm below a
    for axx, box, aspect in ((ax_a, grid_cols[0], asp), (ax_b, grid_cols[1], asp),
                             (ax_c, grid_cols[2], None), (ax_d, grid_cols[2], None),
                             (ax_e, (L_OUT, R_OUT), None)):
        fog.fit_outer(fig, axx, *box, aspect_hw=aspect)
    H = fig.get_size_inches()[1] / MM
    pa = ax_a.get_position()
    # b has no y tick labels, so its fitted axes are wider (and, at the same
    # data aspect, taller) than a's: the block height is the taller of the two
    h_a = max(pa.height, ax_b.get_position().height) * H
    gap_lbl = 12.0
    h_cd = (h_a - gap_lbl) / 2.0
    for axx, y_top_ in ((ax_c, top), (ax_d, top + h_cd + gap_lbl)):
        q = axx.get_position()
        axx.set_position([q.x0, 1 - (y_top_ + h_cd) / H, q.width, h_cd / H])
    y_e = top + h_a + gap_lbl
    h_e = 170.0 - 12.0 - y_e
    q = ax_e.get_position()
    ax_e.set_position([q.x0, 12.0 / H, q.width, h_e / H])
    for axx, box in ((ax_c, grid_cols[2]), (ax_d, grid_cols[2]), (ax_e, (L_OUT, R_OUT))):
        fog.fit_outer(fig, axx, *box)
    fog.assert_outer(fig, [("a", ax_a, *grid_cols[0]), ("b", ax_b, *grid_cols[1]),
                           ("c", ax_c, *grid_cols[2]), ("d", ax_d, *grid_cols[2]),
                           ("e", ax_e, L_OUT, R_OUT)], label=f"{stem} ")
    place_letters(fig, [(ax_a, "a", "1970 plan overlay"),
                        (ax_b, "b", "Older surveys compared"),
                        (ax_c, "c", "Offset along the tube"),
                        (ax_d, "d", "Width comparison"),
                        (ax_e, "e", "Road crossing section")])
    save(fig, stem)


# ----------------------------------------------------------------------
# ED 6 (file stem ed9_): centreline plan, cross-section geometry, overburden
# ----------------------------------------------------------------------
# ----------------------------------------------------------------------
# Overburden panels shared by main-text Fig. 3c (profile) and Extended Data
# Fig. 6c, d (distribution, span); one implementation each, imported by
# make_nature_figures.py
# ----------------------------------------------------------------------
TAU_XLIM = (-0.8, 16.3)        # overburden axis shared by the distribution and span panels


def _roof_state():
    rows, s, x, y, tau, span, klass = load_roof()
    sig = float(rows[0]["sigma_tau"])
    assert abs(sig - PN["reg_sigma_tau_m"]) < 1e-6, (sig, PN["reg_sigma_tau_m"])
    rev = json.loads((OUT / "review_stats.json").read_text())["envelope"]
    return dict(s=s, x=x, y=y, tau=tau, span=span, klass=klass, sig=sig,
                it=klass == "intact", sky=klass == "skylight",
                excl=np.isin(klass, ["multipass", "inconsistent", "low_coverage", "no_dem"]),
                bands=skylight_bands(s, klass), beta=rev["beta"], rho=rev["rho_mid"])


def overburden_profile_panel(ax):
    """Overburden along the tube for the intact stations (green dots) with the
    +/-1.5 m systematic band, skylight reaches shaded and stations excluded
    by the consistency screen marked below zero."""
    d = _roof_state()
    s, tau, it, excl, sig = d["s"], d["tau"], d["it"], d["excl"], d["sig"]
    for lo, hi in d["bands"]:
        ax.axvspan(lo, hi, ymax=0.84, color=MPL["orange"], alpha=0.15, lw=0)
    tau_g = np.full(len(s), np.nan)
    tau_g[it] = tau[it]
    ax.fill_between(s, tau_g - sig, tau_g + sig, color=MPL["green"], alpha=0.18,
                    lw=0, label=f"systematic band ±{sig:.1f} m")
    ax.plot(s[it], tau[it], "o", ms=1.8, color=MPL["green"], label="intact roof")
    if excl.any():
        ax.plot(s[excl], np.full(excl.sum(), -0.8), "|", ms=5, color=C["flagged"],
                label="excluded by the consistency screen")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlim(0, float(s.max()))
    ax.set_ylim(-1.6, 19.5)
    ax.set_yticks([0, 5, 10, 15])
    ax.set_ylabel("Overburden $\\tau$ (m)")
    ax.set_xlabel("Distance along tube $s$ (m)")
    ax.legend(loc="upper right", ncol=3, handletextpad=0.5, borderaxespad=0.2,
              columnspacing=1.2, handlelength=1.5)
    ax.spines["left"].set_position(("outward", 2))
    print(f"  overburden profile: n intact {it.sum()}, excluded {excl.sum()}, "
          f"skylight {d['sky'].sum()}, sigma band {sig:.2f} m, bands {d['bands']}")


def overburden_distribution_panel(ax):
    """Histogram of overburden over the intact stations with the shielding-mass
    axis on top; returns the twin axes."""
    d = _roof_state()
    tau, it, rho = d["tau"], d["it"], d["rho"]
    med = float(np.median(tau[it]))
    ax.hist(tau[it], bins=16, color=MPL["green"], alpha=0.9)
    ax.axvline(med, color="k", lw=0.8)
    ax.set_xlim(*TAU_XLIM)
    ax.set_xticks([0, 5, 10, 15])
    ax.set_xlabel("Overburden $\\tau$ (m)")
    ax.set_ylabel("Stations")
    ax.spines["top"].set_visible(True)
    ax2 = ax.twiny()
    ax2.set_xlim(np.array(ax.get_xlim()) * rho / 10.0)     # m -> g cm^-2 at rho
    ax2.set_xlabel("Shielding mass (g cm$^{-2}$)")
    ax2.set_xticks([0, 1000, 2000, 3000])
    ax2.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax2.tick_params(labelsize=6)
    ax2.spines["right"].set_visible(False)
    print(f"  overburden distribution: median tau {med:.2f} m -> {med * rho / 10:.0f} "
          f"g cm^-2 at rho {rho:.0f} (paper_numbers shielding.median {PN['shielding']['median']})")
    return ax2


def overburden_span_panel(ax):
    """Overburden (x) against local span (y): intact stations as dots, skylight
    collapses as triangles at tau = 0, and the clamped-strip curves
    L = sqrt(sigma_t tau / (beta rho g)) for 0.5, 1 and 2.5 MPa."""
    d = _roof_state()
    tau, span, it, sky, beta, rho = d["tau"], d["span"], d["it"], d["sky"], d["beta"], d["rho"]
    ax.scatter(tau[it], span[it], s=7, color=MPL["green"], lw=0, label="Intact roof")
    ax.scatter(np.zeros(sky.sum()), span[sky], s=11, marker="^", color=MPL["orange"],
               lw=0, clip_on=False, zorder=5, label="Skylight collapse")
    taus = np.linspace(0.0, TAU_XLIM[1], 300)
    ymax = 34.0
    for st_mpa, ls, name in ((0.5, "--", "$\\sigma_t$ = 0.5 MPa"),
                             (1.0, "-.", "1 MPa"), (2.5, ":", "2.5 MPa")):
        L = np.sqrt(st_mpa * 1e6 * taus / (beta * rho * 9.81))
        ax.plot(taus, L, "k", ls=ls, lw=0.7)
        m_in = L <= ymax - 0.3
        xe, ye = taus[m_in][-1], L[m_in][-1]
        if ye >= ymax - 1.5:            # leaves through the top: label to its right
            ax.annotate(name, (xe, ye), xytext=(3, -1), textcoords="offset points",
                        fontsize=6, ha="left", va="top", color="0.2")
        else:                           # ends at the right edge: label above its end
            ax.annotate(name, (xe, ye), xytext=(0, 3), textcoords="offset points",
                        fontsize=6, ha="right", va="bottom", color="0.2")
    ax.set_xlim(*TAU_XLIM)
    ax.set_xticks([0, 5, 10, 15])
    ax.set_ylim(0, ymax)
    ax.set_xlabel("Overburden $\\tau$ (m)")
    ax.set_ylabel("Local span $L$ (m)")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncols=2, handletextpad=0.3,
              handlelength=1.0, borderaxespad=0.0, columnspacing=1.2)
    print(f"  overburden span: median span intact {np.median(span[it]):.2f} m, skylight "
          f"{np.median(span[sky]):.2f} m; L at tau = 6 m, 1 MPa = "
          f"{np.sqrt(1e6 * 6.0 / (beta * rho * 9.81)):.2f} m")


def ed9_geometry_profiles():
    """Extended Data Fig. 6: a cross-section geometry (area, then width and
    height, two strips sharing the along-tube axis, full width), b overburden
    distribution with the shielding-mass axis, c overburden against local
    span; b and c side by side beneath a on half the outer column each. The
    centreline plan view (formerly a) duplicated Extended Data Fig. 5a, which
    now carries its entrance and S1 to S3 labels. File stem ed9_ is ED Fig. 6."""
    d = _roof_state()
    s, klass, bands = d["s"], d["klass"], d["bands"]
    mrows = list(csv.DictReader(open(OUT / "morphometry.csv")))
    ok = [r for r in mrows if r["area"]]
    ms_ = np.array([float(r["s"]) for r in ok])
    A = np.array([float(r["area"]) for r in ok])
    W = np.array([float(r["width"]) for r in ok])
    Hh = np.array([float(r["height"]) for r in ok])
    smax = float(s.max())

    # Vertical budget (mm, from the top): margin; the two strips (the
    # along-tube axis is on the lower one); 12 mm for its label and letter
    # plus 9 mm for b's shielding axis; b and c to the remainder; 12 mm at
    # the bottom for their labels and letters.
    import figure_outer_grid as fog
    L_OUT, R_OUT, GAP = 2.0, 178.0, 4.0
    xl, wl = 18.0, 158.0              # first guess, refitted to the outer column
    top, gap = 3.0, 12.0
    h_b1, h_b2, b_gap = 36.0, 36.0, 2.0
    H = 170.0
    fig = new_fig(H)

    def bands_on(ax, ymax=1.0):
        for lo, hi in bands:
            ax.axvspan(lo, hi, ymax=ymax, color=MPL["orange"], alpha=0.15, lw=0)

    y_b1 = top
    axb1 = ax_mm(fig, xl, y_b1, wl, h_b1)
    bands_on(axb1)
    axb1.plot(ms_, A, lw=0.8, color=C["tube"])
    axb1.set_ylabel("Area (m$^2$)")
    axb1.set_xlim(0, smax)
    axb1.tick_params(labelbottom=False)
    axb1.set_ylim(0, 1.1 * A.max())
    axb1.set_yticks([0, 40, 80])
    y_b2 = y_b1 + h_b1 + b_gap
    axb2 = ax_mm(fig, xl, y_b2, wl, h_b2)
    bands_on(axb2)
    axb2.plot(ms_, W, lw=0.8, color=C["tube"], label="Width")
    axb2.plot(ms_, Hh, lw=0.8, color=MPL["green"], label="Height")
    axb2.set_ylabel("Extent (m)")
    axb2.set_xlim(0, smax)
    axb2.set_xlabel("Distance along tube $s$ (m)")
    axb2.legend(loc="upper right", ncols=2, handletextpad=0.4, handlelength=1.3,
                columnspacing=1.0, borderaxespad=0.2)
    for ax in (axb1, axb2):
        ax.spines["left"].set_position(("outward", 2))

    y_cd = y_b2 + h_b2 + gap + 9.0
    h_cd = H - 12.0 - y_cd
    print(f"  ed9: strips {h_b1:.0f} + {h_b2:.0f} mm, b, c {h_cd:.1f} mm, figure 180 x {H:.0f} mm")
    assert h_cd >= 38.0, h_cd
    w_cd = (R_OUT - L_OUT - GAP) / 2.0
    box_c, box_d = (L_OUT, L_OUT + w_cd), (R_OUT - w_cd, R_OUT)
    axc = ax_mm(fig, box_c[0] + 12, y_cd, w_cd - 14, h_cd)
    axd = ax_mm(fig, box_d[0] + 12, y_cd, w_cd - 14, h_cd)
    ax2 = overburden_distribution_panel(axc)
    overburden_span_panel(axd)
    for ax in fig.axes:
        for get, set_ in ((ax.get_xlabel, ax.set_xlabel), (ax.get_ylabel, ax.set_ylabel)):
            lab = get()
            if lab and lab[0].islower():
                set_(lab[0].upper() + lab[1:])
    fog.fit_outer(fig, [axb1, axb2], L_OUT, R_OUT)
    fog.fit_outer(fig, [axc, ax2], *box_c)
    fog.fit_outer(fig, axd, *box_d)
    fog.assert_outer(fig, [("a", [axb1, axb2], L_OUT, R_OUT),
                           ("b", [axc, ax2], *box_c), ("c", axd, *box_d)], label="ed9 ")
    place_letters(fig, [([axb1, axb2], "a", "Cross-section geometry"),
                        ([axc, ax2], "b", "Overburden distribution"),
                        (axd, "c", "Overburden vs span")])
    save(fig, "ed9_geometry_profiles")


# ----------------------------------------------------------------------
# ED tables
# ----------------------------------------------------------------------
def mission_rows():
    ev = json.load(open(OUT_ED / "mission_evidence.json"))["bags"]
    f1, f2 = ev["first_long_flight"], ev["second_long_flight"]

    def n_iter(b):
        hits = b["rosout"]["keyword_hits"]
        it = [int(m.group(1)) for kw in hits for _, _, msg in hits[kw]
              for m in [re.search(r"Planning iter -> (\d+)", msg)] if m]
        return max(it)

    def col(b):
        bt = b["bt_transitions"]
        return [
            f"{b['pose']['duration_s']:.0f}",
            f"{b['pose']['path_length_m']:.0f}",
            f"{b['pose']['max_dist_from_start_m']:.1f}",
            f"{b['pose']['z_range_m']:.1f}",
            f"{n_iter(b)}",
            f"{bt['n_total']:,}",
            f"{bt['failures_by_node'].get('RunLocalPlanner', 0)}",
            f"{bt['by_node']['CheckPlanValidity']} / "
            f"{bt['failures_by_node'].get('CheckPlanValidity', 0)}",
            f"{b['execution_complete']['n']}",
            f"{b['homing_path']['n_waypoints'][0]} → "
            f"{b['homing_path']['n_waypoints'][-1]}",
        ]

    names = ["Recorded mission duration (s)",
             "Flown path length, odometry (m)",
             "Furthest excursion from launch (m)",
             "Vertical range of trajectory (m)",
             "Planning iterations",
             "Behaviour tree transitions (1 Hz tick)",
             "Local-planner failures (single recovered burst)",
             "Segment-validity checks run / failed",
             "Planned segments executed to completion",
             "Return-route waypoints maintained (first → last)"]
    c1, c2 = col(f1), col(f2)
    return [[n, a, b] for n, a, b in zip(names, c1, c2)]


def planner_rows():
    pp = json.load(open(OUT_LEGACY / "planner_params.json"))
    mp, rb, pl = pp["mapping"], pp["robot"], pp["planner"]
    sm = pl["sensor_model"]
    rmax = float(re.search(r"max_range ([0-9.]+) m", sm).group(1))
    rres = float(re.search(r"ray resolution ([0-9.]+) rad", sm).group(1))
    bb = rb["bounding_box_m"]
    return [
        ["Vehicle bounding box", "", f"{bb[0]:g} × {bb[1]:g} × {bb[2]:g} m"],
        ["Clearance inflation margin", "δ", f"{rb['clearance_extension_m']:g} m"],
        ["Path safety extension", "", f"{rb['safety_extension_m']:g} m"],
        ["Gain-model sensor range", "$r_{\\max}$", f"{rmax:g} m"],
        ["Gain-model ray spacing", "", f"{rres:.2f} rad"],
        ["Local sampling space", "", f"±{pl['local_bounded_space_m']:g} m cube"],
        ["Maximum local graph size", "", f"{pl['num_vertices_max']} vertices"],
        ["Maximum edge length", "", f"{pl['edge_length_max_m']:.1f} m"],
        ["Executed path truncation", "", f"{pl['traverse_length_max_m']:g} m"],
        ["Gain weight (applied to the normalised gain ĝ)", "$w_g$",
         f"{pl['unknown_voxel_gain']:g}"],
        ["Heading-change penalty weight", "$w_\\psi$", f"{pl['path_direction_penalty']:g}"],
        ["Path-length penalty weight", "$w_d$", f"{pl['path_length_penalty']:g}"],
        ["Cruise / homing speed limit", "",
         f"{pl['v_max_mps']:.1f} / {pl['v_homing_mps']:.1f} m s$^{{\\mathrm{{-1}}}}$"],
        ["Yaw rate limit", "", f"{pl['yaw_rate_max_radps']:g} rad s$^{{\\mathrm{{-1}}}}$"],
        ["Exploration time budget", "", f"{int(pl['exploration_time_budget_s']):,} s"],
        ["Onboard map voxel size", "$\\ell$", f"{mp['tsdf_voxel_size_m']:g} m"],
        ["Map ray integration length", "$r_{\\mathrm{map}}$", f"{mp['max_ray_length_m']:g} m"],
        ["ESDF truncation distance", "", f"{mp['esdf_max_distance_m']:.1f} m"],
    ]


def ed_table1_missions():
    rows = mission_rows()
    fig = new_fig(60.0)
    h = draw_table(fig, 0, 1.0, 180.0, ["", "Flight 1", "Flight 2"], rows,
                   col_w=[100, 40, 40], align=["left", "center", "center"],
                   row_h=3.4)
    fig.set_size_inches(W_MM * MM, (h + 2.0) * MM)
    _refit_axes(fig, 60.0, h + 2.0)
    save(fig, "ed_table1_missions")


def ed_table2_planner_params():
    """Two booktabs tables on one page: the platform and survey
    configuration (formerly ED Fig. 2c) above the planner parameters."""
    fig = new_fig(170.0)
    prow, secs = platform_rows()
    y = 1.0
    h1 = draw_table(fig, 0, y, 180.0, ["Component", "Configuration"], prow,
                    col_w=[28, 152], section_rows=secs)
    y += h1 + 5.0
    rows = planner_rows()
    h2 = draw_table(fig, 0, y, 180.0, ["Parameter", "Symbol", "Value"], rows,
                    col_w=[100, 30, 50], align=["left", "center", "center"],
                    row_h=3.4)
    y += h2 + 1.0
    fig.set_size_inches(W_MM * MM, y * MM)
    _refit_axes(fig, 170.0, y)
    save(fig, "ed_table2_planner_params")


# ----------------------------------------------------------------------
ITEMS = {
    "ed1": ed1_site_photos,
    "ed2": ed2_platform_architecture,
    "ed3": ed3_planner_behaviour,
    "ed4": ed4_deployments,
    "ed5": ed5_registration_consistency,
    "ed6": ed6_centreline_morphometry,
    "ed7": ed7_dem_validation,
    "ed8": ed8_survey1970,
    "ed9": ed9_geometry_profiles,
    "ed_table1": ed_table1_missions,
    "ed_table2": ed_table2_planner_params,
}

if __name__ == "__main__":
    only = None
    if "--only" in sys.argv:
        only = sys.argv[sys.argv.index("--only") + 1].split(",")
    FIGS.mkdir(parents=True, exist_ok=True)
    print("Nature Extended Data items ->", FIGS)
    for k, fn in ITEMS.items():
        if only and k not in only:
            continue
        if k == "ed4" and not only:
            # analysis/make_nature_ed4_deployments.py writes the real ED4
            # (thesis figures) to the same file; the placeholder here is
            # only produced on an explicit --only ed4
            print("[ed4] skipped (placeholder; see make_nature_ed4_deployments.py)")
            continue
        print(f"[{k}]")
        fn()
