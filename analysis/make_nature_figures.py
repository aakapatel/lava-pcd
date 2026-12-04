"""Nature initial submission: the five main figures (plan/13 Step 4).

Reuses the panel code of make_figures.py (roof/morphometry helpers, the
planetary figure) and make_merged_showcase_figure.py (plan view, long section,
transverse slice) and the showcase render, reading every number from
ANALYSIS_OUT (default analysis_out_v14, the v9 paper run with the main-passage span rule). Nothing is hand-typed: values that
appear on the figures come from paper_numbers.json, review_stats.json or the
CSVs, and anything computed here is printed so it can be checked.

Nature rules applied: 180 mm wide, at most 170 mm tall; Nimbus Sans
(Helvetica clone) embedded; 7 pt text, 6 pt ticks, bold 8 pt panel letters;
axis labels lower-case with a first capital and a space before the unit;
thousands with commas; keys on the figure only where they aid reading.

Outputs (PDF + 300 dpi PNG) in analysis_out_v10/figures_nature/:
    fig1_anatomy_site   tube anatomy schematic (vector) + site map on the ortho
    fig2_survey         photographs, map growth, global graph (rasters)
    fig3_merged_model   co-registered model (render, plan, long section, slice)
    fig4_geometry_cover along-tube geometry and cover (six panels)
    fig5_planetary      planetary comparison (fig_planetary of make_figures)

Run from the repo root:
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/make_nature_figures.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("ANALYSIS_OUT", str(ROOT / "analysis_out_v14")))
OUT10 = ROOT / "analysis_out_v10"
FIGS = OUT10 / "figures_nature"
SCRATCH = OUT10 / "figures_nature_scratch"   # where the reused scripts drop their own copies
MS_FIGS = (ROOT.parent / "_Nature__Autonomous_aerial_reconnaissance_of_a_basaltic_"
           "lava_tube_reveals_interior_morphology_and_roof_thickness_distribution_"
           "for_planetary_subsurface" / "figures")   # read-only source of rasters
ORTHO = Path("/home/aakapatel/Nature Journal Article Autonomous lava tube mapping/"
             "Birgir_data_and_papers_08_sep/20250828_Raufarholshellir_ORTHO_ISN16.tif")
ORIGIN = (479158.0, 7089826.0)          # local frame = EPSG:32627 minus this
MAPS = ROOT / "maps"

# the reused modules read their inputs from the environment at import time
os.environ.setdefault("ANALYSIS_OUT", str(OUT))
os.environ["FIGS_DIR"] = str(SCRATCH)
os.environ.setdefault("ROOF_DEM_PCD", str(MAPS / "aerial_isn16_ortho_dem.pcd"))
os.environ.setdefault("SHOWCASE_TUBE_PCD", str(MAPS / "flf_10cm_ed_ortho.pcd"))
os.environ.setdefault("SHOWCASE_SURFACE_PCD", str(MAPS / "aerial_isn16_ortho_surface_10cm.pcd"))
os.environ.setdefault("EDFIG_SHELL_PCD", str(MAPS / "flf_30cm_ed_ortho.pcd"))
os.environ.setdefault("EDFIG_SECT_PCD", str(MAPS / "flf_10cm_ed_ortho.pcd"))
os.environ.setdefault("EDFIG_AERIAL_PCD", str(MAPS / "aerial_isn16_ortho_10cm.pcd"))
SCRATCH.mkdir(parents=True, exist_ok=True)
FIGS.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "analysis"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse, Polygon, Circle, Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter
import matplotlib.patheffects as pe

import make_figures as mf                      # noqa: E402  (helpers + planetary)
import make_merged_showcase_figure as msf      # noqa: E402  (plan, long section, slice)
import make_ed_figures as edf                  # noqa: E402  (point-cloud loaders)
# the two panels promoted from Extended Data (the skylight constellation of
# Fig. 3a and the onboard-against-offline zones of Fig. 2d) are drawn by the
# Extended Data script, so there is one implementation of each
import make_nature_ed_figures as ned           # noqa: E402
import figure_outer_grid as fog                # noqa: E402

MM = 1.0 / 25.4
# Figure 3a's skylight ring/label colour against the orthomosaic
# background, chosen after comparing both at 250 dpi (see the panel
# manifest for which, and why)
SKY_STYLE = "white"
# matplotlib's own default categorical colours, used in place of the
# shared Okabe-Ito palette C for the specific series named in this pass
# (Fig. 3b's lines, Fig. 4's teal/green series and skylight bands); C is
# left as it is everywhere else in this script
MPL = dict(blue="#1f77b4", orange="#ff7f0e", green="#2ca02c")
# ned and the modules it imports set their own rcParams at import time; the
# Nature style below is applied afterwards and is the one that takes effect
plt.rcParams.update({
    "font.family": "Nimbus Sans",
    "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
    "legend.fontsize": 6, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False,
    # Type 42 (CID, as in the Extended Data script). Type 3 cannot be written
    # once make_nature_ed_figures has been imported: its TextToPath instance
    # leaves the NimbusSans glyph map in a state matplotlib's Type 3 subsetter
    # rejects ("bytes must be in range(0, 256)").
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "Nimbus Sans",
    "mathtext.it": "Nimbus Sans:italic", "mathtext.bf": "Nimbus Sans:bold",
    "savefig.dpi": 300,
})
C = mf.C
ELEV_LABEL = "Elevation (m a.s.l., ISH2004)"
_datum = json.loads((OUT / "datum.json").read_text())
assert _datum["elevation_axis_label"].lower() == ELEV_LABEL.lower(), _datum

PN = json.loads((OUT / "paper_numbers.json").read_text())
REV = json.loads((OUT / "review_stats.json").read_text())
HOLES = json.loads((OUT / "aerial_holes.json").read_text())["holes"][:3]


# ------------------------------------------------------------------ helpers
def mm_axes(fig, x, y, w, h, **kw):
    """Axes placed in millimetres from the lower-left corner of the figure."""
    W, H = fig.get_size_inches() / MM
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


def comma_fmt(ax, which="x"):
    axis = ax.xaxis if which == "x" else ax.yaxis
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))


def capitalise_labels(fig):
    """Nature: lower-case labels with the first letter capitalised."""
    for ax in fig.axes:
        for get, set_ in ((ax.get_xlabel, ax.set_xlabel), (ax.get_ylabel, ax.set_ylabel)):
            t = get()
            if t and t[0].islower():
                set_(t[0].upper() + t[1:])


def clamp_fonts(fig, max_pt=7.0):
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_fontsize() > max_pt and t.get_fontweight() != "bold":
            t.set_fontsize(max_pt)


def place_letters(fig, panels):
    """panels: list of (axes or [axes], letter, descriptor, group or None,
    (dx, dy) mm). The letter and its descriptor sit below the lower-left
    corner of the panel's tight bbox (ticks and axis labels included, so
    the pair clears the x-axis label when there is one); panels in the
    same group share the left-most x so a column of letters lines up.
    Letter: bold 8 pt. Descriptor: regular 7 pt, same baseline, 1 mm to
    the right of the letter."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.get_size_inches() * fig.dpi
    boxes = []
    for axes, letter, desc, group, off in panels:
        axes = axes if isinstance(axes, (list, tuple)) else [axes]
        bb = matplotlib.transforms.Bbox.union([a.get_tightbbox(r) for a in axes])
        boxes.append([bb.x0 / W, bb.y0 / H, letter, desc, group, off])
    for g in {b[4] for b in boxes if b[4] is not None}:
        x0 = min(b[0] for b in boxes if b[4] == g)
        for b in boxes:
            if b[4] == g:
                b[0] = x0
    Wmm, Hmm = fig.get_size_inches() / MM
    for x, y, letter, desc, _, (dx, dy) in boxes:
        xb = x + dx / Wmm
        # the baseline must clear its own cap height (about 2 mm at 8 pt
        # bold), not just the 0.6 mm gap below the panel
        yb = y - (2.8 + dy) / Hmm
        t = fig.text(xb, yb, letter, fontsize=8, fontweight="bold",
                     ha="left", va="baseline")
        bb_l = t.get_window_extent(renderer=r)
        if desc:
            fig.text(bb_l.x1 / W + 1.0 / Wmm, yb, desc, fontsize=7,
                     fontweight="normal", ha="left", va="baseline")


def save(fig, name):
    if os.environ.get("OUTER_REPORT"):
        fog.report_all(fig, label=f"{name} ")
    fig.savefig(FIGS / f"{name}.pdf")
    fig.savefig(FIGS / f"{name}.png", dpi=300)
    w, h = fig.get_size_inches() / MM
    print(f"{name}: {w:.0f} x {h:.0f} mm")
    plt.close(fig)


def halo(lw=1.6, color="w"):
    return [pe.withStroke(linewidth=lw, foreground=color)]


# ================================================================== figure 1
def anatomy_panel(ax):
    """Lava-tube anatomy, long section (own vector art after lt_fix.jpg).

    Stretched 1.45x in x only (a longer conduit and surface, not a taller
    or thinner one) so the panel reads correctly at the full page width:
    every feature's position scales by that factor, but no feature's own
    size does (the skylight stays 8 units wide, the robot and the blocks
    stay the size they were), so nothing in the drawing looks enlarged or
    distorted, only further apart."""
    ax.set_axis_off()
    SOIL, ROOF, LINE, BED = "#d8c8a4", "#7a675a", "#5b4b41", "#6c5b50"
    VOID, SNOW, BLOCK, SKY = "#eaf0f4", "#ffffff", "#a9a198", "0.25"
    ax.set_xlim(-3, 145)
    ax.set_ylim(-1, 40)
    xs = np.linspace(0, 142, 571)
    z_s = 25 + 0.7 * np.sin(xs / 9.0) + 0.35 * np.sin(xs / 3.7 + 1)   # surface
    z_c = 15 + 0.9 * np.sin(xs / 7.0 + 1)                             # ceiling
    z_f = 6 + 0.5 * np.sin(xs / 5.0)                                  # floor
    xl, xr = 45.0, 53.0                     # skylight aperture at the ceiling
    xt = 126.0                              # collapse trench begins
    XMAX = 140.0                            # right edge of the trench rubble

    def seg(mask):
        return xs[mask], z_s[mask], z_c[mask], z_f[mask]

    # bedrock below the floor, everywhere
    ax.fill_between(xs, -1, z_f, color=BED, lw=0)
    # roof left of the skylight and right of it up to the trench; the rim is
    # flared (wider at the surface than at the ceiling)
    zs_at = lambda q: float(np.interp(q, xs, z_s))
    zc_at = lambda q: float(np.interp(q, xs, z_c))
    for lo, hi, lo_c, hi_c in ((0.0, xl - 1.2, 0.0, xl), (xr + 1.2, xt, xr, xt)):
        ms_ = (xs >= lo) & (xs <= hi)
        mc_ = (xs >= lo_c) & (xs <= hi_c)
        top = np.column_stack([xs[ms_], z_s[ms_]])
        bot = np.column_stack([xs[mc_][::-1], z_c[mc_][::-1]])
        poly = np.vstack([top, bot])
        ax.add_patch(Polygon(poly, closed=True, fc=ROOF, ec=LINE, lw=0.5))
        ax.fill_between(xs[ms_], z_s[ms_] - 1.6, z_s[ms_], color=SOIL, lw=0)
        ax.plot(xs[ms_], z_s[ms_], color=LINE, lw=0.6)
        for k, d in enumerate((3.2, 5.6, 7.6)):
            ax.plot(xs[ms_], z_s[ms_] - d + 0.25 * np.sin(xs[ms_] / 4 + k), color=LINE,
                    lw=0.35, alpha=0.8)
    # trench: surface drops to a rubble floor; the conduit opens into it
    ztr = 9.0
    ax.add_patch(Polygon([[xt, zs_at(xt)], [xt, zc_at(xt)], [xt, z_f[np.argmin(np.abs(xs - xt))]],
                          [xt + 4, ztr], [XMAX, ztr + 0.8], [XMAX, -1], [xt, -1]],
                         closed=True, fc=BED, ec="none"))
    ax.fill_between(xs[xs <= xt], z_f[xs <= xt], z_c[xs <= xt], color=VOID, lw=0)
    ax.plot([xt, xt], [zs_at(xt), zc_at(xt)], color=LINE, lw=0.6)
    ax.plot([xt, xt + 4, XMAX], [z_f[np.argmin(np.abs(xs - xt))], ztr, ztr + 0.8],
            color=LINE, lw=0.6)
    # snow cone under the skylight (centred under it, as before), breakdown
    # blocks on the floor (same positions as before, scaled 1.45x in x only)
    ax.add_patch(Polygon([[41.0, 6.3], [49.0, 13.5], [57.5, 6.2]], fc=SNOW, ec="0.4", lw=0.5))
    rng = np.random.default_rng(3)
    for bx, by, r in ((17.4, 6.6, 1.1), (24.7, 6.2, 0.8), (71.1, 6.4, 1.2), (79.8, 6.0, 0.7),
                      (91.4, 6.3, 0.9), (107.3, 6.1, 1.3), (116.0, 6.4, 0.8), (130.5, 9.6, 1.0),
                      (136.3, 9.9, 1.4), (137.0, 9.8, 0.8), (65.3, 6.1, 0.6), (34.8, 6.0, 0.7)):
        ang = rng.uniform(0, 2 * np.pi, 5)
        ang.sort()
        pts = np.column_stack([bx + r * np.cos(ang), by + 0.75 * r * np.sin(ang) + 0.5 * r])
        ax.add_patch(Polygon(pts, fc=BLOCK, ec="0.3", lw=0.4))
    # orbiter: body, panels, view cone to the aperture (centred over the
    # skylight, as before)
    ox, oz = 49.0, 36.5
    ax.add_patch(Rectangle((ox - 0.9, oz - 0.6), 1.8, 1.2, fc=SKY, ec="none"))
    ax.plot([ox - 4.2, ox - 0.9], [oz, oz], color=SKY, lw=2.2)
    ax.plot([ox + 0.9, ox + 4.2], [oz, oz], color=SKY, lw=2.2)
    ax.plot([ox, xl - 1.2], [oz - 0.6, 25.4], color=SKY, lw=0.5, ls=(0, (2, 2)))
    ax.plot([ox, xr + 1.2], [oz - 0.6, 25.4], color=SKY, lw=0.5, ls=(0, (2, 2)))
    # robot in the conduit with lidar rays (same fraction of the way along
    # the right-hand roof segment as before, 0.49 of the way from the
    # skylight to the trench)
    rx, rz = 89.0, 10.5
    ax.plot([rx - 1.6, rx + 1.6], [rz, rz], color=SKY, lw=1.6)
    for dx in (-1.6, 1.6):
        ax.add_patch(Ellipse((rx + dx, rz + 0.35), 1.6, 0.5, fc="none", ec=SKY, lw=0.6))
    for ang in np.linspace(0.35, np.pi - 0.35, 6):
        L = 30.0
        px, pz = rx + L * np.cos(ang), rz + L * np.sin(ang)
        tt = np.linspace(0, 1, 200)
        qx, qz = rx + tt * (px - rx), rz + tt * (pz - rz)
        inside = (qz <= np.interp(qx, xs, z_c)) & (qx >= 0) & (qx <= xt)
        k = np.argmax(~inside) if (~inside).any() else len(tt) - 1
        ax.plot(qx[:k], qz[:k], color=SKY, lw=0.4, ls=(0, (1.5, 2)), alpha=0.9)
    # overburden arrow, at the same fraction (0.69) along the right-hand
    # roof segment as before
    i = np.argmin(np.abs(xs - 104))
    ax.annotate("", (104, z_s[i]), (104, z_c[i]),
                arrowprops=dict(arrowstyle="<->", color="k", lw=0.7, shrinkA=0, shrinkB=0))
    ax.text(105.2, 0.5 * (z_s[i] + z_c[i]), "Overburden $\\tau$", fontsize=7, va="center",
            ha="right")
    # labels: dark text over the white sky and the pale void, white text on
    # rock. Edge-anchored labels (near x = 0 on either side of the mirror)
    # keep their original small offset; labels anchored to a feature move
    # with that feature, by the same 1.45x and/or fixed offset used above.
    kw = dict(fontsize=6.5, color="0.15")
    ax.text(2, 27.3, "Surface", ha="right", **kw)
    ax.annotate("Soil, tephra", (21, z_s[np.argmin(np.abs(xs - 21))] - 0.8), (19, 31.5),
                fontsize=6.5, color="0.15", ha="center",
                arrowprops=dict(arrowstyle="-", color="0.3", lw=0.5))
    ax.text(4, 19.8, "Basalt roof\n(stacked flow units)", fontsize=6.5, color="w", va="center",
            ha="right")
    ax.text(20, 11.5, "Drained\nconduit", fontsize=6.5, color="0.2", ha="center", va="center")
    ax.text(58.5, 9.3, "Snow cone", fontsize=6.5, color="0.2", ha="right", va="center")
    ax.annotate("Breakdown blocks", (34.8, 6.4), (40.8, 2.2), fontsize=6.5, color="w",
                ha="center", arrowprops=dict(arrowstyle="-", color="w", lw=0.5))
    ax.text(56.5, 29.0, "Skylight: the one feature seen\nfrom above and from within",
            fontsize=6.5, ha="right", va="center", color="0.15")
    ax.text(ox + 5.0, oz, "What orbit sees: the aperture", fontsize=6.5, va="center",
            ha="right")
    ax.annotate("What the robot sees: the void from inside", (rx, rz - 0.6), (100, 2.2),
                fontsize=6.5, color="w", ha="center",
                arrowprops=dict(arrowstyle="-", color="w", lw=0.5))
    ax.text(132.5, 27.5, "Collapse trench\n(entrance)", fontsize=6.5, ha="center", va="bottom",
            color="0.15")
    ax.text(1.0, 2.2, "Basalt", fontsize=6.5, color="w", ha="right")
    # mirror: the entrance/collapse trench moves to the left edge, the open
    # conduit to the right; shapes and arrow/leader endpoints (all in data
    # coordinates) flip together, text glyphs stay upright (not mirrored)
    ax.invert_xaxis()


def cross_section_panel(ax):
    """Small transverse section defining span L and the ceiling."""
    ax.set_axis_off()
    SOIL, ROOF, LINE, BED, VOID = "#d8c8a4", "#7a675a", "#5b4b41", "#6c5b50", "#eaf0f4"
    ax.set_xlim(-16, 16)
    ax.set_ylim(-1, 27)
    xs = np.linspace(-16, 16, 200)
    z_s = 22 + 0.4 * np.sin(xs / 3.0)
    # conduit outline: arched ceiling, flatter floor
    th = np.linspace(0, np.pi, 100)
    L = 18.0
    cx_, cz_ = (L / 2) * np.cos(th), 6.5 + 7.0 * np.sin(th) ** 0.9
    fx, fz = np.linspace(L / 2, -L / 2, 60), 6.5 - 1.2 * np.cos(np.linspace(-1.2, 1.2, 60))
    void = np.vstack([np.column_stack([cx_, cz_]), np.column_stack([fx, fz])])
    ax.fill_between(xs, -1, z_s, color=BED, lw=0)
    ax.fill_between(xs, z_s - 6.8, z_s, color=ROOF, lw=0)
    ax.fill_between(xs, z_s - 1.4, z_s, color=SOIL, lw=0)
    ax.plot(xs, z_s, color=LINE, lw=0.6)
    for d in (3.0, 5.0):
        ax.plot(xs, z_s - d, color=LINE, lw=0.35, alpha=0.8)
    ax.add_patch(Polygon(void, closed=True, fc=VOID, ec=LINE, lw=0.6))
    # span L at the widest, overburden at the crown
    yL = 6.9
    ax.annotate("", (-L / 2, yL), (L / 2, yL),
                arrowprops=dict(arrowstyle="<->", color="k", lw=0.7, shrinkA=0, shrinkB=0))
    ax.text(0, yL + 0.7, "Span $L$", fontsize=7, ha="center", va="bottom")
    zc = 13.5
    ax.annotate("", (0, float(np.interp(0, xs, z_s))), (0, zc),
                arrowprops=dict(arrowstyle="<->", color="k", lw=0.7, shrinkA=0, shrinkB=0))
    ax.text(0.8, 0.5 * (zc + 22), "$\\tau$", fontsize=7, va="center")
    ax.text(0, 25.2, "Cross-section", fontsize=6.5, ha="center", color="0.15")
    ax.text(0, 11.0, "Highest ceiling", fontsize=6, ha="center", color="0.3")


def iceland_coast():
    """Iceland coastline: Natural Earth 50 m, cached as a small JSON extract."""
    small = OUT10 / "iceland_coastline_ne50m.json"
    if small.exists():
        return json.loads(small.read_text())
    big = OUT10 / "ne_50m_coastline.geojson"
    if not big.exists():
        return None
    feats = json.loads(big.read_text())["features"]
    lines = []
    for f in feats:
        b = f.get("bbox") or [0, 0, 0, 0]
        if -25 < b[0] and b[2] < -13 and 63 < b[1] and b[3] < 67:
            g = f["geometry"]
            parts = g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]
            lines.extend(parts)
    small.write_text(json.dumps(lines))
    return lines


def ortho_background_sampler():
    """A background callable for make_merged_showcase_figure.panel_b
    (Figure 3a): samples the same orthomosaic GeoTIFF site_map() (Fig. 1b)
    uses, onto whatever local-frame (x, y) grid panel_b asks for, the same
    way site_map itself does it. Returns RGB in 0-1.

    Reads the tile at the GeoTIFF's own native pixel (dec=1, about 3.1 cm;
    site_map's dec=4 would under-sample panel_b's own 4 cm query grid and
    print as soft, visibly blocky 12 cm cells rather than crisp detail)."""
    import rasterio
    from pyproj import Transformer
    tr = Transformer.from_crs(32627, 8088, always_xy=True)

    def sampler(QX, QY, shape):
        Xp, Yp = tr.transform(QX + ORIGIN[0], QY + ORIGIN[1])
        with rasterio.open(ORTHO) as r:
            assert r.crs.to_epsg() == 8088, r.crs
            rr, cc = rasterio.transform.rowcol(r.transform, Xp, Yp)
            rr, cc = np.asarray(rr), np.asarray(cc)
            r0, c0, dec = rr.min(), cc.min(), 1
            hh, ww = rr.max() - r0 + 1, cc.max() - c0 + 1
            tile = r.read([1, 2, 3], window=rasterio.windows.Window(c0, r0, ww, hh),
                          out_shape=(3, hh // dec, ww // dec))
        img = tile[:, np.clip((rr - r0) // dec, 0, tile.shape[1] - 1),
                   np.clip((cc - c0) // dec, 0, tile.shape[2] - 1)]
        img = img.reshape(3, shape[0], shape[1]).transpose(1, 2, 0)
        return img.astype(float) / 255.0

    return sampler


def site_map(fig, x0, y0, w, h):
    """Orthomosaic crop with the centreline, skylights, entrance, road,
    rotated to the tube's own principal axis (the frame already shared by
    Figs. 2 to 4 via make_merged_showcase_figure.rot) so the entrance sits
    at the left and the tube runs left to right. The raster is resampled
    on that rotated grid; every overlay is drawn in the same rotated (u, v)
    frame, including the north arrow, which no longer points up the page."""
    import rasterio
    from pyproj import Transformer

    cl = list(csv.DictReader(open(OUT / "centreline.csv")))
    cx = np.array([float(r["x"]) for r in cl]); cy = np.array([float(r["y"]) for r in cl])
    cs = np.array([float(r["s"]) for r in cl])
    cu, cv = msf.rot(cx, cy)
    cxm, cym = msf.cx.mean(), msf.cy.mean()
    rot_deg = np.degrees(np.arctan2(msf.ax0[1], msf.ax0[0]))

    def inv_rot(u, v):
        p = msf.ROT.T @ np.stack([np.atleast_1d(u), np.atleast_1d(v)])
        return p[0] + cxm, p[1] + cym

    # v the centreline actually reaches (-17.5 to 39.4 m) with real margin
    # on both sides, so the tube sits away from the frame edges and every
    # station label stays inside it
    ulim, vlim = (-162.0, 170.0), (-23.0, 96.0)
    step = 0.25
    tr = Transformer.from_crs(32627, 8088, always_xy=True)
    us = np.arange(ulim[0], ulim[1], step)
    vs = np.arange(vlim[0], vlim[1], step)
    UU, VV = np.meshgrid(us, vs)
    Xl, Yl = inv_rot(UU.ravel(), VV.ravel())
    Xp, Yp = tr.transform(Xl + ORIGIN[0], Yl + ORIGIN[1])
    with rasterio.open(ORTHO) as r:
        assert r.crs.to_epsg() == 8088, r.crs
        rr, cc = rasterio.transform.rowcol(r.transform, Xp, Yp)
        rr, cc = np.asarray(rr), np.asarray(cc)
        r0, c0, dec = rr.min(), cc.min(), 4      # read at ~12 cm, sample at 25 cm
        hh, ww = rr.max() - r0 + 1, cc.max() - c0 + 1
        tile = r.read([1, 2, 3], window=rasterio.windows.Window(c0, r0, ww, hh),
                      out_shape=(3, hh // dec, ww // dec))
    img = tile[:, np.clip((rr - r0) // dec, 0, tile.shape[1] - 1),
               np.clip((cc - c0) // dec, 0, tile.shape[2] - 1)]
    img = img.reshape(3, len(vs), len(us)).transpose(1, 2, 0)

    ax = mm_axes(fig, x0, y0, w, h)
    ax.imshow(img, extent=[ulim[0], ulim[1], vlim[0], vlim[1]], origin="lower",
              interpolation="bilinear")
    # road (OpenStreetMap way 620673065, nodes lon/lat -> local frame -> rotated)
    d = json.loads((OUT / "osm_way_620673065.json").read_text())
    nodes = {e["id"]: (e["lon"], e["lat"]) for e in d["elements"] if e["type"] == "node"}
    way = [e for e in d["elements"] if e["type"] == "way"][0]
    tr2 = Transformer.from_crs(4326, 32627, always_xy=True)
    road = np.array([tr2.transform(*nodes[n]) for n in way["nodes"]]) - np.array(ORIGIN)
    ru, rv = msf.rot(road[:, 0], road[:, 1])
    ax.plot(ru, rv, color="k", lw=0.6, ls=(0, (4, 2)))
    # 1970 map-sheet medial line beyond the survey (tube continuation)
    g = np.load(OUT / "survey1970_georef.npz")
    med = g["map_medial_local"]
    arc = g["map_medial_arc"]
    s70 = json.loads((OUT / "survey1970.json").read_text())["map_sheet_1970"]["medial"]
    beyond = arc >= s70["our_last_station_nearest_1970_arc_m"]
    mu, mv = msf.rot(med[beyond, 0], med[beyond, 1])
    ax.plot(mu, mv, color="w", lw=0.8, ls=(0, (2, 2)), alpha=0.9)
    # lidar centreline with 50 m ticks
    ax.plot(cu, cv, color="k", lw=2.0, alpha=0.5)
    ax.plot(cu, cv, color="w", lw=1.1)
    for sk in range(0, int(cs.max()) + 1, 50):
        i = np.argmin(np.abs(cs - sk))
        ax.plot(cu[i], cv[i], "o", ms=2.6, mfc="w", mec="k", mew=0.4)
        if sk > 0:
            ax.annotate(f"{sk}", (cu[i], cv[i]), xytext=(5, -1), textcoords="offset points",
                        fontsize=6, color="k", path_effects=halo(1.4), va="center")
    # skylights
    for j, hh_ in enumerate(HOLES):
        hu, hv = msf.rot(np.array([hh_["centroid"][0]]), np.array([hh_["centroid"][1]]))
        ax.add_patch(Ellipse((hu[0], hv[0]), 2 * hh_["semi_major"] + 6,
                             2 * hh_["semi_minor"] + 6,
                             angle=np.degrees(hh_["orientation"]) - rot_deg,
                             fill=False, ec=C["skylight"], lw=1.0))
        ax.annotate(f"S{j+1}", (hu[0], hv[0]), xytext=(0, 8), textcoords="offset points",
                    fontsize=7, fontweight="bold", color=C["skylight"], ha="center",
                    va="bottom", path_effects=halo(1.6))
    # entrance = station s = 0 (the 1970 tie point "entrance line midpoint")
    ax.plot(cu[0], cv[0], marker="v", ms=5, mfc="w", mec="k", mew=0.6)
    ax.annotate("Entrance", (cu[0], cv[0]), xytext=(6, -6), textcoords="offset points",
                fontsize=6.5, path_effects=halo(1.6))
    ax.annotate("Survey end,\n$s$ = %d m" % round(cs.max()), (cu[-1], cv[-1]),
                xytext=(-9, 16), textcoords="offset points", fontsize=6, ha="right",
                path_effects=halo(1.6))
    # road label: midpoint and local bearing of the road segment inside the frame
    near = (ru >= ulim[0]) & (ru <= ulim[1]) & (rv >= vlim[0]) & (rv <= vlim[1])
    if near.sum() >= 2:
        ri = np.where(near)[0]
        rmid = ri[len(ri) // 2]
        road_ang = np.degrees(np.arctan2(rv[ri[-1]] - rv[ri[0]], ru[ri[-1]] - ru[ri[0]]))
        ax.text(ru[rmid], rv[rmid] + 4, "Route 39", fontsize=6.5, rotation=road_ang,
                ha="center", va="center", path_effects=halo(1.6))
    ax.text(122.0, 72.0, "1970 survey", fontsize=6, color="k", rotation=0,
            ha="right", va="center", path_effects=halo(1.6))
    # scale bar (upper right, where the Iceland inset used to sit) and north
    # arrow (lower right, clear of the entrance and the centreline ticks);
    # the Iceland inset moves to the lower left, where the scale bar used to
    # sit. True north is mostly along +u here (the tube trends close to
    # north-south), so the arrow is anchored with room to its right.
    bx, by = ulim[1] - 58, vlim[1] - 10
    ax.plot([bx, bx + 50], [by, by], color="k", lw=2.4)
    ax.plot([bx, bx + 50], [by, by], color="w", lw=1.2)
    ax.text(bx + 25, by - 5, "50 m", ha="center", fontsize=6.5, path_effects=halo(1.6))
    north = msf.ROT @ np.array([0.0, 1.0])     # true north in the rotated (u, v) frame
    nx_ = ulim[1] - 5 - 30 * max(north[0], 0.0)
    ny_ = vlim[0] + 8 - 30 * min(north[1], 0.0)
    ax.annotate("", (nx_ + 26 * north[0], ny_ + 26 * north[1]), (nx_, ny_),
                arrowprops=dict(arrowstyle="-|>", color="k", lw=1.0, mutation_scale=8))
    ax.text(nx_ + 30 * north[0], ny_ + 30 * north[1], "N", ha="center", va="center",
            fontsize=7, fontweight="bold", path_effects=halo(1.6))
    ax.set_xlim(ulim); ax.set_ylim(vlim)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.5)

    # Iceland inset (lower-left corner of the map, where the scale bar used
    # to sit)
    tr3 = Transformer.from_crs(32627, 4326, always_xy=True)
    lon, lat = tr3.transform(cx[0] + ORIGIN[0], cy[0] + ORIGIN[1])
    coast = iceland_coast()
    ins = mm_axes(fig, x0 + 1.5, y0 + 1.5, 20, 16)
    ins.set_facecolor("w")
    kx = np.cos(np.radians(65.0))
    if coast:
        for line in coast:
            a = np.array(line)
            ins.plot(a[:, 0] * kx, a[:, 1], color="0.35", lw=0.4)
        ins.set_xlim(-24.8 * kx, -13.2 * kx); ins.set_ylim(63.2, 66.7)
        ins.text(-18.6 * kx, 65.0, "Iceland", fontsize=5.5, ha="center", color="0.25")
    else:
        ins.set_xlim(-24.8 * kx, -13.2 * kx); ins.set_ylim(63.2, 66.7)
        ins.text(-19 * kx, 65.3, "Iceland\n(no offline coastline)", fontsize=5, ha="center")
    ins.plot(lon * kx, lat, "o", ms=3.0, mfc=C["skylight"], mec="k", mew=0.4)
    # coordinates are given in the Methods; the inset carries only the marker
    # (a coordinate label overlapped the coastline at page scale)
    ins.set_xticks([]); ins.set_yticks([])
    for sp in ins.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.5)
    print(f"site: entrance at {lat:.4f} N, {abs(lon):.4f} W; survey end s = {cs.max():.0f} m; "
          f"coastline {'NE 50m' if coast else 'none'}; rotation {rot_deg:.1f} deg")
    return ax, ins


def photo_quadrants():
    """The four frames of mission_tpv_collage.png (a 2 x 2 contact sheet):
    top-left  chamber beneath a skylight with the robot in flight,
    top-right the managed entrance section with its staircase,
    bottom-left  a dark constriction, bottom-right  a breakdown chamber."""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    col = np.asarray(Image.open(MS_FIGS / "mission_tpv_collage.png").convert("RGB"))
    h, w = col.shape[0] // 2, col.shape[1] // 2
    return dict(robot_chamber=col[:h, :w], entrance=col[:h, w:],
                constriction=col[h:, :w], breakdown=col[h:, w:])


def raster_ax(fig, img, x, y, w, h=None, min_dpi=300.0, max_dpi=450.0):
    """Place a raster at an exact size in millimetres, report its resolution
    at that size and resample anything finer than max_dpi (never upsample)."""
    from PIL import Image
    ph, pw = img.shape[:2]
    if h is None:
        h = w * ph / pw
    dpi = pw / (w * MM)
    if dpi < min_dpi:
        raise ValueError(f"raster {pw}x{ph} is {dpi:.0f} dpi at {w:.0f} mm")
    if dpi > max_dpi:
        f = max_dpi / dpi
        img = np.asarray(Image.fromarray(img).resize(
            (int(round(pw * f)), int(round(ph * f))), Image.LANCZOS))
        dpi = img.shape[1] / (w * MM)
    ax = mm_axes(fig, x, y, w, h)
    ax.imshow(img, interpolation="none", aspect="auto")
    ax.set_axis_off()
    print(f"  raster {w:.1f} x {h:.1f} mm, {dpi:.0f} dpi")
    return ax, h


def fig1():
    """a schematic long section (entrance at left), b the site plan
    (entrance at left, tube left to right), c the robot in the tube,
    d a dark constriction, e a breakdown chamber."""
    q = photo_quadrants()
    photos = [("c", q["robot_chamber"]), ("d", q["constriction"]),
              ("e", q["breakdown"])]
    wph = 56.6
    hph = wph * photos[0][1].shape[0] / photos[0][1].shape[1]
    fig = plt.figure(figsize=(180 * MM, 170 * MM))
    y_photos = 6.0
    axp = {}
    for i, (key, img) in enumerate(photos):
        ax, _ = raster_ax(fig, img, 2 + i * (wph + 3.0), y_photos, wph, hph)
        axp[key] = ax
    y_b = y_photos + hph + 4.0
    # true aspect of site_map's (u, v) window: 176 mm wide, (96-(-23))/
    # (170-(-162)) tall (widened so the tube clears the frame; see site_map)
    hb = 176.0 * (96.0 - (-23.0)) / (170.0 - (-162.0))
    axb, _ = site_map(fig, 2, y_b, 176.0, hb)
    y_a = y_b + hb + 4.0
    ha = 170.0 - y_a - 2.0
    print(f"fig1 a: {176:.0f} x {ha:.1f} mm")
    axa = mm_axes(fig, 2, y_a, 176, ha)
    anatomy_panel(axa)
    place_letters(fig, [
        (axa, "a", "Lava-tube anatomy", None, (0, 0)),
        (axb, "b", "Site plan", None, (0, 0)),
        (axp["c"], "c", "Robot under skylight", None, (0, 0)),
        (axp["d"], "d", "Dark constriction", None, (0, 0)),
        (axp["e"], "e", "Breakdown chamber", None, (0, 0))])
    save(fig, "fig1_anatomy_site")


# ================================================================== figure 2
def composite_map():
    """The author's composite of the onboard mapping run, figures/pcl.png
    (9036 x 2220 px, RGBA, source file kept as is): interior close-ups, the
    full map in plan view, two conduit detail views and the exploration graph
    at one planning step. Flattened on white if any pixel is transparent,
    otherwise the alpha channel is simply dropped."""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    im = Image.open(MS_FIGS / "pcl.png")
    a = np.asarray(im.convert("RGBA"))
    n_transp = int((a[..., 3] < 255).sum())
    print(f"fig2 a: pcl.png {a.shape[1]} x {a.shape[0]} px, {n_transp} non-opaque pixels")
    if n_transp:
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im.convert("RGBA"), mask=im.convert("RGBA").split()[3])
        return np.asarray(bg)
    return np.ascontiguousarray(a[..., :3])


def reconstruction_data():
    """Points of the final onboard-flight reconstruction in the centreline
    principal frame. The 30 cm working copy of the principal flight in the
    registered frame; a few hundred stray returns tens of metres off the
    conduit are dropped for display (no number on the figure comes from them)."""
    from scipy.spatial import cKDTree
    shell = edf.load_xyz(Path(os.environ["EDFIG_SHELL_PCD"]))
    d, _ = cKDTree(np.column_stack([msf.cx, msf.cy])).query(shell[:, :2],
                                                            workers=-1)
    keep = d < 30.0
    print(f"fig2 c: {int((~keep).sum())} of {len(shell):,} points lie more "
          f"than 30 m from the centreline and are not drawn")
    shell = shell[keep]
    u, v = msf.rot(shell[:, 0], shell[:, 1])
    return u, v, shell[:, 2]


def reconstruction_plan(fig, x, y, w, h, data, pad=8.0):
    """Plan view of the final reconstruction, coloured by elevation, with a
    50 m scale bar. Frame: the centreline principal axis, as in the other
    along-tube panels."""
    u, v, z = data
    cu, cv = msf.rot(msf.cx, msf.cy)
    ax = mm_axes(fig, x, y, w, h)
    lo, hi = np.percentile(z, [1.0, 99.0])
    sc = ax.scatter(u, v, c=z, s=0.12, lw=0, cmap="viridis", vmin=lo, vmax=hi,
                    rasterized=True)
    ax.set_aspect("equal")
    half_u = 0.5 * (u.max() - u.min()) + pad
    mid_u = 0.5 * (u.max() + u.min())
    half_v = half_u * h / w
    mid_v = 0.5 * (v.max() + v.min())
    if v.max() - v.min() > 2 * half_v:
        raise ValueError(f"fig2 c: the map spans {v.max() - v.min():.0f} m "
                         f"across, the panel only {2 * half_v:.0f} m")
    ax.set_xlim(mid_u - half_u, mid_u + half_u)
    ax.set_ylim(mid_v - half_v, mid_v + half_v)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    smax = float(msf.cs.max())
    ax.annotate("Entrance, $s$ = 0 m", (cu[0], cv[0]), xytext=(-2, 7),
                textcoords="offset points", fontsize=6.5, ha="left",
                va="bottom", color="0.15", path_effects=halo(1.5))
    ax.annotate(f"End of the mapped lava tube, $s$ = {smax:.0f} m",
                (cu[-1], cv[-1]), xytext=(-2, 7), textcoords="offset points",
                fontsize=6.5, ha="right", va="bottom", color="0.15",
                path_effects=halo(1.5))
    # the three skylights, at the rim centroids of aerial_holes.json (the
    # positions Fig. 3a rings), each label 5 m beyond the upper edge of the
    # plotted cloud at its station so it sits beside the tube
    from scipy.spatial import cKDTree
    c_tree = cKDTree(np.column_stack([cu, cv]))
    tu, tv = np.gradient(cu), np.gradient(cv)
    d_c, i_c = c_tree.query(np.column_stack([u, v]), workers=-1)
    for j, hole in enumerate(HOLES):
        hu, hv = msf.rot(np.array([hole["centroid"][0]]),
                         np.array([hole["centroid"][1]]))
        _, i = c_tree.query([hu[0], hv[0]])
        n = np.array([-tv[i], tu[i]]) / np.hypot(tu[i], tv[i])
        n = n if n[1] > 0 else -n
        near = np.abs(msf.cs[i_c] - msf.cs[i]) <= 4.0
        across = (u[near] - cu[i]) * n[0] + (v[near] - cv[i]) * n[1]
        off = float(across.max()) + 5.0
        lu, lv = cu[i] + off * n[0], cv[i] + off * n[1]
        ax.text(lu, lv, f"S{j + 1}", fontsize=6.5, ha="center", va="center",
                color="0.15", path_effects=halo(1.5))
        print(f"fig2 b: S{j + 1} centroid (u, v) = ({hu[0]:.1f}, {hv[0]:.1f}) m, "
              f"nearest station s = {msf.cs[i]:.0f} m, label {off:.1f} m "
              f"off the centreline at ({lu:.1f}, {lv:.1f}) m")
    # the spur that leaves the tube near the middle: the plotted points more
    # than 12 m from the centreline whose nearest station is at s = 130 to
    # 200 m; the leader runs to the point farthest from the centreline
    spur = (d_c > 12.0) & (msf.cs[i_c] >= 130.0) & (msf.cs[i_c] <= 200.0)
    if not spur.any():
        raise ValueError("fig2 b: no points more than 12 m from the "
                         "centreline at s = 130 to 200 m")
    k = np.flatnonzero(spur)[np.argmax(d_c[spur])]
    print(f"fig2 b: unexplored branch, {int(spur.sum())} points more than 12 m "
          f"from the centreline, nearest stations s = "
          f"{msf.cs[i_c][spur].min():.0f} to {msf.cs[i_c][spur].max():.0f} m, "
          f"u {u[spur].min():.1f} to {u[spur].max():.1f} m, "
          f"v {v[spur].min():.1f} to {v[spur].max():.1f} m; leader tip at "
          f"({u[k]:.1f}, {v[k]:.1f}) m, {d_c[k]:.1f} m from the centreline")
    ax.annotate("Small unexplored branch", (u[k], v[k]), xytext=(0, 14),
                textcoords="offset points", fontsize=6.5, ha="center",
                va="bottom", color="0.15", path_effects=halo(1.5),
                arrowprops=dict(arrowstyle="-", color="0.15", lw=0.5,
                                shrinkA=1.0, shrinkB=1.5))
    x0 = mid_u - half_u + 8.0
    y0 = mid_v - half_v + 6.0
    ax.plot([x0, x0 + 50], [y0, y0], color="k", lw=1.6, solid_capstyle="butt")
    ax.text(x0 + 25, y0 + 2.5, "50 m", ha="center", va="bottom", fontsize=6.5,
            path_effects=halo(1.5))
    cax = mm_axes(fig, x + 4, y + h - 8.0, 32, 2.6)
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_label(ELEV_LABEL, fontsize=6, labelpad=2)
    cb.ax.tick_params(labelsize=6, pad=1.5)
    cb.outline.set_linewidth(0.4)
    cb.ax.xaxis.set_ticks_position("top")
    cb.ax.xaxis.set_label_position("top")
    print(f"fig2 c: {len(u):,} points drawn, elevation {z.min():.1f} to "
          f"{z.max():.1f} m (colour scale clipped to the 1st and 99th "
          f"percentiles, {lo:.1f} to {hi:.1f} m), mapped length {smax:.0f} m")
    return ax, cax


def fig2():
    """a the author's composite of the onboard mapping run (one raster across
    the outer column); b the final reconstruction; c the ceiling difference
    of the onboard map and of flight 2 against the offline map of flight 1,
    on one axis."""
    import json as _json
    import onboard_views_panel as ovp
    asp_a = _json.load(open(ovp.OUT / "views.json"))["aspect"]
    fig = plt.figure(figsize=(180 * MM, 170 * MM))
    L_OUT, R_OUT = 2.0, 178.0          # outer column of this figure (mm)
    w_a = R_OUT - L_OUT
    h_a = w_a * asp_a
    w_b, pad_b = R_OUT - L_OUT, 14.0
    data = reconstruction_data()
    h_b = w_b * (data[1].max() - data[1].min()) / \
        (data[0].max() - data[0].min() + 2 * pad_b)

    # Vertical budget, top to bottom: top margin 3; a; 6 mm for a's letter;
    # b; 5 mm for b's letter (no x-axis label); c takes the remainder, with
    # its x-axis label, ticks and letter in a 12 mm bottom margin.
    top_margin, gap_a_letter, gap_b_letter, bottom_margin = 3.0, 6.0, 5.0, 12.0
    h_c = (170.0 - top_margin - h_a - gap_a_letter
           - h_b - gap_b_letter - bottom_margin)
    y_c = bottom_margin
    ax_c = mm_axes(fig, 20, y_c, 158, h_c)
    ceiling_consistency_panel(ax_c)
    fog.fit_outer(fig, ax_c, L_OUT, R_OUT)

    y_b = y_c + h_c + gap_b_letter
    ax_b, cax = reconstruction_plan(fig, L_OUT, y_b, w_b, h_b, data, pad=pad_b)

    y_a = y_b + h_b + gap_a_letter
    # panel a is rendered from the onboard cloud with scripted cameras
    # (analysis/onboard_views_panel.py); an invisible frame over the whole
    # panel anchors its letter and the outer-column check
    ovp.draw_panel(fig, L_OUT, y_a, w_a)
    ax_a = mm_axes(fig, L_OUT, y_a, w_a, h_a)
    ax_a.patch.set_alpha(0.0); ax_a.set_xticks([]); ax_a.set_yticks([])
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    print(f"fig2 a: {w_a:.1f} x {h_a:.1f} mm; b {w_b:.1f} x {h_b:.1f} mm; "
          f"c {R_OUT - L_OUT:.1f} x {h_c:.1f} mm")

    capitalise_labels(fig)
    clamp_fonts(fig)
    # the letter for a is anchored on the map alone, at its bottom-left
    fog.assert_outer(fig, [("a", ax_a, L_OUT, R_OUT),
                           ("b", [ax_b, cax], L_OUT, R_OUT),
                           ("c", ax_c, L_OUT, R_OUT)], label="fig2 ")
    place_letters(fig, [(ax_a, "a", "Onboard map and exploration graph", None, (0, 0)),
                        (ax_b, "b", "Final reconstruction", None, (0, 0)),
                        (ax_c, "c", "Ceiling consistency", None, (0, 0))])
    save(fig, "fig2_survey")


# ================================================================== figure 3
def showcase_overlay(fig, x, y, w, view="oblique", ticks=(0, 100, 200, 300)):
    """The archived cutaway render with the three skylights ringed and
    along-tube stations marked. Marker positions come from the camera
    recovered by analysis/showcase_camera.py, which is validated against the
    render itself (see analysis_out_v10/showcase_camera.json)."""
    cam_file = OUT10 / "showcase_camera.json"
    if not cam_file.exists():
        raise FileNotFoundError(
            f"{cam_file} missing; run analysis/showcase_camera.py first")
    cams = json.loads(cam_file.read_text())
    cam = cams["views"][view]
    if cam.get("check_cover_fraction", 0.0) < 0.9:
        raise ValueError(f"camera for {view} not validated: {cam}")
    img = plt.imread(OUT / f"renders/showcase_{view}.png")
    nz = (img[..., :3].min(-1) < 0.97)
    rws, cls = np.where(nz.any(1))[0], np.where(nz.any(0))[0]
    r0, c0 = int(rws[0]), int(cls[0])
    img = img[r0:rws[-1] + 1, c0:cls[-1] + 1]

    from importlib import import_module
    sc = import_module("showcase_camera")

    def px(P):
        a, b, d = sc.project(cam, P)
        return a - c0, b - r0, d

    cl = list(csv.DictReader(open(OUT / "centreline.csv")))
    P = np.array([[float(r_["x"]), float(r_["y"]), float(r_["z"])] for r_ in cl])
    cs = np.array([float(r_["s"]) for r_ in cl])
    tx, ty, _ = px(P)
    hx, hy, _ = px(np.array([h_["centroid"] for h_ in HOLES]))
    # trim the terrain beyond the model: keep the tube and a margin of a
    # tenth of the frame on each side
    m = 0.10 * img.shape[1]
    x_lo = max(int(min(tx.min(), hx.min()) - m), 0)
    x_hi = min(int(max(tx.max(), hx.max()) + m), img.shape[1] - 1)
    img = img[:, x_lo:x_hi + 1]
    tx, hx = tx - x_lo, hx - x_lo
    h = w * img.shape[0] / img.shape[1]
    ax = mm_axes(fig, x, y, w, h)
    ax.imshow(img, interpolation="bilinear")
    ax.set_axis_off()
    ax.set_xlim(0, img.shape[1]); ax.set_ylim(img.shape[0], 0)
    print(f"fig3 render: {img.shape[1] / (w / 25.4):.0f} dpi at {w:.0f} mm, "
          f"{h:.1f} mm tall")

    # three skylights, ringed at their photogrammetric rim centroids; the
    # label always sits above the ring so it stays inside the frame
    for j, (a, b) in enumerate(zip(hx, hy)):
        ax.add_patch(Circle((a, b), 95, fill=False, ec=C["skylight"], lw=1.0))
        ax.annotate(f"S{j+1}", (a, b), xytext=(8, 6), textcoords="offset points",
                    fontsize=7, fontweight="bold", color=C["skylight"],
                    ha="left", va="bottom", path_effects=halo(1.6))
    # along-tube stations, so the perspective render carries a distance scale
    for t in ticks:
        i = int(np.argmin(np.abs(cs - t)))
        if not (0 <= tx[i] < img.shape[1] and 0 <= ty[i] < img.shape[0]):
            print(f"fig3 render: station s = {t} m is outside the frame")
            continue
        ax.plot(tx[i], ty[i], "o", ms=2.4, mfc="w", mec="k", mew=0.5)
        ax.annotate(f"$s$ = {t} m", (tx[i], ty[i]), xytext=(5, -5),
                    textcoords="offset points", fontsize=6, color="0.1",
                    ha="left", va="top", path_effects=halo(1.5))
    return ax, h


def ceiling_consistency_panel(ax):
    """Fig. 2c: two ceiling comparisons on the v9 centreline's own s axis
    (the axis Figs. 3 and 4 use), in one panel.

    Blue: onboard (DLIO) minus offline (FAST-LIO) p99 ceiling of the
    principal flight at every station (analysis_out_v10/
    ceiling_offset_stations.csv, from analysis/ceiling_offset_stations.py),
    with its four 80 m zone means joined by a black line with dots and the
    +/-1 s.d. grey band joined the same way (ceiling_offset_zones_v9.json).
    Orange: flight 2 minus flight 1 (offline) at every one-metre station
    (analysis_out_v10/flight2_station_offsets.csv), whose RMS in the legend
    is read from analysis_out_v9/flight2_repeatability.json. Dashed grey:
    the +/-1.5 m registration band of the overburden analysis
    (paper_numbers.json reg_sigma_tau_m).

    Both series are "other map minus the offline map of flight 1". A sparse
    tail of stray returns above the roof in that offline map, present only
    between about s = 192 and 202 m, raises its 99th-percentile ceiling
    there, so both series dip at the same place (about -2 m for the onboard
    map, about -1.9 m for flight 2). The onboard map and the second flight
    have no such returns. Both are left in the plot."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    stations = OUT10 / "ceiling_offset_stations.csv"
    zones_path = OUT10 / "ceiling_offset_zones_v9.json"
    for pth in (stations, zones_path):
        if not pth.exists():
            raise FileNotFoundError(f"{pth} missing; run "
                                    "analysis/ceiling_offset_stations.py first")
    rows = list(csv.DictReader(open(stations)))
    s = np.array([float(r_["s"]) for r_ in rows])
    dz = np.array([float(r_["dz"]) if r_["dz"] else np.nan for r_ in rows])
    zones = json.loads(zones_path.read_text())["zones"]
    mids, means, stds = [], [], []
    for k, v in sorted(zones.items(), key=lambda kv: float(kv[0][1:].split("-")[0])):
        lo, hi = (float(q) for q in k[1:].split("-"))
        mids.append((lo + hi) / 2); means.append(v["mean"]); stds.append(v["std"])
    means, stds = np.array(means), np.array(stds)

    rows2 = list(csv.DictReader(open(OUT10 / "flight2_station_offsets.csv")))
    s2 = np.array([float(r_["s"]) for r_ in rows2])
    # the file holds flight 1 minus flight 2; negated here so both series
    # read "other map minus the offline map of flight 1": flight 2 minus
    # flight 1 (offline)
    dz2 = -np.array([float(r_["dz"]) if r_["dz"] else np.nan for r_ in rows2])
    rep = json.loads((OUT / "flight2_repeatability.json").read_text())
    ok2 = np.isfinite(dz2)
    assert int(ok2.sum()) == rep["n_stations"], (ok2.sum(), rep["n_stations"])
    assert round(rep["rms"], 2) == 0.37, rep["rms"]
    assert np.allclose(s, s2), "the two series are on different station axes"

    reg_lw, reg_ls, reg_color = 0.7, (0, (4, 2)), "0.4"
    sigma_tau = PN["reg_sigma_tau_m"]
    assert abs(sigma_tau - 1.5) < 0.05, sigma_tau

    ax.plot(s, dz, lw=0.9, color=MPL["blue"], alpha=0.65, zorder=1)
    ax.plot(s2[ok2], dz2[ok2], lw=0.9, color=MPL["orange"], alpha=0.65, zorder=1)
    ax.fill_between(mids, means - stds, means + stds, color=C["envelope"],
                    alpha=0.15, lw=0, zorder=2)
    ax.plot(mids, means, lw=1.5, color=C["envelope"], marker="o", ms=3, zorder=4)
    ax.axhline(0, color="0.5", lw=0.6, ls="--")
    ax.axhline(sigma_tau, color=reg_color, lw=reg_lw, ls=reg_ls, zorder=3)
    ax.axhline(-sigma_tau, color=reg_color, lw=reg_lw, ls=reg_ls, zorder=3)

    # symmetric range from the data and the registration band
    ylim = 1.1 * max(float(np.nanmax(np.abs(dz))), float(np.nanmax(np.abs(dz2))),
                     float(np.max(np.abs(means) + stds)), sigma_tau)
    ax.set_ylim(-ylim, ylim)
    ax.set_xlim(-5, 310)
    ax.set_xlabel("Distance along tube $s$ (m)")
    ax.set_ylabel("Ceiling difference from\nthe offline map of flight 1 (m)")
    # two rows: the two series, then the zone statistic, then the band
    handles = [Line2D([], [], lw=0.9, color=MPL["blue"], alpha=0.65,
                      label="Onboard map minus offline map"),
               Line2D([], [], lw=0.9, color=MPL["orange"], alpha=0.65,
                      label=f"Flight 2 minus flight 1 (RMS {rep['rms']:.2f} m)"),
               Line2D([], [], lw=1.5, color=C["envelope"], marker="o", ms=3,
                      label="Mean of 80 m zones"),
               Patch(facecolor=C["envelope"], alpha=0.15, label="Zone ±1 s.d."),
               Line2D([], [], lw=reg_lw, ls=reg_ls, color=reg_color,
                      label="±1.5 m registration band")]
    ax.legend(handles=handles, loc="upper left", ncols=3, fontsize=5.5,
              columnspacing=1.0, handletextpad=0.4, handlelength=1.4,
              borderaxespad=0.2)
    print(f"fig2 c: {int(np.isfinite(dz).sum())} onboard-minus-offline stations, "
          f"zone means {np.round(means, 2).tolist()}; {int(ok2.sum())} "
          f"flight 2 minus flight 1 stations, median {-rep['median']:.3f} m, "
          f"RMS {rep['rms']:.3f} m; y range +-{ylim:.2f} m")


def fig3():
    """a overburden plan view, b registered long section, c the overburden
    profile along the tube (drawn by the Extended Data script's
    overburden_profile_panel, one implementation), all three stacked on the
    outer column 2 to 178 mm. The distribution and span panels that used to
    be c and d are Extended Data Fig. 6c, d."""
    fig = plt.figure(figsize=(180 * MM, 170 * MM))
    L_OUT, R_OUT = 2.0, 178.0          # outer column (mm)
    w_a = R_OUT - L_OUT
    crx, cry = msf.rot(msf.cx, msf.cy)
    h_a = w_a * ((cry.max() - cry.min()) + 39.0) / ((crx.max() - crx.min()) + 40.0)
    # Vertical budget, top to bottom: top margin 3; a (5 mm below for its
    # letter); b and its x-axis label plus letter (12 mm below); c to the
    # remainder, with its label and letter in a 12 mm bottom margin.
    top_margin, gap_a, gap_b, bottom_margin = 3.0, 5.0, 12.0, 12.0
    h_b = 36.0
    h_c = 170.0 - top_margin - h_a - gap_a - h_b - gap_b - bottom_margin
    assert h_c >= 36.0, h_c

    y_c = bottom_margin
    axc = mm_axes(fig, 16.0, y_c, 160.0, h_c)
    ned.overburden_profile_panel(axc)
    # labels added here and not in the shared panel: S1 to S3 above the
    # skylight bands (the same reaches the panel shades, in order along the
    # tube), a "skylight" key entry, and the screening term the text uses
    bands_c = ned._roof_state()["bands"]
    assert len(bands_c) == 3, bands_c
    if not any(t_.get_text() in ("S1", "S2", "S3") for t_ in axc.texts):
        for j, (lo, hi) in enumerate(bands_c):
            axc.text(0.5 * (lo + hi), 0.85, f"S{j + 1}",
                     transform=axc.get_xaxis_transform(), fontsize=6.5,
                     fontweight="bold", color=MPL["orange"], ha="center",
                     va="bottom")
    hs_c, ls_c = axc.get_legend_handles_labels()
    ls_c = ["excluded by geometric screening" if l.startswith("excluded by")
            else l for l in ls_c]
    if "skylight" not in [l.lower() for l in ls_c]:
        hs_c.append(Rectangle((0, 0), 1, 1, fc=MPL["orange"], alpha=0.15, lw=0))
        ls_c.append("skylight")
    axc.legend(hs_c, ls_c, loc="upper right", ncol=4, handletextpad=0.5,
               borderaxespad=0.2, columnspacing=1.2, handlelength=1.5)
    y_b = y_c + h_c + gap_b
    # panel_c locks an aspect (the vertical exaggeration), so its axes cannot
    # be resized afterwards: draw it once to measure the label overhang, then
    # redraw it in the box that puts its outer edges on L and R
    def long_section(x, w):
        ax_ = mm_axes(fig, x, y_b, w, h_b)
        ex_ = msf.panel_c(ax_, exaggeration=None)
        ax_.set_ylabel(ELEV_LABEL.replace(" (", "\n("))
        ax_.set_xlabel("Distance along tube $s$ (m)")
        return ax_, ex_
    axb, _ = long_section(16.0, 162.0)
    l_, r_ = fog.outer_lr_mm(fig, axb)
    pos = axb.get_position()
    Wmm = fig.get_size_inches()[0] / MM
    dl, dr = pos.x0 * Wmm - l_, r_ - pos.x1 * Wmm
    fig.delaxes(axb)
    axb, exag = long_section(L_OUT + dl, (R_OUT - L_OUT) - dl - dr)
    print(f"fig3 b: vertical exaggeration {exag:.2f}x at "
          f"{axb.get_position().width * Wmm:.1f} x {h_b:.1f} mm")
    y_a = y_b + h_b + gap_a
    axa = mm_axes(fig, L_OUT, y_a, w_a, h_a)
    pos_a = axa.get_position()
    ned.overburden_plan(axa, background=ortho_background_sampler(),
                        sky_style=SKY_STYLE, panel_width_mm=w_a)
    # panel_b's own colour bar shrinks its host axes and is removed again by
    # overburden_plan without restoring the box; restore it so the plan
    # fills the column exactly
    axa.set_position(pos_a)
    print(f"fig3 a: overburden plan {w_a:.0f} x {h_a:.1f} mm; b {h_b:.1f} mm; "
          f"c {R_OUT - L_OUT:.0f} x {h_c:.1f} mm")

    capitalise_labels(fig)
    clamp_fonts(fig)
    fog.fit_outer(fig, axc, L_OUT, R_OUT)
    fog.assert_outer(fig, [("a", axa, L_OUT, R_OUT), ("b", axb, L_OUT, R_OUT),
                           ("c", axc, L_OUT, R_OUT)], label="fig3 ")
    place_letters(fig, [(axa, "a", "Overburden plan view", None, (0, 0)),
                        (axb, "b", "Registered long section", None, (0, 0)),
                        (axc, "c", "Overburden profile", None, (0, 0))])
    save(fig, "fig3_merged_model")


# ================================================================== figure 4
def fig4():
    """The survey workflow diagram, the author's own matplotlib drawing
    supplied as figures/system_architecture.pdf in the manuscript folder
    (v13.6, 2026-11-11; no generator script in this repo). It is checked
    here (one page, at most 180 x 170 mm, Nimbus Sans only) and staged as
    fig4_system_architecture.pdf so qa() and the build gate see it under
    the fig4_ stem. The 1970 survey figure that was Fig. 4 in v13 to v13.5
    is Extended Data Fig. 7 again (ed8_survey1970 in the ED script)."""
    import shutil
    import subprocess
    src = MS_FIGS / "system_architecture.pdf"
    if not src.exists():
        raise FileNotFoundError(f"{src} missing (author-supplied diagram)")
    info = subprocess.run(["pdfinfo", str(src)], capture_output=True,
                          text=True, check=True).stdout
    pages = int([l for l in info.splitlines() if l.startswith("Pages")][0].split()[-1])
    size = [l for l in info.splitlines() if l.startswith("Page size")][0]
    pts = [float(v) for v in size.split(":")[1].split("pts")[0].split("x")]
    w_mm, h_mm = pts[0] * 25.4 / 72, pts[1] * 25.4 / 72
    fonts = subprocess.run(["pdffonts", str(src)], capture_output=True,
                           text=True, check=True).stdout
    names = sorted({l.split()[0].split("+")[-1]
                    for l in fonts.splitlines()[2:] if l.strip()})
    if pages != 1 or w_mm > 180.2 or h_mm > 170.2:
        raise ValueError(f"system_architecture.pdf: {pages} page(s), "
                         f"{w_mm:.1f} x {h_mm:.1f} mm")
    if not names or not all(n.startswith("NimbusSans") for n in names):
        raise ValueError(f"system_architecture.pdf fonts {names}")
    dst = FIGS / "fig4_system_architecture.pdf"
    shutil.copyfile(src, dst)
    print(f"fig4: {src.name} {w_mm:.1f} x {h_mm:.1f} mm, fonts {names} "
          f"-> {dst.name}")


# ================================================================== figure 5
def fig5():
    """Transfer to planetary conditions, 180 mm wide.
    a the overburden profile of the 276 retained stations with the 5 to 95%
    band of the 20 noise realisations of three orbital-DTM configurations
    (analysis_out_v10/orbital_profile_envelopes.csv, from
    analysis/orbital_profile_envelopes.py); b aperture sizes of the
    catalogued planetary pits and the three skylights as dot strips, with
    the apertures that three postings of 1, 2, 5 and 20 m can resolve;
    c maximum stable span against overburden for Earth, Mars and the Moon,
    with the survey's interquartile cover and median marked on each curve.
    make_figures.fig_planetary is left untouched for the standalone build."""
    rows, s, x, y, tau, span, klass = mf.load_roof()
    sig = float(rows[0]["sigma_tau"])
    assert abs(sig - PN["reg_sigma_tau_m"]) < 1e-6, (sig, PN["reg_sigma_tau_m"])
    assert round(PN["reg_sigma_tau_m"], 1) == 1.5, PN["reg_sigma_tau_m"]
    it = klass == "intact"
    bands = mf.skylight_bands(s, klass)
    orb = json.loads((OUT / "orbital_dem_test.json").read_text())
    rms_ref = {c_["config"]: c_["per_station_rms_m"]["mean"] for c_ in orb["configs"]}
    envj = json.loads((OUT10 / "orbital_profile_envelopes.json").read_text())
    env = list(csv.DictReader(open(OUT10 / "orbital_profile_envelopes.csv")))
    assert len(env) == len(s) and np.allclose([float(r_["s"]) for r_ in env], s)
    tb = np.array([float(r_["tau_baseline"]) for r_ in env])
    assert np.allclose(tb[it], tau[it], atol=1e-4)
    cfgs = [("hirise", "HiRISE-like 1 m / 0.3 m", MPL["blue"]),
            ("lroc", "LROC-NAC-like 5 m / 1 m", MPL["orange"]),
            ("ctx", "CTX-like 20 m / 3 m", "#9467bd")]
    for key, name, _ in cfgs:
        assert round(envj["configs"][name]["rms_mean_m"], 2) == round(rms_ref[name], 2), name
    beta, rho = REV["envelope"]["beta"], REV["envelope"]["rho_mid"]
    q25, q50, q75 = PN["tau"]["q25"], PN["tau"]["median"], PN["tau"]["q75"]

    top, strip_a, h_a, gap_ab, strip_bc, h_bc, bottom = 3.0, 9.0, 52.0, 12.0, 9.0, 62.0, 12.0
    H = top + strip_a + h_a + gap_ab + strip_bc + h_bc + bottom
    assert H <= 170.0, H
    fig = plt.figure(figsize=(180 * MM, H * MM))
    y_bc = bottom
    y_a = y_bc + h_bc + strip_bc + gap_ab
    axa = mm_axes(fig, 16, y_a, 162, h_a)
    axb = mm_axes(fig, 37, y_bc, 55, h_bc)
    axc = mm_axes(fig, 112, y_bc, 66, h_bc)

    # ---- a: profile with the envelopes of the three configurations
    for lo, hi in bands:
        axa.axvspan(lo, hi, color=MPL["orange"], alpha=0.15, lw=0)
    f = lambda k: np.where(it, np.array([float(r_[k]) if r_[k] else np.nan
                                          for r_ in env]), np.nan)
    handles = []
    for key, name, col in reversed(cfgs):             # widest band at the back
        lo, hi = f(f"{key}_p05"), f(f"{key}_p95")
        axa.fill_between(s, lo, hi, color=col, alpha=0.30, lw=0, zorder=2)
    for key, name, col in cfgs:
        handles.append(matplotlib.patches.Patch(
            facecolor=col, alpha=0.45,
            label=f"{name}, RMS {rms_ref[name]:.2f} m"))
    tau_g = np.where(it, tau, np.nan)
    axa.fill_between(s, tau_g - sig, tau_g + sig, color=MPL["green"], alpha=0.18,
                     lw=0, zorder=3)
    axa.plot(s[it], tau[it], "o", ms=1.8, color=MPL["green"], zorder=4)
    axa.axhline(0, color="k", lw=0.5)
    base = [matplotlib.lines.Line2D([], [], marker="o", ls="", ms=2.5,
                                    color=MPL["green"], label="Retained stations"),
            matplotlib.patches.Patch(facecolor=MPL["green"], alpha=0.25,
                                     label=f"±{sig:.1f} m systematic band")]
    axa.set_xlim(-5, 310)
    axa.set_ylim(-8.0, 21.0)
    axa.set_yticks([-5, 0, 5, 10, 15, 20])
    axa.set_xlabel("Distance along tube $s$ (m)")
    axa.set_ylabel("Overburden $\\tau$ (m)")
    axa.legend(handles=base + handles, loc="lower left", bbox_to_anchor=(-0.01, 1.0),
               ncols=3, handlelength=1.4, handletextpad=0.4, columnspacing=1.2,
               borderaxespad=0.0, labelspacing=0.25)
    print("fig5 a: " + "; ".join(
        f"{name} RMS {envj['configs'][name]['rms_mean_m']:.3f} m "
        f"(orbital_dem_test.json {rms_ref[name]:.3f} m)" for _, name, _ in cfgs)
        + f"; {int(it.sum())} retained stations")

    # ---- b: aperture strips
    cat = list(csv.DictReader(open(OUT / "planetary_catalogue.csv")))

    def vals(rows_, key):
        return np.array([float(r_[key]) for r_ in rows_ if (r_.get(key) or "").strip()])

    mars = vals([r_ for r_ in cat if r_["body"] == "mars" and r_["type"] == "APC"],
                "aperture_long_axis_m")
    melt = vals([r_ for r_ in cat if r_["body"] == "moon"
                 and r_["type"] == "pit (impact melt)"], "inner_long_axis_m")
    mare = vals([r_ for r_ in cat if r_["body"] == "moon"
                 and r_["type"] in ("pit (mare)", "pit (highland)")], "inner_long_axis_m")
    ours = np.array([2 * h_["semi_major"] for h_ in HOLES])
    assert (len(mars), len(melt), len(mare), len(ours)) == (131, 248, 18, 3)
    pops = [("Mars pit craters,\nouter", mars, MPL["orange"]),
            ("Lunar impact-melt\npits, inner", melt, MPL["blue"]),
            ("Lunar mare and\nhighland pits, inner", mare, MPL["blue"]),
            ("Raufarh\u00f3lshellir\nskylights", ours, MPL["green"])]
    rng = np.random.default_rng(7)
    ypos = np.arange(len(pops))[::-1].astype(float)
    posts = [1.0, 2.0, 5.0, 20.0]
    for g in posts:                       # an opening needs to be 3 postings wide
        axb.axvline(3 * g, color="0.45", lw=0.6, ls=(0, (4, 2)), zorder=1)
    for yp, (name, v, col) in zip(ypos, pops):
        jit = rng.uniform(-0.28, 0.28, len(v)) if len(v) > 3 else np.zeros(len(v))
        axb.scatter(v, yp + jit, s=3.5 if len(v) > 3 else 14, color=col,
                    alpha=0.55 if len(v) > 20 else 1.0, lw=0,
                    zorder=3 if len(v) > 3 else 6)
        m = float(np.median(v))
        axb.plot([m, m], [yp - 0.4, yp + 0.4], color="k", lw=1.5, zorder=5,
                 solid_capstyle="butt")
        print(f"fig5 b: {name.replace(chr(10), ' ')} n={len(v)}, median {m:.1f} m, "
              f"range {v.min():.1f} to {v.max():.1f} m")
    axb.set_xscale("log")
    axb.set_xlim(2.0, 800.0)
    axb.set_ylim(-0.6, len(pops) - 0.4)
    axb.set_yticks(ypos)
    axb.set_yticklabels([f"{n_}\n(n = {len(v_)})" for n_, v_, _ in pops])
    axb.tick_params(axis="y", length=0)
    axb.set_xticks([3, 10, 30, 100, 300])
    axb.xaxis.set_major_formatter(FuncFormatter(lambda v_, _: f"{v_:g}"))
    axb.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axb.set_xlabel("Aperture long axis (m)")
    # posting labels above the axes, at the 3-posting widths
    tf = matplotlib.transforms.blended_transform_factory(axb.transData, axb.transAxes)
    for g in posts:
        axb.text(3 * g, 1.015, f"{g:g} m", transform=tf, fontsize=6, ha="center",
                 va="bottom", color="0.3")
    axb.text(0.0, 1.095, "Dashed: three postings wide, for a posting of",
             transform=axb.transAxes, fontsize=6, ha="left", va="bottom", color="0.3")
    # which skylights the 3-post rule resolves, from orbital_dem_test.json
    # (its S1 to S3 are ordered by size; the paper's S1 to S3 run along the
    # tube, so the figure names the openings by the paper's numbering)
    sizes = sorted(orb["skylight_anchor_resolvable_3post"]["1.0"])   # S1, S2, S3 by size
    by_size = dict(zip(sizes, sorted(ours)))
    geo = {2.83: "S2", 4.56: "S1", 9.34: "S3"}
    name_of = {k: geo[round(v_, 2)] for k, v_ in by_size.items()}
    for v_ in ours:
        axb.annotate(geo[round(v_, 2)], (v_, ypos[-1]), xytext=(0, 4.5),
                     textcoords="offset points", fontsize=6, ha="center", va="bottom",
                     color=MPL["green"], zorder=8, path_effects=halo(lw=2.2))
    lines = []
    for g in posts[:3]:
        res = orb["skylight_anchor_resolvable_3post"][f"{g:.1f}"]
        got = sorted(name_of[k] for k, ok_ in res.items() if ok_)
        # the rule itself, re-derived from the sizes, must give the same answer
        assert sorted(geo[round(v_, 2)] for v_ in ours if v_ >= 3 * g) == got, (g, got)
        lines.append(f"{g:g} m: " + (", ".join(got) if got else "none"))
    assert not any(orb["skylight_anchor_resolvable_3post"]["20.0"].values())
    axb.text(12.0, ypos[-1], "Skylights resolved at\n" + "\n".join(lines), fontsize=6,
             ha="left", va="center", color="0.15", zorder=7,
             bbox=dict(facecolor="w", edgecolor="none", pad=0.8, alpha=0.9))

    # ---- c: maximum stable span, Earth, Mars, Moon, with the survey cover
    taus = np.linspace(0.3, 15.5, 200)
    g_body = (("Earth", 9.81, MPL["green"]), ("Mars", 3.71, MPL["orange"]),
              ("Moon", 1.62, MPL["blue"]))
    lmax = lambda tt, g, st=1e6: np.sqrt(st * np.asarray(tt, float) / (beta * rho * g))
    for body, g, col in g_body:
        axc.fill_between(taus, lmax(taus, g, 0.5e6), lmax(taus, g, 2.5e6),
                         color=col, alpha=0.18, lw=0)
        axc.plot(taus, lmax(taus, g), color=col, lw=1.3)
        tt = np.linspace(q25, q75, 40)
        axc.plot(tt, lmax(tt, g), color=col, lw=4.0, solid_capstyle="butt", alpha=0.95)
        axc.plot([q50], [lmax(q50, g)], "o", ms=4.5, mfc=col, mec="k", mew=0.8, zorder=6)
        print(f"fig5 c: {body} g {g}: L_max at tau median {q50:.2f} m (1 MPa) = "
              f"{float(lmax(q50, g)):.1f} m; interquartile {q25:.2f} to {q75:.2f} m "
              f"-> {float(lmax(q25, g)):.1f} to {float(lmax(q75, g)):.1f} m")
    axc.set_xlim(0, 15.5)
    axc.set_ylim(0, 135)
    axc.set_xlabel("Overburden $\\tau$ (m)")
    axc.set_ylabel("Maximum stable span $L_{\\max}$ (m)")
    hdl = [matplotlib.lines.Line2D([], [], color=col, lw=1.3, label=body)
           for body, _, col in g_body]
    hdl.append(matplotlib.lines.Line2D([], [], color="0.35", lw=4.0, solid_capstyle="butt",
                                       marker="o", ms=4.5, mfc="0.35", mec="k",
                                       markevery=[0], label="Survey cover (quartiles, median)"))
    axc.legend(handles=hdl, loc="upper left", handlelength=1.8, handletextpad=0.5,
               borderaxespad=0.2, labelspacing=0.3)

    capitalise_labels(fig)
    clamp_fonts(fig)
    L_OUT, R_OUT, gap_bc_mm = 2.0, 178.0, 4.0
    w_half = (R_OUT - L_OUT - gap_bc_mm) / 2.0
    box_b, box_c = (L_OUT, L_OUT + w_half), (R_OUT - w_half, R_OUT)
    fog.fit_outer(fig, axa, L_OUT, R_OUT)
    fog.fit_outer(fig, axb, *box_b)
    fog.fit_outer(fig, axc, *box_c)
    fog.assert_outer(fig, [("a", axa, L_OUT, R_OUT), ("b", axb, *box_b),
                           ("c", axc, *box_c)], label="fig5 ")
    place_letters(fig, [(axa, "a", "Profile under degraded surface models", None, (0, 0)),
                        (axb, "b", "Aperture sizes", "bc", (0, 0)),
                        (axc, "c", "Stable span and survey cover", None, (0, 0))])
    save(fig, "fig5_planetary")


# ================================================================== QA
# Machado, Oliveira & Fernandes (2009) deuteranopia matrix, severity 1.0, on
# linear RGB (the "3x3 matrix" option of the figure brief).
DEUTER = np.array([[0.367322, 0.860646, -0.227968],
                   [0.280085, 0.672501, 0.047413],
                   [-0.011820, 0.042940, 0.968881]])


def simulate_deuteranopia(png_in: Path, png_out: Path) -> None:
    from PIL import Image
    a = np.asarray(Image.open(png_in).convert("RGB")).astype(float) / 255.0
    lin = np.where(a <= 0.04045, a / 12.92, ((a + 0.055) / 1.055) ** 2.4)
    sim = np.clip(lin @ DEUTER.T, 0, 1)
    srgb = np.where(sim <= 0.0031308, sim * 12.92, 1.055 * sim ** (1 / 2.4) - 0.055)
    Image.fromarray((srgb * 255).round().astype(np.uint8)).save(png_out)


def qa() -> None:
    """Rasterise every figure at 110 and 300 dpi, simulate deuteranopia, check
    fonts and page size; the images are then inspected by eye (rule 0)."""
    import subprocess
    qdir = OUT10 / "figure_qa_nature"
    qdir.mkdir(exist_ok=True)
    for pdf in sorted(FIGS.glob("fig?_*.pdf")):
        info = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True).stdout
        size = [l for l in info.splitlines() if l.startswith("Page size")][0]
        pts = [float(v) for v in size.split(":")[1].split("pts")[0].split("x")]
        wmm, hmm = pts[0] * 25.4 / 72, pts[1] * 25.4 / 72
        fonts = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True).stdout
        names = sorted({l.split()[0].split("+")[-1] for l in fonts.splitlines()[2:] if l.strip()})
        ok_size = abs(wmm - 180) < 0.2 and hmm <= 170.2
        ok_font = all(n.startswith("NimbusSans") for n in names) and names
        print(f"{pdf.name}: {wmm:.1f} x {hmm:.1f} mm {'OK' if ok_size else 'FAIL'}; "
              f"fonts {names} {'OK' if ok_font else 'FAIL'}")
        for dpi in (110, 300):
            stem = qdir / f"{pdf.stem}_{dpi}"
            subprocess.run(["pdftoppm", "-r", str(dpi), "-png", "-singlefile", str(pdf), str(stem)],
                           check=True)
            if dpi == 110:
                simulate_deuteranopia(stem.with_suffix(".png"), qdir / f"{pdf.stem}_deut.png")
    print("QA rasters in", qdir)


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "qa"]
    for k in which:
        {"1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5, "qa": qa}[k]()
