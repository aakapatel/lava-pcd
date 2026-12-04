#!/usr/bin/env python3
"""Simplified survey-workflow figure (main-text Fig. 2).

Four stages, each with a graphic made from the survey's own data and a short
chain of boxes: autonomous flight, surface survey, registration, analysis.
The detailed flow chart it replaces (figures/system_architecture.pdf) moves to
Extended Data unchanged.

    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/make_workflow_figure.py

Inputs
    figures/robot_flight_frame.png   video frame of the robot in the tube
    analysis_out_v10/onboard_views/graph.png   onboard map and planning graph
        (rendered by onboard_views_panel.py)
    maps/tube_10cm_ed_ortho.pcd      registered interior map
    orthomosaic GeoTIFF (make_nature_figures.ORTHO)
    analysis_out_v14: centreline.csv, morphometry.csv, roof_thickness.csv,
        aerial_holes.json, planetary_summary.json, review_stats.json
Output
    analysis_out_v10/figures_nature/fig2_workflow.pdf / .png
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_nature_figures as mnf          # noqa: E402  (style, paths, ortho)
import make_nature_ed_figures as ned       # noqa: E402  (roof state)
import make_ed_figures as edf              # noqa: E402  (point-cloud loader)

import matplotlib.pyplot as plt            # noqa: E402
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse  # noqa: E402
from PIL import Image                      # noqa: E402

MM = 1 / 25.4
W = 180.0
BLUE, ORANGE, GREEN = "#1f77b4", "#ff7f0e", "#2ca02c"
PURPLE = "#7b4fa3"                         # the analysis stage


def tint(colour, f=0.09):
    """The colour mixed into white, for the fill of a stage panel."""
    from matplotlib.colors import to_rgb
    return tuple(1 - f * (1 - c) for c in to_rgb(colour))
INK = "#222222"
ARROW = "#444444"

# stage panels, mm from the top-left corner: x, y, w, h
HA, HB, HC, GAP = 39.0, 45.0, 38.0, 7.0
P1 = (0.0, 0.0, 100.0, HA)
P2 = (103.0, 0.0, 77.0, HA)
P3 = (0.0, HA + GAP, W, HB)
P4 = (0.0, HA + HB + 2 * GAP, W, HC)
H = HA + HB + HC + 2 * GAP

ROBOT_FRAME = mnf.MS_FIGS / "robot_flight_frame.png"
ROBOT_CROP = (570, 70, 1120, 521)          # left, top, right, bottom (px)
GRAPH_PNG = mnf.OUT10 / "onboard_views" / "graph.png"
SECTION_S = 200                            # station of the cross-section thumbnail
BODY = {"Earth": "#2f6fb0", "Mars": "#c1440e", "Moon": "#7d7d7d"}


# ------------------------------------------------------------------ helpers
def ax_mm(fig, x, y, w, h, **kw):
    """Axes placed in millimetres from the top-left corner."""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **kw)


def image_ax(fig, img, x, y, w, h):
    ax = ax_mm(fig, x, y, w, h)
    ax.imshow(img, aspect="auto", interpolation="lanczos")
    ax.set_xticks([]), ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True), sp.set_linewidth(0.4), sp.set_color("#666666")
    return ax


def crop_to_aspect(img, aspect):
    """Centre crop of an array to height / width = aspect."""
    h, w = img.shape[:2]
    if h / w > aspect:
        nh = int(round(w * aspect)); t = (h - nh) // 2
        return img[t:t + nh]
    nw = int(round(h / aspect)); l = (w - nw) // 2
    return img[:, l:l + nw]


class Canvas:
    """Full-figure axes in millimetres, y downwards, for panels, boxes, arrows."""

    def __init__(self, fig):
        self.ax = fig.add_axes([0, 0, 1, 1], zorder=-1)
        self.ax.set_xlim(0, W), self.ax.set_ylim(H, 0)
        self.ax.axis("off"), self.ax.patch.set_alpha(0)

    def panel(self, p, title, colour):
        x, y, w, h = p
        e = 0.25                            # keeps the outline inside the figure
        self.ax.add_patch(FancyBboxPatch(
            (x + e, y + e), w - 2 * e, h - 2 * e,
            boxstyle="round,pad=0,rounding_size=1.5",
            fc=tint(colour), ec=colour, lw=0.9, zorder=0))
        self.ax.text(x + 3, y + 3.2, title, fontsize=7, fontweight="bold",
                     va="center", ha="left", color=INK)

    def box(self, x, y, w, h, text, colour, dashed=False, fs=6.0):
        self.ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0,rounding_size=0.8",
            fc="white", ec=colour, lw=0.9, ls=(0, (3, 2)) if dashed else "-",
            zorder=2))
        self.ax.text(x + w / 2, y + h / 2, text, fontsize=fs, va="center",
                     ha="center", color=INK, zorder=3, linespacing=1.15)

    def arrow(self, p0, p1, colour=ARROW, lw=0.8, style="-|>", rad=0.0, ls="-"):
        self.ax.add_patch(FancyArrowPatch(
            p0, p1, arrowstyle=style, mutation_scale=6, lw=lw, color=colour,
            shrinkA=0, shrinkB=0, connectionstyle=f"arc3,rad={rad}", ls=ls,
            zorder=4))

    def flow(self, x, y0, y1, colour, sw=3.0, hw=6.4, hl=3.4):
        """Wide arrow from one stage panel down to the next."""
        self.ax.fill([x - sw / 2, x + sw / 2, x + sw / 2, x + hw / 2, x,
                      x - hw / 2, x - sw / 2],
                     [y0, y0, y1 - hl, y1 - hl, y1, y1 - hl, y1 - hl],
                     color=colour, lw=0, zorder=5)

    def text(self, x, y, s, **kw):
        kw.setdefault("fontsize", 5.5), kw.setdefault("color", INK)
        kw.setdefault("va", "center"), kw.setdefault("ha", "center")
        self.ax.text(x, y, s, zorder=6, **kw)


def tag(ax, s, loc="tl", colour="k"):
    """Small label inside a graphic, on a white pad."""
    x, ha = (0.02, "left") if loc[1] == "l" else (0.98, "right")
    y, va = (0.95, "top") if loc[0] == "t" else (0.05, "bottom")
    ax.text(x, y, s, transform=ax.transAxes, fontsize=5.5, ha=ha, va=va,
            color=colour, zorder=10,
            bbox=dict(fc="white", ec="none", pad=1.0, alpha=0.85))


def scale_bar(ax, length, label, x0, y0, colour="k", halo="w"):
    ax.plot([x0, x0 + length], [y0, y0], color=colour, lw=1.2,
            solid_capstyle="butt", zorder=9, path_effects=mnf.halo(2.4, halo))
    ax.annotate(label, (x0 + length / 2, y0), xytext=(0, 1.6),
                textcoords="offset points", fontsize=5, ha="center",
                va="bottom", color=colour, zorder=9,
                path_effects=mnf.halo(1.5, halo))


# ------------------------------------------------------------------ data
def load_rows(name):
    with open(mnf.OUT / name) as f:
        return list(csv.DictReader(f))


def col(rows, k):
    return np.array([float(r[k]) for r in rows])


class Plan:
    """Plan-view frame rotated so the tube runs left to right."""

    def __init__(self, cl_xy):
        self.c = cl_xy.mean(0)
        _, _, vt = np.linalg.svd(cl_xy - self.c, full_matrices=False)
        u = vt[0]
        if (cl_xy[-1] - cl_xy[0]) @ u < 0:
            u = -u
        self.u, self.v = u, np.array([-u[1], u[0]])
        ab = self.to(cl_xy)
        self.a0, self.a1 = ab[:, 0].min() - 14, ab[:, 0].max() + 14
        self.bmid = 0.5 * (ab[:, 1].min() + ab[:, 1].max())

    def to(self, xy):
        d = np.asarray(xy) - self.c
        return np.c_[d @ self.u, d @ self.v]

    def window(self, aspect):
        """(a0, a1, b0, b1) for a graphic of height / width = aspect."""
        hb = 0.5 * (self.a1 - self.a0) * aspect
        return self.a0, self.a1, self.bmid - hb, self.bmid + hb

    def ortho(self, sampler, win, px_w):
        a0, a1, b0, b1 = win
        px_h = int(round(px_w * (b1 - b0) / (a1 - a0)))
        A, B = np.meshgrid(np.linspace(a0, a1, px_w), np.linspace(b1, b0, px_h))
        X = self.c[0] + A * self.u[0] + B * self.v[0]
        Y = self.c[1] + A * self.u[1] + B * self.v[1]
        return sampler(X.ravel(), Y.ravel(), (px_h, px_w))


def density_rgba(ab, win, px_w, colour):
    """Top-down point density as an RGBA image in one colour."""
    from matplotlib.colors import to_rgb
    a0, a1, b0, b1 = win
    px_h = int(round(px_w * (b1 - b0) / (a1 - a0)))
    hist, _, _ = np.histogram2d(ab[:, 1], ab[:, 0], bins=(px_h, px_w),
                                range=((b0, b1), (a0, a1)))
    hist = hist[::-1]
    alpha = np.clip(np.log1p(hist) / np.log1p(np.percentile(hist[hist > 0], 90)), 0, 1)
    rgba = np.zeros((px_h, px_w, 4))
    rgba[..., :3] = to_rgb(colour)
    rgba[..., 3] = alpha
    return rgba


def plan_axes(fig, x, y, w, h, win):
    ax = ax_mm(fig, x, y, w, h)
    ax.set_xlim(win[0], win[1]), ax.set_ylim(win[2], win[3])
    ax.set_xticks([]), ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True), sp.set_linewidth(0.4), sp.set_color("#666666")
    return ax


def mini_axes(fig, x, y, w, h):
    ax = ax_mm(fig, x, y, w, h)
    ax.patch.set_alpha(0)
    ax.tick_params(labelsize=5, length=1.5, width=0.4, pad=1)
    for sp in ax.spines.values():
        sp.set_linewidth(0.4)
    return ax


# ------------------------------------------------------------------ figure
def main():
    fig = plt.figure(figsize=(W * MM, H * MM))
    cv = Canvas(fig)

    cl = load_rows("centreline.csv")
    mo = load_rows("morphometry.csv")
    cl_xyz = np.c_[col(cl, "x"), col(cl, "y"), col(cl, "z")]
    plan = Plan(cl_xyz[:, :2])
    holes = json.loads((mnf.OUT / "aerial_holes.json").read_text())["holes"][:3]
    hole_ab = plan.to(np.array([h["centroid"][:2] for h in holes]))
    tube = edf.load_xyz(mnf.MAPS / "tube_10cm_ed_ortho.pcd")
    tube_ab = plan.to(tube[:, :2])
    sampler = mnf.ortho_background_sampler()
    rs = ned._roof_state()

    # ---------------- stage 1: autonomous flight
    cv.panel(P1, "1  Autonomous flight", BLUE)
    gy, gh = 6.5, 29.5
    frame = np.asarray(Image.open(ROBOT_FRAME).convert("RGB"))
    l, t, r, b = ROBOT_CROP
    photo_w = 36.0
    photo = crop_to_aspect(frame[t:b, l:r], gh / photo_w)
    image_ax(fig, photo, 3, gy, photo_w, gh)
    graph = np.asarray(Image.open(GRAPH_PNG).convert("RGB"))
    graph_w = 36.0
    ax = image_ax(fig, crop_to_aspect(graph, gh / graph_w), 41, gy, graph_w, gh)
    tag(ax, "onboard map and\nexploration graph", "bl")
    bx, bw, bh = 79.0, 16.5, 6.0
    ys = [gy + 1.0, gy + 11.75, gy + 22.5]
    for yy, txt in zip(ys, ["Perception", "Localisation\nand mapping", "Planning\nand control"]):
        cv.box(bx, yy, bw, bh, txt, BLUE)
    for y0, y1 in zip(ys[:-1], ys[1:]):
        cv.arrow((bx + bw / 2, y0 + bh), (bx + bw / 2, y1))
    xr = bx + bw + 1.9                      # return path: the loop repeats
    cv.ax.plot([bx + bw, xr, xr], [ys[2] + bh / 2, ys[2] + bh / 2, ys[0] + bh / 2],
               color=ARROW, lw=0.8, solid_joinstyle="round", zorder=4)
    cv.arrow((xr, ys[0] + bh / 2), (bx + bw, ys[0] + bh / 2))

    # ---------------- stage 2: surface survey
    cv.panel(P2, "2  Surface survey", ORANGE)
    ow = 50.0
    win2 = plan.window(gh / ow)
    ax = plan_axes(fig, P2[0] + 3, gy, ow, gh, win2)
    ax.imshow(plan.ortho(sampler, win2, 1400), extent=win2, aspect="auto",
              interpolation="lanczos")
    scale_bar(ax, 50, "50 m", win2[1] - 62, win2[2] + 8, "w", "k")
    tag(ax, "orthomosaic", "tl")
    bx2 = P2[0] + 3 + ow + 3
    bw2 = P2[0] + P2[2] - 3 - bx2
    y2 = [gy + 5.0, gy + 18.5]
    for yy, txt in zip(y2, ["Photo-\ngrammetry", "Surface\nmodel"]):
        cv.box(bx2, yy, bw2, bh, txt, ORANGE)
    cv.arrow((bx2 + bw2 / 2, y2[0] + bh), (bx2 + bw2 / 2, y2[1]))

    # ---------------- stage 3: registration
    cv.panel(P3, "3  Registration", GREEN)
    y3 = P3[1] + 6.5
    tw, th = 58.0, 17.0
    win3 = plan.window(th / tw)
    win3 = (win3[0], win3[1], win3[2] - 14.0, win3[3] - 14.0)
    x_int, x_srf = 3.0, 66.0
    ax = plan_axes(fig, x_int, y3, tw, th, win3)
    ax.set_facecolor("white")
    ax.imshow(density_rgba(tube_ab, win3, 1400, BLUE), extent=win3, aspect="auto")
    tag(ax, "interior map (lidar)", "bl")
    ax_i = ax
    ax = plan_axes(fig, x_srf, y3, tw, th, win3)
    ax.imshow(plan.ortho(sampler, win3, 1400), extent=win3, aspect="auto",
              interpolation="lanczos")
    tag(ax, "surface model (photogrammetry)", "bl")
    ax_s = ax
    for k, (a, bb) in enumerate(hole_ab):
        for axx, ec in ((ax_i, ORANGE), (ax_s, "white")):
            axx.add_patch(Ellipse((a, bb), 17, 17, fc="none", ec=ec, lw=0.8,
                                  zorder=8))
        ax_s.text(a, bb + 10.5, f"S{k + 1}", fontsize=5, color="w", ha="center",
                  va="bottom", zorder=9, path_effects=mnf.halo(1.2, "k"))
        ax_i.text(a, bb + 10.5, f"S{k + 1}", fontsize=5, color=ORANGE, ha="center",
                  va="bottom", zorder=9)
    scale_bar(ax_i, 50, "50 m", win3[1] - 62, win3[2] + 5)
    cv.text(0.5 * (x_int + tw + x_srf), y3 + th / 2, "+", fontsize=11,
            fontweight="bold")

    # registered long section, true scale
    ys3 = y3 + th + 2.0
    sw = x_srf + tw - x_int
    sh = P3[1] + P3[3] - 2.5 - ys3
    s = col(mo, "s")
    zf, zc = col(mo, "z_floor"), col(mo, "z_ceil")
    rt = load_rows("roof_thickness.csv")
    zs = col(rt, "z_dem")
    m_per_mm = (s.max() - s.min()) / sw
    zmid = 0.5 * (np.nanmax(zs) + zf.min())
    zlo, zhi = zmid - 0.5 * sh * m_per_mm, zmid + 0.5 * sh * m_per_mm
    ax = ax_mm(fig, x_int, ys3, sw, sh)
    ax.set_xlim(s.min(), s.max()), ax.set_ylim(zlo, zhi)
    ax.set_xticks([]), ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True), sp.set_linewidth(0.4), sp.set_color("#666666")
    ax.set_facecolor("white")
    zs_fill = np.where(np.isfinite(zs), zs, zc)
    ax.fill_between(s, zlo, zs_fill, color="#d9d2c5", lw=0, zorder=1)      # rock
    ax.fill_between(s, zf, zc, color="white", lw=0, zorder=2)             # cavity
    ax.fill_between(s, zc, zs_fill, color=GREEN, alpha=0.35, lw=0, zorder=3)
    ax.plot(s, zc, color=BLUE, lw=0.7, zorder=4)
    ax.plot(s, zf, color=BLUE, lw=0.7, zorder=4)
    ax.plot(s, zs, color=ORANGE, lw=0.9, zorder=5)
    for k, (s0, s1) in enumerate(rs["bands"]):
        ax.text(0.5 * (s0 + s1), np.nanmax(zs[(s > s0 - 8) & (s < s1 + 8)]) + 1.5,
                f"S{k + 1}", fontsize=5, color=ORANGE, ha="center", va="bottom")
    ax.text(250, np.interp(250, s, zs_fill) + 1.2, "surface", fontsize=5.5,
            color=ORANGE, ha="center", va="bottom")
    ax.text(250, np.interp(250, s, 0.5 * (zc + zs_fill)), "overburden",
            fontsize=5.5, color="#1b6b1b", ha="center", va="center")
    ax.text(250, np.interp(250, s, 0.5 * (zc + zf)), "tube", fontsize=5.5,
            color=BLUE, ha="center", va="center")
    tag(ax, "registered model, long section", "bl")
    scale_bar(ax, 50, "50 m", 120, zlo + 2.5)

    # boxes
    bx3 = x_srf + tw + 6.0
    bw3 = P3[0] + P3[2] - 3 - bx3
    bh3 = 5.2
    labels = ["Detect skylights in both models", "Align on the skylight positions",
              "Refine on six section planes", "Registered model"]
    y0 = y3
    step = bh3 + 2.6
    for k, txt in enumerate(labels):
        cv.box(bx3, y0 + k * step, bw3, bh3, txt, GREEN)
        if k:
            cv.arrow((bx3 + bw3 / 2, y0 + (k - 1) * step + bh3),
                     (bx3 + bw3 / 2, y0 + k * step))
    yc = y0 + 4 * step + 0.4
    cv.box(bx3, yc, bw3, bh3, "Independent checks: ±1.5 m", "#777777",
           dashed=True)
    cv.arrow((bx3 + bw3 / 2, y0 + 3 * step + bh3), (bx3 + bw3 / 2, yc),
             colour="#777777", ls=(0, (3, 2)))
    cv.arrow((x_srf + tw + 0.8, y3 + th / 2), (bx3 - 0.5, y3 + th / 2))
    cv.arrow((bx3 - 0.5, y0 + 3 * step + bh3 / 2),
             (x_srf + tw + 0.8, y0 + 3 * step + bh3 / 2))

    # arrows between the stages
    xa = x_int + tw / 2
    cv.flow(xa, P1[1] + P1[3] - 0.3, P3[1] + 0.3, BLUE)
    cv.text(xa + 5, P1[1] + P1[3] + GAP / 2, "interior map", ha="left",
            color=BLUE)
    xb = P2[0] + 3 + ow / 2
    cv.flow(xb, P2[1] + P2[3] - 0.3, P3[1] + 0.3, ORANGE)
    cv.text(xb + 5, P2[1] + P2[3] + GAP / 2, "surface model", ha="left",
            color=ORANGE)
    cv.flow(xa, P3[1] + P3[3] - 0.3, P4[1] + 0.3, GREEN)
    cv.text(xa + 5, P3[1] + P3[3] + GAP / 2, "registered model", ha="left",
            color="#1b6b1b")

    # ---------------- stage 4: analysis
    cv.panel(P4, "4  Analysis", PURPLE)
    n = 4
    cw = (W - 6 - 3 * 5.0) / n
    by, bh4 = P4[1] + P4[3] - 7.5, 5.2
    gy4, gh4 = P4[1] + 6.0, by - 2.2 - (P4[1] + 6.0)
    names = ["Centreline and sections", "Overburden", "Roof stability",
             "Planetary transfer"]
    xs = [3 + k * (cw + 5.0) for k in range(n)]
    for k, (x, txt) in enumerate(zip(xs, names)):
        cv.box(x, by, cw, bh4, txt, PURPLE)
        if k:
            cv.arrow((xs[k - 1] + cw, by + bh4 / 2), (x, by + bh4 / 2))

    # 4a cross-section at one station
    i = SECTION_S
    c0 = cl_xyz[i]
    tvec = np.array([float(cl[i][k]) for k in ("tx", "ty", "tz")])
    e1 = np.cross([0, 0, 1.0], tvec); e1 /= np.linalg.norm(e1)
    e2 = np.cross(tvec, e1)
    d = tube - c0
    near = (np.abs(d @ tvec) < 0.25) & (np.linalg.norm(d, axis=1) < 20)
    px, pz = d[near] @ e1, d[near] @ e2
    wid, hei = float(mo[i]["width"]), float(mo[i]["height"])
    ax = ax_mm(fig, xs[0] + 5, gy4, cw - 10, gh4)
    ax.scatter(px, pz, s=0.35, color=BLUE, lw=0, rasterized=True)
    ax.plot(0, 0, "o", ms=2.2, color="k")
    ax.set_aspect("equal", adjustable="datalim"), ax.axis("off")
    ax.annotate("", (px.min(), pz.min() - 1.0), (px.max(), pz.min() - 1.0),
                arrowprops=dict(arrowstyle="<->", lw=0.5, color=INK,
                                shrinkA=0, shrinkB=0, mutation_scale=4))
    ax.text(0.5 * (px.min() + px.max()), pz.min() - 1.4, f"{wid:.0f} m",
            fontsize=5, ha="center", va="top")
    ax.annotate("", (px.max() + 1.0, pz.min()), (px.max() + 1.0, pz.max()),
                arrowprops=dict(arrowstyle="<->", lw=0.5, color=INK,
                                shrinkA=0, shrinkB=0, mutation_scale=4))
    ax.text(px.max() + 1.5, 0.5 * (pz.min() + pz.max()), f"{hei:.0f} m",
            fontsize=5, ha="left", va="center")
    ax.set_xlim(px.min() - 5, px.max() + 6), ax.set_ylim(pz.min() - 3.2, pz.max() + 0.8)

    pw, ph = 27.0, gh4 - 5.0                # plot area of 4b and 4c, mm
    pxo = (cw - pw) / 2 + 2.5

    # 4b overburden along the tube
    ax = mini_axes(fig, xs[1] + pxo, gy4 + 0.5, pw, ph)
    sr, tau, sig = rs["s"], rs["tau"], rs["sig"]
    it = rs["it"]
    tp = np.where(it, tau, np.nan)
    for s0, s1 in rs["bands"]:
        ax.axvspan(s0, s1, ymax=0.9, color=ORANGE, alpha=0.25, lw=0)
    ax.fill_between(sr, tp - sig, tp + sig, color="#bbbbbb", lw=0)
    ax.plot(sr, tp, color=GREEN, lw=0.8)
    ax.set_xlim(0, 302), ax.set_ylim(0, 20)
    ax.set_xticks([0, 150, 300]), ax.set_yticks([0, 10, 20])
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("Distance along tube (m)", fontsize=5, labelpad=0.5)
    ax.set_ylabel("Overburden τ (m)", fontsize=5, labelpad=0.5)

    # 4c span against overburden with the 1 MPa strength curve
    ax = mini_axes(fig, xs[2] + pxo, gy4 + 0.5, pw, ph)
    ax.scatter(tau[it], rs["span"][it], s=1.6, color=GREEN, lw=0, alpha=0.7)
    tt = np.linspace(0.02, 20, 200)
    ax.plot(tt, np.sqrt(1e6 * tt / (rs["beta"] * rs["rho"] * 9.81)),
            color=INK, lw=0.6)
    ax.set_xlim(0, 20), ax.set_ylim(0, 45)
    ax.set_xticks([0, 10, 20]), ax.set_yticks([0, 20, 40])
    ax.spines[["top", "right"]].set_visible(False)
    l15 = float(np.sqrt(1e6 * 15 / (rs["beta"] * rs["rho"] * 9.81)))
    ax.text(15, l15 + 2.5, "1 MPa", fontsize=5, ha="right", va="bottom")
    ax.set_xlabel("Overburden τ (m)", fontsize=5, labelpad=0.5)
    ax.set_ylabel("Span (m)", fontsize=5, labelpad=0.5)

    # 4d the same roof spans a wider cavity under lower gravity
    ps = json.loads((mnf.OUT / "planetary_summary.json").read_text())["span_scale"]
    scales = [("Earth", 1.0), ("Mars", ps["mars"]), ("Moon", ps["moon"])]
    ax = ax_mm(fig, xs[3] + 1, gy4, cw - 2, gh4)
    ax.axis("off")
    half = 0.5 * ps["moon"]
    xl = half + 0.22
    roof, rise = 0.42, 0.62                 # roof slab and cavity height, drawn
    ax.fill_between([-xl, xl], 0, rise + roof, color="#d9d2c5", lw=0)
    ax.fill_between([-xl, xl], 0, rise + roof, color=GREEN, alpha=0.35, lw=0)
    ax.plot([-xl, xl], [rise + roof] * 2, color=ORANGE, lw=0.9)
    ax.plot([-xl, xl], [0, 0], color="#8a8273", lw=0.5)
    th_ = np.linspace(0, np.pi, 80)
    for name, v in scales[::-1]:
        ax.fill(0.5 * v * np.cos(th_), rise * np.sin(th_), color="white", lw=0)
    for name, v in scales[::-1]:
        ax.plot(0.5 * v * np.cos(th_), rise * np.sin(th_), color=BODY[name],
                lw=1.0, solid_capstyle="butt")
    ax.text(-xl + 0.05, rise + roof - 0.06, "same overburden", fontsize=5, ha="left",
            va="top", color="#1b6b1b")
    for k, (name, v) in enumerate(scales):
        yb = -0.22 - 0.30 * k
        ax.annotate("", (-0.5 * v, yb), (0.5 * v, yb),
                    arrowprops=dict(arrowstyle="<->", lw=0.8, color=BODY[name],
                                    shrinkA=0, shrinkB=0, mutation_scale=4))
        for sx in (-1, 1):
            ax.plot([sx * 0.5 * v] * 2, [0, yb], color=BODY[name], lw=0.3,
                    ls=(0, (2, 2)))
        ax.text(0, yb + 0.03, f"{name}  ×{v:.1f}" if v != 1 else "Earth  ×1",
                fontsize=5, ha="center", va="bottom", color=BODY[name],
                bbox=dict(fc=tint(PURPLE), ec="none", pad=0.4))
    ax.text(0, -0.22 - 0.30 * 2 - 0.1, "stable span", fontsize=5, ha="center",
            va="top", color=INK)
    ax.set_xlim(-xl, xl), ax.set_ylim(-1.12, rise + roof + 0.03)

    for stem in ("fig2_workflow",):
        fig.savefig(mnf.FIGS / f"{stem}.pdf", dpi=450)
        fig.savefig(mnf.FIGS / f"{stem}.png", dpi=300)
    print(f"fig2_workflow: {W:.0f} x {H:.0f} mm")


if __name__ == "__main__":
    main()
