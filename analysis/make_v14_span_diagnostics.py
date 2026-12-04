"""Diagnostic figures for the v14 span fix (main-passage rule, MORPHO_SPAN_GAP).

diag_sections_s161_s177.png   cross-sections at two stations cut exactly as
    run_morphometry.section_metrics cuts them (10 cm cloud, 0.75 m half-slab,
    30 m radius), with the returns the rule removes, and the 1st to 99th
    percentile width before (v9) and after (v14).
diag_span_width_profiles.png  width, span of the intact stations and eta along
    the centreline, v9 against v14.

Raises if the widths recomputed here do not match the two morphometry.csv files.

Run:  env -u PYTHONPATH PYTHONPATH=src ANALYSIS_OUT=analysis_out_v14 \\
      .venv/bin/python analysis/make_v14_span_diagnostics.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
import run_morphometry as rm  # noqa: E402

V9 = ROOT / "analysis_out_v9"
OUT = Path(os.environ.get("ANALYSIS_OUT", str(ROOT / "analysis_out_v14")))
if not OUT.is_absolute():
    OUT = ROOT / OUT
SECT = ROOT / os.environ.get("MORPHO_SECT_PCD", "maps/flf_10cm_ed_ortho.pcd")
STATIONS = (161, 177)
C_MAIN, C_OFF, C_V9, C_V14 = "#3b6ea5", "#d1495b", "#d1495b", "#1b7f5a"


def table(p):
    return list(csv.DictReader(open(p)))


def section(row, tree, cloud):
    st = np.array([float(row[k]) for k in "xyz"])
    T = np.array([float(row[k]) for k in ("tx", "ty", "tz")])
    d = cloud[tree.query_ball_point(st, rm.R_MAX)] - st
    sec = d[np.abs(d @ T) <= rm.SLAB]
    u = np.cross(T, [0.0, 0.0, 1.0]); u /= np.linalg.norm(u)
    v = np.cross(T, u)
    if v[2] < 0:
        v = -v
    return sec @ u, sec @ v


def main() -> None:
    gap = json.loads((OUT / "morphometry_summary.json").read_text()).get("span_gap_m")
    if gap is None:
        raise RuntimeError(f"{OUT} is not a span-fix run (no span_gap_m)")
    m9, m14 = table(V9 / "morphometry.csv"), table(OUT / "morphometry.csv")
    r9, r14 = table(V9 / "roof_thickness.csv"), table(OUT / "roof_thickness.csv")
    cloud = rm.load_xyz(SECT)
    tree = cKDTree(cloud)

    fig, axes = plt.subplots(len(STATIONS), 1, figsize=(12, 4.6 * len(STATIONS)))
    for ax, k in zip(axes, STATIONS):
        su, sv = section(m14[k], tree, cloud)
        keep = rm.main_passage_mask(su, gap)
        cu = np.median(su)
        lo9, hi9 = np.percentile(su, [1, 99])
        lo14, hi14 = np.percentile(su[keep], [1, 99])
        for name, got, want in (("v9", hi9 - lo9, float(m9[k]["width"])),
                                ("v14", hi14 - lo14, float(m14[k]["width"]))):
            if abs(got - want) > 0.02:
                raise RuntimeError(f"s={k}: {name} width recomputed {got:.3f} m, csv {want:.3f} m")
        ax.scatter(su[keep], sv[keep], s=1.5, lw=0, color=C_MAIN)
        ax.scatter(su[~keep], sv[~keep], s=4, lw=0, color=C_OFF)
        ax.plot([], [], "o", ms=5, color=C_MAIN, label=f"main passage ({int(keep.sum())} returns)")
        ax.plot([], [], "o", ms=5, color=C_OFF,
                label=f"beyond a gap of more than {gap:g} m ({int((~keep).sum())} returns, left out in v14)")
        ax.plot(0, 0, "k+", ms=10, mew=1.5, ls="none", label="centreline station")
        ax.plot(cu, np.median(sv), "kx", ms=6, ls="none", label="section centre (median of all returns)")
        y9, y14 = -6.6, -7.9
        ax.annotate("", (hi9, y9), (lo9, y9), arrowprops=dict(arrowstyle="<->", color=C_V9, lw=1.6))
        ax.text(0.5 * (lo9 + hi9), y9 + 0.25, f"v9 span {float(m9[k]['width']):.2f} m (1st to 99th percentile of all returns)",
                color=C_V9, ha="center", va="bottom", fontsize=9)
        ax.annotate("", (hi14, y14), (lo14, y14), arrowprops=dict(arrowstyle="<->", color=C_V14, lw=1.6))
        ax.text(hi14 + 0.4, y14, f"v14 span {float(m14[k]['width']):.2f} m (main passage only)",
                color=C_V14, ha="left", va="center", fontsize=9)
        for x, c in ((lo9, C_V9), (hi9, C_V9), (lo14, C_V14), (hi14, C_V14)):
            ax.axvline(x, color=c, lw=0.6, ls=":")
        ax.set_xlim(-31, 22); ax.set_ylim(-9, 7); ax.set_aspect("equal")
        ax.set_xlabel("horizontal offset from the centreline station (m)")
        ax.set_ylabel("vertical offset (m)")
        ax.set_title(f"s = {k} m: overburden {r14[k]['tau']} m, class {r14[k]['class']}, "
                     f"{len(su)} returns in the 1.5 m slab", fontsize=10, loc="left")
        ax.legend(loc="upper left", fontsize=8, frameon=False)
        ax.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    fig.savefig(OUT / "diag_sections_s161_s177.png", dpi=150)
    plt.close(fig)

    f = lambda rows, k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
    s = f(m9, "s")
    it = np.array([r["class"] == "intact" for r in r14])
    w9, w14 = f(m9, "width"), f(m14, "width")
    moved = np.abs(w9 - w14) > 0.5
    fig, axes = plt.subplots(3, 1, figsize=(12, 9), sharex=True)
    panels = ((axes[0], w9, w14, np.ones(len(s), bool), "width, all stations (m)"),
              (axes[1], f(r9, "span"), f(r14, "span"), it, "span, intact stations (m)"),
              (axes[2], f(m9, "eta"), f(m14, "eta"), np.ones(len(s), bool), r"aspect ratio $\eta$"))
    for ax, a, b, m, lab in panels:
        ax.plot(s[m], a[m], "-", color=C_V9, lw=1.0, label="v9 (all returns within 30 m)")
        ax.plot(s[m], b[m], "-", color=C_V14, lw=1.4, label=f"v14 (main passage, gap {gap:g} m)")
        for x in s[moved]:
            ax.axvspan(x - 0.5, x + 0.5, color="0.9", lw=0)
        ax.set_ylabel(lab); ax.grid(alpha=0.25, lw=0.5)
    axes[0].legend(loc="upper left", fontsize=8, frameon=False)
    axes[0].set_title("grey bands: stations where the width changes by more than 0.5 m (s = "
                      + ", ".join(str(int(x)) for x in s[moved]) + ")", fontsize=9, loc="left")
    axes[2].set_xlabel("distance along the centreline, s (m)")
    fig.tight_layout()
    fig.savefig(OUT / "diag_span_width_profiles.png", dpi=150)
    plt.close(fig)
    print("wrote", OUT / "diag_sections_s161_s177.png", OUT / "diag_span_width_profiles.png")


if __name__ == "__main__":
    main()
