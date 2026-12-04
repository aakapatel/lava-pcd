"""Column consistency statistic under the two registration solutions
(Extended Data Fig. 4d, file stem ed5_registration_consistency).

The statistic is the "Multipass (ghost) flag" of analysis/run_roof.py: for
every one-metre centreline station that has a surface cell, the fraction of
interior returns within a 4 m horizontal radius of the station that lie more
than 1 m above the surface DEM at the station (zero when the column holds
fewer than 50 returns). The screen threshold is 0.05.

analysis_out_v9/roof_thickness.csv holds this statistic for the final (slice)
registration only. This script evaluates it for both solutions at the SAME
stations and against the SAME surface grid, so the two series differ only in
the registration of the interior cloud:

    final     maps/flf_10cm_ed_ortho.pcd   offline map in the slice-registered
                                           frame, orthometric heights
    centroid  maps/flf_10cm_aerial.pcd     the same offline map under the
                                           4-DOF skylight-centroid transform
                                           (analysis_out/flf_transform_landmark.json,
                                           vertical held to gravity), shifted
                                           by the v9 datum translation
                                           (analysis_out_v9/ortho_translation.json)
                                           so that it sits in the frame of
                                           the v9 surface grid

    stations  analysis_out_v9/roof_thickness.csv (s, x, y)
    surface   analysis_out_v9/dem_grid_aerial_isn16_ortho_dem.npz, sampled
              with run_roof.dem_at

Checks, all fatal:
  1. the surface height sampled here equals z_dem of the v9 roof table;
  2. the statistic recomputed for the final registration equals the
     ghost_frac column of the v9 roof table at every station (to the three
     decimals the table stores), NaN where the table is NaN;
  3. maps/flf_10cm_aerial.pcd equals maps/flf_10cm.pcd under
     flf_transform_landmark.json (so the centroid cloud is what it is said
     to be).

Nothing is written into analysis_out or analysis_out_v9. Output:
analysis_out_v10/column_stat_two_registrations.{csv,json}.

Run (repo root):
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python \
        analysis/column_stat_two_registrations.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from lava_pcd.io.pcd_reader import BinaryPcdReader

ROOT = Path(__file__).resolve().parents[1]
OUT_LEGACY = ROOT / "analysis_out"
OUT9 = ROOT / "analysis_out_v9"
OUT10 = ROOT / "analysis_out_v10"
MAPS = ROOT / "maps"
# run_roof reads its paths from the environment at import time; only its
# dem_at() is used here, and nothing of it is run
os.environ.setdefault("ANALYSIS_OUT", str(OUT9))
sys.path.insert(0, str(Path(__file__).parent))
import run_roof  # noqa: E402

RADIUS = 4.0        # m, column radius (run_roof.py)
MIN_PTS = 50        # fewer returns than this: statistic left at zero (run_roof.py)
ABOVE = 1.0         # m above the surface (run_roof.py)
THRESHOLD = 0.05    # screen threshold (run_roof.py)


def load_xyz(p: Path) -> np.ndarray:
    parts = []
    with BinaryPcdReader(p) as r:
        for c in r.chunks():
            parts.append(c[:, :3].astype(np.float64))
    return np.vstack(parts)


def column_stat(pts: np.ndarray, x, y, zdem) -> tuple[np.ndarray, np.ndarray]:
    """The loop of run_roof.main, unchanged. Returns (fraction, n_returns)."""
    txy = cKDTree(pts[:, :2])
    frac = np.zeros(len(x))
    n = np.zeros(len(x), dtype=int)
    for i in range(len(x)):
        if np.isnan(zdem[i]):
            frac[i] = np.nan
            continue
        idx = txy.query_ball_point([x[i], y[i]], RADIUS)
        n[i] = len(idx)
        if len(idx) < MIN_PTS:
            continue
        frac[i] = float(np.mean(pts[idx, 2] > zdem[i] + ABOVE))
    return frac, n


def main() -> None:
    rows = list(csv.DictReader(open(OUT9 / "roof_thickness.csv")))
    num = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
    s, x, y, zdem_csv, ghost_csv = (num(k) for k in ("s", "x", "y", "z_dem", "ghost_frac"))
    klass = [r["class"] for r in rows]

    d = np.load(OUT9 / "dem_grid_aerial_isn16_ortho_dem.npz")
    dem = dict(z=d["z"], xmin=float(d["xmin"]), ymin=float(d["ymin"]), res=float(d["res"]))
    zdem = run_roof.dem_at(dem, x, y)
    if not np.array_equal(np.isnan(zdem), np.isnan(zdem_csv)):
        raise RuntimeError("surface grid: NaN pattern differs from the v9 roof table")
    dz_dem = float(np.nanmax(np.abs(zdem - zdem_csv)))
    if dz_dem > 5e-4 + 1e-9:
        raise RuntimeError(f"surface grid differs from the v9 roof table by {dz_dem} m")

    # final registration: must reproduce the frozen column
    final_pts = load_xyz(MAPS / "flf_10cm_ed_ortho.pcd")
    g_final, n_final = column_stat(final_pts, x, y, zdem)
    if not np.array_equal(np.isnan(g_final), np.isnan(ghost_csv)):
        raise RuntimeError("final registration: NaN pattern differs from the v9 roof table")
    diff = float(np.nanmax(np.abs(np.round(g_final, 3) - ghost_csv)))
    if diff > 1e-9:
        raise RuntimeError(f"final registration: recomputed statistic differs from the "
                           f"v9 roof table by up to {diff}")
    del final_pts

    # centroid-matched registration, carried into the orthometric frame
    T = np.array(json.loads((OUT_LEGACY / "flf_transform_landmark.json").read_text())["matrix"])
    dz = float(json.loads((OUT9 / "ortho_translation.json").read_text())["dz_m"])
    cen = load_xyz(MAPS / "flf_10cm_aerial.pcd")
    raw = load_xyz(MAPS / "flf_10cm.pcd")
    if raw.shape != cen.shape:
        raise RuntimeError("flf_10cm.pcd and flf_10cm_aerial.pcd differ in size")
    chk = float(np.abs(raw @ T[:3, :3].T + T[:3, 3] - cen).max())
    if chk > 5e-3:      # float32 storage at coordinates of order 1e3
        raise RuntimeError(f"flf_10cm_aerial.pcd is not flf_10cm.pcd under "
                           f"flf_transform_landmark.json (max {chk} m)")
    del raw
    cen[:, 2] += dz
    g_cen, n_cen = column_stat(cen, x, y, zdem)

    OUT10.mkdir(exist_ok=True)
    with open(OUT10 / "column_stat_two_registrations.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["s", "x", "y", "z_dem", "class_final", "frac_final", "n_final",
                    "frac_centroid", "n_centroid"])
        for i in range(len(rows)):
            w.writerow([f"{s[i]:.1f}", f"{x[i]:.3f}", f"{y[i]:.3f}", f"{zdem[i]:.3f}",
                        klass[i], f"{g_final[i]:.3f}", n_final[i],
                        f"{g_cen[i]:.3f}", n_cen[i]])

    ok = np.isfinite(g_cen)
    over = ok & (g_cen > THRESHOLD)
    sky = np.array([k == "skylight" for k in klass])
    s_sky = s[sky]
    reach = (s >= s_sky.min()) & (s <= s_sky.max())
    summary = dict(
        statistic=f"fraction of interior returns within {RADIUS} m of the station that lie "
                  f"more than {ABOVE} m above the surface grid; zero below {MIN_PTS} returns",
        threshold=THRESHOLD,
        stations=len(rows), stations_with_surface_cell=int(ok.sum()),
        surface_grid="analysis_out_v9/dem_grid_aerial_isn16_ortho_dem.npz",
        surface_vs_roof_table_max_abs_m=dz_dem,
        final=dict(cloud="maps/flf_10cm_ed_ortho.pcd",
                   max=float(np.nanmax(g_final)),
                   n_over_threshold=int((g_final > THRESHOLD).sum()),
                   reproduces_v9_ghost_frac=True,
                   min_returns_in_column=int(n_final[ok].min())),
        centroid=dict(cloud="maps/flf_10cm_aerial.pcd",
                      transform="analysis_out/flf_transform_landmark.json",
                      transform_check_max_abs_m=chk, dz_applied_m=dz,
                      max=float(np.nanmax(g_cen)),
                      median=float(np.nanmedian(g_cen)),
                      n_over_threshold=int(over.sum()),
                      s_over_threshold_min=float(s[over].min()) if over.any() else None,
                      s_over_threshold_max=float(s[over].max()) if over.any() else None,
                      min_returns_in_column=int(n_cen[ok].min())),
        skylight_reach=dict(
            definition="first to last station classed 'skylight' in the v9 roof table",
            s_min=float(s_sky.min()), s_max=float(s_sky.max()),
            stations_with_surface_cell=int((reach & ok).sum()),
            centroid_over_threshold=int((reach & over).sum()),
            centroid_over_threshold_outside=int((~reach & over).sum())),
    )
    (OUT10 / "column_stat_two_registrations.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
