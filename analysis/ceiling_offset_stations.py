"""Per-station ceiling offset between the onboard and offline reconstructions
of the principal flight (Fig. 2c).

analysis_out/transform_flf_ed_chain.json stores only the four 80 m zone
means and standard deviations of this comparison (key
"ceiling_offset_validation"). The redrawn Figure 2c needs the per-station
series, so this script repeats the SAME computation as the validation block
at the end of analysis/chain_flf_to_ed.py::main (p99 ceiling in a 2.5 m
radius column around every one-metre centreline station, DLIO-in-Ed-frame
minus FAST-LIO-in-Ed-frame) using the two transforms already written by that
script, without re-running its GICP solve.

It never touches analysis_out or analysis_out_v9: the output goes to
analysis_out_v10/ceiling_offset_stations.csv, and the four zone means and
standard deviations recomputed from the station table are asserted against
the archived JSON so the figure cannot drift from the published numbers.

Run (repo root):
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python \
        analysis/ceiling_offset_stations.py
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from lava_pcd.io.pcd_reader import BinaryPcdReader

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis_out"          # chain_flf_to_ed.py always reads/writes here
OUT10 = ROOT / "analysis_out_v10"
RADIUS = 2.5          # m, column radius, as in chain_flf_to_ed.py
MIN_PTS = 30           # minimum returns in a column, as in chain_flf_to_ed.py
ZONES = ((0, 80), (80, 160), (160, 240), (240, 340))


def load(p: Path) -> np.ndarray:
    parts = []
    with BinaryPcdReader(p) as r:
        for c in r.chunks():
            parts.append(c[:, :3].astype(np.float64))
    return np.vstack(parts)


def main() -> None:
    ED = np.array(json.loads((OUT / "transform_ed_slice.json").read_text())["matrix"])
    chain = json.loads((OUT / "transform_flf_ed_chain.json").read_text())
    CHAIN = np.array(chain["matrix"])

    rows = list(csv.DictReader(open(OUT / "centreline.csv")))
    x = np.array([float(r["x"]) for r in rows])
    y = np.array([float(r["y"]) for r in rows])
    s = np.array([float(r["s"]) for r in rows])

    dlio = load(ROOT / "maps/tube_30cm.pcd")     # DLIO SLAM frame (onboard map)
    flf = load(ROOT / "maps/flf_30cm.pcd")       # FAST-LIO SLAM frame (offline map)
    print(f"onboard (DLIO) {len(dlio):,} pts, offline (FAST-LIO) {len(flf):,} pts")
    de = dlio @ ED[:3, :3].T + ED[:3, 3]
    fe = flf @ CHAIN[:3, :3].T + CHAIN[:3, 3]
    td, tf = cKDTree(de[:, :2]), cKDTree(fe[:, :2])
    off = np.full(len(x), np.nan)
    for i in range(len(x)):
        a = td.query_ball_point([x[i], y[i]], RADIUS)
        b = tf.query_ball_point([x[i], y[i]], RADIUS)
        if len(a) > MIN_PTS and len(b) > MIN_PTS:
            off[i] = np.percentile(de[a, 2], 99) - np.percentile(fe[b, 2], 99)

    OUT10.mkdir(parents=True, exist_ok=True)
    dst = OUT10 / "ceiling_offset_stations.csv"
    with open(dst, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["s", "x", "y", "dz"])
        for i in range(len(x)):
            w.writerow([f"{s[i]:.4f}", f"{x[i]:.4f}", f"{y[i]:.4f}",
                        "" if np.isnan(off[i]) else f"{off[i]:.4f}"])
    print("wrote", dst)

    ref = chain["ceiling_offset_validation"]
    print("recomputed zone check:")
    for lo, hi in ZONES:
        m = (s >= lo) & (s < hi) & ~np.isnan(off)
        if not m.sum():
            continue
        mean, std, n = float(np.nanmean(off[m])), float(np.nanstd(off[m])), int(m.sum())
        key = f"s{lo}-{hi}"
        r = ref[key]
        assert n == r["n"], (key, n, r["n"])
        assert abs(mean - r["mean"]) < 1e-6, (key, mean, r["mean"])
        assert abs(std - r["std"]) < 1e-6, (key, std, r["std"])
        print(f"  {key}: mean {mean:+.3f} m, std {std:.3f} m, n={n} (matches archived)")
    print("zone means and standard deviations match "
          "analysis_out/transform_flf_ed_chain.json")


if __name__ == "__main__":
    main()
