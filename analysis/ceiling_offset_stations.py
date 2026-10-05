"""Per-station ceiling offset between the onboard and offline reconstructions
of the principal flight (Fig. 2c).

analysis_out/transform_flf_ed_chain.json stores only the four 80 m zone
means and standard deviations of this comparison (key
"ceiling_offset_validation"), computed on the legacy centreline
(analysis_out/centreline.csv). Figs. 3 and 4 moved to the v9 centreline
(analysis_out_v9/centreline.csv) and its own s axis; this script now reads
the v9 centreline too, so Fig. 2c sits on the same along-tube axis as
Figs. 3 and 4 (the same physical place is s = 219 m here and s = 194 m in
Fig. 3b). Only the centreline file and the s axis change: the statistic is
the SAME computation as the validation block at the end of
analysis/chain_flf_to_ed.py::main (p99 ceiling in a 2.5 m radius column
around every one-metre centreline station, at least 30 points in both
maps, DLIO-in-Ed-frame minus FAST-LIO-in-Ed-frame), using the two archived
transforms exactly as before, and the two source point clouds directly, so
it does not re-run GICP. The legacy and v9 centrelines share the same
horizontal frame (each v9 station's x, y lies within 0.5-1.1 m of the
nearest legacy station), so no new registration is needed.

It never touches analysis_out or analysis_out_v9: the output goes to
analysis_out_v10/ceiling_offset_stations.csv (station table, on the v9 s
axis) and analysis_out_v10/ceiling_offset_zones_v9.json (the four 80 m
zones recomputed on that axis: n, mean, std, median per zone, plus the
overall n, mean, std and RMS). The old legacy-centreline path, and its
assertion against the archived JSON, is kept behind --legacy: the v9
centreline uses different zone boundaries and a different station count,
so it is a different computation from a different axis and the old
archived zone numbers no longer apply to it.

Run (repo root), v9 (current figure):
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python \
        analysis/ceiling_offset_stations.py
Run, legacy centreline (old behaviour, kept for reference):
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python \
        analysis/ceiling_offset_stations.py --legacy
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from lava_pcd.io.pcd_reader import BinaryPcdReader

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis_out"          # chain_flf_to_ed.py always reads/writes here
OUT9 = ROOT / "analysis_out_v9"
OUT10 = ROOT / "analysis_out_v10"
RADIUS = 2.5          # m, column radius, as in chain_flf_to_ed.py
MIN_PTS = 30           # minimum returns in a column, as in chain_flf_to_ed.py
ZONES_LEGACY = ((0, 80), (80, 160), (160, 240), (240, 340))
ZONES_V9 = ((0, 80), (80, 160), (160, 240), (240, 301))


def load(p: Path) -> np.ndarray:
    parts = []
    with BinaryPcdReader(p) as r:
        for c in r.chunks():
            parts.append(c[:, :3].astype(np.float64))
    return np.vstack(parts)


def zone_mask(s: np.ndarray, lo: float, hi: float, last: bool) -> np.ndarray:
    # the last zone's upper bound is inclusive, so the final station (s =
    # 301 on the v9 axis, s = 340 covers every legacy station already) is
    # not dropped by a strict "<"
    return (s >= lo) & (s <= hi) if last else (s >= lo) & (s < hi)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--legacy", action="store_true",
                     help="use the legacy centreline/zones and assert "
                          "against the archived JSON (old behaviour)")
    args = ap.parse_args()

    ED = np.array(json.loads((OUT / "transform_ed_slice.json").read_text())["matrix"])
    chain = json.loads((OUT / "transform_flf_ed_chain.json").read_text())
    CHAIN = np.array(chain["matrix"])

    centreline_src = OUT / "centreline.csv" if args.legacy else OUT9 / "centreline.csv"
    zones = ZONES_LEGACY if args.legacy else ZONES_V9
    rows = list(csv.DictReader(open(centreline_src)))
    x = np.array([float(r["x"]) for r in rows])
    y = np.array([float(r["y"]) for r in rows])
    s = np.array([float(r["s"]) for r in rows])
    print(f"centreline: {centreline_src.relative_to(ROOT)}, {len(rows)} stations, "
          f"s = {s.min():.0f} to {s.max():.0f}")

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
    stem = "ceiling_offset_stations_legacy.csv" if args.legacy else "ceiling_offset_stations.csv"
    dst = OUT10 / stem
    with open(dst, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["s", "x", "y", "dz"])
        for i in range(len(x)):
            w.writerow([f"{s[i]:.4f}", f"{x[i]:.4f}", f"{y[i]:.4f}",
                        "" if np.isnan(off[i]) else f"{off[i]:.4f}"])
    print("wrote", dst)

    if args.legacy:
        # old behaviour: assert the recomputed zones against the archived
        # JSON, so the legacy path cannot silently drift from the
        # published numbers it was built to reproduce
        ref = chain["ceiling_offset_validation"]
        print("recomputed zone check (legacy centreline, legacy zones):")
        for i, (lo, hi) in enumerate(zones):
            m = zone_mask(s, lo, hi, i == len(zones) - 1) & ~np.isnan(off)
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
        return

    # v9 path: no archived zone numbers exist for this axis, so write a
    # fresh summary instead of asserting against one
    zone_out = {}
    for i, (lo, hi) in enumerate(zones):
        m = zone_mask(s, lo, hi, i == len(zones) - 1) & ~np.isnan(off)
        n = int(m.sum())
        if not n:
            continue
        vals = off[m]
        zone_out[f"s{lo}-{hi}"] = dict(n=n, mean=float(np.mean(vals)),
                                        std=float(np.std(vals)),
                                        median=float(np.median(vals)))
    valid = ~np.isnan(off)
    overall = dict(n=int(valid.sum()), mean=float(np.mean(off[valid])),
                   std=float(np.std(off[valid])),
                   rms=float(np.sqrt(np.mean(off[valid] ** 2))))
    summary = {"zones": zone_out, "overall": overall}
    zdst = OUT10 / "ceiling_offset_zones_v9.json"
    zdst.write_text(json.dumps(summary, indent=2) + "\n")
    print("wrote", zdst)
    print("v9 zone summary:")
    for key, v in zone_out.items():
        print(f"  {key}: n={v['n']}, mean {v['mean']:+.3f} m, "
              f"std {v['std']:.3f} m, median {v['median']:+.3f} m")
    print(f"  overall: n={overall['n']}, mean {overall['mean']:+.3f} m, "
          f"std {overall['std']:.3f} m, rms {overall['rms']:.3f} m")


if __name__ == "__main__":
    main()
