"""Per-station envelopes of the orbital-DTM degradation test (Fig. 5a).

Repeats the seeded loop of orbital_dem_test.main() for the three configurations
drawn in Fig. 5a (HiRISE-like 1 m / 0.3 m, LROC-NAC-like 5 m / 1 m, CTX-like
20 m / 3 m) with the same seeds (100 + k, k = 0..19), the same degrade() and
sample() calls and the interior held fixed, and keeps the per-station
overburden of every realisation instead of only its summary. Writes

    analysis_out_v10/orbital_profile_envelopes.csv
        per station: s, class, baseline tau, then for each configuration the
        min, 5th percentile, median, 95th percentile and max over the 20
        realisations;
    analysis_out_v10/orbital_profile_envelopes.json
        per-configuration RMS (mean over realisations, as in main()), checked
        here against analysis_out_v9/orbital_dem_test.json to two decimals.

Nothing is written into analysis_out_v9.
Run:  env -u PYTHONPATH PYTHONPATH=src ANALYSIS_OUT=analysis_out_v9 \
      ROOF_DEM_PCD=maps/aerial_isn16_ortho_dem.pcd \
      .venv/bin/python analysis/orbital_profile_envelopes.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("ANALYSIS_OUT", str(ROOT / "analysis_out_v9"))
os.environ.setdefault("ROOF_DEM_PCD", str(ROOT / "maps" / "aerial_isn16_ortho_dem.pcd"))
sys.path.insert(0, str(Path(__file__).parent))

import numpy as np  # noqa: E402

import orbital_dem_test as odt  # noqa: E402

OUT10 = ROOT / "analysis_out_v10"
KEEP = ["HiRISE-like 1 m / 0.3 m", "LROC-NAC-like 5 m / 1 m", "CTX-like 20 m / 3 m"]
KEY = {"HiRISE-like 1 m / 0.3 m": "hirise", "LROC-NAC-like 5 m / 1 m": "lroc",
       "CTX-like 20 m / 3 m": "ctx"}


def main() -> None:
    OUT10.mkdir(exist_ok=True)
    z0, xmin, ymin, res = odt.load_dem()
    s, x, y, zceil, tau0, klass = odt.load_stations()
    it = klass == "intact"
    ref = json.loads((odt.OUT / "orbital_dem_test.json").read_text())
    ref_rms = {c["config"]: c["per_station_rms_m"]["mean"] for c in ref["configs"]}
    assert int(it.sum()) == ref["n_intact"], (it.sum(), ref["n_intact"])

    cols = {"s": s, "class": klass, "tau_baseline": tau0}
    summary = {}
    for cfg in odt.CONFIGS:
        if cfg["name"] not in KEEP:
            continue
        taus, rms = [], []
        for k in range(odt.N_SEEDS):
            rng = np.random.default_rng(100 + k)
            zd = odt.degrade(z0, res, cfg["grid"], cfg["sigma"], cfg["dome"], rng)
            zt = odt.sample(zd, xmin, ymin, res, x, y)
            taud = zt - zceil
            d = taud[it] - tau0[it]
            rms.append(np.sqrt(np.nanmean(d ** 2)))
            taus.append(taud)
        taus = np.array(taus)
        key = KEY[cfg["name"]]
        cols[f"{key}_min"] = np.nanmin(taus, 0)
        cols[f"{key}_p05"] = np.nanpercentile(taus, 5, axis=0)
        cols[f"{key}_median"] = np.nanmedian(taus, 0)
        cols[f"{key}_p95"] = np.nanpercentile(taus, 95, axis=0)
        cols[f"{key}_max"] = np.nanmax(taus, 0)
        mean_rms = float(np.mean(rms))
        summary[cfg["name"]] = dict(key=key, n_seeds=odt.N_SEEDS, rms_mean_m=mean_rms,
                                    reference_rms_mean_m=ref_rms[cfg["name"]])
        print(f"{cfg['name']}: RMS {mean_rms:.4f} m (orbital_dem_test.json "
              f"{ref_rms[cfg['name']]:.4f} m)")
        # stop and report on any mismatch; no tolerance beyond two decimals
        assert round(mean_rms, 2) == round(ref_rms[cfg["name"]], 2), \
            (cfg["name"], mean_rms, ref_rms[cfg["name"]])

    names = list(cols)
    with open(OUT10 / "orbital_profile_envelopes.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(names)
        for i in range(len(s)):
            w.writerow([cols[n][i] if n == "class" else f"{cols[n][i]:.5f}" for n in names])
    (OUT10 / "orbital_profile_envelopes.json").write_text(json.dumps(
        dict(note="per-configuration RMS recomputed with the seeds and calls of "
                  "orbital_dem_test.main(); matches analysis_out_v9/orbital_dem_test.json "
                  "to two decimals",
             n_intact=int(it.sum()), configs=summary), indent=2))
    print("wrote", OUT10 / "orbital_profile_envelopes.csv")


if __name__ == "__main__":
    main()
