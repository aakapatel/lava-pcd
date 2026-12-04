"""Regression of the v14 span fix against the frozen v9 paper run.

v14 measures width, height and eta of each station on the main passage only
(run_morphometry.py, MORPHO_SPAN_GAP; see analysis/run_v14_span_fix.sh). This
script compares analysis_out_v14 with analysis_out_v9 file by file, station by
station and number by number, and adds three pieces of information the authors
asked for: the entrance stations, the modes of the overburden histogram, and
the sensitivity of the result to the gap threshold.

Raises if a column that the fix must not touch (anything but width, height,
eta in morphometry.csv; anything but span in roof_thickness.csv) differs.

Inputs : analysis_out_v9/, ANALYSIS_OUT (default analysis_out_v14)
         SENS_DIRS (optional): comma list gap=dir of scratch runs made with
         ANALYSIS_OUT=<dir> MORPHO_SPAN_GAP=<gap> bash analysis/run_v14_span_fix.sh
Outputs: ANALYSIS_OUT/regression_vs_v9.md, regression_vs_v9.json,
         span_gap_sensitivity.json (only when SENS_DIRS is given)
Run:  env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/regression_v14_vs_v9.py
"""
from __future__ import annotations

import csv
import filecmp
import json
import os
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
V9 = ROOT / "analysis_out_v9"
OUT = Path(os.environ.get("ANALYSIS_OUT", str(ROOT / "analysis_out_v14")))
if not OUT.is_absolute():
    OUT = ROOT / OUT
if OUT.resolve() == V9.resolve():
    raise SystemExit("ANALYSIS_OUT is analysis_out_v9; nothing to compare")
BETA, RHO, G = 0.5, 2600.0, 9.81          # as in run_review_stats.py
OWN = {"regression_vs_v9.md", "regression_vs_v9.json", "span_gap_sensitivity.json",
       "README_v14.md", "run_v14.log", "span_main_passage.csv",
       "diag_sections_s161_s177.png", "diag_span_width_profiles.png"}


def table(p: Path) -> list[dict]:
    return list(csv.DictReader(open(p)))


def num(v: str) -> float:
    return float(v) if v not in ("", "nan") else np.nan


def flat(d, pre=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(flat(v, f"{pre}{k}."))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            out.update(flat(v, f"{pre}{i}."))
    else:
        out[pre[:-1]] = d
    return out


def fmt(v) -> str:
    if isinstance(v, float):
        return f"{v:.4g}"
    return str(v)


def roof_arrays(d: Path) -> dict:
    r = table(d / "roof_thickness.csv")
    m = table(d / "morphometry.csv")
    if [x["s"] for x in r] != [f"{float(x['s']):.1f}" for x in m]:
        raise RuntimeError(f"{d}: roof_thickness.csv and morphometry.csv stations differ")
    return dict(s=np.array([num(x["s"]) for x in r]),
                tau=np.array([num(x["tau"]) for x in r]),
                span=np.array([num(x["span"]) for x in r]),
                sigma=float(r[0]["sigma_tau"]),
                cls=np.array([x["class"] for x in r]),
                cov=np.array([num(x["coverage"]) for x in m]))


def strength(a: dict, extra=None, thr=None) -> dict:
    """Clamped-strip strength demand over intact stations with tau > thr."""
    thr = a["sigma"] if thr is None else thr
    m = (a["cls"] == "intact") & (a["tau"] > thr)
    if extra is not None:
        m &= extra
    sig = BETA * RHO * G * a["span"][m] ** 2 / a["tau"][m] / 1e6
    k = int(np.argmax(sig))
    return dict(n=int(m.sum()), median=float(np.median(sig)),
                p95=float(np.percentile(sig, 95)), max=float(sig.max()),
                max_station_s=float(a["s"][m][k]))


def runs(v) -> str:
    v = sorted(int(x) for x in v)
    out, a, b = [], v[0], v[0]
    for x in v[1:]:
        if x - b <= 1:
            b = x
        else:
            out.append((a, b)); a = b = x
    out.append((a, b))
    return ", ".join(f"{a} to {b}" if a != b else f"{a}" for a, b in out)


def main() -> None:
    L: list[str] = []
    J: dict = {}
    gap = json.loads((OUT / "morphometry_summary.json").read_text()).get("span_gap_m")
    if gap is None:
        raise RuntimeError(f"{OUT}/morphometry_summary.json has no span_gap_m: not a span-fix run")
    L += [f"# Regression: {OUT.name} against analysis_out_v9", "",
          f"Written by analysis/regression_v14_vs_v9.py. {OUT.name} is a copy of the frozen v9 run in "
          f"which width, height and eta of every station are measured on the main passage "
          f"(MORPHO_SPAN_GAP = {gap:g} m) and the stages that read span or width are rerun. "
          "Every number below is read from the two folders.", ""]

    # ------------------------------------------------------------ files
    cmpd = filecmp.dircmp(V9, OUT)
    differ, only14, only9 = [], [], []

    def walk(c, pre=""):
        _, mm, err = filecmp.cmpfiles(c.left, c.right, c.common_files, shallow=False)
        if err:
            raise RuntimeError(f"cannot compare {err}")
        differ.extend(pre + f for f in mm)
        only14.extend(pre + f for f in c.right_only)
        only9.extend(pre + f for f in c.left_only)
        for name, sub in c.subdirs.items():
            walk(sub, f"{pre}{name}/")
    walk(cmpd)
    differ = sorted(f for f in differ if f not in OWN)
    only14 = sorted(only14)
    L += ["## 1. Files", "",
          "Files whose bytes differ from v9: " + ", ".join(f"`{f}`" for f in differ) + ".", "",
          "Files only in this folder: " + ", ".join(f"`{f}`" for f in only14) + ".", "",
          ("Files only in v9: " + ", ".join(only9) + "." if only9 else
           "Every v9 file is present here; all other files are byte-identical to v9."), ""]
    J["files_differ"], J["files_only_v14"], J["files_only_v9"] = differ, only14, sorted(only9)

    # ------------------------------------------------------------ stations
    m9, m14 = table(V9 / "morphometry.csv"), table(OUT / "morphometry.csv")
    r9, r14 = table(V9 / "roof_thickness.csv"), table(OUT / "roof_thickness.csv")
    w9, w14 = table(V9 / "survey1970_widths.csv"), table(OUT / "survey1970_widths.csv")
    if not (len(m9) == len(m14) == len(r9) == len(r14) == len(w9) == len(w14)):
        raise RuntimeError("station counts differ between v9 and v14")
    allowed = {"morphometry.csv": {"width", "height", "eta"},
               "roof_thickness.csv": {"span"},
               "survey1970_widths.csv": {"width_lidar_m", "ratio_1970_over_lidar"}}
    changed_cols: dict[str, dict[str, list[float]]] = {}
    for name, a, b in (("morphometry.csv", m9, m14), ("roof_thickness.csv", r9, r14),
                       ("survey1970_widths.csv", w9, w14)):
        changed_cols[name] = {}
        for ra, rb in zip(a, b):
            if ra.keys() != rb.keys():
                raise RuntimeError(f"{name}: columns differ")
            for k in ra:
                if ra[k] != rb[k]:
                    if k not in allowed[name]:
                        raise RuntimeError(f"{name}: column {k} changed at s={ra['s']} "
                                           f"({ra[k]} -> {rb[k]}); the fix must not touch it")
                    changed_cols[name].setdefault(k, []).append(float(ra["s"]))
    det = {float(x["s"]): int(x["n_detached"]) for x in table(OUT / "span_main_passage.csv")}
    npts = {float(x["s"]): int(x["n_pts"]) for x in table(OUT / "span_main_passage.csv")}
    ch = sorted({s for d in changed_cols.values() for v in d.values() for s in v})
    L += ["## 2. Stations", "",
          "Columns that changed, with the number of stations: "
          + "; ".join(f"`{n}` " + ", ".join(f"{k} ({len(v)})" for k, v in d.items())
                      for n, d in changed_cols.items()) + ". "
          "Every other column of the three per-station files is identical at all "
          f"{len(m9)} stations (the script raises otherwise), which includes x, y, z_dem, "
          "z_ceil, tau, sigma_tau, coverage, ghost_frac, class, area, d_eq, z_floor and n_pts.", "",
          f"The rule removes returns at {sum(1 for v in det.values() if v > 0)} stations "
          f"and changes a written value at {len(ch)}. "
          "`removed` is the number of returns outside the main-passage run, out of `n` in the section slab. "
          "sigma_req = 0.5 x 2600 x 9.81 x span^2 / tau in MPa, shown for intact stations.", "",
          "| s (m) | class | tau (m) | removed / n | width v9 -> v14 (m) | span in roof csv v9 -> v14 (m) | height v9 -> v14 (m) | eta v9 -> v14 | 1970/lidar ratio v9 -> v14 | sigma_req v9 -> v14 (MPa) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    st_rows = []
    for i in range(len(m9)):
        s = float(m9[i]["s"])
        if s not in ch:
            continue
        tau = num(r9[i]["tau"])
        sg = lambda sp: BETA * RHO * G * sp ** 2 / tau / 1e6
        ratio = (f"{num(w9[i]['ratio_1970_over_lidar']):.2f} -> {num(w14[i]['ratio_1970_over_lidar']):.2f}"
                 if w9[i]["usable"] == "True" else "not usable")
        intact = r9[i]["class"] == "intact"
        L.append(f"| {s:.0f} | {r9[i]['class']} | {tau:.2f} | {det[s]} / {npts[s]} | "
                 f"{num(m9[i]['width']):.2f} -> {num(m14[i]['width']):.2f} | "
                 f"{r9[i]['span']} -> {r14[i]['span']} | "
                 f"{num(m9[i]['height']):.2f} -> {num(m14[i]['height']):.2f} | "
                 f"{num(m9[i]['eta']):.2f} -> {num(m14[i]['eta']):.2f} | {ratio} | "
                 + (f"{sg(num(r9[i]['span'])):.2f} -> {sg(num(r14[i]['span'])):.2f} |" if intact else "n/a |"))
        st_rows.append(dict(s=s, cls=r9[i]["class"], tau=tau, n_detached=det[s], n_pts=npts[s],
                            width=[num(m9[i]["width"]), num(m14[i]["width"])],
                            span_roof_csv=[num(r9[i]["span"]), num(r14[i]["span"])],
                            height=[num(m9[i]["height"]), num(m14[i]["height"])],
                            eta=[num(m9[i]["eta"]), num(m14[i]["eta"])]))
    dw = np.array([abs(x["width"][1] - x["width"][0]) for x in st_rows])
    dh = np.array([abs(x["height"][1] - x["height"][0]) for x in st_rows])
    big = [x for x in st_rows if abs(x["width"][1] - x["width"][0]) > 0.5]
    small = [x for x in st_rows if abs(x["width"][1] - x["width"][0]) <= 0.5]
    L += ["",
          f"Width changes by more than 0.5 m at {len(big)} stations (s = {runs([x['s'] for x in big])}). "
          f"At the other {len(small)} changed stations (s = {runs([x['s'] for x in small])}) the largest width change is "
          f"{max(abs(x['width'][1] - x['width'][0]) for x in small):.2f} m (s = {max(small, key=lambda x: abs(x['width'][1] - x['width'][0]))['s']:.0f}): there the rule drops either a "
          "handful of stray returns beyond the wall or the thin outer end of a side-branch floor, and the 1st to 99th "
          "percentile window had already rejected most of them. "
          f"The largest height change at any station is {dh.max():.2f} m.", ""]
    J["stations_changed"] = st_rows

    # ------------------------------------------------------------ headline numbers
    a9, a14 = roof_arrays(V9), roof_arrays(OUT)
    j = lambda d, f: json.loads((d / f).read_text())
    rs9, rs14 = j(V9, "review_stats.json"), j(OUT, "review_stats.json")
    ss9, ss14 = j(V9, "screen_sensitivity.json"), j(OUT, "screen_sensitivity.json")
    mo9, mo14 = j(V9, "morphometry_summary.json"), j(OUT, "morphometry_summary.json")
    sv9, sv14 = j(V9, "survey1970.json"), j(OUT, "survey1970.json")
    ro9, ro14 = j(V9, "roof_summary.json"), j(OUT, "roof_summary.json")
    rd9, rd14 = j(V9, "road_strength.json"), j(OUT, "road_strength.json")
    pl9, pl14 = j(V9, "planetary_summary.json"), j(OUT, "planetary_summary.json")
    e9, e14 = rs9["envelope"]["sigma_req_MPa"], rs14["envelope"]["sigma_req_MPa"]
    wc9, wc14 = sv9["width_comparison"], sv14["width_comparison"]
    st9, st14 = strength(a9), strength(a14)
    cnt = lambda a, c: int((a["cls"] == c).sum())
    rows = [
        ("Strength subset, intact stations with tau > sigma_tau (count)", e9["n"], e14["n"], "review_stats envelope.sigma_req_MPa.n"),
        ("Required tensile strength, median (MPa)", e9["median"], e14["median"], "review_stats ...median"),
        ("Required tensile strength, 90th percentile (MPa)", e9["p90"], e14["p90"], "review_stats ...p90"),
        ("Required tensile strength, 95th percentile (MPa)", e9["p95"], e14["p95"], "review_stats ...p95"),
        ("Required tensile strength, maximum (MPa)", e9["max"], e14["max"], "review_stats ...max"),
        ("Station holding the maximum, s (m)", st9["max_station_s"], st14["max_station_s"], "recomputed here from roof_thickness.csv"),
        ("Second largest (drop-one) (MPa)", e9["drop_one"], e14["drop_one"], "review_stats ...drop_one"),
        ("Relaxed screen tau > 0.5 m (count)", e9["sensitivity_tau_gt_0p5"]["n"], e14["sensitivity_tau_gt_0p5"]["n"], "review_stats ...sensitivity_tau_gt_0p5.n"),
        ("Relaxed screen, maximum (MPa)", e9["sensitivity_tau_gt_0p5"]["max"], e14["sensitivity_tau_gt_0p5"]["max"], "review_stats ...sensitivity_tau_gt_0p5.max"),
        ("Relaxed screen, 95th percentile (MPa)", ss9["strength_demand_MPa"]["tau_gt_0p5"]["p95"], ss14["strength_demand_MPa"]["tau_gt_0p5"]["p95"], "screen_sensitivity"),
        ("Relaxed screen, median (MPa)", ss9["strength_demand_MPa"]["tau_gt_0p5"]["median"], ss14["strength_demand_MPa"]["tau_gt_0p5"]["median"], "screen_sensitivity"),
        ("No screen, maximum (MPa)", ss9["strength_demand_MPa"]["no_screen"]["max"], ss14["strength_demand_MPa"]["no_screen"]["max"], "screen_sensitivity"),
        ("tau / span, minimum", rs9["envelope"]["tau_over_L"]["min"], rs14["envelope"]["tau_over_L"]["min"], "review_stats envelope.tau_over_L"),
        ("tau / span, 5th percentile", rs9["envelope"]["tau_over_L"]["p5"], rs14["envelope"]["tau_over_L"]["p5"], "review_stats"),
        ("tau / span, 25th percentile", rs9["envelope"]["tau_over_L"]["p25"], rs14["envelope"]["tau_over_L"]["p25"], "review_stats"),
        ("tau / span, median", rs9["envelope"]["tau_over_L"]["median"], rs14["envelope"]["tau_over_L"]["median"], "review_stats"),
        ("1970 / lidar width ratio, median", wc9["ratio_1970_over_lidar"]["median"], wc14["ratio_1970_over_lidar"]["median"], "survey1970 width_comparison"),
        ("1970 / lidar width ratio, 10th percentile", wc9["ratio_1970_over_lidar"]["p10"], wc14["ratio_1970_over_lidar"]["p10"], "survey1970"),
        ("1970 / lidar width ratio, 90th percentile", wc9["ratio_1970_over_lidar"]["p90"], wc14["ratio_1970_over_lidar"]["p90"], "survey1970"),
        ("1970 / lidar width ratio, minimum", wc9["ratio_1970_over_lidar"]["min"], wc14["ratio_1970_over_lidar"]["min"], "survey1970"),
        ("1970 / lidar width ratio, mean", wc9["ratio_1970_over_lidar"]["mean"], wc14["ratio_1970_over_lidar"]["mean"], "survey1970"),
        ("1970 comparison stations (count)", wc9["n_stations"], wc14["n_stations"], "survey1970"),
        ("Lidar width over those stations, median (m)", wc9["width_lidar_m"]["median"], wc14["width_lidar_m"]["median"], "survey1970"),
        ("Lidar width over those stations, p10 (m)", wc9["width_lidar_m"]["p10"], wc14["width_lidar_m"]["p10"], "survey1970"),
        ("Lidar width over those stations, p90 (m)", wc9["width_lidar_m"]["p90"], wc14["width_lidar_m"]["p90"], "survey1970"),
        ("Lidar width over those stations, maximum (m)", wc9["width_lidar_m"]["max"], wc14["width_lidar_m"]["max"], "survey1970"),
        ("Width, minimum (m)", mo9["width_m"]["min"], mo14["width_m"]["min"], "morphometry_summary width_m"),
        ("Width, median (m)", mo9["width_m"]["median"], mo14["width_m"]["median"], "morphometry_summary"),
        ("Width, maximum (m)", mo9["width_m"]["max"], mo14["width_m"]["max"], "morphometry_summary"),
        ("Height, minimum (m)", mo9["height_m"]["min"], mo14["height_m"]["min"], "morphometry_summary height_m"),
        ("Height, median (m)", mo9["height_m"]["median"], mo14["height_m"]["median"], "morphometry_summary"),
        ("Height, maximum (m)", mo9["height_m"]["max"], mo14["height_m"]["max"], "morphometry_summary"),
        ("Aspect ratio eta, median", mo9["eta"]["median"], mo14["eta"]["median"], "morphometry_summary eta"),
        ("Aspect ratio eta, lower quartile", mo9["eta"]["q25"], mo14["eta"]["q25"], "morphometry_summary"),
        ("Aspect ratio eta, upper quartile", mo9["eta"]["q75"], mo14["eta"]["q75"], "morphometry_summary"),
        ("Area, median (m2)", mo9["area_m2"]["median"], mo14["area_m2"]["median"], "morphometry_summary area_m2"),
        ("Area, quartiles (m2)", [mo9["area_m2"]["q25"], mo9["area_m2"]["q75"]], [mo14["area_m2"]["q25"], mo14["area_m2"]["q75"]], "morphometry_summary"),
        ("Area, p5 to p95 (m2)", [mo9["area_m2"]["p5"], mo9["area_m2"]["p95"]], [mo14["area_m2"]["p5"], mo14["area_m2"]["p95"]], "morphometry_summary"),
        ("Area, minimum and maximum (m2)", [mo9["area_m2"]["min"], mo9["area_m2"]["max"]], [mo14["area_m2"]["min"], mo14["area_m2"]["max"]], "morphometry_summary"),
        ("Narrowest flown section (m)", pl9["demonstrated_min_span_m"], pl14["demonstrated_min_span_m"], "planetary_summary"),
        ("Road reach, median strength demand (MPa)", rd9["median_road_reach_MPa"], rd14["median_road_reach_MPa"], "road_strength"),
        ("Road reach, maximum strength demand (MPa)", rd9["max_road_reach_MPa"], rd14["max_road_reach_MPa"], "road_strength"),
        ("Share of all stations below the road-reach median", rd9["frac_all_below_road_median"], rd14["frac_all_below_road_median"], "road_strength"),
        ("Intact stations (count)", cnt(a9, "intact"), cnt(a14, "intact"), "roof_thickness.csv class"),
        ("Skylight stations (count)", cnt(a9, "skylight"), cnt(a14, "skylight"), "roof_thickness.csv class"),
        ("Inconsistent stations (count)", cnt(a9, "inconsistent"), cnt(a14, "inconsistent"), "roof_thickness.csv class"),
        ("Overburden, median (m)", ro9["tau_m"]["median"], ro14["tau_m"]["median"], "roof_summary tau_m"),
        ("Overburden, quartiles (m)", [ro9["tau_m"]["q25"], ro9["tau_m"]["q75"]], [ro14["tau_m"]["q25"], ro14["tau_m"]["q75"]], "roof_summary"),
        ("Overburden, minimum and maximum (m)", [ro9["tau_m"]["min"], ro9["tau_m"]["max"]], [ro14["tau_m"]["min"], ro14["tau_m"]["max"]], "roof_summary"),
        ("Overburden median, 95% interval, independent bootstrap (m)", ro9["tau_m"]["median_ci95"], ro14["tau_m"]["median_ci95"], "roof_summary"),
        ("Overburden median, 95% interval, 30 m block bootstrap (m)", rs9["stats"]["ci_block"]["30"], rs14["stats"]["ci_block"]["30"], "review_stats stats.ci_block"),
        ("sigma_tau (m)", ro9["tau_m"]["sigma"], ro14["tau_m"]["sigma"], "roof_summary"),
    ]
    L += ["## 3. Numbers in the paper", "",
          "| quantity | v9 | v14 | moved | source |", "|---|---|---|---|---|"]
    for name, x, y, src in rows:
        L.append(f"| {name} | {fmt(x) if not isinstance(x, list) else ', '.join(fmt(v) for v in x)} | "
                 f"{fmt(y) if not isinstance(y, list) else ', '.join(fmt(v) for v in y)} | "
                 f"{'YES' if x != y else 'no'} | {src} |")
    J["headline"] = [dict(quantity=n, v9=x, v14=y, moved=x != y, source=s) for n, x, y, s in rows]
    L += ["", "Every leaf of the JSON files that differs (complete list):", "",
          "| file | key | v9 | v14 |", "|---|---|---|---|"]
    jd = []
    for f in differ:
        if not f.endswith(".json"):
            continue
        fa, fb = flat(j(V9, f)), flat(j(OUT, f))
        for k in sorted(set(fa) | set(fb)):
            if fa.get(k, "absent") != fb.get(k, "absent"):
                L.append(f"| {f} | {k} | {fmt(fa.get(k, 'absent'))} | {fmt(fb.get(k, 'absent'))} |")
                jd.append(dict(file=f, key=k, v9=fa.get(k), v14=fb.get(k)))
    J["json_leaves_changed"] = jd

    # ------------------------------------------------------------ overburden unchanged
    same = lambda k: all(x[k] == y[k] for x, y in zip(r9, r14))
    ident = {k: same(k) for k in ("z_dem", "z_ceil", "tau", "sigma_tau", "coverage", "ghost_frac", "class")}
    if not all(ident.values()):
        raise RuntimeError(f"overburden columns changed: {ident}")
    roof_same = filecmp.cmp(V9 / "roof_summary.json", OUT / "roof_summary.json", shallow=False)
    stats_same = rs9["stats"] == rs14["stats"] and rs9["terrain"] == rs14["terrain"] and rs9["shielding"] == rs14["shielding"]
    if not (roof_same and stats_same):
        raise RuntimeError("roof_summary.json or the stats/terrain/shielding blocks of review_stats.json changed")
    L += ["", "## 4. Overburden is unchanged", "",
          "The columns z_dem, z_ceil, tau, sigma_tau, coverage, ghost_frac and class of `roof_thickness.csv` are "
          f"identical in v9 and v14 at all {len(r9)} stations, and `roof_summary.json` is byte-identical. "
          f"The class counts are {cnt(a14, 'intact')} intact, {cnt(a14, 'skylight')} skylight and "
          f"{cnt(a14, 'inconsistent')} inconsistent in both runs. The overburden median is {ro14['tau_m']['median']} m "
          f"with a 95% interval of {ro14['tau_m']['median_ci95'][0]} to {ro14['tau_m']['median_ci95'][1]} m "
          f"(independent bootstrap) in both runs, and the `stats`, `terrain` and `shielding` blocks of "
          "`review_stats.json` (block-bootstrap intervals, variance decomposition, reach medians, shielding) are "
          "equal value for value. The cross-section area, the equivalent diameter and the volume are unchanged as well, "
          "because the area comes from the per-bin innermost cluster, which the fix does not touch.", ""]
    J["overburden_unchanged"] = dict(columns_identical=ident, roof_summary_identical=roof_same,
                                     review_stats_blocks_identical=stats_same)

    # ------------------------------------------------------------ entrance
    L += ["## 5. Entrance stations s = 0 to 3 (method not changed)", "",
          "| s (m) | coverage | n returns | span v9 (m) | span v14 (m) | tau (m) | class | in the tau > sigma_tau subset | sigma_req v14 (MPa) |",
          "|---|---|---|---|---|---|---|---|---|"]
    for i in range(4):
        tau = num(r14[i]["tau"]); sp = num(r14[i]["span"])
        L.append(f"| {i} | {m14[i]['coverage']} | {m14[i]['n_pts']} | {r9[i]['span']} | {r14[i]['span']} | {tau:.3f} | "
                 f"{r14[i]['class']} | {'yes' if (r14[i]['class'] == 'intact' and tau > a14['sigma']) else 'no'} | "
                 f"{BETA * RHO * G * sp ** 2 / tau / 1e6:.3f} |")
    full = a14["cov"] >= 1.0
    not_ent = a14["s"] > 3
    sub = (a14["cls"] == "intact") & (a14["tau"] > a14["sigma"])
    lowcov = a14["s"][sub & ~full]
    variants = {"all stations of the subset": None,
                "coverage below 1.0 left out": full,
                "s = 0 to 3 left out": not_ent,
                "both left out": full & not_ent}
    L += ["",
          f"The pipeline's summary statistics already skip the first and last three stations for the morphometry "
          f"(`rows[3:-3]` in run_morphometry.py), but the strength subset does not. "
          f"In the subset, {len(lowcov)} stations have a coverage below 1.0 (s = {runs(lowcov)}; "
          f"coverage from morphometry.csv, minimum {a14['cov'][sub].min():.4f}).", "",
          "| strength statistics (MPa) | n v9 | median v9 | p95 v9 | max v9 | n v14 | median v14 | p95 v14 | max v14 (station) |",
          "|---|---|---|---|---|---|---|---|---|"]
    J["entrance"] = {}
    for name, extra in variants.items():
        x, y = strength(a9, extra), strength(a14, extra)
        L.append(f"| {name} | {x['n']} | {x['median']:.3f} | {x['p95']:.3f} | {x['max']:.3f} | "
                 f"{y['n']} | {y['median']:.3f} | {y['p95']:.3f} | {y['max']:.3f} (s = {y['max_station_s']:.0f}) |")
        J["entrance"][name] = dict(v9=x, v14=y)
    L.append("")

    # ------------------------------------------------------------ modes
    it = a14["cls"] == "intact"
    tau, s = a14["tau"][it], a14["s"][it]
    h, e = np.histogram(tau, bins=16)       # as ax.hist(tau[it], bins=16) in the figure
    idx = np.clip(np.searchsorted(e, tau, side="right") - 1, 0, 15)
    peaks = [i for i in range(16) if (i == 0 or h[i] > h[i - 1]) and (i == 15 or h[i] >= h[i + 1])
             and not (i == 0 and h[0] < h[1])]
    L += ["## 6. Modes of the overburden histogram", "",
          f"Histogram of tau over the {it.sum()} intact stations with 16 equal bins between the minimum "
          f"({tau.min():.2f} m) and the maximum ({tau.max():.2f} m), which is what `ax.hist(tau[it], bins=16)` "
          "draws. Overburden is unchanged by the fix, so the table holds for v9 and v14.", "",
          "| bin | tau range (m) | stations | local maximum | s of the stations (m) |", "|---|---|---|---|---|"]
    bins = []
    for i in range(16):
        ss = s[idx == i]
        L.append(f"| {i + 1} | {e[i]:.2f} to {e[i + 1]:.2f} | {h[i]} | {'peak' if i in peaks else ''} | {runs(ss)} |")
        bins.append(dict(lo=float(e[i]), hi=float(e[i + 1]), n=int(h[i]), peak=i in peaks, s=runs(ss)))
    # modes = groups of bins split at the minimum bin between consecutive peaks
    cuts = [0]
    for a, b in zip(peaks[:-1], peaks[1:]):
        cuts.append(a + 1 + int(np.argmin(h[a + 1:b])))      # the trough bin opens the next group
    cuts.append(16)
    L += ["", f"The histogram has {len(peaks)} local maxima. Grouping the bins at the lowest bin between "
          "neighbouring maxima (the lowest bin is counted with the group above it):", "",
          "| mode | peak bin (m) | stations in the peak bin | tau range of the group (m) | stations in the group | s of the stations (m) | median s (m) |",
          "|---|---|---|---|---|---|---|"]
    modes = []
    for k, p in enumerate(peaks):
        g = (idx >= cuts[k]) & (idx < cuts[k + 1])
        L.append(f"| {k + 1} | {e[p]:.2f} to {e[p + 1]:.2f} | {h[p]} | {e[cuts[k]]:.2f} to {e[cuts[k + 1]]:.2f} | "
                 f"{int(g.sum())} | {runs(s[g])} | {np.median(s[g]):.0f} |")
        modes.append(dict(peak=[float(e[p]), float(e[p + 1])], n_peak=int(h[p]),
                          range=[float(e[cuts[k]]), float(e[cuts[k + 1]])], n=int(g.sum()),
                          s=runs(s[g]), s_median=float(np.median(s[g]))))
    sky = runs(a14["s"][a14["cls"] == "skylight"]); inc = runs(a14["s"][a14["cls"] == "inconsistent"])
    L += ["", f"For orientation, the skylight stations are s = {sky} and the inconsistent stations are s = {inc}.", ""]
    J["tau_histogram"] = dict(bins=bins, modes=modes)

    # ------------------------------------------------------------ gap sensitivity
    sens = os.environ.get("SENS_DIRS", "")
    if sens:
        dirs = {0.0: V9, float(gap): OUT}
        for item in sens.split(","):
            g, d = item.split("=", 1)
            dirs[float(g)] = Path(d)
        base = {float(x["s"]): num(x["width"]) for x in m14}
        L += ["## 7. Sensitivity to the gap threshold", "",
              "Each column is a full rerun of the same stages (`run_v14_span_fix.sh`) on a scratch copy of v9 "
              f"with another MORPHO_SPAN_GAP; gap 0 is v9 itself and {gap:g} m is this folder.", ""]
        keys = sorted(dirs)
        hdr = "| quantity | " + " | ".join("v9 (no rule)" if g == 0 else f"{g:g} m" for g in keys) + " |"
        L += [hdr, "|" + "---|" * (len(keys) + 1)]
        S = {}
        for g in keys:
            d = dirs[g]
            got = json.loads((d / "morphometry_summary.json").read_text()).get("span_gap_m", 0.0)
            if float(got) != g:
                raise RuntimeError(f"{d}: span_gap_m is {got}, expected {g}")
            rs = j(d, "review_stats.json")["envelope"]["sigma_req_MPa"]
            wc = j(d, "survey1970.json")["width_comparison"]["ratio_1970_over_lidar"]
            mo = j(d, "morphometry_summary.json")
            mm = {float(x["s"]): num(x["width"]) for x in table(d / "morphometry.csv")}
            dif = sorted(k for k in mm if abs(mm[k] - base[k]) > 0.05)
            S[g] = {"strength n": rs["n"], "strength median (MPa)": round(rs["median"], 3),
                    "strength p95 (MPa)": round(rs["p95"], 3), "strength max (MPa)": round(rs["max"], 3),
                    "relaxed-screen max (MPa)": round(rs["sensitivity_tau_gt_0p5"]["max"], 3),
                    "1970/lidar ratio median": round(wc["median"], 3), "1970/lidar ratio p10": round(wc["p10"], 3),
                    "1970/lidar ratio p90": round(wc["p90"], 3),
                    "width median (m)": mo["width_m"]["median"], "width max (m)": mo["width_m"]["max"],
                    "eta median": mo["eta"]["median"],
                    "width at s=160 (m)": round(mm[160.0], 2), "width at s=161 (m)": round(mm[161.0], 2),
                    "width at s=162 (m)": round(mm[162.0], 2), "width at s=177 (m)": round(mm[177.0], 2),
                    f"stations whose width differs from the {gap:g} m run by more than 0.05 m":
                        (runs(dif) if dif else "none")}
        for q in next(iter(S.values())):
            L.append(f"| {q} | " + " | ".join(str(S[g][q]) for g in keys) + " |")
        L.append("")
        (OUT / "span_gap_sensitivity.json").write_text(json.dumps({f"{g:g}": S[g] for g in keys}, indent=2))
        J["gap_sensitivity"] = {f"{g:g}": S[g] for g in keys}

    (OUT / "regression_vs_v9.md").write_text("\n".join(L) + "\n")
    (OUT / "regression_vs_v9.json").write_text(json.dumps(J, indent=2, default=float))
    print("\n".join(L))


if __name__ == "__main__":
    main()
