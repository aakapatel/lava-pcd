# Regression: analysis_out_v14 against analysis_out_v9

Written by analysis/regression_v14_vs_v9.py. analysis_out_v14 is a copy of the frozen v9 run in which width, height and eta of every station are measured on the main passage (MORPHO_SPAN_GAP = 1.5 m) and the stages that read span or width are rerun. Every number below is read from the two folders.

## 1. Files

Files whose bytes differ from v9: `basis_comparison.json`, `fig_roof_profile.png`, `morphometry.csv`, `morphometry_summary.json`, `paper_numbers.json`, `review_stats.json`, `road_strength.json`, `roof_thickness.csv`, `screen_sensitivity.json`, `survey1970.json`, `survey1970_widths.csv`.

Files only in this folder: `README_v14.md`, `diag_sections_s161_s177.png`, `diag_span_width_profiles.png`, `regression_vs_v9.json`, `regression_vs_v9.md`, `run_v14.log`, `span_gap_sensitivity.json`, `span_main_passage.csv`.

Every v9 file is present here; all other files are byte-identical to v9.

## 2. Stations

Columns that changed, with the number of stations: `morphometry.csv` width (50), height (39), eta (45); `roof_thickness.csv` span (19); `survey1970_widths.csv` width_lidar_m (50), ratio_1970_over_lidar (30). Every other column of the three per-station files is identical at all 302 stations (the script raises otherwise), which includes x, y, z_dem, z_ceil, tau, sigma_tau, coverage, ghost_frac, class, area, d_eq, z_floor and n_pts.

The rule removes returns at 50 stations and changes a written value at 50. `removed` is the number of returns outside the main-passage run, out of `n` in the section slab. sigma_req = 0.5 x 2600 x 9.81 x span^2 / tau in MPa, shown for intact stations.

| s (m) | class | tau (m) | removed / n | width v9 -> v14 (m) | span in roof csv v9 -> v14 (m) | height v9 -> v14 (m) | eta v9 -> v14 | 1970/lidar ratio v9 -> v14 | sigma_req v9 -> v14 (MPa) |
|---|---|---|---|---|---|---|---|---|---|
| 23 | intact | 1.78 | 1 / 16371 | 14.01 -> 14.01 | 14.01 -> 14.01 | 7.69 -> 7.69 | 1.96 -> 1.96 | 0.95 -> 0.95 | 1.41 -> 1.41 |
| 28 | intact | 1.48 | 1 / 16817 | 14.53 -> 14.53 | 14.53 -> 14.53 | 7.19 -> 7.19 | 1.83 -> 1.83 | 0.81 -> 0.81 | 1.82 -> 1.82 |
| 60 | inconsistent | -0.03 | 1 / 14800 | 11.61 -> 11.61 | 11.61 -> 11.61 | 9.74 -> 9.74 | 1.25 -> 1.25 | 0.79 -> 0.79 | n/a |
| 61 | intact | 0.26 | 1 / 13673 | 11.44 -> 11.44 | 11.44 -> 11.44 | 9.38 -> 9.38 | 1.39 -> 1.39 | 0.79 -> 0.79 | 6.44 -> 6.44 |
| 77 | intact | 1.23 | 1 / 11378 | 12.22 -> 12.22 | 12.22 -> 12.22 | 7.14 -> 7.14 | 1.86 -> 1.86 | 0.90 -> 0.90 | 1.55 -> 1.55 |
| 89 | skylight | 0.27 | 1 / 17837 | 17.25 -> 17.25 | 17.25 -> 17.25 | 7.76 -> 7.76 | 2.35 -> 2.35 | 0.77 -> 0.77 | n/a |
| 92 | skylight | 0.18 | 23 / 12533 | 15.68 -> 15.66 | 15.68 -> 15.66 | 7.13 -> 7.13 | 2.53 -> 2.52 | 0.85 -> 0.85 | n/a |
| 93 | skylight | 0.49 | 18 / 11722 | 16.04 -> 16.01 | 16.04 -> 16.01 | 6.88 -> 6.88 | 2.57 -> 2.56 | not usable | n/a |
| 94 | skylight | 0.72 | 7 / 11899 | 14.68 -> 14.67 | 14.68 -> 14.67 | 6.54 -> 6.52 | 2.49 -> 2.49 | not usable | n/a |
| 95 | skylight | 1.11 | 1 / 10800 | 14.47 -> 14.47 | 14.47 -> 14.47 | 6.21 -> 6.20 | 2.69 -> 2.69 | 0.88 -> 0.88 | n/a |
| 110 | intact | 3.33 | 1 / 11600 | 11.55 -> 11.55 | 11.55 -> 11.55 | 7.47 -> 7.47 | 1.71 -> 1.72 | not usable | 0.51 -> 0.51 |
| 111 | intact | 3.47 | 1 / 11585 | 11.44 -> 11.43 | 11.44 -> 11.43 | 7.32 -> 7.31 | 1.74 -> 1.74 | not usable | 0.48 -> 0.48 |
| 115 | intact | 4.31 | 1 / 13337 | 10.99 -> 10.99 | 10.99 -> 10.99 | 7.33 -> 7.33 | 1.59 -> 1.59 | 1.08 -> 1.08 | 0.36 -> 0.36 |
| 116 | intact | 4.07 | 1 / 13318 | 11.02 -> 11.02 | 11.02 -> 11.02 | 7.47 -> 7.47 | 1.53 -> 1.53 | 1.01 -> 1.01 | 0.38 -> 0.38 |
| 118 | intact | 8.34 | 1 / 16325 | 11.23 -> 11.23 | 11.23 -> 11.23 | 7.91 -> 7.90 | 1.38 -> 1.39 | 0.86 -> 0.86 | 0.19 -> 0.19 |
| 119 | intact | 8.71 | 1 / 14935 | 11.06 -> 11.06 | 11.06 -> 11.06 | 8.02 -> 8.02 | 1.47 -> 1.47 | 0.88 -> 0.88 | 0.18 -> 0.18 |
| 147 | intact | 5.78 | 1 / 11916 | 10.67 -> 10.67 | 10.67 -> 10.67 | 8.98 -> 8.98 | 1.36 -> 1.36 | not usable | 0.25 -> 0.25 |
| 148 | intact | 5.94 | 1 / 12649 | 10.58 -> 10.58 | 10.58 -> 10.58 | 8.80 -> 8.80 | 1.29 -> 1.29 | not usable | 0.24 -> 0.24 |
| 153 | intact | 6.26 | 1 / 12020 | 8.82 -> 8.82 | 8.82 -> 8.82 | 7.74 -> 7.74 | 1.43 -> 1.43 | not usable | 0.16 -> 0.16 |
| 154 | intact | 6.43 | 1 / 11304 | 8.89 -> 8.89 | 8.89 -> 8.89 | 7.53 -> 7.53 | 1.48 -> 1.48 | not usable | 0.16 -> 0.16 |
| 159 | intact | 5.84 | 21 / 14693 | 18.22 -> 17.89 | 18.22 -> 17.89 | 8.59 -> 8.59 | 1.92 -> 1.90 | not usable | 0.73 -> 0.70 |
| 160 | intact | 5.88 | 158 / 16330 | 19.65 -> 16.02 | 19.65 -> 16.02 | 8.86 -> 8.87 | 1.99 -> 1.86 | not usable | 0.84 -> 0.56 |
| 161 | intact | 5.84 | 386 / 18428 | 26.56 -> 14.07 | 26.56 -> 14.07 | 8.46 -> 8.46 | 2.03 -> 1.72 | not usable | 1.54 -> 0.43 |
| 162 | intact | 5.79 | 398 / 16100 | 23.75 -> 10.86 | 23.75 -> 10.86 | 8.18 -> 8.18 | 1.84 -> 1.44 | not usable | 1.24 -> 0.26 |
| 163 | intact | 5.56 | 76 / 13415 | 10.30 -> 10.14 | 10.30 -> 10.14 | 7.88 -> 7.88 | 1.46 -> 1.36 | not usable | 0.24 -> 0.24 |
| 174 | intact | 6.39 | 6 / 13498 | 10.67 -> 10.67 | 10.67 -> 10.67 | 7.17 -> 7.17 | 1.47 -> 1.45 | 0.89 -> 0.89 | 0.23 -> 0.23 |
| 175 | intact | 6.51 | 157 / 13586 | 30.49 -> 10.22 | 30.49 -> 10.22 | 7.64 -> 7.64 | 1.83 -> 1.40 | 0.31 -> 0.93 | 1.82 -> 0.20 |
| 176 | intact | 6.80 | 295 / 14970 | 31.31 -> 9.55 | 31.31 -> 9.55 | 7.81 -> 7.82 | 2.00 -> 1.32 | 0.30 -> 1.00 | 1.84 -> 0.17 |
| 177 | intact | 7.06 | 330 / 15486 | 31.42 -> 9.05 | 31.42 -> 9.05 | 7.88 -> 7.88 | 2.00 -> 1.30 | 0.28 -> 0.96 | 1.78 -> 0.15 |
| 178 | intact | 7.31 | 316 / 12995 | 31.60 -> 8.99 | 31.60 -> 8.99 | 7.80 -> 7.80 | 1.97 -> 1.25 | 0.28 -> 0.97 | 1.74 -> 0.14 |
| 179 | intact | 6.07 | 287 / 12181 | 31.20 -> 8.22 | 31.20 -> 8.22 | 7.92 -> 7.92 | 1.90 -> 1.14 | 0.28 -> 1.06 | 2.05 -> 0.14 |
| 180 | intact | 7.06 | 120 / 11759 | 29.55 -> 8.38 | 29.55 -> 8.38 | 8.17 -> 8.17 | 1.58 -> 1.20 | 0.29 -> 1.04 | 1.58 -> 0.13 |
| 181 | intact | 7.70 | 6 / 10989 | 8.20 -> 8.20 | 8.20 -> 8.20 | 8.14 -> 8.14 | 1.19 -> 1.17 | 0.99 -> 0.99 | 0.11 -> 0.11 |
| 198 | intact | 9.49 | 1 / 10750 | 8.09 -> 8.09 | 8.09 -> 8.09 | 9.02 -> 9.02 | 1.06 -> 1.06 | 0.58 -> 0.58 | 0.09 -> 0.09 |
| 199 | intact | 8.60 | 1 / 12239 | 8.38 -> 8.38 | 8.38 -> 8.38 | 9.30 -> 9.30 | 1.15 -> 1.15 | 0.53 -> 0.53 | 0.10 -> 0.10 |
| 201 | intact | 8.96 | 1 / 14378 | 8.63 -> 8.63 | 8.63 -> 8.63 | 10.54 -> 10.54 | 1.42 -> 1.42 | 0.52 -> 0.52 | 0.11 -> 0.11 |
| 204 | intact | 8.31 | 1 / 13504 | 8.42 -> 8.42 | 8.42 -> 8.42 | 9.85 -> 9.85 | 1.45 -> 1.45 | 0.50 -> 0.50 | 0.11 -> 0.11 |
| 220 | intact | 6.28 | 24 / 19783 | 12.29 -> 12.28 | 12.29 -> 12.28 | 7.41 -> 7.41 | 1.87 -> 1.86 | not usable | 0.31 -> 0.31 |
| 221 | intact | 5.84 | 51 / 19696 | 12.58 -> 12.54 | 12.58 -> 12.54 | 7.63 -> 7.62 | 1.97 -> 1.96 | 0.86 -> 0.86 | 0.35 -> 0.34 |
| 222 | intact | 5.79 | 64 / 18207 | 12.48 -> 12.44 | 12.48 -> 12.44 | 7.72 -> 7.72 | 2.20 -> 2.18 | 0.87 -> 0.87 | 0.34 -> 0.34 |
| 225 | intact | 6.02 | 26 / 18028 | 11.88 -> 11.87 | 11.88 -> 11.87 | 7.39 -> 7.39 | 2.11 -> 2.11 | 1.03 -> 1.03 | 0.30 -> 0.30 |
| 226 | intact | 6.36 | 5 / 17824 | 11.90 -> 11.90 | 11.90 -> 11.90 | 7.13 -> 7.13 | 1.96 -> 1.96 | 1.03 -> 1.03 | 0.28 -> 0.28 |
| 261 | intact | 12.91 | 1 / 27307 | 9.48 -> 9.48 | 9.48 -> 9.48 | 10.10 -> 10.10 | 1.20 -> 1.20 | 0.69 -> 0.69 | 0.09 -> 0.09 |
| 262 | intact | 12.81 | 1 / 23293 | 9.39 -> 9.39 | 9.39 -> 9.39 | 10.19 -> 10.19 | 1.12 -> 1.12 | 0.66 -> 0.66 | 0.09 -> 0.09 |
| 268 | intact | 11.16 | 1 / 28504 | 9.44 -> 9.44 | 9.44 -> 9.44 | 10.92 -> 10.92 | 1.14 -> 1.14 | not usable | 0.10 -> 0.10 |
| 269 | intact | 11.14 | 1 / 25013 | 9.60 -> 9.60 | 9.60 -> 9.60 | 10.76 -> 10.76 | 1.11 -> 1.11 | not usable | 0.11 -> 0.11 |
| 273 | intact | 11.85 | 1 / 26568 | 10.06 -> 10.06 | 10.06 -> 10.06 | 9.89 -> 9.89 | 1.20 -> 1.20 | not usable | 0.11 -> 0.11 |
| 283 | intact | 13.80 | 1 / 12266 | 6.84 -> 6.84 | 6.84 -> 6.84 | 8.87 -> 8.87 | 1.36 -> 1.36 | not usable | 0.04 -> 0.04 |
| 284 | intact | 13.38 | 1 / 10733 | 6.07 -> 6.07 | 6.07 -> 6.07 | 9.20 -> 9.20 | 1.50 -> 1.50 | not usable | 0.04 -> 0.04 |
| 285 | intact | 13.28 | 1 / 10030 | 6.08 -> 6.08 | 6.08 -> 6.08 | 9.19 -> 9.19 | 1.46 -> 1.46 | not usable | 0.04 -> 0.04 |

Width changes by more than 0.5 m at 9 stations (s = 160 to 162, 175 to 180). At the other 41 changed stations (s = 23, 28, 60 to 61, 77, 89, 92 to 95, 110 to 111, 115 to 116, 118 to 119, 147 to 148, 153 to 154, 159, 163, 174, 181, 198 to 199, 201, 204, 220 to 222, 225 to 226, 261 to 262, 268 to 269, 273, 283 to 285) the largest width change is 0.32 m (s = 159): there the rule drops either a handful of stray returns beyond the wall or the thin outer end of a side-branch floor, and the 1st to 99th percentile window had already rejected most of them. The largest height change at any station is 0.02 m.

## 3. Numbers in the paper

| quantity | v9 | v14 | moved | source |
|---|---|---|---|---|
| Strength subset, intact stations with tau > sigma_tau (count) | 248 | 248 | no | review_stats envelope.sigma_req_MPa.n |
| Required tensile strength, median (MPa) | 0.2142 | 0.2051 | YES | review_stats ...median |
| Required tensile strength, 90th percentile (MPa) | 0.7722 | 0.5758 | YES | review_stats ...p90 |
| Required tensile strength, 95th percentile (MPa) | 1.565 | 0.929 | YES | review_stats ...p95 |
| Required tensile strength, maximum (MPa) | 2.046 | 1.967 | YES | review_stats ...max |
| Station holding the maximum, s (m) | 179 | 82 | YES | recomputed here from roof_thickness.csv |
| Second largest (drop-one) (MPa) | 1.967 | 1.914 | YES | review_stats ...drop_one |
| Relaxed screen tau > 0.5 m (count) | 270 | 270 | no | review_stats ...sensitivity_tau_gt_0p5.n |
| Relaxed screen, maximum (MPa) | 3.704 | 3.704 | no | review_stats ...sensitivity_tau_gt_0p5.max |
| Relaxed screen, 95th percentile (MPa) | 1.836 | 1.826 | YES | screen_sensitivity |
| Relaxed screen, median (MPa) | 0.2294 | 0.2215 | YES | screen_sensitivity |
| No screen, maximum (MPa) | 45.27 | 45.27 | no | screen_sensitivity |
| tau / span, minimum | 0.00344 | 0.00344 | no | review_stats envelope.tau_over_L |
| tau / span, 5th percentile | 0.08841 | 0.08841 | no | review_stats |
| tau / span, 25th percentile | 0.297 | 0.3127 | YES | review_stats |
| tau / span, median | 0.5451 | 0.5557 | YES | review_stats |
| 1970 / lidar width ratio, median | 0.8647 | 0.8777 | YES | survey1970 width_comparison |
| 1970 / lidar width ratio, 10th percentile | 0.55 | 0.6384 | YES | survey1970 |
| 1970 / lidar width ratio, 90th percentile | 1.033 | 1.038 | YES | survey1970 |
| 1970 / lidar width ratio, minimum | 0.2757 | 0.4 | YES | survey1970 |
| 1970 / lidar width ratio, mean | 0.836 | 0.8565 | YES | survey1970 |
| 1970 comparison stations (count) | 206 | 206 | no | survey1970 |
| Lidar width over those stations, median (m) | 10.68 | 10.51 | YES | survey1970 |
| Lidar width over those stations, p10 (m) | 8.4 | 8.329 | YES | survey1970 |
| Lidar width over those stations, p90 (m) | 15.12 | 13.84 | YES | survey1970 |
| Lidar width over those stations, maximum (m) | 31.6 | 17.25 | YES | survey1970 |
| Width, minimum (m) | 6.07 | 6.07 | no | morphometry_summary width_m |
| Width, median (m) | 10.53 | 10.48 | YES | morphometry_summary |
| Width, maximum (m) | 31.6 | 17.89 | YES | morphometry_summary |
| Height, minimum (m) | 3.53 | 3.53 | no | morphometry_summary height_m |
| Height, median (m) | 8.09 | 8.09 | no | morphometry_summary |
| Height, maximum (m) | 11.41 | 11.41 | no | morphometry_summary |
| Aspect ratio eta, median | 1.53 | 1.5 | YES | morphometry_summary eta |
| Aspect ratio eta, lower quartile | 1.31 | 1.29 | YES | morphometry_summary |
| Aspect ratio eta, upper quartile | 1.84 | 1.81 | YES | morphometry_summary |
| Area, median (m2) | 48 | 48 | no | morphometry_summary area_m2 |
| Area, quartiles (m2) | 36, 59.2 | 36, 59.2 | no | morphometry_summary |
| Area, p5 to p95 (m2) | 13.4, 75.8 | 13.4, 75.8 | no | morphometry_summary |
| Area, minimum and maximum (m2) | 5.1, 81.4 | 5.1, 81.4 | no | morphometry_summary |
| Narrowest flown section (m) | 6.07 | 6.07 | no | planetary_summary |
| Road reach, median strength demand (MPa) | 0.04921 | 0.04921 | no | road_strength |
| Road reach, maximum strength demand (MPa) | 0.07389 | 0.07389 | no | road_strength |
| Share of all stations below the road-reach median | 0.04839 | 0.04839 | no | road_strength |
| Intact stations (count) | 276 | 276 | no | roof_thickness.csv class |
| Skylight stations (count) | 22 | 22 | no | roof_thickness.csv class |
| Inconsistent stations (count) | 4 | 4 | no | roof_thickness.csv class |
| Overburden, median (m) | 6.02 | 6.02 | no | roof_summary tau_m |
| Overburden, quartiles (m) | 3.24, 9 | 3.24, 9 | no | roof_summary |
| Overburden, minimum and maximum (m) | 0.04, 14.14 | 0.04, 14.14 | no | roof_summary |
| Overburden median, 95% interval, independent bootstrap (m) | 5.73, 6.39 | 5.73, 6.39 | no | roof_summary |
| Overburden median, 95% interval, 30 m block bootstrap (m) | 3.14, 8.651 | 3.14, 8.651 | no | review_stats stats.ci_block |
| sigma_tau (m) | 1.48 | 1.48 | no | roof_summary |

Every leaf of the JSON files that differs (complete list):

| file | key | v9 | v14 |
|---|---|---|---|
| basis_comparison.json | morphometry.width_median.1 | 10.53 | 10.48 |
| morphometry_summary.json | eta.median | 1.53 | 1.5 |
| morphometry_summary.json | eta.q25 | 1.31 | 1.29 |
| morphometry_summary.json | eta.q75 | 1.84 | 1.81 |
| morphometry_summary.json | span_gap_m | absent | 1.5 |
| morphometry_summary.json | width_m.max | 31.6 | 17.89 |
| morphometry_summary.json | width_m.median | 10.53 | 10.48 |
| paper_numbers.json | envelope.kappa_sensitivity.median | 0.5451 | 0.5557 |
| paper_numbers.json | envelope.sigma_req_MPa.drop_one | 1.967 | 1.914 |
| paper_numbers.json | envelope.sigma_req_MPa.max | 2.046 | 1.967 |
| paper_numbers.json | envelope.sigma_req_MPa.median | 0.2142 | 0.2051 |
| paper_numbers.json | envelope.sigma_req_MPa.p90 | 0.7722 | 0.5758 |
| paper_numbers.json | envelope.sigma_req_MPa.p95 | 1.565 | 0.929 |
| paper_numbers.json | envelope.tau_over_L.median | 0.5451 | 0.5557 |
| paper_numbers.json | envelope.tau_over_L.p25 | 0.297 | 0.3127 |
| paper_numbers.json | eta.median | 1.53 | 1.5 |
| paper_numbers.json | eta.q25 | 1.31 | 1.29 |
| paper_numbers.json | eta.q75 | 1.84 | 1.81 |
| paper_numbers.json | width.max | 31.6 | 17.89 |
| paper_numbers.json | width.median | 10.53 | 10.48 |
| review_stats.json | envelope.kappa_sensitivity.median | 0.5451 | 0.5557 |
| review_stats.json | envelope.sigma_req_MPa.drop_one | 1.967 | 1.914 |
| review_stats.json | envelope.sigma_req_MPa.max | 2.046 | 1.967 |
| review_stats.json | envelope.sigma_req_MPa.median | 0.2142 | 0.2051 |
| review_stats.json | envelope.sigma_req_MPa.p90 | 0.7722 | 0.5758 |
| review_stats.json | envelope.sigma_req_MPa.p95 | 1.565 | 0.929 |
| review_stats.json | envelope.tau_over_L.median | 0.5451 | 0.5557 |
| review_stats.json | envelope.tau_over_L.p25 | 0.297 | 0.3127 |
| road_strength.json | median_all_MPa | 0.2143 | 0.2051 |
| road_strength.json | min_road_reach_MPa | 0.03517 | 0.03517 |
| road_strength.json | p95_all_MPa | 1.565 | 0.9294 |
| road_strength.json | width_road_reach_m.0 | 6.074 | 6.074 |
| screen_sensitivity.json | strength_demand_MPa.no_screen.median | 0.2382 | 0.2272 |
| screen_sensitivity.json | strength_demand_MPa.no_screen.p95 | 2.046 | 1.987 |
| screen_sensitivity.json | strength_demand_MPa.tau_gt_0p5.median | 0.2294 | 0.2215 |
| screen_sensitivity.json | strength_demand_MPa.tau_gt_0p5.p95 | 1.836 | 1.826 |
| screen_sensitivity.json | strength_demand_MPa.tau_gt_sigma_tau.max | 2.046 | 1.967 |
| screen_sensitivity.json | strength_demand_MPa.tau_gt_sigma_tau.median | 0.2142 | 0.2051 |
| screen_sensitivity.json | strength_demand_MPa.tau_gt_sigma_tau.p95 | 1.565 | 0.929 |
| survey1970.json | width_comparison.ratio_1970_over_lidar.mean | 0.836 | 0.8565 |
| survey1970.json | width_comparison.ratio_1970_over_lidar.median | 0.8647 | 0.8777 |
| survey1970.json | width_comparison.ratio_1970_over_lidar.min | 0.2757 | 0.4 |
| survey1970.json | width_comparison.ratio_1970_over_lidar.p10 | 0.55 | 0.6384 |
| survey1970.json | width_comparison.ratio_1970_over_lidar.p90 | 1.033 | 1.038 |
| survey1970.json | width_comparison.width_lidar_m.max | 31.6 | 17.25 |
| survey1970.json | width_comparison.width_lidar_m.mean | 11.54 | 10.91 |
| survey1970.json | width_comparison.width_lidar_m.median | 10.68 | 10.51 |
| survey1970.json | width_comparison.width_lidar_m.p10 | 8.4 | 8.329 |
| survey1970.json | width_comparison.width_lidar_m.p90 | 15.12 | 13.84 |

## 4. Overburden is unchanged

The columns z_dem, z_ceil, tau, sigma_tau, coverage, ghost_frac and class of `roof_thickness.csv` are identical in v9 and v14 at all 302 stations, and `roof_summary.json` is byte-identical. The class counts are 276 intact, 22 skylight and 4 inconsistent in both runs. The overburden median is 6.02 m with a 95% interval of 5.73 to 6.39 m (independent bootstrap) in both runs, and the `stats`, `terrain` and `shielding` blocks of `review_stats.json` (block-bootstrap intervals, variance decomposition, reach medians, shielding) are equal value for value. The cross-section area, the equivalent diameter and the volume are unchanged as well, because the area comes from the per-bin innermost cluster, which the fix does not touch.

## 5. Entrance stations s = 0 to 3 (method not changed)

| s (m) | coverage | n returns | span v9 (m) | span v14 (m) | tau (m) | class | in the tau > sigma_tau subset | sigma_req v14 (MPa) |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.9444 | 626 | 1.60 | 1.60 | 1.843 | intact | yes | 0.018 |
| 1 | 1.0000 | 2420 | 3.71 | 3.71 | 2.087 | intact | yes | 0.084 |
| 2 | 1.0000 | 4889 | 4.94 | 4.94 | 1.514 | intact | yes | 0.206 |
| 3 | 1.0000 | 5207 | 6.13 | 6.13 | 1.862 | intact | yes | 0.257 |

The pipeline's summary statistics already skip the first and last three stations for the morphometry (`rows[3:-3]` in run_morphometry.py), but the strength subset does not. In the subset, 25 stations have a coverage below 1.0 (s = 0, 8 to 9, 78, 101, 109, 111, 170, 197 to 198, 274, 288 to 301; coverage from morphometry.csv, minimum 0.8194).

| strength statistics (MPa) | n v9 | median v9 | p95 v9 | max v9 | n v14 | median v14 | p95 v14 | max v14 (station) |
|---|---|---|---|---|---|---|---|---|
| all stations of the subset | 248 | 0.214 | 1.565 | 2.046 | 248 | 0.205 | 0.929 | 1.967 (s = 82) |
| coverage below 1.0 left out | 223 | 0.227 | 1.632 | 2.046 | 223 | 0.215 | 0.939 | 1.967 (s = 82) |
| s = 0 to 3 left out | 244 | 0.215 | 1.572 | 2.046 | 244 | 0.206 | 0.937 | 1.967 (s = 82) |
| both left out | 220 | 0.227 | 1.639 | 2.046 | 220 | 0.216 | 0.944 | 1.967 (s = 82) |

## 6. Modes of the overburden histogram

Histogram of tau over the 276 intact stations with 16 equal bins between the minimum (0.04 m) and the maximum (14.14 m), which is what `ax.hist(tau[it], bins=16)` draws. Overburden is unchanged by the fix, so the table holds for v9 and v14.

| bin | tau range (m) | stations | local maximum | s of the stations (m) |
|---|---|---|---|---|
| 1 | 0.04 to 0.92 | 9 |  | 37, 44 to 45, 50 to 53, 61, 100 |
| 2 | 0.92 to 1.80 | 30 | peak | 2, 23 to 28, 38 to 43, 46 to 49, 62, 69 to 70, 76 to 82, 86 to 88 |
| 3 | 1.80 to 2.69 | 21 |  | 0 to 1, 3 to 5, 21 to 22, 63 to 68, 71 to 75, 83 to 85 |
| 4 | 2.69 to 3.57 | 15 |  | 6, 20, 101 to 112, 114 |
| 5 | 3.57 to 4.45 | 8 |  | 7, 18 to 19, 113, 115 to 116, 121, 126 |
| 6 | 4.45 to 5.33 | 25 |  | 11 to 13, 120, 122 to 125, 127 to 138, 142 to 143, 169 to 171 |
| 7 | 5.33 to 6.21 | 34 | peak | 9, 14 to 17, 139 to 141, 144 to 149, 156 to 168, 172, 179, 221 to 225 |
| 8 | 6.21 to 7.09 | 21 |  | 8, 150 to 155, 173 to 177, 180, 216 to 220, 226 to 228 |
| 9 | 7.09 to 7.97 | 17 |  | 178, 181 to 182, 188 to 189, 206 to 209, 212, 215, 229 to 234 |
| 10 | 7.97 to 8.85 | 23 | peak | 10, 117 to 119, 183 to 185, 190 to 191, 194 to 196, 199, 202 to 205, 210 to 211, 213 to 214, 235 to 236 |
| 11 | 8.85 to 9.73 | 8 |  | 186 to 187, 197 to 198, 200 to 201, 237 to 238 |
| 12 | 9.73 to 10.62 | 4 |  | 192 to 193, 239 to 240 |
| 13 | 10.62 to 11.50 | 11 |  | 241 to 242, 245 to 247, 265 to 270 |
| 14 | 11.50 to 12.38 | 12 |  | 243 to 244, 248 to 250, 271 to 277 |
| 15 | 12.38 to 13.26 | 23 | peak | 251 to 264, 278, 291 to 293, 295, 298 to 301 |
| 16 | 13.26 to 14.14 | 15 |  | 279 to 290, 294, 296 to 297 |

The histogram has 4 local maxima. Grouping the bins at the lowest bin between neighbouring maxima (the lowest bin is counted with the group above it):

| mode | peak bin (m) | stations in the peak bin | tau range of the group (m) | stations in the group | s of the stations (m) | median s (m) |
|---|---|---|---|---|---|---|
| 1 | 0.92 to 1.80 | 30 | 0.04 to 3.57 | 75 | 0 to 6, 20 to 28, 37 to 53, 61 to 88, 100 to 112, 114 | 65 |
| 2 | 5.33 to 6.21 | 34 | 3.57 to 7.09 | 88 | 7 to 9, 11 to 19, 113, 115 to 116, 120 to 177, 179 to 180, 216 to 228 | 148 |
| 3 | 7.97 to 8.85 | 23 | 7.09 to 9.73 | 48 | 10, 117 to 119, 178, 181 to 191, 194 to 215, 229 to 238 | 202 |
| 4 | 12.38 to 13.26 | 23 | 9.73 to 14.14 | 65 | 192 to 193, 239 to 301 | 269 |

For orientation, the skylight stations are s = 29 to 36, 54 to 56, 89 to 99 and the inconsistent stations are s = 57 to 60.

## 7. Sensitivity to the gap threshold

Each column is a full rerun of the same stages (`run_v14_span_fix.sh`) on a scratch copy of v9 with another MORPHO_SPAN_GAP; gap 0 is v9 itself and 1.5 m is this folder.

| quantity | v9 (no rule) | 1 m | 1.5 m | 2 m | 3 m | 4 m |
|---|---|---|---|---|---|---|
| strength n | 248 | 248 | 248 | 248 | 248 | 248 |
| strength median (MPa) | 0.214 | 0.205 | 0.205 | 0.205 | 0.205 | 0.205 |
| strength p95 (MPa) | 1.565 | 0.929 | 0.929 | 0.929 | 0.965 | 0.965 |
| strength max (MPa) | 2.046 | 1.967 | 1.967 | 1.967 | 1.967 | 1.967 |
| relaxed-screen max (MPa) | 3.704 | 3.704 | 3.704 | 3.704 | 3.704 | 3.704 |
| 1970/lidar ratio median | 0.865 | 0.878 | 0.878 | 0.878 | 0.878 | 0.878 |
| 1970/lidar ratio p10 | 0.55 | 0.638 | 0.638 | 0.638 | 0.638 | 0.638 |
| 1970/lidar ratio p90 | 1.033 | 1.038 | 1.038 | 1.038 | 1.038 | 1.038 |
| width median (m) | 10.53 | 10.48 | 10.48 | 10.48 | 10.48 | 10.48 |
| width max (m) | 31.6 | 17.89 | 17.89 | 17.89 | 26.56 | 26.56 |
| eta median | 1.53 | 1.5 | 1.5 | 1.5 | 1.5 | 1.5 |
| width at s=160 (m) | 19.65 | 15.53 | 16.02 | 16.02 | 16.02 | 19.65 |
| width at s=161 (m) | 26.56 | 14.07 | 14.07 | 14.07 | 26.56 | 26.56 |
| width at s=162 (m) | 23.75 | 10.86 | 10.86 | 10.86 | 10.86 | 10.86 |
| width at s=177 (m) | 31.42 | 9.05 | 9.05 | 9.05 | 9.05 | 9.05 |
| stations whose width differs from the 1.5 m run by more than 0.05 m | 159 to 163, 175 to 180 | 91, 160 | none | none | 161 | 159 to 161 |

