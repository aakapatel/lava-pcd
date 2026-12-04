# analysis_out_v14: span measured on the main passage

Made on 2026-12-02. This folder is a full copy of `analysis_out_v9` (the frozen paper run, which is not modified) in which the stages that read span or width are rerun with one change to the measurement. `regression_vs_v9.md` lists every value that differs.

## What changed

In v9 the width of a station is the 1st to 99th percentile of the horizontal offsets of every return in the section slab within 30 m of the centreline. Where the section plane also crosses a side branch, the returns of the branch sit inside that window and the width bridges across to them, although a stretch without any returns separates them from the passage. That is what produced the spans of 20 to 32 m at s = 160 to 162 and s = 175 to 180.

v14 measures width, height and the second-moment aspect ratio eta on the main passage only. The horizontal offsets of the returns from the centreline station are sorted and cut wherever two neighbours are more than 1.5 m apart, and only the run that spans the station is kept (`main_passage_mask` in `analysis/run_morphometry.py`, switched on by `MORPHO_SPAN_GAP`). The rule is applied at all 302 stations. 1.5 m is the gap that the innermost-cluster rule of the same function already uses per angular bin, and it lies inside the range of 1 to 2 m over which the result does not change by more than 0.05 m at any station except s = 91 and s = 160 (section 7 of the regression). The section centre, the angular bins, the area, the coverage and the ceiling are computed as before, so overburden is identical to v9.

With `MORPHO_SPAN_GAP` unset or 0 the code reproduces v9: a control run of the same stages on a scratch copy gave files identical to `analysis_out_v9` byte for byte (`diff -rq` printed nothing).

## What the rule does not do

At s = 159 to 161 the section passes through the mouth of the side branch, and the lobe of the mouth is connected to the passage without a gap (`diag_sections_s161_s177.png`). The v14 spans there are 17.9, 16.0 and 14.1 m, which is the passage plus the mouth and wider than the 8 to 10 m of the passage alone. At s = 160 and 161 the value also depends on the threshold: with a gap of 3 m the trail of returns along the branch floor joins the run again at s = 161 (26.6 m), and with 4 m at s = 160 (19.7 m). The headline statistics do not depend on this (section 7), but the authors may want to flag these three stations as a junction.

The entrance stations s = 0 to 3 are measured as in v9 (section 5 of the regression).

## Commands

All from `lavatube_maps_data_analysis/`.

```
cp -a analysis_out_v9 analysis_out_v14
bash analysis/run_v14_span_fix.sh > analysis_out_v14/run_v14.log 2>&1
```

`run_v14_span_fix.sh` exports `ANALYSIS_OUT=analysis_out_v14`, `MORPHO_SPAN_GAP=1.5` and `ROOF_DEM_PCD=maps/aerial_isn16_ortho_dem.pcd`, refuses to run on `analysis_out_v9`, and then runs, each as `env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/<script>.py`:

```
env MORPHO_SKEL_PCD=maps/flf_30cm_ed_ortho.pcd MORPHO_SECT_PCD=maps/flf_10cm_ed_ortho.pcd  run_morphometry.py
env ROOF_TUBE_PCD=maps/flf_10cm_ed_ortho.pcd  run_roof.py
run_planetary.py
compare_bases.py
run_review_stats.py
collect_paper_numbers.py
screen_sensitivity.py
road_strength_demand.py
survey1970_compare.py
```

The control and the threshold runs went to scratch folders (the folder names end in `_v9` or `_v14` because `collect_paper_numbers.py` picks its provenance note from the folder name):

```
ANALYSIS_OUT=<scratch>/ctl_v9      MORPHO_SPAN_GAP=0 bash analysis/run_v14_span_fix.sh
ANALYSIS_OUT=<scratch>/gap1.0_v14  MORPHO_SPAN_GAP=1 bash analysis/run_v14_span_fix.sh
ANALYSIS_OUT=<scratch>/gap2.0_v14  MORPHO_SPAN_GAP=2 bash analysis/run_v14_span_fix.sh
ANALYSIS_OUT=<scratch>/gap3.0_v14  MORPHO_SPAN_GAP=3 bash analysis/run_v14_span_fix.sh
ANALYSIS_OUT=<scratch>/gap4.0_v14  MORPHO_SPAN_GAP=4 bash analysis/run_v14_span_fix.sh
diff -rq analysis_out_v9 <scratch>/ctl_v9
```

Regression and diagnostics:

```
SENS_DIRS="1=<scratch>/gap1.0_v14,2=<scratch>/gap2.0_v14,3=<scratch>/gap3.0_v14,4=<scratch>/gap4.0_v14" \
  env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/regression_v14_vs_v9.py
env -u PYTHONPATH PYTHONPATH=src ANALYSIS_OUT=analysis_out_v14 .venv/bin/python analysis/make_v14_span_diagnostics.py
```

Without `SENS_DIRS` the regression script writes everything except section 7 and `span_gap_sensitivity.json`.

## Stages not rerun

`validate_ed_registration.py`, `chain_slf_to_ed.py`, `orbital_dem_test.py`, `national_dem_check.py`, `geotiff_sensitivity.py`, `skylight_groundtruth.py`, `road_crossing.py` and `regression_v9_vs_v6.py` do not read span, width, height or eta, so their v9 outputs are kept as copied. `regression_vs_v6.md` and `regression_vs_v6.json` are the v9 files and still quote the v9 width maximum of 31.6 m.

## Code changes

- `analysis/run_morphometry.py`: `MORPHO_SPAN_GAP`, `main_passage_mask`, and the diagnostic `span_main_passage.csv` (returns removed per station), written only when the rule is on.
- `analysis/collect_paper_numbers.py`: the provenance note for the FAST-LIO basis is also chosen for folders ending in `_v14`.
- New: `analysis/run_v14_span_fix.sh`, `analysis/regression_v14_vs_v9.py`, `analysis/make_v14_span_diagnostics.py`.

## Files

New in this folder: `README_v14.md`, `run_v14.log`, `span_main_passage.csv`, `regression_vs_v9.md`, `regression_vs_v9.json`, `span_gap_sensitivity.json`, `diag_sections_s161_s177.png`, `diag_span_width_profiles.png`. Section 1 of the regression lists the copied files whose content differs from v9.

To draw the figures from this folder, set `ANALYSIS_OUT=analysis_out_v14` when running the figure scripts. That has not been run here.
