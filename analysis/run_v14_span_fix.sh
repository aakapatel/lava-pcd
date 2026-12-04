#!/usr/bin/env bash
# v14 span fix (2026-12-02): width, height and eta of every station measured on
# the main passage only (run_morphometry.py, MORPHO_SPAN_GAP), then every stage
# that reads span or width rerun on a copy of the frozen v9 run. analysis_out_v9
# is never written. Run from anywhere:
#     bash analysis/run_v14_span_fix.sh 2>&1 | tee analysis_out_v14/run_v14.log
# ANALYSIS_OUT and MORPHO_SPAN_GAP can be overridden (the gap sensitivity runs
# use scratch copies); MORPHO_SPAN_GAP=0 reproduces v9.
set -euo pipefail
cd "$(dirname "$0")/.."
export ANALYSIS_OUT="${ANALYSIS_OUT:-analysis_out_v14}"
export MORPHO_SPAN_GAP="${MORPHO_SPAN_GAP:-1.5}"
export ROOF_DEM_PCD=maps/aerial_isn16_ortho_dem.pcd     # also names the DEM cache
if [ "$(realpath -m "$ANALYSIS_OUT")" = "$(realpath -m analysis_out_v9)" ]; then
    echo "refusing to write into analysis_out_v9 (frozen paper run)" >&2; exit 1
fi
if [ ! -d "$ANALYSIS_OUT" ]; then cp -a analysis_out_v9 "$ANALYSIS_OUT"; fi
PY=".venv/bin/python"
run() { echo; echo "=== $(date '+%H:%M:%S') $*"; env -u PYTHONPATH PYTHONPATH=src "$@"; }

echo "ANALYSIS_OUT=$ANALYSIS_OUT MORPHO_SPAN_GAP=$MORPHO_SPAN_GAP ROOF_DEM_PCD=$ROOF_DEM_PCD"
run env MORPHO_SKEL_PCD=maps/flf_30cm_ed_ortho.pcd MORPHO_SECT_PCD=maps/flf_10cm_ed_ortho.pcd \
    $PY analysis/run_morphometry.py
run env ROOF_TUBE_PCD=maps/flf_10cm_ed_ortho.pcd $PY analysis/run_roof.py
run $PY analysis/run_planetary.py
run $PY analysis/compare_bases.py
run $PY analysis/run_review_stats.py
run $PY analysis/collect_paper_numbers.py
run $PY analysis/screen_sensitivity.py
run $PY analysis/road_strength_demand.py
run $PY analysis/survey1970_compare.py
echo; echo "=== $(date '+%H:%M:%S') v14 span-fix stages done"
