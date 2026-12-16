#!/usr/bin/env bash
# Rebuild everything after a code change: build, cases and verification, figures, value macros and the two papers
# (papers/airfoil/main.pdf, papers/pipe/main.pdf); then list every report number that changed since the last commit.
# Usage: scripts/rebuild_all.sh [STAGE...]     (default: 1 2 3 4; stage 3's 128^2 ducts take most of an hour)
# Logs: results/rebuild_stage<N>.log. Exit status is nonzero if any stage, check or the report build failed.
set -euo pipefail
cd "$(dirname "$0")/.."
PY=python3; [[ -x .venv/bin/python ]] && PY=.venv/bin/python
stages=("${@:-1 2 3 4}"); read -r -a stages <<< "${stages[*]}"
cmake -S . -B build-local -DCMAKE_BUILD_TYPE=Release > /dev/null
cmake --build build-local -j 8 > /dev/null          # once, before the stage scripts run in parallel
mkdir -p results
run_stage() {
    case $1 in
        1) scripts/run_final_cases.sh && $PY scripts/plot_final.py ;;
        2) scripts/run_stage2_cases.sh && $PY scripts/plot_stage2.py ;;
        3) scripts/run_stage3_cases.sh && $PY scripts/plot_stage3.py ;;
        4) scripts/run_stage4_cases.sh && $PY scripts/plot_stage4.py && $PY scripts/plot_pipe_paper.py && $PY scripts/plot_pipe3d.py ;;
        *) echo "unknown stage $1"; return 1 ;;
    esac
}
rc=0; declare -A pid
for s in "${stages[@]}"; do   # stage 1 alone first: its script re-runs cmake's configure step; the others then in parallel
    if [[ $s == 1 ]]; then
        if run_stage 1 > results/rebuild_stage1.log 2>&1; then echo "stage 1: ok"; else echo "stage 1: FAILED (see results/rebuild_stage1.log)"; rc=1; fi
    else run_stage "$s" > "results/rebuild_stage$s.log" 2>&1 & pid[$s]=$!; fi
done
for s in "${!pid[@]}"; do
    if wait "${pid[$s]}"; then echo "stage $s: ok"; else echo "stage $s: FAILED (see results/rebuild_stage$s.log)"; rc=1; fi
done
$PY scripts/build_final_report.py > results/rebuild_listings.log 2>&1 || { echo "listings/tables: FAILED (see results/rebuild_listings.log)"; rc=1; }   # printed code and tables
if command -v pdflatex > /dev/null; then $PY scripts/build_papers.py airfoil pipe --pdf || rc=1; else echo "pdflatex not found: the papers were not rebuilt"; fi
echo "--- report values changed since the last commit ([-old-]{+new+}):"
git --no-pager diff --word-diff=plain -U0 -- report_final/key_values.tex 'report_final/stage*_values.tex' 'report_final/stage4_*_table.tex' 'papers/airfoil/*.tex' 'papers/pipe/*.tex' \
    | grep -E '\[-|\{\+' || echo "none"
exit $rc
