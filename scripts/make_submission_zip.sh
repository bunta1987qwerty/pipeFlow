#!/usr/bin/env bash
# Packs the code, the inputs, the stored data needed to reproduce the results and the two finished papers into pipeFlow_code.zip, and checks that the archive alone reproduces the numbers in the papers.
set -euo pipefail
cd "$(dirname "$0")/.."
out="${1:-$PWD/pipeFlow_code.zip}"
rm -f "$out"
zip -q -r "$out" README.md CMakeLists.txt src papers scripts/build_papers.py cases/naca2412/upper_edge.csv cases/naca2412/lower_edge.csv \
    cases/naca2412/figure7b_cp_preliminary.csv cases/eqh1260 \
    cases/naca2412/nasa_boundary_layer_measured.csv cases/naca2412/nasa_skin_friction_measured.csv \
    scripts/run_final_cases.sh scripts/plot_final.py scripts/build_final_report.py scripts/make_submission_zip.sh \
    scripts/plot_pipe_paper.py scripts/run_stage4_tests.sh scripts/rebuild_all.sh \
    verification/check_abu_ghannam_shaw.cpp verification/check_standalone.py standalone scripts/make_airfoil_zip.sh \
    cases/naca2412/xfoil cases/ducts cases/pipe3d scripts/plot_pipe3d.py verification/check_pipe3d_laminar.sh scripts/run_stage2_cases.sh scripts/stage2_xfoil_edges.py scripts/plot_stage2.py \
    scripts/run_stage3_cases.sh scripts/plot_stage3.py verification/check_pipe_march.py \
    cases/sco2 scripts/make_property_table.py scripts/digitize_kim2005.py scripts/run_stage4_cases.sh scripts/plot_stage4.py \
    verification/check_pipe_thermal.py verification/check_pipe_rect.py \
    cases/naca2412/su2 scripts/stage2_su2_edges.py scripts/stage2_su2_compare.py verification/su2_naca2412/meshes/naca2412_smooth.geo \
    scripts/stage4_dns_nusselt.py scripts/make_sco2_thermo_data.py scripts/stage4_transport_friction.py scripts/stage4_deterioration.py verification/fd_pipe_rans.py \
    verification/fd_pipe_rough.py verification/graetz.py verification/check_cli.py verification/check_laminar.py \
    verification/check_falkner_skan.py verification/check_blasius_profile.py verification/blasius_profile.csv LICENSE \
    -x '*/__pycache__/*' '*.aux' '*.log' '*.out' '*Notes.bib' 'standalone/out/*' standalone/ibl_airfoil \
       'papers/*/figures/*' 'papers/*/main.tex' 'papers/*/listings/*' 'papers/airfoil/key_values.tex' 'papers/airfoil/stage2_values.tex' \
       'papers/airfoil/appendix_code.tex' 'papers/airfoil/appendix_tables.tex' 'papers/pipe/*_values.tex' 'papers/pipe/table_*.tex' 'papers/pipe/stage*_*.tex'
# Outputs are left out: figures, generated tables and values, results. The two finished papers (papers/*/main.pdf) stay in.
# Self-check: the archive alone must build and reproduce the cases.
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
unzip -q "$out" -d "$tmp"
( cd "$tmp" && scripts/run_final_cases.sh > /dev/null && python3 scripts/plot_final.py > /dev/null \
  && XFOIL=/nonexistent scripts/run_stage2_cases.sh > /dev/null && python3 scripts/plot_stage2.py > /dev/null \
  && scripts/run_stage3_cases.sh > /dev/null && python3 scripts/plot_stage3.py > /dev/null \
  && scripts/run_stage4_cases.sh > /dev/null && python3 scripts/plot_stage4.py > /dev/null && python3 scripts/plot_pipe_paper.py > /dev/null && python3 scripts/plot_pipe3d.py > /dev/null \
  && python3 scripts/build_final_report.py > /dev/null && python3 scripts/build_papers.py airfoil pipe > /dev/null && echo "zip self-check: text of both papers assembled" \
  && ctest --test-dir build-local -L "airfoil|dns" > /dev/null && echo "zip self-check: ctest airfoil and 3D checks pass" )
cmp <(sort "$tmp/results/final/drag.txt") <(sort results/final/drag.txt) && echo "zip self-check: rebuilt and reproduced identical drag results"
cmp "$tmp/report_final/stage2_values.tex" report_final/stage2_values.tex && echo "zip self-check: stage 2 values reproduced without XFOIL (archived edges)"
cmp "$tmp/report_final/stage3_values.tex" report_final/stage3_values.tex && echo "zip self-check: stage 3 values reproduced"
cmp "$tmp/report_final/stage4_values.tex" report_final/stage4_values.tex && echo "zip self-check: stage 4 values reproduced (archived CO2 table)"
for t in transport independent; do
    cmp "$tmp/report_final/stage4_${t}_table.tex" "report_final/stage4_${t}_table.tex" && echo "zip self-check: stage 4 $t table reproduced"
done
for t in pipe_values pipe3d_values table_closures table_more table_tests table_tests_conv; do
    cmp "$tmp/papers/pipe/$t.tex" "papers/pipe/$t.tex" && echo "zip self-check: $t reproduced"
done
echo "wrote $out ($(du -h "$out" | cut -f1))"
