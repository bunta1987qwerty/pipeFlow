#!/usr/bin/env bash
# Code package of paper 1: the one-file program with its inputs (airfoil_code.zip). Tested by building and running it from the package alone.
set -euo pipefail
cd "$(dirname "$0")/.."
out="${1:-$PWD/airfoil_code.zip}"; tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT; d=$tmp/airfoil_code; mkdir -p "$d/data"; n=cases/naca2412
same() { cmp "standalone/data/$1" "$2"; }   # the inputs stored with the program are those of the paper
same naca2412_upper.csv $n/upper_edge.csv; same naca2412_lower.csv $n/lower_edge.csv; same eqh1260.csv cases/eqh1260/edge_velocity.csv
same naca2412_upper_xfoil_a12p4.csv $n/xfoil/upper_edge_a12p4.csv; same naca2412_upper_xfoil_a10p326.csv $n/xfoil/upper_edge_cl1p33.csv
for a in a12p4 a10p326 a11p0; do same naca2412_upper_su2_$a.csv $n/su2/upper_edge_su2_$a.csv; done
same nasa_boundary_layer_measured.csv $n/nasa_boundary_layer_measured.csv; same nasa_skin_friction_measured.csv $n/nasa_skin_friction_measured.csv
cp standalone/ibl_airfoil.cpp standalone/run_cases.sh standalone/README.txt LICENSE "$d"; cp standalone/data/*.csv "$d/data"
rm -f "$out"; (cd "$tmp" && zip -q -r "$out" airfoil_code)
mkdir "$tmp/test"; unzip -q "$out" -d "$tmp/test"; bash "$tmp/test/airfoil_code/run_cases.sh" | tee "$tmp/log" | grep -E '^==|CD'
cd=$(grep -A4 '== naca_cs_2200000' "$tmp/log" | sed -n 's/.*CD \([0-9.]*\).*/\1/p'); ref=$(sed -n 's/^naca re=2200000 cs .*=\([0-9.]*\)$/\1/p' results/final/drag.txt)
awk -v a="$cd" -v b="$ref" 'BEGIN{d=a-b; if(d<0)d=-d; if(d<1e-6){print "package check: NACA drag",a,"equals the paper"} else {print "FAILED: drag",a,"against",b; exit 1}}'
echo "wrote $out"
