#!/usr/bin/env bash
# Builds ibl_airfoil and runs the cases of the paper. Profiles go to out/, events and drag to the screen.
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p out
g++ -std=c++17 -O2 -o ibl_airfoil ibl_airfoil.cpp
NU=data/naca2412_upper.csv NL=data/naca2412_lower.csv EQH=data/eqh1260.csv
run() { echo; echo "== $1"; ./ibl_airfoil "${@:2}" --out "out/$1"; }
# The assignment: course methods
for re in 1100000 2200000 4400000; do run naca_cs_$re $NU $NL $re --trip 0.05; done
run naca_ags_2200000 $NU $NL 2200000 --trip 0.05 --transition ags --tu 0.1
for re in 1600000 3200000 4800000; do
    run eqh_cs_$re $EQH $EQH $re
    run eqh_ags_$re $EQH $EQH $re --transition ags --tu 0.1
done
# Beyond the course methods: bubble length (EQH), then edge velocities with viscous-inviscid interaction (NACA)
run eqh_mayle_3200000 $EQH $EQH 3200000 --restart mayle
run eqh_horton_3200000 $EQH $EQH 3200000 --restart horton
for e in xfoil_a12p4 xfoil_a10p326 su2_a12p4 su2_a10p326 su2_a11p0; do run naca_$e data/naca2412_upper_$e.csv $NL 2200000 --trip 0.05; done
