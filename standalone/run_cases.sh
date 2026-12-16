#!/usr/bin/env bash
# Builds ibl_airfoil and runs the cases of the paper. Profiles go to out/, events and drag to the screen and to out/log.txt.
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p out; : > out/log.txt
g++ -std=c++17 -O2 -o ibl_airfoil ibl_airfoil.cpp
NU=data/naca2412_upper.csv NL=data/naca2412_lower.csv EQH=data/eqh1260.csv
run() { { echo; echo "== $1"; ./ibl_airfoil "${@:2}" --out "out/$1"; } | tee -a out/log.txt; }
echo "== verification"; ./ibl_airfoil --check
# First attempt: course methods with the given pressure, both transition criteria, and the effect of the Reynolds number
for re in 1100000 2200000 4400000; do
    run naca_cs_$re $NU $NL $re --trip 0.05
    run naca_ags_$re $NU $NL $re --trip 0.05 --transition ags --tu 0.1
done
for re in 1070000 1600000 2130000 2700000 3200000 3700000 4260000 4800000 5400000 6000000; do
    run eqh_cs_$re $EQH $EQH $re
    for tu in 0.05 0.1 0.2; do run eqh_ags${tu}_$re $EQH $EQH $re --transition ags --tu $tu; done
    # Second attempt: the laminar separation bubble
    run eqh_mayle_$re $EQH $EQH $re --restart mayle
    run eqh_horton_$re $EQH $EQH $re --restart horton
done
for tu in 0.05 0.1 0.15 0.2 0.25 0.3 0.35 0.4 0.5 0.75 1.0 1.5 2.0; do run eqh_tu_$tu $EQH $EQH 3200000 --transition ags --tu $tu; done
# Third attempt: calculated outer flow that interacts with the boundary layer
N=data/naca2412_shape.csv
run naca_potential_flow_cl1.33 --shape $N 2200000 --trip 0.05 --cl 1.33 --interaction off
run naca_interaction_cl1.33 --shape $N 2200000 --trip 0.05 --cl 1.33
for a in 10.326 12.4; do
    run naca_potential_flow_a$a --shape $N 2200000 --trip 0.05 --alpha $a --interaction off
    run naca_interaction_a$a --shape $N 2200000 --trip 0.05 --alpha $a
done
# Number of panels, and the trailing edge left open as the NACA formula gives it
for p in 50 130; do run naca_interaction_cl1.33_p$p --shape $N 2200000 --trip 0.05 --cl 1.33 --panels $p; done
for a in 10.326 12.4; do run naca_open_edge_a$a --shape data/naca2412_open_shape.csv 2200000 --trip 0.05 --alpha $a; done
run naca_potential_flow_a10.8 --shape $N 2200000 --trip 0.05 --alpha 10.8134 --interaction off
for p in 50 80 120; do run eqh_interaction_p$p --shape data/eqh1260_shape.csv 3200000 --alpha 0 --panels $p; done
