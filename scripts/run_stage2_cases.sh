#!/usr/bin/env bash
# Stage 2 (beyond the course methods): runs the added models and writes results/stage2/.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=results/stage2
mkdir -p "$OUT"; rm -f "$OUT"/drag.txt.tmp
for v in $(env | grep -o '^PIPEFLOW_[A-Z0-9_]*'); do unset "$v"; done
cmake --build build-local -j 2 > /dev/null
run() {  # run NAME [env...] -- airfoil args...
    local name=$1; shift; local envs=()
    while [[ $1 != -- ]]; do envs+=("$1"); shift; done; shift
    env "${envs[@]}" build-local/airfoil "$1" "$2" "$OUT/$name.csv" "${@:3}" 2> "$OUT/$name.log" \
        || { echo "FAILED: $name"; cat "$OUT/$name.log"; exit 1; }
}
sy() { build-local/wake_drag "$OUT/$1.csv.turbulent.csv" "$OUT/$2.csv.turbulent.csv" ${3:-} 2>/dev/null; }

# Item 1: laminar separation bubble with Mayle's short-bubble length (transition completion = turbulent restart).
for re in 1070000 1600000 2130000 2700000 3200000 3700000 4260000 4800000 5400000 6000000; do
    run eqh_mayle_cs_$re PIPEFLOW_BUBBLE_MODEL=mayle -- cases/eqh1260/edge_velocity.csv $re --bubble-restart
    echo "eqh model=mayle_cs re=$re $(sy eqh_mayle_cs_$re eqh_mayle_cs_$re --allow-incomplete)" >> "$OUT/drag.txt.tmp"
    # Same Mayle onset, plus Horton's reattachment and momentum-thickness jump across the bubble.
    run eqh_horton_cs_$re PIPEFLOW_BUBBLE_MODEL=mayle -- cases/eqh1260/edge_velocity.csv $re --horton-restart
    echo "eqh model=horton_cs re=$re $(sy eqh_horton_cs_$re eqh_horton_cs_$re --allow-incomplete)" >> "$OUT/drag.txt.tmp"
done
run naca_upper_mayle PIPEFLOW_BUBBLE_MODEL=mayle -- cases/naca2412/upper_edge.csv 2200000 0.05 --bubble-restart
run naca_lower PIPEFLOW_BUBBLE_MODEL=mayle -- cases/naca2412/lower_edge.csv 2200000 0.05
echo "naca model=mayle re=2200000 $(sy naca_upper_mayle naca_lower)" >> "$OUT/drag.txt.tmp"

# Item 3: viscous-inviscid interaction, ported into the one-file code. Reference calculations kept in cases/naca2412/: XFOIL (xfoil/)
# and SU2 (su2/); scripts/stage2_xfoil_edges.py and stage2_su2_edges.py made them.
cp cases/naca2412/xfoil/xfoil.txt "$OUT/xfoil.txt"
g++ -std=c++17 -O2 -Wall -Wextra -o build-local/ibl_airfoil standalone/ibl_airfoil.cpp
build-local/ibl_airfoil --check > "$OUT/check.txt"
mkdir -p "$OUT/coupled"; rm -f "$OUT"/coupled/*; N=standalone/data/naca2412_shape.csv; Q=standalone/data/eqh1260_shape.csv
couple() { build-local/ibl_airfoil --shape "${@:2}" --out "$OUT/coupled/$1" > "$OUT/coupled/$1.txt" 2>&1 || { [[ $1 == eqh_* ]] || { echo "FAILED: $1"; cat "$OUT/coupled/$1.txt"; exit 1; }; }; }
jobs_=()
start() { couple "$@" & jobs_+=($!); }
for a in 10.326 12.4; do
    start naca_a$a $N 2200000 --trip 0.05 --alpha $a
    start naca_open_a$a standalone/data/naca2412_open_shape.csv 2200000 --trip 0.05 --alpha $a     # trailing edge left open, as the NACA formula gives it
    start naca_off_a$a $N 2200000 --trip 0.05 --alpha $a --interaction off
done
start naca_off_cl1.33 $N 2200000 --trip 0.05 --cl 1.33 --interaction off
for p in 50 80 130; do start naca_cl1.33_p$p $N 2200000 --trip 0.05 --cl 1.33 --panels $p; done
for p in 50 80 120; do start eqh_p$p $Q 3200000 --alpha 0 --panels $p; done
for j in "${jobs_[@]}"; do wait "$j"; done
# The potential flow at the incidence that the interaction needs for the measured lift: separates the effect of the incidence.
a=$(sed -n 's/^alpha \([0-9.]*\) deg.*/\1/p' "$OUT/coupled/naca_cl1.33_p80.txt"); couple naca_off_same $N 2200000 --trip 0.05 --alpha "$a" --interaction off
mv "$OUT/drag.txt.tmp" "$OUT/drag.txt"
python3 verification/check_standalone.py | tail -1   # the one-file code of paper 1 must give the same profiles
echo "stage 2 cases complete"
