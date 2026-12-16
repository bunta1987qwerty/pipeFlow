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

# Item 3: viscous-inviscid interaction. Class method unchanged; only the edge velocity comes from XFOIL (coupled),
# at the nominal incidence and at the incidence that reproduces the measured lift.
# XFOIL is only needed to regenerate the archived edges in cases/naca2412/xfoil/.
export XFOIL="${XFOIL:-$(command -v xfoil || true)}"
if [[ -x "$XFOIL" ]]; then
    python3 scripts/stage2_xfoil_edges.py > cases/naca2412/xfoil/xfoil.txt
else
    echo "XFOIL not found: using archived edges in cases/naca2412/xfoil/" >&2
fi
cp cases/naca2412/xfoil/xfoil.txt "$OUT/xfoil.txt"
for t in a12p4 cl1p33; do
    run naca_upper_xfoil_$t PIPEFLOW_BUBBLE_MODEL=at_separation -- cases/naca2412/xfoil/upper_edge_$t.csv 2200000 0.05 --bubble-restart
done
# Independent RANS edge velocity: SU2 surface solutions archived in cases/naca2412/su2/ (see the README there).
python3 scripts/stage2_su2_edges.py > /dev/null
for t in a12p4 a10p326 a11p0; do
    run naca_upper_su2_$t PIPEFLOW_BUBBLE_MODEL=at_separation -- cases/naca2412/su2/upper_edge_su2_$t.csv 2200000 0.05 --bubble-restart
done
mv "$OUT/drag.txt.tmp" "$OUT/drag.txt"
python3 verification/check_standalone.py | tail -1   # the one-file code of paper 1 must give the same profiles
echo "stage 2 cases complete"
