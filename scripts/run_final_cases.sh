#!/usr/bin/env bash
# Runs the stage-1 (course methods only) cases behind the class report and writes results/final/.
# Each run writes PROFILE.csv (laminar), PROFILE.csv.turbulent.csv and PROFILE.log.
set -euo pipefail
cd "$(dirname "$0")/.."
# Free-stream turbulence used for the Abu-Ghannam & Shaw model (percent). See report section 3.
EQH_TU="${EQH_TU:-0.1}"
NACA_TU="${NACA_TU:-0.1}"
OUT=results/final
mkdir -p "$OUT"
for v in $(env | grep -o '^PIPEFLOW_[A-Z0-9_]*'); do unset "$v"; done
cmake -S . -B build-local -DCMAKE_BUILD_TYPE=Release > /dev/null
cmake --build build-local -j 2 > /dev/null
AIRFOIL=build-local/airfoil
AGS=(env PIPEFLOW_TRANSITION_MODEL=abu_ghannam_shaw)

run() {  # run NAME [env assignments...] -- airfoil arguments...
    local name=$1; shift
    # Stage 1 uses only course methods: after laminar separation the layer is turbulent
    # from the separation point (no bubble-length model).
    local envs=(PIPEFLOW_BUBBLE_MODEL=at_separation)
    while [[ $1 != -- ]]; do envs+=("$1"); shift; done; shift
    env "${envs[@]}" "$AIRFOIL" "$1" "$2" "$OUT/$name.csv" "${@:3}" 2> "$OUT/$name.log" \
        || { echo "FAILED: $name (see $OUT/$name.log)"; cat "$OUT/$name.log"; exit 1; }
}
sy() {  # Squire-Young drag from two turbulent profiles
    build-local/wake_drag "$OUT/$1.csv.turbulent.csv" "$OUT/$2.csv.turbulent.csv" ${3:-} 2>/dev/null
}

# NACA 2412, alpha = 12.4 deg. Grit at x/c = 0.05 on both surfaces (NASA CR-197497).
for re in 1100000 2200000 4400000; do
    run naca_upper_cs_$re -- cases/naca2412/upper_edge.csv $re 0.05 --bubble-restart
    run naca_upper_ags_$re PIPEFLOW_TRANSITION_MODEL=abu_ghannam_shaw PIPEFLOW_TU_PERCENT=$NACA_TU -- cases/naca2412/upper_edge.csv $re 0.05 --bubble-restart
    run naca_lower_cs_$re -- cases/naca2412/lower_edge.csv $re 0.05
    run naca_lower_ags_$re PIPEFLOW_TRANSITION_MODEL=abu_ghannam_shaw PIPEFLOW_TU_PERCENT=$NACA_TU -- cases/naca2412/lower_edge.csv $re 0.05
    echo "naca re=$re cs  $(sy naca_upper_cs_$re naca_lower_cs_$re)" >> "$OUT/drag.txt.tmp"
    echo "naca re=$re ags $(sy naca_upper_ags_$re naca_lower_ags_$re)" >> "$OUT/drag.txt.tmp"
done

# EQH 1260, alpha = 0 deg, symmetric: the same surface march serves both sides.
for re in 1600000 3200000 4800000; do
    run eqh_cs_$re -- cases/eqh1260/edge_velocity.csv $re --bubble-restart
    run eqh_ags_$re PIPEFLOW_TRANSITION_MODEL=abu_ghannam_shaw PIPEFLOW_TU_PERCENT=$EQH_TU -- cases/eqh1260/edge_velocity.csv $re --bubble-restart
    echo "eqh re=$re cs  $(sy eqh_cs_$re eqh_cs_$re --allow-incomplete)" >> "$OUT/drag.txt.tmp"
    echo "eqh re=$re ags $(sy eqh_ags_$re eqh_ags_$re --allow-incomplete)" >> "$OUT/drag.txt.tmp"
done
# EQH sensitivity to free-stream turbulence.
for tu in 0.05 0.1 0.15 0.2 0.25 0.3 0.35 0.4 0.5 0.75 1.0 1.5 2.0; do
    run eqh_tu_$tu PIPEFLOW_TRANSITION_MODEL=abu_ghannam_shaw PIPEFLOW_TU_PERCENT=$tu -- cases/eqh1260/edge_velocity.csv 3200000 --bubble-restart
    echo "eqh_tu tu=$tu $(sy eqh_tu_$tu eqh_tu_$tu --allow-incomplete)" >> "$OUT/drag.txt.tmp"
done
# EQH drag against Reynolds number, at the Reynolds numbers of Fage & Walker Tables 4 and 5.
for re in 1070000 1600000 2130000 2700000 3200000 3700000 4260000 4800000 5400000 6000000; do
    run eqh_resweep_cs_$re -- cases/eqh1260/edge_velocity.csv $re --bubble-restart
    echo "eqh_resweep model=cs re=$re $(sy eqh_resweep_cs_$re eqh_resweep_cs_$re --allow-incomplete)" >> "$OUT/drag.txt.tmp"
    for tu in 0.05 0.1 0.2; do
        run eqh_resweep_ags${tu}_$re PIPEFLOW_TRANSITION_MODEL=abu_ghannam_shaw PIPEFLOW_TU_PERCENT=$tu -- cases/eqh1260/edge_velocity.csv $re --bubble-restart
        echo "eqh_resweep model=ags$tu re=$re $(sy eqh_resweep_ags${tu}_$re eqh_resweep_ags${tu}_$re --allow-incomplete)" >> "$OUT/drag.txt.tmp"
    done
done
mv "$OUT/drag.txt.tmp" "$OUT/drag.txt"
echo "EQH_TU=$EQH_TU NACA_TU=$NACA_TU" > "$OUT/settings.txt"
python3 verification/check_standalone.py | tail -1
echo "final cases complete: $(ls "$OUT"/*.log | wc -l) runs"
