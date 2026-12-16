#!/usr/bin/env bash
# Stage 4: supercritical CO2 in a heated vertical tube (Kim et al. 2005 conditions). Writes results/stage4/.
set -euo pipefail
# wait for every background run and fail if any failed (a bare 'wait' returns 0 whatever they exit with)
# (PIDs are captured at launch: a job that already finished may be gone from `jobs -p`, and its failure with it)
pids=(); waitall() { local rc=0 p; for p in "${pids[@]}"; do wait "$p" || rc=$?; done; pids=(); return $rc; }
cd "$(dirname "$0")/.."
OUT=results/stage4; mkdir -p "$OUT"; : > "$OUT/runs.log"
cmake --build build-local -j 2 --target pipe_thermal > /dev/null
# Property tables: regenerated from CoolProp when the project venv exists, otherwise the archived tables are used.
if [[ -x .venv/bin/python ]] && .venv/bin/python -c "import CoolProp" 2>/dev/null; then
    .venv/bin/python scripts/make_property_table.py co2 8e6 280 400 6000 cases/sco2/co2_8MPa.csv
else
    echo "CoolProp not available: using archived cases/sco2/co2_8MPa.csv" >&2
fi
python3 scripts/make_property_table.py const 1000 1e-3 4.18 4180 cases/sco2/const_pr1.csv
python3 scripts/make_property_table.py const 1000 1e-3 0.836 4180 cases/sco2/const_pr5.csv
T=build-local/pipe_thermal; D=0.0078
# Kim et al. 2005: 8 MPa, D 7.8 mm, G 314 kg/m2s, inlet 15 C. 40 D unheated (developed velocity), then 155 D heated.
for q in 20000 23000 30000; do
    for g in 0 -9.81; do
        tag=q$((q/1000))_$([[ $g == 0 ]] && echo forced || echo upward)
        $T --table cases/sco2/co2_8MPa.csv --diameter $D --mass-flux 314 --inlet-T 288.15 --wall-flux $q \
           --heat-start 0.312 --heat-end 1.521 --x-end 1.521 --gravity $g --cells 250 --cluster 3.5 --dx-max-over-d 0.05 \
           --profiles 0.312,0.546,0.702,1.092,1.521 --out $OUT/kim_$tag 2>> "$OUT/runs.log"
    done
done
# Turbulence transport models (developed inlet from a 100 D isothermal run). tag: model[_variant]_q.._{forced,upward}.
# SST needs 600 radial cells for a grid-converged deterioration peak (250/400/600/900 cells: 69/63/60/58 C at 30 kW/m2).
kimrun() {   # tag q gravity extra-args...
    local tag=$1 q=$2 g=$3; shift 3
    $T --table cases/sco2/co2_8MPa.csv --diameter $D --mass-flux 314 --inlet-T 288.15 --wall-flux $q \
       --heat-start 0.312 --heat-end 1.521 --x-end 1.521 --gravity $g --cluster 3.5 --dx-max-over-d 0.05 --develop 100 \
       --profiles 0.312,0.546,0.702,1.092,1.521 --out $OUT/kim_${tag} "$@" 2>> "$OUT/runs.log"
}
for q in 20000 23000 30000; do
    Q=q$((q/1000))
    for g in 0 -9.81; do
        dir=$([[ $g == 0 ]] && echo forced || echo upward)
        kimrun mkrho_${Q}_$dir $q $g --turbulence mk --density-correction 1 --cells 250 & pids+=($!)
        kimrun mk_${Q}_$dir $q $g --turbulence mk --cells 250 & pids+=($!)
        kimrun sst_${Q}_$dir $q $g --turbulence sst --cells 600 & pids+=($!)
        kimrun sa_${Q}_$dir $q $g --turbulence sa --cells 250 & pids+=($!)
        kimrun sarho_${Q}_$dir $q $g --turbulence sa --density-correction 1 --cells 250 & pids+=($!)
    done
    # sensitivity (upward): buoyancy production, turbulent Prandtl number, density correction for SST
    kimrun mkrho-gk_${Q}_upward $q -9.81 --turbulence mk --density-correction 1 --cells 250 --buoyancy-production 1 & pids+=($!)
    kimrun mkrho-kays_${Q}_upward $q -9.81 --turbulence mk --density-correction 1 --cells 250 --prt-model kays & pids+=($!)
    kimrun mkrho-is_${Q}_upward $q -9.81 --turbulence mk --density-correction 1 --cells 250 --prt-model is & pids+=($!)
    kimrun sst-gk_${Q}_upward $q -9.81 --turbulence sst --cells 600 --buoyancy-production 1 & pids+=($!)
    kimrun sst-kays_${Q}_upward $q -9.81 --turbulence sst --cells 600 --prt-model kays & pids+=($!)
    kimrun sstrho_${Q}_upward $q -9.81 --turbulence sst --density-correction 1 --cells 600 & pids+=($!)
    kimrun mkrho-kc_${Q}_upward $q -9.81 --turbulence mk --density-correction 1 --cells 250 --prt-model kc & pids+=($!)
    kimrun mkrho-prt1_${Q}_upward $q -9.81 --turbulence mk --density-correction 1 --cells 250 --prt 1.0 & pids+=($!)
    kimrun sst-prt1_${Q}_upward $q -9.81 --turbulence sst --cells 600 --prt 1.0 & pids+=($!)
    kimrun sarho-prt1_${Q}_upward $q -9.81 --turbulence sa --density-correction 1 --cells 250 --prt 1.0 & pids+=($!)
    waitall
done
for c in 250 400 900; do kimrun sst-c${c}_q30_upward 30000 -9.81 --turbulence sst --cells $c & pids+=($!); done
kimrun sst-prt1-c900_q30_upward 30000 -9.81 --turbulence sst --cells 900 --prt 1.0 & pids+=($!)
kimrun mkrho-c400_q30_upward 30000 -9.81 --turbulence mk --density-correction 1 --cells 400 & pids+=($!)
waitall
python3 scripts/stage4_transport_friction.py >> "$OUT/runs.log"
python3 scripts/stage4_dns_nusselt.py >> "$OUT/runs.log"
python3 scripts/stage4_deterioration.py >> "$OUT/runs.log"
scripts/run_stage4_tests.sh >> "$OUT/runs.log"
python3 verification/check_pipe_thermal.py > "$OUT/verification.txt" || { cat "$OUT/verification.txt"; exit 1; }
tail -1 "$OUT/verification.txt"
echo "stage 4 cases complete"
