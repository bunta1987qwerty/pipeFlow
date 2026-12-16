#!/usr/bin/env bash
# Two tests of what a closure needs to show a wall-temperature peak, on the tube of Kim et al. (8 MPa, D 7.8 mm, G 314 kg/m2s, inlet 15 C):
#   mlw / mll: mixing length with the damping on the wall shear stress / on the local shear stress, 20 to 50 kW/m2
#   *-conv0, *-conv10: transport models with 0 or 10% of the convection of their turbulence variables in the heated run: without, or almost without, upstream history
#   (without gravity SA-rho-conv0 does not converge, so its control has 10%)
# Output: results/stage4/test_{tag}_q{flux}_{upward,forced}_{stations,profiles}.csv. "forced" = no gravity. About 3 minutes on 16 cores.
set -uo pipefail
cd "$(dirname "$0")/.."; OUT=results/stage4; mkdir -p $OUT; rm -f $OUT/test_*; export OUT
one() {   # tag q[W/m2] direction arguments...
    local tag=$1 q=$2 dir=$3 g=-9.81; shift 3; [[ $dir == forced ]] && g=0
    build-local/pipe_thermal --table cases/sco2/co2_8MPa.csv --diameter 0.0078 --mass-flux 314 --inlet-T 288.15 --wall-flux $q --heat-start 0.312 --heat-end 1.521 --x-end 1.521 \
        --gravity $g --cluster 3.5 --dx-max-over-d 0.05 --picard 400 --profiles 0.312,0.546,0.702,1.092,1.521 --out $OUT/test_${tag}_q$((q/1000))_$dir "$@" > /dev/null 2> $OUT/test_${tag}_q$((q/1000))_$dir.err \
        && rm -f $OUT/test_${tag}_q$((q/1000))_$dir.err || echo "FAILED $tag $q $dir: $(tail -n 1 $OUT/test_${tag}_q$((q/1000))_$dir.err)"
}
export -f one
{ for d in upward forced; do
    for q in 20000 23000 30000 35000 40000 50000; do echo "mlw $q $d --cells 400"; echo "mll $q $d --cells 400 --damping-shear local"; done
    echo "mll-n800 40000 $d --cells 800 --damping-shear local"
    for q in 20000 23000 30000; do
        [[ $d == upward ]] && echo "sarho-conv0 $q $d --turbulence sa --density-correction 1 --cells 250 --develop 100 --turbulence-convection 0"
        echo "sarho-conv10 $q $d --turbulence sa --density-correction 1 --cells 250 --develop 100 --turbulence-convection 0.1"
        echo "mkrho-conv10 $q $d --turbulence mk --density-correction 1 --cells 250 --develop 100 --turbulence-convection 0.1"
        echo "sst-conv10 $q $d --turbulence sst --cells 600 --develop 100 --turbulence-convection 0.1"
    done
    for m in mk sa; do echo "${m}rho 50000 $d --turbulence $m --density-correction 1 --cells 250 --develop 100"; done
    echo "sst 50000 $d --turbulence sst --cells 600 --develop 100"
done
for q in 20000 23000 30000; do echo "sst-gktime $q upward --turbulence sst --cells 600 --develop 100 --buoyancy-production 1 --buoyancy-time-factor 11.111111"; done   # k/epsilon instead of 1/omega
echo "sst-n2000 30000 upward --turbulence sst --cells 2000 --develop 100"
echo "sst-gk-n2000 30000 upward --turbulence sst --cells 2000 --develop 100 --buoyancy-production 1"
echo "sarho-n400 30000 upward --turbulence sa --density-correction 1 --cells 400 --develop 100"
echo "sarho-conv0-n400 30000 upward --turbulence sa --density-correction 1 --cells 400 --develop 100 --turbulence-convection 0"; } | xargs -P "${JOBS:-16}" -L 1 bash -c 'one "$@"' _
