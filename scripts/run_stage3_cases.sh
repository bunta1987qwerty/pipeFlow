#!/usr/bin/env bash
# Stage 3 (confined flow): marching solver and course integral methods in pipe, channel and annulus. Writes results/stage3/.
set -euo pipefail
# wait for every background run and fail if any failed (a bare 'wait' returns 0 whatever they exit with)
# (PIDs are captured at launch: a job that already finished may be gone from `jobs -p`, and its failure with it)
pids=(); waitall() { local rc=0 p; for p in "${pids[@]}"; do wait "$p" || rc=$?; done; pids=(); return $rc; }
cd "$(dirname "$0")/.."
OUT=results/stage3
mkdir -p "$OUT"
cmake --build build-local -j 2 --target pipe_march pipe_integral pipe_rect > /dev/null
M=build-local/pipe_march; I=build-local/pipe_integral
log() { "$@" 2>> "$OUT/runs.log"; }
: > "$OUT/runs.log"
# Laminar entrances, Re_Dh = 1000 (results scale with x+ = x/(D_h Re))
log $M --geometry pipe --re 1000 --x-end 120 --cells 200 --dx-max 0.02 --profiles 1,5,15,30,60,120 --out $OUT/lam_pipe
log $M --geometry channel --re 1000 --x-end 40 --cells 200 --dx-max 0.02 --profiles 1,5,10,20,40 --out $OUT/lam_channel
log $M --geometry annulus --ratio 0.5 --re 1000 --x-end 120 --cells 200 --dx-max 0.02 --profiles 120 --out $OUT/lam_annulus
log $I pipe 1000 120 laminar $OUT/int_lam_pipe.csv
log $I channel 1000 40 laminar $OUT/int_lam_channel.csv
# Turbulent pipe: developing at Re_D = 1e5 (turbulent from the inlet), and fully developed friction across Re
log $M --geometry pipe --re 100000 --model mixing_length --x-end 80 --cells 300 --cluster 4 --dx-max 0.02 --profiles 2,10,20,40,80 --out $OUT/turb_pipe_1e5
log $I pipe 100000 80 turbulent $OUT/int_turb_pipe_1e5.csv
for re in 5000 10000 20000 50000 100000 200000 500000 1000000 2000000; do
    log $M --geometry pipe --re $re --model mixing_length --x-end 150 --cells 300 --cluster 4 --dx-max 0.05 --out $OUT/turb_fd_$re
done
# Fully developed pipe at the Reynolds numbers of the Pirozzoli et al. DNS (cases/ducts/dns_pipe_friction.csv)
for re in 5300 17001 44000 82500 133000 284998 611994; do
    log $M --geometry pipe --re $re --model mixing_length --x-end 150 --cells 300 --cluster 4 --dx-max 0.05 --profiles 150 --out $OUT/turb_dns_$re
done
# Laminar rectangular ducts (uniform inlet), aspect ratios 1 to 1/8 on 32^2, 64^2 and 128^2 quarter-duct grids
mkdir -p $OUT/rect
for n in 32 64 128; do for al in 1 0.5 0.25 0.125; do
    log build-local/pipe_rect --alpha $al --ny $n --nz $n --cluster 1.0 --x-end 0.4 --profiles 0.001,0.005,0.02,0.05,0.4 --out $OUT/rect/rect_a${al}_n${n} & pids+=($!)
done; done; waitall
python3 verification/check_pipe_rect.py > "$OUT/rect_verification.txt" || { cat "$OUT/rect_verification.txt"; exit 1; }
python3 verification/check_pipe_march.py > "$OUT/verification.txt" || { cat "$OUT/verification.txt"; exit 1; }
tail -1 "$OUT/verification.txt"
echo "stage 3 cases complete"
