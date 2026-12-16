#!/usr/bin/env bash
# The 3D solver against the 2D one: heated laminar CO2 in a pipe of 10 D, pipe3d marched in time to a steady state, pipe_thermal marched along the pipe.
# check_pipe3d_laminar.sh [QW]   writes to results/pipe3d_laminar/, 6 to 11 minutes. Exit status 1 if a run fails or a limit is exceeded. EXTRA="drho=step" adds options of pipe3d.
# Near-wall fluid is slow, so the coarse run needs t = 240 R/U; the fine run starts from it (regrid.py). One thread each, both gravities at once.
cd "$(dirname "$0")/.."; R=$PWD; B=${PIPEFLOW_BUILD:-$R/build-local}; mkdir -p results/pipe3d_laminar/lam; cd results/pipe3d_laminar; rm -f lam/*; TABLE=$R/cases/sco2/independent/co2_8p57MPa.csv; q=${1:-6000}; export OMP_NUM_THREADS=1; NT=4
one() { g=$1; c="nt=$NT ngen=0 lx=20 b=1.5 laminar=1 table=$TABLE qw=$q g=$g stat_every=2 $EXTRA"
  $B/pipe_thermal --table $TABLE --diameter 0.002 --mass-flux 168.0533 --inlet-T 301.15 --wall-flux $q --heat-start 0 --heat-end 0.02 --x-end 0.02 --gravity $g --model laminar --develop 1500 --cells 400 --cluster 2 --dx-max-over-d 0.01 --picard 400 --out lam/march_$g > lam/march_$g.log 2>&1 || { tail -1 lam/march_$g.log; return 1; }
  $B/pipe3d $c nx=128 nr=32 dt=0.02 steps=12000 stat_from=239 log=1000 ckpt=12000 out=lam/p3_${g}_32 > lam/p3_${g}_32.log 2>&1 || { tail -1 lam/p3_${g}_32.log; return 1; }
  python3 $R/src/pipe3d/regrid.py lam/start_$g.ckpt 1.5 64 $NT lam/p3_${g}_32.ckpt:0:1.5:20:256 || return 1
  $B/pipe3d $c nx=256 nr=64 dt=0.01 steps=8000 stat_from=319 log=1000 ckpt=0 restart=lam/start_$g.ckpt out=lam/p3_${g}_64 > lam/p3_${g}_64.log 2>&1 || { tail -1 lam/p3_${g}_64.log; return 1; }; }
one 0 & a=$!; one -9.81 & b=$!; bad=0; wait $a || bad=1; wait $b || bad=1; [ $bad = 0 ] || { echo "FAILED: a run did not finish"; exit 1; }
python3 - <<'P'
import csv,sys,numpy as np
bad=0
def L(f): R=list(csv.DictReader(open(f))); return {k:np.array([float(r[k]) for r in R]) for k in R[0]}
for g in ('0','-9.81'):
    m=L(f'lam/march_{g}_stations.csv'); xm=m['x_over_d']
    for n in (32,64):
        p=L(f'lam/p3_{g}_{n}_pipe_wall.csv'); h=[[float(x) for x in l.split(',')] for l in open(f'lam/p3_{g}_{n}_history.csv').readlines()[1:]]; z=p['x']/2; i=(z>1)&(z<9.5); I=lambda k:np.interp(z,xm,m[k]); rise=I('T_wall')-301.15
        print(f'g={g} nr={n}: wall rise {rise[i].min():.2f}-{rise[i].max():.2f} K, largest difference {abs(p["T_wall"]-I("T_wall"))[i].max():.3f} K ({100*abs((p["T_wall"]-I("T_wall"))/rise)[i].max():.2f}%); wall shear {100*abs(p["tau_wall"]/(I("tau_wall")/(756.31*.2222**2))-1)[i].max():.2f}%; bulk enthalpy rise {100*abs(p["h_bulk"]/((I("h_bulk")-m["h_bulk"][0])/1e5)-1)[i].max():.2f}%; still drifting: wall max {h[-2][3]:.3f} -> {h[-1][3]:.3f} K over the last {h[-1][0]-h[-2][0]:.0f} time units')
        if n==64: bad|=abs((p["T_wall"]-I("T_wall"))/rise)[i].max()>2e-3 or abs(p["tau_wall"]/(I("tau_wall")/(756.31*.2222**2))-1)[i].max()>5e-3 or abs(p["h_bulk"]/((I("h_bulk")-m["h_bulk"][0])/1e5)-1)[i].max()>2e-3
print("FAILED" if bad else "PASSED (finer grid: wall temperature rise within 0.2%, wall shear within 0.5%, enthalpy rise within 0.2%)"); sys.exit(bool(bad))
P
