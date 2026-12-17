#!/usr/bin/env bash
# Test suite of the 3D solver: test.sh [PROGRAM]. About 1 minute on 6 threads. verification/check_pipe3d_laminar.sh compares it with the 2D solver (6 to 11 minutes).
cd "$(dirname "$0")"; P=${1:-../../build-local/pipe3d}; TABLE=../../cases/sco2/independent/co2_8p57MPa.csv; export OMP_NUM_THREADS=${OMP_NUM_THREADS:-6}; D=$(mktemp -d); trap 'rm -rf $D' EXIT; bad=0
ok() { if python3 -c "import sys; sys.exit(not ($2))"; then echo "pass  $1"; else echo "FAIL  $1   [$2]"; bad=$((bad+1)); fi; }
last() { grep '^n ' "$1" | tail -1; }; num() { grep -oE -- "$2" "$1" | tail -1 | grep -oE -- '[-+]?[0-9.]+(e[-+]?[0-9]+)?' | tail -1; }
err() { $P mode=stokes "$@" | tee -a $D/stokes | grep -oE 'L2 error [^,]*' | awk '{print $3}'; }
# 1. exact decaying modes of the viscous operator, across the axis: second order in space
for k in "ux 1" "psi 1" "psi 2"; do set -- $k; a=$(err case=$1 m=$2 nr=24 nt=24 steps=200); b=$(err case=$1 m=$2 nr=48 nt=48 steps=800); ok "exact viscous decay $1 m=$2: error $a -> $b, ratio about 4" "3.3 < $a/$b < 4.8"; done
# 2. kinetic energy without viscosity changes only through the time scheme
$P mode=energy > $D/energy 2>&1; e=$(tail -1 $D/energy | grep -oE 'change [^,]*' | awk '{print $2}'); ok "inviscid kinetic energy of cell-size noise, small time step: relative change $e (known face-average error, 2e-5)" "abs($e) < 5e-5"
# 3. heated pipe with turbulence-like disturbances: balances, range, divergence
c="nx=64 ngen=32 nr=32 nt=32 b=1.5 table=$TABLE noise=0.3 log=100 stat_from=0.1 stat_every=10"
$P $c steps=400 ckpt=400 out=$D/one > $D/one.log; h=$(num $D/one.log 'heat [^ ]*%'); m=$(num $D/one.log 'mass [^ ]*'); v=$(num $D/one.log 'div [^ ]*'); ok "heat balance ($h % of the wall heat)" "abs($h) < 0.01"; ok "mass balance ($m of the inlet flux)" "abs($m) < 1e-4"; ok "continuity ($v)" "$v < 1e-9"
x=$(num $D/one.log 'cold [^ ]*'); ok "no fluid colder than the inlet ($x of the volume)" "$x == 0"
# 3b. the fifth-order scheme for the enthalpy: same balances, almost nothing colder than the inlet, wall temperature close to the default scheme's
$P $c steps=400 ckpt=0 adv=mp5 out=$D/mp5 > $D/mp5.log; h=$(num $D/mp5.log 'heat [^ ]*%'); x=$(num $D/mp5.log 'cold [^ ]*')
w=$(python3 -c "
import csv
a,b=[[float(r['T_wall']) for r in csv.DictReader(open('$D/'+n+'_pipe_wall.csv'))] for n in ('mp5','one')]; print('%.4f'%(max(abs(x-y) for x,y in zip(a,b))/(max(b)-301.15)))"); ok "adv=mp5: heat balance ($h %), $x of the volume colder than the inlet, wall temperature differs by $w of its rise" "abs($h) < 0.01 and $x < 1e-3 and 0 < $w < 0.05"
# 3c. the test scheme `guarded`: balance, and limited everywhere when its threshold is above every enthalpy
$P $c steps=400 ckpt=0 adv=guarded out=$D/gu > $D/gu.log; h=$(num $D/gu.log 'heat [^ ]*%'); x=$(num $D/gu.log 'cold [^ ]*'); $P $c steps=400 ckpt=0 adv=guarded guard=1e9 out=$D/gl > $D/gl.log
cmp -s $D/gl_pipe_wall.csv $D/one_pipe_wall.csv; e=$?; ok "adv=guarded: heat balance ($h %), $x of the volume colder than the inlet; equal to the default scheme with a threshold above all enthalpies (cmp $e)" "abs($h) < 0.2 and $x < 1e-4 and $e == 0"
# 3d. the enthalpy on a grid twice as fine in x and theta (hgrid=2): balances, continuity inside the coarse cells, restart, and a smaller error in laminar heating
$P $c steps=200 ckpt=200 hgrid=2 out=$D/f1 > $D/f1.log; h=$(num $D/f1.log 'heat [^ ]*%'); m=$(num $D/f1.log 'mass [^ ]*'); x=$(num $D/f1.log 'cold [^ ]*'); v=$(num $D/f1.log 'cell [^ ]* after'); ok "hgrid=2: heat balance ($h %), mass ($m), $x of the volume colder than the inlet, continuity not settled inside a coarse cell $v" "abs($h) < 0.02 and abs($m) < 1e-4 and $x == 0 and $v < 1e-11"
$P $c steps=100 ckpt=100 hgrid=2 out=$D/f2 > /dev/null; $P $c steps=100 ckpt=100 hgrid=2 restart=$D/f2.ckpt resume=1 out=$D/f3 > /dev/null
e=$(python3 compare_ckpt.py $D/f1.ckpt $D/f3.ckpt | grep -v field=p | sed 's/.*relative_L2=\([^ ]*\).*/\1/' | sort -g | tail -1); ok "hgrid=2, restart: largest field difference $e" "$e < 1e-10"
mv $D/f2.ckpt.scalar $D/aside; $P $c steps=1 ckpt=0 hgrid=2 restart=$D/f2.ckpt out=$D/f4 > $D/f4.log 2>&1; grep -qi warning $D/f4.log; e=$?; cp $D/f1.ckpt.scalar $D/f2.ckpt.scalar; $P $c steps=1 ckpt=0 hgrid=2 restart=$D/f2.ckpt out=$D/f4 > /dev/null 2>&1; r=$?; ok "hgrid=2: a missing file of the fine enthalpy is reported ($e), one of another field refused (exit $r)" "$e == 0 and $r != 0"
$P $c steps=100 ckpt=50 keep=1 series=100 stat_from=0 stat_every=100 hgrid=2 out=$D/f5 > /dev/null; e=$(python3 - $D/f5 <<'PY'
import sys, csv, struct
f = sys.argv[1]; b = open(f + "_series.bin", "rb").read(); v = struct.unpack("<%df" % (len(b) // 4), b); r = list(csv.DictReader(open(f + "_pipe_wall.csv")))
print(int(len(v) == 1 + len(r) * 8 and all(max(abs(v[1 + 8 * i + k] / float(q[n]) - 1) if float(q[n]) else abs(v[1 + 8 * i + k]) for k, n in ((0, "T_wall"), (2, "tau_wall"), (4, "mass_flux"))) < 1e-5 and abs(v[1 + 8 * i + 3] - float(q["h_bulk"])) < 1e-5 for i, q in enumerate(r))))
PY
); k=$(ls $D/f5.t*.ckpt | head -1); $P $c steps=50 ckpt=50 hgrid=2 restart=$k out=$D/f6 > $D/f6.log 2>&1; grep -qi warning $D/f6.log; w=$?
d=$(python3 compare_ckpt.py $D/f5.ckpt $D/f6.ckpt | grep -v field=p | sed 's/.*relative_L2=\([^ ]*\).*/\1/' | sort -g | tail -1); ok "hgrid=2: time record agrees with the averages; a kept checkpoint continues with its fine enthalpy (difference $d)" "$e == 1 and $w == 1 and $d < 1e-10"
# 4. stop and resume gives the same fields and averages
$P $c steps=200 ckpt=200 out=$D/two > /dev/null; $P $c steps=200 ckpt=200 restart=$D/two.ckpt resume=1 out=$D/res > /dev/null
e=$(python3 compare_ckpt.py $D/one.ckpt $D/res.ckpt | grep -v field=p | sed 's/.*relative_L2=\([^ ]*\).*/\1/' | sort -g | tail -1); ok "restart: largest field difference $e" "$e < 1e-12"; cmp -s $D/one_pipe_wall.csv $D/res_pipe_wall.csv && s=1 || s=0; ok "restart: same averages" "$s == 1"
# 5. automatic time step: lands on t_end, keeps its limit, and gives the averages of a small fixed step
v="nx=64 ngen=32 nr=32 nt=32 b=1.5 table=$TABLE noise=0.6 stat_every=5 stat_from=0.2 steps=100000 log=50 t_end=2 ckpt=0"
$P $v cfl=0.8 dt=0.05 out=$D/auto > $D/auto.log; $P $v dt=2e-3 out=$D/fix > $D/fix.log; f=$(grep '^n ' $D/auto.log | sed 's/.* cfl \([^ ]*\) .*/\1/' | sort -g | tail -1); e=$(last $D/auto.log | awk '{print $4}')
w=$(python3 -c "
import csv
a,b=[[float(r['T_wall']) for r in csv.DictReader(open('$D/'+n+'_pipe_wall.csv'))] for n in ('auto','fix')]; print('%.4f'%(max(abs(x-y) for x,y in zip(a,b))/(max(b)-301.15)))"); ok "automatic time step: ends at t = $e, largest cfl $f, averaged wall temperature differs by $w of its rise" "$e == 2.0 and $f < 0.9 and $w < 0.01"
# 6. acceleration on the axis: the exact flow crosses it, and the error in the innermost rings must fall with the grid
e=$($P mode=accel | grep '  ut' | awk -F: '{print $2}' | awk '{print $1}' | tr '\n' ' '); set -- $e; ok "acceleration next to the axis: errors $e on three grids" "$3 < 0.1 and $3 < 0.7 * $2 and $2 < 0.5 * $1"
# 7. operators of the energy budget on an exact field
e=$(for n in 32 64; do python3 budget.py --test $n; done | sed 's/.*r < 0.9 \([^;]*\);.*/\1/' | tr '\n' ' '); set -- $e; ok "budget operators: errors $e on 32 and 64 rings" "$2 < 0.1 and $2 < 0.4 * $1"
# 7b. time record and kept checkpoints: the record equals the averages file of the same single sample
$P nx=16 ngen=8 nr=16 nt=16 steps=4 ckpt=2 keep=1 series=4 stat_from=0 stat_every=4 out=$D/se > /dev/null; e=$(python3 - $D/se <<'PY'
import sys, csv, struct
f = sys.argv[1]; b = open(f + "_series.bin", "rb").read(); v = struct.unpack("<%df" % (len(b) // 4), b); r = list(csv.DictReader(open(f + "_pipe_wall.csv")))
print(int(len(v) == 1 + 16 * 8 and all(abs(v[1 + 8 * i + 2] - float(q["tau_wall"])) + abs(v[1 + 8 * i + 4] - float(q["mass_flux"])) < 1e-5 for i, q in enumerate(r))))
PY
); ok "time record agrees with the averages, $(ls $D/se.t*.ckpt | wc -l) checkpoints kept" "$e == 1 and $(ls $D/se.t*.ckpt | wc -l) == 2"
# 8. refuses what it cannot do
$P nx=16 ngen=8 nr=16 nt=16 steps=2 ckpt=0 qw=100 out=$D/q > /dev/null 2>&1; e=$?; ok "refuses a heat flux without a property table (exit $e)" "$e == 1"
v="nx=16 ngen=8 nr=16 nt=16 b=1.5 table=$TABLE steps=2"; $P $v ckpt=2 out=$D/geo > /dev/null; $P $v ckpt=0 restart=$D/geo.ckpt out=$D/g2 > /dev/null 2>&1; e=$?; $P $v lx=2 ckpt=0 restart=$D/geo.ckpt out=$D/g2 > /dev/null 2>&1; f=$?; ok "refuses a restart field of another pipe length (exit $e with the same, $f with another)" "$e == 0 and $f == 1"
$P $c qw=300000 steps=1000 ckpt=0 drho=step out=$D/hot > $D/hot.log 2>&1; r=$?; ok "stops when the property table is left (exit $r)" "$r != 0"
$P $c nonsense=1 out=$D/no > /dev/null 2>&1; r=$?; ok "refuses an unknown option (exit $r)" "$r != 0"
[ $bad = 0 ] && echo "ALL PASSED" || { echo "$bad FAILED"; exit 1; }
