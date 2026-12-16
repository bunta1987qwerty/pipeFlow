#!/usr/bin/env python3
"""Verification of the rectangular-duct marching solver (build-local/pipe_rect), laminar, uniform inlet.

1. Fully developed fRe against the exact series solution (Shah & London 1971, Table 13, seven digits) for four aspect ratios:
   Richardson extrapolation of the 32x32 and 64x64 solutions, and the observed order of convergence.
2. Mass conservation at every station.
3. Integral momentum balance: the incremental pressure drop K(inf), from the pressure, equals 2(beta_inf - 1) + 4 int (fRe_wall - fRe) dx+,
   from the momentum flux and the wall shear. The convection is in conservative form (face fluxes from the potential, which
   telescope), so with the wall shear integrated by the scheme's own backward-Euler rule the identity holds discretely: the two
   must agree to the Picard tolerance. This tests conservation of the implementation, not accuracy; accuracy is item 4.
4. Grid convergence of K(inf) (32 -> 64 cells: change below 1%), and its convergence in the marching parameters (step size,
   Picard tolerance, length) at 32x32.
"""
import concurrent.futures as cf, csv, math, subprocess, sys, tempfile, os
from pathlib import Path
root = Path(__file__).resolve().parents[1]
exe = Path(os.environ.get("PIPEFLOW_BUILD", root / "build-local")) / "pipe_rect"   # ctest sets PIPEFLOW_BUILD
tmp = Path(tempfile.mkdtemp()); failures = []
EXACT = {1.0: 14.22708, 0.5: 15.54806, 0.25: 18.23278, 0.125: 20.58464}   # Shah & London 1971, Table 13 (Fanning fRe)
def check(label, value, target, tol, rel=True):
    err = abs(value - target) / (abs(target) if rel else 1); ok = err <= tol
    print(f"{'PASS' if ok else 'FAIL'} {label}: {value:.6g} vs {target:.6g} ({'rel' if rel else 'abs'} error {err:.2e}, tol {tol:.0e})")
    if not ok: failures.append(label)
def run(name, alpha, n, *extra):
    out = tmp / name
    opts = {"--cluster": "1.0", "--x-end": "0.4"}            # defaults of these runs; extra pairs override them
    opts.update({str(k): str(v) for k, v in zip(extra[::2], extra[1::2])})
    subprocess.run([str(exe), "--alpha", str(alpha), "--ny", str(n), "--nz", str(n), *[t for kv in opts.items() for t in kv],
                    "--out", str(out)], check=True, capture_output=True)
    rows = list(csv.DictReader(l for l in open(f"{out}_stations.csv") if not l.startswith("#")))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}
def k_inf(s):
    f = s["dpdx_fre"][-1]; return s["dp_half_rho_ub2"][-1] - 4 * f * s["x_plus"][-1]
jobs = {(a, n): (f"a{a}_n{n}", a, n) for a in EXACT for n in (32, 64)}
jobs.update({("dx", 32): ("dx", 1.0, 32, "--dx-max", 1.25e-4, "--dx-growth", 1.01), ("pic", 32): ("pic", 1.0, 32, "--picard-tol", 1e-10),
             ("long", 32): ("long", 1.0, 32, "--x-end", 0.8)})
with cf.ThreadPoolExecutor(len(jobs)) as ex:
    res = dict(zip(jobs, ex.map(lambda j: run(*j), jobs.values())))
# 1. fully developed fRe
for a, ex_ in EXACT.items():
    f1, f2 = res[(a, 32)]["dpdx_fre"][-1], res[(a, 64)]["dpdx_fre"][-1]
    order = math.log2(abs(f1 - ex_) / abs(f2 - ex_))
    print(f"     alpha={a}: fRe 32x32 {f1:.5f}, 64x64 {f2:.5f}, exact {ex_}; observed order {order:.2f}")
    check(f"fully developed fRe, Richardson(32,64), alpha={a}", f2 + (f2 - f1) / 3, ex_, 2e-4)
    check(f"fully developed fRe, 64x64, alpha={a}", f2, ex_, 2e-3)
# 2. mass
check("mass conservation (max over all stations and runs)", max(max(abs(v) for v in s["mass_error"]) for s in res.values()), 0, 1e-12, rel=False)
# 3. discrete integral momentum balance (conservative convection, backward-Euler shear integral)
def k_mom(s):
    f = s["dpdx_fre"][-1]; x = [0.0] + s["x_plus"]; fw = s["fre_wall"]
    return 2 * (s["beta"][-1] - 1) + 4 * sum((fw[i] - f) * (x[i + 1] - x[i]) for i in range(len(fw)))
for a in EXACT:
    for n in (32, 64):
        check(f"discrete momentum identity K_pressure = K_momentum, alpha={a}, {n}x{n}", k_inf(res[(a, n)]), k_mom(res[(a, n)]), 1e-6, rel=False)
    check(f"K(inf) grid change 32 -> 64, alpha={a}", k_inf(res[(a, 64)]), k_inf(res[(a, 32)]), 1e-2)
    check(f"Picard converged at every station (sweeps below the cap), alpha={a}, 64x64", max(res[(a, 64)]["sweeps"]), 0, 99, rel=False)
# 4. marching parameters
kb = k_inf(res[(1.0, 32)])
check("K(inf) square duct: steps x4 finer, growth 1.03 -> 1.01", k_inf(res[("dx", 32)]), kb, 5e-3)
check("K(inf) square duct: Picard tolerance 1e-8 -> 1e-10", k_inf(res[("pic", 32)]), kb, 1e-6)
check("K(inf) square duct: length x+ 0.4 -> 0.8", k_inf(res[("long", 32)]), kb, 1e-4)
# 5. A run that cannot converge (2 sweeps) exits with status 2, so a script cannot mistake it for a result (code audit 2026-12-15)
p_ = subprocess.run([str(exe), "--ny", "16", "--nz", "16", "--x-end", "0.01", "--picard", "2", "--out", str(Path(tempfile.mkdtemp()) / "pc2")], capture_output=True)
check("unconverged run (--picard 2) exits with status 2", p_.returncode, 2, 0, rel=False)
print("PASSED" if not failures else f"FAILED: {failures}")
sys.exit(1 if failures else 0)
