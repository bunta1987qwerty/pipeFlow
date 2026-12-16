#!/usr/bin/env python3
"""Verification of the confined-flow marching solver (build-local/pipe_march) against exact and standard results.

Exact checks: fully developed laminar pipe, plane channel and concentric annulus (Ri/Ro = 0.5), including the full
annulus velocity profile, plus discrete mass conservation. Convergence: laminar entrance K(inf) and L_hy+ under grid
refinement. Turbulent: fully developed friction against Prandtl's smooth-pipe law, and the momentum balance
(pressure gradient = wall shear) in the developed region.
"""
import csv, math, subprocess, sys, tempfile, os
from pathlib import Path
import numpy as np
root = Path(__file__).resolve().parents[1]
BUILD = Path(os.environ.get("PIPEFLOW_BUILD", root / "build-local"))   # ctest sets it to its build tree
exe = BUILD / "pipe_march"
subprocess.run(["cmake", "--build", str(BUILD), "--target", "pipe_march"], check=True, capture_output=True)
tmp = Path(tempfile.mkdtemp())
failures = []

def run(name, *args):
    out = tmp / name
    subprocess.run([str(exe), *map(str, args), "--out", str(out)], check=True, capture_output=True)
    st = list(csv.DictReader(open(f"{out}_stations.csv")))
    pr = list(csv.DictReader(open(f"{out}_profiles.csv")))
    col = lambda rows, k: np.array([float(r[k]) for r in rows])
    return {k: col(st, k) for k in st[0]}, {k: col(pr, k) for k in pr[0]} if pr else None

def check(label, value, target, tol, rel=True):
    err = abs(value - target) / (abs(target) if rel else 1)
    ok = err <= tol
    print(f"{'PASS' if ok else 'FAIL'} {label}: {value:.6g} vs {target:.6g} ({'rel' if rel else 'abs'} error {err:.2e}, tol {tol:.2g})")
    if not ok: failures.append(label)

re = 1000
# --- exact fully developed laminar states (x+ = 0.15 is far past development) and mass conservation
st, _ = run("pipe", "--geometry", "pipe", "--re", re, "--x-end", 150, "--dx-max", 0.05)
check("laminar pipe u_max/U_b", st["u_max"][-1], 2.0, 2e-4)
check("laminar pipe f_Fanning*Re", st["cf_right"][-1] * re, 16.0, 2e-3)
check("pipe max mass error", st["mass_error"].max(), 0.0, 1e-12, rel=False)
st, _ = run("channel", "--geometry", "channel", "--re", re, "--x-end", 60, "--dx-max", 0.05)
check("laminar channel u_max/U_b", st["u_max"][-1], 1.5, 2e-4)
check("laminar channel f_Fanning*Re", st["cf_right"][-1] * re, 24.0, 2e-3)
k = 0.5
ro, ri = 0.5 / (1 - k), 0.5 * k / (1 - k)
st, pr = run("annulus", "--geometry", "annulus", "--ratio", k, "--re", re, "--x-end", 150, "--dx-max", 0.05, "--profiles", 150)
fre_exact = 16 * (1 - k) ** 2 / (1 + k * k - (1 - k * k) / math.log(1 / k))
fre = (ri * st["cf_left"][-1] + ro * st["cf_right"][-1]) / (ri + ro) * re
check("laminar annulus (k=0.5) f_Fanning*Re, perimeter-mean shear", fre, fre_exact, 2e-3)
r = pr["r_over_dh"]
shape = 1 - (r / ro) ** 2 + (1 - k * k) * np.log(r / ro) / math.log(1 / k)
ru = np.linspace(ri, ro, 20001)
su = 1 - (ru / ro) ** 2 + (1 - k * k) * np.log(ru / ro) / math.log(1 / k)
exact = shape / (np.trapezoid(su * ru, ru) / np.trapezoid(ru, ru))
check("laminar annulus profile, max |u - u_exact|", np.abs(pr["u_over_ub"] - exact).max(), 0.0, 2e-3, rel=False)

# --- laminar entrance: grid and step convergence of K(inf) and L_hy+ (u_max at 99% of fully developed)
for geo, fd, umax, xe in (("pipe", 64, 2.0, 120), ("channel", 96, 1.5, 40)):
    vals = []
    for n, dxm in ((100, 0.04), (200, 0.02), (400, 0.01)):
        st, _ = run(f"{geo}_{n}", "--geometry", geo, "--re", re, "--x-end", xe, "--cells", n, "--dx-max", dxm)
        K = st["pressure_drop"][-1] - fd / re * st["x_over_dh"][-1]
        L = st["x_plus"][np.argmax(st["u_max"] >= 0.99 * umax)]
        vals.append((K, L))
    print(f"     {geo} entrance: K(inf) = {', '.join(f'{v[0]:.4f}' for v in vals)};  L_hy+ = {', '.join(f'{v[1]:.5f}' for v in vals)}  (N = 100, 200, 400)")
    check(f"{geo} K(inf) grid change 200->400", vals[2][0], vals[1][0], 2e-3)
    check(f"{geo} L_hy+ grid change 200->400", vals[2][1], vals[1][1], 2e-3)

# --- turbulent pipe: fully developed friction vs Prandtl's law (Darcy), momentum balance in the developed region
def prandtl(re_):
    f = 0.02
    for _ in range(200): f = (2.0 * math.log10(re_ * math.sqrt(f)) - 0.8) ** -2
    return f
for ret in (1e4, 1e5, 1e6):
    st, _ = run(f"turb_{int(ret)}", "--geometry", "pipe", "--re", ret, "--model", "mixing_length", "--x-end", 150,
                "--dx-max", 0.05, "--cells", 300, "--cluster", 4)
    sel = st["x_over_dh"] > 120
    slope = np.polyfit(st["x_over_dh"][sel], st["pressure_drop"][sel], 1)[0]
    check(f"turbulent pipe Re={ret:.0e} momentum balance: dp slope vs 4 cf", slope, 4 * st["cf_right"][-1], 5e-3)
    check(f"turbulent pipe Re={ret:.0e} Darcy f vs Prandtl smooth-pipe law", 4 * st["cf_right"][-1], prandtl(ret), 5e-2)

# --- turbulent pipe against DNS (Pirozzoli et al., cases/ducts/dns_pipe_friction.csv): friction factor and centreline velocity.
#     Tolerance 2% on f and on U_cl/U_b for Re_b >= 17000; the mixing length is not expected to hold at Re_b = 5300.
dns = {r["case"]: r for r in csv.DictReader(l for l in open(root / "cases/ducts/dns_pipe_friction.csv") if not l.startswith("#"))}
for case in ("B", "E", "G"):
    reb, fd_, ucp = float(dns[case]["re_b"]), float(dns[case]["f"]), float(dns[case]["u_cl_plus"])
    st, _ = run(f"dns_{case}", "--geometry", "pipe", "--re", reb, "--model", "mixing_length", "--x-end", 150,
                "--dx-max", 0.05, "--cells", 300, "--cluster", 4)
    check(f"turbulent pipe Re_b={reb:.0f} Darcy f vs DNS", 4 * st["cf_right"][-1], fd_, 2e-2)
    check(f"turbulent pipe Re_b={reb:.0f} U_cl/U_b vs DNS", st["u_max"][-1], ucp * math.sqrt(fd_ / 8), 2e-2)


# --- rough pipe (Colebrook-consistent roughness shift). Fully developed friction:
#     (a) momentum balance, dp slope = 4 c_f (c_f includes the wall eddy viscosity) -- the check that exposed the Picard cycle;
#     (b) closure convergence (nu_t change between the last two sweeps);
#     (c) against the independent ODE solution verification/fd_pipe_rough.py: same model, different discretization. The smooth
#         pipe differs by 1.1% (outer-scale detection and discretization), so the tolerance is 2.5%;
#     (d) against Colebrook. The shift is calibrated to Colebrook's roughness function, so this tests the rest of the model;
#         the 10% tolerance is a regression guard set from the observed -2..-9%, not an accuracy claim;
#     (e) grid convergence 300 -> 600 cells, and k_s = 0 reproducing the smooth solver exactly.
sys.path.insert(0, str(root / "verification"))
import fd_pipe_rough
for reb, rk in ((1e5, 507), (1e5, 30.6), (1e6, 60), (1e6, 15)):
    ksd = 1 / (2 * rk)
    st, _ = run(f"rough_{reb:.0e}_{rk}", "--geometry", "pipe", "--re", reb, "--model", "mixing_length", "--x-end", 150, "--cells", 300,
                "--cluster", 4, "--dx-max", 0.05, "--roughness", ksd)
    x = st["x_over_dh"]; m = (x > 100) & (x < 149)
    f = np.polyfit(x[m], st["pressure_drop"][m], 1)[0]
    lab = f"rough pipe Re={reb:.0e} r/k_s={rk}"
    check(f"{lab} momentum balance: dp slope vs 4 cf", 4 * st["cf_right"][-2], f, 5e-3)
    check(f"{lab} closure converged (nu_t change, x/D > 100)", st["nut_change"][m].max(), 0.0, 1e-4, rel=False)
    check(f"{lab} Darcy f vs independent ODE", f, fd_pipe_rough.friction(reb, ksd)[0], 2.5e-2)
    check(f"{lab} Darcy f vs Colebrook (regression guard)", f, fd_pipe_rough.colebrook(reb, ksd), 1e-1)
fg = []
for c in (300, 600):
    st, _ = run(f"rough_grid{c}", "--geometry", "pipe", "--re", 1e6, "--model", "mixing_length", "--x-end", 150, "--cells", c,
                "--cluster", 4, "--dx-max", 0.05, "--roughness", 1 / 61.2)
    fg.append(4 * st["cf_right"][-2])
check("rough pipe Re=1e6 r/k_s=30.6 Darcy f, grid change 300->600", fg[1], fg[0], 3e-3)
a, _ = run("smooth_ref", "--geometry", "pipe", "--re", 1e5, "--model", "mixing_length", "--x-end", 30, "--cells", 300, "--cluster", 4)
b, _ = run("smooth_ks0", "--geometry", "pipe", "--re", 1e5, "--model", "mixing_length", "--x-end", 30, "--cells", 300, "--cluster", 4,
           "--roughness", 0)
check("k_s = 0 reproduces the smooth solver (max |dp difference|)", np.abs(a["pressure_drop"] - b["pressure_drop"]).max(), 0.0, 0.0, rel=False)

# Picard convergence (code audit 2026-12-15). Each station now iterates to max|du| < 1e-9; before, a fixed 3 sweeps left
# nu_t up to 56% off its converged value near the inlet, and a 99% thickness snapped to grid nodes made fully developed nu_t
# flicker by 2% (Re 133000). Guards: the closure is converged past x = 1, and a run that cannot converge exits with status 2.
cv, _ = run("conv133k", "--geometry", "pipe", "--re", 133000, "--model", "mixing_length", "--x-end", 150, "--cells", 300, "--cluster", 4, "--dx-max", 0.05)
past = [float(c) for x_, c in zip(cv["x_over_dh"], cv["nut_change"]) if float(x_) > 1]
check("closure converged past x = 1 D, Re 133000 (max nu_t change)", max(past), 0.0, 1e-6, rel=False)
p_ = subprocess.run([str(exe), "--geometry", "pipe", "--re", "1000", "--x-end", "1", "--picard", "1", "--out", str(tmp / "pc1")], capture_output=True)
check("unconverged run (--picard 1) exits with status 2", p_.returncode, 2, 0, rel=False)
print("PASSED" if not failures else f"FAILED: {failures}")
sys.exit(1 if failures else 0)
