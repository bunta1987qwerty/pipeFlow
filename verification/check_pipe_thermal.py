#!/usr/bin/env python3
"""Verification of the heated variable-property tube solver (build-local/pipe_thermal)."""
import csv, math, subprocess, sys, tempfile, os
from pathlib import Path
import numpy as np
root = Path(__file__).resolve().parents[1]
exe = Path(os.environ.get("PIPEFLOW_BUILD", root / "build-local")) / "pipe_thermal"   # ctest sets PIPEFLOW_BUILD
tmp = Path(tempfile.mkdtemp()); failures = []
def run(name, table, *args):
    out = tmp / name
    subprocess.run([str(exe), "--table", str(root / "cases/sco2" / table), *map(str, args), "--out", str(out)], check=True, capture_output=True)
    rows = list(csv.DictReader(open(f"{out}_stations.csv")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
def check(label, value, target, tol, rel=True):
    err = abs(value - target) / (abs(target) if rel else 1); ok = err <= tol
    print(f"{'PASS' if ok else 'FAIL'} {label}: {value:.6g} vs {target:.6g} ({'rel' if rel else 'abs'} error {err:.2e}, tol {tol:.0e})")
    if not ok: failures.append(label)
# 1. property backend against IAEA-TECDOC-1900 Table 3.4 (CO2, 8 MPa): peak cp 35.27 kJ/kg K at T_pc = 307.85 K
tab = np.array([list(map(float, l.split(","))) for l in open(root / "cases/sco2/co2_8MPa.csv") if l[0].isdigit()])
i = int(np.argmax(tab[:, 5]))
check("CO2 8 MPa peak cp [kJ/kg K] vs IAEA-TECDOC-1900", tab[i, 5] / 1e3, 35.27, 5e-3)
check("CO2 8 MPa pseudocritical T [K] vs IAEA-TECDOC-1900", tab[i, 1], 307.85, 0.1, rel=False)
# 2. laminar, constant properties, uniform heat flux, developed velocity: Nu -> 48/11 (exact)
s = run("lam", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", 50, "--inlet-T", 300, "--wall-flux", 1000,
        "--heat-start", 0.4, "--heat-end", 2.4, "--x-end", 2.4, "--model", "laminar", "--cells", 200, "--cluster", 2)
check("laminar Nu, thermally developed, uniform flux", s["nu_bulk"][-1], 48 / 11, 1e-3)
check("laminar energy balance", np.abs(s["energy_error"]).max(), 0, 1e-8, rel=False)
# 3. turbulent, constant properties: Nu against Gnielinski (stated accuracy about 10%)
for pr, table in ((1, "const_pr1.csv"), (5, "const_pr5.csv")):
    for re in (1e4, 5e4, 2e5):
        s = run(f"t{pr}_{re:.0f}", table, "--diameter", 0.01, "--mass-flux", re * 1e-3 / 0.01, "--inlet-T", 300, "--wall-flux", 20000,
                "--heat-start", 0.4, "--heat-end", 1.2, "--x-end", 1.2, "--cells", 250, "--cluster", 3.5)
        f = (0.79 * math.log(re) - 1.64) ** -2
        g = (f / 8) * (re - 1000) * pr / (1 + 12.7 * math.sqrt(f / 8) * (pr ** (2 / 3) - 1))
        check(f"turbulent Nu vs Gnielinski, Pr={pr}, Re={re:.0e}", s["nu_bulk"][-1], g, 0.10)
# 3b. turbulent, constant properties: Nu against DNS with constant wall heat flux (Pirozzoli et al.), Re_b >= 17000, Pr 0.5-16
dns = {(r["re_b"], r["pr"]): float(r["nu"]) for r in csv.DictReader(l for l in open(root / "cases/ducts/dns_pipe_nusselt.csv") if not l.startswith("#")) if r["forcing"] == "CHF"}
for reb, pr in (("17001", "1.0"), ("82501", "0.5"), ("44000", "16.0"), ("284998", "1.0")):
    table = tmp / f"pr{pr}.csv"
    subprocess.run([sys.executable, str(root / "scripts/make_property_table.py"), "const", "1000", "1e-3", repr(4.18 / float(pr)), "4180", str(table)], check=True, capture_output=True)
    s = run(f"dns_{reb}_{pr}", str(table), "--diameter", 0.01, "--mass-flux", float(reb) * 1e-3 / 0.01, "--inlet-T", 300, "--wall-flux", 20000,
            "--heat-start", 0.4, "--heat-end", 1.6, "--x-end", 1.6, "--cells", 250, "--cluster", 3.5)
    check(f"turbulent Nu vs DNS (constant wall flux), Pr={pr}, Re_b={reb}", s["nu_bulk"][-1], dns[(reb, pr)], 0.05)
# 3c. the DNS comparison is converged in heated length and radial grid at the Prandtl extremes (Re_b = 44000)
for pr in ("0.0625", "16.0"):
    table = tmp / f"pr{pr}.csv"
    subprocess.run([sys.executable, str(root / "scripts/make_property_table.py"), "const", "1000", "1e-3", repr(4.18 / float(pr)), "4180", str(table)], check=True, capture_output=True)
    nu = {}
    for L, n in ((120, 250), (240, 250), (120, 400)):
        s = run(f"conv_{pr}_{L}_{n}", str(table), "--diameter", 0.01, "--mass-flux", 44000 * 1e-3 / 0.01, "--inlet-T", 300, "--wall-flux", 20000,
                "--heat-start", 0.4, "--heat-end", 0.4 + L * 0.01, "--x-end", 0.4 + L * 0.01, "--cells", n, "--cluster", 3.5)
        nu[(L, n)] = s["nu_bulk"][-1]
    check(f"DNS-comparison Nu, Pr={pr}: heated length 120 -> 240 D", nu[(240, 250)], nu[(120, 250)], 5e-3)
    check(f"DNS-comparison Nu, Pr={pr}: radial cells 250 -> 400", nu[(120, 400)], nu[(120, 250)], 5e-3)
# 4. sCO2 (Kim et al. conditions, q = 20 kW/m2, upward): energy balance and grid/step convergence of the wall temperature
tw = []
for n, dxm in ((150, 0.1), (250, 0.05), (400, 0.025)):
    s = run(f"co2_{n}", "co2_8MPa.csv", "--diameter", 0.0078, "--mass-flux", 314, "--inlet-T", 288.15, "--wall-flux", 20000,
            "--heat-start", 0.312, "--heat-end", 1.521, "--x-end", 1.521, "--gravity", -9.81, "--cells", n, "--cluster", 3.5, "--dx-max-over-d", dxm)
    z = s["x_over_d"] - 40
    tw.append([np.interp(zz, z, s["T_wall"]) for zz in (20, 60, 100, 150)])
    if n == 250: check("sCO2 energy balance (max over stations)", np.abs(s["energy_error"]).max(), 0, 1e-6, rel=False)
tw = np.array(tw)
print("     sCO2 wall T [K] at z/D 20,60,100,150 for 150/250/400 cells:", "; ".join(" ".join(f"{v:.2f}" for v in row) for row in tw))
check("sCO2 wall T grid change 250->400 cells (max over 4 stations) [K]", np.abs(tw[2] - tw[1]).max(), 0, 0.2, rel=False)
# 5. transport models (MK, SST, SA): (a) the marching solution after 200 D agrees with an independent fully developed solver
#    (verification/fd_pipe_rans.py, transcribed from the Otero et al. reference implementation); (b) heated sCO2 runs conserve
#    energy and converge every Picard step; (c) grid convergence of the deterioration peak at 30 kW/m2.
py = str(root / ".venv/bin/python") if (root / ".venv/bin/python").exists() else sys.executable
for m in ("mk", "sst", "sa"):
    for re in (5300, 44000):
        G = re * 1e-3 / 0.01
        s = run(f"fd_{m}_{re}", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", G, "--inlet-T", 300, "--wall-flux", 0, "--heat-start", 0,
                "--heat-end", 0, "--x-end", 2.0, "--cells", 250, "--cluster", 3.5, "--turbulence", m, "--develop", 100)
        o = subprocess.run([py, "-W", "ignore", str(root / "verification/fd_pipe_rans.py"), m, str(re), "400" if m == "sst" else "200"],
                           capture_output=True, text=True, check=True).stdout
        check(f"{m.upper()} fully developed f, marching vs independent solver, Re_b={re}", 8 * s["tau_wall"][-1] / (1000 * (G / 1000) ** 2),
              float(o.split("f=")[1].split()[0]), 5e-3)
# 5b. MK wall dissipation eps_w = F nu k_1/y_1^2: F = 2 (derived, k ~ a y^2) against F = 1 (reference code), y_1+ < 0.2
for re in (5300, 44000):
    G = re * 1e-3 / 0.01; fr = {}
    for F in (1, 2):
        s = run(f"ew{F}_{re}", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", G, "--inlet-T", 300, "--wall-flux", 0, "--heat-start", 0,
                "--heat-end", 0, "--x-end", 2.0, "--cells", 250, "--cluster", 3.5, "--turbulence", "mk", "--develop", 100, "--eps-wall-factor", F)
        fr[F] = 8 * s["tau_wall"][-1] / (1000 * (G / 1000) ** 2)
    check(f"MK friction, wall dissipation factor 1 vs 2, Re_b={re}", fr[1], fr[2], 1e-3)
pk = {}
for F in (1, 2):
    s = run(f"ew{F}_kim30", "co2_8MPa.csv", "--diameter", 0.0078, "--mass-flux", 314, "--inlet-T", 288.15, "--wall-flux", 30000,
            "--heat-start", 0.312, "--heat-end", 1.521, "--x-end", 1.521, "--gravity", -9.81, "--cells", 250, "--cluster", 3.5,
            "--dx-max-over-d", 0.05, "--develop", 100, "--turbulence", "mk", "--density-correction", 1, "--eps-wall-factor", F)
    pk[F] = s["T_wall"].max()
check("MK-rho deterioration peak T_wall, wall dissipation factor 1 vs 2 [K]", pk[1], pk[2], 0.5, rel=False)
peaks = {}
for m, extra, cells in (("mkrho", ("--turbulence", "mk", "--density-correction", 1), (250, 400)), ("sst", ("--turbulence", "sst"), (600, 900))):
    for n in cells:
        s = run(f"kim30_{m}_{n}", "co2_8MPa.csv", "--diameter", 0.0078, "--mass-flux", 314, "--inlet-T", 288.15, "--wall-flux", 30000,
                "--heat-start", 0.312, "--heat-end", 1.521, "--x-end", 1.521, "--gravity", -9.81, "--cells", n, "--cluster", 3.5,
                "--dx-max-over-d", 0.05, "--develop", 100, *extra)
        if n == cells[0]:
            check(f"{m} sCO2 30 kW/m2 energy balance (max over stations)", np.abs(s["energy_error"]).max(), 0, 1e-6, rel=False)
            check(f"{m} sCO2 30 kW/m2 Picard converged at every step (max iterations < 400)", s["picard_iterations"].max(), 0, 399, rel=False)
        peaks[(m, n)] = s["T_wall"].max()
for q in (23000, 30000):   # Spalart-Allmaras with density correction: energy, convergence and grid change of the whole wall-temperature curve
    zq = np.linspace(2, 154, 400); tg = []
    for n in (250, 400):
        s = run(f"kim{q//1000}_sarho_{n}", "co2_8MPa.csv", "--diameter", 0.0078, "--mass-flux", 314, "--inlet-T", 288.15, "--wall-flux", q,
                "--heat-start", 0.312, "--heat-end", 1.521, "--x-end", 1.521, "--gravity", -9.81, "--cells", n, "--cluster", 3.5,
                "--dx-max-over-d", 0.05, "--develop", 100, "--turbulence", "sa", "--density-correction", 1)
        tg.append(np.interp(zq, s["x_over_d"] - 40, s["T_wall"]))
        if n == 250:
            check(f"SA-rho sCO2 {q//1000} kW/m2 energy balance (max over stations)", np.abs(s["energy_error"]).max(), 0, 1e-6, rel=False)
            check(f"SA-rho sCO2 {q//1000} kW/m2 most Picard iterations at any station (cap 400)", s["picard_iterations"].max(), 0, 399, rel=False)
    check(f"SA-rho T_wall at {q//1000} kW/m2, 250 -> 400 cells, largest change for z/D > 2 [K]", np.abs(tg[1] - tg[0]).max(), 0, 0.5, rel=False)
check("MK-rho deterioration peak T_wall, 250 -> 400 cells [K]", peaks[("mkrho", 400)], peaks[("mkrho", 250)], 0.5, rel=False)
check("SST deterioration peak T_wall, 600 -> 900 cells [K]", peaks[("sst", 900)], peaks[("sst", 600)], 2.0, rel=False)
# 6. Uniform wall temperature (--wall-T): the wall flux follows from the wall cell's balance.
#    (a) Graetz problem against the series of verification/graetz.py (own eigen-solver; lambda_1 = 2.7044, Nu_inf = 3.65679):
#        laminar, Pr = 1, Re = 500, velocity fully developed by a 100 D isothermal run, x* = x/(D Re Pr) = x/5 m.
#        The error is first order in the marching step (0.48% at x* = 1e-3 with the default steps), so the developing values
#        get 0.6% and a step-refinement check; the radial grid has no visible effect (100-800 cells).
sys.path.insert(0, str(root / "verification"))
import graetz
def graetz_run(tag, *extra):
    return run(tag, "const_pr1.csv", "--diameter", 0.01, "--mass-flux", 50, "--inlet-T", 300, "--wall-T", 310, "--heat-start", 0,
               "--heat-end", 0.5, "--x-end", 0.5, "--model", "laminar", "--cells", 200, "--develop", 100, *extra)
s = graetz_run("graetz")
xs = s["x_m"] / 5.0
for xq in (1e-3, 5e-3, 2e-2):
    check(f"Graetz local Nu at x* = {xq:g} (wall temperature)", float(np.interp(xq, xs, s["nu_bulk"])), graetz.nusselt(xq), 6e-3)
check("Graetz Nu at x* = 0.1 (series there; Nu_inf = 3.65679 is 0.04% lower)", s["nu_bulk"][-1], graetz.nusselt(xs[-1]), 5e-4)
check("Graetz energy conservation (wall flux from the wall-cell balance)", np.abs(s["energy_error"]).max(), 0.0, 1e-9, rel=False)
sf = graetz_run("graetz_fine", "--dx-max-over-d", 0.002)
check("Graetz local Nu at x* = 5e-3, step 0.002 D (first order in x)", float(np.interp(5e-3, sf["x_m"] / 5.0, sf["nu_bulk"])), graetz.nusselt(5e-3), 5e-4)
#    (b) turbulent, constant properties, Re = 5e4, Pr = 1: Nu at a uniform wall temperature against Gnielinski (5%), and below
#        the uniform-flux value of the same closure (no source for the exact ratio was checked; observed 0.980-0.982).
re_t = 5e4; f_g = (0.79 * math.log(re_t) - 1.64) ** -2; nu_gn = f_g / 8 * (re_t - 1000)
for m in ("ml", "mk", "sst"):
    common = ["--diameter", 0.01, "--mass-flux", 5000, "--inlet-T", 300, "--heat-start", 0, "--heat-end", 1.5, "--x-end", 1.5,
              "--turbulence", m, "--cells", 250, "--develop", 100]
    sT = run(f"wallT_{m}", "const_pr1.csv", *common, "--wall-T", 301)
    sq = run(f"wallq_{m}", "const_pr1.csv", *common, "--wall-flux", 5000)
    check(f"turbulent Nu at uniform wall temperature vs Gnielinski, {m}, Re=5e4 Pr=1", sT["nu_bulk"][-1], nu_gn, 5e-2)
    check(f"Nu_T/Nu_q of the same closure (in (0.95, 1): 0.975 +- 0.025), {m}", sT["nu_bulk"][-1] / sq["nu_bulk"][-1], 0.975, 0.0249999, rel=False)
#    (c) sCO2 cooled through T_pc at a uniform wall temperature (330 K inlet, 295 K wall, Kim geometry, upward):
#        energy balance and Picard convergence for the mixing length and SST.
for m in ("ml", "sst"):
    sc = run(f"cool_{m}", "co2_8MPa.csv", "--diameter", 0.0078, "--mass-flux", 314, "--inlet-T", 330, "--wall-T", 295,
             "--heat-start", 0.312, "--heat-end", 1.521, "--x-end", 1.521, "--gravity", -9.81, "--cluster", 3.5,
             "--dx-max-over-d", 0.05, "--develop", 100, "--cells", 250, "--turbulence", m)
    check(f"sCO2 cooling at uniform wall temperature, {m}: energy conservation", np.abs(sc["energy_error"]).max(), 0.0, 1e-7, rel=False)
    check(f"sCO2 cooling at uniform wall temperature, {m}: every station converged", float((sc["picard_iterations"] >= (100 if m == "ml" else 400)).sum()), 0, 0, rel=False)
    check(f"sCO2 cooling, {m}: wall heat flux negative (heat leaves the fluid)", float((sc["q_wall"][sc["x_m"] > 0.32] < 0).all()), 1, 0, rel=False)
# 7. Axial wall profiles (--wall-flux-profile / --wall-T-profile, CSV x [m], value), laminar Pr = 1, Re = 500:
#    (a) a constant flux profile reproduces --wall-flux byte for byte (Kim 30 kW/m2, upward);
#    (b) q = q0 sin(pi x/L): constant properties give T_b(x) = T_in + 4 q0 L (1 - cos(pi x/L))/(pi G c_p D) exactly; the profile is
#        sampled at step midpoints (second order: 0.0005 K of a 24 K rise; end-of-step sampling gave 0.009 K);
#    (c) a linearly rising wall temperature gives, once developed, a uniform wall flux, so Nu -> 48/11 (not the Graetz 3.657).
prof = tmp / "profiles"; prof.mkdir(exist_ok=True)
(prof / "const.csv").write_text("x_m,q\n0,30000\n2,30000\n")
kim = ["--diameter", 0.0078, "--mass-flux", 314, "--inlet-T", 288.15, "--heat-start", 0.312, "--heat-end", 1.521, "--x-end", 1.521,
       "--gravity", -9.81, "--cells", 250, "--cluster", 3.5, "--dx-max-over-d", 0.05]
a_ = run("kim_profile", "co2_8MPa.csv", *kim, "--wall-flux-profile", prof / "const.csv")
b_ = run("kim_uniform", "co2_8MPa.csv", *kim, "--wall-flux", 30000)
check("constant flux profile reproduces --wall-flux (max |T_wall difference|)", np.abs(a_["T_wall"] - b_["T_wall"]).max(), 0.0, 0.0, rel=False)
xs_ = np.linspace(0, 1, 201)
np.savetxt(prof / "cos.csv", np.c_[xs_, 20000 * np.sin(np.pi * xs_)], delimiter=",", header="x_m,q", comments="")
c_ = run("cos_flux", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", 50, "--inlet-T", 300, "--wall-flux-profile", prof / "cos.csv",
         "--heat-start", 0, "--heat-end", 1, "--x-end", 1, "--model", "laminar", "--develop", 100)
tb = 300 + 4 * 20000 / (np.pi * 50 * 4180 * 0.01) * (1 - np.cos(np.pi * c_["x_m"]))
check("cosine wall-flux profile: bulk temperature vs exact integral [K]", np.abs(c_["T_bulk"] - tb).max(), 0.0, 2e-3, rel=False)
(prof / "lin.csv").write_text("x_m,T\n0,300\n2,310\n")
l_ = run("lin_T", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", 50, "--inlet-T", 300, "--wall-T-profile", prof / "lin.csv",
         "--heat-start", 0, "--heat-end", 2, "--x-end", 2, "--model", "laminar", "--develop", 100)
check("linear wall-temperature profile: developed Nu vs 48/11", l_["nu_bulk"][-1], 48 / 11, 1e-3)
check("linear wall-temperature profile: energy conservation (x > 1 mm)", np.abs(l_["energy_error"][l_["x_m"] > 1e-3]).max(), 0.0, 1e-8, rel=False)
# 8. Robustness (code audit 2026-12-15): failures must be loud, and the requested heat must be the heat applied.
def rc(*args):   # exit status and stderr of a run that may fail
    p = subprocess.run([str(exe), *map(str, args)], capture_output=True, text=True)
    return p.returncode, p.stderr
pr1 = ["--table", root / "cases/sco2/const_pr1.csv", "--diameter", 0.01, "--mass-flux", 100, "--inlet-T", 300, "--cells", 20]
# (a) heated section not aligned with the steps: the steps land on its ends, so the enthalpy gain is the requested 4 q L/(G D)
o_ = run("offgrid", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", 100, "--inlet-T", 300, "--cells", 20, "--wall-flux", 20000,
         "--heat-start", 0.0052, "--heat-end", 0.0148, "--x-end", 0.02, "--dx-max-over-d", 0.5, "--model", "laminar")
check("heated section off the step grid: enthalpy gain vs 4 q L/(G D)", o_["h_bulk"][-1] - o_["h_bulk"][0], 4 * 20000 * 0.0096 / (100 * 0.01), 1e-9)
# (b) a run that cannot converge (one Picard sweep) exits with status 2 unless --allow-unconverged 1
code, err = rc(*pr1, "--wall-flux", 20000, "--heat-start", 0, "--heat-end", 0.02, "--x-end", 0.02, "--picard", 1, "--out", tmp / "pc1")
check("unconverged run (--picard 1) exits with status 2", code, 2, 0, rel=False)
code, err = rc(*pr1, "--wall-flux", 20000, "--heat-start", 0, "--heat-end", 0.02, "--x-end", 0.02, "--picard", 1, "--allow-unconverged", 1, "--out", tmp / "pc1b")
check("... and with --allow-unconverged 1 exits with status 0", code, 0, 0, rel=False)
# (c) degenerate input is rejected with a message (it crashed before: exit 139)
code, err = rc(*pr1, "--wall-flux", 20000, "--heat-start", 0, "--heat-end", 1e-13, "--x-end", 1e-13, "--out", tmp / "tiny")
check("x_end = 1e-13 m is rejected with status 1 (no crash)", code, 1, 0, rel=False)
bad = tmp / "bad_cp.csv"; bad.write_text("h,T,rho,mu,k,cp\n1,300,1000,0.001,0.6,4180\n2,301,1000,0.001,0.6,-4180\n")
code, err = rc("--table", bad, "--diameter", 0.01, "--mass-flux", 100, "--inlet-T", 300, "--wall-flux", 1, "--heat-start", 0, "--heat-end", 0.01, "--x-end", 0.01, "--out", tmp / "bad")
check("property table with negative cp is rejected (status 1, names the line)", code + (0 if "line 3" in err else 10), 1, 0, rel=False)
code, err = rc(*pr1, "--wall-flux", "nan", "--heat-start", 0, "--heat-end", 0.02, "--x-end", 0.02, "--out", tmp / "nan")
check("non-finite option value (nan) is rejected", code, 1, 0, rel=False)
# (d) request 11: convergence on the last allowed sweep counts as converged (it was halved needlessly); a heated section
#     thinner than 1e-8 D is rejected (it was silently skipped); a 'nan' first data row is rejected (it was taken as a header)
nz = ["--wall-flux", 0, "--heat-start", 0, "--heat-end", 0, "--x-end", 1e-7, "--model", "laminar"]
l50 = run("last50", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", 100, "--inlet-T", 300, "--cells", 20, *nz, "--picard", 50)
k_ = int(l50["picard_iterations"][0])
lk = run("lastk", "const_pr1.csv", "--diameter", 0.01, "--mass-flux", 100, "--inlet-T", 300, "--cells", 20, *nz, "--picard", k_)
check(f"converging exactly on the last allowed sweep ({k_}) is accepted: stations", len(lk["x_m"]), 1, 0, rel=False)
code, err = rc(*pr1, "--wall-flux", 20000, "--heat-start", 1e-14, "--heat-end", 2e-14, "--x-end", 1e-5, "--out", tmp / "thin")
check("heated section thinner than 1e-8 D is rejected (status 1)", code, 1, 0, rel=False)
src_ = (root / "cases/sco2/const_pr1.csv").read_text().splitlines()
nanf = tmp / "nan_first.csv"; nanf.write_text("\n".join([src_[0], "nan,200,1000,0.001,4.18,4180", *src_[1:]]) + "\n")
code, err = rc("--table", nanf, "--diameter", 0.01, "--mass-flux", 100, "--inlet-T", 300, "--wall-flux", 1, "--heat-start", 0, "--heat-end", 0.01, "--x-end", 0.01, "--out", tmp / "nanf")
check("property table with a 'nan' first data row is rejected (status 1)", code, 1, 0, rel=False)
print("PASSED" if not failures else f"FAILED: {failures}")
sys.exit(1 if failures else 0)
