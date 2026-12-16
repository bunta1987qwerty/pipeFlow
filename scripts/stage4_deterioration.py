#!/usr/bin/env python3
"""Deterioration beyond the Kim et al. runs: (a) the closures on data independent of that experiment, (b) sensitivity of the
predicted peaks to the heat flux, (c) axial conduction in the tube wall. All closure constants are the published ones.

(a) cases/sco2/independent: DNS of He (2021), case A (upward) and B (no gravity), and the Ottawa 8 mm tube, case 1.
(b) q_w -5% and +5% at the 30 kW/m2 Kim condition.
(c) thin-wall balance per unit inner area, q_in = q_gen + kt T_w'', kt = k_w (Do^2 - Di^2)/(4 Di). kt = 0.035 W/K is about 2 mm of
    steel; the real wall is not documented. The wall starts 5 D upstream of the heating (q_gen = 0 there) and has zero-flux ends. Each pass
    marches the fluid with the current q_in, forms the balance residual R_i = q_gen - q_in + kt T_w'' with the marched T_w, and corrects
    q_in by h dT, where (h - kt d2/dx2) dT = R. Converged when max |R| < 0.5% of q_w, so the balance itself is tested.
Writes results/stage4/ind_*, sens_*, wall_* and wall_conduction.csv.
"""
import concurrent.futures as cf, csv, os, subprocess
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1]; O = R / "results/stage4"; EXE = str(R / "build-local/pipe_thermal"); I = R / "cases/sco2/independent"
MODELS = {"ml": ["--turbulence", "ml", "--cells", "250", "--picard", "400"], "mkrho": ["--turbulence", "mk", "--density-correction", "1", "--cells", "250"],
          "sst": ["--turbulence", "sst", "--cells", "600"], "sa": ["--turbulence", "sa", "--cells", "250"],
          "sarho": ["--turbulence", "sa", "--density-correction", "1", "--cells", "250"]}
COMMON = ["--develop", "100", "--cluster", "3.5", "--dx-max-over-d", "0.05"]
def run(tag, args): subprocess.run([EXE, *map(str, args), *COMMON, "--out", str(O / tag)], check=True, capture_output=True)
def stations(tag):
    r = list(csv.DictReader(open(O / f"{tag}_stations.csv"))); return {k: np.array([float(a[k]) for a in r]) for k in ("x_m", "T_wall", "T_bulk")}
# table, D [m], G [kg/m2s], T_in [K], q_w [W/m2], heated length [D], g_x
IND = {"dnsA": ("co2_8p57MPa.csv", 0.002, 167, 301.15, 30870, 40, -9.81), "dnsB": ("co2_8p57MPa.csv", 0.002, 167, 301.15, 30870, 40, 0),
       "ottawa": ("co2_8p34MPa.csv", 0.008, 400.7, 288.05, 35400, 242.5, -9.81)}
def independent(c, m):
    t, D, G, T, q, L, g = IND[c]
    run(f"ind_{c}_{m}", ["--table", I / t, "--diameter", D, "--mass-flux", G, "--inlet-T", T, "--wall-flux", q, "--heat-start", 0, "--heat-end", L * D, "--x-end", L * D, "--gravity", g, *MODELS[m]])
KIM = ["--table", R / "cases/sco2/co2_8MPa.csv", "--diameter", 0.0078, "--mass-flux", 314, "--inlet-T", 288.15, "--heat-start", 0.312, "--heat-end", 1.521, "--x-end", 1.521, "--gravity", -9.81]
def sensitivity(m, f): run(f"sens_{m}_q{f}", [*KIM, "--wall-flux", 30000 * f / 100, *MODELS[m]])
def wall(m, kt, q=30000.0, n=1280, tol=0.005):
    D, x0, x1 = 0.0078, 0.312 - 5 * 0.0078, 1.521; dx = (x1 - x0) / n; x = x0 + dx * (np.arange(n) + 0.5); tag = f"wall_{m}" + ("" if n == 1280 else f"_n{n}")
    qgen = q * np.clip((x + dx / 2 - 0.312) / dx, 0, 1); c = kt / dx ** 2; s0 = stations(f"kim_{m}_q30_upward")   # no conduction
    h = np.maximum(q / np.maximum(np.interp(x, s0["x_m"], s0["T_wall"] - s0["T_bulk"]), 1e-3), 500.0); h = np.minimum(h, 5000.0)
    L = np.diag(np.full(n, -2.0)) + np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1); L[0, 0] = L[-1, -1] = -1
    A = np.diag(h) - c * L; qp = qgen + c * L @ np.linalg.solve(A, qgen); geom = KIM.copy(); geom[geom.index("--heat-start") + 1] = x0
    for it in range(200):
        xp = np.r_[x0, x, x1]; (O / f"{tag}_flux.csv").write_text("x,q\n" + "".join(f"{a:.12g},{b:.12g}\n" for a, b in zip(xp, np.r_[qp[0], qp, qp[-1]])))
        run(tag, [*geom, "--wall-flux-profile", O / f"{tag}_flux.csv", *MODELS[m]])
        s = stations(tag); Tw = np.interp(x, s["x_m"], s["T_wall"]); res = qgen - qp + c * L @ Tw
        if os.environ.get("WALL_DEBUG"): print(tag, it, f"max|R|/q {np.abs(res).max() / q:.4f} at z/D {(x[np.abs(res).argmax()] - 0.312) / D:.1f}", flush=True)
        if np.abs(res).max() < tol * q: break
        qp = qp + 0.5 * h * np.linalg.solve(A, res)
    else: raise SystemExit(f"{tag}: wall-conduction iteration did not converge")
    z = (x - 0.312) / D; i = (z > 0) & (z < 100); T0 = np.interp(x, s0["x_m"], s0["T_wall"])
    return m, n, kt, T0[i].max() - 273.15, Tw[i].max() - 273.15, np.interp(100, z, T0) - 273.15, np.interp(100, z, Tw) - 273.15, np.abs(res).max() / q, abs(qp.sum() / qgen.sum() - 1)
with cf.ThreadPoolExecutor(min(20, os.cpu_count() or 1)) as ex:
    jobs = [ex.submit(independent, c, m) for c in IND for m in MODELS] + [ex.submit(sensitivity, m, f) for m in ("mkrho", "sarho") for f in (95, 105)]
    walls = [ex.submit(wall, m, 0.035, n=n) for m in ("mkrho", "sarho") for n in (1280, 640)]   # second grid: discretization check
    for j in jobs: j.result()
    rows = [w.result() for w in walls]
(O / "wall_conduction.csv").write_text("model,wall_cells,kt_W_per_K,peak_no_conduction_C,peak_C,T100_no_conduction_C,T100_C,max_residual_over_q,heat_balance_error\n" + "".join(",".join([r[0]] + [f"{v:.6g}" for v in r[1:]]) + "\n" for r in rows))
print(f"deterioration: {len(jobs)} runs and {len(rows)} wall-conduction cases")
