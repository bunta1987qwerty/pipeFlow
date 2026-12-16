#!/usr/bin/env python3
"""Heat transfer and friction along the heated pipe, and the radial heat flux split into turbulence, mean flow and conduction, from the averages of pipe3d.
heat_transfer.py OUT TABLE.csv [qw=30870 tin=301.15 radius=1e-3 re=2617] [z/D of the profiles ...]      writes OUT_heat.csv and OUT_flux.csv
Nu = qw D / (k_b (T_w - T_b)), f = 8 tau_w / (rho_b u_b^2), properties at the bulk enthalpy.
The turbulent flux is the Favre one, -(<rho ur h> - <rho ur><rho h>/<rho>). Averages without the column rhoh (builds before 2026-12-16 02:00) give -(<rho ur h> - <rho ur><h>) instead. Nu0 is Gnielinski's correlation at the local bulk Reynolds and Prandtl numbers (turbulent only)."""
import csv, sys, numpy as np
out, tab = sys.argv[1:3]; o = dict(qw=30870.0, tin=301.15, radius=1e-3, re=2617.0); zs = []
for a in sys.argv[3:]:
    if "=" in a: k, v = a.split("="); assert k in o, k; o[k] = float(v)
    else: zs.append(float(a))
zs = zs or [5, 10, 20, 30, 38]
def load(f): L = [l for l in open(f) if l[0] != "#"]; R = list(csv.DictReader(L)); return {k: np.array([float(r[k]) for r in R]) for k in R[0]}
P = load(tab); h0 = np.interp(o["tin"], P["T"], P["h"]); at = lambda k, h: np.interp(h0 + 1e5 * h, P["h"], P[k]); p0 = {k: at(k, 0.0) for k in P}
R, Re, q = o["radius"], o["re"], o["qw"]; U = Re * p0["mu"] / (p0["rho"] * R); G = p0["rho"] * U; Q = q / (G * 1e5); Pr = p0["mu"] * p0["cp"] / p0["k"]
w = load(out + "_pipe_wall.csv"); hb, m = w["h_bulk"], w["mass_flux"];   # m: local mass flux over that of the inlet, 1 in a steady state
rb, mb, kb, cb = (at(k, hb) for k in ("rho", "mu", "k", "cp")); Nu = q * 2 * R / (kb * (w["T_wall"] - w["T_bulk"]))
f = 8 * w["tau_wall"] * rb / p0["rho"] / m ** 2; Reb, Prb = 2 * R * G * m / mb, mb * cb / kb; f0 = (0.79 * np.log(Reb) - 1.64) ** -2; Nu0 = f0 / 8 * (Reb - 1000) * Prb / (1 + 12.7 * np.sqrt(f0 / 8) * (Prb ** (2 / 3) - 1)); Nu0 = np.where(Reb > 3000, Nu0, np.nan); z = w["x"] / 2
with open(out + "_heat.csv", "w") as F:
    F.write("z_over_d,T_wall,T_bulk,h_bulk,Nu,Nu_gnielinski,f,Re_bulk,Pr_bulk\n"); [F.write(",".join(f"{v:.7g}" for v in r) + "\n") for r in zip(z, w["T_wall"], w["T_bulk"], hb, Nu, Nu0, f, Reb, Prb)]
i = z > 1; print(f"bulk enthalpy against the heat put in: largest difference {100 * abs(hb * m / (2 * Q * w['x']) - 1)[i].max():.2f}% (z/D > 1); mass flux {w['mass_flux'].min():.5f} to {w['mass_flux'].max():.5f}")
print(" z/D   T_wall   T_bulk     Nu   Nu0       f"); [print(f"{z[c]:5.1f} {w['T_wall'][c]:8.2f} {w['T_bulk'][c]:8.2f} {Nu[c]:6.2f} {Nu0[c]:5.1f} {f[c]:7.4f}") for c in (abs(z - s).argmin() for s in zs)]
p = load(out + "_pipe_profiles.csv"); X = np.unique(p["x"]); n = len(p["x"]) // len(X); p = {k: v.reshape(len(X), n) for k, v in p.items()}; r = p["r"][0]
e = [0.0]   # cell edges from the centres
for c in r: e.append(2 * c - e[-1])
e = np.array(e); dr = np.diff(e); dV = r * dr; y = 1 - r[-1]
if "K" in p:
    with open(out + "_flux.csv", "w") as F:
        F.write("z_over_d,r,turbulent,mean,conduction,total,from_balance\n")
        for s in zs:
            c = min(max(abs(X / 2 - s).argmin(), 2), len(X) - 3); ht = p["rhoh"][c] / p["rho"][c] if "rhoh" in p else p["h"][c]; hm = p["Grh"][c] - p["Gr"][c] * ht; mean = p["Gr"][c] * ht; K = p["K"][c]; qk = np.gradient(K, r) / (Re * Pr)
            dGh = (p["Gxh"][c + 2] - p["Gxh"][c - 2]) / (X[c + 2] - X[c - 2]); E = np.concatenate([[0], np.cumsum(dGh * dV)]) / np.maximum(e, 1e-12); d2K = (p["K"][c + 2] - 2 * p["K"][c] + p["K"][c - 2]) / (X[c + 2] - X[c]) ** 2 / (Re * Pr); A = np.concatenate([[0], np.cumsum(d2K * dV)]) / np.maximum(e, 1e-12); ax = abs(A).max() / Q   # axial conduction, size only
            bal = 0.5 * (E[1:] + E[:-1]); tot = qk - hm - mean
            [F.write(",".join(f"{v:.6g}" for v in t) + "\n") for t in zip([X[c] / 2] * n, r, -hm / Q, -mean / Q, qk / Q, tot / Q, bal / Q)]
            m = (r > 0.05) & (r < 0.97); print(f"z/D {X[c] / 2:5.1f}: turbulent share of the wall heat flux peaks at {(-hm / Q).max():.3f} at r = {r[(-hm).argmax()]:.3f}; fluxes against the heat balance: rms {np.sqrt(np.mean((tot - bal)[m] ** 2)) / Q:.3f} of the wall flux (left out: axial conduction, at most {ax:.1e}, and drift of the averages in time)")
