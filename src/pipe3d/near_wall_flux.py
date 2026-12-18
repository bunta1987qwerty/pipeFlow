#!/usr/bin/env python3
"""Heat flux next to the hot wall, split into turbulence, mean radial flow and conduction, from the averages of pipe3d.
near_wall_flux.py TABLE.csv RESULT.csv NAME=OUT [NAME=OUT ...] [qw=30870 tin=301.15 radius=1e-3 re=2617]      reads OUT_pipe_profiles.csv of each run
Shares of the wall flux, positive towards the axis, over one diameter along the pipe. Turbulent: <rho ur h> - <rho ur><rho h>/<rho>; mean: <rho ur><rho h>/<rho>.
`residual` is their sum minus the balance: the wall flux less the heat that the flow takes up between r and the wall. It checks the sum only, not each share; what a limiter adds to the stored products is not in them."""
import csv, sys, numpy as np
o, runs = dict(qw=30870.0, tin=301.15, radius=1e-3, re=2617.0), []
for a in sys.argv[3:]:
    k, v = a.split("=", 1)
    if k in o: o[k] = float(v)
    else: runs.append((k, v))
def load(f): R = list(csv.DictReader(l for l in open(f) if l[0] != "#")); return {k: np.array([float(r[k]) for r in R]) for k in R[0]}
P = load(sys.argv[1]); h0 = np.interp(o["tin"], P["T"], P["h"]); mu, cp, k = (np.interp(h0, P["h"], P[q]) for q in ("mu", "cp", "k"))
Q, RePr = o["qw"] * o["radius"] / (o["re"] * mu * 1e5), o["re"] * mu * cp / k; worst = 0
with open(sys.argv[2], "w") as F:
    F.write("run,x_over_d,wall_distance,turbulent,mean,conduction,residual\n")
    for name, out in runs:
        p = load(out + "_pipe_profiles.csv"); X = np.unique(p["x"]); n = len(p["x"]) // len(X); p = {q: v.reshape(len(X), n) for q, v in p.items()}; r = p["r"][0]; e = [0.0]
        for c in r: e.append(2 * c - e[-1])   # cell edges from the centres
        e = np.array(e); assert abs(e[-1] - 1) < 1e-6
        for z in (5, 10, 20, 30, 38):
            s = abs(X - 2 * z) <= 1; a = {q: v[s].mean(0) for q, v in p.items()}; slope = np.polyfit(X[s], p["Gxh"][s], 1)[0]
            f = (Q - np.r_[np.cumsum((slope * np.diff(e ** 2) / 2)[::-1])[::-1], 0]) / np.maximum(e, 1e-12); mean = -a["Gr"] * a["rhoh"] / a["rho"]; turb = -a["Grh"] - mean; cond = np.gradient(a["K"], r) / RePr
            for y in (.01, .02, .03, .05):
                v = [np.interp(1 - y, r, q) / Q for q in (turb, mean, cond, turb + mean + cond - .5 * (f[1:] + f[:-1]))]; worst = max(worst, abs(v[3])); F.write(f"{name},{z},{y}," + ",".join(f"{q:.5f}" for q in v) + "\n")
print(f"largest residual {worst:.4f} of the wall flux")
