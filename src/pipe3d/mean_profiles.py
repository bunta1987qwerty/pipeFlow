#!/usr/bin/env python3
"""Mean radial profiles of the heated pipe at a few sections, from the averages of pipe3d.
mean_profiles.py RESULT.csv CASE=OUT[,OUT...] [CASE=...] [sections=2,10,20,30,38]      reads OUT_pipe_profiles.csv of each run
Each section is the mean over one diameter along the pipe and over the copies given for a case. Velocity in the inlet bulk velocity, density in the inlet density,
shear the Favre turbulent shear stress <rho ur ux> - <rho ur><rho ux>/<rho> in rho_in U^2, positive when it carries axial momentum towards the wall; T in K."""
import csv, sys, numpy as np
sec, cases = [2, 10, 20, 30, 38], []
for a in sys.argv[2:]:
    k, v = a.split("=", 1)
    if k == "sections": sec = [float(s) for s in v.split(",")]
    else: cases.append((k, v.split(",")))
def load(f): R = list(csv.DictReader(l for l in open(f) if l[0] != "#")); return {k: np.array([float(r[k]) for r in R]) for k in R[0]}
with open(sys.argv[1], "w", newline="") as f:
    w = csv.writer(f); w.writerow(["case", "x_over_d", "r_over_R", "ux", "rho", "T", "shear", "shear_min", "shear_max", "copies"])
    for c, runs in cases:
        P = [load(f"{r}_pipe_profiles.csv") for r in runs]; x = np.unique(P[0]["x"]); r = np.unique(P[0]["r"])
        F = lambda p, k: p[k].reshape(len(x), len(r))
        for s in sec:
            m = np.abs(x / 2 - s) <= .5
            q = {k: np.array([F(p, k)[m].mean(0) for p in P]) for k in ("ux", "rho", "T", "Gx", "Gr", "Grux")}
            sh = q["Grux"] - q["Gr"] * q["Gx"] / q["rho"]
            for j in range(len(r)): w.writerow([c, f"{s:g}", f"{r[j]:.6f}", *(f"{q[k][:, j].mean():.6g}" for k in ("ux", "rho", "T")), f"{sh[:, j].mean():.6g}", f"{sh[:, j].min():.6g}", f"{sh[:, j].max():.6g}", len(P)])
print(sys.argv[1], [c for c, _ in cases], sec)
