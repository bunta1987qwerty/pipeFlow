#!/usr/bin/env python3
"""Independent check of the stage-2 edge velocity: SU2 RANS (Spalart-Allmaras, fully turbulent) against XFOIL and the measurement.

Inputs (cases/naca2412/su2/): surface_a<tag>.csv (SU2 SURFACE_CSV, incompressible, rho = U_inf = 1) and history_a<tag>.csv.
Cp = (p - p_inf)/(1/2), with p_inf = max(p) - 1/2 (stagnation pressure); the farfield gauge pressure is not exactly zero.
Edge velocity from the wall pressure, Ue = sqrt(1 - Cp), as in Part 1.
"""
import csv
from pathlib import Path
import numpy as np
root = Path(__file__).resolve().parents[1]
S = root / "cases" / "naca2412" / "su2"
def su2_upper(tag):
    r = list(csv.DictReader(open(S / f"surface_a{tag}.csv"), skipinitialspace=True))
    x = np.array([float(a["x"]) for a in r]); y = np.array([float(a["y"]) for a in r]); p = np.array([float(a["Pressure"]) for a in r])
    cp = (p - (p.max() - 0.5)) / 0.5
    ile = int(np.argmin(x))
    # surface points are unordered: upper surface = points above the chord line through the leading edge and trailing edge
    yle, xle = y[ile], x[ile]; yte = y[np.argmax(x)]
    yc = yle + (yte - yle) * (x - xle) / (x.max() - xle)
    up = y >= yc
    o = np.argsort(x[up])
    return x[up][o], cp[up][o]
def su2_forces(tag):
    rows = list(csv.reader(open(S / f"history_a{tag}.csv")))
    head = [h.strip().strip('"') for h in rows[0]]; last = [float(v) for v in rows[-1][:len(head)] if v.strip()]
    d = dict(zip(head, last)); window = [dict(zip(head, [float(v) for v in r[:len(head)] if v.strip()])) for r in rows[-500:]]
    cl = [w["CL"] for w in window]
    return d["CL"], d["CD"], max(cl) - min(cl), d["rms[P]"], int(d["Inner_Iter"])
def xfoil_upper(name):
    pts = np.array([list(map(float, l.split())) for l in open(root / "cases/naca2412/xfoil" / name) if not l.startswith("#")])
    i = int(np.argmin(pts[:, 0])); u = pts[:i + 1][::-1]       # XFOIL order: TE -> upper -> LE -> lower
    return u[:, 0], u[:, 1]
meas = list(csv.DictReader(open(root / "cases/naca2412/upper_edge.csv")))
xm = np.array([float(a["x_over_c"]) for a in meas][3:]); um = np.array([float(a["ue_over_uinf"]) for a in meas][3:])
cpm = 1 - um**2; o = np.argsort(xm); xm, cpm = xm[o], cpm[o]
stations = (0.1, 0.4, 0.6, 0.8, 0.9, 0.95)
out = {}
for tag, xf in (("12p4", "cp_a12p4.dat"), ("10p326", "cp_cl1p33.dat")):
    if not (S / f"surface_a{tag}.csv").exists(): continue
    xs, cs = su2_upper(tag); xx, cx = xfoil_upper(xf)
    cl, cd, clspan, rmsp, it = su2_forces(tag)
    ratio = lambda x, c: np.sqrt(1 - np.interp(.8, x, c)) / np.sqrt(1 - np.interp(.9, x, c))
    out[tag] = dict(cl=cl, cd=cd, clspan=clspan, rmsp=rmsp, it=it, ratio_su2=ratio(xs, cs), ratio_xf=ratio(xx, cx),
                    cp_su2={s: np.interp(s, xs, cs) for s in stations}, cp_xf={s: np.interp(s, xx, cx) for s in stations})
    print(f"alpha {tag}: SU2 CL {cl:.4f} CD {cd:.5f} (CL span over last 500 it {clspan:.1e}, rms[P] {rmsp:.2f}, {it} it); "
          f"Ue(0.8)/Ue(0.9) SU2 {out[tag]['ratio_su2']:.3f} XFOIL {out[tag]['ratio_xf']:.3f}")
    print("   x/c     " + " ".join(f"{s:7.2f}" for s in stations))
    print("   SU2     " + " ".join(f"{out[tag]['cp_su2'][s]:7.3f}" for s in stations))
    print("   XFOIL   " + " ".join(f"{out[tag]['cp_xf'][s]:7.3f}" for s in stations))
    print("   meas.   " + " ".join(f"{np.interp(s, xm, cpm):7.3f}" for s in stations))
print(f"measured Ue(0.8)/Ue(0.9): {np.sqrt(1-np.interp(.8,xm,cpm))/np.sqrt(1-np.interp(.9,xm,cpm)):.3f}")
