#!/usr/bin/env python3
"""Budget of turbulent kinetic energy in the unheated pipe from the averages of pipe3d, in wall units (u_tau^4 / nu), and the published one at Re_tau 180.
budget.py OUT [RE_RADIUS] [REF_DIR]      writes OUT_gen_budget.csv
production -<ux'ur'> dU/dr; dissipation: measured mu (2 S:S - 2/3 div^2) minus that of the mean flow; viscous diffusion lap(k)/Re; pressure transport -(1/r) d(r <p'ur'>)/dr; turbulent transport is the remainder of the
pseudo-dissipation form, production - pseudo_dissipation + viscous_diffusion + pressure_transport + turbulent_transport = 0, which is the published one (lap(k)/Re belongs to it, not to 2 nu <s:s>).
The measured dissipation is 2 nu <s:s> = nu <du_i/dx_j du_i/dx_j> + nu d2<u_i u_j>/dx_i dx_j, the last term in a pipe being nu (1/r) d/dr[ d(r <ur'ur'>)/dr - <ut'ut'> ].
budget.py --test checks the operators on an exact field."""
import csv, sys, os, numpy as np
test = sys.argv[1] == "--test"; out = sys.argv[1]; Re = float(sys.argv[2]) if len(sys.argv) > 2 else 2617.0; ref = sys.argv[3] if len(sys.argv) > 3 else "ref180"
L = lambda f: (lambda R: {k: np.array([float(r[k]) for r in R]) for k in R[0]})(list(csv.DictReader(open(f))))
if test: n = int(sys.argv[2]) if len(sys.argv) > 2 else 64; Re = 2617.0; r = np.tanh(2 * np.arange(n + 1) / n) / np.tanh(2); r = 0.5 * (r[1:] + r[:-1])
else: p = L(out + "_gen_profiles.csv"); tau = L(out + "_gen_wall.csv")["tau_wall"].mean(); r = p["r"]; n = len(r); ut = tau ** .5; s = ut ** 4 * Re
e = [0.0]
for c in r: e.append(2 * c - e[-1])
e = np.array(e); dr = np.diff(e); V = r * dr
def ddr(f, wall):   # centred derivative on the stretched grid, wall value given; only for functions that are even across the axis
    R = np.concatenate([[-r[0]], r, [1.0]]); F = np.concatenate([[f[0]], f, [wall]]); a, b = R[1:-1] - R[:-2], R[2:] - R[1:-1]; return (-b / (a * (a + b))) * F[:-2] + ((b - a) / (a * b)) * F[1:-1] + (a / (b * (a + b))) * F[2:]
def div(f, wall): F = np.concatenate([[0], 0.5 * (f[1:] + f[:-1]), [wall]]); return np.diff(e * F) / V
def conv(rr, tt): return lap(rr) + ddr(rr - tt, 0.0) / r   # d2<u_i u_j>/dx_i dx_j = (1/r) d/dr[d(r rr)/dr - tt], in the form that stays accurate in the innermost ring
def lap(f):   # for k and the normal stresses: they vanish at least as fast as y^2 at the wall, so the slope there is zero
    g = np.concatenate([[0], np.diff(f) / np.diff(r), [0]]); return np.diff(e * g) / V
if test:   # <ur ur> = (1 - r^2)^2, <ut ut> = (1 - r^2)^2 (1 + r^2): (1/r) d/dr[ d(r rr)/dr - tt ]  against the exact derivatives
    q = 1 - r ** 2; rr, tt = q ** 2, q ** 2 * (1 + r ** 2);
    drr = -4 * r * q; d2 = -4 + 12 * r ** 2; dtt = -4 * r * q * (1 + r ** 2) + 2 * r * q ** 2; exact = (2 * drr + r * d2 - dtt) / r; m = conv(rr, tt)
    print(f"conversion term on {n} rings: error in the innermost ring {m[0] - exact[0]:+.4f} of {exact[0]:+.3f}, largest for r < 0.9 {abs(m - exact)[r < 0.9].max():.4f}; laplacian {abs(lap(q ** 2) - (-8 + 16 * r ** 2))[r < 0.9].max():.4f}"); sys.exit()
U, dU = p["ux"], ddr(p["ux"], 0.0); rr, tt, uv = p["urur"], p["utut"], p["uxur"] - U * p["Gr"]; k = 0.5 * (p["uxux"] - U ** 2 + rr + tt)
P = -uv * dU; eps = p["phi"] - dU ** 2 / Re; D = lap(k) / Re; Pt = -div(p["pur"] - p["p"] * p["Gr"], 0.0)
# 2 nu <s:s> = nu <du_i/dx_j du_i/dx_j> + nu d2<ui uj>/dxi dxj, and in a pipe d2<ui uj>/dxi dxj = (1/r) d/dr( d(r rr)/dr - tt )
pseudo = eps - conv(rr, tt) / Re
c = {"production": P, "dissipation": -eps, "pseudo_dissipation": -pseudo, "viscous_diffusion": D, "pressure_transport": Pt, "turbulent_transport": -(P - pseudo + D + Pt)}
with open(out + "_gen_budget.csv", "w") as F:
    F.write("r,y_plus,k_plus," + ",".join(c) + "\n"); [F.write(",".join(f"{v:.6g}" for v in q) + "\n") for q in zip(r, (1 - r) * ut * Re, k / ut ** 2, *(v / s for v in c.values()))]
I = lambda f: (f * V).sum() / s; print(f"Re_tau {ut * Re:.1f}. Over the cross-section: production {I(P):.5f}, dissipation {I(eps):.5f}, so production/dissipation = {I(P) / I(eps):.4f}; mean flow dissipates {I(dU ** 2 / Re):.5f}; work by the pressure gradient {tau * (U * V).sum() * 2 / s:.5f}, all dissipation {I(p['phi']):.5f}")
f = ref + "/PIPE_Re180_RSTE_k.dat"
if os.path.exists(f):
    h = [l for l in open(f) if l[0] == "#"][-2].strip("# \n").split(); a = np.array([l.split() for l in open(f) if l.strip() and l[0] != "#"], float); a = a[np.argsort(a[:, 0])]
    print("term                 peak here   published   rms difference / published peak of production")
    for q, w in (("production", "production"), ("pseudo_dissipation", "Viscous_Dissipation"), ("viscous_diffusion", "Viscous_Transport"), ("turbulent_transport", "Turbulent_Transport"), ("pressure_transport", "Pressure_Transport")):
        m = c[q] / s; t = np.interp(r, a[:, 0], a[:, h.index(w)]); i = abs(t).argmax(); print(f"{q:20s} {m[abs(m).argmax()]:+9.4f}   {t[i]:+9.4f}   {100 * np.sqrt(((m - t) ** 2 * dr).sum()) / a[:, h.index('production')].max():6.2f}%   largest {100 * abs(m - t).max() / a[:, h.index('production')].max():5.2f}% at r = {r[abs(m - t).argmax()]:.3f}")
