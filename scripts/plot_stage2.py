#!/usr/bin/env python3
"""Stage 2 figures and key values (reads results/stage2/ and results/final/)."""
import csv, math, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
root = Path(__file__).resolve().parents[1]
R1, R2 = root / "results" / "final", root / "results" / "stage2"
FIG = root / "report_final" / "figures"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, GRID, SEP = "#333333", "#d9d9d9", "#999999"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#888888", "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 1.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
def read(p):
    with Path(p).open() as f: return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
def branch(d, name):
    lam, tur = read(d / f"{name}.csv"), read(d / f"{name}.csv.turbulent.csv")
    i = min(range(len(lam)), key=lambda k: lam[k]["x_over_c"])
    return [r for r in lam[i:] if r["x_over_c"] < tur[0]["x_over_c"]] + tur, tur
macros = {}
# ---- NACA: the first attempt (measured pressure), the program with its own outer flow, XFOIL's own boundary layer, and the measurement
ref = read(root / "cases/naca2412/nasa_boundary_layer_measured.csv"); C = R2 / "coupled"
rx = np.array([r["x_over_c"] for r in ref]); rth = np.array([r["measured_theta_over_c"] for r in ref]); rH = np.array([r["measured_h12"] for r in ref])
xf = (root / "cases/naca2412/xfoil/xfoil.txt").read_text()
xfoil = {m[1]: [float(v) for v in m.groups()[1:]] for m in re.finditer(r"(\w+) a =\s*(\S+)\s+CL =\s*(\S+)\s+CD =\s*(\S+)", xf)}
def ours(name):
    m = re.search(r"alpha (\S+) deg  CL (\S+) \(potential flow (\S+)\)  CD (\S+)  \((\d+) sweeps", (C / f"{name}.txt").read_text()); return [float(v) for v in m.groups()]
def ahead(p):
    rows = read(p); i = min(range(len(rows)), key=lambda k: rows[k]["x_over_c"]); return rows[i:]
first, _ = branch(R1, "naca_upper_cs_2200000")
drag1 = float(re.search(r"^naca re=2200000 cs .*=(\S+)$", (R1 / "drag.txt").read_text(), re.M)[1])
main = "naca_cl1.33_p80"; forces = {n: ours(n) for n in ("naca_a10.326", "naca_a12.4", "naca_off_a10.326", "naca_off_a12.4", "naca_off_cl1.33", "naca_open_a10.326", "naca_open_a12.4", "naca_cl1.33_p50", main, "naca_cl1.33_p130")}
CL = r"$C_L=1.33$"
runs = [("First attempt: measured wall pressure", first, BLUE, "-", "P", (12.4, 1.33, drag1)),
        ("ported outer flow alone, " + CL, ahead(C / "naca_off_cl1.33_upper.csv"), AQUA, "--", "O", (forces["naca_off_cl1.33"][0], 1.33, forces["naca_off_cl1.33"][3])),
        ("ported outer flow and interaction, " + CL, ahead(C / f"{main}_upper.csv"), ORANGE, "-", "I", (forces[main][0], 1.33, forces[main][3])),
        ("XFOIL, " + CL, ahead(root / "cases/naca2412/xfoil/upper_bl_cl1p33.csv"), "#888888", "-.", "X", xfoil["cl1p33"]),
        ("", ahead(C / "naca_off_same_upper.csv"), None, "", "S", (forces[main][0], ours("naca_off_same")[1], ours("naca_off_same")[3])),
        ("", ahead(C / "naca_a12.4_upper.csv"), None, "", "N", (12.4, forces["naca_a12.4"][1], forces["naca_a12.4"][3]))]
def crossing(x, h):     # H12 = 2 in the turbulent layer behind mid-chord
    for k in range(1, len(x)):
        if x[k] > 0.4 and h[k-1] < 2 <= h[k]: return x[k-1] + (2 - h[k-1])/(h[k] - h[k-1])*(x[k] - x[k-1])
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.9)); values = {}
for label, rows, color, ls, tag, (al, cl, cd) in runs:
    x, u, t, h = (np.array([r[k] for r in rows]) for k in ("x_over_c", "ue_over_uinf", "theta_over_c", "h12"))
    x2 = crossing(x, h)
    if color:
        for ax, v in zip(axs, (u, t, h)): ax.plot(x, v, color=color, ls=ls, label=label)
        if x2: axs[2].plot(x2, 2.0, "o", color=color, ms=5)
    at = lambda v, p: float(np.interp(p, x, v)); e = [100*(at(t, p)/np.interp(p, rx, rth) - 1) for p in (0.4, 0.5, 0.6, 0.7)]
    end = min(x2 or .9, .9); slope = lambda b: (at(t, b) - at(t, .8))/(b - .8)      # up to the separation criterion, if that comes before 0.9
    values[tag] = dict(growth=slope(end) if end > .8 else None, x2=x2, mid=e)
    macros.update({f"sTwoAlpha{tag}": f"{al:.1f}", f"sTwoCL{tag}": f"{cl:.2f}", f"sTwoCD{tag}": f"{cd:.4f}", f"sTwoUratio{tag}": f"{at(u, .8)/at(u, .9):.3f}", f"sTwoThErrEight{tag}": f"{100*(at(t, .8)/np.interp(.8, rx, rth) - 1):.0f}",
                   f"sTwoHEight{tag}": f"{at(h, .8):.2f}", f"sTwoHNine{tag}": f"{at(h, .9):.2f}", f"sTwoGrowth{tag}": f"{values[tag]['growth']:.4f}" if end > .8 else "--", f"sTwoGrowthOn{tag}": f"{slope(.9):.4f}", f"sTwoEnd{tag}": f"{x2:.2f}" if x2 else "none",
                   f"sTwoMid{tag}": f"${min(e):+.0f}$\\% to ${max(e):+.0f}$\\%".replace("$+0$", "0"), f"sTwoCpNine{tag}": f"{1 - at(u, .9)**2:+.2f}"})
# The same stretch for all: from 0.8 to the point where H12 = 2 with the interaction. Shares of the incidence and of the local effect.
xe = values["I"]["x2"]; short = {}
for tag, name in (("O", "naca_off_cl1.33"), ("S", "naca_off_same"), ("I", main)):
    r = ahead(C / f"{name}_upper.csv"); x, t = [q["x_over_c"] for q in r], [q["theta_over_c"] for q in r]; assert x[-1] > xe
    short[tag] = (np.interp(xe, x, t) - np.interp(.8, x, t))/(xe - .8); macros[f"sTwoShort{tag}"] = f"{short[tag]:.4f}"
macros["sTwoShareAlpha"] = f"{100*(short['S'] - short['O'])/(short['I'] - short['O']):.0f}"
for k in [k for k in macros if k in ("sTwoGrowthS", "sTwoGrowthOnS", "sTwoUratioS", "sTwoHNineS", "sTwoCpNineS")]: del macros[k]      # that run ends before 0.9
axs[1].plot(rx, rth, "o", color=INK, ms=4, mfc="none", label="NASA CR-197497"); axs[2].plot(rx, rH, "o", color=INK, ms=4, mfc="none")
axs[0].set_ylabel(r"$U_e/U_\infty$"); axs[1].set_ylabel("θ/c"); axs[2].set_ylabel("$H_{12}$")
axs[1].set_ylim(0, 0.0095); axs[2].set_ylim(1.2, 2.6); axs[0].set_ylim(0.8, 2.6)
axs[2].axhline(2.0, color=SEP, lw=0.8, ls=":")
for ax in axs:
    ax.set_xlabel("x/c"); ax.set_xlim(0, 1); ax.axvline(0.925, color=SEP, lw=1.0, ls="--")
axs[2].text(0.91, 1.25, "observed\nseparation", fontsize=7, color="#666666", ha="right")
h, l = axs[1].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, fontsize=7, bbox_to_anchor=(0.5, -0.15))
fig.tight_layout(); fig.savefig(FIG / "stage2_naca_coupled.pdf"); plt.close(fig)
# Port against XFOIL at the same incidence, with the interaction off and on; grid; potential flow alone; exact solution.
pc = lambda a, b: f"{abs(100*(a/b - 1)):.0f}"   # the text says which is larger: lift too high without the interaction, too low with it
for tag, n, x, t in (("A", "a10.326", "closed_a10p326", "D"), ("B", "a12.4", "closed_a12p4", "C")):
    bl = ahead(root / f"cases/naca2412/xfoil/upper_bl_{x}.csv")
    macros.update({f"sTwoVcCL{tag}": f"{xfoil[x][1]:.3f}", f"sTwoVcCD{tag}": f"{xfoil[x][2]:.4f}", f"sTwoVcEnd{tag}": f"{crossing([p['x_over_c'] for p in bl], [p['h12'] for p in bl]):.2f}", f"sTwoVopCL{tag}": f"{forces[f'naca_open_{n}'][1]:.3f}", f"sTwoVopCD{tag}": f"{forces[f'naca_open_{n}'][3]:.4f}"})
    op = ahead(C / f"naca_open_{n}_upper.csv"); macros[f"sTwoVopEnd{tag}"] = f"{crossing([p['x_over_c'] for p in op], [p['h12'] for p in op]):.2f}"
macros["sTwoVpaneCL"] = f"{xfoil['repanelled_a10p326'][1]:.3f}"
(a0, l0, _), (a1, l1, _) = xfoil["closed_a10p326"], xfoil["closed_a12p4"]; macros["sTwoAlphaXc"] = f"{a0 + (1.33 - l0)*(a1 - a0)/(l1 - l0):.1f}"
assert all(forces[f"naca_off_{n}"][1] > xfoil[x][1] > forces[f"naca_{n}"][1] for n, x in (("a10.326", "cl1p33"), ("a12.4", "a12p4"))) and forces["naca_a12.4"][1] > 1.33
for tag, n, x in (("A", "a10.326", "cl1p33"), ("B", "a12.4", "a12p4")):
    off, on, (al, cl, cd) = forces[f"naca_off_{n}"], forces[f"naca_{n}"], xfoil[x]
    bl = ahead(root / f"cases/naca2412/xfoil/upper_bl_{x}.csv"); own = ahead(C / f"naca_{n}_upper.csv"); no = ahead(C / f"naca_off_{n}_upper.csv"); end = lambda r: crossing([p["x_over_c"] for p in r], [p["h12"] for p in r])
    macros.update({f"sTwoVa{tag}": f"{al:.1f}", f"sTwoVoffCL{tag}": f"{off[1]:.3f}", f"sTwoVonCL{tag}": f"{on[1]:.3f}", f"sTwoVxCL{tag}": f"{cl:.3f}", f"sTwoVoffErr{tag}": pc(off[1], cl), f"sTwoVonErr{tag}": pc(on[1], cl),
                   f"sTwoVoffCD{tag}": f"{off[3]:.4f}", f"sTwoVonCD{tag}": f"{on[3]:.4f}", f"sTwoVxCD{tag}": f"{cd:.4f}", f"sTwoVonCDErr{tag}": pc(on[3], cd), f"sTwoVoffEnd{tag}": f"{end(no):.2f}", f"sTwoVonEnd{tag}": f"{end(own):.2f}", f"sTwoVxEnd{tag}": f"{end(bl):.2f}"})
g = [forces[f"naca_cl1.33_p{p}"] for p in (50, 80, 130)]
ge = [crossing(*zip(*[(r["x_over_c"], r["h12"]) for r in ahead(C / f"naca_cl1.33_p{p}_upper.csv")])) for p in (50, 80, 130)]
macros.update(sTwoGridAlpha=f"{max(v[0] for v in g) - min(v[0] for v in g):.2f}", sTwoGridCD=f"{100*(max(v[3] for v in g)/min(v[3] for v in g) - 1):.1f}", sTwoGridEnd=f"{max(ge) - min(ge):.3f}", sTwoPortCDdef=f"{100*(1 - forces[main][3]/0.0192):.0f}",
              sTwoShift=f"{12.4 - forces[main][0]:.1f}", sTwoLiftOver=pc(forces["naca_a12.4"][1], 1.33), sTwoLiftOverOff=pc(forces["naca_off_a12.4"][1], 1.33))
chk = (R2 / "check.txt").read_text(); f1 = lambda p: re.search(p, chk)[1]
kt = re.findall(r"(\d+) panels: CL \S+ exact \S+ \((\S+) %\); .*: (\S+)", chk)
macros.update(sTwoChkAdv=f1(r"adverse.*exact solution \+?(\S+) %"), sTwoChkFlat=f1(r"flat plate, beta.*exact solution \+?(\S+) %"), sTwoChkFav=f1(r"favourable.*exact solution -(\S+) %"), sTwoChkTh=f1(r"theta -(\S+) %, cf"), sTwoChkCf=f1(r"cf -(\S+) %"),
              sTwoKtCLa=kt[0][1].lstrip("-"), sTwoKtCLb=kt[1][1].lstrip("-"), sTwoKtCLc=kt[2][1].lstrip("-"), sTwoKtUa=kt[0][2], sTwoKtUb=kt[1][2], sTwoKtUc=kt[2][2])
eq = [ours(f"eqh_p{p}")[3] for p in (50, 80, 120)]; macros.update(sTwoEqhCdMin=f"{min(eq):.4f}", sTwoEqhCdMax=f"{max(eq):.4f}", sTwoEqhCLmax=f"{max(abs(ours(f'eqh_p{p}')[1]) for p in (50, 80, 120)):.3f}")
# Measured aft growth and H12 = 2 crossing.
macros["sTwoGrowthMeas"] = f"{(np.interp(.9, rx, rth)-np.interp(.8, rx, rth))/0.1:.4f}"
macros["sTwoMeasHnine"] = f"{np.interp(.9, rx, rH):.2f}"
# NASA CR-197497 Table 3 (printed p.11, PDF p.15; checked against the page image): separation at 0.925c from tuft and
# oil flow, measured H = 2.12 there. Linear interpolation between x/c 0.9 and 0.925 gives the measured H = 2 crossing.
hx, hH = np.append(rx[rx <= 0.901], 0.925), np.append(rH[rx <= 0.901], 2.12)
k = int(np.argmax(hH >= 2.0)); macros["sTwoMeasHtwo"] = f"{hx[k-1] + (2-hH[k-1])/(hH[k]-hH[k-1])*(hx[k]-hx[k-1]):.2f}"
# SU2 at 11.0 deg: edge velocity from its wall pressure; wall pressure against the measured one.
for tag, p in (("P", "cases/naca2412/upper_edge.csv"), ("E", "cases/naca2412/su2/upper_edge_su2_a11p0.csv")):
    e = ahead(root / p); xe, ue = [r["x_over_c"] for r in e], [r["ue_over_uinf"] for r in e]
    macros[f"sTwoUratio{tag}"] = f"{np.interp(.8, xe, ue)/np.interp(.9, xe, ue):.3f}"; macros[f"sTwoCpNine{tag}"] = f"{1 - np.interp(.9, xe, ue)**2:+.2f}"
# SU2 forces: last iteration and the spread of the last 1000 iterations (the steady solutions oscillate slowly)
for tag, t in (("C", "a12p4"), ("D", "a10p326"), ("E", "a11p0")):
    h = list(csv.reader(open(root / f"cases/naca2412/su2/history_{t}.csv")))
    head = [c.strip().strip('"') for c in h[0]]; iCL, iCD = head.index("CL"), head.index("CD")
    cl = np.array([float(r[iCL]) for r in h[-1000:]]); cd = np.array([float(r[iCD]) for r in h[-1000:]])
    macros[f"sTwoSuCL{tag}"] = f"{cl[-1]:.3f}"; macros[f"sTwoSuCD{tag}"] = f"{cd[-1]:.4f}"
    macros[f"sTwoSuCLspread{tag}"] = f"{100*np.ptp(cl)/cl.mean():.1f}"; macros[f"sTwoSuCDspread{tag}"] = f"{100*np.ptp(cd)/cd.mean():.0f}"
# ---- EQH: Mayle bubble length vs class restart at separation
def drag(p, pat):
    out = []
    for l in Path(p).read_text().splitlines():
        m = re.search(pat + r" re=(\d+) .*?(?:proxy|estimate)=(\S+)", l)
        if m: out.append((int(m.group(1))/1e6, float(m.group(2))))
    return np.array(sorted(out))
cls, may = drag(R1 / "drag.txt", r"eqh_resweep model=cs"), drag(R2 / "drag.txt", r"eqh model=mayle_cs")
hor = drag(R2 / "drag.txt", r"eqh model=horton_cs")
def table(path):
    return np.array([(float(a)/1e6, float(c)) for a, b, c in csv.reader(l for l in open(path) if not l.startswith("#")) if a[0].isdigit()])
t4, t5 = table(root / "cases/eqh1260/fage_walker_table4_drag.csv"), table(root / "cases/eqh1260/fage_walker_table5_metal_skin_drag.csv")
fig, ax = plt.subplots(figsize=(6.0, 3.4))
ax.plot(cls[:, 0], cls[:, 1], "-", color=BLUE, label="Course method: turbulent from laminar separation")
ax.plot(may[:, 0], may[:, 1], "-", color=ORANGE, label="turbulent from Mayle transition completion")
ax.plot(hor[:, 0], hor[:, 1], "-", color=AQUA, label="turbulent from Horton-type reattachment (after Mayle onset)")
ax.plot(*t4.T, "o", color=INK, ms=6, mfc="none", label="measured, 42-in wooden model (Table 4)")
ax.plot(*t5.T, "s", color=INK, ms=4.5, label="measured, 70.4-in metal skin (Table 5)")
ax.set_xlabel("Re × 10⁻⁶"); ax.set_ylabel("$C_D$ (wall-corrected)"); ax.set_ylim(0.0025, 0.0075)
ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)
fig.tight_layout(); fig.savefig(FIG / "stage2_eqh_bubble.pdf"); plt.close(fig)
# Low-drag branch within the computed range; the 0.00383 repeat at 5.39M already belongs to the drag rise.
m5 = [(r, cd) for r, cd in t5 if r <= may[-1, 0] + 1e-9 and not (abs(r-5.39) < .01 and cd > .0035)]
ec = [np.interp(r, *cls.T)/cd - 1 for r, cd in m5]; em = [np.interp(r, *may.T)/cd - 1 for r, cd in m5]
eh = [np.interp(r, *hor.T)/cd - 1 for r, cd in m5]
macros.update(sTwoErrHor=f"{100*np.mean(np.abs(eh)):.1f}", sTwoBiasHor=f"{100*np.mean(eh):+.1f}", sTwoLowHor=f"{100*eh[0]:+.0f}",
              sTwoHorDesign=f"{np.interp(3.2, *hor.T):.5f}", sTwoHighHor=f"{100*max(eh):+.0f}", sTwoHighMay=f"{100*max(em):+.0f}")
# End of transition by Abu-Ghannam & Shaw eq. 17 with its limit Re_xE <= 3.9e6 (Tu up to 0.15%), EQH at 3.2e6 and Tu = 0.1%.
# The length Reynolds numbers use the local edge velocity at onset (Loc) or the reference velocity (Ref).
ags = read(R1 / "eqh_ags_3200000.csv"); on, sTE = ags[-1], read(R1 / "eqh_ags_3200000.csv.turbulent.csv")
ons, onu = float(on["s_over_c"]), float(on["ue_over_uinf"])
edge_s = [float(v["s_over_c"]) for v in csv.DictReader(open(root / "cases/eqh1260/edge_velocity.csv"))]
macros.update(sTwoAgsOnsetS=f"{ons:.3f}", sTwoTEs=f"{edge_s[-1]:.3f}")
for tag, u in (("Loc", onu), ("Ref", 1.0)):
    rs = 3.2e6*u*ons; end = min(rs + 16.8*rs**0.8, 3.9e6)/(3.2e6*u); eta = (edge_s[-1] - ons)/(end - ons)
    macros[f"sTwoAgsEnd{tag}"] = f"{end:.2f}"; macros[f"sTwoAgsGamma{tag}"] = f"{1 - np.exp(-5*eta**3):.2f}"
def restart(name):
    import re as _re
    t = (R2 / f"{name}.log").read_text()
    m = _re.search(r"restart_s_over_c=(\S+) restart_theta_over_c=(\S+)", t); return float(m.group(1)), float(m.group(2))
(ms, mt), (hs, ht) = restart("eqh_mayle_cs_3200000"), restart("eqh_horton_cs_3200000")
cl3 = (R1 / "eqh_cs_3200000.log").read_text()
import re as _re2
cs_s, cs_t = map(float, _re2.search(r"restart_s_over_c=(\S+) restart_theta_over_c=(\S+)", cl3).groups())
macros.update(sTwoClsRestartS=f"{cs_s:.3f}", sTwoClsRestartTh=f"{1e4*cs_t:.2f}",
              sTwoDragPerS=f"{100*(np.interp(3.2, *may.T)/np.interp(3.2, *cls.T)-1)/(100*(ms-cs_s)):.1f}",
              sTwoDragPerSHor=f"{100*(np.interp(3.2, *hor.T)/np.interp(3.2, *cls.T)-1)/(100*(hs-cs_s)):.1f}")
macros.update(sTwoHorGrow=f"{100*(ht/cs_t - 1):.1f}")
macros.update(sTwoMayRestartS=f"{ms:.3f}", sTwoMayRestartTh=f"{1e4*mt:.2f}", sTwoHorRestartS=f"{hs:.3f}", sTwoHorRestartTh=f"{1e4*ht:.2f}",
              sTwoMayVsCls=f"{100*(np.interp(3.2, *may.T)/np.interp(3.2, *cls.T)-1):+.1f}", sTwoHorVsCls=f"{100*(np.interp(3.2, *hor.T)/np.interp(3.2, *cls.T)-1):+.1f}")
macros.update(sTwoNmetal=str(len(m5)), sTwoErrCls=f"{100*np.mean(np.abs(ec)):.1f}", sTwoErrMay=f"{100*np.mean(np.abs(em)):.1f}",
              sTwoBiasCls=f"{100*np.mean(ec):+.1f}", sTwoBiasMay=f"{100*np.mean(em):+.1f}",
              sTwoLowCls=f"{100*ec[0]:+.0f}", sTwoLowMay=f"{100*em[0]:+.0f}",
              sTwoMayDesign=f"{np.interp(3.2, *may.T):.5f}", sTwoClsDesign=f"{np.interp(3.2, *cls.T):.5f}")
(root / "report_final" / "stage2_values.tex").write_text(
    "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(macros.items())))
print("\n".join(f"{k}={v}" for k, v in sorted(macros.items())))
