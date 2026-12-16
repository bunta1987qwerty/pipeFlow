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
# ---- NACA: same class method, three edge velocities
runs = [("measured wall pressure", R1, "naca_upper_cs_2200000", BLUE, "P"),
        (r"XFOIL coupled $U_e$, $\alpha=12.4^\circ$ ($C_L=1.50$)", R2, "naca_upper_xfoil_a12p4", ORANGE, "A"),
        (r"XFOIL coupled $U_e$, $\alpha=10.3^\circ$ ($C_L=1.33$)", R2, "naca_upper_xfoil_cl1p33", AQUA, "B"),
        (r"SU2 RANS $U_e$, $\alpha=12.4^\circ$", R2, "naca_upper_su2_a12p4", None, "C"),
        (r"SU2 RANS $U_e$, $\alpha=10.3^\circ$", R2, "naca_upper_su2_a10p326", None, "D"),
        (r"SU2 RANS $U_e$, $\alpha=11.0^\circ$ ($C_L=1.34$)", R2, "naca_upper_su2_a11p0", "#0f4a96", "E")]
ref = read(root / "cases/naca2412/nasa_boundary_layer_measured.csv")
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.9))
for label, d, name, color, tag in runs:
    rows, tur = branch(d, name)
    x = [r["x_over_c"] for r in rows]
    if color is not None:   # SU2 at 12.4 and 10.3 deg: values only, not plotted
        for ax, k in zip(axs, ("ue_over_uinf", "theta_over_c", "h12")):
            ax.plot(x, [r[k] for r in rows], color=color, label=label, ls="--" if tag == "E" else "-")
        if tur[-1]["h12"] >= 2 - 1e-6: axs[2].plot(tur[-1]["x_over_c"], 2.0, "o", color=color, ms=5)
    xt = np.array([r["x_over_c"] for r in tur])
    for xs in (0.8, 0.9):
        key = f"{tag}{'Eight' if xs == .8 else 'Nine'}"
        if xs <= xt[-1]:
            macros[f"sTwoTh{key}"] = f"{np.interp(xs, xt, [r['theta_over_c'] for r in tur]):.5f}"
            macros[f"sTwoH{key}"] = f"{np.interp(xs, xt, [r['h12'] for r in tur]):.2f}"
        else:
            macros[f"sTwoTh{key}"] = macros[f"sTwoH{key}"] = "sep."
    macros[f"sTwoEnd{tag}"] = f"{tur[-1]['x_over_c']:.3f}" if tur[-1]["h12"] >= 2 - 1e-6 else "none"
    edge = {"P": root / "cases/naca2412/upper_edge.csv", "A": root / "cases/naca2412/xfoil/upper_edge_a12p4.csv",
            "B": root / "cases/naca2412/xfoil/upper_edge_cl1p33.csv", "C": root / "cases/naca2412/su2/upper_edge_su2_a12p4.csv",
            "D": root / "cases/naca2412/su2/upper_edge_su2_a10p326.csv", "E": root / "cases/naca2412/su2/upper_edge_su2_a11p0.csv"}[tag]
    e = read(edge); i0 = min(range(len(e)), key=lambda k: e[k]["x_over_c"]); e = e[i0:]
    xe, ue = [r["x_over_c"] for r in e], [r["ue_over_uinf"] for r in e]
    macros[f"sTwoUratio{tag}"] = f"{np.interp(.8, xe, ue)/np.interp(.9, xe, ue):.3f}"
    macros[f"sTwoCpNine{tag}"] = f"{1 - np.interp(.9, xe, ue)**2:+.2f}"
    for xs, nm in ((.6, "Six"), (.8, "Eight")): macros[f"sTwoCp{nm}{tag}"] = f"{1 - np.interp(xs, xe, ue)**2:+.3f}"
axs[1].plot([r["x_over_c"] for r in ref], [r["measured_theta_over_c"] for r in ref], "o", color=INK, ms=4, mfc="none", label="NASA CR-197497")
axs[2].plot([r["x_over_c"] for r in ref], [r["measured_h12"] for r in ref], "o", color=INK, ms=4, mfc="none")
axs[0].set_ylabel(r"$U_e/U_\infty$"); axs[1].set_ylabel("θ/c"); axs[2].set_ylabel("$H_{12}$")
axs[1].set_ylim(0, 0.0095); axs[2].set_ylim(1.2, 2.3); axs[0].set_ylim(0.8, 2.6)
axs[2].axhline(2.0, color=SEP, lw=0.8, ls=":")
for ax in axs:
    ax.set_xlabel("x/c"); ax.set_xlim(0, 1); ax.axvline(0.925, color=SEP, lw=1.0, ls="--")
axs[2].text(0.91, 1.25, "observed\nseparation", fontsize=7, color="#666666", ha="right")
h, l = axs[1].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, fontsize=7, bbox_to_anchor=(0.5, -0.12))
fig.tight_layout(); fig.savefig(FIG / "stage2_naca_coupled.pdf"); plt.close(fig)
# Aft growth rate (dtheta/dx from 0.8 to 0.9, or to H=2 if earlier), mid-chord theta error, measured H=2 crossing.
rx = np.array([r["x_over_c"] for r in ref]); rth = np.array([r["measured_theta_over_c"] for r in ref]); rH = np.array([r["measured_h12"] for r in ref])
macros["sTwoGrowthMeas"] = f"{(np.interp(.9, rx, rth)-np.interp(.8, rx, rth))/0.1:.4f}"
macros["sTwoMeasHnine"] = f"{np.interp(.9, rx, rH):.2f}"
# NASA CR-197497 Table 3 (printed p.11, PDF p.15; checked against the page image): separation at 0.925c from tuft and
# oil flow, measured H = 2.12 there. Linear interpolation between x/c 0.9 and 0.925 gives the measured H = 2 crossing.
hx, hH = np.append(rx[rx <= 0.901], 0.925), np.append(rH[rx <= 0.901], 2.12)
k = int(np.argmax(hH >= 2.0)); macros["sTwoMeasHtwo"] = f"{hx[k-1] + (2-hH[k-1])/(hH[k]-hH[k-1])*(hx[k]-hx[k-1]):.2f}"
for label, d, name, color, tag in runs:
    _, tur = branch(d, name)
    xt = np.array([r["x_over_c"] for r in tur]); tt = np.array([r["theta_over_c"] for r in tur])
    x2 = min(0.9, xt[-1]); macros[f"sTwoGrowth{tag}"] = f"{(np.interp(x2, xt, tt)-np.interp(.8, xt, tt))/(x2-.8):.4f}"
    errs = [100*(np.interp(x, xt, tt)/np.interp(x, rx, rth)-1) for x in (0.4, 0.5, 0.6, 0.7)]
    macros[f"sTwoMid{tag}"] = f"{min(errs):+.0f}\\% to {max(errs):+.0f}\\%"
# SU2 forces: last iteration and the spread of the last 1000 iterations (the steady solutions oscillate slowly)
for tag, t in (("C", "a12p4"), ("D", "a10p326"), ("E", "a11p0")):
    h = list(csv.reader(open(root / f"cases/naca2412/su2/history_{t}.csv")))
    head = [c.strip().strip('"') for c in h[0]]; iCL, iCD = head.index("CL"), head.index("CD")
    cl = np.array([float(r[iCL]) for r in h[-1000:]]); cd = np.array([float(r[iCD]) for r in h[-1000:]])
    macros[f"sTwoSuCL{tag}"] = f"{cl[-1]:.3f}"; macros[f"sTwoSuCD{tag}"] = f"{cd[-1]:.4f}"
    macros[f"sTwoSuCLspread{tag}"] = f"{100*np.ptp(cl)/cl.mean():.1f}"; macros[f"sTwoSuCDspread{tag}"] = f"{100*np.ptp(cd)/cd.mean():.0f}"
macros["sTwoSuAlphaCL"] = f"{10.326 + (1.33 - float(macros['sTwoSuCLD']))*(12.4 - 10.326)/(float(macros['sTwoSuCLC']) - float(macros['sTwoSuCLD'])):.1f}"
xf = (R2 / "xfoil.txt").read_text()
macros["sTwoCpDiffE"] = f"{max(abs(float(macros['sTwoCp'+n+'E']) - float(macros['sTwoCp'+n+'P'])) for n in ('Six', 'Eight')):.3f}"
macros["sTwoAlphaCL"] = re.search(r"cl1p33 a =\s*(\S+)", xf).group(1)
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
macros.update(sTwoMayRestartS=f"{ms:.3f}", sTwoMayRestartTh=f"{1e4*mt:.2f}", sTwoHorRestartS=f"{hs:.3f}", sTwoHorRestartTh=f"{1e4*ht:.2f}",
              sTwoMayVsCls=f"{100*(np.interp(3.2, *may.T)/np.interp(3.2, *cls.T)-1):+.1f}", sTwoHorVsCls=f"{100*(np.interp(3.2, *hor.T)/np.interp(3.2, *cls.T)-1):+.1f}")
macros.update(sTwoNmetal=str(len(m5)), sTwoErrCls=f"{100*np.mean(np.abs(ec)):.1f}", sTwoErrMay=f"{100*np.mean(np.abs(em)):.1f}",
              sTwoBiasCls=f"{100*np.mean(ec):+.1f}", sTwoBiasMay=f"{100*np.mean(em):+.1f}",
              sTwoLowCls=f"{100*ec[0]:+.0f}", sTwoLowMay=f"{100*em[0]:+.0f}",
              sTwoMayDesign=f"{np.interp(3.2, *may.T):.5f}", sTwoClsDesign=f"{np.interp(3.2, *cls.T):.5f}")
(root / "report_final" / "stage2_values.tex").write_text(
    "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(macros.items())))
print("\n".join(f"{k}={v}" for k, v in sorted(macros.items())))
