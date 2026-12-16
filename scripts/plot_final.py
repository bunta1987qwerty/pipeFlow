#!/usr/bin/env python3
"""Figures and key values for the final class report (reads results/final/)."""
import csv, math, re
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
R = root / "results" / "final"
FIG = root / "report_final" / "figures"
FIG.mkdir(parents=True, exist_ok=True)
# Reference categorical slots (dataviz palette, light mode) + neutral ink for experiment.
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RAMP = {"low": "#84b9f3", "mid": "#257de0", "high": "#0f4a96"}  # ordinal blue ramp for Re
INK, GRID = "#333333", "#d9d9d9"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#888888", "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 1.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})

def read(path):
    if not path.exists(): return []
    with path.open() as f:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]

def case(name):
    lam = read(R / f"{name}.csv")
    tur = read(R / f"{name}.csv.turbulent.csv")
    log = (R / f"{name}.log").read_text()
    ev = {}
    m = re.search(r"^transition=(\S+) x_over_c=(\S+)", log, re.M)
    if m: ev["transition"] = (m.group(1), float(m.group(2)))
    if "status=laminar_separation" in log and lam: ev["lam_sep"] = lam[-1]["x_over_c"]
    if ("assumed_reattachment" in log or "turbulent_restart_at_laminar_separation" in log) and tur:
        ev["restart"] = tur[0]["x_over_c"]
    m = re.search(r"turbulent_status=(\S+) last_x_over_c=(\S+)", log)
    if m: ev["turb_end"] = (m.group(1), float(m.group(2)))
    return lam, tur, ev

def downstream(lam):
    """Laminar rows from the nose onward (the NACA upper march starts on the lower side)."""
    i = min(range(len(lam)), key=lambda k: lam[k]["x_over_c"]) if lam else 0
    return lam[i:]

def plot_branch(ax, lam, tur, key, color, label=None, ls="-"):
    lam = [r for r in downstream(lam) if math.isfinite(r[key])]
    ax.plot([r["x_over_c"] for r in lam], [r[key] for r in lam], color=color, ls=ls, label=label)
    t = [r for r in tur if math.isfinite(r[key])]
    ax.plot([r["x_over_c"] for r in t], [r[key] for r in t], color=color, ls=ls)

drag = {}
for line in (R / "drag.txt").read_text().splitlines():
    w = line.split()
    tag = " ".join(w[:2]) if line.startswith("eqh_tu") else " ".join(w[:3])
    m = re.search(r"(?:proxy|estimate)=(\S+)", line)
    drag[tag.strip()] = float(m.group(1))
settings = dict(kv.split("=") for kv in (R / "settings.txt").read_text().split())

# ---- Figure 1: pressure distributions
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
rows = list(csv.DictReader((root / "cases/naca2412/figure7b_cp_preliminary.csv").open()))
for surf, color, mk in (("upper", BLUE, "o"), ("lower", ORANGE, "s")):
    pts = [(float(r["x_over_c"]), float(r["cp"])) for r in rows if r["surface"] == surf]
    axs[0].plot(*zip(*pts), color=color, marker=mk, ms=3.5, lw=1.0, label=f"{surf} surface")
axs[0].invert_yaxis(); axs[0].set_xlabel("x/c"); axs[0].set_ylabel("$C_p$")
axs[0].set_title("NACA 2412, α=12.4°, Re=2.2×10⁶ (measured)", fontsize=9); axs[0].legend()
e = read(root / "cases/eqh1260/edge_velocity.csv")
axs[1].plot([r["x_over_c"] for r in e], [r["cp"] for r in e], color=BLUE, marker="o", ms=3, lw=1.0, label="both surfaces")
axs[1].invert_yaxis(); axs[1].set_xlabel("x/c"); axs[1].set_title("EQH 1260, α=0° (theoretical, Fage & Walker)", fontsize=9)
axs[1].legend()
fig.savefig(FIG / "pressure.pdf"); plt.close(fig)

# ---- Figure 2: NACA upper vs NASA experiment
lam, tur, ev_nu = case("naca_upper_cs_2200000")
ref = read(root / "cases/naca2412/nasa_boundary_layer_measured.csv")
cfref = read(root / "cases/naca2412/nasa_skin_friction_measured.csv")
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.2))
for ax, key, mkey, lab in ((axs[0,0], "theta_over_c", "measured_theta_over_c", "θ/c"),
                            (axs[0,1], "delta_star_over_c", "measured_delta_star_over_c", "δ*/c"),
                            (axs[1,0], "h12", "measured_h12", "$H_{12}$")):
    plot_branch(ax, lam, tur, key, BLUE, "integral method")
    ax.plot([r["x_over_c"] for r in ref], [r[mkey] for r in ref], "o", color=INK, ms=4, mfc="none", label="NASA CR-197497")
    ax.set_ylabel(lab); ax.set_xlabel("x/c")
axs[1,0].axhline(2.0, color="#999999", lw=0.8, ls=":"); axs[1,0].text(0.02, 2.03, "H=2 separation criterion", fontsize=7, color="#666666")
axs[0,0].legend(loc="upper left")
t = [r for r in tur]
axs[1,1].plot([r["x_over_c"] for r in t], [r["cf_local"]*r["ue_over_uinf"]**2 for r in t], color=BLUE, label="integral method")
axs[1,1].plot([r["x_over_c"] for r in cfref], [r["measured_cf_freestream"] for r in cfref], "o", color=INK, ms=4, mfc="none", label="NASA (razor blade)")
axs[1,1].set_ylabel(r"$c_f\,(U_e/U_\infty)^2$"); axs[1,1].set_xlabel("x/c"); axs[1,1].set_ylim(0, 0.014)
for ax in axs.flat:
    ax.axvline(0.925, color=ORANGE, lw=1.0, ls="--")
axs[0,1].text(0.915, axs[0,1].get_ylim()[1]*0.9, "observed\nseparation", color=INK, fontsize=7, ha="right")
fig.tight_layout(); fig.savefig(FIG / "naca_vs_experiment.pdf"); plt.close(fig)

# ---- Figure 3/4: full BL variable sets
def variable_panel(name, title, fname, events_text):
    lam, tur, ev = case(name)
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.2))
    for key, lab, color, ls in (("delta99_over_c", "δ₉₉/c", BLUE, "-"), ("delta_star_over_c", "δ*/c", ORANGE, "--"),
                                ("theta_over_c", "θ/c", AQUA, "-."), ("delta3_over_c", "δ₃/c", INK, ":")):
        plot_branch(axs[0,0], lam, tur, key, color, lab, ls)
    axs[0,0].set_ylabel("thickness / c"); axs[0,0].legend(loc="lower right", ncol=2); axs[0,0].set_yscale("log")
    plot_branch(axs[0,1], lam, tur, "h12", BLUE, "$H_{12}$")
    plot_branch(axs[0,1], lam, tur, "h32", ORANGE, "$H_{32}$", "--")
    axs[0,1].set_ylabel("shape factor"); axs[0,1].legend()
    plot_branch(axs[1,0], lam, tur, "cf_local", BLUE)
    axs[1,0].set_ylabel("$c_f$ (local)"); axs[1,0].set_yscale("log")
    plot_branch(axs[1,1], lam, tur, "ue_over_uinf", BLUE)
    axs[1,1].set_ylabel("$U_e/U_\\infty$")
    for ax in axs.flat:
        ax.set_xlabel("x/c")
        for key, color in (("lam_sep", ORANGE), ("restart", AQUA)):
            if key in ev: ax.axvline(ev[key], color=color, lw=0.9, ls="--")
        if "transition" in ev: ax.axvline(ev["transition"][1], color=AQUA, lw=0.9, ls="--")
        if "turb_end" in ev and ev["turb_end"][0] == "separation_proxy": ax.axvline(ev["turb_end"][1], color=INK, lw=0.9, ls=":")
    fig.suptitle(title + "\n" + events_text, fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / fname); plt.close(fig)
    return ev

ev_eqh_cs = variable_panel("eqh_cs_3200000", "EQH 1260, Re=3.2×10⁶, Cebeci–Smith (laminar separation → turbulent)",
    "eqh_cs_variables.pdf", "orange: laminar separation and turbulent restart, dotted: H=2")
ev_eqh_ags = variable_panel("eqh_ags_3200000", f"EQH 1260, Re=3.2×10⁶, Abu-Ghannam & Shaw (Tu={settings['EQH_TU']}%)",
    "eqh_ags_variables.pdf", "aqua: transition onset, dotted: H=2")
variable_panel("naca_upper_cs_2200000", "NACA 2412 upper surface, Re=2.2×10⁶, α=12.4°",
    "naca_upper_variables.pdf", "orange: laminar separation, aqua: turbulent restart")
ev_nl = variable_panel("naca_lower_cs_2200000", "NACA 2412 lower surface, Re=2.2×10⁶, α=12.4°",
    "naca_lower_variables.pdf", "aqua: grit trip at x/c=0.05")

# ---- Figure 5: Reynolds-number effects
fig, axs = plt.subplots(2, 3, figsize=(7.4, 4.6))
for row, (prefix, res, lab) in enumerate((("naca_upper_cs", (1100000, 2200000, 4400000), "NACA upper"),
                                          ("eqh_ags", (1600000, 3200000, 4800000), "EQH (A-G&S)"))):
    for re_, color in zip(res, (RAMP["low"], RAMP["mid"], RAMP["high"])):
        lam, tur, _ = case(f"{prefix}_{re_}")
        for col, key in enumerate(("theta_over_c", "h12", "cf_local")):
            plot_branch(axs[row, col], lam, tur, key, color, f"Re={re_/1e6:.1f}×10⁶")
    axs[row,0].set_ylabel(f"{lab}\nθ/c"); axs[row,1].set_ylabel("$H_{12}$"); axs[row,2].set_ylabel("$c_f$")
    axs[row,2].set_yscale("log"); axs[row,0].legend(fontsize=7)
for ax in axs.flat: ax.set_xlabel("x/c")
fig.tight_layout(); fig.savefig(FIG / "reynolds.pdf"); plt.close(fig)

# ---- Figure 6: EQH transition and drag vs Tu
tus, xt, cds = [], [], []
for f in sorted(R.glob("eqh_tu_*.log"), key=lambda p: float(p.stem.split("_")[-1])):
    tu = float(f.stem.split("_")[-1])
    m = re.search(r"^transition=\S+ x_over_c=(\S+)", f.read_text(), re.M)
    tus.append(tu); xt.append(float(m.group(1)) if m else float("nan")); cds.append(drag[f"eqh_tu tu={f.stem.split('_')[-1]}"])
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8))
axs[0].plot(tus, xt, "o-", color=BLUE, ms=4, label="Abu-Ghannam & Shaw onset")
axs[0].axhline(ev_eqh_cs["lam_sep"], color=ORANGE, ls="--", lw=1, label="laminar separation (Thwaites)")
axs[0].set_xscale("log"); axs[0].set_xlabel("free-stream turbulence Tu (%)"); axs[0].set_ylabel("transition x/c"); axs[0].legend(fontsize=7)
axs[1].plot(tus, [c*1e3 for c in cds], "o-", color=BLUE, ms=4, label="Abu-Ghannam & Shaw")
axs[1].axhline(drag["eqh re=3200000 cs"]*1e3, color=AQUA, ls="-.", lw=1, label="Cebeci–Smith")
axs[1].axhline(3.71, color=INK, ls="--", lw=1, label="measured, Fage & Walker")
axs[1].set_xscale("log"); axs[1].set_xlabel("free-stream turbulence Tu (%)"); axs[1].set_ylabel("$C_D$ × 10³"); axs[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "eqh_tu.pdf"); plt.close(fig)


# ---- Figure 7: EQH drag against Reynolds number, with Fage & Walker measurements
def table(path):
    return [r for r in csv.reader(l for l in path.open() if not l.startswith("#"))][1:]
t4 = [(float(a)/1e6, float(c)) for a, b, c in table(root / "cases/eqh1260/fage_walker_table4_drag.csv")]
t5 = [(float(a)/1e6, float(c)) for a, b, c in table(root / "cases/eqh1260/fage_walker_table5_metal_skin_drag.csv")]
sweep = {}
for k, v in drag.items():
    if k.startswith("eqh_resweep"):
        _, model, re_ = k.split()
        sweep.setdefault(model.split("=")[1], []).append((float(re_.split("=")[1])/1e6, v))
fig, ax = plt.subplots(figsize=(6.0, 3.6))
ax.plot(*zip(*sorted(sweep["cs"])), "-", color=AQUA, lw=1.8, label="Cebeci–Smith (turbulent from laminar separation)")
for tu, color, ls in (("0.05", RAMP["low"], "--"), ("0.1", RAMP["mid"], "--"), ("0.2", RAMP["high"], "--")):
    ax.plot(*zip(*sorted(sweep["ags" + tu])), ls, color=color, lw=1.4, label=f"Abu-Ghannam & Shaw, Tu={tu}%")
ax.plot(*zip(*t4), "o", color=INK, ms=6, mfc="none", label="measured, 42-in wooden model (Table 4)")
ax.plot(*zip(*t5), "s", color=INK, ms=4.5, label="measured, 70.4-in metal skin (Table 5)")
ax.set_xlabel("Re × 10⁻⁶"); ax.set_ylabel("$C_D$ (wall-corrected)"); ax.set_ylim(0.0025, 0.0075)
ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
fig.tight_layout(); fig.savefig(FIG / "eqh_drag_re.pdf"); plt.close(fig)
# ---- Key values for the report text (LaTeX macros)
def at(lam, tur, x, key):
    """Linear interpolation in x/c (Part 2 interpolates the same way, so shared values agree)."""
    rows = sorted((r for r in downstream(lam) + tur if math.isfinite(r[key])), key=lambda r: r["x_over_c"])
    xs = [r["x_over_c"] for r in rows]
    if not xs[0] <= x <= xs[-1]:   # np.interp would clamp silently
        raise ValueError(f"at(): x/c={x} outside the data range [{xs[0]}, {xs[-1]}] for {key}")
    return float(np.interp(x, xs, [r[key] for r in rows]))
lam_nu, tur_nu, ev_nu = case("naca_upper_cs_2200000")
lam_nl, tur_nl, _ = case("naca_lower_cs_2200000")
K = {
 "nacaLamSep": f"{ev_nu['lam_sep']:.4f}", "nacaRestart": f"{ev_nu['restart']:.4f}",
 "nacaThetaEight": f"{at(lam_nu,tur_nu,0.8,'theta_over_c'):.5f}", "nacaHEight": f"{at(lam_nu,tur_nu,0.8,'h12'):.2f}",
 "nacaDsEight": f"{at(lam_nu,tur_nu,0.8,'delta_star_over_c'):.5f}",
 "nacaThetaNine": f"{at(lam_nu,tur_nu,0.9,'theta_over_c'):.5f}", "nacaHNine": f"{at(lam_nu,tur_nu,0.9,'h12'):.2f}",
 "nacaDsNine": f"{at(lam_nu,tur_nu,0.9,'delta_star_over_c'):.5f}",
 "nacaHTE": f"{tur_nu[-1]['h12']:.2f}",
 "nacaLowerThetaTE": f"{tur_nl[-1]['theta_over_c']:.6f}", "nacaUpperThetaTE": f"{tur_nu[-1]['theta_over_c']:.5f}",
 "nacaCdSY": f"{drag['naca re=2200000 cs']:.4f}",
 "nacaCdSYlow": f"{drag['naca re=1100000 cs']:.4f}", "nacaCdSYhigh": f"{drag['naca re=4400000 cs']:.4f}",
 "eqhLamSep": f"{ev_eqh_cs['lam_sep']:.3f}", "eqhRestart": f"{ev_eqh_cs['restart']:.3f}",
 "eqhCsTurbEnd": f"{ev_eqh_cs['turb_end'][1]:.3f}", "eqhCdCs": f"{drag['eqh re=3200000 cs']:.5f}",
 "eqhAgsTrans": f"{ev_eqh_ags['transition'][1]:.3f}", "eqhAgsTurbEnd": f"{ev_eqh_ags['turb_end'][1]:.3f}",
 "eqhCdAgs": f"{drag['eqh re=3200000 ags']:.5f}", "eqhTu": settings["EQH_TU"],
 "eqhCdAgsLow": f"{drag['eqh re=1600000 ags']:.5f}", "eqhCdAgsHigh": f"{drag['eqh re=4800000 ags']:.5f}",
 "eqhCdCsLow": f"{drag['eqh re=1600000 cs']:.5f}",
 "eqhCsThreeOh": f"{drag['eqh_resweep model=cs re=3200000']:.5f}", "eqhCdCsHigh": f"{drag['eqh re=4800000 cs']:.5f}",
}

# ---- NACA aft momentum balance (measured theta, H and wall pressure, x/c 0.8 -> 0.9)
edge = read(root / "cases/naca2412/upper_edge.csv")
nose = min(range(len(edge)), key=lambda i: edge[i]["x_over_c"])
def edge_at(x, key):
    e = edge[nose:]
    for a, b in zip(e, e[1:]):
        if a["x_over_c"] <= x <= b["x_over_c"]:
            f = (x-a["x_over_c"])/(b["x_over_c"]-a["x_over_c"]); return a[key]+f*(b[key]-a[key])
refx = {round(r["x_over_c"], 1): r for r in ref}
u8, u9 = edge_at(0.8, "ue_over_uinf"), edge_at(0.9, "ue_over_uinf")
ds = edge_at(0.9, "s_over_c") - edge_at(0.8, "s_over_c")
t8, t9 = refx[0.8]["measured_theta_over_c"], refx[0.9]["measured_theta_over_c"]
hm = (refx[0.8]["measured_h12"] + refx[0.9]["measured_h12"])/2; tm = (t8+t9)/2
press = -(hm+2)*tm*math.log(u9/u8); shear = 0.0016/2*ds  # generous shear bound: model cf
K.update({"mbUeRatio": f"{u8/u9:.3f}", "mbMeasDtheta": f"{t9-t8:.5f}", "mbAllowed": f"{press+shear:.5f}",
          "mbFactor": f"{(t9-t8)/(press+shear):.1f}",
          "mbHneeded": f"{(t9-t8-shear)/(tm*math.log(u8/u9))-2:.1f}",
          "mbUeNeeded": f"{math.exp((t9-t8-shear)/((hm+2)*tm)):.3f}"})
# the same balance with H12 = delta*/theta from the two thickness plots instead of the separately plotted H12
hr = {x: refx[x]["measured_delta_star_over_c"]/refx[x]["measured_theta_over_c"] for x in (0.8, 0.9, 1.0)}; hmr = (hr[0.8]+hr[0.9])/2
K.update({"mbHrEight": f"{hr[0.8]:.2f}", "mbHrNine": f"{hr[0.9]:.2f}", "mbAllowedR": f"{(hmr+2)*tm*math.log(u8/u9)+shear:.5f}",
          "mbUeNeededR": f"{math.exp((t9-t8-shear)/((hmr+2)*tm)):.3f}", "mbHrTwoAt": f"{0.9+0.025*(2-hr[0.9])/(2.12-hr[0.9]):.2f}--{0.9+0.1*(2-hr[0.9])/(hr[1.0]-hr[0.9]):.2f}"})   # end point: NASA Table 3 (H = 2.12 at 0.925) or the ratio at x/c = 1
with (root / "report_final" / "key_values.tex").open("w") as f:
    f.write("% Generated by scripts/plot_final.py from results/final; do not edit.\n")
    for k, v in K.items(): f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
for k, v in K.items(): print(f"{k:18s} {v}")
