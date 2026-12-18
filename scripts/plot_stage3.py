#!/usr/bin/env python3
"""Stage 3 figures and key values (reads results/stage3/)."""
import csv, math, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
root = Path(__file__).resolve().parents[1]
R = root / "results" / "stage3"
FIG = root / "report_final" / "figures"; FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RAMP = ["#c6dcf7", "#84b9f3", "#4f97ea", "#257de0", "#1763b8", "#0f4a96"]   # sequential blue, light to dark
INK, GRID, REF = "#333333", "#d9d9d9", "#999999"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#888888", "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 1.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
def load(p):
    rows = list(csv.DictReader(open(p)))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
macros = {}
# ---------------- laminar entrance
lp, lc = load(R / "lam_pipe_stations.csv"), load(R / "lam_channel_stations.csv")
ip, ic = load(R / "int_lam_pipe.csv"), load(R / "int_lam_channel.csv")
prof = load(R / "lam_pipe_profiles.csv")
fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.8))
for st, it, fd, um, color, name in ((lp, ip, 64, 2.0, BLUE, "pipe"), (lc, ic, 96, 1.5, ORANGE, "channel")):
    axs[0].plot(st["x_plus"], st["u_max"], color=color, label=f"{name}: marching solution")
    axs[0].plot(it["x_plus"], it["u_core"], color=color, ls="--", label=f"{name}: integral method")
    K = st["pressure_drop"] - fd * st["x_plus"]
    axs[1].plot(st["x_plus"], K, color=color)
    axs[1].plot(it["x_plus"], it["pressure_drop"] - fd * it["x_plus"], color=color, ls="--")
    L = st["x_plus"][np.argmax(st["u_max"] >= 0.99 * um)]
    tag = "Pipe" if name == "pipe" else "Chan"
    macros[f"sThr{tag}K"] = f"{K[-1]:.3f}"
    macros[f"sThr{tag}L"] = f"{L:.4f}"
    macros[f"sThr{tag}IntL"] = f"{it['x_plus'][-1]:.4f}"
    for xp in (0.005, 0.01, 0.02):
        key = {0.005: "Half", 0.01: "One", 0.02: "Two"}[xp]
        if xp > it["x_plus"][-1]:      # never interpolate past the end of the integral calculation
            macros[f"sThr{tag}Uerr{key}"] = macros[f"sThr{tag}Perr{key}"] = "--"; continue
        um_m, um_i = np.interp(xp, st["x_plus"], st["u_max"]), np.interp(xp, it["x_plus"], it["u_core"])
        dp_m, dp_i = np.interp(xp, st["x_plus"], st["pressure_drop"]), np.interp(xp, it["x_plus"], it["pressure_drop"])
        macros[f"sThr{tag}Uerr{key}"] = f"{100*(um_i/um_m-1):+.1f}"
        macros[f"sThr{tag}Perr{key}"] = f"{100*(dp_i/dp_m-1):+.1f}"
lit = list(csv.DictReader(l for l in open(root / "cases/ducts/literature_laminar_entrance.csv") if not l.startswith("#")))
man = np.array([(float(r["quantity"].split("_")[-1]), float(r["value"])) for r in lit if r["quantity"].startswith("u_max_at")])
axs[0].plot(man[:, 0], man[:, 1], "o", color=INK, ms=3.5, mfc="none", label="pipe: Manohar (Shah & London 1971)")
axs[0].set_xscale("log"); axs[0].set_xlim(1e-4, 0.15); axs[0].set_xlabel("$x^+ = x/(D_h Re)$"); axs[0].set_ylabel("$u_{max}/U_b$")
axs[1].set_xscale("log"); axs[1].set_xlim(1e-4, 0.15); axs[1].set_xlabel("$x^+$"); axs[1].set_ylabel(r"$K(x)=\Delta p^* - 4f_{fd}\,x/D_h$")
xs = np.linspace(0, 0.5, 50)
for k, xp in enumerate(sorted(set(prof["x_over_dh"]))):
    sel = prof["x_over_dh"] == xp
    axs[2].plot(prof["u_over_ub"][sel], prof["r_over_dh"][sel] / 0.5, color=RAMP[k], label=f"$x^+$={xp/1000:.2g}")
axs[2].plot(2 * (1 - xs**2 / 0.25), xs / 0.5, "o", color=INK, ms=3, mfc="none", markevery=4, label="Poiseuille")
axs[2].set_xlabel("$u/U_b$ (pipe)"); axs[2].set_ylabel("$r/R$"); axs[2].legend(fontsize=7, loc="lower left")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, fontsize=7, bbox_to_anchor=(0.38, -0.13))
fig.tight_layout(); fig.savefig(FIG / "stage3_laminar.pdf"); plt.close(fig)
# ---------------- literature comparison table (stage3_literature.tex)
def shah(x, K, fre, c):
    return 3.44/np.sqrt(x) + (K/(4*x) + fre - 3.44/np.sqrt(x))/(1 + c/x**2)
lv = {(r["quantity"], r["geometry"], r["solution"].split()[0]): float(r["value"]) for r in lit}
mu = [100*(np.interp(x, lp["x_plus"], lp["u_max"])/u - 1) for x, u in man]
fp = [100*((np.interp(x, lp["x_plus"], lp["pressure_drop"])/(4*x))/shah(x, 1.25, 16, 0.00021) - 1) for x in np.logspace(np.log10(5e-4), -1, 30)]
fc = [100*((np.interp(x, lc["x_plus"], lc["pressure_drop"])/(4*x))/shah(x, 0.674, 24, 0.000029) - 1) for x in np.logspace(np.log10(5e-4), np.log10(lc["x_plus"][-1]), 30)]
Kman = np.interp(0.053625, lp["x_plus"], lp["pressure_drop"]) - 64*0.053625
row = lambda *c: " & ".join(c) + r" \\"
lines = [r"\newcommand{\literaturetable}{\begin{table}[H]\centering\small",
 r"\caption{Laminar entrance: marching solution against the literature (uniform inlet, Fanning $f$, $x^+=x/(D_hRe)$).}",
 r"\label{tab:literature}\resizebox{\textwidth}{!}{\begin{tabular}{lllll}\toprule",
 row("Quantity", "This work", "Literature", "Solution in the literature", "Source") + r"\midrule",
 row(r"Pipe $u_{max}/U_b$, 8 stations $x^+=0.0004$--0.050", f"{min(mu):+.2f}\\% to {max(mu):+.2f}\\%", "tabulated", "Manohar, boundary-layer equations", r"\cite{shah71} Table 5"),
 row(r"Pipe $K$ at $x^+=0.0536$", f"{Kman:.3f}", "1.2135", "Manohar, boundary-layer equations", r"\cite{shah71} Table 5"),
 row(r"Pipe $L_{hy}^+$ (99\% of $u_{max}$)", macros["sThrPipeL"], r"just above 0.050", "Manohar (from Table 5)", r"\cite{shah71}"),
 row(r"Pipe $f_{app}Re$, $x^+=5\times10^{-4}$--0.1", f"{min(fp):+.1f}\\% to {max(fp):+.1f}\\%", r"Shah, $K(\infty)=1.25$", "correlation", r"\cite{ghiaasiaan}"),
 row(r"Channel $K(\infty)$", macros["sThrChanK"], f"{lv[('K_inf','plates','Bodoia')]:.3f}", r"Bodoia \& Osterle, boundary-layer", r"\cite{citeseer}"),
 row(r"Channel $L_{hy}^+$", macros["sThrChanL"], f"{lv[('L_hy_plus','plates','Bodoia')]:.3f}", r"Bodoia \& Osterle, boundary-layer", r"\cite{citeseer}"),
 row(r"Channel $f_{app}Re$", f"{min(fc):+.1f}\\% to {max(fc):+.1f}\\%", r"Shah, $K(\infty)=0.674$", "correlation", r"\cite{ghiaasiaan}"),
 row(r"Annulus $R_i/R_o=0.5$, $fRe$", "23.814", "23.813", "exact", r"\cite{shah71} Table 34"),
 row(r"Integral method: $x^+$ of the last station before fully developed $U_c$, pipe / channel", f"{macros['sThrPipeIntL']} / {macros['sThrChanIntL']}",
     f"{lv[('L_hy_plus','tube','McComas')]:.4f} / {lv[('L_hy_plus','plates','McComas')]:.5f}", "McComas, inviscid core", r"\cite{shah71} Table 34") + r"\bottomrule",
 r"\end{tabular}}\end{table}}"]
(root / "report_final" / "stage3_literature.tex").write_text("\n".join(lines) + "\n")
macros.update(sThrManMin=f"{min(mu):+.2f}", sThrManMax=f"{max(mu):+.2f}", sThrShahPipeMin=f"{min(fp):+.1f}", sThrShahPipeMax=f"{max(fp):+.1f}",
              sThrShahChanMin=f"{min(fc):+.1f}", sThrShahChanMax=f"{max(fc):+.1f}", sThrKman=f"{Kman:.3f}")
# ---------------- turbulent pipe
tp, it = load(R / "turb_pipe_1e5_stations.csv"), load(R / "int_turb_pipe_1e5.csv")
def prandtl(r):
    f = 0.02
    for _ in range(200): f = (2.0 * math.log10(r * math.sqrt(f)) - 0.8) ** -2
    return f
fd = []
for p in sorted(R.glob("turb_fd_*_stations.csv"), key=lambda p: int(p.stem.split("_")[2])):
    re_ = int(p.stem.split("_")[2]); s = load(p); fd.append((re_, 4 * s["cf_right"][-1], s["u_max"][-1]))
fd = np.array(fd)
fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.8))
axs[0].plot(tp["x_over_dh"], tp["u_max"], color=BLUE, label="marching, mixing length")
axs[0].plot(it["x_over_dh"], it["u_core"], color=ORANGE, ls="--", label="integral method (Head)")
axs[0].set_xlabel("$x/D$"); axs[0].set_ylabel("$u_{max}/U_b$"); axs[0].set_xlim(0, 80)
axs[1].plot(tp["x_over_dh"], tp["cf_right"], color=BLUE)
axs[1].plot(it["x_over_dh"], it["cf_bulk"], color=ORANGE, ls="--")
axs[1].set_xlabel("$x/D$"); axs[1].set_ylabel(r"$\tau_w/(\frac{1}{2}\rho U_b^2)$"); axs[1].set_xlim(0, 80); axs[1].set_ylim(0.003, 0.007)
rr = np.logspace(3.5, 6.5, 100)
axs[2].plot(rr, [prandtl(x) for x in rr], color=INK, lw=1.0, label="Prandtl smooth-pipe law")
axs[2].plot(fd[:, 0], fd[:, 1], "o", color=BLUE, ms=4, label="marching, fully developed")
axs[2].set_xscale("log"); axs[2].set_yscale("log"); axs[2].set_xlabel("$Re_D$"); axs[2].set_ylabel("Darcy $f$")
axs[2].legend(fontsize=7)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, fontsize=7, bbox_to_anchor=(0.38, -0.08))
fig.tight_layout(); fig.savefig(FIG / "stage3_turbulent.pdf"); plt.close(fig)
errs = [100 * (f / prandtl(r) - 1) for r, f, _ in fd]
macros.update(sThrTurbErrMin=f"{min(errs):+.1f}", sThrTurbErrMax=f"{max(errs):+.1f}",
              sThrTurbUcFd=f"{tp['u_max'][-1]:.3f}", sThrHeadStop=f"{it['x_over_dh'][-1]:.0f}", sThrHeadUcStop=f"{it['u_core'][-1]:.3f}")
ufd = tp["u_max"][-1]
macros["sThrTurbDev"] = f"{tp['x_over_dh'][np.argmax(tp['u_max'] >= 0.99 * ufd)]:.0f}"
for x in (10, 20):
    assert x <= it["x_over_dh"][-1]
    macros[f"sThrHeadUerr{'Ten' if x == 10 else 'Twenty'}"] = f"{100*(np.interp(x, it['x_over_dh'], it['u_core'])/np.interp(x, tp['x_over_dh'], tp['u_max'])-1):+.1f}"
    macros[f"sThrHeadCferr{'Ten' if x == 10 else 'Twenty'}"] = f"{100*(np.interp(x, it['x_over_dh'], it['cf_bulk'])/np.interp(x, tp['x_over_dh'], tp['cf_right'])-1):+.0f}"
_xi = np.array([v for v in it['x_over_dh'] if 0 < v <= 20])
_err = np.interp(_xi, it['x_over_dh'], it['u_core'])/np.interp(_xi, tp['x_over_dh'], tp['u_max']) - 1
macros["sThrHeadUerrMax"] = f"{100*np.max(np.abs(_err)):.1f}"   # largest |error| over 0 < x/D <= 20 (not one point)
macros["sThrUcOvershoot"] = f"{tp['u_max'].max():.4f}"
macros["sThrUcOvershootX"] = f"{tp['x_over_dh'][np.argmax(tp['u_max'])]:.0f}"
# ---------------- turbulent pipe against DNS (Pirozzoli et al.)
dns = [r for r in csv.DictReader(l for l in open(root / "cases/ducts/dns_pipe_friction.csv") if not l.startswith("#")) if r["case"] in "A B C D E F G".split()]
rows = []
for r in dns:
    reb = float(r["re_b"]); f_d = float(r["f"]); uc_d = float(r["u_cl_plus"]) * math.sqrt(f_d / 8)
    runs = {int(p.stem.split("_")[2]): p for p in R.glob("turb_dns_*_stations.csv")}
    s = load(runs[min(runs, key=lambda v: abs(v - reb))])
    rows.append((reb, f_d, 4 * s["cf_right"][-1], uc_d, s["u_max"][-1]))
rows = np.array(rows); ef = 100 * (rows[:, 2] / rows[:, 1] - 1); eu = 100 * (rows[:, 4] / rows[:, 3] - 1); hi = rows[:, 0] > 1e4
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1.5, 1]})
dU = []
for (reb, tau), color in zip(((17001, 500), (44000, 1140), (284998, 6000)), (RAMP[1], RAMP[3], RAMP[5])):
    d = np.array([list(map(float, l.split()[:2])) for l in open(root / f"cases/ducts/dns_pirozzoli/Pipe_profiles_Retau{tau}.dat") if l.strip() and l[0] not in "%#"])
    st = load(R / f"turb_dns_{reb}_stations.csv"); pr = load(R / f"turb_dns_{reb}_profiles.csv")
    ut = math.sqrt(st["cf_right"][-1] / 2); yp = (0.5 - pr["r_over_dh"]) * reb * ut; up = pr["u_over_ub"] / ut; o = np.argsort(yp)
    axs[0].plot(yp[o], up[o], color=color, label=f"mixing length, $Re_b$ = {reb:,.0f}")
    k = np.unique(np.geomspace(1, len(d) - 1, 28).astype(int))
    axs[0].plot(d[k, 0], d[k, 1], "o", ms=3.5, mfc="none", color=INK, label="DNS" if tau == 500 else None)
    sel = (d[:, 0] >= 1) & (d[:, 0] <= yp.max())
    dU.append(np.abs(np.interp(d[sel, 0], yp[o], up[o]) - d[sel, 1]).max())
axs[0].set_xscale("log"); axs[0].set_xlabel("$y^+$"); axs[0].set_ylabel("$U^+$"); axs[0].set_xlim(0.8, 8000); axs[0].legend(fontsize=7.5, loc="upper left")
axs[1].plot(rows[:, 0], rows[:, 1], "o", ms=4, mfc="none", color=INK, label="DNS")
axs[1].plot(rows[:, 0], rows[:, 2], "s", ms=3.5, color=BLUE, label="mixing length")
rr = np.logspace(3.6, 6, 80); axs[1].plot(rr, [prandtl(x) for x in rr], color=REF, lw=1.0, label="Prandtl law")
axs[1].set_xscale("log"); axs[1].set_yscale("log"); axs[1].set_xlabel("$Re_b$"); axs[1].set_ylabel("Darcy $f$"); axs[1].legend(fontsize=7.5)
fig.tight_layout(); fig.savefig(FIG / "stage3_dns.pdf"); plt.close(fig)
macros.update(sThrDnsFerrMin=f"{ef[hi].min():+.1f}", sThrDnsFerrMax=f"{ef[hi].max():+.1f}", sThrDnsFerrLow=f"{ef[~hi][0]:+.1f}",
              sThrDnsUcErrMin=f"{eu[hi].min():+.1f}", sThrDnsUcErrMax=f"{eu[hi].max():+.1f}", sThrDnsUcErrLow=f"{eu[~hi][0]:+.1f}",
              sThrDnsDUmax=f"{max(dU):.2f}", sThrDnsReMax=f"{rows[:, 0].max():,.0f}".replace(",", "{,}"))
# ---------------- rectangular ducts (laminar, uniform inlet; src/pipe/rect.*)
import math
def rect_exact(al, N=401):     # exact fully developed solution (own series evaluation), half-sides a = alpha, b = 1
    a, b = al, 1.0
    sech = lambda x: 2 * math.exp(-x) / (1 + math.exp(-2 * x))
    um = (a * a / 3) * (1 - 192 * a / (math.pi ** 5 * b) * sum(math.tanh(n * math.pi * b / (2 * a)) / n ** 5 for n in range(1, N, 2)))
    umax = 0.5 * a * a - sum(16 * a * a * (-1) ** ((n - 1) // 2) / (math.pi ** 3 * n ** 3) * sech(n * math.pi * b / (2 * a)) for n in range(1, N, 2))
    dh = 4 * a * b / (a + b); return dh * dh / (2 * um), umax / um
ALS = (1, 0.5, 0.25, 0.125); NS = (32, 64, 128); RN = {1: "One", 0.5: "Half", 0.25: "Quarter", 0.125: "Eighth"}
TAB13 = {1: (14.22708, 1.5515, 0.0324), 0.5: (15.54806, 1.3829, 0.0255), 0.25: (18.23278, 1.0759, 0.0147), 0.125: (20.58464, 0.8788, 0.00938)}
SHAH78 = {1: (1.43, 0.00029), 0.5: (1.28, 0.00021)}   # K(inf), C of Shah (1978) as reproduced in secondary sources (see report)
def rect(al, n):
    rows = list(csv.DictReader(l for l in open(R / "rect" / f"rect_a{al}_n{n}_stations.csv") if not l.startswith("#")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
def kp(d): return d["dp_half_rho_ub2"][-1] - 4 * d["dpdx_fre"][-1] * d["x_plus"][-1]
def km(d):   # integral momentum balance with the scheme's own backward-Euler wall-shear integral: equals kp discretely
    f = d["dpdx_fre"][-1]; x = np.r_[0.0, d["x_plus"]]; fw = d["fre_wall"]
    return 2 * (d["beta"][-1] - 1) + 4 * np.sum((fw - f) * np.diff(x))
lr_ = []; idmax_ = 0.0; kchg_ = []
fig, axs = plt.subplots(1, 3, figsize=(7.8, 3.5))
RAMPR = {1: "#0f4a96", 0.5: "#257de0", 0.25: "#4f97ea", 0.125: "#84b9f3"}
for al in ALS:
    d = rect(al, 128); fre, umx = rect_exact(al)
    axs[1].plot(d["x_plus"], d["u_center"], color=RAMPR[al], lw=1.3, label=f"$\\alpha^*$ = {al:g}")
    axs[1].plot([0.2, 0.4], [umx, umx], color=INK, lw=0.8, ls=":")
    if al in SHAH78:
        x = np.logspace(-4.5, np.log10(0.4), 200); K, C = SHAH78[al]
        sh = 3.44 / np.sqrt(x) + (fre + K / (4 * x) - 3.44 / np.sqrt(x)) / (1 + C / x ** 2)
        for n_, ls_ in ((64, "--"), (128, "-")):
            dd = rect(al, n_)
            axs[0].plot(dd["x_plus"], 100 * (dd["fapp_re"] / np.interp(dd["x_plus"], x, sh) - 1), color=ORANGE if al == 1 else BLUE, ls=ls_, lw=1.2,
                        label=f"$\\alpha^*$ = {al:g}, {n_}$^2$")
        m = (d["x_plus"] >= 3e-3); e = 100 * (d["fapp_re"][m] / np.interp(d["x_plus"][m], x, sh) - 1)
        macros[f"sThrRectShahMax{RN[al]}"] = f"{np.max(np.abs(e)):.1f}"
        for n_, tag in ((64, "Sixtyfour"), (128, "")):
            dd = rect(al, n_); shi = 3.44 / np.sqrt(1e-4) + (fre + K / 4e-4 - 3.44 / np.sqrt(1e-4)) / (1 + C / 1e-8)
            macros[f"sThrRectShahInlet{tag}{RN[al]}"] = f"{100*(np.interp(1e-4, dd['x_plus'], dd['fapp_re'])/shi - 1):.0f}"
    macros[f"sThrRectFre{RN[al]}"] = f"{d['dpdx_fre'][-1]:.4f}"; macros[f"sThrRectFreEx{RN[al]}"] = f"{fre:.5f}"
    f64, f128 = rect(al, 64)["dpdx_fre"][-1], d["dpdx_fre"][-1]
    re_ = 100 * abs((f128 + (f128 - f64) / 3) / fre - 1); ex_ = int(np.floor(np.log10(re_)))
    macros[f"sThrRectFreRich{RN[al]}"] = f"{re_/10**ex_:.0f}\\times10^{{{ex_}}}"
    macros[f"sThrRectUc{RN[al]}"] = f"{d['u_center'][-1]:.4f}"; macros[f"sThrRectUcEx{RN[al]}"] = f"{umx:.4f}"
    L = d["x_plus"][np.argmax(d["u_center"] >= 0.99 * d["u_center"][-1])]; macros[f"sThrRectL{RN[al]}"] = f"{L:.4f}"
    macros[f"sThrRectLMc{RN[al]}"] = f"{TAB13[al][2]:g}"; lr_.append(L / TAB13[al][2]); macros[f"sThrRectKMc{RN[al]}"] = f"{TAB13[al][1]:.4f}"
    ks = [kp(rect(al, n)) for n in NS]
    idmax_ = max(idmax_, max(abs(kp(rect(al, n)) - km(rect(al, n))) for n in NS))
    p_ = np.log2((ks[0] - ks[1]) / (ks[1] - ks[2])) if (ks[0] - ks[1]) * (ks[1] - ks[2]) > 0 else float("nan")
    kx_ = ks[2] + (ks[2] - ks[1]) / (2 ** p_ - 1) if np.isfinite(p_) and p_ > 0.5 else float("nan")
    kchg_.append(100 * abs(ks[2] / ks[1] - 1))
    macros[f"sThrRectK{RN[al]}"] = f"{ks[-1]:.3f}"; macros[f"sThrRectKex{RN[al]}"] = f"{kx_:.3f}"; macros[f"sThrRectKord{RN[al]}"] = f"{p_:.2f}"; macros[f"sThrRectKfac{RN[al]}"] = f"{1/(2**p_-1):.1f}" if np.isfinite(p_) and p_ > 0 else "--"
    macros[f"sThrRectKgrid{RN[al]}"] = " / ".join(f"{k:.4f}" for k in ks)
    axs[2].plot([al] * 3, ks, "v", color=RAMPR[al], ms=3.5, alpha=0.5, label="32$^2$, 64$^2$" if al == 1 else None)
    axs[2].plot([al], [ks[-1]], "v", color=BLUE, ms=5, label="marching, 128$^2$" if al == 1 else None)
    if al in SHAH78: macros[f"sThrRectShahK{RN[al]}"] = f"{100*(kx_/SHAH78[al][0]-1):+.1f}"; macros[f"sThrRectShahKfine{RN[al]}"] = f"{100*(ks[-1]/SHAH78[al][0]-1):+.1f}"
    if np.isfinite(kx_): axs[2].plot([al], [kx_], "D", color=BLUE, ms=4, mfc="none", label="Richardson" if al == 1 else None)
    axs[2].plot([al], [TAB13[al][1]], "s", color=REF, ms=4, label="McComas (Shah & London 1971)" if al == 1 else None)
    if al in SHAH78: axs[2].plot([al], [SHAH78[al][0]], "o", color=ORANGE, ms=4, label="Shah (1978)" if al == 1 else None)
macros.update(sThrRectLratioMin=f"{min(lr_):.1f}", sThrRectLratioMax=f"{max(lr_):.0f}")
ex_ = int(np.floor(np.log10(idmax_))); macros["sThrRectIdMax"] = f"{idmax_/10**ex_:.0f}\\times10^{{{ex_}}}"
macros["sThrRectKchgMax"] = f"{max(kchg_):.1f}" 
axs[0].set_xscale("log"); axs[0].set_xlabel("$x^+=x/(D_hRe)$"); axs[0].set_ylabel(r"$f_{app}Re$ vs Shah (1978) [%]"); axs[0].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2, columnspacing=0.8, handlelength=1.5)
axs[0].set_xlim(1e-4, 0.4); axs[0].set_ylim(-4, 8); axs[0].axhline(0, color=REF, lw=0.8)
axs[1].set_xscale("log"); axs[1].set_xlim(1e-4, 0.4); axs[1].set_xlabel("$x^+$"); axs[1].set_ylabel("centreline $u/U_b$"); axs[1].legend(fontsize=7)
axs[2].set_xlabel(r"aspect ratio $\alpha^*$"); axs[2].set_ylabel(r"$K(\infty)$"); axs[2].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.45, -0.3))
fig.tight_layout(); fig.savefig(FIG / "stage3_rect.pdf"); plt.close(fig)
vr = (R / "rect_verification.txt").read_text() if (R / "rect_verification.txt").exists() else ""
macros["sThrRectNchecks"] = str(vr.count("PASS "))
# verification summary
v = (R / "verification.txt").read_text()
macros["sThrNchecks"] = str(v.count("PASS "))
m = re.search(r"annulus profile, max \|u - u_exact\|: (\S+)", v); macros["sThrAnnErr"] = f"{float(m.group(1)):.0e}".replace("e-0", r"\times10^{-") + "}"
(root / "report_final" / "stage3_values.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(macros.items())))
print("\n".join(f"{k}={v}" for k, v in sorted(macros.items())))
