#!/usr/bin/env python3
"""Stage 4 figures and key values (reads results/stage4/, cases/sco2/)."""
import csv, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
root = Path(__file__).resolve().parents[1]
R = root / "results" / "stage4"; FIG = root / "report_final" / "figures"; FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, GRID, REF = "#333333", "#d9d9d9", "#999999"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#888888", "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "lines.linewidth": 1.6, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
def load(p):
    rows = list(csv.DictReader(l for l in open(p) if not l.startswith("#")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
tab = load(root / "cases/sco2/co2_8MPa.csv")
ipk = int(np.argmax(tab["cp"])); Tpc = tab["T"][ipk]
prop = lambda key, T: np.interp(T, tab["T"], tab[key])
macros = {"sFourTpc": f"{Tpc:.2f}", "sFourTpcC": f"{Tpc-273.15:.2f}", "sFourCpPeak": f"{tab['cp'][ipk]/1e3:.2f}"}
# ---------------- properties
fig, ax = plt.subplots(figsize=(5.6, 3.0))
sel = (tab["T"] > 288) & (tab["T"] < 335)
ref = lambda k: prop(k, 288.15)
for key, color, label in (("cp", BLUE, "$c_p$"), ("rho", ORANGE, r"$\rho$"), ("mu", AQUA, r"$\mu$"), ("k", INK, "$k$")):
    ax.plot(tab["T"][sel] - 273.15, tab[key][sel] / ref(key), color=color, label=label, lw=1.4 if key != "k" else 1.0)
ax.set_yscale("log"); ax.set_xlabel("T [°C]"); ax.set_ylabel("property / value at 15 °C (inlet)")
ax.axvline(Tpc - 273.15, color=REF, ls=":", lw=1); ax.text(Tpc - 273.15 + 1.2, 3.0, f"$T_{{pc}}$ = {Tpc-273.15:.1f} °C", fontsize=7, color="#666666")
ax.legend(fontsize=7.5, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(); fig.savefig(FIG / "stage4_properties.pdf"); plt.close(fig)
for key in ("rho", "mu", "k", "cp"):
    macros[f"sFourRatio{key.capitalize()}"] = f"{prop(key, 318.15)/ref(key):.2f}"    # 45 C over 15 C
# ---------------- Jackson (2002) forced-convection correlation, solved for T_w at our bulk temperature
def jackson_tw(Tb, q, G, D):
    mub, kb, cpb, rhob = prop("mu", Tb), prop("k", Tb), prop("cp", Tb), prop("rho", Tb)
    hb = np.interp(Tb, tab["T"], tab["h"]); Re, Pr = G * D / mub, mub * cpb / kb
    def resid(Tw):
        hw = np.interp(Tw, tab["T"], tab["h"]); cpbar = (hw - hb) / (Tw - Tb)
        if Tb < Tw < Tpc or 1.2 * Tpc < Tb < Tw: n = 0.4
        elif Tb < Tpc < Tw: n = 0.4 + 0.2 * (Tw / Tpc - 1)
        else: n = 0.4 + 0.2 * (Tw / Tpc - 1) * (1 - 5 * (Tb / Tpc - 1))
        nu = 0.0183 * Re**0.82 * Pr**0.5 * (prop("rho", Tw) / rhob)**0.3 * (cpbar / cpb)**n
        return nu * kb / D * (Tw - Tb) - q
    lo, hi = Tb + 1e-3, 399.0
    for _ in range(80):
        m = 0.5 * (lo + hi)
        (lo, hi) = (m, hi) if resid(m) < 0 else (lo, m)
    return 0.5 * (lo + hi)
# ---------------- wall temperature against Kim et al. (2005)
kim = load(root / "cases/sco2/kim2005_wall_temperature.csv")
fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.9), sharey=True)
QN = {20: "Twenty", 23: "TwentyThree", 30: "Thirty"}
for ax, q in zip(axs, (20, 23, 30)):
    d = kim["q_kw_m2"] == q
    ax.plot(kim["z_over_d"][d], kim["T_wall_c"][d], "o", color=INK, ms=3.5, mfc="none", label="Kim et al. (2005), digitized")
    for tag, color, ls, label in (("forced", ORANGE, "--", "marching, no gravity"), ("upward", BLUE, "-", "marching, upward flow")):
        s = load(R / f"kim_q{q}_{tag}_stations.csv"); z = s["x_over_d"] - 40; h = z > 0
        ax.plot(z[h], s["T_wall"][h] - 273.15, color=color, ls=ls, label=label)
        e = np.interp(kim["z_over_d"][d], z[h], s["T_wall"][h] - 273.15) - kim["T_wall_c"][d]
        macros[f"sFourErr{QN[q]}{tag.capitalize()}"] = f"{np.mean(e):+.1f}"
        macros[f"sFourMaxErr{QN[q]}{tag.capitalize()}"] = f"{np.max(np.abs(e)):.1f}"
        if tag == "upward":
            zj = np.linspace(2, 155, 40)
            tj = [jackson_tw(np.interp(zz, z, s["T_bulk"]), q * 1e3, 314, 0.0078) - 273.15 for zz in zj]
            ax.plot(zj, tj, color=AQUA, ls=":", lw=1.8, label="Jackson (2002) correlation")
            ej = np.interp(kim["z_over_d"][d], zj, tj) - kim["T_wall_c"][d]
            macros[f"sFourErr{QN[q]}Jackson"] = f"{np.mean(ej):+.1f}"
            macros[f"sFourTbEnd{QN[q]}"] = f"{np.interp(155, z, s['T_bulk']) - 273.15:.1f}"
    macros[f"sFourDataMax{QN[q]}"] = f"{kim['T_wall_c'][d].max():.1f}"
    ax.axhline(Tpc - 273.15, color=REF, ls=":", lw=0.8)
    ax.set_title(f"$q_w$ = {q} kW/m²", fontsize=9); ax.set_xlabel("z/D (heated)"); ax.set_xlim(0, 160)
axs[0].set_ylabel("wall temperature [°C]"); axs[0].set_ylim(20, 65)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, fontsize=7, bbox_to_anchor=(0.5, -0.08))
fig.tight_layout(); fig.savefig(FIG / "stage4_wall_temperature.pdf"); plt.close(fig)
# ---------------- mechanism: velocity and eddy-viscosity profiles at z/D ~ 100, q = 30 kW/m2
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.6))
for tag, color, ls, label in (("forced", ORANGE, "--", "no gravity"), ("upward", BLUE, "-", "upward flow")):
    p = load(R / f"kim_q30_{tag}_profiles.csv"); xs = sorted(set(p["x_m"])); x = min(xs, key=lambda v: abs(v - 1.092))
    m = p["x_m"] == x; r = p["r_m"][m] / 0.0039
    axs[0].plot(p["u"][m] / (314 / prop("rho", 288.15)), r, color=color, ls=ls, label=label)
    axs[1].plot(p["mu_t"][m] / prop("mu", 288.15), r, color=color, ls=ls, label=label)
axs[0].set_xlabel(r"$u/U_{in}$"); axs[0].set_ylabel("r/R"); axs[1].set_xlabel(r"$\mu_t/\mu_{in}$")
axs[0].legend(fontsize=7, loc="lower left")
fig.tight_layout(); fig.savefig(FIG / "stage4_profiles.pdf"); plt.close(fig)
# ---------------- constant-property Nusselt number against DNS (constant wall heat flux)
dn = load(R / "dns_nusselt.csv")
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.6, 2.8))
RAMP = ["#c6dcf7", "#84b9f3", "#4f97ea", "#257de0", "#1763b8", "#0f4a96", "#0a3470"]
res_ = sorted(set(np.round(dn["re_b"], -2)))
for k, re_ in enumerate(res_):
    m = np.abs(dn["re_b"] - re_) < 100; o = np.argsort(dn["pr"][m])
    ax.plot(dn["pr"][m][o], 100 * (dn["nu_model"][m][o] / dn["nu_dns"][m][o] - 1), "o-", ms=4, lw=1.0,
            color=RAMP[min(len(RAMP) - 1, 1 + k)], label=f"$Re_b$ = {re_:,.0f}")
ax.axhline(0, color=REF, lw=0.8); ax.set_xscale("log"); ax.set_xlabel("Pr"); ax.set_ylabel(r"$Nu$ error against DNS [%]")
ax.legend(fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.24)); ax.set_title("mixing length, $Pr_t$ = 0.9", fontsize=9)
m = np.abs(dn["re_b"] - 44000) < 100; o = np.argsort(dn["pr"][m])
for c, color, ls, label in (("nu_model", REF, "-", "mixing length"), ("nu_ml_is", REF, "--", "mixing length, I-S $Pr_t$"),
                            ("nu_mk", "#0f4a96", "-", "MK"), ("nu_mk_is", "#0f4a96", "--", "MK, I-S $Pr_t$"), ("nu_sst", ORANGE, "-", "SST")):
    ax2.plot(dn["pr"][m][o], 100 * (dn[c][m][o] / dn["nu_dns"][m][o] - 1), "o", ls=ls, ms=3.5, lw=1.1, color=color, label=label)
ax2.axhline(0, color=REF, lw=0.8); ax2.set_xscale("log"); ax2.set_xlabel("Pr"); ax2.set_title("$Re_b$ = 44,000, all closures", fontsize=9)
ax2.legend(fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.24))
fig.tight_layout(); fig.savefig(FIG / "stage4_dns_nusselt.pdf"); plt.close(fig)
GR = {"Sixteenth": (dn["re_b"] > 1e4) & (dn["pr"] < 0.07), "Eighth": (dn["re_b"] > 1e4) & (np.abs(dn["pr"] - 0.125) < 1e-3),
      "Mid": (dn["re_b"] > 1e4) & (dn["pr"] >= 0.25), "LowRe": dn["re_b"] < 1e4}
for c, C in (("nu_model", "Ml"), ("nu_ml_is", "MlIs"), ("nu_mk", "Mk"), ("nu_mk_is", "MkIs"), ("nu_sst", "Sst")):
    e_ = 100 * (dn[c] / dn["nu_dns"] - 1)
    for g, mm in GR.items():
        macros[f"sFourNu{C}{g}Min"] = f"{e_[mm].min():+.1f}"; macros[f"sFourNu{C}{g}Max"] = f"{e_[mm].max():+.1f}"
e = 100 * (dn["nu_model"] / dn["nu_dns"] - 1); eg = 100 * (dn["nu_gnielinski"] / dn["nu_dns"] - 1)
main = (dn["re_b"] > 1e4) & (dn["pr"] >= 0.5); low = (dn["re_b"] > 1e4) & (dn["pr"] <= 0.125); r53 = dn["re_b"] < 1e4
macros.update(sFourDnsN=str(len(e)), sFourDnsMainMax=f"{np.abs(e[main]).max():.1f}", sFourDnsMainGn=f"{np.abs(eg[main]).max():.1f}",
              sFourDnsLowMin=f"{e[low].min():+.0f}", sFourDnsLowMax=f"{e[low].max():+.0f}",
              sFourDnsLowRe=f"{e[r53].min():+.0f}", sFourDnsLowReMax=f"{e[r53].max():+.0f}")
# ================= supercritical CO2 physics =================
iso = load(root / "cases/sco2/co2_isobars.csv"); pcl = load(root / "cases/sco2/co2_pseudocritical.csv"); sat = load(root / "cases/sco2/co2_saturation.csv")
crit = re.search(r"T_crit=(\S+) K, p_crit=(\S+) MPa, rho_crit=(\S+) kg", open(root / "cases/sco2/co2_saturation.csv").read())
Tc, Pc, rhoc = (float(crit.group(i)) for i in (1, 2, 3))
macros.update(sFourTcrit=f"{Tc:.2f}", sFourTcritC=f"{Tc-273.15:.2f}", sFourPcrit=f"{Pc:.3f}", sFourRhocrit=f"{rhoc:.0f}")
fig, axs = plt.subplots(1, 3, figsize=(7.8, 2.7))
ax = axs[0]
ax.plot(sat["T"] - 273.15, sat["p_mpa"], color=INK, lw=1.4, label="saturation (liquid-vapour)")
ax.plot(pcl["T_pc"] - 273.15, pcl["p_mpa"], color=BLUE, ls="--", lw=1.4, label="pseudocritical line")
ax.plot(Tc - 273.15, Pc, "o", color=INK, ms=5); ax.text(Tc - 273.15 + 1.5, Pc - 0.75, "critical point", fontsize=6.5, ha="left")
ax.plot([15, 60], [8, 8], color=ORANGE, lw=2.2, label="Kim et al., 15 to 60 °C at 8 MPa")
ax.set_xlim(0, 60); ax.set_ylim(3, 12); ax.set_xlabel("T [°C]"); ax.set_ylabel("p [MPa]"); ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.45, -0.3))
ax.text(20, 4.0, "vapour", fontsize=7, color="#666666"); ax.text(8, 6.6, "liquid", fontsize=7, color="#666666")
ax = axs[1]
for pp, col in zip((7.5, 8.0, 9.0, 10.0, 12.0), RAMP[1:6]):
    m = iso["p_mpa"] == pp
    ax.plot(iso["T"][m] - 273.15, iso["cp"][m] / 1e3, color=col, label=f"{pp:g} MPa")
ax.set_yscale("log"); ax.set_xlim(15, 70); ax.set_xlabel("T [°C]"); ax.set_ylabel(r"$c_p$ [kJ/(kg K)]"); ax.legend(fontsize=7)
ax = axs[2]
m = iso["p_mpa"] == 8.0
ax.plot(iso["T"][m] - 273.15, iso["Z"][m], color=BLUE, label="compressibility $Z=p/\\rho RT$")
ax2_vals = iso["beta"][m] * iso["T"][m]
ax.plot(iso["T"][m] - 273.15, ax2_vals / 10, color=ORANGE, ls="--", label=r"$\beta T/10$ (ideal gas: 0.1)")
ax.set_xlim(15, 70); ax.set_ylim(0, 1.1); ax.set_xlabel("T [°C], 8 MPa"); ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.3))
fig.tight_layout(); fig.savefig(FIG / "stage4_thermo.pdf"); plt.close(fig)
def at(pp, key, T):
    m = iso["p_mpa"] == pp; return np.interp(T, iso["T"][m], iso[key][m])
for pp, tag in ((7.5, "SevenFive"), (8.0, "Eight"), (10.0, "Ten"), (12.0, "Twelve")):
    macros[f"sFourCpMax{tag}"] = f"{np.interp(pp, pcl['p_mpa'], pcl['cp_max'])/1e3:.1f}"
    macros[f"sFourTpc{tag}"] = f"{np.interp(pp, pcl['p_mpa'], pcl['T_pc'])-273.15:.1f}"
m8 = iso["p_mpa"] == 8.0
macros.update(sFourZin=f"{at(8.0, 'Z', 288.15):.2f}", sFourZpc=f"{at(8.0, 'Z', Tpc):.2f}", sFourZhot=f"{at(8.0, 'Z', 333.15):.2f}",
              sFourBetaMax=f"{(iso['beta'][m8]*iso['T'][m8]).max():.0f}", sFourWmin=f"{iso['w'][m8].min():.0f}",
              sFourRhoIn=f"{at(8.0, 'rho', 288.15):.0f}", sFourRhoPcPlus=f"{at(8.0, 'rho', Tpc + 2):.0f}", sFourRhoPcMinus=f"{at(8.0, 'rho', Tpc - 2):.0f}")
hT = lambda T: at(8.0, "h", T)
macros["sFourPbFrac"] = f"{100*(hT(Tpc + 2) - hT(Tpc - 2))/(hT(318.15) - hT(288.15)):.0f}"
macros["sFourDhTotal"] = f"{(hT(318.15) - hT(288.15))/1e3:.0f}"
# ---------------- dimensionless parameters along the heated tube (bulk properties; beta from the property table)
Tt, rt = tab["T"], tab["rho"]; beta_t = -np.gradient(rt, Tt) / rt
D, G, g = 0.0078, 314.0, 9.81
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.7))
for q, col in zip((20, 23, 30), (RAMP[2], RAMP[4], RAMP[6] if len(RAMP) > 6 else INK)):
    s = load(R / f"kim_q{q}_upward_stations.csv"); z = s["x_over_d"] - 40; h_ = z > 0.5
    Tb = s["T_bulk"][h_]; rb, mub, kb, cpb = (np.interp(Tb, Tt, tab[k]) for k in ("rho", "mu", "k", "cp")); bb = np.interp(Tb, Tt, beta_t)
    Reb, Prb, nub = G * D / mub, mub * cpb / kb, mub / rb
    Bo = g * bb * q * 1e3 * D**4 / (kb * nub**2 * Reb**3.425 * Prb**0.8)
    Vb = G / rb; Kv = nub / Vb**2 * np.gradient(Vb, s["x_m"][h_])
    Kv4 = 4 * (q * 1e3 * bb / (G * cpb)) / Reb
    macros[f"sFourKvCheck{QN[q]}"] = f"{100*np.max(np.abs(Kv[2:-2]/Kv4[2:-2]-1)):.1f}"
    axs[0].plot(z[h_], Bo, color=col, label=f"{q} kW/m²"); axs[1].plot(z[h_], Kv, color=col, label=f"{q} kW/m²")
    macros[f"sFourBoMax{QN[q]}"] = f"{Bo.max()*1e7:.0f}"; macros[f"sFourKvMax{QN[q]}"] = f"{Kv.max()*1e7:.1f}"
    macros[f"sFourBoIn{QN[q]}"] = f"{Bo[0]*1e7:.1f}"
axs[0].axhline(6e-7, color=REF, ls=":", lw=1); axs[0].axhline(8e-7, color=REF, ls="--", lw=1)
axs[0].text(152, 6.3e-7, "5% effect", fontsize=6, ha="right", va="bottom", color="#666666"); axs[0].text(152, 8.5e-7, "deterioration (upflow)", fontsize=6, ha="right", va="bottom", color="#666666")
axs[1].axhline(2e-6, color=REF, ls="--", lw=1); axs[1].text(152, 2.05e-6, "laminarization, $K_v\\approx2\\times10^{-6}$", fontsize=6, ha="right", va="bottom", color="#666666")
axs[0].set_yscale("log"); axs[1].set_yscale("log")
axs[0].set_ylabel(r"buoyancy parameter $Bo^*$"); axs[1].set_ylabel(r"acceleration parameter $K_v$")
for ax in axs: ax.set_xlabel("z/D (heated)"); ax.set_xlim(0, 155)
axs[0].legend(fontsize=7.5, loc="center", bbox_to_anchor=(0.5, 0.55), ncol=3, columnspacing=0.9, handlelength=1.5)
fig.tight_layout(); fig.savefig(FIG / "stage4_parameters.pdf"); plt.close(fig)
# ---------------- heat-transfer coefficient: measured wall temperature with the energy-balance bulk temperature
fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.8), sharey=True)
for ax, q in zip(axs, (20, 23, 30)):
    d = kim["q_kw_m2"] == q; s = load(R / f"kim_q{q}_upward_stations.csv"); sf = load(R / f"kim_q{q}_forced_stations.csv")
    z = s["x_over_d"] - 40; h_ = z > 0.5
    Tb_k = np.interp(kim["z_over_d"][d], z[h_], s["T_bulk"][h_]) - 273.15
    hexp = q / (kim["T_wall_c"][d] - Tb_k)
    Tb = s["T_bulk"][h_]; mub, kb, cpb = (np.interp(Tb, Tt, tab[k]) for k in ("mu", "k", "cp"))
    hdb = 0.023 * (G * D / mub)**0.8 * (mub * cpb / kb)**0.4 * kb / D / 1e3
    ax.plot(z[h_], hdb, color=REF, lw=1.0, label="Dittus-Boelter, bulk properties")
    ax.plot(z[h_], q / (s["T_wall"][h_] - s["T_bulk"][h_]), color=BLUE, label="marching, upward flow")
    zf = sf["x_over_d"] - 40; hf = zf > 0.5
    ax.plot(zf[hf], q / (sf["T_wall"][hf] - sf["T_bulk"][hf]), color=ORANGE, ls="--", label="marching, no gravity")
    ax.plot(kim["z_over_d"][d], hexp, "o", color=INK, ms=3.5, mfc="none", label="Kim et al., with energy-balance $T_b$")
    ax.set_title(f"$q_w$ = {q} kW/m²", fontsize=9); ax.set_xlabel("z/D (heated)"); ax.set_xlim(0, 160)
    macros[f"sFourHexpMin{QN[q]}"] = f"{hexp.min():.2f}"; macros[f"sFourHexpMax{QN[q]}"] = f"{hexp.max():.2f}"
    macros[f"sFourHdbEnd{QN[q]}"] = f"{np.interp(150, z[h_], hdb):.2f}"
    macros[f"sFourHexpMinZ{QN[q]}"] = f"{kim['z_over_d'][d][np.argmin(hexp)]:.0f}"
axs[0].set_ylabel(r"$h=q_w/(T_w-T_b)$ [kW/(m$^2$K)]"); axs[0].set_ylim(0, 6)
h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=4, fontsize=7.5, bbox_to_anchor=(0.5, -0.08))
fig.tight_layout(); fig.savefig(FIG / "stage4_htc.pdf"); plt.close(fig)
# ---------------- shear-stress redistribution (q = 30 kW/m2, z/D = 30 and 100)
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.6), sharey=True)
for ax, xs, zl in zip(axs, (0.546, 1.092), (30, 100)):
    for tag, col, ls, lab in (("forced", ORANGE, "--", "no gravity"), ("upward", BLUE, "-", "upward flow")):
        p_ = load(R / f"kim_q30_{tag}_profiles.csv"); x = min(set(p_["x_m"]), key=lambda v: abs(v - xs)); m = p_["x_m"] == x
        r = p_["r_m"][m]; u = p_["u"][m]; mu = np.interp(p_["T"][m], Tt, tab["mu"]) + p_["mu_t"][m]
        tau = -mu * np.gradient(u, r); tw = tau[-1] if abs(tau[-1]) > 0 else tau[-2]
        ax.plot(tau / tw, 1 - r / r[-1], color=col, ls=ls, label=lab)
        if tag == "upward":
            rho_ = p_["rho"][m]; cum = np.concatenate([[0], np.cumsum(0.5 * (rho_[1:] * r[1:] + rho_[:-1] * r[:-1]) * np.diff(r))])
            rbar = np.where(r > 0, 2 * cum / np.maximum(r, 1e-30)**2, rho_[0])
            S_pred = r / r[-1] - r * g * (rbar - rbar[-1]) / (2 * tw)
            ax.plot(S_pred, 1 - r / r[-1], color=INK, ls=":", lw=1.2, label="integral momentum balance (derived)")
            inner = (1 - r / r[-1]) > 2e-3
            macros[f"sFourShearRelErr{'Thirty' if zl == 30 else 'Hundred'}"] = f"{np.max(np.abs(S_pred - tau / tw)[inner]):.2f}"
            macros[f"sFourDrhoRev{'Thirty' if zl == 30 else 'Hundred'}"] = f"{2 * tw / (g * r[-1]):.0f}"
        yR = 1 - r / r[-1]; o = np.argsort(yR); key = f"{'Up' if tag == 'upward' else 'Fo'}{'Thirty' if zl == 30 else 'Hundred'}"
        macros[f"sFourTauOneCent{key}"] = f"{np.interp(0.01, yR[o], (tau / tw)[o]):.2f}"
        macros[f"sFourTauThreeCent{key}"] = f"{np.interp(0.03, yR[o], (tau / tw)[o]):.2f}"
        macros[f"sFourTauWall{key}"] = f"{tw:.3f}"
        macros[f"sFourTauAbsThreeCent{key}"] = f"{np.interp(0.03, yR[o], tau[o]):.2f}"
        neg = np.nonzero((tau / tw)[o] < 0)[0]
        macros[f"sFourTauZero{key}"] = f"{yR[o][neg[0]]:.2f}" if len(neg) else "none"
        if zl == 30:   # wall unit at this station, for y+ of the quoted points
            macros[f"sFourYplusThreeCent{key}"] = f"{0.03 * r[-1] * np.sqrt(tw * p_['rho'][m][-1]) / np.interp(p_['T'][m][-1], Tt, tab['mu']):.0f}"
    ax.set_title(f"$q_w$ = 30 kW/m², z/D = {zl}", fontsize=8.5); ax.set_xlabel(r"$\tau/\tau_w$"); ax.axvline(0, color=REF, lw=0.8)
axs[0].set_ylabel("y/R (from the wall)"); axs[0].set_yscale("log"); axs[0].set_ylim(1e-3, 1); axs[0].legend(fontsize=7.5)
fig.tight_layout(); fig.savefig(FIG / "stage4_shear.pdf"); plt.close(fig)
# ---------------- pressure-drop breakdown (whole tube, unheated entry included)
lines = []; dpraw = []
for q in (20, 30):
    for tag in ("forced", "upward"):
        s = load(R / f"kim_q{q}_{tag}_stations.csv"); rb = np.interp(s["T_bulk"], Tt, tab["rho"])
        dpf = np.trapezoid(4 * s["tau_wall"] / D, s["x_m"]); dpa = G**2 * (1 / rb[-1] - 1 / rb[0])
        dpg = (g if tag == "upward" else 0) * np.trapezoid(rb, s["x_m"]); tot = s["pressure_drop_pa"][-1]
        dpraw.append((tot, dpf, dpa, dpg))
        lines.append(f"{q} & {'upward' if tag == 'upward' else 'no gravity'} & {tot/1e3:.3f} & {dpf/1e3:.3f} & {dpa/1e3:.3f} & {dpg/1e3:.3f} & {(tot-dpf-dpa-dpg)/1e3:+.3f}\\\\")
(root / "report_final" / "stage4_dp_table.tex").write_text("\n".join(lines) + "\\bottomrule\n")
_ng = [d for i, d in enumerate(dpraw) if i % 2 == 0]   # no-gravity rows (q = 20, 30)
macros["sFourDpAccNoGLo"] = f"{100*min(d[2]/d[0] for d in _ng):.0f}"; macros["sFourDpAccNoGHi"] = f"{100*max(d[2]/d[0] for d in _ng):.0f}"
macros["sFourDpResidMax"] = f"{100*max(abs(d[0]-d[1]-d[2]-d[3])/d[0] for d in dpraw):.1f}"
# derived buoyancy scaling: buffer-layer shear deficit ~ C Gr_q/(Re^3.425 Pr^0.4), C = y_b+/(0.023 (0.316/8)^1.5), y_b+ = 30
Cs = 30 / (0.023 * (0.316 / 8) ** 1.5); ratios = []
for q in (20, 23, 30):
    s_ = load(R / f"kim_q{q}_upward_stations.csv"); p_ = load(R / f"kim_q{q}_upward_profiles.csv")
    for xs in (0.546, 1.092):
        Tb = np.interp(xs, s_["x_m"], s_["T_bulk"]); rb, mub, kb, cpb = (np.interp(Tb, Tt, tab[k]) for k in ("rho", "mu", "k", "cp"))
        bb = np.interp(Tb, Tt, beta_t); Reb, Prb, nub = G * D / mub, mub * cpb / kb, mub / rb
        est = Cs * g * bb * q * 1e3 * D**4 / (kb * nub**2) / (Reb**3.425 * Prb**0.4)
        x = min(set(p_["x_m"]), key=lambda v: abs(v - xs)); m = p_["x_m"] == x; r = p_["r_m"][m]
        S = -(np.interp(p_["T"][m], Tt, tab["mu"]) + p_["mu_t"][m]) * np.gradient(p_["u"][m], r); Sw = S[-1]
        yp = (r[-1] - r) * np.sqrt(Sw * p_["rho"][m][-1]) / np.interp(p_["T"][m][-1], Tt, tab["mu"]); o = np.argsort(yp)
        rr = r[-1] - np.interp(30, yp[o], (r[-1] - r)[o])
        ratios.append(est / (rr / r[-1] - np.interp(rr, r, S) / Sw))
macros.update(sFourScaleC=f"{Cs:.2g}".replace("e+05", r"\times10^{5}"), sFourScaleRatioMin=f"{min(ratios):.1f}", sFourScaleRatioMax=f"{max(ratios):.1f}")
prod, twraw = [], {}
for q in (20, 30):
    for xs, zl in ((0.546, "Thirty"), (1.092, "Hundred")):
        P_ = {}
        for tag in ("forced", "upward"):
            p_ = load(R / f"kim_q{q}_{tag}_profiles.csv"); x = min(set(p_["x_m"]), key=lambda v: abs(v - xs)); m = p_["x_m"] == x
            r = p_["r_m"][m]; dudr = np.gradient(p_["u"][m], r); mu = np.interp(p_["T"][m], Tt, tab["mu"])
            Sw = -(mu[-1] + p_["mu_t"][m][-1]) * dudr[-1]; twraw[(q, zl, tag)] = Sw
            yp = (r[-1] - r) * np.sqrt(Sw * p_["rho"][m][-1]) / mu[-1]; o = np.argsort(yp)
            P_[tag] = np.interp([5, 15, 30], yp[o], (p_["mu_t"][m] * dudr**2)[o])
        prod.extend(P_["upward"] / P_["forced"])
macros.update(sFourProdMin=f"{min(prod):.1f}", sFourProdMax=f"{max(prod):.1f}")
for zl in ("Thirty", "Hundred"):
    macros[f"sFourTauWallRise{zl}"] = f"{100*(twraw[(30, zl, 'upward')]/twraw[(30, zl, 'forced')]-1):.0f}"
sens = {r["quantity"]: float(r["value"]) for r in csv.DictReader(l for l in open(root / "cases/sco2/co2_pressure_sensitivity.csv") if not l.startswith("#"))}
macros.update(sFourSensRhoT=f"{100*sens['max_drho_rel_fixed_T']:.1f}", sFourSensCpT=f"{100*sens['max_dcp_rel_fixed_T']:.1f}",
              sFourSensTpc=f"{sens['Tpc_shift_K']:.2f}", sFourSensRhoH=f"{100*sens['max_drho_rel_fixed_h']:.2f}", sFourSensTH=f"{sens['max_dT_fixed_h_K']:.2f}",
              sFourSensCpH=f"{100*sens['max_dcp_rel_fixed_h']:.1f}", sFourSensKH=f"{100*sens['max_dk_rel_fixed_h']:.1f}", sFourSensMuH=f"{100*sens['max_dmu_rel_fixed_h']:.1f}")
vt = (R / "verification.txt").read_text()
conv = [float(x) for x in re.findall(r"DNS-comparison Nu.*rel error (\S+),", vt)]
macros["sFourDnsConv"] = f"{100*max(conv):.2f}" if conv else "--"
mach = 0.0
for q in (20, 23, 30):
    for tag in ("forced", "upward"):
        p_ = load(R / f"kim_q{q}_{tag}_profiles.csv")
        mach = max(mach, np.max(p_["u"] / np.interp(p_["T"], iso["T"][m8], iso["w"][m8])))
macros["sFourMachMax"] = f"{mach:.4f}"
dp = [l.split("&") for l in lines]
macros["sFourDpGravShare"] = f"{100*float(dp[1][5])/float(dp[1][2]):.0f}"
macros["sFourDpFricRise"] = f"{100*(dpraw[1][1]/dpraw[0][1]-1):.0f}"      # unrounded friction parts, 20 kW/m2
macros["sFourDpFricRiseThirty"] = f"{100*(dpraw[3][1]/dpraw[2][1]-1):.0f}"  # 30 kW/m2
# ---------------- turbulence transport models (MK, SST, SA) on the Kim cases
DARK = "#0f4a96"
def kimrun(tag, q, d="upward"):
    s_ = load(R / (f"kim_q{q}_{d}_stations.csv" if tag == "ml" else f"kim_{tag}_q{q}_{d}_stations.csv")); z = s_["x_over_d"] - 40; h = z > 0
    return z[h], s_["T_wall"][h] - 273.15
fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.9), sharey=True)
for ax, q in zip(axs, (20, 23, 30)):
    d = kim["q_kw_m2"] == q
    ax.plot(kim["z_over_d"][d], kim["T_wall_c"][d], "o", color=INK, ms=3.5, mfc="none", label="Kim et al. (2005), digitized")
    for tag, dd, color, ls, label in (("ml", "upward", REF, "-", "mixing length"), ("mkrho", "upward", DARK, "-", r"MK-$\rho$"),
                                      ("sst", "upward", ORANGE, "-", "SST"), ("sarho", "upward", AQUA, "-", r"SA-$\rho$")):
        z, T = kimrun(tag, q, dd); ax.plot(z, T, color=color, ls=ls, lw=1.3, label=label)
    ax.axhline(Tpc - 273.15, color=REF, ls=":", lw=0.8)
    ax.set_title(f"$q_w$ = {q} kW/m²", fontsize=9); ax.set_xlabel("z/D (heated)"); ax.set_xlim(0, 160)
axs[0].set_ylabel("wall temperature [°C]"); axs[0].set_ylim(20, 85)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=5, fontsize=7, bbox_to_anchor=(0.5, -0.08))
fig.tight_layout(); fig.savefig(FIG / "stage4_transport.pdf"); plt.close(fig)
# near-wall turbulence energy, q = 30 kW/m2, upward against no gravity
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
kr = {}
for ax, tag, title in zip(axs, ("mkrho", "sst"), (r"MK-$\rho$", "SST")):
    for xs, zl, color in ((0.546, 30, DARK), (0.702, 50, BLUE), (1.092, 100, AQUA)):
        for dd, ls in (("forced", "--"), ("upward", "-")):
            p_ = load(R / f"kim_{tag}_q30_{dd}_profiles.csv"); x = min(set(p_["x_m"]), key=lambda v: abs(v - xs)); m = p_["x_m"] == x
            y = (p_["r_m"][m][-1] - p_["r_m"][m]) / p_["r_m"][m][-1]
            ax.plot(y[:-1], p_["k"][m][:-1], color=color, ls=ls, lw=1.2, label=f"z/D = {zl}, " + ("upward" if dd == "upward" else "no gravity"))
            kr[(tag, zl, dd)] = np.interp(0.02, y[::-1], p_["k"][m][::-1])
    ax.set_xscale("log"); ax.set_xlim(1e-3, 1); ax.set_title(title + r", $q_w$ = 30 kW/m²", fontsize=9); ax.set_xlabel("y/R (from the wall)")
axs[0].set_ylabel(r"$k$ [m²/s²]")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, -0.12))
fig.tight_layout(); fig.savefig(FIG / "stage4_transport_k.pdf"); plt.close(fig)
for zl in (30, 50, 100):
    macros[f"sFourKratioMk{ {30: 'Thirty', 50: 'Fifty', 100: 'Hundred'}[zl] }"] = f"{100*kr[('mkrho', zl, 'upward')]/kr[('mkrho', zl, 'forced')]:.0f}"
    macros[f"sFourKratioSst{ {30: 'Thirty', 50: 'Fifty', 100: 'Hundred'}[zl] }"] = f"{100*kr[('sst', zl, 'upward')]/kr[('sst', zl, 'forced')]:.0f}"
# sensitivity table: RMS error against the data and the deterioration peak at 30 kW/m2 (maximum for z/D < 100)
VAR = [("ml", "upward", "Mixing length"), ("mk", "upward", "MK"), ("mkrho", "upward", r"MK-$\rho$"), ("sst", "upward", "SST"),
       ("sstrho", "upward", r"SST-$\rho$"), ("sa", "upward", "SA"), ("sarho", "upward", r"SA-$\rho$"), ("sarho-prt1", "upward", r"SA-$\rho$, $Pr_t = 1$"), ("mkrho-gk", "upward", r"MK-$\rho$ with $G_k$"), ("sst-gk", "upward", r"SST with $G_k$"),
       ("mkrho-prt1", "upward", r"MK-$\rho$, $Pr_t = 1$"),
       ("mkrho-kays", "upward", r"MK-$\rho$, Kays $Pr_t$ (air constants)"), ("mkrho-kc", "upward", r"MK-$\rho$, Kays--Crawford $Pr_t$"), ("mkrho-is", "upward", r"MK-$\rho$, Irrenfried--Steiner $Pr_t$"),
       ("sst-prt1", "upward", r"SST, $Pr_t = 1$"), ("sst-kays", "upward", r"SST, Kays $Pr_t$ (air constants)"), ("mk", "forced", "MK, no gravity"), ("mkrho", "forced", r"MK-$\rho$, no gravity"), ("sst", "forced", "SST, no gravity"), ("sa", "forced", "SA, no gravity"), ("sarho", "forced", r"SA-$\rho$, no gravity")]
d30 = kim["q_kw_m2"] == 30; e30 = d30 & (kim["z_over_d"] < 100); i30 = np.argmax(np.where(e30, kim["T_wall_c"], -1))
macros.update(sFourDataPeakThirty=f"{kim['T_wall_c'][i30]:.0f}", sFourDataPeakZThirty=f"{kim['z_over_d'][i30]:.0f}")
rows = []
for tag, dd, label in VAR:
    rms = []
    for q in (20, 23, 30):
        d = kim["q_kw_m2"] == q; z, T = kimrun(tag, q, dd)
        rms.append(np.sqrt(np.mean((np.interp(kim["z_over_d"][d], z, T) - kim["T_wall_c"][d]) ** 2)))
    z, T = kimrun(tag, 30, dd); m = z < 100; ip = np.argmax(np.where(m, T, -1))
    edge = ip == np.flatnonzero(m)[-1]        # rising to the end of the window: no deterioration peak
    pk, pz = ("none", "--") if edge else (f"{T[ip]:.0f}", f"{z[ip]:.0f}")
    rows.append(f"{label} & {rms[0]:.1f} & {rms[1]:.1f} & {rms[2]:.1f} & {pk} & {pz}\\\\")
    key = tag.replace("-", "").replace("1", "one").capitalize() + ("Fo" if dd == "forced" else "")
    macros[f"sFourTrRmsThirty{key}"] = f"{rms[2]:.1f}"; macros[f"sFourTrRmsTwenty{key}"] = f"{rms[0]:.1f}"; macros[f"sFourTrRmsTwentyThree{key}"] = f"{rms[1]:.1f}"
    macros[f"sFourTrPeak{key}"] = pk; macros[f"sFourTrPeakZ{key}"] = pz
z, T = kimrun("mkrho", 23); g_ = np.gradient(T, z); i_ = np.argmax(np.where(z > 5, g_, -1)); macros["sFourMkrhoOnsetTwentyThree"] = f"{z[i_]:.0f}"
d23 = (kim["q_kw_m2"] == 23) & (kim["z_over_d"] < 90); j_ = np.argmax(np.where(d23, kim["T_wall_c"], -1))
macros.update(sFourDataPeakZTwentyThree=f"{kim['z_over_d'][j_]:.0f}", sFourDataPeakTwentyThree=f"{kim['T_wall_c'][j_]:.0f}")
for tag, K in (("mkrho", "Mkrho"), ("sst", "Sst")):
    z, T = kimrun(tag, 30); macros[f"sFourTwEnd{K}"] = f"{T[-1]:.0f}"; macros[f"sFourTwHundred{K}"] = f"{np.interp(100, z, T):.0f}"
macros["sFourTwHundredData"] = f"{np.interp(100, kim['z_over_d'][d30], kim['T_wall_c'][d30]):.0f}"
rows.append(f"Kim et al.\\ (2005), measured & -- & -- & -- & {kim['T_wall_c'][i30]:.0f} & {kim['z_over_d'][i30]:.0f}\\\\\\bottomrule")
(root / "report_final" / "stage4_transport_table.tex").write_text("\n".join(rows) + "\n")
sstg = [float(x) for x in re.findall(r"SST deterioration peak T_wall, 600 -> 900 cells \[K\]: \S+ vs \S+ \(abs error (\S+),", (R / "verification.txt").read_text())]
macros["sFourSstGrid"] = f"{sstg[0]:.1f}" if sstg else "--"
mkg = [float(x) for x in re.findall(r"MK-rho deterioration peak T_wall, 250 -> 400 cells \[K\]: \S+ vs \S+ \(abs error (\S+),", (R / "verification.txt").read_text())]
macros["sFourMkGrid"] = f"{mkg[0]:.2f}" if mkg else "--"
pic = [int(float(x)) for x in re.findall(r"Picard converged at every step \(max iterations < 400\): (\S+) vs", (R / "verification.txt").read_text())]
macros["sFourPicMaxTr"] = str(max(pic)) if pic else "--"
# Picard iterations per station over every Kim run: mixing length (kim_q*) vs transport models (all others)
_pic = {"ml": [], "ml_heated": [], "tr": []}
for f in sorted((R).glob("kim_*_stations.csv")):
    rows = list(csv.DictReader(l for l in open(f) if not l.startswith("#")))
    its = [int(float(r["picard_iterations"])) for r in rows]
    if re.match(r"kim_q\d", f.name):
        _pic["ml"] += its; _pic["ml_heated"] += [int(float(r["picard_iterations"])) for r in rows if abs(float(r["q_wall"])) > 0]
    else:
        _pic["tr"] += its
macros["sFourPicMlHeatLo"] = str(min(_pic["ml_heated"])); macros["sFourPicMlHeatHi"] = str(max(_pic["ml_heated"]))
macros["sFourPicMlMax"] = str(max(_pic["ml"])); macros["sFourPicTrMax"] = str(max(_pic["tr"]))
# fully developed friction against DNS
fr = {k: v for k, v in ((k, [r[k] for r in csv.DictReader(open(R / "transport_friction.csv"))]) for k in next(csv.DictReader(open(R / "transport_friction.csv"))))
      if k != "case"}; fr = {k: np.array(v, float) for k, v in fr.items()}; hi = fr["re_b"] > 1e4; lo = ~hi
for m in ("ml", "mk", "sst", "sa"):
    e = 100 * (fr[f"f_{m}"] / fr["f_dns"] - 1); u = 100 * (fr[f"ucl_{m}"] / fr["ucl_dns"] - 1)
    M = m.capitalize()
    macros.update({f"sFourFr{M}Min": f"{e[hi].min():+.1f}", f"sFourFr{M}Max": f"{e[hi].max():+.1f}", f"sFourFr{M}Low": f"{e[lo][0]:+.1f}",
                   f"sFourUc{M}Min": f"{u[hi].min():+.1f}", f"sFourUc{M}Max": f"{u[hi].max():+.1f}"})
ind = max(np.max(np.abs(fr[f"f_{m}"][:3] / fr[f"f_{m}_indep"][:3] - 1)) for m in ("mk", "sst"))
macros["sFourIndepMax"] = f"{100*ind:.1f}"
macros["sFourIndepSa"] = f"{100*np.max(np.abs(fr['f_sa'] / fr['f_sa_indep'] - 1)):.2f}"
# Nusselt number against DNS for the new closures
hiR = dn["re_b"] > 1e4; midP = (dn["pr"] >= 0.25); lowP = dn["pr"] < 0.07
err = lambda c: 100 * (dn[c] / dn["nu_dns"] - 1)
macros.update(sFourNuMkIsMax=f"{np.max(np.abs(err('nu_mk_is')[hiR & midP])):.1f}",
              sFourNuMlIsLowMin=f"{err('nu_ml_is')[lowP].min():+.0f}", sFourNuMlIsLowMax=f"{err('nu_ml_is')[lowP].max():+.0f}",
              sFourNuMlIsMidMin=f"{err('nu_ml_is')[hiR & midP].min():+.0f}", sFourNuMlIsMidMax=f"{err('nu_ml_is')[hiR & midP].max():+.0f}",
              sFourNuMkIsLowReMin=f"{err('nu_mk_is')[~hiR].min():+.0f}", sFourNuMkIsLowReMax=f"{err('nu_mk_is')[~hiR].max():+.0f}",
              sFourNuMkMidMin=f"{err('nu_mk')[hiR & midP].min():+.0f}", sFourNuMkMidMax=f"{err('nu_mk')[hiR & midP].max():+.0f}",
              sFourNuSaMidMin=f"{err('nu_sa')[hiR & midP].min():+.0f}", sFourNuSaMidMax=f"{err('nu_sa')[hiR & midP].max():+.0f}",
              sFourNuSstMidMin=f"{err('nu_sst')[hiR & midP].min():+.0f}", sFourNuSstMidMax=f"{err('nu_sst')[hiR & midP].max():+.0f}")
# ---------------- Spalart-Allmaras at 23 kW/m2, peaks, data independent of Kim et al., sensitivities and wall conduction
def peaks(z, T, drop=1.0):
    """Local maxima (z > 3) followed by a fall of at least `drop` K before the curve next exceeds them."""
    out = []
    for i in range(1, len(T) - 1):
        if z[i] > 3 and T[i] > T[i - 1] and T[i] >= T[i + 1]:
            up = np.flatnonzero(T[i + 1:] > T[i]); tail = T[i + 1:i + 1 + up[0]] if up.size else T[i + 1:]
            if tail.size and T[i] - tail.min() >= drop: out.append((z[i], T[i]))
    return out
p23 = peaks(*kimrun("sarho", 23)); d23b = (kim["q_kw_m2"] == 23) & (kim["z_over_d"] > 90) & (kim["z_over_d"] < 115); j2 = np.argmax(np.where(d23b, kim["T_wall_c"], -1))
# the report says which variants show the measured pattern (no peak at 20, two at 23 kW/m2); fail here if that stops being true
pattern = {t for t, dd, _ in VAR if dd == "upward" and not peaks(*kimrun(t, 20)) and len(peaks(*kimrun(t, 23))) == 2}
assert pattern == {"sa", "sarho", "sarho-prt1", "sst-kays"}, f"variants with the measured peak pattern changed: {sorted(pattern)}"
pk_ = peaks(*kimrun("sst-kays", 23)); macros.update(sFourKaysPeakOneT=f"{pk_[0][1]:.0f}", sFourKaysPeakTwoT=f"{pk_[1][1]:.0f}")
macros.update(sFourSaPeakOneZ=f"{p23[0][0]:.0f}", sFourSaPeakOneT=f"{p23[0][1]:.0f}", sFourSaPeakTwoZ=f"{p23[1][0]:.0f}", sFourSaPeakTwoT=f"{p23[1][1]:.0f}",
              sFourDataPeakTwoZ=f"{kim['z_over_d'][j2]:.0f}", sFourDataPeakTwoT=f"{kim['T_wall_c'][j2]:.0f}")
p30 = peaks(*kimrun("sarho", 30)); z, T = kimrun("sarho", 30)
macros.update(sFourSaThirtySecondZ=f"{p30[1][0]:.0f}", sFourSaThirtySecondT=f"{p30[1][1]:.0f}", sFourTwEndSarho=f"{T[-1]:.0f}", sFourTwEndData=f"{kim['T_wall_c'][d30][-1]:.0f}")
var_rms = {k: float(v_) for k, v_ in macros.items() if k.startswith("sFourTrRms")}
for name, word in (("TwentyThree", "TwentyThree"), ("Thirty", "Thirty")):
    vals = [v_ for k, v_ in var_rms.items() if re.fullmatch(rf"sFourTrRms{word}(?!Three)[A-Z][a-z]*", k) and not k.endswith("Ml")]
    macros[f"sFourTrRmsLo{name}"] = f"{min(vals):.1f}"; macros[f"sFourTrRmsHi{name}"] = f"{max(vals):.1f}"
for m, K in (("mkrho", "Mkrho"), ("sarho", "Sarho")):
    for f, W in ((95, "Minus"), (105, "Plus")):
        s_ = load(R / f"sens_{m}_q{f}_stations.csv"); z = s_["x_over_d"] - 40; T = np.where((z > 3) & (z < 100), s_["T_wall"], -1)
        pk_ = [p for p in peaks(z[z > 0], s_["T_wall"][z > 0]) if p[0] < 100]; best = max(pk_, key=lambda p: p[1])
        macros[f"sFourSens{W}Z{K}"] = f"{best[0]:.0f}"
wc_all = list(csv.DictReader(open(R / "wall_conduction.csv"))); wc = {r["model"]: r for r in wc_all if r["wall_cells"] == "1280"}
for m, K in (("mkrho", "Mkrho"), ("sarho", "Sarho")):
    macros[f"sFourWallDrop{K}"] = f"{float(wc[m]['peak_no_conduction_C']) - float(wc[m]['peak_C']):.1f}"
macros["sFourWallResidual"] = f"{100 * max(float(r['max_residual_over_q']) for r in wc_all):.1f}"
at_most = lambda v: f"{max(np.ceil(100 * v) / 100, 0.01):.2f}"   # rounded up: the report says "at most"
macros["sFourWallGrid"] = at_most(max(abs(float(r['peak_C']) - float(wc[r['model']]['peak_C'])) for r in wc_all))
macros["sFourWallDownstream"] = at_most(max(abs(float(r['T100_no_conduction_C']) - float(r['T100_C'])) for r in wc.values()))
IND = {"dnsA": "he2021_dns_A.csv", "dnsB": "he2021_dns_B.csv", "ottawa": "ottawa_case1.csv"}; ind_rows = []
ic = {c: load(root / "cases/sco2/independent" / f) for c, f in IND.items()}
for tag, label in (("ml", "Mixing length"), ("mkrho", r"MK-$\rho$"), ("sst", "SST"), ("sa", "SA"), ("sarho", r"SA-$\rho$")):
    cells = []
    for c in IND:
        s_ = load(R / f"ind_{c}_{tag}_stations.csv"); T = s_["T_wall"] - 273.15; z = s_["x_over_d"]
        cells.append(f"{np.sqrt(np.mean((np.interp(ic[c]['z_over_d'], z, T) - ic[c]['T_wall_c']) ** 2)):.1f}")
        if c != "dnsB":
            pk_ = peaks(z, T); cells.append(", ".join(f"{t:.0f} at {zz:.0f}" for zz, t in pk_) if pk_ else "none")
            if tag == "sarho" and c == "ottawa": macros.update(sFourSaOttawaT=f"{pk_[0][1]:.0f}", sFourSaOttawaZ=f"{pk_[0][0]:.0f}", sFourSaOttawaN=str(len(pk_)))
    ind_rows.append(f"{label} & " + " & ".join(cells) + r"\\")
ind_rows.append("Data & -- & " + ", ".join(f"{t:.0f} at {zz:.0f}" for zz, t in peaks(ic["dnsA"]["z_over_d"], ic["dnsA"]["T_wall_c"])) + " & -- & -- & "
                + ", ".join(f"{t:.0f} at {zz:.0f}" for zz, t in peaks(ic["ottawa"]["z_over_d"], ic["ottawa"]["T_wall_c"])) + r"\\\bottomrule")
(root / "report_final" / "stage4_independent_table.tex").write_text("\n".join(ind_rows) + "\n")
fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9))
for ax, c, title in zip(axs, ("dnsA", "ottawa"), ("DNS, He (2021), case A", "Experiment, Ottawa 8 mm tube")):
    ax.plot(ic[c]["z_over_d"], ic[c]["T_wall_c"], "o", color=INK, ms=3.5, mfc="none", label="data, digitized")
    for tag, color, label in (("ml", REF, "mixing length"), ("mkrho", DARK, r"MK-$\rho$"), ("sst", ORANGE, "SST"), ("sarho", AQUA, r"SA-$\rho$")):
        s_ = load(R / f"ind_{c}_{tag}_stations.csv"); ax.plot(s_["x_over_d"], s_["T_wall"] - 273.15, color=color, lw=1.3, label=label)
    ax.set_title(title, fontsize=9); ax.set_xlabel("z/D (heated)"); ax.set_xlim(left=0)
axs[0].set_ylabel("wall temperature [°C]")
h, l = axs[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=5, fontsize=7, bbox_to_anchor=(0.5, -0.08))
fig.tight_layout(); fig.savefig(FIG / "stage4_independent.pdf"); plt.close(fig)
v = (R / "verification.txt").read_text(); macros["sFourNchecks"] = str(v.count("PASS "))
(root / "report_final" / "stage4_values.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(macros.items())))
print("\n".join(f"{k}={v}" for k, v in sorted(macros.items())))
