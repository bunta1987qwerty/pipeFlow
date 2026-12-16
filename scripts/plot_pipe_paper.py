#!/usr/bin/env python3
"""Figures and extra values of the pipe-flow paper (reads results/stage3, results/stage4 and cases/; writes papers/pipe/figures and papers/pipe/pipe_values.tex)."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
root = Path(__file__).resolve().parents[1]
R = root / "results/stage4"; OUT = root / "papers/pipe"; FIG = OUT / "figures"; FIG.mkdir(parents=True, exist_ok=True)
INK, REF = "#222222", "#8c8c8c"
# one colour and one line style per closure in every figure, so that they differ in grey as well
STYLE = {"ml": (REF, (0, (1, 1.1)), 1.8, "mixing length"), "mkrho": ("#0b3c86", "-", 1.5, r"MK-$\rho$"), "sst": ("#e8641b", (0, (5, 1.6)), 1.5, "SST"),
         "sarho": ("#009a7b", (0, (6, 1.5, 1.2, 1.5)), 1.5, r"SA-$\rho$"), "mk": ("#0b3c86", "-", 1.0, "MK"), "sa": ("#009a7b", (0, (6, 1.5, 1.2, 1.5)), 1.0, "SA")}
plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "axes.titlesize": 8.5,
                     "axes.edgecolor": "#777777", "axes.grid": True, "grid.color": "#e2e2e2", "grid.linewidth": 0.5, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "mathtext.fontset": "cm", "legend.handlelength": 2.6})
def load(p):
    rows = list(csv.DictReader(l for l in open(p) if not l.startswith("#")))
    return {k: np.array([float(r[k]) if r[k] not in ("", None) else np.nan for r in rows]) for k in rows[0]}
def panel(ax, letter, text=""): ax.set_title(f"({letter}) {text}".rstrip(), loc="left", fontsize=8.5)
def save(fig, name): fig.savefig(FIG / f"{name}.pdf"); plt.close(fig)
tab = load(root / "cases/sco2/co2_8MPa.csv"); Tpc = tab["T"][np.argmax(tab["cp"])]
kim = load(root / "cases/sco2/kim2005_wall_temperature.csv"); V = {}

# 1: properties
fig, ax = plt.subplots(figsize=(4.4, 2.7)); s = (tab["T"] > 288) & (tab["T"] < 333.2); t = tab["T"][s] - 273.15
for key, col, ls, lab, xy in (("cp", "#0b3c86", "-", "$c_p$", (36.4, 9.5)), ("rho", "#e8641b", (0, (5, 1.6)), r"$\rho$", (42.5, .315)), ("mu", "#009a7b", (0, (6, 1.5, 1.2, 1.5)), r"$\mu$", (37.2, .205)), ("k", INK, (0, (1, 1.1)), r"$\lambda$", (45.5, .40))):
    ax.plot(t, tab[key][s] / np.interp(288.15, tab["T"], tab[key]), color=col, ls=ls, lw=1.5); ax.text(*xy, lab, color=INK, fontsize=10)
ax.axvline(Tpc - 273.15, color=REF, lw=0.8, zorder=0); ax.text(Tpc - 273.15 - 0.6, 12.2, f"$T_{{pc}}$ = {Tpc-273.15:.1f} °C", ha="right", fontsize=8)
ax.set_yscale("log"); ax.set_xlim(15, 60); ax.set_yticks([.2, .5, 1, 2, 5, 10], ["0.2", "0.5", "1", "2", "5", "10"]); ax.set_xlabel("temperature [°C]"); ax.set_ylabel("value relative to 15 °C"); save(fig, "properties")

# 2: constant-property test, errors against DNS
fr = {k: np.array([float(r[k]) for r in csv.DictReader(open(R / "transport_friction.csv"))]) for k in next(csv.DictReader(open(R / "transport_friction.csv"))) if k != "case"}
import re
dnf = [p for p in (R / "dns_nusselt.csv", R / "dns_nusselt_comparison.csv") if p.exists()][0]
dn = {k: np.array([float(r[k]) for r in csv.DictReader(open(dnf))]) for k in next(csv.DictReader(open(dnf))) if k in ("re_b", "pr", "nu_dns", "nu_ml", "nu_mk", "nu_sst", "nu_sa") or k.startswith("nu")}
nuML = "nu_ml" if "nu_ml" in dn else [k for k in dn if k in ("nu_model",)][0]
fig, axs = plt.subplots(1, 2, figsize=(6.5, 2.5)); M = {"ml": ("o", REF), "mk": ("s", "#0b3c86"), "sst": ("^", "#e8641b"), "sa": ("D", "#009a7b")}
for m, (mk, col) in M.items():
    axs[0].plot(fr["re_b"], 100 * (fr[f"f_{m}"] / fr["f_dns"] - 1), marker=mk, ms=4, color=col, ls=STYLE[m][1], lw=1, mfc="white", label=STYLE[m][3])
    q = np.abs(dn["re_b"] - 44000) < 2500; o = np.argsort(dn["pr"][q]); c = nuML if m == "ml" else f"nu_{m}"
    axs[1].plot(dn["pr"][q][o], 100 * (dn[c] / dn["nu_dns"] - 1)[q][o], marker=mk, ms=4, color=col, ls=STYLE[m][1], lw=1, mfc="white")
axs[0].axvspan(2.9e4, 4.7e4, color="#eeeeee", zorder=0, lw=0); axs[1].axvspan(2.3, 13, color="#eeeeee", zorder=0, lw=0)
for a in axs: a.set_xscale("log"); a.axhline(0, color=INK, lw=0.8)
axs[0].set_xlabel("$Re_b$"); axs[0].set_ylabel("error in $f$ [%]"); axs[1].set_xlabel("$Pr$"); axs[1].set_ylabel("error in $Nu$ [%]"); panel(axs[0], "a", "friction factor"); panel(axs[1], "b", r"Nusselt number, $Re_b=44\,000$")
fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.08)); fig.tight_layout(); save(fig, "constant_property")

# 3: wall temperature at the three heat fluxes, with gravity (top) and without (bottom)
def run(tag, q, d="upward"):
    r = load(R / (f"kim_q{q}_{d}_stations.csv" if tag == "ml" else f"kim_{tag}_q{q}_{d}_stations.csv")); z = r["x_over_d"] - 40; h = z > 0
    return z[h], r["T_wall"][h] - 273.15
fig, axs = plt.subplots(2, 3, figsize=(6.5, 4.5), sharex=True, sharey=True)
for i, d in enumerate(("upward", "forced")):
    for j, q in enumerate((20, 23, 30)):
        ax = axs[i, j]; m = kim["q_kw_m2"] == q; ax.axhline(Tpc - 273.15, color=REF, lw=0.7, zorder=0)
        ax.plot(kim["z_over_d"][m], kim["T_wall_c"][m], "o", color=INK, ms=3.2, mfc="white", mew=0.8, label="experiment")
        for tag in ("ml", "mkrho", "sst", "sarho"):
            col, ls, lw, lab = STYLE[tag]; ax.plot(*run(tag, q, d), color=col, ls=ls, lw=lw, label=lab)
        panel(ax, "abcdef"[3*i+j], f"{q} kW/m², " + ("upward" if i == 0 else "no gravity"))
axs[0, 0].set_xlim(0, 150); axs[0, 0].set_ylim(18, 84)
for a in axs[1]: a.set_xlabel("$x/D$ from the start of heating")
for a in axs[:, 0]: a.set_ylabel("wall temperature [°C]")
fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.045)); fig.tight_layout(); save(fig, "wall_temperature")

# 4 and 5: velocity, shear stress, eddy viscosity; the response of shear stress and turbulence energy to gravity (30 kW/m2)
def prof(tag, d, zd, q=30):
    p = load(R / (f"kim_q{q}_{d}_profiles.csv" if tag == "ml" else f"kim_{tag}_q{q}_{d}_profiles.csv")); x = min(set(p["x_m"]), key=lambda v: abs(v - (zd + 40) * 0.0078)); m = p["x_m"] == x
    r, u, T, mt = (p[k][m] for k in ("r_m", "u", "T", "mu_t")); tau = -(np.interp(T, tab["T"], tab["mu"]) + mt) * np.gradient(u, r); y = 1 - r / r[-1]
    k = p["k"][m] if "k" in p else np.full_like(r, np.nan); o = np.argsort(y); return {"y": y[o], "r": r[o] / r[-1], "u": u[o], "T": T[o], "mt": mt[o], "tau": tau[o], "k": k[o]}
fig, axs = plt.subplots(1, 3, figsize=(6.5, 2.55), sharex=True); U0 = 314 / np.interp(288.15, tab["T"], tab["rho"]); mu0 = np.interp(288.15, tab["T"], tab["mu"])
for d, col, ls, lab in (("upward", "#0b3c86", "-", "upward flow"), ("forced", REF, (0, (5, 1.6)), "no gravity")):
    p = prof("ml", d, 100); i = p["y"] > 0
    axs[0].plot(p["y"], p["u"] / U0, color=col, ls=ls, lw=1.5, label=lab); axs[1].plot(p["y"][1:], p["tau"][1:], color=col, ls=ls, lw=1.5); axs[2].plot(p["y"], p["mt"] / mu0, color=col, ls=ls, lw=1.5)
    if d == "upward":
        r = p["r"][::-1]; rho = np.interp(p["T"][::-1], tab["T"], tab["rho"]); cum = np.concatenate([[0], np.cumsum(0.5 * (rho[1:] * r[1:] + rho[:-1] * r[:-1]) * np.diff(r))]); rb = np.where(r > 0, 2 * cum / np.maximum(r, 1e-9)**2, rho[0])
        tw = p["tau"][1]; axs[1].plot(1 - r, r * tw - 9.81 * r * 0.0039 / 2 * (rb - rb[-1]), color="#e8641b", ls=(0, (1, 1.1)), lw=2, label="integral balance")
axs[1].axhline(0, color=INK, lw=0.7); axs[0].set_xlim(0, 1)
for a, l, n, yl in zip(axs, "abc", ("velocity", "shear stress", "eddy viscosity"), ("$u/U_{in}$", r"$\tau$ [Pa]", r"$\mu_t/\mu_{in}$")): panel(a, l, n); a.set_ylabel(yl); a.set_xlabel("$y/R$ from the wall")
h = [x for a in axs[:2] for x in a.get_legend_handles_labels()[0]]; l = [x for a in axs[:2] for x in a.get_legend_handles_labels()[1]]
fig.legend(h, l, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.08)); fig.tight_layout(); save(fig, "mixing_length_profiles")
W = {30: "Thirty", 50: "Fifty", 100: "Hundred"}; N = {"ml": "Ml", "mkrho": "Mk", "sst": "Sst"}; Y = {.01: "One", .02: "Two"}
fig, axs = plt.subplots(2, 2, figsize=(6.0, 4.0), sharex=True, sharey=True); y = np.geomspace(.006, .1, 80)
for j, zd in enumerate((30, 100)):
    for tag in ("ml", "mkrho", "sst"):
        a, b = prof(tag, "upward", zd), prof(tag, "forced", zd); col, ls, lw, lab = STYLE[tag]
        for i, key in enumerate(("tau", "k")):
            if tag == "ml" and key == "k": continue
            axs[i, j].plot(y, np.interp(y, a["y"], a[key]) / np.interp(y, b["y"], b[key]), color=col, ls=ls, lw=lw, label=lab)
for zd in W:
    for tag in N:
        a, b = prof(tag, "upward", zd), prof(tag, "forced", zd)
        for y0 in Y:
            for key, K in (("tau", "Tau"), ("k", "K")):
                if tag == "ml" and key == "k": continue
                V[f"p{K}{N[tag]}{Y[y0]}{W[zd]}"] = f"{100 * np.interp(y0, a['y'], a[key]) / np.interp(y0, b['y'], b[key]):.0f}"
for i in (0, 1):
    for j in (0, 1): axs[i, j].axhline(1, color=INK, lw=0.8); axs[i, j].set_xscale("log"); panel(axs[i, j], "abcd"[2*i+j], ("shear stress", "turbulence energy")[i] + f", $x/D={(30, 100)[j]}$")
axs[0, 0].set_xlim(.006, .1); axs[0, 0].set_xticks([.01, .02, .05, .1], ["0.01", "0.02", "0.05", "0.1"]); axs[0, 0].minorticks_off()
for a in axs[1]: a.set_xlabel("$y/R$ from the wall")
for a in axs[:, 0]: a.set_ylabel("upward / no gravity")
fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.05)); fig.tight_layout(); save(fig, "gravity_response")

# 6: cases not used to choose the closures
fig, axs = plt.subplots(1, 2, figsize=(6.5, 2.7))
for ax, c, f, l, t in zip(axs, ("dnsA", "ottawa"), ("he2021_dns_A.csv", "ottawa_case1.csv"), "ab", ("DNS of He, upward flow", "experiment, 8 mm tube (Ottawa)")):
    e = load(root / "cases/sco2/independent" / f); ax.plot(e["z_over_d"], e["T_wall_c"], "o", color=INK, ms=3.2, mfc="white", mew=0.8, label="reference data")
    for tag in ("ml", "mkrho", "sst", "sarho"):
        s = load(R / f"ind_{c}_{tag}_stations.csv"); col, ls, lw, lab = STYLE[tag]; ax.plot(s["x_over_d"], s["T_wall"] - 273.15, color=col, ls=ls, lw=lw, label=lab)
    ax.set_xlim(left=0); ax.set_xlabel("$x/D$ from the start of heating"); panel(ax, l, t)
axs[0].set_ylabel("wall temperature [°C]"); fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.08)); fig.tight_layout(); save(fig, "other_cases")
(OUT / "pipe_values.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{\\ensuremath{{{v}}}}}\n" for k, v in sorted(V.items()))); print(len(V), "values;", ", ".join(f"{k}={v}" for k, v in sorted(V.items())))

# tables: one definition of a peak for data and calculations, a local maximum of the wall temperature followed by a fall of at least 1 K
def peaks(z, T, drop=1.0):
    out = []
    for i in range(1, len(T) - 1):
        if z[i] > 3 and T[i] > T[i - 1] and T[i] >= T[i + 1]:
            up = np.flatnonzero(T[i + 1:] > T[i]); tail = T[i + 1:i + 1 + up[0]] if up.size else T[i + 1:]
            if tail.size and T[i] - tail.min() >= drop: out.append((z[i], T[i]))
    return out
def cell(z, T, steep=1.0, n=2):   # the two hottest peaks in order of position; "rise": steeper than 1 K per diameter beyond x/D = 10, without a peak
    p = sorted(sorted(peaks(z, T), key=lambda v: -v[1])[:n]); g = np.max(np.where(z > 10, np.gradient(T, z), -1))
    return ", ".join(f"{t:.0f} at {x:.0f}" for x, t in p) if p else (f"rise to {T.max():.0f}" if g > steep else "none")
def rms(tag, q, d):
    m = kim["q_kw_m2"] == q; return np.sqrt(np.mean((np.interp(kim["z_over_d"][m], *run(tag, q, d)) - kim["T_wall_c"][m]) ** 2))
def row(label, prt, tag, d="upward"):
    return f"{label} & {prt} & " + " & ".join(f"{rms(tag, q, d):.1f} & {cell(*run(tag, q, d))}" for q in (20, 23, 30)) + r"\\"
MR, SR, AR = r"MK-$\rho$", r"SST-$\rho$", r"SA-$\rho$"
data = "Experiment & -- & " + " & ".join("-- & " + cell(kim["z_over_d"][kim["q_kw_m2"] == q], kim["T_wall_c"][kim["q_kw_m2"] == q]) for q in (20, 23, 30)) + r"\\"
main = [data, r"\midrule", row("Mixing length", "0.9", "ml"), row("MK", "0.9", "mk"), row(MR, "0.9", "mkrho"), row("SST", "0.9", "sst"), row(SR, "0.9", "sstrho"), row("SA", "0.9", "sa"), row(AR, "0.9", "sarho"), r"\midrule",
        row(MR, "1", "mkrho-prt1"), row("SST", "1", "sst-prt1"), row(AR, "1", "sarho-prt1"), r"\midrule", row(MR + ", $G_k$", "0.9", "mkrho-gk"), row("SST, $G_k$", "0.9", "sst-gk") + r"\bottomrule"]
(OUT / "table_closures.tex").write_text("\n".join(main) + "\n")
more = [row(MR, "Kays", "mkrho-kays"), row(MR, "Kays--Crawford", "mkrho-kc"), row(MR, "Irrenfried--Steiner", "mkrho-is"), row("SST", "Kays", "sst-kays"), r"\midrule"] + \
       [row(n, "0.9", t, "forced") for n, t in (("Mixing length", "ml"), ("MK", "mk"), (MR, "mkrho"), ("SST", "sst"), ("SA", "sa"), (AR, "sarho"))]
more[-1] += r"\bottomrule"; (OUT / "table_more.tex").write_text("\n".join(more) + "\n")
# the text states these facts; stop here if a new run changes them
assert all(cell(*run(t, q, "forced")) == "none" for t in ("ml", "mk", "mkrho", "sst", "sa", "sarho") for q in (20, 23, 30)), "a run without gravity has a peak or a steep rise"
assert all(cell(*run("ml", q)) == "none" for q in (20, 23, 30)) and all(peaks(*run(t, 30)) for t in ("mk", "mkrho", "sst", "sstrho", "sa", "sarho"))

# the two tests of the explanation (scripts/run_stage4_tests.sh)
def test(tag, q, d="upward"):
    r = list(csv.DictReader(open(R / f"test_{tag}_q{q}_{d}_stations.csv"))); z = np.array([float(a["x_over_d"]) for a in r]) - 40; T = np.array([float(a["T_wall"]) for a in r]) - 273.15; return z[z > 0], T[z > 0]
def first(z, T, hottest=False):   # (position, temperature, fall) of the first or the hottest peak
    p = peaks(z, T); x, t = max(p, key=lambda v: v[1]) if hottest else p[0]; i = int(np.flatnonzero(z == x)[0]); up = np.flatnonzero(T[i + 1:] > t); tail = T[i + 1:i + 1 + up[0]] if up.size else T[i + 1:]; return x, t, t - tail.min()
fig, axs = plt.subplots(1, 2, figsize=(6.5, 2.7))
for q, c in ((23, "0.55"), (30, "k")):
    axs[0].plot(*run("sarho", q), color=c, lw=1.4, label=f"{q} kW/m$^2$"); axs[0].plot(*test("sarho-conv0", q), color=c, lw=1.4, ls=(0, (4, 2)), label=f"{q}, no convection")
for tag, ls, lab in (("mll", "-", "local stress"), ("mlw", (0, (4, 2)), "wall stress")):
    for d, lw in (("upward", 1.7), ("forced", 0.8)): axs[1].plot(*test(tag, 40, d), color="k", lw=lw, ls=ls, label=lab + ("" if d == "upward" else ", no gravity"))
for a, p, t in zip(axs, "ab", (r"SA-$\rho$", r"mixing length, 40 kW/m$^2$")): panel(a, p, t); a.set_xlim(0, 155); a.set_xlabel("$x/D$"); a.legend(fontsize=6.5, frameon=False)
axs[0].set_ylabel(r"$T_w$ [$^\circ$C]"); fig.tight_layout(); save(fig, "tests")
N = lambda v: f"{v:.0f}"; F1 = lambda v: f"{v:.1f}"; fl = lambda k: 100 * (fr[k] / fr["f_dns"] - 1)[fr["re_b"] > 1.6e4]
s0, s1, l4, l8 = first(*test("sarho-conv0", 30)), first(*run("sarho", 30)), first(*test("mll", 40)), first(*test("mll-n800", 40)); end = lambda tag, d: test(tag, 30, d)[1][-1]
m = kim["q_kw_m2"] == 30
hot = lambda p: max(p, key=lambda v: v[1])[1]; he = load(root / "cases/sco2/independent/he2021_dns_A.csv"); he = hot(peaks(he["z_over_d"], he["T_wall_c"]))
ex = [hot(peaks(s["x_over_d"], s["T_wall"] - 273.15)) - he for s in (load(R / f"ind_dnsA_{t}_stations.csv") for t in ("mkrho", "sst", "sa", "sarho"))]
sst = [hot(peaks(*run(t, 30))) for t in ("sst-c250", "sst-c400", "sst", "sst-c900")]; sr = first(*run("sstrho", 30)); za, Ta = run("sarho", 30)
V = dict(tDnsExMin=N(min(ex)), tDnsExMax=N(max(ex)), tSstRhoT=N(sr[1]), tSstRhoFall=F1(sr[2]), tSaGrid=F1(np.abs(np.interp(za, *test("sarho-n400", 30)) - Ta).max()), tSstCells=", ".join(map(N, sst[:3])) + " and " + N(sst[3]), tSstOver=F1(sst[2] - first(*test("sst-n2000", 30))[1]),
         tSaNoT=F1(s0[1]), tSaNoZ=N(s0[0]), tSaFullT=F1(s1[1]), tSaFullZ=N(s1[0]), tMkTenT=N(first(*test("mkrho-conv10", 30))[1]), tSstTenT=N(first(*test("sst-conv10", 30))[1]), tLocT=N(l4[1]), tLocZ=N(l4[0]), tLocFall=N(l4[2]), tLocFineT=N(l8[1]),
         tLocWarmer=F1(end("mll", "upward") - end("mll", "forced")), tWallCooler=F1(end("mlw", "forced") - end("mlw", "upward")), tFallMkForced=F1(first(*test("mkrho", 50, "forced"))[2]), tFallSaForced=F1(first(*test("sarho", 50, "forced"))[2]),
         tMkExcess=N(max(t for _, t in peaks(*run("mkrho", 30))) - max(t for _, t in peaks(kim["z_over_d"][m], kim["T_wall_c"][m]))), tWallFifty=F1(first(*test("mlw", 50))[2]), tLocWeakT=N(first(*test("mll", 35))[1]), tLocWeakFall=F1(first(*test("mll", 35))[2]), tLocFifty=F1(first(*test("mll", 50))[2]),
         tSstGk=N(hot(peaks(*run("sst-gk", 30)))), tSstGkFine=N(hot(peaks(*test("sst-gk-n2000", 30)))),
         tSstFine=N(first(*test("sst-n2000", 30))[1]), tGkT=N(first(*test("sst-gktime", 30))[1]), tGkZ=N(first(*test("sst-gktime", 30))[0]), tLocFrMin=f"{fl('f_ml_local').min():+.1f}", tLocFrMax=f"{fl('f_ml_local').max():+.1f}", tConstRms=F1(np.std(kim["T_wall_c"][m])))
(OUT / "pipe_values.tex").write_text((OUT / "pipe_values.tex").read_text() + "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in V.items())); print(V)
def trow(label, tag, qs, ds=("upward", "forced"), n=2): return label + " & " + " & ".join((cell(*test(tag, q, d), n=n) if (R / f"test_{tag}_q{q}_{d}_stations.csv").exists() else "--") for q in qs for d in ds) + r"\\"
(OUT / "table_tests.tex").write_text("\n".join([trow("Mixing length, wall stress", "mlw", (30, 35, 40, 50), n=1), trow("Mixing length, local stress", "mll", (30, 35, 40, 50), n=1)]) + "\\bottomrule\n")
(OUT / "table_tests_conv.tex").write_text("\n".join([trow(AR + r", 0\%", "sarho-conv0", (20, 23, 30)), trow(AR + r", 10\%", "sarho-conv10", (20, 23, 30)), trow(MR + r", 10\%", "mkrho-conv10", (20, 23, 30)), trow(r"SST, 10\%", "sst-conv10", (20, 23, 30))]) + "\\bottomrule\n")
# facts stated in the text
assert all(first(*run(t, 30))[2] > 1 for t in ("mk", "sst")) and all(first(*test(t, 50), hottest=True)[2] > 20 for t in ("mkrho", "sarho"))
assert all(9.5 <= rms(t, 20, "upward") < 14.5 for t in ("mkrho-prt1", "mkrho-kays", "mkrho-kc", "mkrho-is", "mkrho-gk"))
assert all(cell(*test("mlw", q)) == "none" for q in (30, 35, 40)) and all(cell(*test(m, q, "forced")) == "none" for m in ("mlw", "mll") for q in (30, 35, 40, 50))
assert all(cell(*test("sst-gktime", q)) == "none" for q in (20, 23))
assert all(cell(*test(t, q, "forced")) == "none" for t in ("mll", "mlw") for q in (20, 23, 30, 35, 40, 50)) and all(cell(*test(t, q)) == "none" for t in ("mll", "mlw") for q in (20, 23, 30)) and cell(*test("mlw", 40)) == "none"
assert cell(*test("sarho-conv0", 20)) == "none" and len(peaks(*test("sarho-conv0", 23))) == 2 and cell(*test("sarho-conv10", 30, "forced")) == "none"
