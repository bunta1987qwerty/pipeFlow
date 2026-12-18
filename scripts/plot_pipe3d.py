#!/usr/bin/env python3
"""Figure and values of the direct simulation in the pipe-flow paper (reads cases/pipe3d and the published data; writes papers/pipe/figures/direct_simulation.pdf and papers/pipe/pipe3d_values.tex)."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
root = Path(__file__).resolve().parents[1]; C = root / "cases/pipe3d"; OUT = root / "papers/pipe"; INK, REF, V = "#222222", "#8c8c8c", {}
(OUT / "figures").mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "axes.titlesize": 8.5, "axes.edgecolor": "#777777", "axes.grid": True, "grid.color": "#e2e2e2", "grid.linewidth": 0.5,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "mathtext.fontset": "cm", "legend.handlelength": 2.6})
def load(p):
    rows = list(csv.DictReader(l for l in open(p) if not l.startswith("#"))); return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
Re, f0, Re0 = 2617.0, 0.03700, 5300.0                      # published: Re_b 5300, f 0.03700 (file header); scaled to our Reynolds number with Re^-1/4
d = np.array([[float(v) for v in l.split()] for l in open(root / "cases/ducts/dns_pirozzoli/Pipe_profiles_Retau180.dat") if l.strip() and not l.startswith("%")]).T
fig = plt.figure(figsize=(6.5, 4.6)); gs = fig.add_gridspec(2, 2); ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
for name, tag, t0 in (("fine", "Fine", 380), ("base", "Base", 320)):
    p, h = load(C / f"unheated_{name}_profiles.csv"), load(C / f"unheated_{name}_history.csv"); f = 8 * h["tau_gen"][h["t"] > t0]; b = [x.mean() for x in np.array_split(f, 5)]
    ut = np.sqrt(f.mean() / 8); y = (1 - p["r"]) * ut * Re; U = p["ux"] / ut; rms = [np.sqrt(np.maximum(v, 0)) / ut for v in (p["uxux"] - p["ux"] ** 2, p["urur"], p["utut"])]
    V[f"tThreeF{tag}"] = f"{100 * (f.mean() / (f0 * (Re0 / (2 * Re)) ** .25) - 1):+.1f}"; V[f"tThreeFs{tag}"] = f"{100 * np.std(b, ddof=1) / np.sqrt(5) / f.mean():.1f}"; V[f"tThreeRetau{tag}"] = f"{ut * Re:.0f}"
    at = lambda q: np.interp(y[::-1], d[0], q)[::-1]; s = (y > 1) & (y < d[0].max())
    V[f"tThreeU{tag}"] = f"{100 * np.max(np.abs(U / at(d[1]) - 1)[s]):.1f}"
    for k, (q, c) in enumerate(zip(rms, (3, 4, 5))): r = np.sqrt(at(d[c])); V[f"tThree{('Ux', 'Ur', 'Ut')[k]}{tag}"] = f"{100 * (q.max() / np.sqrt(d[c]).max() - 1):+.1f}"; V[f"tThree{('Ux', 'Ur', 'Ut')[k]}Max{tag}"] = f"{100 * np.max(np.abs(q - r)[s]) / np.sqrt(d[c]).max():.1f}"
    if name == "fine":
        ax[0].semilogx(y, U, color="#0b3c86", lw=1.5, label="present"); ax[0].semilogx(d[0][::2], d[1][::2], "o", ms=3, mfc="white", mec=INK, mew=.8, label="published DNS")
        for q, c, l, xy in zip(rms, (3, 4, 5), ("$u_x$", "$u_r$", r"$u_\theta$"), ((32, 2.35), (70, .62), (30, 1.17))): ax[1].plot(y, q, color="#0b3c86", lw=1.5); ax[1].plot(d[0][::2], np.sqrt(d[c][::2]), "o", ms=3, mfc="white", mec=INK, mew=.8); ax[1].text(*xy, l, fontsize=10)
ax[0].set_xlim(.5, 200); ax[0].set_xlabel("$y^+$"); ax[0].set_ylabel("$U^+$"); ax[0].legend(loc="upper left"); ax[1].set_xlim(0, 180); ax[1].set_xlabel("$y^+$"); ax[1].set_ylabel("rms fluctuation$^+$")
zz = np.arange(.5, 39.51, .05); runs = {}
for c, g, col, ls, lab in (("A", "Up", "#e8641b", "-", "upward flow"), ("B", "No", "#0b3c86", (0, (5, 1.6)), "no gravity")):
    p = load(C / f"heated_{c}_base.csv"); z = p["x_over_d"]; w = int(round(.5 / (z[1] - z[0]))); T = []
    for k in range(1, 5):     # running mean over one diameter
        S = np.r_[0, np.cumsum(p[f"T_wall_{k}"] - 273.15)]; i = np.arange(len(z)); a, b = np.maximum(i - w, 0), np.minimum(i + w + 1, len(z)); T.append(np.interp(zz, z, (S[b] - S[a]) / (b - a)))
    q = (z >= 1) & (z <= 38); hb = np.mean([p[f"h_bulk_{k}"] for k in range(1, 5)], 0); V[f"tThreeHeat{g}"] = f"{100 * np.max(np.abs(hb / (4 * 30870 * z / 168.0533 / 1e5) - 1)[q]):.1f}"   # enthalpy gained against heat added
    T = np.array(T); m = T.mean(0); he = load(root / f"cases/sco2/independent/he2021_dns_{c}.csv"); e = np.interp(he["z_over_d"], zz, m) - he["T_wall_c"]; s = he["z_over_d"] >= 1
    runs[c] = m; V[f"tThreeRms{g}"] = f"{np.sqrt(np.mean(e[s] ** 2)):.1f}"; V[f"tThreeErrMax{g}"] = f"{e[s][np.argmax(np.abs(e[s]))]:.1f}"; V[f"tThreeErrAt{g}"] = f"{he['z_over_d'][s][np.argmax(np.abs(e[s]))]:.0f}"; V[f"tThreeRange{g}"] = f"{np.max(np.ptp(T, 0)[(zz >= 1) & (zz <= 38)]):.1f}"; V[f"tThreeScatter{g}"] = f"{np.mean(T.std(0, ddof=1)):.1f}"
    ax[2].fill_between(zz, T.min(0), T.max(0), color=col, alpha=.2, lw=0); ax[2].plot(zz, m, color=col, ls=ls, lw=1.5, label=f"present, {lab}"); ax[2].plot(he["z_over_d"], he["T_wall_c"], "o" if c == "A" else "s", ms=3.6, mfc="white", mec=col, mew=1, label=f"He, {lab}")
    if c == "A":
        i = np.argmax(np.where((zz >= 1) & (zz <= 38), m, 0)); j = np.argmax(he["T_wall_c"]); V.update(tThreePeak=f"{m[i]:.1f}", tThreePeakAt=f"{zz[i]:.0f}", tThreeDrop=f"{m[i] - m[i:].min():.1f}", tThreePeakHe=f"{he['T_wall_c'][j]:.1f}", tThreePeakAtHe=f"{he['z_over_d'][j]:.0f}", tThreeDropHe=f"{he['T_wall_c'][j] - he['T_wall_c'][j:].min():.1f}")
ax[2].set_xlim(0, 40); ax[2].set_xlabel("$x/D$"); ax[2].set_ylabel("wall temperature [°C]"); ax[2].legend(loc="lower right", ncol=2)
for a, l, t in zip(ax, "abc", ("unheated: mean velocity", "unheated: fluctuations", "heated CO$_2$")): a.set_title(f"({l}) {t}", loc="left", fontsize=8.5)
fig.tight_layout(); fig.savefig(OUT / "figures/direct_simulation.pdf"); plt.close(fig)
# the advection scheme of the enthalpy, on two grids
def wall(name):   # copies, averaged over one diameter in x
    p = load(C / f"heated_{name}.csv"); z = p["x_over_d"]; w = int(round(.5 / (z[1] - z[0]))); i = np.arange(len(z)); a, b = np.maximum(i - w, 0), np.minimum(i + w + 1, len(z)); T = [p[k] - 273.15 for k in p if k.startswith("T_wall_")]
    return np.array([np.interp(zz, z, (S[b] - S[a]) / (b - a)) for S in (np.r_[0, np.cumsum(t)] for t in T)])
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.8), sharey=True); q = (zz >= 1) & (zz <= 38); big = lambda d: f"{np.max(np.abs(d[q])):.0f}"
for a, c, g, t in zip(ax, "AB", ("Up", "No"), ("(a) upward flow", "(b) no gravity")):
    S = {k: wall(f"{c}_{k}") for k in ("base", "coarse", "base_mp5", "coarse_mp5", "base_central", "coarse_central")}; m = {k: v.mean(0) for k, v in S.items()}; he = load(root / f"cases/sco2/independent/he2021_dns_{c}.csv"); s = he["z_over_d"] >= 1
    for k, col, ls, lab in (("base", "#0b3c86", "-", "limited"), ("coarse", "#0b3c86", (0, (4, 1.8)), "limited, coarser grid"), ("base_mp5", "#1a9a72", "-", "MP5"), ("coarse_mp5", "#1a9a72", (0, (4, 1.8)), "MP5, coarser grid"), ("base_central", "#e8641b", "-", "central"), ("coarse_central", "#e8641b", (0, (4, 1.8)), "central, coarser grid")): a.plot(zz, m[k], color=col, ls=ls, lw=1.5, label=lab)
    a.plot(he["z_over_d"], he["T_wall_c"], "o", ms=3.6, mfc="white", mec=INK, mew=.9, label="He"); a.set_xlim(0, 40); a.set_xlabel("$x/D$"); a.set_title(t, loc="left", fontsize=8.5)
    V[f"tThreeGapBase{g}"], V[f"tThreeGapCoarse{g}"] = big(m["base"] - m["base_central"]), big(m["coarse"] - m["coarse_central"]); V[f"tThreeGridLim{g}"], V[f"tThreeGridCen{g}"] = big(m["base"] - m["coarse"]), big(m["base_central"] - m["coarse_central"])
    V[f"tThreeGapMpBase{g}"], V[f"tThreeGapMpCoarse{g}"], V[f"tThreeGridMp{g}"] = (f"{np.max(np.abs(x[q])):.1f}" for x in (m["base"] - m["base_mp5"], m["coarse"] - m["coarse_mp5"], m["base_mp5"] - m["coarse_mp5"]))
    V[f"tThreeRmsMp{g}"] = f"{np.sqrt(np.mean((np.interp(he['z_over_d'][s], zz, m['base_mp5']) - he['T_wall_c'][s]) ** 2)):.1f}"; V[f"tThreeCopiesMp{g}"] = {2: "two", 3: "three", 4: "four"}[len(S["base_mp5"])]
    V[f"tThreeRmsCen{g}"] = f"{np.sqrt(np.mean((np.interp(he['z_over_d'][s], zz, m['base_central']) - he['T_wall_c'][s]) ** 2)):.1f}"
    if c == "A": pk = [np.argmax(np.where(q, v, 0)) for v in m.values()]; tp = [v[i] for v, i in zip(m.values(), pk)]; V.update(tThreePeakLow=f"{min(tp):.0f}", tThreePeakHigh=f"{max(tp):.0f}", tThreePeakAtLow=f"{zz[min(pk)]:.0f}", tThreePeakAtHigh=f"{zz[max(pk)]:.0f}"); assert all(v[i] - v[i:][zz[i:] <= 38].min() >= 1 for v, i in zip(m.values(), pk))
    z5 = (zz >= 5) & (zz <= 38); d = (m["base"] - m["coarse"], m["base_mp5"] - m["coarse_mp5"], m["base_central"] - m["coarse_central"])
    if c == "B": V["tThreeMeanGapBase"], V["tThreeMeanGapCoarse"] = (f"{np.mean((m[k] - m[k + '_central'])[z5]):.1f}" for k in ("base", "coarse"))
    if c == "B": assert all((np.maximum.accumulate(v[q]) - v[q]).max() < 1 for v in m.values()), "text: no peak without gravity"
    if c == "B": assert all((x[z5] > 0).all() for x in d) , "text: all schemes hotter on the finer of the two grids"
# central differences on a grid 1.5 times finer, without gravity: one run from a cold start (the central field of the main grid), one from a hot start (a limited field)
F = wall("B_fine_central"); m = F.mean(0); mb = wall("B_base_central").mean(0); he = load(root / "cases/sco2/independent/he2021_dns_B.csv"); s = he["z_over_d"] >= 1; up, down = (zz >= 5) & (zz <= 25), (zz > 25) & (zz <= 38); z5 = up | down; e = np.interp(he["z_over_d"], zz, m) - he["T_wall_c"]
ax[1].fill_between(zz, F.min(0), F.max(0), color="#e8641b", alpha=.18, lw=0); ax[1].plot(zz, m, color="#e8641b", ls=(0, (1, 1.1)), lw=1.8, label="central, finer grid")
FL = wall("B_fine").mean(0); lb = wall("B_base").mean(0); ax[1].plot(zz, FL, color="#0b3c86", ls=(0, (1, 1.1)), lw=1.8, label="limited, finer grid"); el, e0 = (np.interp(he["z_over_d"], zz, v)[s] - he["T_wall_c"][s] for v in (FL, lb)); near15, out = (zz >= 5) & (zz <= 15), (zz >= 25) & (zz <= 38)
V.update(tThreeFineLimUp=f"{(FL - lb)[z5].mean():.1f}", tThreeFineLimHe=f"{el.mean():.1f}", tThreeBaseLimHe=f"{e0.mean():.1f}", tThreeFineGap=f"{(FL - m)[z5].mean():.1f}", tThreeFineGapIn=f"{(FL - m)[near15].mean():.1f}", tThreeFineGapOut=f"{(FL - m)[out].mean():.1f}", tThreeBaseGapOut=f"{(lb - mb)[out].mean():.1f}"); g = (FL - m)[z5].mean(); assert 3 < g < 3.5 and g < .55 * (lb - mb)[z5].mean() and (np.maximum.accumulate(FL[q]) - FL[q]).max() < 1, "text: just above the limit, halved, no peak"
far = (zz >= 20) & (zz <= 38); V.update(tThreeFineColdDown=f"{(F[0] - mb)[far].mean():.1f}", tThreeFineHotDown=f"{(F[1] - mb)[far].mean():.1f}"); V.update(tThreeFineCold=f"{(F[0] - mb)[z5].mean():.1f}", tThreeFineHot=f"{(F[1] - mb)[z5].mean():.1f}", tThreeFineMean=f"{(m - mb)[z5].mean():.1f}", tThreeFineMax=f"{(m - mb)[z5].max():.1f}", tThreeFineStartFar=f"{abs((F[1] - F[0])[far].mean()):.1f}", tThreeFineStartMax=f"{np.abs((F[1] - F[0])[z5]).max():.1f}", tThreeFineHe=f"{e[s].mean():.1f}", tThreeFineRms=f"{np.sqrt(np.mean(e[s] ** 2)):.1f}", tThreeFineBelowLim=f"{(wall('B_base').mean(0) - m)[z5].mean():.1f}")
assert min((x - mb)[far].mean() for x in F) > 2, "text: criterion met by both runs"
assert abs((F[1] - F[0])[far].mean()) < 1, "text: settled on this grid"
V.update({f"tThreeRes{a}": f"{float(r['ratio']):.0f}" if a != "R" else f"{float(r['ratio']):.1f}" for a, r in zip("XRT", csv.DictReader(l for l in open(C / "resolution_A_8MPa.csv") if l[0] != "#"))})
ax[0].set_ylabel("wall temperature [°C]"); h, l = ax[1].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.19), columnspacing=1.2); fig.tight_layout(); fig.savefig(OUT / "figures/direct_schemes.pdf"); plt.close(fig)
# second reference: the cases of Bae et al. at 8 MPa
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.8), sharey=True)
for a, c, g, t in zip(ax, "AB", ("Up", "No"), ("(a) upward flow", "(b) no gravity")):
    T = wall(f"{c}_8MPa"); m = T.mean(0); r = load(root / f"cases/sco2/independent/bae2005_dns_{c}.csv"); z = r["z_over_d"]; i = np.argmax(np.where((zz >= 1) & (zz <= 29), m, 0))
    a.fill_between(zz, T.min(0), T.max(0), color="#0b3c86", alpha=.2, lw=0); a.plot(zz, m, color="#0b3c86", lw=1.5, label="limited")
    a.plot(zz, wall(f"{c}_8MPa_mp5").mean(0), color="#1a9a72", lw=1.5, label="MP5"); a.plot(zz, wall(f"{c}_8MPa_central").mean(0), color="#e8641b", lw=1.5, label="central")
    for k, tag, mk, fc, lab in (("bae", "Bae", "s", "white", "Bae et al."), ("nekrs", "Nek", "^", "#9a9a9a", "Nguyen et al."), ("nemati", "Nem", "D", "#f0b429", "Nemati")):
        w = r[f"T_wall_{k}_c"]; e = np.interp(z, zz, m) - w; a.plot(z, w, mk, ms=3.4, mfc=fc, mec=INK, mew=.8, label=lab); j = np.argmax(w)
        V[f"tThree{tag}Rms{g}"] = f"{np.sqrt(np.mean(e ** 2)):.1f}"; V[f"tThree{tag}Max{g}"] = f"{np.max(np.abs(e)):.1f}"; V[f"tThree{tag}Lim{g}"] = f"{.1 * np.mean(w - 28):.1f}"
        if c == "A": V.update({f"tThree{tag}Peak": f"{w[j]:.0f}", f"tThree{tag}PeakAt": f"{z[j]:.0f}", f"tThree{tag}Drop": f"{w[j] - w[j:].min():.1f}"})
    if c == "A": V.update(tThreeEightPeak=f"{m[i]:.0f}", tThreeEightExcess=f"{m[i] - max(r['T_wall_bae_c'].max(), r['T_wall_nekrs_c'].max()):.0f}", tThreeEightPeakAt=f"{zz[i]:.0f}", tThreeEightDrop=f"{m[i] - m[i:][zz[i:] <= 29].min():.1f}")
    W = [r[f"T_wall_{k}_c"] for k in ("bae", "nekrs", "nemati")]; d = [np.sqrt(np.mean((W[p] - W[q]) ** 2)) for p, q in ((0, 1), (0, 2), (1, 2))]; V[f"tThreeRefLow{g}"] = f"{min(d):.1f}"; V[f"tThreeRefHigh{g}"] = f"{max(d):.1f}"
    if c == "A": V["tThreeEightAboveLow"], V["tThreeEightAboveHigh"] = (f"{m[i] - w:.0f}" for w in (max(w.max() for w in W), min(w.max() for w in W)))
    a.set_xlim(0, 40); a.set_xlabel("$x/D$"); a.set_title(t, loc="left", fontsize=8.5)
def short(name, k):   # a run over 25 diameters, averaged over one diameter
    p = load(C / f"heated_{name}.csv"); z = p["x_over_d"]; w = int(round(.5 / (z[1] - z[0]))); i = np.arange(len(z)); a, b = np.maximum(i - w, 0), np.minimum(i + w + 1, len(z)); S = np.r_[0, np.cumsum(p[f"T_wall_{k}"] - 273.15)]; return np.interp(zz, z, (S[b] - S[a]) / (b - a), right=np.nan)
FC = np.array([short("A_8MPa_fine_central", k) for k in (1, 2)]); s = zz <= 24; ax[0].plot(zz[s], FC.mean(0)[s], color="#e8641b", ls=(0, (1, 1.1)), lw=1.8, label="central, finer grid")
ax[0].set_ylabel("wall temperature [°C]"); h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.13), columnspacing=1.2); ax[0].set_ylim(35, 88); fig.tight_layout(); fig.savefig(OUT / "figures/direct_second.pdf"); plt.close(fig)
p = load(C / "heated_B_central_maxima.csv"); m = np.mean([p[k] for k in p if k != "t_start"], 0) - 273.15; late = m[p["t_start"] >= 420]; V.update(tThreeCenMaxFirst=f"{m[0]:.0f}", tThreeCenMaxLow=f"{late.min():.0f}", tThreeCenMaxHigh=f"{late.max():.0f}"); assert np.ptp(late) < 2.5, "text: settled after 70 time units"
# the failed case with the other two schemes
r = load(root / "cases/sco2/independent/bae2005_dns_A.csv"); z = r["z_over_d"]; lim8 = wall("A_8MPa").mean(0); near = (zz >= 1) & (zz <= 29)
for name, tag in (("mp5", "Mp"), ("central", "Cen")):
    m = wall(f"A_8MPa_{name}").mean(0); i = np.argmax(np.where(near, m, 0)); V.update({f"tThreeEight{tag}Peak": f"{m[i]:.1f}", f"tThreeEight{tag}PeakAt": f"{zz[i]:.0f}", f"tThreeEight{tag}Drop": f"{m[i] - m[i:][zz[i:] <= 29].min():.1f}", f"tThreeEight{tag}Gap": f"{np.max((lim8 - m)[near]):.1f}"})
    for k, ref in (("bae", "Bae"), ("nekrs", "Nek"), ("nemati", "Nem")): V[f"tThreeEight{tag}Rms{ref}"] = f"{np.sqrt(np.mean((np.interp(z, zz, m) - r[f'T_wall_{k}_c']) ** 2)):.1f}"
V["tThreeEightCenLower"] = f"{lim8[near].max() - wall('A_8MPa_central').mean(0)[near].max():.1f}"; V["tThreeEightLimPeak"] = f"{lim8[near].max():.1f}"; V["tThreeEightRefLow"], V["tThreeEightRefHigh"] = (f"{f(r[f'T_wall_{k}_c'].max() for k in ('bae', 'nekrs', 'nemati')):.1f}" for f in (min, max))
p = {a["run"]: float(a["volume_fraction"]) for a in csv.DictReader(open(C / "cold_fraction.csv"))}; cold = [100 * p[k] for k in p if k.endswith("central")]; V.update(tThreeColdLow=f"{min(cold):.0f}", tThreeColdHigh=f"{max(cold):.0f}", tThreeColdEight=f"{100 * p['heated_A_8MPa_central']:.0f}")
# constant density (He's case D), limited and central; the same two schemes without gravity and with the density varying
h = load(root / "cases/sco2/independent/he2021_dns_D.csv"); dl, dc = wall("D").mean(0), wall("D_central").mean(0); s = (zz >= 5) & (zz <= 38)
for m, tag in ((dl, "Lim"), (dc, "Cen")): e = np.interp(h["z_over_d"], zz, m) - h["T_wall_c"]; V.update({f"tThreeD{tag}Rms": f"{np.sqrt(np.mean(e ** 2)):.1f}", f"tThreeD{tag}Low": f"{e.min():.1f}", f"tThreeD{tag}High": f"{e.max():.1f}"}); assert e.min() > 0, "text: hotter everywhere"
V["tThreeDGap"] = f"{np.mean((dl - dc)[s]):.1f}"; V["tThreeBGap"] = f"{np.mean((wall('B_base').mean(0) - wall('B_base_central').mean(0))[s]):.1f}"
# why the schemes differ: tests without gravity on the coarser grid, two copies each (means over 5 to 38 diameters)
p = load(C / "heated_B_coarse_tests.csv"); z = p["x_over_d"]; w = int(round(.5 / (z[1] - z[0]))); i = np.arange(len(z)); a, b = np.maximum(i - w, 0), np.minimum(i + w + 1, len(z)); z5 = (zz >= 5) & (zz <= 38)
def test(k): S = np.r_[0, np.cumsum((p[k + "_1"] + p[k + "_2"]) / 2 - 273.15)]; return np.interp(zz, z, (S[b] - S[a]) / (b - a))
lim, cen = test("limited"), test("central"); gap = (lim - cen)[z5].mean(); V["tThreeWhyGap"] = f"{gap:.1f}"; he = load(root / "cases/sco2/independent/he2021_dns_B.csv"); s = (he["z_over_d"] >= 5) & (he["z_over_d"] <= 38); below = []
for k, tag in (("coldflat", "Cold"), ("rhoonly", "Rho"), ("rhoconst", "Other")): V[f"tThreeWhy{tag}"] = f"{(test('limited_' + k) - test('central_' + k))[z5].mean():.1f}"
for k, tag in (("guarded_0p05", "Hi"), ("guarded_0p005", "Lo")): g = test(k); V[f"tThreeWhyGuard{tag}"] = f"{(g - cen)[z5].mean():.1f}"; V[f"tThreeWhyShare{tag}"] = f"{100 * (lim - g)[z5].mean() / gap:.0f}"; below.append((he["T_wall_c"] - np.interp(he["z_over_d"], zz, g))[s].mean()); assert (lim - g)[z5].mean() > 2 * gap / 3, "text: criterion met"
q8 = {r["scheme"]: r for r in csv.DictReader(l for l in open(C / "cold_fraction_coarse.csv") if l[0] != "#")}; V.update(tThreeWhyBelowLow=f"{min(below):.1f}", tThreeWhyBelowHigh=f"{max(below):.1f}", tThreeWhyColdCen=f"{100 * float(q8['central']['volume_fraction']):.0f}", tThreeWhyHeat=f"{max(float(q8[k]['heat_lost']) for k in q8):.2f}"); assert max(float(q8[k]["volume_fraction"]) for k in q8 if k[0] == "g") < 1e-5, "text: less than 0.001% of the volume"
# the coarser grid refined in some directions only (columns already averaged over one diameter)
p = load(C / "heated_B_directions.csv")
for s, tag, ref in (("limited", "Lim", lim), ("central", "Cen", cen)):
    full = (wall("B_base" if s == "limited" else "B_base_central").mean(0) - ref)[z5].mean(); V[f"tThreeDirAll{tag}"] = f"{full:.1f}"
    for d, t in (("x", "X"), ("theta", "T"), ("r", "R"), ("x_theta", "XT")): q = [p[k] for k in p if k.startswith(f"{s}_{d}_") and k[len(f"{s}_{d}_"):].isdigit()]; g = (np.interp(zz, p["x_over_d"], np.mean(q, 0)) - 273.15 - ref)[z5].mean(); V[f"tThreeDir{t}{tag}"] = f"{g:.1f}"; V[f"tThreeDirShare{t}{tag}"] = f"{100 * g / full:.0f}"
assert float(V["tThreeDirXLim"]) > 0 > float(V["tThreeDirTLim"]) and abs(float(V["tThreeDirShareRCen"])) < 10 and abs(float(V["tThreeDirShareRLim"])) < 10, "text: which directions matter"
# the same grid with the enthalpy alone on cells half as long and half as wide (hgrid=2)
t = load(root / "cases/sco2/independent/co2_8p57MPa.csv"); V["tThreePrMax"] = f"{(t['cp'] * t['mu'] / t['k']).max():.0f}"
hl, hc = wall("B_coarse_enthalpy_limited").mean(0), wall("B_coarse_enthalpy_central").mean(0); g2 = (hl - hc)[z5].mean(); full = (wall("B_base").mean(0) - wall("B_base_central").mean(0))[z5].mean()
V.update(tThreeHgLim=f"{(lim - hl)[z5].mean():.1f}", tThreeHgCen=f"{(hc - cen)[z5].mean():.1f}", tThreeHgGap=f"{g2:.1f}", tThreeHgFull=f"{full:.1f}", tThreeHgFine=f"{(wall('B_fine_central').mean(0) - hc)[z5].mean():.1f}"); assert (lim - hl)[z5].mean() > 0 < (hc - cen)[z5].mean() and g2 < gap / 4 and full > gap / 2, "text: the enthalpy alone finer"
# the failed case with the limited scheme on a finer grid (a pipe of 25 diameters)
p = load(C / "heated_A_8MPa_fine.csv"); z = p["x_over_d"]; w = int(round(.5 / (z[1] - z[0]))); i = np.arange(len(z)); a, b = np.maximum(i - w, 0), np.minimum(i + w + 1, len(z)); S = np.r_[0, np.cumsum(p["T_wall_1"] - 273.15)]; m = np.interp(zz, z, (S[b] - S[a]) / (b - a)); q = (zz >= 2) & (zz <= 23); i = np.argmax(np.where(q, m, 0)); d = (m - lim8)[q]
V.update(tThreeEightFinePeak=f"{m[i]:.1f}", tThreeEightFineAt=f"{zz[i]:.0f}", tThreeEightFineRms=f"{np.sqrt(np.mean(d ** 2)):.1f}", tThreeEightFineMax=f"{np.abs(d).max():.1f}", tThreeEightFineNem=f"{m[i] - r['T_wall_nemati_c'].max():.0f}"); assert abs(m[i] - lim8[near].max()) < 1, "text: criterion, the grid is not the cause"
# the same with central differences, two runs: copy 1 from a cold start, copy 2 from a hot one
fine, m = m, FC.mean(0); c8 = wall("A_8MPa_central").mean(0); pk = lambda v: np.where(q, v, 0).max(); i = np.argmax(np.where(q, m, 0)); R8 = {k: r[f"T_wall_{k}_c"].max() for k in ("bae", "nekrs", "nemati")}
V.update(tThreeEightFineCenPeak=f"{pk(m):.1f}", tThreeEightFineCenAt=f"{zz[i]:.0f}", tThreeEightFineCenUp=f"{pk(m) - pk(c8):.1f}", tThreeEightFineCenMean=f"{(m - c8)[q].mean():.1f}", tThreeEightFineCenStart=f"{np.sqrt(np.mean((FC[0] - FC[1])[q] ** 2)):.1f}", tThreeEightFineGap=f"{pk(fine) - pk(m):.1f}", tThreeEightFineGapMean=f"{(fine - m)[q].mean():.1f}", tThreeEightBaseGapMean=f"{(lim8 - c8)[q].mean():.1f}", tThreeEightFineCenNem=f"{pk(m) - R8['nemati']:.1f}", tThreeEightFineCenLowEx=f"{pk(m) - R8['nekrs']:.1f}", tThreeEightFineCenHighEx=f"{pk(m) - R8['bae']:.1f}", tThreeEightPeakLimit=f"{.1 * (max(R8['bae'], R8['nekrs']) - 28):.1f}")
assert all(pk(m) - R8[k] > .1 * (R8[k] - 28) for k in ("bae", "nekrs")) and pk(m) - R8["nemati"] <= .1 * (R8["nemati"] - 28) and abs(pk(FC[0]) - pk(FC[1])) < .5, "text: peak height on the finer grid"
# the case without gravity at 8 MPa with the other two schemes
r = load(root / "cases/sco2/independent/bae2005_dns_B.csv"); z = r["z_over_d"]; m0 = wall("B_8MPa").mean(0)
for m, tag in ((m0, "Lim"), (wall("B_8MPa_mp5").mean(0), "Mp"), (wall("B_8MPa_central").mean(0), "Cen")):
    for k, ref in (("bae", "Bae"), ("nekrs", "Nek"), ("nemati", "Nem")): w = r[f"T_wall_{k}_c"]; e = np.sqrt(np.mean((np.interp(z, zz, m) - w) ** 2)); V[f"tThreeNoEight{tag}{ref}"] = f"{e:.2f}" if ref == "Bae" and tag != "Cen" else f"{e:.1f}"; V[f"tThreeNoEightLimit{ref}"] = f"{.1 * np.mean(w - 28):.2f}" if ref == "Bae" else f"{.1 * np.mean(w - 28):.1f}"; V[f"ok{tag}{ref}"] = e <= .1 * np.mean(w - 28)
assert [V.pop(f"ok{a}{b}") for a in ("Lim", "Mp", "Cen") for b in ("Bae", "Nek", "Nem")] == [True, True, False, False, True, False, False, False, True], "text: which criteria are met"
d = m0 - wall("B_8MPa_central").mean(0); V["tThreeNoEightGap"] = f"{d[near].mean():.0f}"; V["tThreeNoEightGapMax"] = f"{d[(zz >= 1) & (zz <= 38)].max():.0f}"; V["tThreeNoEightMpRms"] = f"{np.sqrt(np.mean((m0 - wall('B_8MPa_mp5').mean(0))[near] ** 2)):.1f}"
# density of the fluid colder than the inlet held at the inlet value, central differences, main grid
f = wall("A_8MPa_central_coldflat").mean(0); V["tThreeFlatPeak"] = f"{f[near].max() - wall('A_8MPa_central').mean(0)[near].max():.1f}"; V["tThreeFlatB"] = f"{(wall('B_central_coldflat').mean(0) - wall('B_base_central').mean(0))[(zz >= 5) & (zz <= 38)].mean():.1f}"
# length of the heated pipe, failed case: 30 and 40 diameters, over 5 to 25
d = (wall("A_8MPa_30D") - wall("A_8MPa_40D"))[:, (zz >= 5) & (zz <= 25)]; V["tThreeLenRms"] = f"{np.sqrt(np.mean(d ** 2, 1)).max():.1f}"; V["tThreeLenMax"] = f"{np.abs(d).max():.1f}"
# checks of the method: a time step about three times smaller (coarser grid), and the heat transfer with constant properties (those of CO2 at 8 MPa and 301.15 K)
for c, g in (("A", "Up"), ("B", "No")):
    d = (wall(f"{c}_coarse_small_dt").mean(0) - wall(f"{c}_coarse").mean(0))[(zz >= 5) & (zz <= 29)]; V[f"tThreeStep{g}"] = f"{np.sqrt(np.mean(d ** 2)):.1f}"; assert np.sqrt(np.mean(d ** 2)) < .5, "text: less than 0.5 K"
k_c, cp_c, pr, re_d, nu_nemati = .08076693651, 4264.614443, 3.230, 2 * 2681.2, 33.5   # last: Nemati (2016), Fig. 4.14a at 15 to 20 diameters, read by eye
ff = (.79 * np.log(re_d) - 1.64) ** -2; nu_g = ff / 8 * (re_d - 1000) * pr / (1 + 12.7 * np.sqrt(ff / 8) * (pr ** (2 / 3) - 1)); nus = []
for name, tag in (("koren", "Lim"), ("mp5", "Mp"), ("central", "Cen")):
    p = load(C / f"constant_properties_{name}.csv"); s = (p["x_over_d"] >= 15) & (p["x_over_d"] < 20); n = sum(k.startswith("T_wall_") for k in p)
    nu = np.mean([np.mean((30870 * 2e-3 / k_c / (p[f"T_wall_{j}"] - 301.15 - p[f"h_bulk_{j}"] * 1e5 / cp_c))[s]) for j in range(1, n + 1)]); nus.append(nu); V[f"tThreeNu{tag}"] = f"{nu:.1f}"
V.update(tThreeNuNem=f"{nu_nemati:.1f}", tThreeNuGn=f"{nu_g:.1f}", tThreeNuOverNem=f"{100 * (nus[0] / nu_nemati - 1):.0f}", tThreeNuOverGn=f"{100 * (nus[0] / nu_g - 1):.0f}"); assert min(nus) > max(nu_nemati, nu_g), "text: stronger than both references"
# heat flux next to the hot wall, split into turbulence, mean flow and conduction (near_wall_flux.py)
W = {}; worst = 0
for q in csv.DictReader(l for l in open(C / "near_wall_flux.csv") if l[0] != "#"): W.setdefault((q["run"].rsplit("_", 1)[0], int(q["x_over_d"]), float(q["wall_distance"])), []).append([float(q[k]) for k in ("turbulent", "conduction")]); worst = max(worst, abs(float(q["residual"])))
Zs, Ys = (5, 10, 20, 30, 38), (.01, .02, .03, .05); W = {k: np.array(v) for k, v in W.items()}; dm, df = ({(z, y): W[f"B_{g}_central", z, y][:, 0].mean() - W[f"B_{g}_limited", z, y][:, 0].mean() for z in Zs for y in Ys} for g in ("main", "fine"))
for g, t in (("main", "M"), ("fine", "F")):
    for k, u in (("limited", "Lim"), ("central", "Cen")): a = W[f"B_{g}_{k}", 30, .02].mean(0); V.update({f"tThreeFlux{t}Tur{u}": f"{100 * a[0]:.0f}", f"tThreeFlux{t}Con{u}": f"{100 * a[1]:.0f}"})
V.update(tThreeFluxRes=f"{100 * worst:.1f}", tThreeFluxSmaller=f"{sum(df[k] < dm[k] for k in dm)}", tThreeFluxAll=f"{len(dm)}")
assert all(W[f"B_{g}_central", z, y][:, 0].min() > W[f"B_{g}_limited", z, y][:, 0].max() for g in ("main", "fine") for z in Zs for y in Ys), "text: lower with the limited scheme in every run"
assert all(W["A_main_central", z, .02][:, 0].min() > W["A_main_limited", z, .02][:, 0].max() for z in Zs[:-1]) and W["A_main_central", 38, .02][:, 0].mean() < W["A_main_limited", 38, .02][:, 0].mean(), "text: upward flow, up to 30 diameters"
# mean radial profiles at five sections, four copies each (mean_profiles.py)
P = {}
for q in csv.DictReader(l for l in open(C / "mean_profiles.csv") if l[0] != "#"): P.setdefault((q["case"], float(q["x_over_d"])), []).append([float(q[k]) for k in ("r_over_R", "ux", "T", "shear", "shear_min", "shear_max")])
P = {k: np.array(v).T for k, v in P.items()}; Xs = sorted({k[1] for k in P}); cols = ["#c6dbef", "#6baed6", "#2171b5", "#08519c", "#08306b"]
fig, ax = plt.subplots(2, 2, figsize=(6.5, 4.4), sharex=True)
for j, (c, lab) in enumerate((("A", "upward flow"), ("B", "no gravity"))):
    for x, col in zip(Xs, cols):
        r, u, T, sh, lo, hi = P[c, x]; ax[0, j].plot(r, u, color=col, lw=1.4, label=f"$x/D={x:g}$"); ax[1, j].plot(r, 1e3 * sh, color=col, lw=1.4); ax[1, j].fill_between(r, 1e3 * lo, 1e3 * hi, color=col, alpha=.18, lw=0)
    ax[0, j].set_title(f"({'ab'[j]}) {lab}: mean velocity", loc="left"); ax[1, j].set_title(f"({'cd'[j]}) {lab}: turbulent shear stress", loc="left"); ax[1, j].axhline(0, color=REF, lw=.6); ax[1, j].set_xlabel("$r/R$")
ax[0, 0].set_ylabel(r"$\bar u_x/U_b$"); ax[1, 0].set_ylabel(r"$10^3\,\overline{\rho u_r'' u_x''}/(\rho_{in}U_b^2)$"); ax[0, 0].legend(loc="lower left", ncol=1); ax[0, 0].set_xlim(0, 1)
for a in ax[0]: a.set_ylim(0, 1.6)
lo_, hi_ = min(ax[1, 0].get_ylim()[0], ax[1, 1].get_ylim()[0]), max(ax[1, 0].get_ylim()[1], ax[1, 1].get_ylim()[1])
for a in ax[1]: a.set_ylim(lo_, hi_)
fig.tight_layout(); fig.savefig(OUT / "figures/direct_profiles.pdf"); plt.close(fig)
off = [x for x in Xs if P["A", x][1].argmax() > 0]; peak = lambda c, x: P[c, x][3].max()
V.update(tThreeProfOff=f"{off[0]:g}", tThreeProfShearTw=f"{100 * np.abs(P['A', 20][3]).max() / peak('B', 20):.0f}", tThreeProfShearB=f"{100 * peak('B', 38) / peak('B', 2):.0f}", tThreeProfUmax=f"{P['A', 38][0][P['A', 38][1].argmax()]:.2f}")
assert off == [x for x in Xs if x >= 20] and all(P["B", x][1].argmax() == 0 for x in Xs), "text: velocity maximum off the axis from x/D=20 in upward flow only"
assert all(P["A", x][3][P["A", x][0] > .9].max() > 2 * P["A", 20][3][P["A", 20][0] > .9].max() for x in (30, 38)), "text: the positive maximum next to the wall grows downstream"
assert P["A", 20][3][P["A", 20][0] > .9].max() > 0 and P["A", 20][3].min() < 0, "text: at x/D=20 already slightly negative inside and positive next to the wall"
assert P["A", 30][3].min() < 0 and all(P["B", x][3].min() > -1e-5 for x in Xs), "text: shear stress negative over part of the radius in upward flow only"
# mass flux of the direct simulation, which is given the Reynolds number of He's case instead of the mass flux
tb = load(root / "cases/sco2/independent/co2_8p57MPa.csv"); mu_in = np.interp(301.15, tb["T"], tb["mu"]); V["tThreeGDiff"] = f"{100 * (5234 * mu_in / 2e-3 / 167 - 1):.1f}"
(OUT / "pipe3d_values.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{\\ensuremath{{{v}}}}}\n" for k, v in sorted(V.items()))); print("\n".join(f"{k}={v}" for k, v in sorted(V.items())))
