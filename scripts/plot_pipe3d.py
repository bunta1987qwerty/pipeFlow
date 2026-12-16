#!/usr/bin/env python3
"""Figure and values of the direct simulation in the pipe-flow paper (reads cases/pipe3d and the published data; writes papers/pipe/figures/direct_simulation.pdf and papers/pipe/pipe3d_values.tex)."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
root = Path(__file__).resolve().parents[1]; C = root / "cases/pipe3d"; OUT = root / "papers/pipe"; INK, REF, V = "#222222", "#8c8c8c", {}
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
    runs[c] = m; V[f"tThreeRms{g}"] = f"{np.sqrt(np.mean(e[s] ** 2)):.1f}"; V[f"tThreeErrMax{g}"] = f"{e[s][np.argmax(np.abs(e[s]))]:.1f}"; V[f"tThreeErrAt{g}"] = f"{he['z_over_d'][s][np.argmax(np.abs(e[s]))]:.0f}"; V[f"tThreeScatter{g}"] = f"{np.mean(T.std(0, ddof=1)):.1f}"
    ax[2].fill_between(zz, T.min(0), T.max(0), color=col, alpha=.2, lw=0); ax[2].plot(zz, m, color=col, ls=ls, lw=1.5, label=f"present, {lab}"); ax[2].plot(he["z_over_d"], he["T_wall_c"], "o" if c == "A" else "s", ms=3.6, mfc="white", mec=col, mew=1, label=f"He, {lab}")
    if c == "A":
        i = np.argmax(np.where((zz >= 1) & (zz <= 38), m, 0)); j = np.argmax(he["T_wall_c"]); V.update(tThreePeak=f"{m[i]:.1f}", tThreePeakAt=f"{zz[i]:.0f}", tThreeDrop=f"{m[i] - m[i:].min():.1f}", tThreePeakHe=f"{he['T_wall_c'][j]:.1f}", tThreePeakAtHe=f"{he['z_over_d'][j]:.0f}", tThreeDropHe=f"{he['T_wall_c'][j] - he['T_wall_c'][j:].min():.1f}")
ax[2].set_xlim(0, 40); ax[2].set_xlabel("$x/D$"); ax[2].set_ylabel("wall temperature [°C]"); ax[2].legend(loc="lower right", ncol=2)
for a, l, t in zip(ax, "abc", ("unheated: mean velocity", "unheated: fluctuations", "heated CO$_2$")): a.set_title(f"({l}) {t}", loc="left", fontsize=8.5)
fig.tight_layout(); fig.savefig(OUT / "figures/direct_simulation.pdf"); plt.close(fig)
(OUT / "pipe3d_values.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{\\ensuremath{{{v}}}}}\n" for k, v in sorted(V.items()))); print("\n".join(f"{k}={v}" for k, v in sorted(V.items())))
