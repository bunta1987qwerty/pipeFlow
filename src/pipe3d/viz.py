#!/usr/bin/env python3
"""Pictures of instantaneous heated-pipe fields. viz.py OUTDIR NAME=FILE.npz ...   (files from viz_extract.py; needs numpy, matplotlib, and pyvista for the Q-criterion)
Every panel of a quantity has one colour range for all runs. Lengths in D, velocity in the inlet bulk velocity U, vorticity in U/R."""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap as M
SEQ = M.from_list("b", ["#f4f9ff", "#9dc8f7", "#338ced", "#1757ac", "#07203f"]); HOT = M.from_list("o", ["#fff8f2", "#fbc49e", "#f47230", "#a83f0a", "#3d1402"]); DIV = M.from_list("d", ["#0e3d7e", "#338ced", "#efefef", "#ec4647", "#7d1213"])
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#999999", "text.color": "#191919", "axes.labelcolor": "#444444", "xtick.color": "#666666", "ytick.color": "#666666"})
out = sys.argv[1]; runs = [a.split("=", 1) for a in sys.argv[2:]]
class F:
    def __init__(s, f):
        z = np.load(f); s.ux, s.ur, s.ut, s.T = (z[k].astype("f8") for k in ("ux", "ur", "ut", "T")); s.T -= 273.15; s.t, b, L = float(z["t"]), float(z["b"]), float(z["L"]); nx, nr, nt = s.ux.shape
        s.rf = np.tanh(b * np.arange(nr + 1) / nr) / np.tanh(b); s.r = .5 * (s.rf[1:] + s.rf[:-1]); s.x = (np.arange(nx) + .5) * L / nx; s.dx = L / nx; s.th = (np.arange(nt) + .5) * 2 * np.pi / nt; s.xf = np.arange(nx + 1) * s.dx; s.thf = np.arange(nt + 1) * 2 * np.pi / nt
        r = s.r[None, :, None]; X = lambda a: np.gradient(a, s.dx, axis=0); R = lambda a: np.gradient(a, s.r, axis=1); H = lambda a: (np.roll(a, -1, 2) - np.roll(a, 1, 2)) / (4 * np.pi / nt) / r
        A = [[X(s.ux), R(s.ux), H(s.ux)], [X(s.ur), R(s.ur), H(s.ur) - s.ut / r], [X(s.ut), R(s.ut), H(s.ut) + s.ur / r]]
        s.wt = A[1][0] - A[0][1]; s.w = np.sqrt((A[2][1] - A[1][2]) ** 2 + (A[0][2] - A[2][0]) ** 2 + s.wt ** 2); s.Q = -.5 * sum(A[i][j] * A[j][i] for i in range(3) for j in range(3))
        # wall: one-sided slope of u_x and the near-wall plane
        s.near = int(np.argmin(abs(1 - s.r - 15 / 180)))   # y+ about 15 in the unheated pipe (Re_tau 180)
f = {n: F(p) for n, p in runs}; names = list(f)
for n in names: print(n, "t %.2f  u_x %.2f..%.2f  T %.1f..%.1f C  |w| max %.0f  w_theta 1/99%% %.1f %.1f  Q 99%% %.2f" % (f[n].t, f[n].ux.min(), f[n].ux.max(), f[n].T.min(), f[n].T.max(), f[n].w.max(), *np.percentile(f[n].wt, [1, 99]), np.percentile(f[n].Q, 99)))
def plane(ax, s, a, **k):   # lengthwise cut through the axis: theta = 0 above, pi below
    m = a.shape[2]; up, dn = a[:, :, 0], a[:, :, m // 2]; return ax.pcolormesh(s.xf / 2, np.r_[-s.rf[::-1], s.rf[1:]] / 2, np.concatenate([dn[:, ::-1], up], 1).T, rasterized=True, **k)
um = max(np.percentile(s.ux, 99.9) for s in f.values()); Tm = max(np.percentile(s.T, 99.9) for s in f.values()); q = [("ux", "streamwise velocity u/U", SEQ, 0, um), ("T", "temperature (°C)", HOT, 28, Tm), ("w", "vorticity magnitude (U/R)", SEQ, 0, 12)]
for tag, x0, x1, asp in (("full", 0, f[names[0]].x[-1] / 2, None), ("zoom", 16, 26, 1)):
    fig, ax = plt.subplots(len(q) * len(f), 1, figsize=(14, 1.45 * len(q) * len(f)), sharex=True, layout="constrained")
    for i, (k, lab, cm, lo, hi) in enumerate(q):
        for j, n in enumerate(names):
            a = ax[i * len(f) + j]; im = plane(a, f[n], getattr(f[n], k), cmap=cm, vmin=lo, vmax=hi); a.set_xlim(x0, x1); a.set_yticks([-.5, 0, .5]); a.set_title(f"{n}, t = {f[n].t:.1f}: {lab}", loc="left", fontsize=9); a.set_ylabel("r/D")
            if asp: a.set_aspect(asp)
        fig.colorbar(im, ax=ax[i * len(f):(i + 1) * len(f)], pad=.01, aspect=14)
    ax[-1].set_xlabel("distance along the pipe z/D, heated from z = 0; flow from left to right" + ("" if asp else "; height stretched about 3.5 times")); fig.savefig(f"{out}/slice_{tag}.png", dpi=130); plt.close(fig)
pos = [2, 10, 20, 30, 38]; fig, ax = plt.subplots(2 * len(f), len(pos), figsize=(12.5, 4.9 * len(f)), layout="constrained")
for i, (k, lab, cm, lo, hi) in enumerate(q[:2]):
    for j, n in enumerate(names):
        for m, z in enumerate(pos):
            s = f[n]; a = ax[i * len(f) + j, m]; c = getattr(s, k)[int(z * 2 / s.dx)]; TH, R = np.meshgrid(s.thf, s.rf); im = a.pcolormesh(R * np.cos(TH), R * np.sin(TH), c, cmap=cm, vmin=lo, vmax=hi, rasterized=True); a.set_aspect(1); a.set_xticks([]); a.set_yticks([]); [p.set_visible(False) for p in a.spines.values()]; a.set_title(f"z/D = {z}", fontsize=9)
            if m == 0: a.set_ylabel(f"{n}\n{lab}", fontsize=9)
    fig.colorbar(im, ax=ax[i * len(f):(i + 1) * len(f)], pad=.01, aspect=25)
fig.savefig(f"{out}/sections.png", dpi=110); plt.close(fig)
fig, ax = plt.subplots(2 * len(f), 1, figsize=(14, 1.9 * 2 * len(f)), sharex=True, layout="constrained")   # unrolled cylinder near the wall
for i, (k, lab, cm, lo, hi) in enumerate([("ux", "u/U at 0.083 R from the wall", SEQ, 0, 1.3), ("T", "temperature (°C) in the cells next to the wall", HOT, 28, Tm + 2)]):
    for j, n in enumerate(names):
        s = f[n]; a = ax[i * len(f) + j]; im = a.pcolormesh(s.xf / 2, s.thf * 180 / np.pi, getattr(s, k)[:, s.near if k == "ux" else -1].T, cmap=cm, vmin=lo, vmax=hi, rasterized=True); a.set_yticks([0, 180, 360]); a.set_ylabel("angle (°)"); a.set_title(f"{n}, t = {s.t:.1f}: {lab}", loc="left", fontsize=9)
    fig.colorbar(im, ax=ax[i * len(f):(i + 1) * len(f)], pad=.01, aspect=20)
ax[-1].set_xlabel("distance along the pipe z/D"); fig.savefig(f"{out}/wall_map.png", dpi=130); plt.close(fig)
try: import pyvista as pv
except ImportError: sys.exit("pyvista is not installed: no Q-criterion picture")
pv.OFF_SCREEN = True; FILL = .05; z0, z1 = 14, 26   # threshold: the vortices fill 5% of the volume of the whole pipe, for each run by itself
for j, n in enumerate(names):
    s = f[n]; V = (s.r * np.diff(s.rf))[None, :, None] * np.ones_like(s.Q); o = np.argsort(s.Q, axis=None)[::-1]; c = np.cumsum(V.ravel()[o]); Q0 = s.Q.ravel()[o[np.searchsorted(c, FILL * c[-1])]]
    a, b = np.searchsorted(s.x / 2, [z0, z1]); print(n, "5%% fill: Q = %.3f (U/R)^2; in z/D %d to %d the fill is %.1f%%" % (Q0, z0, z1, 100 * V[a:b][s.Q[a:b] > Q0].sum() / V[a:b].sum()))
    th = np.r_[s.th, s.th[0] + 2 * np.pi]; w = lambda v: np.concatenate([v[a:b], v[a:b, :, :1]], 2); X, R, TH = np.meshgrid(s.x[a:b] / 2, s.r / 2, th, indexing="ij"); g = pv.StructuredGrid(X, R * np.cos(TH), R * np.sin(TH))
    for k in ("Q", "T", "ux"): g[k] = w(getattr(s, k)).ravel(order="F")
    p = pv.Plotter(window_size=(1800, 1000)); p.set_background("#191919"); p.enable_anti_aliasing("ssaa")
    p.add_mesh(g.contour([Q0], scalars="Q"), scalars="ux", cmap=M.from_list("v", ["#1757ac", "#519ced", "#efefef", "#f47230", "#a83f0a"]), clim=(0.2, 1.8), smooth_shading=True, specular=.3, specular_power=15, scalar_bar_args={"title": "streamwise velocity u/U", "color": "#efefef", "n_labels": 5, "fmt": "%.1f", "title_font_size": 22, "label_font_size": 20, "position_x": .62, "width": .34, "height": .07, "position_y": .03})
    p.add_mesh(pv.Cylinder(center=((z0 + z1) / 2, 0, 0), direction=(1, 0, 0), radius=.5, height=z1 - z0, capping=False, resolution=120), color="#9c9c9c", opacity=.07)
    p.add_text(f"{n}, t = {s.t:.1f}. Vortices: Q > {Q0:.2f} (U/R)^2, 5% of the whole pipe's volume. Shown: z/D {z0} to {z1}, flow away from the viewer", font_size=12, color="#efefef")
    p.camera_position = [(z0 - 1.9, -1.9, 1.35), (z0 + 2.6, 0, -.05), (0, 0, 1)]; p.camera.view_angle = 30; p.screenshot(f"{out}/q3d_{'AB'[j] if len(names) == 2 else j}.png"); p.close()
