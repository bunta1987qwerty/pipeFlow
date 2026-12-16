#!/usr/bin/env python3
"""Interpolate a pipe3d checkpoint to another grid (trilinear, respecting the staggering); pipe3d's first pressure solve restores continuity.
A heated pipe starts with p = 0: its stored pressure belongs to the last RK3 sub-step, whose mean gradient (up to 15 at 40 D, t = 190) cancels only over a whole step,
and interpolating it to another grid made the first step blow up. The projection rebuilds p at once.
regrid.py OUT.ckpt B_OUT NR NT  FILE:DOMAIN:B_IN:LX_IN:NX_OUT[:LX_OUT] ...   one spec per output domain (generator first, then heated pipe)."""
import os, struct, sys, numpy as np
def grid(nr, b):
    j = np.arange(nr + 1); rf = np.tanh(b * j / nr) / np.tanh(b) if b > 0 else j / nr; c = 0.5 * (rf[1:] + rf[:-1]); return rf, np.r_[-c[0], c, 2 - c[-1]]
def read(f, dom):
    with open(f, "rb") as s:
        for d in range(dom + 1):
            nx, nr, nt = struct.unpack("3i", s.read(12)); t, = struct.unpack("d", s.read(8)); n = (nx + 3) * (nr + 2) * (nt + 2)
            if d < dom: s.seek(5 * 8 * n, 1); continue
            return t, nx, nr, nt, [np.fromfile(s, count=n).reshape(nx + 3, nr + 2, nt + 2) for _ in range(5)]
def lin(a, x, xn, ax):
    i = np.clip(np.searchsorted(x, xn) - 1, 0, len(x) - 2); w = np.clip((xn - x[i]) / (x[i + 1] - x[i]), 0, 1); s = [1] * 3; s[ax] = -1; w = w.reshape(s)
    return np.take(a, i, ax) * (1 - w) + np.take(a, i + 1, ax) * w
out, bo, nr2, nt2 = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
geo = [float((lambda p: p[5] if len(p) > 5 else p[3])(q.split(":"))) for q in sys.argv[5:]]; open(out + ".geo", "w").write(" ".join(map(repr, geo + [0.0] * (2 - len(geo)) + [bo])) + "\n")   # generator length, pipe length, clustering: pipe3d refuses other values
with open(out, "wb") as o:
    for spec in sys.argv[5:]:
        p = spec.split(":"); t, nx, nr, nt, F = read(p[0], int(p[1])); Lx = float(p[3]); nx2 = int(p[4]); L2 = float(p[5]) if len(p) > 5 else Lx
        (f1, c1), (f2, c2) = grid(nr, float(p[2])), grid(nr2, bo); o.write(struct.pack("3i", nx2, nr2, nt2) + struct.pack("d", t))
        for q, a in enumerate(F):   # Gx Gr Gt h p
            sx, st = (0 if q == 0 else 0.5), (0 if q == 2 else 0.5)   # offset of index 0 from the cell's left face
            X = (np.arange(-1, nx + 2) + sx) * Lx / nx; T = (np.arange(-1, nt + 1) + st) * 2 * np.pi / nt; Xn = (np.arange(-1, nx2 + 2) + sx) * L2 / nx2; Tn = (np.arange(-1, nt2 + 1) + st) * 2 * np.pi / nt2
            if L2 > Lx: Xn = Xn % Lx   # longer periodic pipe: repeat the field (L2 a multiple of Lx); the noise below makes the copies diverge
            a = a[:nx + 2] if q else a; X = X[:a.shape[0]]   # plane nx+1 is only defined for Gx
            if q == 1: R, Rn, a = f1, np.r_[0, f2], a[:, 1:]          # Gr on r-faces: index 0 is the axis
            else: R, Rn = c1, c2
            Tn = np.where(Tn < T[0], Tn + 2 * np.pi, np.where(Tn > T[-1], Tn - 2 * np.pi, Tn)); b = lin(lin(lin(a, X, Xn, 0), R, Rn, 1), T, Tn, 2); amp = float(os.environ.get("NOISE", 0.04 if L2 > Lx else 0)); b = b * (1 + amp * (np.random.default_rng(q + 10 * int(os.environ.get("SEED", 0))).random(b.shape) - 0.5)) if amp and q < 3 else b
            b = b * 0 if q == 4 and F[3].any() else b   # heated pipe: see the note at the top
            b.astype("f8").tofile(o)
        print(f"{spec}: {nx}x{nr}x{nt} -> {nx2}x{nr2}x{nt2}, t = {t:.2f}, L {Lx} -> {L2}")
