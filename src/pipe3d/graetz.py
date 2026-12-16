#!/usr/bin/env python3
"""Local Nusselt number of laminar pipe flow with uniform heat flux from z = 0 (parabolic profile, constant properties, no axial conduction), solved here independently of pipe3d. graetz.py OUT_heat.csv RE_RADIUS PR"""
import csv, sys, numpy as np
R = list(csv.DictReader(open(sys.argv[1]))); col = lambda k: np.array([float(q[k]) for q in R]); z, Nu, f = col("z_over_d"), col("Nu"), col("f"); Re = float(sys.argv[2]); Pe = Re * float(sys.argv[3])
n = 300; e = np.tanh(2 * np.linspace(0, 1, n + 1)) / np.tanh(2); r = .5 * (e[1:] + e[:-1]); V = r * np.diff(e); u = 2 * (1 - r * r); T = np.zeros(n); a = np.zeros(n); c = np.zeros(n); a[1:] = e[1:-1] / np.diff(r); c[:-1] = a[1:]
x, X, N = 0.0, [], []
while x < 2.2 * z[-1]:
    dx = min(1e-5 * 1.03 ** len(X), .04); w = u * V * Pe / dx; b = w + a + c; d = w * T; d[-1] += 1; b = b.copy()
    for j in range(1, n): m = a[j] / b[j - 1]; b[j] -= m * c[j - 1]; d[j] += m * d[j - 1]
    T = d / b
    for j in range(n - 2, -1, -1): T[j] = (d[j] + c[j] * T[j + 1]) / b[j]
    x += dx; X.append(x / 2); N.append(2 / (T[-1] + (1 - r[-1]) - (T * u * V).sum() / (u * V).sum()))
i = (z > 1) & (z < z[-1] - .5); E = 100 * (Nu / np.interp(z, X, N) - 1)
for s in (1, 2, 5, 10, 15, 19): print(f"z/D {s:4.1f}  Nu {np.interp(s, z, Nu):.4f}  exact {np.interp(s, X, N):.4f}")
print(f"Nusselt number within {abs(E[i]).max():.2f}% of the laminar entrance solution (which tends to {48 / 11:.4f}); friction factor {100 * (f[i] / (32 / Re) - 1).mean():+.3f}% from 64/Re_D")
