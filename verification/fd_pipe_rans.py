#!/usr/bin/env python3
"""Independent check of the MK, SST and Spalart-Allmaras implementations in src/pipe/thermal.cpp.

Fully developed, constant-property pipe flow by pseudo-time iteration. Written separately from the marching solver and
transcribed from the reference implementation of Otero Rodriguez et al. (github.com/Fluid-Dynamics-Of-Energy-Systems-Team/
RANS_Channel, matlab/turbulenceModels/MK.m, KOmSST.m and SA.m; channel d/dy[G d/dy] -> pipe (1/r) d/dr[r G d/dr]).
Same constants, wall conditions (MK eps_w = 2 nu k_1/y_1^2, SST omega_w = 60 nu/(beta_1 y_1^2)) and limiters.
Usage: fd_pipe_rans.py MODEL RE_B [N]   ->  f = 8 tau_w/(rho U_b^2), U_cl/U_b, first-cell y+
"""
import sys
import numpy as np

model, Re = sys.argv[1], float(sys.argv[2]); N = int(sys.argv[3]) if len(sys.argv) > 3 else 200
R, rho = 0.5, 1.0; mu = 1.0 / Re                       # D = 1, U_b = 1
s = np.linspace(0, 1, N + 1); r = R * np.tanh(3.0 * s) / np.tanh(3.0); r[-1] = R
y = R - r
rf = np.concatenate([[0.0], 0.5 * (r[1:] + r[:-1]), [R]]); vol = 0.5 * (rf[1:] ** 2 - rf[:-1] ** 2)


def solve(G, sink, src, wall):
    """(1/r) d/dr(r G dphi/dr) - sink phi + src = 0, symmetry at the axis, phi = wall at r = R."""
    Gf = 0.5 * (G[1:] + G[:-1]); c = rf[1:-1] * Gf / (r[1:] - r[:-1])   # face i+1/2 conductances
    n = len(r); ab = np.zeros((3, n)); b = -src.copy()
    diag = np.zeros(n); diag[:-1] -= c / vol[:-1]; diag[1:] -= c / vol[1:]
    ab[1] = diag - sink
    ab[0, 1:] = c / vol[:-1]          # upper: coefficient of phi[i+1] in row i
    ab[2, :-1] = c / vol[1:]          # lower: coefficient of phi[i-1] in row i
    ab[1, -1] = 1; ab[2, -2] = 0; b[-1] = wall
    return thomas(ab[2, :-1], ab[1], ab[0, 1:], b)


def thomas(lo, di, up, b):
    """Tridiagonal solve (Thomas algorithm); lo[i] multiplies phi[i] in row i+1, up[i] multiplies phi[i+1] in row i."""
    n = len(di); cp = np.zeros(n); dp = np.zeros(n)
    cp[0] = up[0] / di[0]; dp[0] = b[0] / di[0]
    for i in range(1, n):
        m = di[i] - lo[i - 1] * cp[i - 1]
        cp[i] = up[i] / m if i < n - 1 else 0.0
        dp[i] = (b[i] - lo[i - 1] * dp[i - 1]) / m
    x = np.zeros(n); x[-1] = dp[-1]
    for i in range(n - 2, -1, -1): x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def ddr(f):
    g = np.gradient(f, r); g[0] = 0.0; return g


u = 1.25 * (1 - (r / R) ** 8); k = np.full_like(r, 1e-3); k[-1] = 0
e = np.full_like(r, 1e-3 if model == "mk" else 1.0)
if model == "sa": k = np.full_like(r, 5 * mu / rho); k[-1] = 0     # for SA, k holds the working variable nu~
for it in range(20000):
    dudr = ddr(u); S = np.abs(dudr); yy = np.where(y > 0, y, y[-2])   # wall node: any finite value (k = 0 there)
    if model == "mk":
        tw = mu * S[-1]; yplus = y * np.sqrt(tw * rho) / mu
        ret = rho * np.maximum(k, 1e-30) ** 2 / (mu * e)
        fmu = (1 - np.exp(-yplus / 70)) * (1 + 3.45 / np.sqrt(ret))
        f2 = (1 - 2 / 9 * np.exp(-(ret / 6) ** 2)) * (1 - np.exp(-yplus / 5)) ** 2
        mut = np.clip(0.09 * fmu * rho * k ** 2 / e, 0, 100); mut[-1] = 0
        Pk = mut * dudr ** 2
        en = solve(mu + mut / 1.3, 1.8 * f2 * rho * e / k, 1.4 * e / k * Pk, 2 * mu / rho * k[-2] / y[-2] ** 2)
        e = np.maximum(0.7 * en + 0.3 * e, 1e-12)
        kn = solve(mu + mut / 1.4, rho * e / k, Pk, 0.0)
        k = np.maximum(0.8 * kn + 0.2 * k, 1e-14); k[-1] = 0
    elif model == "sa":
        cb1, cb2, sg = 0.1355, 0.622, 2 / 3; kd2 = (0.41 * yy) ** 2; cw1 = cb1 / 0.41 ** 2 + (1 + cb2) / sg
        chi = np.maximum(rho * k / mu, 1e-12); fv1 = chi ** 3 / (chi ** 3 + 7.1 ** 3); fv2 = 1 - chi / (1 + chi * fv1)
        Sh = np.maximum(S + k / kd2 * fv2, 1e-8); rs = np.minimum(k / (Sh * kd2), 10.0); g = rs + 0.3 * (rs ** 6 - rs)
        fw = g * ((1 + 2.0 ** 6) / (g ** 6 + 2.0 ** 6)) ** (1 / 6)
        c = rho * cw1 * fw / yy ** 2                       # destruction c nu~^2, Newton-linearized
        kn = solve(rho * (mu / rho + k) / sg, 2 * c * k, rho * (cb1 * Sh * k + cb2 / sg * ddr(k) ** 2) + c * k ** 2, 0.0)
        k = np.maximum(0.2 * kn + 0.8 * k, 1e-14); k[-1] = 0
        mut = rho * k * (rho * k / mu) ** 3 / ((rho * k / mu) ** 3 + 7.1 ** 3)
    else:
        dk, de = ddr(k), ddr(e)
        CD = 2 * 0.856 * rho / e * dk * de
        g1 = 500 * mu / (rho * e * yy ** 2); g2 = 4 * 0.856 * rho * k / (yy ** 2 * np.maximum(CD, 1e-20)); g3 = np.sqrt(k) / (0.09 * e * yy)
        F1 = np.tanh(np.minimum(np.maximum(g1, g3), g2) ** 4); F2 = np.tanh(np.maximum(2 * g3, g1) ** 2)
        al1 = 0.075 / 0.09 - 0.5 * 0.41 ** 2 / 0.09 ** 0.5; al2 = 0.0828 / 0.09 - 0.856 * 0.41 ** 2 / 0.09 ** 0.5
        al = al1 * F1 + al2 * (1 - F1); be = 0.075 * F1 + 0.0828 * (1 - F1)
        sk = 0.85 * F1 + 1.0 * (1 - F1); so = 0.5 * F1 + 0.856 * (1 - F1)
        mut = np.clip(rho * k * np.minimum(1 / e, 0.31 / np.maximum(S * F2, 1e-30)), 0, 100); mut[-1] = 0
        src = al * rho * S ** 2 + (1 - F1) * CD
        en = solve(mu + so * mut, be * rho * e, src, 60 * mu / (0.075 * rho * y[-2] ** 2))
        e = np.maximum(0.4 * en + 0.6 * e, 1e-12)
        Pk = np.minimum(mut * S ** 2, 20 * 0.09 * k * rho * e)
        kn = solve(mu + sk * mut, 0.09 * rho * e, Pk, 0.0)
        k = np.maximum(0.6 * kn + 0.4 * k, 1e-14); k[-1] = 0
    w = solve(mu + mut, np.zeros_like(r), np.ones_like(r), 0.0)   # unit pressure gradient, then scale to U_b = 1
    un = w * (R ** 2 / 2) / np.sum(w * vol)
    du = np.max(np.abs(un - u)); u = 0.2 * un + 0.8 * u if model == "sa" else un   # SA limit-cycles without under-relaxation
    if it > 500 and du < 1e-12:
        break
if model == "sa" and du > 1e-9: sys.exit(f"sa Re={Re:.0f} N={N}: not converged, max |du| = {du:.1e}")
h1, h2 = r[-1] - r[-2], r[-1] - r[-3]
tw = mu * abs((u[-2] * h2 ** 2 - u[-3] * h1 ** 2) / (h1 * h2 * (h2 - h1)))
print(f"{model} Re={Re:.0f} N={N} iterations={it} f={8 * tw:.5f} Ucl/Ub={u[0]:.4f} y1+={y[-2] * np.sqrt(tw) / mu:.3f}")
