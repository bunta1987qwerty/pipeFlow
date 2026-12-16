#!/usr/bin/env python3
"""Independent fully developed rough-pipe solution for the mixing-length model of pipe_march (numpy only).

The momentum balance of fully developed pipe flow is integrated in wall units:
    (1 + l+^2 |du+/dy+|) du+/dy+ = 1 - y+/R+,
with Nikuradse's mixing length l = R (0.14 - 0.08 (1-eta)^2 - 0.06 (1-eta)^4), eta = (y + dy)/R, van Driest damping
1 - exp(-(y+ + dy+)/26), and the roughness shift dy+ that makes the inner layer l+ = 0.40 (y+ + dy+)(1 - exp(-(y+ + dy+)/26))
reproduce Colebrook's roughness function dU+ = (2 sqrt(8)/ln 10) ln(1 + 0.3046 k_s+). The shift table is built here, with its
own quadrature, not taken from the C++ code. For a given Re_b the friction velocity is found by bisection on R+.
It shares the model with pipe_march, not the discretization: it has no marching, no outer-scale detection (the layer scale is R)
and no discrete wall gradient, so it tests the implementation, not the model.

Usage: fd_pipe_rough.py RE_B KS_OVER_D   ->  prints Darcy f and k_s+
"""
import sys
import numpy as np

KAPPA, A = 0.40, 26.0

def _shift_table():
    y = np.concatenate([np.linspace(0, 2, 4001)[:-1], np.geomspace(2, 1e6, 60000)])
    g = lambda yy: 2 / (1 + np.sqrt(1 + 4 * (KAPPA * yy * (1 - np.exp(-yy / A)))**2))
    g0 = g(y)
    dys = np.concatenate([[0], np.geomspace(1e-3, 1e3, 400)])
    dus = np.array([np.trapezoid(g0 - g(y + d), y) for d in dys])
    return dys, dus

DYS, DUS = _shift_table()

def colebrook_dU(ksp): return 2 * np.sqrt(8) / np.log(10) * np.log1p(0.3046 * ksp)
def shift(ksp): return float(np.interp(colebrook_dU(ksp), DUS, DYS))

def pipe(Rp, ksD):
    """Bulk Reynolds number and Darcy f for R+ = Rp."""
    ksp = ksD * 2 * Rp
    dyp = shift(ksp) if ksD > 0 else 0.0
    y = np.concatenate([np.linspace(0, min(1, Rp / 2), 4001)[:-1], np.geomspace(min(1, Rp / 2), Rp, 60000)])
    Y = y + dyp
    om = 1 - np.minimum(Y / Rp, 1)
    l = Rp * (0.14 - 0.08 * om**2 - 0.06 * om**4) * (1 - np.exp(-Y / A))
    t = 1 - y / Rp
    g = 2 * t / (1 + np.sqrt(1 + 4 * l * l * t))
    u = np.concatenate([[0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(y))])
    r = Rp - y
    Ub = -2 * np.trapezoid(u * r, r) / Rp**2
    return 2 * Rp * Ub, 8 / Ub**2, ksp

def friction(re_b, ksD):
    lo, hi = 20.0, 1e6
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if pipe(mid, ksD)[0] < re_b else (lo, mid)
    _, f, ksp = pipe(np.sqrt(lo * hi), ksD)
    return f, ksp

def colebrook(re_b, ksD):
    f = 0.02
    for _ in range(200): f = (-2 * np.log10(ksD / 3.7 + 2.51 / (re_b * np.sqrt(f))))**-2
    return f

if __name__ == "__main__":
    f, ksp = friction(float(sys.argv[1]), float(sys.argv[2]))
    print(f"f_darcy={f:.6g} ks_plus={ksp:.4g} colebrook={colebrook(float(sys.argv[1]), float(sys.argv[2])):.6g}")
