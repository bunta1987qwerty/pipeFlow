#!/usr/bin/env python3
"""Graetz problem (laminar, parabolic velocity, uniform wall temperature from x = 0), derived and solved here (numpy only).

theta = (T - T_w)/(T_in - T_w) = sum C_n phi_n(eta) exp(-2 lambda_n^2 x*),  eta = r/R,  x* = x/(D Re Pr), where
    (eta phi')'/eta + lambda^2 (1 - eta^2) phi = 0,  phi'(0) = 0, phi(0) = 1, phi(1) = 0,
C_n = int eta (1-eta^2) phi_n / int eta (1-eta^2) phi_n^2 (orthogonality weight eta (1 - eta^2), inlet theta = 1).
Local Nusselt number on the bulk temperature: Nu = -2 theta_eta(1) / theta_b, theta_b = 4 int (1 - eta^2) theta eta d eta;
the fully developed limit is lambda_1^2 / 2. Eigenvalues by RK4 shooting on phi(1; lambda) = 0 with bisection.
"""
import numpy as np

N = 2000
ETA = np.linspace(0, 1, N + 1)

def shoot(lam):
    """phi and phi' on ETA for a given lambda (series start at eta = 0, then RK4)."""
    def f(e, y): return np.array([y[1], -y[1] / e - lam**2 * (1 - e**2) * y[0]])
    h = ETA[1]; e0 = h
    y = np.array([1 - lam**2 * e0**2 / 4, -lam**2 * e0 / 2])   # phi = 1 - lam^2 eta^2/4 + ..., regular at the axis
    phi, dphi = [1.0, y[0]], [0.0, y[1]]
    e = e0
    for _ in range(N - 1):
        k1 = f(e, y); k2 = f(e + h / 2, y + h / 2 * k1); k3 = f(e + h / 2, y + h / 2 * k2); k4 = f(e + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); e += h
        phi.append(y[0]); dphi.append(y[1])
    return np.array(phi), np.array(dphi)

def eigen(nmax=12):
    lams, lam, prev = [], 0.5, shoot(0.5)[0][-1]
    while len(lams) < nmax:
        lam2 = lam + 0.1; val = shoot(lam2)[0][-1]
        if prev * val < 0:
            a, b, fa = lam, lam2, prev
            for _ in range(40):
                m = 0.5 * (a + b); fm = shoot(m)[0][-1]
                (a, fa) = (m, fm) if fa * fm > 0 else (a, fa); b = b if fa * fm > 0 else m
            lams.append(0.5 * (a + b))
        lam, prev = lam2, val
    return np.array(lams)

LAMS = eigen()
MODES = []
for l in LAMS:
    phi, dphi = shoot(l)
    w = ETA * (1 - ETA**2)
    MODES.append((l, np.trapezoid(w * phi, ETA) / np.trapezoid(w * phi**2, ETA), phi, dphi))

def nusselt(xstar):
    th = sum(C * phi * np.exp(-2 * l**2 * xstar) for l, C, phi, _ in MODES)
    dth = sum(C * dphi[-1] * np.exp(-2 * l**2 * xstar) for l, C, _, dphi in MODES)
    thb = 4 * np.trapezoid((1 - ETA**2) * th * ETA, ETA)
    return -2 * dth / thb

if __name__ == "__main__":
    print("lambda_n:", np.round(LAMS[:5], 4), " Nu_inf = lambda_1^2/2 =", round(LAMS[0]**2 / 2, 5))
    for xs in (1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2, 0.1): print(f"x* = {xs:6g}  Nu_x = {nusselt(xs):.4f}")
