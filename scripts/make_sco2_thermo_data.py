#!/usr/bin/env python3
"""Thermodynamic data for the stage-4 discussion of supercritical CO2 (needs CoolProp; run with .venv/bin/python).

Writes (archived, so the report can be rebuilt without CoolProp):
  cases/sco2/co2_isobars.csv         T, P -> rho, cp, mu, k, Z, beta (isobaric expansion), speed of sound, h
  cases/sco2/co2_pseudocritical.csv  P -> T_pc (maximum of cp along the isobar), cp_max, rho(T_pc)
  cases/sco2/co2_saturation.csv      saturation pressure from the triple point to the critical point
  cases/sco2/co2_pressure_sensitivity.csv  property change for the largest computed pressure excursion (13 kPa) at fixed T and at fixed h
"""
import CoolProp, CoolProp.CoolProp as CP
import numpy as np
from pathlib import Path
root = Path(__file__).resolve().parents[1]; out = root / "cases/sco2"
F = "CO2"; R = CP.PropsSI("GAS_CONSTANT", F) / CP.PropsSI("M", F)
hdr = f"# CoolProp {CoolProp.__version__}: Span-Wagner EOS, Laesecke-Muzny 2017 viscosity, Huber et al. 2016 conductivity\n"
with open(out / "co2_isobars.csv", "w") as f:
    f.write(hdr + "p_mpa,T,rho,cp,mu,k,Z,beta,w,h\n")
    for p in (7.5, 8.0, 9.0, 10.0, 12.0):
        for T in np.arange(285.0, 345.0001, 0.05):
            P = p * 1e6
            rho, cp, mu, k, w, h = (CP.PropsSI(q, "T", T, "P", P, F) for q in ("D", "C", "V", "L", "A", "H"))
            beta = CP.PropsSI("isobaric_expansion_coefficient", "T", T, "P", P, F)
            f.write(f"{p},{T:.2f},{rho:.6g},{cp:.6g},{mu:.6g},{k:.6g},{P/(rho*R*T):.6g},{beta:.6g},{w:.6g},{h:.8g}\n")
with open(out / "co2_pseudocritical.csv", "w") as f:
    f.write(hdr + "# T_pc: maximum of cp along the isobar (golden-section search)\np_mpa,T_pc,cp_max,rho_pc\n")
    for p in np.round(np.concatenate([np.arange(7.45, 8.0, 0.05), np.arange(8.0, 15.01, 0.25)]), 3):
        P = p * 1e6; a, b = 300.0, 360.0; g = (5 ** 0.5 - 1) / 2
        cp = lambda T: CP.PropsSI("C", "T", T, "P", P, F)
        for _ in range(80):
            c, d = b - g * (b - a), a + g * (b - a)
            if cp(c) > cp(d): b = d
            else: a = c
        T = 0.5 * (a + b)
        f.write(f"{p},{T:.4f},{cp(T):.6g},{CP.PropsSI('D','T',T,'P',P,F):.6g}\n")
with open(out / "co2_saturation.csv", "w") as f:
    Tt, Tc = CP.PropsSI("Ttriple", F), CP.PropsSI("Tcrit", F)
    f.write(hdr + f"# T_triple={Tt:.4f} K, T_crit={Tc:.4f} K, p_crit={CP.PropsSI('pcrit',F)/1e6:.5f} MPa, rho_crit={CP.PropsSI('rhocrit',F):.3f} kg/m3\nT,p_mpa\n")
    for T in np.linspace(Tt, Tc - 1e-3, 120):
        f.write(f"{T:.4f},{CP.PropsSI('P','T',T,'Q',0,F)/1e6:.6g}\n")
T = np.arange(288.15, 333.15, 0.01); P0, P1 = 8e6, 8e6 + 13e3
def prop(q, P): return np.array([CP.PropsSI(q, "T", t, "P", P, F) for t in T])
r0, r1, c0, c1, h0, h1 = prop("D", P0), prop("D", P1), prop("C", P0), prop("C", P1), prop("H", P0), prop("H", P1)
hh = np.linspace(h0.min() + 1e3, h0.max() - 1e3, 4000)
ra, rb, Ta, Tb = np.interp(hh, h0, r0), np.interp(hh, h1, r1), np.interp(hh, h0, T), np.interp(hh, h1, T)
k0, k1, m0, m1 = prop("L", P0), prop("L", P1), prop("V", P0), prop("V", P1)
rel = lambda y0, y1: np.max(np.abs(np.interp(hh, h1, y1) / np.interp(hh, h0, y0) - 1))
with open(out / "co2_pressure_sensitivity.csv", "w") as f:
    f.write(hdr + "# 8.000 vs 8.013 MPa, T = 288.15-333.15 K\nquantity,value\n")
    f.write(f"max_drho_rel_fixed_T,{np.max(np.abs(r1/r0-1)):.5g}\nmax_dcp_rel_fixed_T,{np.max(np.abs(c1/c0-1)):.5g}\n")
    f.write(f"max_dcp_rel_fixed_h,{rel(c0, c1):.5g}\nmax_dk_rel_fixed_h,{rel(k0, k1):.5g}\nmax_dmu_rel_fixed_h,{rel(m0, m1):.5g}\n")
    f.write(f"Tpc_shift_K,{T[np.argmax(c1)]-T[np.argmax(c0)]:.4g}\nmax_drho_rel_fixed_h,{np.max(np.abs(rb/ra-1)):.5g}\nmax_dT_fixed_h_K,{np.max(np.abs(Tb-Ta)):.4g}\n")
print("written")
