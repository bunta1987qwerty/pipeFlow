#!/usr/bin/env python3
"""Property table for pipe3d from CoolProp (columns h,T,rho,mu,k,cp in SI units, uniform in h so that the peak of cp is resolved).
make_table.py FLUID PRESSURE_PA T_MIN T_MAX N OUT.csv        the CO2 table here: make_table.py CO2 8.57e6 290 420 6000 co2_8p57MPa.csv"""
import sys
if len(sys.argv) != 7: sys.exit(__doc__)
import CoolProp, CoolProp.CoolProp as CP
F, P, t0, t1, n, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
if P <= CP.PropsSI("PCRIT", F): sys.exit(f"{P} Pa is below the critical pressure of {F}: pipe3d has no phase change")
h0, h1 = (CP.PropsSI("H", "T", t, "P", P, F) for t in (t0, t1))
with open(out, "w") as f:
    f.write(f"# {F} at {P} Pa, CoolProp {CoolProp.__version__}: " + ", ".join(CP.get_fluid_param_string(F, "BibTeX-" + k) for k in ("EOS", "VISCOSITY", "CONDUCTIVITY")) + "\nh,T,rho,mu,k,cp\n")
    for i in range(n):
        h = h0 + (h1 - h0) * i / (n - 1); f.write(",".join(f"{v:.10g}" for v in [h] + [CP.PropsSI(q, "H", h, "P", P, F) for q in ("T", "D", "V", "L", "C")]) + "\n")
