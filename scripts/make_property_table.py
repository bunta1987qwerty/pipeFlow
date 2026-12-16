#!/usr/bin/env python3
"""Property tables in enthalpy for build-local/pipe_thermal (columns h,T,rho,mu,k,cp; SI).

  co2 PRESSURE_PA T_MIN T_MAX N OUT.csv     CO2 from CoolProp (Span-Wagner EOS; Laesecke 2017 viscosity; Huber 2016
                                            conductivity), uniform in h so the pseudocritical cp peak is resolved.
  const RHO MU K CP OUT.csv                 constant properties (verification), h = cp (T - 273.15), T in 200..500 K.
Run the co2 mode with the project venv: .venv/bin/python scripts/make_property_table.py co2 ...
"""
import sys
def write(path, rows, note):
    with open(path, "w") as f:
        f.write(f"# {note}\nh,T,rho,mu,k,cp\n")
        for r in rows: f.write(",".join(f"{v:.10g}" for v in r) + "\n")
mode = sys.argv[1]
if mode == "co2":
    import CoolProp, CoolProp.CoolProp as CP
    P, t0, t1, n, out = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    h0, h1 = CP.PropsSI("H", "T", t0, "P", P, "CO2"), CP.PropsSI("H", "T", t1, "P", P, "CO2")
    rows = []
    for i in range(n):
        h = h0 + (h1 - h0) * i / (n - 1)
        rows.append([h] + [CP.PropsSI(q, "H", h, "P", P, "CO2") for q in ("T", "D", "V", "L", "C")])
    write(out, rows, f"CO2 at {P} Pa, CoolProp {CoolProp.__version__}: {CP.get_fluid_param_string('CO2','BibTeX-EOS')}, "
          f"{CP.get_fluid_param_string('CO2','BibTeX-VISCOSITY')}, {CP.get_fluid_param_string('CO2','BibTeX-CONDUCTIVITY')}")
elif mode == "const":
    rho, mu, k, cp = map(float, sys.argv[2:6]); out = sys.argv[6]
    rows = [[cp * (T - 273.15), T, rho, mu, k, cp] for T in (200 + 300 * i / 600 for i in range(601))]
    write(out, rows, f"constant properties rho={rho} mu={mu} k={k} cp={cp}")
else:
    sys.exit(__doc__)
