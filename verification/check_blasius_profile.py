#!/usr/bin/env python3
"""Compare profile-derived quantities with a stored Blasius solution."""
import csv, os
import math
import subprocess
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
with (root / "verification/blasius_profile.csv").open() as stream:
    profile = [(float(row["eta"]), float(row["f_prime_u_over_U"]))
               for row in csv.DictReader(stream)]
i1 = i2 = i3 = 0.0
eta99 = None
for (a, ua), (b, ub) in zip(profile, profile[1:]):
    ds = b-a
    i1 += ds*((1-ua)+(1-ub))/2
    i2 += ds*(ua*(1-ua)+ub*(1-ub))/2
    i3 += ds*(ua*(1-ua*ua)+ub*(1-ub*ub))/2
    if eta99 is None and ua <= .99 <= ub:
        eta99 = a+(b-a)*(.99-ua)/(ub-ua)
if eta99 is None:
    raise RuntimeError("Blasius reference does not reach 99 percent velocity")
with tempfile.TemporaryDirectory() as directory:
    edge, output = Path(directory)/"flat.csv", Path(directory)/"output.csv"
    edge.write_text("x,s,u\n0,0,1\n.5,.5,1\n1,1,1\n")
    subprocess.run([Path(os.environ.get("PIPEFLOW_BUILD", root / "build-local")) / "airfoil", edge, "1000000", output],
                   check=True, capture_output=True)
    with output.open() as stream:
        model = list(csv.DictReader(stream))[-1]
    model_h32 = float(model["h32"])
    model_d99_theta = float(model["delta99_over_c"])/float(model["theta_over_c"])
    print(f"Blasius H12={i1/i2:.8f} H32={i3/i2:.8f} delta99/theta={eta99/i2:.8f}")
    print(f"quartic H12={model['h12']} H32={model_h32:.8f} delta99/theta={model_d99_theta:.8f}")
    if abs(model_h32/(i3/i2)-1) > .05 or abs(model_d99_theta/(eta99/i2)-1) > .08:
        raise RuntimeError("Profile-derived quantities disagree with Blasius beyond test tolerances")
