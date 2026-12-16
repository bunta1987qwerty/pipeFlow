#!/usr/bin/env python3
"""Compare integral laminar models with numerical Falkner–Skan profiles.

The shooting problem is independent of either integral closure. Published
wall-shear values check its branch and normalization. The edge velocity is
U=((s+eps)/(1+eps))^m, with the exact similarity origin at s=-eps. Compare
both the default startup and a start seeded with the similarity momentum
thickness to separate startup effects from integral-closure error.
"""
import csv
import math
import os
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/verification/falkner_skan_comparison.csv"
OUT.parent.mkdir(parents=True, exist_ok=True)
# f''(0), f'''+f f''+beta*(1-f'^2)=0; see Asaithambi 2021, table 2.
CASES = ((-.1, .319270), (0., .469600), (.5, .927680))


def solve(beta, initial, step=.004, end=9.):
    # State: f, f', f'', displacement, momentum and energy integrals.
    state = (0., 0., initial, 0., 0., 0.)
    eta99 = None
    def rhs(z):
        f, v, w, _, _, _ = z
        return v, w, -f*w-beta*(1-v*v), 1-v, v*(1-v), v*(1-v*v)
    def add(z, d, scale): return tuple(a+scale*b for a, b in zip(z, d))
    for i in range(round(end/step)):
        old_velocity = state[1]
        k1 = rhs(state)
        k2 = rhs(add(state, k1, step/2))
        k3 = rhs(add(state, k2, step/2))
        k4 = rhs(add(state, k3, step))
        state = tuple(a+step*(b+2*c+2*d+e)/6
                      for a, b, c, d, e in zip(state, k1, k2, k3, k4))
        if eta99 is None and old_velocity < .99 <= state[1]:
            eta99 = (i+(.99-old_velocity)/(state[1]-old_velocity))*step
        if not all(math.isfinite(v) and abs(v) < 100 for v in state):
            raise ValueError("Falkner–Skan shooting integration diverged")
    return (*state, eta99)


def shoot(beta, literature, step=.004, end=9.):
    lo, hi = literature-.005, literature+.005
    if not (solve(beta, lo, step, end)[1] < 1 < solve(beta, hi, step, end)[1]):
        raise ValueError("Shooting interval does not bracket the attached solution")
    for _ in range(40):
        mid = (lo+hi)/2
        if solve(beta, mid, step, end)[1] < 1: lo = mid
        else: hi = mid
    value = (lo+hi)/2
    if abs(value-literature) > 2e-5:
        raise ValueError("Falkner–Skan wall shear disagrees with published value")
    return value, solve(beta, value, step, end)


with tempfile.TemporaryDirectory() as tmp, OUT.open("w") as out:
    writer = csv.writer(out)
    writer.writerow(["beta", "m", "virtual_origin_offset", "model", "startup", "fpp0_reference",
                     "similarity_theta_over_c", "model_theta_over_c", "similarity_h12",
                     "model_h12", "similarity_cf_local", "model_cf_local",
                     "similarity_h32", "model_h32", "similarity_delta99_over_theta",
                     "model_delta99_over_theta"])
    for beta, reference in CASES:
        fpp, solution = shoot(beta, reference)
        _, _, _, i1, i2, i3, eta99 = solution
        fine_fpp, fine = shoot(beta, reference, step=.002, end=10.)
        if eta99 is None or fine[6] is None:
            raise ValueError("Falkner–Skan solution did not reach 99% edge velocity")
        if (abs(fine_fpp-fpp) > 1e-6 or abs(fine[3]/fine[4]-i1/i2) > 1e-5 or
            abs(fine[5]/fine[4]-i3/i2) > 1e-5 or abs(fine[6]-eta99) > 1e-5):
            raise ValueError("Falkner–Skan reference changes under refinement")
        m = beta/(2-beta)
        for eps in (.01, .005):
            # 5000 intervals resolve the virtual-origin regularization.
            edge = Path(tmp) / "edge.csv"
            with edge.open("w") as f:
                w = csv.writer(f)
                w.writerow(["x_over_c", "s_over_c", "ue_over_uinf"])
                for i in range(5001):
                    s = i/5000
                    w.writerow([s, s, ((s+eps)/(1+eps))**m])
            theta = math.sqrt(2*(1+eps)/((1+m)*10000))*i2
            h12 = i1/i2
            cf = math.sqrt(2*(1+m)/(10000*(1+eps)))*fpp
            u0 = (eps/(1+eps))**m
            theta0 = math.sqrt(2*eps/((1+m)*10000*u0))*i2
            for model in ("thwaites", "pohlhausen"):
              for startup in ("model", "similarity_theta"):
                env = os.environ.copy()
                env["PIPEFLOW_LAMINAR_MODEL"] = model
                env["PIPEFLOW_MAX_STEP"] = ".0005"
                env.pop("PIPEFLOW_INITIAL_THETA_OVER_C", None)
                if startup == "similarity_theta":
                    env["PIPEFLOW_INITIAL_THETA_OVER_C"] = repr(theta0)
                profile = Path(tmp) / "profile.csv"
                run = subprocess.run([Path(os.environ.get("PIPEFLOW_BUILD", ROOT / "build-local")) / "airfoil", edge, "10000", profile],
                                     env=env, text=True, capture_output=True, check=True)
                if "status=end_of_valid_input" not in run.stderr:
                    raise RuntimeError(f"Unexpected similarity-model status: {run.stderr}")
                data = list(csv.DictReader(profile.open()))[-1]
                writer.writerow([beta, m, eps, model, startup, fpp, theta, data["theta_over_c"],
                                 h12, data["h12"], cf, data["cf_local"], i3/i2,
                                 data["h32"], eta99/i2,
                                 float(data["delta99_over_c"])/float(data["theta_over_c"])])
print(OUT.read_text(), end="")
