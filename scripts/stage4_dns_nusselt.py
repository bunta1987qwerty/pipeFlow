#!/usr/bin/env python3
"""Constant-property heated pipe (uniform wall flux) against the DNS of Pirozzoli et al. (constant-heat-flux cases).

Runs build-local/pipe_thermal for every CHF case in cases/ducts/dns_pipe_nusselt.csv with Pr >= 0.0625 (constant-property
tables with rho = 1000, mu = 1e-3, cp = 4180, k = 4.18/Pr), 120 diameters of heating after 40 of developing flow, and
writes results/stage4/dns_nusselt.csv with the DNS, calculated and Gnielinski Nusselt numbers.
Columns: nu_model is the mixing length with Pr_t = 0.9 (the baseline); nu_ml_is uses the Irrenfried-Steiner Pr_t;
nu_mk, nu_sst, nu_sa are the transport models (developed inlet, 100 D) with Pr_t = 0.9, nu_mk_is with Irrenfried-Steiner;
nu_ml_local is the mixing length damped on the local instead of the wall shear stress.
"""
import concurrent.futures as cf, csv, math, os, subprocess, tempfile
from pathlib import Path
root = Path(__file__).resolve().parents[1]
tmp = Path(tempfile.mkdtemp())
rows = [r for r in csv.DictReader(l for l in open(root / "cases/ducts/dns_pipe_nusselt.csv") if not l.startswith("#"))
        if r["forcing"] == "CHF" and float(r["pr"]) >= 0.0625]
for pr in sorted({float(r["pr"]) for r in rows}):
    subprocess.run(["python3", str(root / "scripts/make_property_table.py"), "const", "1000", "1e-3", repr(4.18 / pr), "4180",
                    str(tmp / f"t_{pr}.csv")], check=True, capture_output=True)
MODELS = {"model": [], "ml_is": ["--prt-model", "is"], "mk": ["--turbulence", "mk", "--develop", "100"],
          "mk_is": ["--turbulence", "mk", "--develop", "100", "--prt-model", "is"], "sst": ["--turbulence", "sst", "--develop", "100"],
          "sa": ["--turbulence", "sa", "--develop", "100"], "ml_local": ["--damping-shear", "local", "--picard", "400"]}
def one(re, pr, tag, extra):
    out = tmp / f"{re:.0f}_{pr}_{tag}"
    subprocess.run([str(root / "build-local/pipe_thermal"), "--table", str(tmp / f"t_{pr}.csv"), "--diameter", "0.01",
                    "--mass-flux", repr(re * 1e-3 / 0.01), "--inlet-T", "300", "--wall-flux", "20000", "--heat-start", "0.4",
                    "--heat-end", "1.6", "--x-end", "1.6", "--cells", "250", "--cluster", "3.5", "--out", str(out)] + extra, check=True, capture_output=True)
    return float(list(csv.DictReader(open(f"{out}_stations.csv")))[-1]["nu_bulk"])
def run(r):
    re, pr = float(r["re_b"]), float(r["pr"])
    nus = [one(re, pr, t, e) for t, e in MODELS.items()]
    f = (0.79 * math.log(re) - 1.64) ** -2
    g = (f / 8) * (re - 1000) * pr / (1 + 12.7 * math.sqrt(f / 8) * (pr ** (2 / 3) - 1))
    return (re, pr, float(r["nu"]), nus[0], g, *nus[1:])
with cf.ThreadPoolExecutor(min(16, os.cpu_count() or 1)) as ex: res = sorted(ex.map(run, rows))
with open(root / "results/stage4/dns_nusselt.csv", "w") as f:
    f.write("re_b,pr,nu_dns,nu_model,nu_gnielinski," + ",".join(f"nu_{t}" for t in list(MODELS)[1:]) + "\n")
    for r in res: f.write(",".join(f"{v:.6g}" for v in r) + "\n")
print(f"{len(res)} DNS cases compared")
