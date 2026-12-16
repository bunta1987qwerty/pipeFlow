#!/usr/bin/env python3
"""Fully developed constant-property pipe friction of the four closures against the pipe DNS (cases/ducts/dns_pipe_friction.csv).

pipe_thermal with a constant-property table (rho 1000, mu 1e-3), no heating, 200 D long; the transport models start from a
100 D developed inlet. Also runs the independent fully developed solver verification/fd_pipe_rans.py (numpy only) at the
same Reynolds numbers. Writes results/stage4/transport_friction.csv.
"""
import concurrent.futures as cf, csv, os, subprocess, sys
from pathlib import Path
root = Path(__file__).resolve().parents[1]
py = str(root / ".venv/bin/python") if (root / ".venv/bin/python").exists() else sys.executable
dns = [r for r in csv.DictReader(l for l in open(root / "cases/ducts/dns_pipe_friction.csv") if not l.startswith("#")) if len(r["case"]) == 1]
MODELS = {"ml": [], "mk": ["--turbulence", "mk", "--develop", "100"], "sst": ["--turbulence", "sst", "--develop", "100"], "sa": ["--turbulence", "sa", "--develop", "100"], "ml_local": ["--damping-shear", "local", "--picard", "400"]}
tmp = root / "results/stage4/friction_runs"; tmp.mkdir(exist_ok=True)
def one(r, m):
    re = float(r["re_b"]); out = tmp / f"{m}_{r['case']}"; G = re * 1e-3 / 0.01
    subprocess.run([str(root / "build-local/pipe_thermal"), "--table", str(root / "cases/sco2/const_pr1.csv"), "--diameter", "0.01",
                    "--mass-flux", repr(G), "--inlet-T", "300", "--wall-flux", "0", "--heat-start", "0", "--heat-end", "0",
                    "--x-end", "2.0", "--cells", "250", "--cluster", "3.5", "--profiles", "2.0", "--out", str(out)] + MODELS[m],
                   check=True, capture_output=True)
    tw = float(list(csv.DictReader(open(f"{out}_stations.csv")))[-1]["tau_wall"]); ub = G / 1000
    ucl = float(next(csv.DictReader(open(f"{out}_profiles.csv")))["u"]) / ub
    return 8 * tw / (1000 * ub ** 2), ucl
def indep(r, m):   # independent fully developed solver (N = 200; at Re_b = 5300 MK can fall onto the laminar branch from a weak start)
    o = subprocess.run([py, "-W", "ignore", str(root / "verification/fd_pipe_rans.py"), m, r["re_b"], "200"], capture_output=True, text=True, check=True).stdout
    return float(o.split("f=")[1].split()[0]), float(o.split("Ucl/Ub=")[1].split()[0])
jobs = [(r, m) for r in dns for m in MODELS]
with cf.ThreadPoolExecutor(min(16, os.cpu_count() or 1)) as ex:
    res = dict(zip([(r["case"], m) for r, m in jobs], ex.map(lambda a: one(*a), jobs)))
    ind = dict(zip([(r["case"], m) for r in dns for m in ("mk", "sst", "sa")], ex.map(lambda a: indep(*a), [(r, m) for r in dns for m in ("mk", "sst", "sa")])))
with open(root / "results/stage4/transport_friction.csv", "w") as f:
    f.write("case,re_b,f_dns,ucl_dns," + ",".join(f"f_{m},ucl_{m}" for m in MODELS) + ",f_mk_indep,ucl_mk_indep,f_sst_indep,ucl_sst_indep,f_sa_indep,ucl_sa_indep\n")
    for r in dns:
        fd = float(r["f"]); ucl = float(r["u_cl_plus"]) * (fd / 8) ** 0.5
        vals = [v for m in MODELS for v in res[(r["case"], m)]] + [v for m in ("mk", "sst", "sa") for v in ind[(r["case"], m)]]
        f.write(f"{r['case']},{float(r['re_b']):.6g},{fd:.6g},{ucl:.6g}," + ",".join(f"{v:.6g}" for v in vals) + "\n")
print(f"friction: {len(dns)} DNS cases x {len(MODELS)} closures")
