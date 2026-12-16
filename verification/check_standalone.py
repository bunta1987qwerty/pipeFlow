#!/usr/bin/env python3
"""The one-file airfoil code (standalone/ibl_airfoil.cpp, printed in paper 1) must reproduce, station by station, every profile and
every drag value the paper uses: the course-method cases (results/final/) and the cases beyond the course (results/stage2/)."""
import csv, re, subprocess, sys, tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
exe = root / "build-local" / "ibl_airfoil"; exe.parent.mkdir(exist_ok=True)
subprocess.run(["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-o", str(exe), str(root / "standalone/ibl_airfoil.cpp")], check=True)
EQH, NU, NL = "cases/eqh1260/edge_velocity.csv", "cases/naca2412/upper_edge.csv", "cases/naca2412/lower_edge.csv"
cases = []   # (arguments, [(surface, profile of the full code)])
for f in sorted((root / "results/final").glob("*.csv")) + sorted((root / "results/stage2").glob("*.csv")):
    n = f.stem if not f.name.endswith(".turbulent.csv") else None
    if n is None: continue
    d = f.parent.name; tu = "0.1"
    if m := re.fullmatch(r"naca_(upper|lower)_(cs|ags)_(\d+)", n):
        a = [NU, NL, m[3], "--trip", "0.05", "--transition", m[2]] + (["--tu", tu] if m[2] == "ags" else []); s = m[1]
    elif m := re.fullmatch(r"eqh_(?:resweep_)?(cs|ags)([\d.]*)_(\d+)", n):
        a = [EQH, EQH, m[3], "--transition", m[1]] + (["--tu", m[2] or tu] if m[1] == "ags" else []); s = "upper"
    elif m := re.fullmatch(r"eqh_tu_([\d.]+)", n): a = [EQH, EQH, "3200000", "--transition", "ags", "--tu", m[1]]; s = "upper"
    elif m := re.fullmatch(r"eqh_(mayle|horton)_cs_(\d+)", n): a = [EQH, EQH, m[2], "--restart", m[1]]; s = "upper"
    elif n == "naca_upper_mayle": a = [NU, NL, "2200000", "--trip", "0.05", "--restart", "mayle"]; s = "upper"
    elif n == "naca_lower": a = [NU, NL, "2200000", "--trip", "0.05"]; s = "lower"
    elif m := re.fullmatch(r"naca_upper_(xfoil|su2)_(\w+)", n):
        e = f"cases/naca2412/{m[1]}/upper_edge_{'su2_' if m[1] == 'su2' else ''}{m[2]}.csv"; a = [e, NL, "2200000", "--trip", "0.05"]; s = "upper"
    else: print("not compared:", d + "/" + n); continue
    cases.append((a, s, f))
def load(p): return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(p))]
keys = ("x_over_c", "s_over_c", "ue_over_uinf", "theta_over_c", "delta_star_over_c", "h12", "cf_local", "delta99_over_c", "delta3_over_c", "h32")
worst, failures = 0.0, 0
with tempfile.TemporaryDirectory() as tmp:
    for a, surface, f in cases:
        out = Path(tmp) / "run"; r = subprocess.run([str(exe), *a, "--out", str(out)], cwd=root, capture_output=True, text=True)
        if r.returncode: print("FAIL", f.name, r.stderr.strip()); failures += 1; continue
        single = load(f"{out}_{surface}.csv"); t = Path(str(f) + ".turbulent.csv"); full = load(f) + (load(t) if t.exists() else [])
        d = 0.0 if len(single) == len(full) else float("inf")
        for x, y in zip(single, full):
            for k in keys:
                if (x[k] != x[k]) != (y[k] != y[k]): d = float("inf")                  # one of them undefined
                elif x[k] == x[k]: d = max(d, abs(x[k] - y[k]) / max(abs(y[k]), 1e-12))
        worst = max(worst, d); ok = d < 1e-8; failures += not ok
        if not ok: print(f"FAIL {f.parent.name}/{f.name}: {len(single)} against {len(full)} stations, largest relative difference {d:.1e}")
# Wrong input must end with an error message and a nonzero exit, never with a result or a crash.
with tempfile.TemporaryDirectory() as tmp:
    h = "x_over_c,s_over_c,ue\n"; T = Path(tmp)
    for name, rows in {"zero": "0,0,0\n.1,.1,0\n.2,.2,0\n", "nan": "0,0,0\n.1,.1,nan\n.2,.2,1\n", "negative": "0,0,0\n.1,.1,-1\n.2,.2,1\n", "order": "0,0,0\n.1,.1,1\n.2,.05,1\n", "short": "0,0,0\n.1,.1,1\n", "text": "0,0,0\n.1,a,1\n.2,.2,1\n"}.items(): (T / name).write_text(h + rows)
    bad = [[EQH, EQH, "3200000", "--transition", "bogus"], [EQH, EQH, "3200000", "--trip"], [EQH, EQH, "0"], [EQH, EQH, "-1"], [EQH, EQH, "nan"], [EQH, EQH, "3e6x"], [EQH, EQH, "3200000", "--transition", "ags"],
           [EQH, EQH, "3200000", "--transition", "ags", "--tu", "-1"], [EQH, EQH, "3200000", "--trip", "2"], [EQH, EQH, "3200000", "--restart", "bogus"], [EQH, EQH, "3200000", "--nothing", "1"], [EQH, "missing.csv", "3200000"]]
    bad += [[str(T / n), EQH, "3200000"] for n in ("zero", "nan", "negative", "order", "short", "text")]
    # Order of events inside the last laminar step, and an edge that stops at mid-chord.
    (T / "steep").write_text(h + "0,0,0\n.01,.01,1\n.0105,.0105,.9\n1,1,.9\n"); (T / "half").write_text(h + "0,0,0\n.1,.1,1\n.5,.5,1\n")
    out = lambda *a: subprocess.run([str(exe), *a, "--out", str(T / "x")], cwd=root, capture_output=True, text=True).stdout
    sep = float(re.search(r"laminar_separation x_over_c=([\d.]+)", out(str(T / "steep"), EQH, "3200000"))[1])
    for trip, first in ((sep - 2e-6, "forced_trip"), (sep + 2e-6, "laminar_separation")):
        o = out(str(T / "steep"), EQH, "3200000", "--trip", f"{trip:.8f}").splitlines()[:1]
        if not o or first not in o[0]: print("FAIL: trip at", trip, "separation at", sep, o); failures += 1
    if "warning: upper surface ends at x/c=0.5" not in out(str(T / "half"), EQH, "100000"): print("FAIL: incomplete surface not reported"); failures += 1
    for a in bad + [[EQH, EQH, "3200000", "--out", str(T / "no/such/dir")]]:
        r = subprocess.run([str(exe), *a] + ([] if "--out" in a or a[-1] == "--trip" else ["--out", str(T / "x")]), cwd=root, capture_output=True, text=True)
        if r.returncode != 1 or not r.stderr.startswith("error:") or "CD" in r.stdout: print("FAIL: wrong input accepted or crash:", a, r.returncode, r.stdout, r.stderr); failures += 1
print("PASSED" if not failures and cases else "FAILED", f"({len(cases)} profiles, largest relative difference {worst:.1e})")
sys.exit(1 if failures or not cases else 0)
