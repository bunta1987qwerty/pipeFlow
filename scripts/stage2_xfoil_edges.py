#!/usr/bin/env python3
"""Stage 2: viscous-coupled edge velocities from XFOIL 6.99 for the NACA 2412 upper surface.

Runs XFOIL (viscous, Re=2.2e6, Ncrit 9, trips at 0.05c) at the nominal incidence 12.4 deg and at the
incidence that reproduces the measured lift C_L=1.33, then at both incidences for the shape of this paper with a closed trailing edge, on the points of its file (PCOP) and once with XFOIL's own panels (PANE), and writes the upper-surface edge velocity
(origin at the stagnation point, as in cases/naca2412/upper_edge.csv) plus XFOIL's own boundary layer.
"""
import csv, os, subprocess, sys, tempfile
from pathlib import Path
root = Path(__file__).resolve().parents[1]
XFOIL = os.environ.get("XFOIL", "xfoil")
out = root / "cases" / "naca2412" / "xfoil"; out.mkdir(exist_ok=True)
cases = {"a12p4": ("NACA 2412\nPANE", "ALFA 12.4"), "cl1p33": ("NACA 2412\nPANE", "CL 1.33"), "closed_a12p4": ("LOAD shape.dat\nPCOP", "ALFA 12.4"),
         "closed_a10p326": ("LOAD shape.dat\nPCOP", "ALFA 10.326"), "repanelled_a10p326": ("LOAD shape.dat\nPANE", "ALFA 10.326")}
with tempfile.TemporaryDirectory() as tmp:
    Path(tmp, "shape.dat").write_text("closed\n" + (root / "standalone/data/naca2412_shape.csv").read_text().split("\n", 1)[1].replace(",", " "))
    for tag, (section, cmd) in cases.items():
        script = (f"PLOP\nG\n\n{section}\nOPER\nVISC 2200000\nVPAR\nXTR 0.05 0.05\n\nITER 300\n{cmd}\n"
                  f"DUMP\nbl.dat\nCPWR\ncp.dat\n\nQUIT\n")
        for f in ("bl.dat", "cp.dat"): Path(tmp, f).unlink(missing_ok=True)
        log = subprocess.run([XFOIL], input=script, capture_output=True, text=True, cwd=tmp, timeout=120).stdout
        last = [l for l in log.splitlines() if "CL =" in l][-1]; drag = [l for l in log.splitlines() if "CD =" in l][-1].split("CD =")[1].split()[0]
        rms = [float(l.split()[2]) for l in log.splitlines() if "rms:" in l]
        if "VISCAL:  Convergence failed" in log or not rms or rms[-1] > 1e-4:
            sys.exit(f"XFOIL did not converge for {tag}:\n" + log[-1500:])
        rows = [list(map(float, l.split())) for l in Path(tmp, "bl.dat").read_text().splitlines()[1:] if l.split()]
        cross = next(i for i in range(len(rows)-1) if rows[i][3] > 0 and rows[i+1][3] < 0)
        a, b = rows[cross], rows[cross+1]; f = a[3]/(a[3]-b[3])
        s0, x0 = a[0]+f*(b[0]-a[0]), a[1]+f*(b[1]-a[1])
        if not tag.startswith(("closed", "repanelled")):
          with open(out / f"upper_edge_{tag}.csv", "w", newline="") as st:
              w = csv.writer(st); w.writerow(["x_over_c", "s_over_c", "ue_over_uinf"]); w.writerow([x0, 0, 0])
              for r in reversed(rows[:cross+1]): w.writerow([r[1], s0-r[0], r[3]])
        with open(out / f"upper_bl_{tag}.csv", "w", newline="") as st:
            w = csv.writer(st); w.writerow(["x_over_c", "ue_over_uinf", "dstar_over_c", "theta_over_c", "cf", "h12"])
            for r in reversed(rows[:cross+1]): w.writerow([r[1], r[3], r[4], r[5], r[6], r[7]])
        Path(out / f"cp_{tag}.dat").write_text(Path(tmp, "cp.dat").read_text())
        print(tag, last.strip(), " CD =", drag)
