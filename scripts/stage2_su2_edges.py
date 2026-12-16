#!/usr/bin/env python3
"""Upper-surface edge velocity from the SU2 RANS surface solutions, in the format of cases/naca2412/upper_edge.csv.

The surface points are ordered with the airfoil-marker connectivity of the SU2 mesh (cases/naca2412/su2/airfoil_marker_lines.txt).
Cp = (p - p_inf)/(1/2) with p_inf = p_max - 1/2 (stagnation pressure). Ue = sqrt(1 - Cp) (wall pressure taken as edge pressure,
as for the measured input in Part 1). The path starts at the stagnation point (maximum pressure) and runs over the nose to the
upper trailing edge; s is the arc length along it.
"""
import csv, math
from pathlib import Path
root = Path(__file__).resolve().parents[1]; S = root / "cases/naca2412/su2"
nxt = {}
for l in open(S / "airfoil_marker_lines.txt"):
    a, b = map(int, l.split()); nxt.setdefault(a, []).append(b); nxt.setdefault(b, []).append(a)
for tag in ("12p4", "10p326", "11p0"):
    pts = {int(r["PointID"]): (float(r["x"]), float(r["y"]), float(r["Pressure"]))
           for r in csv.DictReader(open(S / f"surface_a{tag}.csv"), skipinitialspace=True)}
    assert set(pts) == set(nxt), "surface points and marker connectivity differ"
    pmax = max(p for _, _, p in pts.values()); start = max(pts, key=lambda k: pts[k][2])
    # walk from the stagnation point in the direction that reaches the nose (smaller x) first
    a, b = nxt[start]
    prev, cur = start, (a if pts[a][0] < pts[b][0] else b)
    path = [start, cur]
    while True:
        n = [k for k in nxt[cur] if k != prev][0]
        if pts[n][0] < pts[cur][0] and pts[cur][0] > 0.99: break          # passed the upper trailing edge
        prev, cur = cur, n; path.append(cur)
        if len(path) > len(pts): raise SystemExit("walk did not terminate")
    assert min(pts[k][0] for k in path) < 1e-3 and pts[path[-1]][1] > 0, "path must pass the nose and end on the upper surface"
    s = 0.0; out = []
    for i, k in enumerate(path):
        x, y, p = pts[k]
        if i: s += math.hypot(x - pts[path[i - 1]][0], y - pts[path[i - 1]][1])
        cp = (p - (pmax - 0.5)) / 0.5
        out.append((x, s, math.sqrt(max(0.0, 1 - cp))))
    with open(root / f"cases/naca2412/su2/upper_edge_su2_a{tag}.csv", "w") as f:
        f.write("x_over_c,s_over_c,ue_over_uinf\n")
        for x, s_, u in out: f.write(f"{x:.8g},{s_:.8g},{u:.8g}\n")
    print(f"a{tag}: {len(out)} points, stagnation at x/c={pts[start][0]:.5f}, upper TE x/c={out[-1][0]:.4f}, s_TE={out[-1][1]:.4f}")
