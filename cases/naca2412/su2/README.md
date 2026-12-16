# SU2 RANS check for stage 2 (NACA 2412, Re 2.2e6)

Incompressible RANS, Spalart-Allmaras, fully turbulent; SU2 8.3.0 (MPI build) on a Linux cluster.
Mesh: `verification/su2_naca2412/meshes/naca2412_smooth.geo` (Gmsh; 146,128 elements, first cell 1.25e-6 c, far field 50 c).

- `case_a12p4.cfg`, `history_a12p4.csv`, `surface_a12p4.csv`: alpha 12.4 deg (run `smooth_continue5`, restart chain of earlier runs).
- `case_a10p326.cfg`, `history_a10p326.csv`, `surface_a10p326.csv`: alpha 10.326 deg (XFOIL lift-matched incidence),
  restarted from the 12.4 deg solution with only the free-stream direction and ITER changed (12,000 iterations, 16 ranks, 9 min 43 s).
- `airfoil_marker_lines.txt`: the airfoil-marker line elements of the mesh (point ordering for the edge-velocity path).
- `upper_edge_su2_*.csv`: written by `scripts/stage2_su2_edges.py`.

Both solutions reach rms[P] < 1e-7 but oscillate slowly (CL 0.2-0.4 %, CD up to 9 %), probably trailing-edge shedding; only lift and
wall pressure are used. See `run_su2.sh` for the job script.

11.0 deg (lift-matched, added 2026-12-14): case_a11p0.cfg, restarted from the
10.326 deg solution, 12000 iterations, 9 min on 16 cores. Final C_L = 1.338; rms[P] = 1e-7.85, rms[U] = 1e-6.81.
Files: history_a11p0.csv, surface_a11p0.csv, upper_edge_su2_a11p0.csv.
