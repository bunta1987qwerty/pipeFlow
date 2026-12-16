# pipeFlow

Boundary-layer, duct-flow and heated supercritical-CO2 pipe-flow solvers in C++17, with the cases, checks and scripts
behind two papers:

1. **Integral boundary-layer prediction of transition, separation and drag on two airfoils, and what it takes to match
   the measurements** (`papers/airfoil`). NACA 2412 and EQH 1260; Thwaites, Cebeci-Smith, Abu-Ghannam & Shaw, Head,
   Squire-Young; then transition length in the separation bubble, and edge velocities from XFOIL and SU2.
2. **What a calculation needs to predict heat-transfer deterioration in supercritical CO2** (`papers/pipe`).
   Variable-property heated pipe flow with gravity, with mixing-length, Myong-Kasagi, SST and Spalart-Allmaras closures;
   the constant-property pipes, channels, annuli and rectangular ducts behind the solver are in the appendices.

## Programs

| Program | Purpose |
|---|---|
| `airfoil`, `airfoil_drag`, `wake_drag` | integral boundary layer along a surface with prescribed edge velocity; forces and drag |
| `pipe_march` | developing flow in a pipe, plane channel or annulus (parabolized, laminar or mixing length, rough walls) |
| `pipe_integral` | the integral methods with the core velocity fixed by conservation of mass |
| `pipe_rect` | laminar developing flow in a rectangular duct |
| `pipe_thermal` | heated pipe flow with real-fluid properties from a table, gravity and four turbulence closures |

The options of each program are listed at the top of its source file in `src/app/`.

## Build

    cmake -S . -B build-local -DCMAKE_BUILD_TYPE=Release
    cmake --build build-local -j 8
    ctest --test-dir build-local -L airfoil

Requires a C++17 compiler and CMake. The scripts need Python 3 with numpy and matplotlib.

## Example: CO2 at 8 MPa in a heated vertical tube

    mkdir -p results
    build-local/pipe_thermal --table cases/sco2/co2_8MPa.csv --diameter 0.0078 --mass-flux 314 --inlet-T 288.15 \
        --wall-flux 30000 --heat-start 0.312 --heat-end 1.521 --x-end 1.521 --gravity -9.81 \
        --cells 250 --cluster 3.5 --dx-max-over-d 0.05 --develop 100 --turbulence mk --density-correction 1 --out results/example

All quantities are in SI units. `--gravity -9.81` is upward flow and `--gravity 0` switches buoyancy off.
A run with a station that did not converge ends with exit status 2.

## Reproduce the papers

    scripts/rebuild_all.sh                                  # all cases, checks, figures and the numbers quoted in the text
    python3 scripts/build_papers.py airfoil pipe --pdf      # the two papers (needs a LaTeX installation with REVTeX 4.2)

The rectangular ducts take most of the time. Every computed number in the text is a macro written by the `scripts/plot_*.py`
scripts from the results. XFOIL (set `XFOIL=/path/to/xfoil`) and SU2 are needed only to regenerate the edge velocities
stored in `cases/naca2412/`.

## What to trust

- Constant-property ducts agree with exact solutions, published entrance data and DNS within the limits given in the paper.
- In supercritical CO2, heat-transfer deterioration is reproduced in kind, not in size: the height of the
  wall-temperature peak depends strongly on the closure, and no closure tested here predicts the peaks of all cases.
- The marching equations neglect axial diffusion and cannot represent reversed flow.

## Data from other sources

Measured and DNS values in `cases/` were taken from the publications named in each file or folder and in the papers.
The pipe DNS data in `cases/ducts/` are from the database of S. Pirozzoli and co-workers, Sapienza University of Rome
(http://newton.dma.uniroma1.it, CC BY 4.0). CO2 properties were tabulated with CoolProp.

## Licence

MIT, see `LICENSE`. It covers the code, not the data from other sources.
