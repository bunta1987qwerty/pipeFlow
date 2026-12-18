# pipeFlow

Work in progress (December 2026): the three-dimensional simulations in particular are preliminary.

One code for viscous flow on airfoils and in pipes: two-dimensional boundary layers, ducts, heated pipes of supercritical
CO2 with turbulence models, and the same pipe in three dimensions without one. C++17, with the cases, checks and scripts
behind two papers:

1. **Integral boundary-layer prediction of transition, separation and drag on two airfoils, and what it takes to match
   the measurements** (`papers/airfoil`). NACA 2412 and EQH 1260; Thwaites, Cebeci-Smith, Abu-Ghannam & Shaw, Head,
   Squire-Young; then transition length in the separation bubble, and the interaction of the
   boundary layer with the outer flow (panel method with displacement sources). The whole program is one file: `standalone/ibl_airfoil.cpp`.
2. **From an airfoil to a heated pipe: extension of a boundary-layer code to supercritical CO2, and what it needs to
   predict heat-transfer deterioration** (`papers/pipe`). The airfoil code is extended to ducts, to heated pipes and to 3D.
   Variable-property heated pipe flow with gravity, with mixing-length, Myong-Kasagi, SST and Spalart-Allmaras closures;
   constant-property pipes, channels, annuli and rectangular ducts; direct simulation of one heated pipe.

## Programs

`pipeflow FLOW ...` starts the solver for a flow; `pipeflow FLOW --help` shows its options and an example.

| Command | Program | Flow |
|---|---|---|
| `pipeflow airfoil` | `ibl_airfoil` | 2D airfoil: boundary layer, transition, bubble, outer flow with interaction, drag |
| `pipeflow integral` | `pipe_integral` | the integral methods of the airfoil in a duct |
| `pipeflow duct` | `pipe_march` | 2D developing flow in a pipe, plane channel or annulus, laminar or turbulent |
| `pipeflow rect` | `pipe_rect` | laminar developing flow in a rectangular duct |
| `pipeflow heated` | `pipe_thermal` | 2D heated pipe with real-fluid properties, gravity and four turbulence closures |
| `pipeflow dns` | `pipe3d` | 3D unsteady pipe flow, heated or not, without a turbulence model (`src/pipe3d/README.md`) |

`airfoil`, `airfoil_drag` and `wake_drag` are the separate programs from which the single-file airfoil program was made; the checks compare them.
The options of each program are listed at the top of its source file in `src/app/`.

## Build

    cmake -S . -B build-local -DCMAKE_BUILD_TYPE=Release
    cmake --build build-local -j 8
    ctest --test-dir build-local              # about 5 minutes; -L airfoil or -L dns for a part

Requires a C++17 compiler and CMake. The 3D solver also needs OpenMP and FFTW3 and is left out when they are missing.
The checks and scripts need Python 3 with numpy and matplotlib; choose another interpreter with
`-DPython3_EXECUTABLE=/path/to/python3`.

## Example: CO2 at 8 MPa in a heated vertical tube

    mkdir -p results
    build-local/pipeflow heated --table cases/sco2/co2_8MPa.csv --diameter 0.0078 --mass-flux 314 --inlet-T 288.15 \
        --wall-flux 30000 --heat-start 0.312 --heat-end 1.521 --x-end 1.521 --gravity -9.81 \
        --cells 250 --cluster 3.5 --dx-max-over-d 0.05 --develop 100 --turbulence mk --density-correction 1 --out results/example

All quantities are in SI units. `--gravity -9.81` is upward flow and `--gravity 0` switches buoyancy off.
A run with a station that did not converge ends with exit status 2.

## Reproduce the papers

    scripts/rebuild_all.sh                                  # all cases, checks, figures and the numbers quoted in the text
    python3 scripts/build_papers.py airfoil pipe --pdf      # the two papers (needs a LaTeX installation with REVTeX 4.2)

The finished papers are `papers/airfoil/main.pdf` and `papers/pipe/main.pdf`. The package holds the code and the data needed to reproduce the results, but no generated figures or tables: the commands above make them. The three instantaneous pictures of the pipe paper need flow fields too large to store; a rebuilt paper shows a placeholder for them, and `src/pipe3d/viz.py` draws them from a checkpoint of a run (`src/pipe3d/README.md`).

It takes about half an hour on four cores; the rectangular ducts take most of it. Every computed number in the text is a macro written by the `scripts/plot_*.py`
scripts from the results. XFOIL (set `XFOIL=/path/to/xfoil`) and SU2 are needed only to regenerate the reference
calculations stored in `cases/naca2412/`.

## What to trust

- Constant-property ducts agree with exact solutions, published entrance data and DNS within the limits given in the paper.
- In supercritical CO2, heat-transfer deterioration is reproduced in kind, not in size: the height of the
  wall-temperature peak depends strongly on the closure, and no closure tested here predicts the peaks of all cases.
- The 3D solver agrees with the 2D one in laminar heated flow, with published DNS in an unheated turbulent pipe, and with
  one of two published heated cases. In the other (no gravity) its wall is up to 8 K hotter; the cause is not known.
- The marching equations neglect axial diffusion and cannot represent reversed flow.

## Data from other sources

Measured and DNS values in `cases/` were taken from the publications named in each file or folder and in the papers.
The pipe DNS data in `cases/ducts/` are from the database of S. Pirozzoli and co-workers, Sapienza University of Rome
(http://newton.dma.uniroma1.it, CC BY 4.0). CO2 properties were tabulated with CoolProp.

## Licence

MIT, see `LICENSE`. It covers the code, not the data from other sources.
