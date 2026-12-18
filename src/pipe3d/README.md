# pipe3d: direct numerical simulation of heated pipe flow at supercritical pressure

The three-dimensional part of pipeFlow (`pipeflow dns`). It solves the flow of a fluid with strongly varying properties in a vertical or gravity-free pipe, without a turbulence
model. Whether the grid of the heated runs resolves the turbulence near the hot wall has not been shown yet. One C++17 source with OpenMP and FFTW.

## Quick start

    ctest --test-dir build-local -L dns              # test suite, about half a minute
    verification/check_pipe3d_laminar.sh             # heated laminar CO2 against the 2D solver, 6 to 11 minutes
    python3 scripts/plot_pipe3d.py                   # figure and numbers of the paper, from the stored averages in cases/pipe3d

    # 1. unheated turbulent pipe (the inflow generator), then 2. the heated pipe fed by it (hours)
    build-local/pipeflow dns nx=0 ngen=128 nr=64 nt=128 b=2 re=2617 steps=40000 noise=0.6 out=gen
    build-local/pipeflow dns nx=1024 ngen=128 nr=64 nt=128 b=2 table=cases/sco2/independent/co2_8p57MPa.csv qw=30870 g=-9.81 dt=4e-3 cfl=1.4 passes=2 t_end=350 steps=100000 stat_from=270 restart=gen.ckpt out=caseA

At low Reynolds numbers step 1 can fall back to laminar flow from weak disturbances. Start it at a higher `re` first, then restart at the target. Grids are changed with `regrid.py`.

## State of validation

| Case | Compared with | Result |
|---|---|---|
| Exact decay of viscous modes, energy conservation, balances, restart | exact | passed, `test.sh` |
| Heated laminar CO2, with and without gravity | 2D marching solver of this code | wall temperature within 0.006 K, friction within 0.2% |
| Unheated turbulent pipe, Re 5234 on the diameter, 576 x 96 x 192 cells | DNS of Pirozzoli et al. (2021) | mean velocity within 1%, peaks of the fluctuations within 2%, friction 1.7% higher |
| Heated CO2, upward flow (case A) | DNS of He (2021) | peak reproduced; wall temperature within 1.0 K RMS with the limited scheme, 1.8 K with the central one, which differ from each other by up to 5 K |
| Heated CO2, no gravity (case B) | DNS of He (2021) | **does not agree** with the limited scheme: wall hotter by up to 8 K. The central scheme is up to 11 K colder (1.2 K RMS from He) but leaves the physical range |
| Heated CO2 at 8 MPa, no gravity | DNS of Bae et al. (2005), Nguyen et al. (2022), Nemati (2016) | RMS 2.9, 1.7 and 4.7 K; the first two within 10% of the rise; hotter than both at 29 D, where the references end (5.8 and 3.8 K) |
| Heated CO2 at 8 MPa, upward flow | the same two | **does not agree**: peak 6 to 7 K too hot and 3 to 4 D too far downstream, RMS 6.5 and 4.5 K, cause unknown. Nemati (2016): RMS 3.2 K, peak 5 K lower and 2 D further downstream. The three references differ among themselves by RMS 2.9 to 4.8 K |

The heated turbulent wall temperature depends on the scheme for the advected enthalpy (`adv`) on the grids used so far (1024 x 64 x 128 cells and 1.6 times coarser): `central` gives a wall up to 11 K colder than `koren`, with fluid colder than the inlet; `mp5` stays within 1.5 K of `koren` on the finer of the two grids. Heated turbulent wall temperatures are not validated.

## Equations

Low Mach number: properties depend on enthalpy only, at one pressure, from a table. Lengths are in pipe radii, velocities in inlet bulk velocities, density, viscosity and
conductivity relative to the inlet, enthalpy in 1e5 J/kg above the inlet.

    d rho/dt + div(G) = 0,  G = rho u
    dG/dt + div(G u) = -grad p + div(2 mu (S - div(u)/3)) / Re + (rho - 1) g
    rho dh/dt = h div(G) - div(G h) + div(k grad T) / (Re Pr)

In these equations `T` stands for `cp_in (T - T_in) / 1e5` and `g` for `g R / U_in^2`; the option `g` is in m/s2. `Re` uses the radius (half the usual diameter value). Left out: viscous heating, pressure work, radiation, wall conduction, the effect of pressure drop on properties.

## Method

- Cylindrical staggered grid, uniform in x and theta, tanh-clustered to the wall (`b`). Second-order central differences; the axis is crossed, not excluded.
- Three-stage low-storage Runge-Kutta; theta-diffusion implicit (Crank-Nicolson) for r < `rimp`. Pressure: FFT in theta and x, tridiagonal in r, exact to rounding.
- Advected enthalpy: Koren limiter (`adv=koren`), or the fifth-order scheme MP5 of Suresh and Huynh (`adv=mp5`), which damps less. MP5 falls back to Koren within two cells of the wall, axis, inlet and outlet. It is not strictly bounded: a square wave in one dimension overshoots by up to 1% at cfl 0.4 and not at 0.2, and in heated runs about a millionth of the fluid is slightly colder than the inlet. Central differences (`adv=central`) create fluid colder than the inlet at sharp fronts and leave the property table. `adv=guarded` takes the central value except at faces where one of the two cells lies within `guard` (default 0.05, in 1e5 J/kg) of the inlet enthalpy, where it takes Koren's; a test scheme, not proved bounded, which makes almost no fluid colder than the inlet and loses about 0.05% of the wall heat.
- `hgrid=2`: the enthalpy alone on a grid twice as fine in x and theta, the flow and the pressure on the given one. The fine cells carry the enthalpy and the properties; the flow sees their means. The fine mass fluxes keep the mean of the coarse ones, and inside each coarse cell they are chosen so that continuity holds with the expansion of each fine cell, which is solved cell by cell to 1e-12; what remains is the error of the coarse cell, printed in the log. Cost about 2.5 to 3 times per step. Needs a property table and `drho=rate`, not with `adv=mp5`. The checkpoint gets a second file `.ckpt.scalar`; time records and frames keep coarse temperatures.
- Thermal expansion: div G = -(d rho/dh)(dh/dt) at the end of each sub-step (`drho=rate`). Density differences (`drho=step`) lose about 1% of the wall heat at dt = 4e-3.
- Conduction through the integral K(h) of k/cp, which follows the variation of cp between two cells; its accuracy is that of the table and of the grid. Uniform heat flux from z = 0; convective outlet.

## Options (key=value; unknown keys are refused)

| | |
|---|---|
| `nx ngen nr nt` | cells: heated pipe, periodic generator, radius, circumference. `nx=0`: generator alone; `ngen=0`: parabolic inflow |
| `lx lgen b` | lengths in radii (default 80/1024 per cell); wall clustering |
| `dt cfl t_end steps` | time step, or its upper limit when `cfl` > 0 (then also kept within the diffusion limit; 1.0 is a sensible value); end time; largest number of steps |
| `table tin qw g radius` | property table, inlet temperature (K), wall heat flux (W/m2), gravity along the flow (-9.81: upward), radius (m) |
| `re` | Reynolds number on the radius |
| `stat_from stat_every` | start time of the averages and steps between samples |
| `ckpt restart resume` | steps between checkpoints; start from one; `resume=1` also continues its averages |
| `log clipmax` | steps between log lines; largest excursion from the table before the run stops |
| `adv guard drho hgrid rimp noise laminar` | schemes (above); start-up disturbances |

SIGTERM makes the run finish its step, save and stop.

## Output

`OUT_pipe_wall.csv` (wall and bulk temperature, shear, along x), `OUT_pipe_profiles.csv` (averages and products for turbulent stresses and heat fluxes), the same with `_gen` for the
generator, `OUT_history.csv`, `OUT.ckpt` with `.gen` and `.pipe` (averages). Watch these in the log: `cfl` below about 1.5, `div` at rounding level, `clip` 0, `cold` 0, `lost: heat` near 0%.

`heat_transfer.py OUT TABLE.csv` turns the averages into Nusselt number, friction factor and the radial heat flux split into turbulence, mean flow and conduction. `graetz.py` compares a laminar run with
the exact entrance solution: Nusselt number within 0.3% for z/D > 1, friction within 0.1% (32 rings).

`near_wall_flux.py TABLE.csv RESULT.csv NAME=OUT ...` gives the same split next to the hot wall for several runs, checked against the balance from the wall inward.

`mean_profiles.py RESULT.csv CASE=OUT1,OUT2,... ` gives mean radial profiles of velocity, temperature and turbulent shear stress at a few sections, averaged over the copies of a case.

`viz_extract.py OUT.ckpt B LENGTH FIELD.npz` takes the instantaneous velocity and temperature from a checkpoint, and `viz.py DIR NAME=FIELD.npz ...` draws slices, sections, maps next to the wall and vortices (the last needs pyvista). The instantaneous pictures of the pipe-flow paper were drawn this way from the final fields of one limited run of each case on the main grid (B = 2, LENGTH = 80); the fields themselves are too large to be stored here.

`budget.py OUT` gives the budget of turbulent kinetic energy in the unheated pipe and compares it with the published one (turbulent transport is the remainder, not measured separately).

## Known limits

- The friction of the unheated pipe is about 4% above the published value on the grid of the heated runs. Use the finer grid when friction matters.
- Fields converge with first order in dt, with a small constant (3e-5 of h at dt = 4e-3).
- One shared-memory node only. Uniform wall heat flux only. Used only for CO2 at 8 and 8.57 MPa so far. `make_table.py` makes tables for other pressures and fluids
  (needs CoolProp; supercritical pressure only).
## What a run stores
- `OUT.ckpt`: the latest complete field; `keep=M` also keeps every M-th one as `OUT.t<time>.ckpt` (0.4 GB on 1024 x 64 x 128 cells).
- `series=N`: `OUT_series.bin`, every N steps for every cross-section: mean and rms wall temperature, wall shear, bulk enthalpy, mass flux, turbulence energy, shear stress, centre velocity (33 kB per sample at nx=1024).
- `frames=N`: complete fields in single precision for pictures and video.
- `OUT_settings.txt`: build and all options of each start; `OUT_history.csv`, `OUT_pipe_wall.csv`, `OUT_pipe_profiles.csv`: friction history and running averages.
