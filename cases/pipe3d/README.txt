Averages from the 3D solver (src/pipe3d), used by scripts/plot_pipe3d.py. Lengths in pipe radii unless stated, velocities in bulk velocities, Re = 2617 on the radius.
unheated_{fine,base}_profiles.csv   periodic pipe of 30 radii, averages in time, x and theta; fine: 576 x 96 x 192 cells (x, r, theta), t = 380 to 450; base: 384 x 64 x 128, t = 320 to 440
unheated_{fine,base}_history.csv    wall shear stress of the same runs (tau_gen, in rho U^2)
heated_{A,B}_base.csv               heated pipe of 40 diameters, 1024 x 64 x 128 cells, with (A) and without (B) gravity: wall temperature [K] and bulk enthalpy rise [1e5 J/kg]
                                    of four copies started from different turbulence, t = 270 to 350
heated_{A,B}_base_central.csv       the same continued with central differences for the enthalpy (adv=central clipmax=10), t = 370 to 450 (A, two copies) and 450 to 530 (B, four copies, which settle slowly)
heated_B_fine_central.csv           B with central differences on 1536 x 96 x 192 cells (ngen=192, dt=2.5e-3 cfl=1.4, clipmax=10), two runs: copy 1 from a settled central field of the main grid (t = 450),
                                    averaged over t = 530 to 580; copy 2 from a limited field on the finer grid (t = 303), averaged over t = 385 to 435
heated_B_fine.csv                   B with the limited scheme on the same grid, one run from the limited field at t = 303, t = 350 to 400
resolution_A_8MPa.csv               cell size over the Batchelor length next to the wall, from one field of the failed case
heated_{A,B}_base_mp5.csv           the fifth-order scheme MP5 for the enthalpy (adv=mp5 clipmax=1), from the same fields, t = 380 to 450; two copies of A; four of B
heated_B_central_maxima.csv         highest wall temperature [K] anywhere on the wall in the four central runs of B, averaged over 10 time units from t_start; the scheme was changed at t = 350
heated_{A,B}_coarse{,_central,_mp5}.csv  the three schemes on 640 x 40 x 80 cells (ngen=80, dt=8e-3 cfl=1.2), started from the fields at t = 350, averaged over t = 390 to 470, two copies each
heated_{A,B}_coarse_small_dt.csv    limited scheme on the coarser grid with dt=2.5e-3 instead of 8e-3, t = 390 to 470 (A: one copy, to 465; B: two copies)
constant_properties_{koren,mp5,central}.csv  properties constant at those of 8 MPa and 301.15 K, no gravity, re=2681.2 qw=30870, 640 x 64 x 128 cells over 25 diameters, t = 550 to 630, two copies each
heated_A_8MPa_{mp5,central}.csv     the failed case with the other two schemes, from the fields at t = 470, t = 500 to 580 (MP5) and 530 to 610 (central), two copies each
heated_B_8MPa_{mp5,central}.csv     the case without gravity at 8 MPa with the other two schemes, from the fields at t = 470, t = 500 to 580 (MP5, two copies) and 570 to 650 (central, four copies)
heated_B_central_coldflat.csv       B with central differences and the density below the inlet enthalpy held at its inlet value, t = 610 to 680, two copies; heated_A_8MPa_central_coldflat.csv: the failed case, t = 690 to 760
heated_A_8MPa_{30D,40D}.csv         the failed case with a heated pipe of 30 diameters (nx=768 lx=60) and of 40, limited scheme, two pairs from common fields, t = 510 to 590
heated_D{,_central}.csv             case D of He (2021): table=co2_8p57MPa.csv with the density held at its inlet value, g=0, limited (t = 600 to 680) and central (t = 720 to 780), two copies each
heated_B_coarse_tests.csv           why the schemes differ: B on 640 x 40 x 80 cells (ngen=80, dt=8e-3 cfl=1.2), two copies of each, from the fields of the limited or the central scheme at t = 470, t = 570 to 650:
                                    limited (adv=koren), central (adv=central), guarded_0p05 and guarded_0p005 (adv=guarded guard=0.05 and 0.005), and limited and central with changed property tables:
                                    coldflat (density below the inlet enthalpy held at its inlet value), rhoonly (viscosity, conductivity and heat capacity at their inlet values), rhoconst (density at its inlet value)
heated_B_directions.csv             B on 640 x 40 x 80 cells refined 1.6 times in the named directions only (x: nx=1024 ngen=128; r: nr=64; theta: nt=128), limited and central, t = 570 to 650, two copies each
heated_B_coarse_enthalpy_{limited,central}.csv  B on 640 x 40 x 80 cells with the enthalpy alone on 1280 x 40 x 160 (hgrid=2); central: two copies from t = 470, t = 570 to 650; limited: one run from an earlier one with
                                    the same option (t = 650), t = 680 to 760
cold_fraction_coarse.csv            fluid colder than the inlet and heat lost in the first four of these tests
heated_A_8MPa_fine.csv              the failed case with the limited scheme on 1280 x 96 x 256 cells over 25 diameters (nx=1280 lx=50 ngen=256 nr=96 nt=256), one run from the field at t = 470, t = 520 to 600
heated_A_8MPa_fine_central.csv      the failed case with central differences on the same grid (clipmax=10), two runs: copy 1 from a settled central field of the main grid (t = 610), t = 640 to 690; copy 2 from a limited field on this grid (t = 555), t = 595 to 635
near_wall_flux.csv                  heat flux next to the wall in shares of the wall flux, from the averages of the runs above (src/pipe3d/near_wall_flux.py): {A,B} with and without gravity at 8.57 MPa, main or finer grid,
                                    scheme, copy; the four limited and the central copies as in the files above
mean_profiles.csv                   mean axial velocity, density, temperature and Favre turbulent shear stress at x/D = 2, 10, 20, 30, 38, over one diameter and the four limited copies of the main grid,
                                    {A,B} with and without gravity at 8.57 MPa (src/pipe3d/mean_profiles.py); shear_min and shear_max give the range of the copies
cold_fraction.csv                   share of the volume whose enthalpy is more than 1 kJ/kg below that of the inlet, mean over the averaging time and the copies
heated_{A,B}_8MPa.csv               the cases of Bae et al. (2005) at 8 MPa: upward flow, radius=1e-3 qw=30870 g=-9.81 (A, two copies); no gravity, radius=5e-4 qw=61740 g=0 (B, four copies);
                                    re=2681.2 table=cases/sco2/independent/co2_8MPa_480K.csv, otherwise as the heated runs below, t = 390 to 470. References: cases/sco2/independent/bae2005_dns_{A,B}.csv
Options of the runs (pipeflow dns ...):
  unheated, finer grid   nx=0 ngen=576 lgen=30 nr=96 nt=192 b=2.0 re=2617 dt=2.5e-3 t_end=450 stat_from=380 stat_every=20 restart=...
  unheated, base grid    nx=0 ngen=384 lgen=30 nr=64 nt=128 b=2.0 re=2617 dt=4e-3 t_end=440 stat_from=320 stat_every=20 restart=...
  heated                 nx=1024 lx=80 ngen=128 lgen=10 nr=64 nt=128 b=2.0 table=cases/sco2/independent/co2_8p57MPa.csv qw=30870 g=-9.81 (A) or 0 (B)
                         dt=4e-3 cfl=1.4 passes=2 t_end=350 stat_from=270 stat_every=10 restart=...
All started from a developed turbulent field (see src/pipe3d/README.md); the four copies from the same one with different small disturbances (SEED=n NOISE=0.01 of regrid.py).
Each of the eight heated runs took about 3 hours on one node of 36 cores.
