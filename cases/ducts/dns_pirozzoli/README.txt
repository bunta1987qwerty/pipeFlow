DNS DATABASE OF TURBULENT FLOWS — Turbulent pipe flow
=====================================================
https://newton.dma.uniroma1.it/pipe/

Incompressible DNS of smooth-pipe flow up to Re_τ ≈ 12000: profiles, spectra,
flow fields

Authors: Sergio Pirozzoli, Joshua Romero, Massimiliano Fatica, Roberto
Verzicco, Paolo Orlandi

DESCRIPTION
-----------
Direct numerical simulation of fully developed incompressible turbulent flow
in a smooth circular pipe of radius R, driven at constant flow rate, with a
second-order finite-difference solver in cylindrical coordinates on a
staggered grid (Verzicco & Orlandi 1996), ported to GPUs with CUDA Fortran and
OpenACC, periodic in z (L_z = 15R unless stated).

Current release (2024–2025; Pirozzoli, JFM 989 A5; Pirozzoli & Wei, JFM 1010
A10): series B–G at bulk Reynolds number Re_b = 17000–612000 (Re_τ ≈
500–12000) with long averaging, plus three sensitivity runs at Re_τ ≈ 1140
(finer radial grid, 30R and 45R pipes). Use these data by default. Legacy
release (2021; Pirozzoli et al., JFM 926 A28): six earlier runs at Re_b =
5300–285000 (Re_τ ≈ 180–6000), kept unchanged because they are cited in that
paper; for Re_τ ≥ 500 they are superseded by the current release (different
runs: finer radial grids, shorter averaging). The animations come from the
legacy runs.

Available: one-point statistics in wall units, global flow properties,
premultiplied azimuthal spectra of velocity components and pressure (1-D cuts
as text, full λ–y maps as compressed files), u_z–u_r co-spectra for two cases,
and instantaneous axial-velocity planes (near-wall shells for all new cases, a
cross-section at Re_τ ≈ 12000) with images.

REFERENCES — please cite when using these data
----------------------------------------------
[1] S. Pirozzoli (2024). On the streamwise velocity variance in the near-wall
region of turbulent flows. J. Fluid Mech. 989, A5.
https://doi.org/10.1017/jfm.2024.467
[2] S. Pirozzoli, T. Wei (2025). On pressure fluctuations in the near-wall
region of turbulent flows. J. Fluid Mech. 1010, A10.
https://doi.org/10.1017/jfm.2025.264
[3] S. Pirozzoli, J. Romero, M. Fatica, R. Verzicco, P. Orlandi (2021). One-
point statistics for turbulent pipe flow up to Re_τ ≈ 6000. J. Fluid Mech.
926, A28.  https://doi.org/10.1017/jfm.2021.727

LICENSE
-------
All data on this site are released under the Creative Commons Attribution 4.0
International license (CC BY 4.0): you may share and adapt them for any
purpose, provided you cite the reference paper(s) given for each dataset.

CASES
-----
  Case (paper)              Data release                          Re_b = 2Ru_b/ν  Re_τ = u_τR/ν  f = 8τ_w/(ρu_b²)  N_θ × N_r × N_z   L_z  averaging time T u_τ/R
  ------------------------  ------------------------------------  --------------  -------------  ----------------  ----------------  ---  ----------------------
  B                         2024–2025 (JFM 989 A5, JFM 1010 A10)  17000           495.6          0.02719           768×96×768        15R  192.9                 
  C                         2024–2025 (JFM 989 A5, JFM 1010 A10)  44000           1132.2         0.02119           1792×164×1792     15R  50.4                  
  C-FY (finer radial grid)  2024–2025 (JFM 989 A5, JFM 1010 A10)  44000           1132.2         0.02122           1792×328×1792     15R  46.1                  
  C-L (longer pipe)         2024–2025 (JFM 989 A5, JFM 1010 A10)  44000           1132.3         0.02119           1792×164×3584     30R  52.8                  
  C-LL (longest pipe)       2024–2025 (JFM 989 A5, JFM 1010 A10)  44000           1131.0         0.02114           1792×164×5376     45R  45.3                  
  D                         2024–2025 (JFM 989 A5, JFM 1010 A10)  82500           1972.0         0.01828           3072×243×3072     15R  45.1                  
  E                         2024–2025 (JFM 989 A5, JFM 1010 A10)  133000          3026.8         0.01657           4608×327×4608     15R  26.9                  
  F                         2024–2025 (JFM 989 A5, JFM 1010 A10)  285000          6006.4         0.01421           9216×546×9216     15R  18.2                  
  G                         2024–2025 (JFM 989 A5, JFM 1010 A10)  612000          12054.5        0.01242           18432×1024×18432  15R  6.99                  
  A (2021)                  2021 (JFM 926 A28)                    5300            180.3          0.037             256×67×256        15R  204.0                 
  B (2021)                  2021 (JFM 926 A28)                    17000           495.3          0.02716           768×140×768       15R  87.4                  
  C (2021)                  2021 (JFM 926 A28)                    44000           1136.6         0.02136           1792×270×1792     15R  25.9                  
  D (2021)                  2021 (JFM 926 A28)                    82500           1976.0         0.01836           3072×399×3072     15R  22.4                  
  E (2021)                  2021 (JFM 926 A28)                    133000          3028.1         0.01659           4608×540×4608     15R  16.6                  
  F (2021)                  2021 (JFM 926 A28)                    285000          6019.4         0.01428           9216×910×9216     15R  8.32                  

DATA FILES
----------
Tabular files are plain ASCII, one row per point, columns separated by blanks.
Lines that do not contain only numbers (headers, lines starting with '#' or
'*') are comments.

* Mean velocity, pressure and Reynolds-stress profiles (current release 2024, Re_τ ≈ 500–12000)
  Statistics of the new DNS series (cases B–G of Pirozzoli 2024, JFM 989 A5),
  wall units. The row on the pipe axis is not included.
  Format: ASCII columns; header lines start with %
  Files:
    stat_new/Pipe_profiles_Retau500.dat              Retau500                 16.1 kB
    stat_new/Pipe_profiles_Retau1140.dat             Retau1140                27.0 kB
    stat_new/Pipe_profiles_Retau2000.dat             Retau2000                39.7 kB
    stat_new/Pipe_profiles_Retau3000.dat             Retau3000                53.2 kB
    stat_new/Pipe_profiles_Retau6000.dat             Retau6000                88.5 kB
    stat_new/Pipe_profiles_Retau12000.dat            Retau12000              165.5 kB
  Columns:
      1  y⁺: wall distance (R − r)u_τ/ν at the radial cell centres
      2  U_z⁺: mean axial velocity, wall units
      3  P⁺: mean pressure minus mean wall pressure, divided by ρu_τ²
      4  ⟨u_z'u_z'⟩⁺: axial velocity variance
      5  ⟨u_r'u_r'⟩⁺: radial velocity variance (interpolated to cell centres)
      6  ⟨u_θ'u_θ'⟩⁺: azimuthal velocity variance
      7  ⟨u_z'u_r'⟩⁺: Reynolds shear stress with u_r positive away from the
         axis (towards the wall); equals −⟨u'v'⟩⁺ with v pointing away from
         the wall, so it is positive and ⟨u_z'u_r'⟩⁺ + dU⁺/dy⁺ = 1 − y/R
      8  ⟨p'p'⟩⁺: pressure variance, divided by (ρu_τ²)²

* Profiles of the sensitivity runs at Re_τ ≈ 1140 (finer radial grid, 30R and 45R long pipes)
  Same quantities and layout as the current-release profiles (stat_new), for
  cases C-FY, C-L and C-LL (JFM 989 A5, table 1). Rows from the wall to the
  second cell from the axis; the row of the cell next to the axis is not
  included.
  Format: ASCII columns; header lines start with #
  Files:
    stat_2025/Retau1140_FY/Pipe_profile_Retau1140_FY.dat Retau1140_FY             53.9 kB
    stat_2025/Retau1140_L/Pipe_profile_Retau1140_L.dat Retau1140_L              27.5 kB
    stat_2025/Retau1140_LL/Pipe_profile_Retau1140_LL.dat Retau1140_LL             27.5 kB
  Columns:
      1  y⁺: wall distance (R − r)u_τ/ν at the radial cell centres
      2  U_z⁺: mean axial velocity, wall units
      3  P⁺: mean pressure minus mean wall pressure, divided by ρu_τ²
      4  ⟨u_z'u_z'⟩⁺: axial velocity variance
      5  ⟨u_r'u_r'⟩⁺: radial velocity variance (interpolated to cell centres)
      6  ⟨u_θ'u_θ'⟩⁺: azimuthal velocity variance
      7  ⟨u_z'u_r'⟩⁺: Reynolds shear stress with u_r positive away from the
         axis (towards the wall); equals −⟨u'v'⟩⁺ with v pointing away from
         the wall, so it is positive and ⟨u_z'u_r'⟩⁺ + dU⁺/dy⁺ = 1 − y/R
      8  ⟨p'p'⟩⁺: pressure variance, divided by (ρu_τ²)²

* Global flow properties of the 2024–2025 runs (one row per case)
  Global quantities of each run (flowprop.dat, written by the post-processing
  program statistics.f), one row per run. Peaks are from a parabolic fit
  through the three points around the discrete maximum. '-' = not defined
  (temperature-related columns 15–21, 28–29, 34–36 of the runs without passive
  scalar: B, C, C-FY, C-L, C-LL, G) or not given (columns 10–11 of D, E, F).
  Runs D, E, F carry a Pr = 1 passive scalar.
  Format: ASCII columns, 36 per row; header lines start with #; row order B,
  C, C-FY, C-L, C-LL, D, E, F, G (also given in the header)
  Files:
    stat_2025/flowprop_2025.dat                      all 2024–2025 runs        9.8 kB
  Columns:
      1  Re_b: Re_b
      2  Re_τ: Re_τ
      3  f: f
      4  u_τ in code units (R = 1, u_b = 1/2), i.e. u_τ/(2u_b): u_τ in code
         units (R = 1, u_b = 1/2), i.e. u_τ/(2u_b)
      5  U_cl⁺: U_cl⁺
      6  peak ⟨u_z'²⟩⁺: peak ⟨u_z'²⟩⁺
      7  y⁺ of that peak: y⁺ of that peak
      8  peak TKE production⁺: peak TKE production⁺
      9  y⁺ of that peak: y⁺ of that peak
     10  peak dissipation⁺: peak dissipation⁺ (not given for D, E, F)
     11  y⁺ of that peak: y⁺ of that peak
     12  d²⟨u_z'²⟩⁺/dy⁺² at wall: d²⟨u_z'²⟩⁺/dy⁺² at wall
     13  d²(⟨u_i'u_i'⟩⁺)/dy⁺² at wall (= wall dissipation):
         d²(⟨u_i'u_i'⟩⁺)/dy⁺² at wall (= wall dissipation)
     14  Kolmogorov length η⁺ at wall: Kolmogorov length η⁺ at wall
     15  mean temperature T_m: mean temperature T_m
     16  bulk temperature T_b: bulk temperature T_b
     17  friction temperature T_τ: friction temperature T_τ
     18  Nusselt number: Nusselt number
     19  T_cl⁺: T_cl⁺
     20  peak ⟨T'²⟩⁺: peak ⟨T'²⟩⁺
     21  y⁺ of that peak: y⁺ of that peak
     22  peak ⟨u_r'²⟩⁺: peak ⟨u_r'²⟩⁺
     23  y⁺ of that peak: y⁺ of that peak
     24  peak ⟨u_θ'²⟩⁺: peak ⟨u_θ'²⟩⁺
     25  y⁺ of that peak: y⁺ of that peak
     26  peak ⟨u_z'u_r'⟩⁺: peak ⟨u_z'u_r'⟩⁺
     27  y⁺ of that peak: y⁺ of that peak
     28  peak ⟨u_r'T'⟩⁺: peak ⟨u_r'T'⟩⁺
     29  y⁺ of that peak: y⁺ of that peak
     30  ⟨p'²⟩⁺ at wall: ⟨p'²⟩⁺ at wall
     31  peak ⟨p'²⟩⁺: peak ⟨p'²⟩⁺
     32  y⁺ of that peak: y⁺ of that peak
     33  mean wall pressure (code units): mean wall pressure (code units)
     34  Prandtl number of the passive scalar: Prandtl number of the passive
         scalar
     35  peak scalar production: peak scalar production
     36  y⁺ of that peak: y⁺ of that peak

* Premultiplied azimuthal spectra at fixed wall distance
  Time- and z-averaged one-sided discrete spectra in the azimuthal direction,
  premultiplied by the mode number n (k_θE with k_θ = n/R), in wall units.
  Normalisation: Σ_{n=1}^{N_θ/2} (column/n) = variance in wall units minus the
  contribution of the axisymmetric mode n = 0 (not included); for u_z near the
  wall this sum agrees with the variance of the profiles to within 1 %.
  Fixed-y files: quadratic interpolation in y between the three nearest radial
  nodes; stations y⁺ = 1, 15, 50, 100, 200, 400 and y/R = 0.1, 0.2, 0.3, 0.5.
  Fixed-λ files: one mode n, the first with λ_θ⁺ < y_s⁺/0.11 for the same
  stations (file name gives λ_θ⁺; coinciding modes are written once and the
  header lists all stations). Output of the post-processing program
  specave_uni.F90, with a descriptive header.
  Format: ASCII columns; header lines start with #
  Files:
    spectra_1d/Retau1140/specth_Retau1140_yR0.1.dat  Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yR0.2.dat  Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yR0.3.dat  Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yR0.5.dat  Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yp1.dat    Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yp100.dat  Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yp15.dat   Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yp200.dat  Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yp400.dat  Retau1140               165.7 kB
    spectra_1d/Retau1140/specth_Retau1140_yp50.dat   Retau1140               165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yR0.1.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yR0.2.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yR0.3.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yR0.5.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yp1.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yp100.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yp15.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yp200.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yp400.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_yp50.dat Retau1140_L             165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yR0.1.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yR0.2.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yR0.3.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yR0.5.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yp1.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yp100.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yp15.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yp200.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yp400.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_yp50.dat Retau1140_LL            165.7 kB
    spectra_1d/Retau12000/specth_Retau12000_yR0.1.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yR0.2.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yR0.3.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yR0.5.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yp1.dat  Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yp100.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yp15.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yp200.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yp400.dat Retau12000                1.7 MB
    spectra_1d/Retau12000/specth_Retau12000_yp50.dat Retau12000                1.7 MB
    spectra_1d/Retau2000/specth_Retau2000_yR0.1.dat  Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yR0.2.dat  Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yR0.3.dat  Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yR0.5.dat  Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yp1.dat    Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yp100.dat  Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yp15.dat   Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yp200.dat  Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yp400.dat  Retau2000               282.8 kB
    spectra_1d/Retau2000/specth_Retau2000_yp50.dat   Retau2000               282.8 kB
    spectra_1d/Retau3000/specth_Retau3000_yR0.1.dat  Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yR0.2.dat  Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yR0.3.dat  Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yR0.5.dat  Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yp1.dat    Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yp100.dat  Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yp15.dat   Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yp200.dat  Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yp400.dat  Retau3000               423.4 kB
    spectra_1d/Retau3000/specth_Retau3000_yp50.dat   Retau3000               423.4 kB
    spectra_1d/Retau500/specth_Retau500_yR0.1.dat    Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yR0.2.dat    Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yR0.3.dat    Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yR0.5.dat    Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yp1.dat      Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yp100.dat    Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yp15.dat     Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yp200.dat    Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yp400.dat    Retau500                 72.0 kB
    spectra_1d/Retau500/specth_Retau500_yp50.dat     Retau500                 72.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yR0.1.dat  Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yR0.2.dat  Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yR0.3.dat  Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yR0.5.dat  Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yp1.dat    Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yp100.dat  Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yp15.dat   Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yp200.dat  Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yp400.dat  Retau6000               845.0 kB
    spectra_1d/Retau6000/specth_Retau6000_yp50.dat   Retau6000               845.0 kB
  Columns:
      1  λ_θ⁺: azimuthal wavelength 2πRe_τ/n measured at the wall (R), wall
         units; n = azimuthal Fourier mode 1…N_θ/2
      2  λ_θ/R: = 2π/n (computed as λ_θ⁺/Re_τ with the Re_τ of the post-
         processing; may differ from col. 1/Re_τ by <0.1 %)
      3  n E_θθ⁺: premultiplied spectrum of azimuthal velocity
      4  n E_rr⁺: premultiplied spectrum of radial velocity
      5  n E_zz⁺: premultiplied spectrum of axial velocity
      6  n E_TT: premultiplied spectrum of a passive scalar (Pr = 1); zero in
         the cases without scalar (B, C, C-L, C-LL, G)
      7  n E_pp⁺: premultiplied spectrum of pressure

* Premultiplied azimuthal spectra versus wall distance at fixed wavelength
  Time- and z-averaged one-sided discrete spectra in the azimuthal direction,
  premultiplied by the mode number n (k_θE with k_θ = n/R), in wall units.
  Normalisation: Σ_{n=1}^{N_θ/2} (column/n) = variance in wall units minus the
  contribution of the axisymmetric mode n = 0 (not included); for u_z near the
  wall this sum agrees with the variance of the profiles to within 1 %.
  Fixed-y files: quadratic interpolation in y between the three nearest radial
  nodes; stations y⁺ = 1, 15, 50, 100, 200, 400 and y/R = 0.1, 0.2, 0.3, 0.5.
  Fixed-λ files: one mode n, the first with λ_θ⁺ < y_s⁺/0.11 for the same
  stations (file name gives λ_θ⁺; coinciding modes are written once and the
  header lists all stations). Output of the post-processing program
  specave_uni.F90, with a descriptive header.
  Format: ASCII columns; header lines start with #; rows from the wall towards
  the axis (the row of the cell next to the axis is not included)
  Files:
    spectra_1d/Retau1140/specth_Retau1140_lam1016.dat Retau1140                31.5 kB
    spectra_1d/Retau1140/specth_Retau1140_lam134.dat Retau1140                31.5 kB
    spectra_1d/Retau1140/specth_Retau1140_lam1778.dat Retau1140                31.5 kB
    spectra_1d/Retau1140/specth_Retau1140_lam2371.dat Retau1140                31.5 kB
    spectra_1d/Retau1140/specth_Retau1140_lam3557.dat Retau1140                31.5 kB
    spectra_1d/Retau1140/specth_Retau1140_lam445.dat Retau1140                31.5 kB
    spectra_1d/Retau1140/specth_Retau1140_lam889.dat Retau1140                31.5 kB
    spectra_1d/Retau1140/specth_Retau1140_lam9.dat   Retau1140                31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam1016.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam134.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam1779.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam2371.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam3557.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam445.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam889.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_L/specth_Retau1140_L_lam9.dat Retau1140_L              31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam1015.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam134.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam1777.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam2369.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam3553.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam444.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam888.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau1140_LL/specth_Retau1140_LL_lam9.dat Retau1140_LL             31.5 kB
    spectra_1d/Retau12000/specth_Retau12000_lam10820.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam136.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam1803.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam18935.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam25247.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam3607.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam37871.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam454.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam9.dat Retau12000              188.9 kB
    spectra_1d/Retau12000/specth_Retau12000_lam902.dat Retau12000              188.9 kB
    spectra_1d/Retau2000/specth_Retau2000_lam136.dat Retau2000                45.9 kB
    spectra_1d/Retau2000/specth_Retau2000_lam1770.dat Retau2000                46.0 kB
    spectra_1d/Retau2000/specth_Retau2000_lam3098.dat Retau2000                46.0 kB
    spectra_1d/Retau2000/specth_Retau2000_lam4130.dat Retau2000                45.9 kB
    spectra_1d/Retau2000/specth_Retau2000_lam443.dat Retau2000                45.9 kB
    spectra_1d/Retau2000/specth_Retau2000_lam6195.dat Retau2000                45.9 kB
    spectra_1d/Retau2000/specth_Retau2000_lam885.dat Retau2000                45.9 kB
    spectra_1d/Retau2000/specth_Retau2000_lam9.dat   Retau2000                45.9 kB
    spectra_1d/Retau3000/specth_Retau3000_lam136.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam1729.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam2717.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam3170.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam453.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam4755.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam6340.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam9.dat   Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam906.dat Retau3000                61.3 kB
    spectra_1d/Retau3000/specth_Retau3000_lam9511.dat Retau3000                61.3 kB
    spectra_1d/Retau500/specth_Retau500_lam1038.dat  Retau500                 19.0 kB
    spectra_1d/Retau500/specth_Retau500_lam135.dat   Retau500                 19.0 kB
    spectra_1d/Retau500/specth_Retau500_lam1557.dat  Retau500                 19.1 kB
    spectra_1d/Retau500/specth_Retau500_lam3114.dat  Retau500                 19.0 kB
    spectra_1d/Retau500/specth_Retau500_lam445.dat   Retau500                 19.0 kB
    spectra_1d/Retau500/specth_Retau500_lam778.dat   Retau500                 19.0 kB
    spectra_1d/Retau500/specth_Retau500_lam9.dat     Retau500                 19.0 kB
    spectra_1d/Retau6000/specth_Retau6000_lam12583.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam136.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam1798.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam18874.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam3432.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam449.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam5393.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam899.dat Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam9.dat   Retau6000               101.4 kB
    spectra_1d/Retau6000/specth_Retau6000_lam9437.dat Retau6000               101.4 kB
  Columns:
      1  y⁺: wall distance at radial cell centres
      2  y/R: wall distance in outer units
      3  n E_θθ⁺: premultiplied spectrum of azimuthal velocity
      4  n E_rr⁺: premultiplied spectrum of radial velocity
      5  n E_zz⁺: premultiplied spectrum of axial velocity
      6  n E_TT: premultiplied spectrum of a passive scalar (Pr = 1); zero in
         the cases without scalar (B, C, C-L, C-LL, G)
      7  n E_pp⁺: premultiplied spectrum of pressure

* Premultiplied azimuthal spectra and u_z–u_r co-/quadrature spectra at fixed wall distance
  Time- and z-averaged one-sided discrete spectra in the azimuthal direction,
  premultiplied by the mode number n (k_θE with k_θ = n/R), in wall units.
  Normalisation: Σ_{n=1}^{N_θ/2} (column/n) = variance in wall units minus the
  contribution of the axisymmetric mode n = 0 (not included); for u_z near the
  wall this sum agrees with the variance of the profiles to within 1 %.
  Fixed-y files: quadratic interpolation in y between the three nearest radial
  nodes; stations y⁺ = 1, 15, 50, 100, 200, 400 and y/R = 0.1, 0.2, 0.3, 0.5.
  Fixed-λ files: one mode n, the first with λ_θ⁺ < y_s⁺/0.11 for the same
  stations (file name gives λ_θ⁺; coinciding modes are written once and the
  header lists all stations). Output of the post-processing program
  specave_uni.F90, with a descriptive header. Co-spectra are available for C
  and G (fields 1581–1611, a shorter window than the spectra).
  Format: ASCII columns; header lines start with #
  Files:
    cospectra_1d/Retau1140/cospec_Retau1140_yR0.1.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yR0.2.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yR0.3.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yR0.5.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yp1.dat  Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yp100.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yp15.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yp200.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yp400.dat Retau1140               212.4 kB
    cospectra_1d/Retau1140/cospec_Retau1140_yp50.dat Retau1140               212.4 kB
    cospectra_1d/Retau12000/cospec_Retau12000_yR0.1.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yR0.2.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yR0.3.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yR0.5.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yp1.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yp100.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yp15.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yp200.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yp400.dat Retau12000                2.2 MB
    cospectra_1d/Retau12000/cospec_Retau12000_yp50.dat Retau12000                2.2 MB
  Columns:
      1  λ_θ⁺: azimuthal wavelength 2πRe_τ/n measured at the wall (R), wall
         units; n = azimuthal Fourier mode 1…N_θ/2
      2  λ_θ/R: = 2π/n (computed as λ_θ⁺/Re_τ with the Re_τ of the post-
         processing; may differ from col. 1/Re_τ by <0.1 %)
      3  n E_θθ⁺: premultiplied spectrum of azimuthal velocity
      4  n E_rr⁺: premultiplied spectrum of radial velocity
      5  n E_zz⁺: premultiplied spectrum of axial velocity
      6  n E_TT: premultiplied spectrum of a passive scalar (Pr = 1); zero in
         the cases without scalar (B, C, C-L, C-LL, G)
      7  n E_pp⁺: premultiplied spectrum of pressure
      8  n Co_zr⁺: premultiplied co-spectrum of u_z and u_r (real part of the
         cross-spectrum)
      9  n Q_zr⁺: premultiplied quadrature spectrum of u_z and u_r (imaginary
         part)

* Premultiplied azimuthal spectra and u_z–u_r co-/quadrature spectra versus wall distance at fixed wavelength
  Time- and z-averaged one-sided discrete spectra in the azimuthal direction,
  premultiplied by the mode number n (k_θE with k_θ = n/R), in wall units.
  Normalisation: Σ_{n=1}^{N_θ/2} (column/n) = variance in wall units minus the
  contribution of the axisymmetric mode n = 0 (not included); for u_z near the
  wall this sum agrees with the variance of the profiles to within 1 %.
  Fixed-y files: quadratic interpolation in y between the three nearest radial
  nodes; stations y⁺ = 1, 15, 50, 100, 200, 400 and y/R = 0.1, 0.2, 0.3, 0.5.
  Fixed-λ files: one mode n, the first with λ_θ⁺ < y_s⁺/0.11 for the same
  stations (file name gives λ_θ⁺; coinciding modes are written once and the
  header lists all stations). Output of the post-processing program
  specave_uni.F90, with a descriptive header.
  Format: ASCII columns; header lines start with #; rows from the wall towards
  the axis (the row of the cell next to the axis is not included)
  Files:
    cospectra_1d/Retau1140/cospec_Retau1140_lam1016.dat Retau1140                40.1 kB
    cospectra_1d/Retau1140/cospec_Retau1140_lam134.dat Retau1140                40.1 kB
    cospectra_1d/Retau1140/cospec_Retau1140_lam1777.dat Retau1140                40.1 kB
    cospectra_1d/Retau1140/cospec_Retau1140_lam2370.dat Retau1140                40.1 kB
    cospectra_1d/Retau1140/cospec_Retau1140_lam3555.dat Retau1140                40.1 kB
    cospectra_1d/Retau1140/cospec_Retau1140_lam444.dat Retau1140                40.1 kB
    cospectra_1d/Retau1140/cospec_Retau1140_lam889.dat Retau1140                40.1 kB
    cospectra_1d/Retau1140/cospec_Retau1140_lam9.dat Retau1140                40.1 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam10820.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam136.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam1803.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam18935.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam25247.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam3607.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam37871.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam454.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam9.dat Retau12000              242.2 kB
    cospectra_1d/Retau12000/cospec_Retau12000_lam902.dat Retau12000              242.2 kB
  Columns:
      1  y⁺: wall distance at radial cell centres
      2  y/R: wall distance in outer units
      3  n E_θθ⁺: premultiplied spectrum of azimuthal velocity
      4  n E_rr⁺: premultiplied spectrum of radial velocity
      5  n E_zz⁺: premultiplied spectrum of axial velocity
      6  n E_TT: premultiplied spectrum of a passive scalar (Pr = 1); zero in
         the cases without scalar (B, C, C-L, C-LL, G)
      7  n E_pp⁺: premultiplied spectrum of pressure
      8  n Co_zr⁺: premultiplied co-spectrum of u_z and u_r (real part of the
         cross-spectrum)
      9  n Q_zr⁺: premultiplied quadrature spectrum of u_z and u_r (imaginary
         part)

* Legacy 2021 release: mean velocity, pressure and Reynolds-stress profiles (Re_τ ≈ 180–6000)
  Legacy data, superseded by the 2024 release (profiles_2024) for Re_τ ≈
  500–6000; kept because they are cited in Pirozzoli et al. (2021), JFM 926
  A28, and because they include Re_τ ≈ 180. Statistics of the 2021 DNS
  (Pirozzoli et al. 2021, JFM 926 A28), in wall units, averaged in time, z and
  θ. Same column layout as stat_new. The row of the cell next to the axis is
  not included.
  Format: ASCII columns; header lines start with %
  Files:
    stat/Pipe_profiles_Retau180.dat                  Retau180_2021            11.5 kB
    stat/Pipe_profiles_Retau500.dat                  Retau500_2021            23.2 kB
    stat/Pipe_profiles_Retau1140.dat                 Retau1140_2021           44.2 kB
    stat/Pipe_profiles_Retau2000.dat                 Retau2000_2021           64.9 kB
    stat/Pipe_profiles_Retau3000.dat                 Retau3000_2021           87.6 kB
    stat/Pipe_profiles_Retau6000.dat                 Retau6000_2021          147.2 kB
  Columns:
      1  y⁺: wall distance (R − r)u_τ/ν at the radial cell centres
      2  U_z⁺: mean axial velocity, wall units
      3  P⁺: mean pressure minus mean wall pressure, divided by ρu_τ²
      4  ⟨u_z'u_z'⟩⁺: axial velocity variance
      5  ⟨u_r'u_r'⟩⁺: radial velocity variance (interpolated to cell centres)
      6  ⟨u_θ'u_θ'⟩⁺: azimuthal velocity variance
      7  ⟨u_z'u_r'⟩⁺: Reynolds shear stress with u_r positive away from the
         axis (towards the wall); equals −⟨u'v'⟩⁺ with v pointing away from
         the wall, so it is positive and ⟨u_z'u_r'⟩⁺ + dU⁺/dy⁺ = 1 − y/R
      8  ⟨p'p'⟩⁺: pressure variance, divided by (ρu_τ²)²

OTHER FILES
-----------
  spectra/Retau500/specth_map_Retau500.dat.gz
      Case Retau500: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 5 MB.
  spectra/Retau1140/specth_map_Retau1140.dat.gz
      Case Retau1140: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 21 MB.
  spectra/Retau1140_L/specth_map_Retau1140_L.dat.gz
      Case Retau1140_L: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 21 MB.
  spectra/Retau1140_LL/specth_map_Retau1140_LL.dat.gz
      Case Retau1140_LL: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 21 MB.
  spectra/Retau2000/specth_map_Retau2000.dat.gz
      Case Retau2000: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 52 MB.
  spectra/Retau3000/specth_map_Retau3000.dat.gz
      Case Retau3000: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 106 MB.
  spectra/Retau6000/specth_map_Retau6000.dat.gz
      Case Retau6000: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 354 MB.
  spectra/Retau12000/specth_map_Retau12000.dat.gz
      Case Retau12000: Full premultiplied azimuthal spectra as a function of
      λ_θ⁺ and y⁺ (gzip-compressed ASCII, Tecplot point format). Line 1:
      'variables = lz+,y+,w,v,u,T,p'; line 2: 'zone i=N_i j=N_j'; then N_i×N_j
      rows with i (mode n = 1…N_θ/2, λ_θ⁺ = 2πRe_τ/n decreasing) varying
      fastest and j running from the cell next to the axis (largest y⁺) to the
      wall. Columns: λ_θ⁺, y⁺ (cell centres), n E_θθ⁺, n E_rr⁺, n E_zz⁺, n
      E_TT (passive scalar, zero if absent), n E_pp⁺; normalisation as in the
      1-D spectra files (Σ_n column/n = variance in wall units without the n =
      0 mode). Written by specave_uni.F90. Uncompressed size 1329 MB.
  spectra/Retau1140/cospec_map_Retau1140.dat.gz
      Case Retau1140: as specth_map but with two more columns, Cuv =
      premultiplied co-spectrum and Quv = premultiplied quadrature spectrum of
      u_z and u_r (header 'variables = lz+,y+,w,v,u,T,p,Cuv,Quv'). Computed in
      a separate post-processing run, with Re_τ = 1131.5. Uncompressed size 26
      MB.
  spectra/Retau12000/cospec_map_Retau12000.dat.gz
      Case Retau12000: as specth_map but with two more columns, Cuv =
      premultiplied co-spectrum and Quv = premultiplied quadrature spectrum of
      u_z and u_r (header 'variables = lz+,y+,w,v,u,T,p,Cuv,Quv'). Averaged
      over fields 1581–1611 only, shorter than the spectra map (fields
      1379–1564). Uncompressed size 1706 MB.
  planes/Retau500/Uz_wallparallel_yp9_Retau500.q.gz
      Case Retau500 (N_θ = N_z = 768, L_z = 15R): Instantaneous axial velocity
      U_z/u_τ (total, not fluctuation) on the cylindrical shell r = 0.98228586
      (y⁺ = 8.78). Plot3D function file, Fortran sequential unformatted,
      little endian, gzip-compressed: record 1 = 4 int32 (N_θ+1, 1, N_z, 1);
      record 2 = (N_θ+1)·N_z float32 values, θ index fastest; the last θ point
      duplicates the first (periodicity). Grid (not stored): θ_i =
      2π(i−1)/N_θ, i = 1…N_θ+1; z_k = L_z(k−1)/N_z, k = 1…N_z.
  planes/Retau1140/Uz_wallparallel_yp9_Retau1140.q.gz
      Case Retau1140 (N_θ = N_z = 1792, L_z = 15R): Instantaneous axial
      velocity U_z/u_τ (total, not fluctuation) on the cylindrical shell r =
      0.9921616 (y⁺ = 8.87). Plot3D function file, Fortran sequential
      unformatted, little endian, gzip-compressed: record 1 = 4 int32 (N_θ+1,
      1, N_z, 1); record 2 = (N_θ+1)·N_z float32 values, θ index fastest; the
      last θ point duplicates the first (periodicity). Grid (not stored): θ_i
      = 2π(i−1)/N_θ, i = 1…N_θ+1; z_k = L_z(k−1)/N_z, k = 1…N_z.
  planes/Retau2000/Uz_wallparallel_yp9_Retau2000.q.gz
      Case Retau2000 (N_θ = N_z = 3072, L_z = 15R): Instantaneous axial
      velocity U_z/u_τ (total, not fluctuation) on the cylindrical shell r =
      0.9955005 (y⁺ = 8.87). Plot3D function file, Fortran sequential
      unformatted, little endian, gzip-compressed: record 1 = 4 int32 (N_θ+1,
      1, N_z, 1); record 2 = (N_θ+1)·N_z float32 values, θ index fastest; the
      last θ point duplicates the first (periodicity). Grid (not stored): θ_i
      = 2π(i−1)/N_θ, i = 1…N_θ+1; z_k = L_z(k−1)/N_z, k = 1…N_z.
  planes/Retau3000/Uz_wallparallel_yp9_Retau3000.q.gz
      Case Retau3000 (N_θ = N_z = 4608, L_z = 15R): Instantaneous axial
      velocity U_z/u_τ (total, not fluctuation) on the cylindrical shell r =
      0.99700695 (y⁺ = 9.06). Plot3D function file, Fortran sequential
      unformatted, little endian, gzip-compressed: record 1 = 4 int32 (N_θ+1,
      1, N_z, 1); record 2 = (N_θ+1)·N_z float32 values, θ index fastest; the
      last θ point duplicates the first (periodicity). Grid (not stored): θ_i
      = 2π(i−1)/N_θ, i = 1…N_θ+1; z_k = L_z(k−1)/N_z, k = 1…N_z.
  planes/Retau6000/Uz_wallparallel_yp9_Retau6000.q.gz
      Case Retau6000 (N_θ = N_z = 9216, L_z = 15R): Instantaneous axial
      velocity U_z/u_τ (total, not fluctuation) on the cylindrical shell r =
      0.9985032 (y⁺ = 9.00). Plot3D function file, Fortran sequential
      unformatted, little endian, gzip-compressed: record 1 = 4 int32 (N_θ+1,
      1, N_z, 1); record 2 = (N_θ+1)·N_z float32 values, θ index fastest; the
      last θ point duplicates the first (periodicity). Grid (not stored): θ_i
      = 2π(i−1)/N_θ, i = 1…N_θ+1; z_k = L_z(k−1)/N_z, k = 1…N_z.
  planes/Retau12000/Uz_wallparallel_yp8_Retau12000_00137.q.gz
      Case G (N_θ = N_z = 18432, L_z = 15R): Instantaneous axial velocity
      U_z/u_τ (total, not fluctuation) on the cylindrical shell r = 0.9993553
      (y⁺ = 7.77). Plot3D function file, Fortran sequential unformatted,
      little endian, gzip-compressed: record 1 = 4 int32 (N_θ+1, 1, N_z, 1);
      record 2 = (N_θ+1)·N_z float64 values, θ index fastest; the last θ point
      duplicates the first (periodicity). Grid (not stored): θ_i =
      2π(i−1)/N_θ, i = 1…N_θ+1; z_k = L_z(k−1)/N_z, k = 1…N_z. Snapshot 00137.
      Record 2 exceeds 2 GB and is split into gfortran sub-records (negative
      length markers).
  planes/Retau12000/Uz_crosssection_Retau12000_00137.q.gz
      Case G: instantaneous axial velocity U_z/u_τ on a cross-sectional (r–θ)
      plane, snapshot 00137. Plot3D function file, Fortran sequential
      unformatted, little endian, gzip: record 1 = 4 int32 (N_θ+1 = 18433, N_r
      = 1024, 1, 1); record 2 = 18433×1024 float64, θ fastest, r index from
      the axis to the wall; θ_i = 2π(i−1)/N_θ (last = first), r_j from
      radial_grid_Retau12000.dat (column 3).
  planes/Retau12000/radial_grid_Retau12000.dat
      Radial grid of case G (solver output radcor.out, with a header): face
      and cell-centre radii r/R, j = 1…1024.
  movies/Pipe_movie_Retau180.mp4
      Animation of the 2021 DNS at Re_τ ≈ 180 (instantaneous axial velocity).
  movies/Pipe_movie_Retau500.mp4
      Animation of the 2021 DNS at Re_τ ≈ 500 (instantaneous axial velocity).
  movies/Pipe_movie_Retau1140.mp4
      Animation of the 2021 DNS at Re_τ ≈ 1140 (instantaneous axial velocity).
  movies/Pipe_movie_Retau2000.mp4
      Animation of the 2021 DNS at Re_τ ≈ 2000 (instantaneous axial velocity).
  movies/Pipe_movie_Retau3000.mp4
      Animation of the 2021 DNS at Re_τ ≈ 3000 (instantaneous axial velocity).
  movies/Pipe_movie_Retau6000.mp4
      Animation of the 2021 DNS at Re_τ ≈ 6000 (instantaneous axial velocity).
  movies/Pipe_movie_APS.mp4
      Animation of the pipe-flow DNS, longer version (184 MB).
  pvpython/render.py
      ParaView (pvpython) script rendering a Plot3D cylindrical shell (.x grid
      + .q function) to PNG; usage in pvpython/readme.txt.
  pvpython/readme.txt
      Usage of render.py.
  pvpython/planetz.x
      Sample Plot3D grid (257×1×256 points, float32) of a cylindrical shell,
      input example for render.py.
  pvpython/planetz.q
      Sample Plot3D function file (axial velocity) matching planetz.x.
  paper/main_arxiv.pdf
      arXiv version of Pirozzoli et al. (2021), JFM 926 A28.

CONTACT
-------
  sergio.pirozzoli@uniroma1.it

(README generated 2026-11-28)
