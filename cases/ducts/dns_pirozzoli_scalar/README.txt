DNS DATABASE OF TURBULENT FLOWS — Passive scalars in turbulent pipe flow
========================================================================
https://newton.dma.uniroma1.it/pipe_prandtl/

Forced-convection DNS, Re_τ ≈ 180–6000, Pr = 0.00625–16, three thermal
forcings

Authors: Sergio Pirozzoli, Tie Wei, Davide Modesti, Joshua Romero,
Massimiliano Fatica, Roberto Verzicco, Paolo Orlandi

DESCRIPTION
-----------
Direct numerical simulations of fully developed turbulent flow in a smooth
circular pipe (length 15R) carrying a passive scalar (temperature). The
incompressible Navier–Stokes equations and the scalar transport equation are
solved with a second-order finite-difference code in cylindrical coordinates
(GPU version of the Orlandi pipe solver).

The database spans friction Reynolds numbers Re_τ ≈ 180, 500, 1140, 2000, 3000
and 6000 and Prandtl numbers from 0.00625 (liquid metals) to 16, with three
thermal forcings that lead to thermally fully developed conditions: uniform
internal heating (UIH, the original data at Re_τ ≈ 1140), constant wall heat
flux (CHF) and constant wall temperature (CWT).

For each case the files give radial profiles of the mean velocity and
temperature, Reynolds stresses, turbulent heat fluxes, temperature-variance
budgets and global quantities (friction factor, Nusselt number, centreline
values). A summary table collects the global quantities for all cases.

REFERENCES — please cite when using these data
----------------------------------------------
[1] S. Pirozzoli (2023). Prandtl number effects on passive scalars in
turbulent pipe flow. J. Fluid Mech. 965, A7.
https://doi.org/10.1017/jfm.2023.387
[2] S. Pirozzoli & T. Wei (2026). Effects of thermal forcing on turbulent heat
transfer in pipe flow. J. Fluid Mech. 1047, A7.
https://doi.org/10.1017/jfm.2026.12214
[3] S. Pirozzoli (2023). An explicit representation for mean profiles and
fluxes in forced passive scalar convection. J. Fluid Mech. 968, R1.
https://doi.org/10.1017/jfm.2023.591
[4] S. Pirozzoli, D. Modesti (2024). Mean temperature profiles in turbulent
internal flows. Int. J. Heat Fluid Flow 109, 109544.
https://doi.org/10.1016/j.ijheatfluidflow.2024.109544
[5] S. Pirozzoli, J. Romero, M. Fatica, R. Verzicco, P. Orlandi (2022). DNS of
passive scalars in turbulent pipe flow. J. Fluid Mech. 940, A45.
https://doi.org/10.1017/jfm.2022.265

LICENSE
-------
All data on this site are released under the Creative Commons Attribution 4.0
International license (CC BY 4.0): you may share and adapt them for any
purpose, provided you cite the reference paper(s) given for each dataset.

CASES
-----
  Thermal forcing  Re_b    Re_τ     Pr       Pe_τ     N_z × N_r × N_φ  Averaging time (R/u_τ)  Nu     Folder                         Reference                                            
  ---------------  ------  -------  -------  -------  ---------------  ----------------------  -----  -----------------------------  -----------------------------------------------------
  UIH              44001   1130.69  0.00625  7.067    1792×165×1792    21.28                   8.023  stat/RETAU1140_Pr0.00625/      A7_2023                                              
  UIH              44001   1129.89  0.0125   14.12    1792×165×1792    23.14                   9.414  stat/RETAU1140_Pr0.0125/       A7_2023                                              
  UIH              44001   1130.53  0.025    28.26    1792×165×1792    36.02                   12.57  stat/RETAU1140_Pr0.025/        A7_2023                                              
  UIH              44001   1129.55  0.0625   70.6     1792×165×1792    23.1                    21.51  stat/RETAU1140_Pr0.0625/       A7_2023                                              
  UIH              44001   1131.92  0.125    141.5    1792×165×1792    25.78                   34.27  stat/RETAU1140_Pr0.125/        A7_2023                                              
  UIH              44001   1132.6   0.25     283.2    1792×165×1792    47.67                   53.82  stat/RETAU1140_Pr0.25/         A7_2023                                              
  UIH              44001   1132.23  0.5      566.1    1792×165×1792    20.61                   81.77  stat/RETAU1140_Pr0.5/          A7_2023                                              
  UIH              44001   1131.82  1.0      1132.0   1792×165×1792    38.07                   119.9  stat/RETAU1140_Pr1/            A7_2023                                              
  UIH              44000   1132.5   2.0      2265.0   3584×270×3584    14.18                   168.0  stat/RETAU1140_Pr2/            A7_2023                                              
  UIH              43999   1132.69  4.0      4531.0   3584×270×3584    10.55                   233.3  stat/RETAU1140_Pr4/            A7_2023                                              
  UIH              44000   1137.6   16.0     18200.0  7168×442×7168    9.514                   421.2  stat/RETAU1140_Pr16/           A7_2023                                              
  UIH              44002   1133.32  0.72     816.0    1792×165×1792    42.73                   100.8  stat/RETAU1140_Pr0.72/         none                                                 
  UIH              17001   495.66   1.0      495.7                                             57.6   stat/RETAU500_Pr1/             A45_2022                                             
  UIH              44000   1136.59  1.0      1137.0                                            120.5  stat/RETAU1140_Pr1/RE44000/    A45_2022                                             
  UIH              82499   1979.32  1.0      1979.0   3072×244×3072    18.62                   197.8  stat/RETAU2000_Pr1/            A45_2022,2026                                        
  UIH              133000  3031.39  1.0      3031.0   4608×328×4608    13.72                   290.4  stat/RETAU3000_Pr1/            A45_2022,2026                                        
  UIH              284998  6019.42  1.0      6019.0   9216×547×9216    8.322                   540.0  stat/RETAU6000_Pr1/            A45_2022,2026                                        
  CHF              5301    181.83   0.00625  1.136    256×56×256       1.75                    6.11   stat/CHF/RETAU180_Pr0.00625/   2026                                                 
  CHF              5301    181.35   0.025    4.534    256×56×256       1.745                   6.466  stat/CHF/RETAU180_Pr0.025/     2026                                                 
  CHF              5301    179.95   0.0625   11.25    256×56×256       1.732                   7.607  stat/CHF/RETAU180_Pr0.0625/    2026                                                 
  CHF              5301    179.95   0.125    22.49    256×56×256       1.732                   9.434  stat/CHF/RETAU180_Pr0.125/     2026                                                 
  CHF              5301    179.95   0.25     44.99    256×56×256       1.732                   12.26  stat/CHF/RETAU180_Pr0.25/      2026                                                 
  CHF              5301    179.95   0.5      89.97    256×56×256       1.732                   16.12  stat/CHF/RETAU180_Pr0.5/       2026                                                 
  CHF              5301    179.95   1.0      179.9    256×56×256       1.732                   21.19  stat/CHF/RETAU180_Pr1/         2026                                                 
  CHF              5301    179.57   4.0      718.3    512×81×512       33.91                   36.11  stat/CHF/RETAU180_Pr4/         2026                                                 
  CHF              5300    180.42   16.0     2887.0   1024×121×1024    34.08                   60.85  stat/CHF/RETAU180_Pr16/        2026                                                 
  CHF              17001   494.74   0.00625  3.092    768×97×768       124.6                   6.65   stat/CHF/RETAU500_Pr0.00625/   2026                                                 
  CHF              17001   494.69   0.0125   6.184    768×97×768       101.9                   7.1    stat/CHF/RETAU500_Pr0.0125/    2026                                                 
  CHF              17001   494.47   0.025    12.36    768×97×768       58.2                    8.295  stat/CHF/RETAU500_Pr0.025/     2026                                                 
  CHF              17002   495.46   0.0625   30.97    768×97×768       29.17                   12.34  stat/CHF/RETAU500_Pr0.0625/    2026                                                 
  CHF              17001   495.05   0.125    61.88    768×97×768       116.5                   18.05  stat/CHF/RETAU500_Pr0.125/     2026                                                 
  CHF              17001   495.54   0.25     123.9    768×97×768       102.1                   26.96  stat/CHF/RETAU500_Pr0.25/      2026                                                 
  CHF              17001   495.54   0.5      247.8    768×97×768       102.1                   39.16  stat/CHF/RETAU500_Pr0.5/       2026                                                 
  CHF              17001   495.54   1.0      495.5    768×97×768       102.1                   55.37  stat/CHF/RETAU500_Pr1/         2026                                                 
  CHF              17000   495.26   4.0      1981.0   1536×152×1536    34.99                   103.3  stat/CHF/RETAU500_Pr4/         2026                                                 
  CHF              17000   497.69   16.0     7963.0   3072×245×3072    17.01                   182.1  stat/CHF/RETAU500_Pr16/        2026                                                 
  CHF              44001   1129.9   0.00625  7.062    1792×165×1792    36.18                   7.349  stat/CHF/RETAU1140_Pr0.00625/  2026                                                 
  CHF              44001   1130.65  0.0125   14.13    1792×165×1792    33.23                   8.677  stat/CHF/RETAU1140_Pr0.0125/   2026                                                 
  CHF              44001   1129.04  0.025    28.23    1792×165×1792    32.79                   11.64  stat/CHF/RETAU1140_Pr0.025/    2026                                                 
  CHF              44001   1129.06  0.0625   70.57    1792×165×1792    30.33                   20.16  stat/CHF/RETAU1140_Pr0.0625/   2026                                                 
  CHF              44001   1132.17  0.125    141.5    1792×165×1792    44.21                   32.52  stat/CHF/RETAU1140_Pr0.125/    2026                                                 
  CHF              44001   1132.11  0.25     283.0    1792×165×1792    39.26                   51.44  stat/CHF/RETAU1140_Pr0.25/     2026                                                 
  CHF              44001   1132.51  0.5      566.3    1792×165×1792    41.23                   78.95  stat/CHF/RETAU1140_Pr0.5/      2026                                                 
  CHF              44001   1131.77  1.0      1132.0   1792×165×1792    50.83                   116.6  stat/CHF/RETAU1140_Pr1/        2026                                                 
  CHF              43999   1133.87  2.0      2268.0   3584×270×3584    6.597                   165.0  stat/CHF/RETAU1140_Pr2/        2026                                                 
  CHF              44000   1133.25  4.0      4533.0   3584×270×3584    35.03                   229.7  stat/CHF/RETAU1140_Pr4/        2026                                                 
  CHF              44000   1141.26  16.0     18260.0  7168×442×7168    11.41                   419.3  stat/CHF/RETAU1140_Pr16/       2026                                                 
  CHF              82501   1973.62  0.00625  12.34    3072×244×3072    20.21                   8.395  stat/CHF/RETAU2000_Pr0.00625/  2026                                                 
  CHF              82501   1973.83  0.0125   24.67    3072×244×3072    23.57                   10.96  stat/CHF/RETAU2000_Pr0.0125/   2026                                                 
  CHF              82501   1970.8   0.025    49.27    3072×244×3072    28.59                   16.01  stat/CHF/RETAU2000_Pr0.025/    2026                                                 
  CHF              82501   1969.76  0.0625   123.1    3072×244×3072    14.54                   29.83  stat/CHF/RETAU2000_Pr0.0625/   2026                                                 
  CHF              82501   1972.1   0.125    246.5    3072×244×3072    23.26                   49.6   stat/CHF/RETAU2000_Pr0.125/    2026                                                 
  CHF              82501   1973.12  0.25     493.3    3072×244×3072    8.299                   81.08  stat/CHF/RETAU2000_Pr0.25/     2026                                                 
  CHF              82501   1971.98  0.5      986.0    3072×244×3072    14.46                   127.2  stat/CHF/RETAU2000_Pr0.5/      2026                                                 
  CHF              82501   1971.75  1.0      1972.0   3072×244×3072    19.65                   192.5  stat/CHF/RETAU2000_Pr1/        2026                                                 
  CHF              133000  3026.36  0.00625  18.91    4608×328×4608    14.97                   9.836  stat/CHF/RETAU3000_Pr0.00625/  2026                                                 
  CHF              133000  3020.82  0.0125   37.76    4608×328×4608    15.51                   13.69  stat/CHF/RETAU3000_Pr0.0125/   2026                                                 
  CHF              133000  3022.14  1.0      3022.0   4608×328×4608    16.79                   283.9  stat/CHF/RETAU3000_Pr1/        2026                                                 
  CHF              284998  6003.73  1.0      6004.0   9216×547×9216    9.859                   530.5  stat/CHF/RETAU6000_Pr1/        2026                                                 
  CWT              5301    181.83   0.00625  1.136    256×56×256       1.75                    4.822  stat/CWT/RETAU180_Pr0.00625/   2026                                                 
  CWT              5301    181.35   0.0125   2.267    256×56×256       1.745                   4.92   stat/CWT/RETAU180_Pr0.0125/    2026                                                 
  CWT              5301    181.35   0.025    4.534    256×56×256       1.745                   5.223  stat/CWT/RETAU180_Pr0.025/     2026                                                 
  CWT              5301    179.95   0.0625   11.25    256×56×256       1.732                   6.469  stat/CWT/RETAU180_Pr0.0625/    2026                                                 
  CWT              5301    179.95   0.125    22.49    256×56×256       1.732                   8.406  stat/CWT/RETAU180_Pr0.125/     2026                                                 
  CWT              5301    179.95   0.25     44.99    256×56×256       1.732                   11.37  stat/CWT/RETAU180_Pr0.25/      2026                                                 
  CWT              5301    179.95   0.5      89.97    256×56×256       1.732                   15.38  stat/CWT/RETAU180_Pr0.5/       2026                                                 
  CWT              5301    179.95   1.0      179.9    256×56×256       1.732                   20.59  stat/CWT/RETAU180_Pr1/         2026                                                 
  CWT              5301    180.13   4.0      720.5    512×81×512       68.01                   36.05  stat/CWT/RETAU180_Pr4/         2026                                                 
  CWT              5300    180.72   16.0     2892.0   1024×121×1024    68.23                   60.86  stat/CWT/RETAU180_Pr16/        2026                                                 
  CWT              17001   494.44   0.00625  3.09     768×97×768       29.11                   5.149  stat/CWT/RETAU500_Pr0.00625/   2026                                                 
  CWT              17001   494.44   0.0125   6.18     768×97×768       29.11                   5.593  stat/CWT/RETAU500_Pr0.0125/    2026                                                 
  CWT              17001   495.08   0.025    12.38    768×97×768       29.15                   6.81   stat/CWT/RETAU500_Pr0.025/     2026                                                 
  CWT              17001   495.26   1.0      495.3    768×97×768       58.29                   54.28  stat/CWT/RETAU500_Pr1/         2026                                                 
  CWT              17000   494.69   4.0      1979.0   1536×152×1536    29.13                   102.5  stat/CWT/RETAU500_Pr4/         2026                                                 
  CWT              17000   497.47   16.0     7960.0   3072×245×3072    13.29                   181.9  stat/CWT/RETAU500_Pr16/        2026                                                 
  CWT              44001   1129.67  0.00625  7.06     1792×165×1792    13.3                    5.731  stat/CWT/RETAU1140_Pr0.00625/  2026                                                 
  CWT              44001   1128.93  0.0125   14.11    1792×165×1792    37.9                    7.012  stat/CWT/RETAU1140_Pr0.0125/   2026                                                 
  CWT              44001   1131.61  0.025    28.29    1792×165×1792    20.37                   9.944  stat/CWT/RETAU1140_Pr0.025/    2026                                                 
  CWT              44001   1130.33  0.0625   70.65    1792×165×1792    21.09                   18.14  stat/CWT/RETAU1140_Pr0.0625/   2026                                                 
  CWT              44001   1130.38  0.125    141.3    1792×165×1792    30.65                   30.09  stat/CWT/RETAU1140_Pr0.125/    2026                                                 
  CWT              44001   1130.26  0.25     282.6    1792×165×1792    32.6                    48.89  stat/CWT/RETAU1140_Pr0.25/     2026                                                 
  CWT              44001   1130.53  0.5      565.3    1792×165×1792    35.1                    76.49  stat/CWT/RETAU1140_Pr0.5/      2026                                                 
  CWT              44001   1131.97  1.0      1132.0   1792×165×1792    32.65                   114.8  stat/CWT/RETAU1140_Pr1/        2026                                                 
  CWT              44000   1135.2   2.0      2270.0   3584×270×3584    18.19                   163.9  stat/CWT/RETAU1140_Pr2/        2026                                                 
  CWT              44000   1131.07  4.0      4524.0   3584×270×3584    13.03                   228.3  stat/CWT/RETAU1140_Pr4/        2026                                                 
  CWT              44001   1131.08  16.0     18100.0  1792×165×1792    25.73                   419.2  stat/CWT/RETAU1140_Pr16/       2026                                                 
  CWT              82500   1971.98  1.0      1972.0   3072×244×3072    45.06                   190.0  stat/CWT/RETAU2000_Pr1/        2026                                                 
  CWT              133000  3028.15  0.00625  18.93    4608×328×4608    13.43                   8.107  stat/CWT/RETAU3000_Pr0.00625/  2026                                                 
  CWT              133000  3027.3   1.0      3027.0   4608×328×4608    34.44                   281.8  stat/CWT/RETAU3000_Pr1/        2026                                                 
  CWT              284998  6012.22  1.0      6012.0   9216×547×9216    9.303                   527.3  stat/CWT/RETAU6000_Pr1/        2026                                                 
  UIH              5301    181.83   0.00625  1.136    256×56×256       1.75                    7.015  stat/UIH/RETAU180_Pr0.00625/   2026                                                 
  UIH              5301    181.35   0.0125   2.267    256×56×256       1.745                   7.101  stat/UIH/RETAU180_Pr0.0125/    2026                                                 
  UIH              5301    181.35   0.025    4.534    256×56×256       1.745                   7.389  stat/UIH/RETAU180_Pr0.025/     2026                                                 
  UIH              5301    179.95   0.0625   11.25    256×56×256       1.732                   8.604  stat/UIH/RETAU180_Pr0.0625/    2026                                                 
  UIH              5301    179.95   0.125    22.49    256×56×256       1.732                   10.56  stat/UIH/RETAU180_Pr0.125/     2026                                                 
  UIH              5301    179.95   0.25     44.99    256×56×256       1.732                   13.56  stat/UIH/RETAU180_Pr0.25/      2026                                                 
  UIH              5301    179.95   0.5      89.97    256×56×256       1.732                   17.63  stat/UIH/RETAU180_Pr0.5/       2026                                                 
  UIH              5301    179.95   1.0      179.9    256×56×256       1.732                   22.9   stat/UIH/RETAU180_Pr1/         2026                                                 
  UIH              5301    180.68   4.0      722.7    512×81×512       34.13                   38.91  stat/UIH/RETAU180_Pr4/         2026                                                 
  UIH              5300    181.02   16.0     2896.0   1024×121×1024    34.19                   63.71  stat/UIH/RETAU180_Pr16/        2026                                                 
  UIH              17002   495.45   1.0      495.4    768×97×768       44.07                   57.63  stat/UIH/RETAU500_Pr1/         2026                                                 
  UIH              17000   494.69   4.0      1979.0   1536×152×1536    29.13                   105.8  stat/UIH/RETAU500_Pr4/         2026                                                 
  UIH              17000   497.27   16.0     7956.0   3072×245×3072    10.09                   185.0  stat/UIH/RETAU500_Pr16/        2026                                                 
                   17000                                                                              stat/RE17000_EXPL/             none (velocity-only test run, explicit time stepping)

DATA FILES
----------
Tabular files are plain ASCII, one row per point, columns separated by blanks.
Lines that do not contain only numbers (headers, lines starting with '#' or
'*') are comments.

* Mean velocity, mean temperature, Reynolds stresses and turbulent heat flux (cell centres, wall units)
  Rows from the wall towards the pipe axis; the innermost cell row (adjacent
  to the axis) is omitted. Wall units: velocities scaled by u_τ, temperature
  by T_τ = q_w/(ρc_p u_τ), lengths by ν/u_τ. Θ⁺ is measured from the wall
  value. Velocity statistics do not depend on Pr or forcing (passive scalar).
  Format: ASCII columns; lines starting with '#' are header/comments (new
  files only)
  Files:
    stat/RETAU1140_Pr0.00625/reystress_center.dat    RETAU1140_Pr0.00625      29.6 kB
    stat/RETAU1140_Pr0.0125/reystress_center.dat     RETAU1140_Pr0.0125       29.6 kB
    stat/RETAU1140_Pr0.025/reystress_center.dat      RETAU1140_Pr0.025        29.6 kB
    stat/RETAU1140_Pr0.0625/reystress_center.dat     RETAU1140_Pr0.0625       29.6 kB
    stat/RETAU1140_Pr0.125/reystress_center.dat      RETAU1140_Pr0.125        29.6 kB
    stat/RETAU1140_Pr0.25/reystress_center.dat       RETAU1140_Pr0.25         29.6 kB
    stat/RETAU1140_Pr0.5/reystress_center.dat        RETAU1140_Pr0.5          29.6 kB
    stat/RETAU1140_Pr0.72/reystress_center.dat       RETAU1140_Pr0.72         29.6 kB
    stat/RETAU1140_Pr1/reystress_center.dat          RETAU1140_Pr1            29.6 kB
    stat/RETAU1140_Pr2/reystress_center.dat          RETAU1140_Pr2            48.6 kB
    stat/RETAU1140_Pr4/reystress_center.dat          RETAU1140_Pr4            48.6 kB
    stat/RETAU1140_Pr16/reystress_center.dat         RETAU1140_Pr16           79.7 kB
    stat/RETAU500_Pr1/reystress_center.dat           RETAU500_Pr1             25.2 kB
    stat/RETAU1140_Pr1/RE44000/reystress_center.dat  RETAU1140_Pr1/RE44000    48.8 kB
    stat/RETAU2000_Pr1/reystress_center.dat          RETAU2000_Pr1            72.1 kB
    stat/RETAU3000_Pr1/reystress_center.dat          RETAU3000_Pr1            97.6 kB
    stat/RETAU6000_Pr1/reystress_center.dat          RETAU6000_Pr1           164.6 kB
    stat/CHF/RETAU180_Pr0.00625/reystress_center.dat CHF/RETAU180_Pr0.00625   10.8 kB
    stat/CHF/RETAU180_Pr0.025/reystress_center.dat   CHF/RETAU180_Pr0.025     10.8 kB
    stat/CHF/RETAU180_Pr0.0625/reystress_center.dat  CHF/RETAU180_Pr0.0625    10.8 kB
    stat/CHF/RETAU180_Pr0.125/reystress_center.dat   CHF/RETAU180_Pr0.125     10.8 kB
    stat/CHF/RETAU180_Pr0.25/reystress_center.dat    CHF/RETAU180_Pr0.25      10.8 kB
    stat/CHF/RETAU180_Pr0.5/reystress_center.dat     CHF/RETAU180_Pr0.5       10.8 kB
    stat/CHF/RETAU180_Pr1/reystress_center.dat       CHF/RETAU180_Pr1         10.8 kB
    stat/CHF/RETAU180_Pr4/reystress_center.dat       CHF/RETAU180_Pr4         15.4 kB
    stat/CHF/RETAU180_Pr16/reystress_center.dat      CHF/RETAU180_Pr16        22.7 kB
    stat/CHF/RETAU500_Pr0.00625/reystress_center.dat CHF/RETAU500_Pr0.00625   18.3 kB
    stat/CHF/RETAU500_Pr0.0125/reystress_center.dat  CHF/RETAU500_Pr0.0125    18.3 kB
    stat/CHF/RETAU500_Pr0.025/reystress_center.dat   CHF/RETAU500_Pr0.025     18.3 kB
    stat/CHF/RETAU500_Pr0.0625/reystress_center.dat  CHF/RETAU500_Pr0.0625    18.3 kB
    stat/CHF/RETAU500_Pr0.125/reystress_center.dat   CHF/RETAU500_Pr0.125     18.3 kB
    stat/CHF/RETAU500_Pr0.25/reystress_center.dat    CHF/RETAU500_Pr0.25      18.3 kB
    stat/CHF/RETAU500_Pr0.5/reystress_center.dat     CHF/RETAU500_Pr0.5       18.3 kB
    stat/CHF/RETAU500_Pr1/reystress_center.dat       CHF/RETAU500_Pr1         18.3 kB
    stat/CHF/RETAU500_Pr4/reystress_center.dat       CHF/RETAU500_Pr4         28.2 kB
    stat/CHF/RETAU500_Pr16/reystress_center.dat      CHF/RETAU500_Pr16        45.1 kB
    stat/CHF/RETAU1140_Pr0.00625/reystress_center.dat CHF/RETAU1140_Pr0.00625   30.6 kB
    stat/CHF/RETAU1140_Pr0.0125/reystress_center.dat CHF/RETAU1140_Pr0.0125   30.6 kB
    stat/CHF/RETAU1140_Pr0.025/reystress_center.dat  CHF/RETAU1140_Pr0.025    30.6 kB
    stat/CHF/RETAU1140_Pr0.0625/reystress_center.dat CHF/RETAU1140_Pr0.0625   30.6 kB
    stat/CHF/RETAU1140_Pr0.125/reystress_center.dat  CHF/RETAU1140_Pr0.125    30.6 kB
    stat/CHF/RETAU1140_Pr0.25/reystress_center.dat   CHF/RETAU1140_Pr0.25     30.6 kB
    stat/CHF/RETAU1140_Pr0.5/reystress_center.dat    CHF/RETAU1140_Pr0.5      30.6 kB
    stat/CHF/RETAU1140_Pr1/reystress_center.dat      CHF/RETAU1140_Pr1        30.6 kB
    stat/CHF/RETAU1140_Pr2/reystress_center.dat      CHF/RETAU1140_Pr2        49.6 kB
    stat/CHF/RETAU1140_Pr4/reystress_center.dat      CHF/RETAU1140_Pr4        49.6 kB
    stat/CHF/RETAU1140_Pr16/reystress_center.dat     CHF/RETAU1140_Pr16       80.8 kB
    stat/CHF/RETAU2000_Pr0.00625/reystress_center.dat CHF/RETAU2000_Pr0.00625   44.9 kB
    stat/CHF/RETAU2000_Pr0.0125/reystress_center.dat CHF/RETAU2000_Pr0.0125   44.9 kB
    stat/CHF/RETAU2000_Pr0.025/reystress_center.dat  CHF/RETAU2000_Pr0.025    44.9 kB
    stat/CHF/RETAU2000_Pr0.0625/reystress_center.dat CHF/RETAU2000_Pr0.0625   44.9 kB
    stat/CHF/RETAU2000_Pr0.125/reystress_center.dat  CHF/RETAU2000_Pr0.125    44.9 kB
    stat/CHF/RETAU2000_Pr0.25/reystress_center.dat   CHF/RETAU2000_Pr0.25     44.9 kB
    stat/CHF/RETAU2000_Pr0.5/reystress_center.dat    CHF/RETAU2000_Pr0.5      44.9 kB
    stat/CHF/RETAU2000_Pr1/reystress_center.dat      CHF/RETAU2000_Pr1        44.9 kB
    stat/CHF/RETAU3000_Pr0.00625/reystress_center.dat CHF/RETAU3000_Pr0.00625   60.1 kB
    stat/CHF/RETAU3000_Pr0.0125/reystress_center.dat CHF/RETAU3000_Pr0.0125   60.2 kB
    stat/CHF/RETAU3000_Pr1/reystress_center.dat      CHF/RETAU3000_Pr1        60.1 kB
    stat/CHF/RETAU6000_Pr1/reystress_center.dat      CHF/RETAU6000_Pr1        99.7 kB
    stat/CWT/RETAU180_Pr0.00625/reystress_center.dat CWT/RETAU180_Pr0.00625   10.8 kB
    stat/CWT/RETAU180_Pr0.0125/reystress_center.dat  CWT/RETAU180_Pr0.0125    10.8 kB
    stat/CWT/RETAU180_Pr0.025/reystress_center.dat   CWT/RETAU180_Pr0.025     10.8 kB
    stat/CWT/RETAU180_Pr0.0625/reystress_center.dat  CWT/RETAU180_Pr0.0625    10.8 kB
    stat/CWT/RETAU180_Pr0.125/reystress_center.dat   CWT/RETAU180_Pr0.125     10.8 kB
    stat/CWT/RETAU180_Pr0.25/reystress_center.dat    CWT/RETAU180_Pr0.25      10.8 kB
    stat/CWT/RETAU180_Pr0.5/reystress_center.dat     CWT/RETAU180_Pr0.5       10.8 kB
    stat/CWT/RETAU180_Pr1/reystress_center.dat       CWT/RETAU180_Pr1         10.8 kB
    stat/CWT/RETAU180_Pr4/reystress_center.dat       CWT/RETAU180_Pr4         15.3 kB
    stat/CWT/RETAU180_Pr16/reystress_center.dat      CWT/RETAU180_Pr16        22.7 kB
    stat/CWT/RETAU500_Pr0.00625/reystress_center.dat CWT/RETAU500_Pr0.00625   18.2 kB
    stat/CWT/RETAU500_Pr0.0125/reystress_center.dat  CWT/RETAU500_Pr0.0125    18.2 kB
    stat/CWT/RETAU500_Pr0.025/reystress_center.dat   CWT/RETAU500_Pr0.025     18.2 kB
    stat/CWT/RETAU500_Pr1/reystress_center.dat       CWT/RETAU500_Pr1         18.2 kB
    stat/CWT/RETAU500_Pr4/reystress_center.dat       CWT/RETAU500_Pr4         28.2 kB
    stat/CWT/RETAU500_Pr16/reystress_center.dat      CWT/RETAU500_Pr16        45.0 kB
    stat/CWT/RETAU1140_Pr0.00625/reystress_center.dat CWT/RETAU1140_Pr0.00625   30.5 kB
    stat/CWT/RETAU1140_Pr0.0125/reystress_center.dat CWT/RETAU1140_Pr0.0125   30.5 kB
    stat/CWT/RETAU1140_Pr0.025/reystress_center.dat  CWT/RETAU1140_Pr0.025    30.5 kB
    stat/CWT/RETAU1140_Pr0.0625/reystress_center.dat CWT/RETAU1140_Pr0.0625   30.5 kB
    stat/CWT/RETAU1140_Pr0.125/reystress_center.dat  CWT/RETAU1140_Pr0.125    30.5 kB
    stat/CWT/RETAU1140_Pr0.25/reystress_center.dat   CWT/RETAU1140_Pr0.25     30.5 kB
    stat/CWT/RETAU1140_Pr0.5/reystress_center.dat    CWT/RETAU1140_Pr0.5      30.5 kB
    stat/CWT/RETAU1140_Pr1/reystress_center.dat      CWT/RETAU1140_Pr1        30.5 kB
    stat/CWT/RETAU1140_Pr2/reystress_center.dat      CWT/RETAU1140_Pr2        49.5 kB
    stat/CWT/RETAU1140_Pr4/reystress_center.dat      CWT/RETAU1140_Pr4        49.5 kB
    stat/CWT/RETAU1140_Pr16/reystress_center.dat     CWT/RETAU1140_Pr16       30.5 kB
    stat/CWT/RETAU2000_Pr1/reystress_center.dat      CWT/RETAU2000_Pr1        44.8 kB
    stat/CWT/RETAU3000_Pr0.00625/reystress_center.dat CWT/RETAU3000_Pr0.00625   60.1 kB
    stat/CWT/RETAU3000_Pr1/reystress_center.dat      CWT/RETAU3000_Pr1        60.0 kB
    stat/CWT/RETAU6000_Pr1/reystress_center.dat      CWT/RETAU6000_Pr1        99.7 kB
    stat/UIH/RETAU180_Pr0.00625/reystress_center.dat UIH/RETAU180_Pr0.00625   10.9 kB
    stat/UIH/RETAU180_Pr0.0125/reystress_center.dat  UIH/RETAU180_Pr0.0125    10.9 kB
    stat/UIH/RETAU180_Pr0.025/reystress_center.dat   UIH/RETAU180_Pr0.025     10.9 kB
    stat/UIH/RETAU180_Pr0.0625/reystress_center.dat  UIH/RETAU180_Pr0.0625    10.9 kB
    stat/UIH/RETAU180_Pr0.125/reystress_center.dat   UIH/RETAU180_Pr0.125     10.9 kB
    stat/UIH/RETAU180_Pr0.25/reystress_center.dat    UIH/RETAU180_Pr0.25      10.9 kB
    stat/UIH/RETAU180_Pr0.5/reystress_center.dat     UIH/RETAU180_Pr0.5       10.9 kB
    stat/UIH/RETAU180_Pr1/reystress_center.dat       UIH/RETAU180_Pr1         10.9 kB
    stat/UIH/RETAU180_Pr4/reystress_center.dat       UIH/RETAU180_Pr4         15.4 kB
    stat/UIH/RETAU180_Pr16/reystress_center.dat      UIH/RETAU180_Pr16        22.8 kB
    stat/UIH/RETAU500_Pr1/reystress_center.dat       UIH/RETAU500_Pr1         18.3 kB
    stat/UIH/RETAU500_Pr4/reystress_center.dat       UIH/RETAU500_Pr4         28.2 kB
    stat/UIH/RETAU500_Pr16/reystress_center.dat      UIH/RETAU500_Pr16        45.1 kB
  Columns:
      1  y⁺: wall distance
      2  U⁺: mean axial velocity
      3  ⟨u_z'²⟩⁺: axial velocity variance
      4  ⟨u_r'²⟩⁺: radial (wall-normal) velocity variance
      5  ⟨u_θ'²⟩⁺: azimuthal velocity variance
      6  ⟨u_z'u_r'⟩⁺: Reynolds shear stress (= −⟨u'v'⟩⁺, positive)
      7  Θ⁺: mean temperature relative to the wall
      8  ⟨θ'²⟩⁺: temperature variance
      9  ⟨u_r'θ'⟩⁺: radial turbulent heat flux (positive)

* Full one-point statistics in wall units (stats_inn)
  Rows from the wall to the cell next to the pipe axis (the axis row, where
  several quantities are not defined, is omitted). Near the wall U⁺ = y⁺ and
  Θ⁺ = Pr y⁺; col 9 − col 10 = 1 − y/R; col 14 − col 15 = total heat flux; col
  15 is set to −1 (wall heat flux) on the wall-adjacent row.
  Format: ASCII, 18 columns; lines starting with '#' are header/comments
  Files:
    stat/RETAU1140_Pr0.00625/stats_inn.dat           RETAU1140_Pr0.00625      59.0 kB
    stat/RETAU1140_Pr0.0125/stats_inn.dat            RETAU1140_Pr0.0125       59.0 kB
    stat/RETAU1140_Pr0.025/stats_inn.dat             RETAU1140_Pr0.025        59.0 kB
    stat/RETAU1140_Pr0.0625/stats_inn.dat            RETAU1140_Pr0.0625       59.0 kB
    stat/RETAU1140_Pr0.125/stats_inn.dat             RETAU1140_Pr0.125        59.0 kB
    stat/RETAU1140_Pr0.25/stats_inn.dat              RETAU1140_Pr0.25         59.0 kB
    stat/RETAU1140_Pr0.5/stats_inn.dat               RETAU1140_Pr0.5          59.0 kB
    stat/RETAU1140_Pr1/stats_inn.dat                 RETAU1140_Pr1            59.0 kB
    stat/RETAU1140_Pr2/stats_inn.dat                 RETAU1140_Pr2            96.9 kB
    stat/RETAU1140_Pr4/stats_inn.dat                 RETAU1140_Pr4            96.9 kB
    stat/RETAU1140_Pr16/stats_inn.dat                RETAU1140_Pr16          159.0 kB
    stat/CHF/RETAU180_Pr0.00625/stats_inn.dat        CHF/RETAU180_Pr0.00625   20.8 kB
    stat/CHF/RETAU180_Pr0.025/stats_inn.dat          CHF/RETAU180_Pr0.025     20.8 kB
    stat/CHF/RETAU180_Pr0.0625/stats_inn.dat         CHF/RETAU180_Pr0.0625    20.8 kB
    stat/CHF/RETAU180_Pr0.125/stats_inn.dat          CHF/RETAU180_Pr0.125     20.8 kB
    stat/CHF/RETAU180_Pr0.25/stats_inn.dat           CHF/RETAU180_Pr0.25      20.8 kB
    stat/CHF/RETAU180_Pr0.5/stats_inn.dat            CHF/RETAU180_Pr0.5       20.8 kB
    stat/CHF/RETAU180_Pr1/stats_inn.dat              CHF/RETAU180_Pr1         20.8 kB
    stat/CHF/RETAU180_Pr4/stats_inn.dat              CHF/RETAU180_Pr4         29.8 kB
    stat/CHF/RETAU180_Pr16/stats_inn.dat             CHF/RETAU180_Pr16        44.4 kB
    stat/CHF/RETAU500_Pr0.00625/stats_inn.dat        CHF/RETAU500_Pr0.00625   35.6 kB
    stat/CHF/RETAU500_Pr0.0125/stats_inn.dat         CHF/RETAU500_Pr0.0125    35.6 kB
    stat/CHF/RETAU500_Pr0.025/stats_inn.dat          CHF/RETAU500_Pr0.025     35.6 kB
    stat/CHF/RETAU500_Pr0.0625/stats_inn.dat         CHF/RETAU500_Pr0.0625    35.6 kB
    stat/CHF/RETAU500_Pr0.125/stats_inn.dat          CHF/RETAU500_Pr0.125     35.6 kB
    stat/CHF/RETAU500_Pr0.25/stats_inn.dat           CHF/RETAU500_Pr0.25      35.6 kB
    stat/CHF/RETAU500_Pr0.5/stats_inn.dat            CHF/RETAU500_Pr0.5       35.6 kB
    stat/CHF/RETAU500_Pr1/stats_inn.dat              CHF/RETAU500_Pr1         35.6 kB
    stat/CHF/RETAU500_Pr4/stats_inn.dat              CHF/RETAU500_Pr4         55.4 kB
    stat/CHF/RETAU500_Pr16/stats_inn.dat             CHF/RETAU500_Pr16        89.0 kB
    stat/CHF/RETAU1140_Pr0.00625/stats_inn.dat       CHF/RETAU1140_Pr0.00625   60.1 kB
    stat/CHF/RETAU1140_Pr0.0125/stats_inn.dat        CHF/RETAU1140_Pr0.0125   60.1 kB
    stat/CHF/RETAU1140_Pr0.025/stats_inn.dat         CHF/RETAU1140_Pr0.025    60.1 kB
    stat/CHF/RETAU1140_Pr0.0625/stats_inn.dat        CHF/RETAU1140_Pr0.0625   60.1 kB
    stat/CHF/RETAU1140_Pr0.125/stats_inn.dat         CHF/RETAU1140_Pr0.125    60.1 kB
    stat/CHF/RETAU1140_Pr0.25/stats_inn.dat          CHF/RETAU1140_Pr0.25     60.1 kB
    stat/CHF/RETAU1140_Pr0.5/stats_inn.dat           CHF/RETAU1140_Pr0.5      60.1 kB
    stat/CHF/RETAU1140_Pr1/stats_inn.dat             CHF/RETAU1140_Pr1        60.1 kB
    stat/CHF/RETAU1140_Pr2/stats_inn.dat             CHF/RETAU1140_Pr2        98.0 kB
    stat/CHF/RETAU1140_Pr4/stats_inn.dat             CHF/RETAU1140_Pr4        98.0 kB
    stat/CHF/RETAU1140_Pr16/stats_inn.dat            CHF/RETAU1140_Pr16      160.2 kB
    stat/CHF/RETAU2000_Pr0.00625/stats_inn.dat       CHF/RETAU2000_Pr0.00625   88.6 kB
    stat/CHF/RETAU2000_Pr0.0125/stats_inn.dat        CHF/RETAU2000_Pr0.0125   88.6 kB
    stat/CHF/RETAU2000_Pr0.025/stats_inn.dat         CHF/RETAU2000_Pr0.025    88.6 kB
    stat/CHF/RETAU2000_Pr0.0625/stats_inn.dat        CHF/RETAU2000_Pr0.0625   88.6 kB
    stat/CHF/RETAU2000_Pr0.125/stats_inn.dat         CHF/RETAU2000_Pr0.125    88.6 kB
    stat/CHF/RETAU2000_Pr0.25/stats_inn.dat          CHF/RETAU2000_Pr0.25     88.6 kB
    stat/CHF/RETAU2000_Pr0.5/stats_inn.dat           CHF/RETAU2000_Pr0.5      88.6 kB
    stat/CHF/RETAU2000_Pr1/stats_inn.dat             CHF/RETAU2000_Pr1        88.6 kB
    stat/CHF/RETAU3000_Pr0.00625/stats_inn.dat       CHF/RETAU3000_Pr0.00625  119.0 kB
    stat/CHF/RETAU3000_Pr0.0125/stats_inn.dat        CHF/RETAU3000_Pr0.0125  119.1 kB
    stat/CHF/RETAU3000_Pr1/stats_inn.dat             CHF/RETAU3000_Pr1       119.0 kB
    stat/CHF/RETAU6000_Pr1/stats_inn.dat             CHF/RETAU6000_Pr1       198.0 kB
    stat/CWT/RETAU180_Pr0.00625/stats_inn.dat        CWT/RETAU180_Pr0.00625   20.7 kB
    stat/CWT/RETAU180_Pr0.0125/stats_inn.dat         CWT/RETAU180_Pr0.0125    20.7 kB
    stat/CWT/RETAU180_Pr0.025/stats_inn.dat          CWT/RETAU180_Pr0.025     20.7 kB
    stat/CWT/RETAU180_Pr0.0625/stats_inn.dat         CWT/RETAU180_Pr0.0625    20.7 kB
    stat/CWT/RETAU180_Pr0.125/stats_inn.dat          CWT/RETAU180_Pr0.125     20.7 kB
    stat/CWT/RETAU180_Pr0.25/stats_inn.dat           CWT/RETAU180_Pr0.25      20.7 kB
    stat/CWT/RETAU180_Pr0.5/stats_inn.dat            CWT/RETAU180_Pr0.5       20.7 kB
    stat/CWT/RETAU180_Pr1/stats_inn.dat              CWT/RETAU180_Pr1         20.7 kB
    stat/CWT/RETAU180_Pr4/stats_inn.dat              CWT/RETAU180_Pr4         29.8 kB
    stat/CWT/RETAU180_Pr16/stats_inn.dat             CWT/RETAU180_Pr16        44.3 kB
    stat/CWT/RETAU500_Pr0.00625/stats_inn.dat        CWT/RETAU500_Pr0.00625   35.5 kB
    stat/CWT/RETAU500_Pr0.0125/stats_inn.dat         CWT/RETAU500_Pr0.0125    35.5 kB
    stat/CWT/RETAU500_Pr0.025/stats_inn.dat          CWT/RETAU500_Pr0.025     35.5 kB
    stat/CWT/RETAU500_Pr1/stats_inn.dat              CWT/RETAU500_Pr1         35.5 kB
    stat/CWT/RETAU500_Pr4/stats_inn.dat              CWT/RETAU500_Pr4         55.4 kB
    stat/CWT/RETAU500_Pr16/stats_inn.dat             CWT/RETAU500_Pr16        89.0 kB
    stat/CWT/RETAU1140_Pr0.00625/stats_inn.dat       CWT/RETAU1140_Pr0.00625   60.1 kB
    stat/CWT/RETAU1140_Pr0.0125/stats_inn.dat        CWT/RETAU1140_Pr0.0125   60.1 kB
    stat/CWT/RETAU1140_Pr0.025/stats_inn.dat         CWT/RETAU1140_Pr0.025    60.1 kB
    stat/CWT/RETAU1140_Pr0.0625/stats_inn.dat        CWT/RETAU1140_Pr0.0625   60.1 kB
    stat/CWT/RETAU1140_Pr0.125/stats_inn.dat         CWT/RETAU1140_Pr0.125    60.1 kB
    stat/CWT/RETAU1140_Pr0.25/stats_inn.dat          CWT/RETAU1140_Pr0.25     60.1 kB
    stat/CWT/RETAU1140_Pr0.5/stats_inn.dat           CWT/RETAU1140_Pr0.5      60.1 kB
    stat/CWT/RETAU1140_Pr1/stats_inn.dat             CWT/RETAU1140_Pr1        60.1 kB
    stat/CWT/RETAU1140_Pr2/stats_inn.dat             CWT/RETAU1140_Pr2        98.0 kB
    stat/CWT/RETAU1140_Pr4/stats_inn.dat             CWT/RETAU1140_Pr4        98.0 kB
    stat/CWT/RETAU1140_Pr16/stats_inn.dat            CWT/RETAU1140_Pr16       60.1 kB
    stat/CWT/RETAU2000_Pr1/stats_inn.dat             CWT/RETAU2000_Pr1        88.6 kB
    stat/CWT/RETAU3000_Pr0.00625/stats_inn.dat       CWT/RETAU3000_Pr0.00625  118.9 kB
    stat/CWT/RETAU3000_Pr1/stats_inn.dat             CWT/RETAU3000_Pr1       118.9 kB
    stat/CWT/RETAU6000_Pr1/stats_inn.dat             CWT/RETAU6000_Pr1       198.0 kB
    stat/UIH/RETAU180_Pr0.00625/stats_inn.dat        UIH/RETAU180_Pr0.00625   20.8 kB
    stat/UIH/RETAU180_Pr0.0125/stats_inn.dat         UIH/RETAU180_Pr0.0125    20.8 kB
    stat/UIH/RETAU180_Pr0.025/stats_inn.dat          UIH/RETAU180_Pr0.025     20.8 kB
    stat/UIH/RETAU180_Pr0.0625/stats_inn.dat         UIH/RETAU180_Pr0.0625    20.8 kB
    stat/UIH/RETAU180_Pr0.125/stats_inn.dat          UIH/RETAU180_Pr0.125     20.8 kB
    stat/UIH/RETAU180_Pr0.25/stats_inn.dat           UIH/RETAU180_Pr0.25      20.8 kB
    stat/UIH/RETAU180_Pr0.5/stats_inn.dat            UIH/RETAU180_Pr0.5       20.8 kB
    stat/UIH/RETAU180_Pr1/stats_inn.dat              UIH/RETAU180_Pr1         20.8 kB
    stat/UIH/RETAU180_Pr4/stats_inn.dat              UIH/RETAU180_Pr4         29.8 kB
    stat/UIH/RETAU180_Pr16/stats_inn.dat             UIH/RETAU180_Pr16        44.4 kB
    stat/UIH/RETAU500_Pr1/stats_inn.dat              UIH/RETAU500_Pr1         35.6 kB
    stat/UIH/RETAU500_Pr4/stats_inn.dat              UIH/RETAU500_Pr4         55.5 kB
    stat/UIH/RETAU500_Pr16/stats_inn.dat             UIH/RETAU500_Pr16        89.0 kB
  Columns:
      1  y⁺ (face): wall distance at radial-velocity nodes
      2  y⁺: wall distance at cell centres
      3  U_θ⁺: mean azimuthal velocity (≈0)
      4  U_r⁺: mean radial velocity (≈0)
      5  U⁺: mean axial velocity
      6  u_θ,rms⁺:
      7  u_r,rms⁺:
      8  u_z,rms⁺:
      9  ⟨u_z'u_r'⟩⁺: Reynolds shear stress (positive); col 9 − col 10 = 1 −
         y/R
     10  dU⁺/dr⁺: = −dU⁺/dy⁺ (minus the viscous shear stress)
     11  Θ⁺: mean temperature relative to the wall, wall units (T_τ)
     12  θ_rms⁺:
     13  ⟨p²⟩: raw mean-square pressure, code units
     14  ⟨u_r'θ'⟩⁺: turbulent heat flux (positive)
     15  (1/Pr) dΘ⁺/dr⁺: molecular heat flux (negative); col 14 − col 15 =
         total heat flux; −1 on the wall-adjacent row
     16  P⁺: mean pressure minus wall pressure
     17  p_rms⁺:
     18  P⁺: TKE production

* Full one-point statistics in code (outer) units (stats_out)
  Rows from the cell next to the pipe axis to the wall (the axis row is
  omitted). Code units: radius R = 1, bulk velocity U_b = 0.5, area-averaged
  temperature ≈ 0.5; divide by u_τ and T_τ from flowprop.dat (cols 4, 17) to
  obtain wall units. Col 15 on the wall-adjacent row is set to the wall heat
  flux −u_τT_τ.
  Format: ASCII, 17 columns; lines starting with '#' are header/comments
  Files:
    stat/RETAU1140_Pr0.00625/stats_out.dat           RETAU1140_Pr0.00625      55.8 kB
    stat/RETAU1140_Pr0.0125/stats_out.dat            RETAU1140_Pr0.0125       55.8 kB
    stat/RETAU1140_Pr0.025/stats_out.dat             RETAU1140_Pr0.025        55.8 kB
    stat/RETAU1140_Pr0.0625/stats_out.dat            RETAU1140_Pr0.0625       55.8 kB
    stat/RETAU1140_Pr0.125/stats_out.dat             RETAU1140_Pr0.125        55.8 kB
    stat/RETAU1140_Pr0.25/stats_out.dat              RETAU1140_Pr0.25         55.8 kB
    stat/RETAU1140_Pr0.5/stats_out.dat               RETAU1140_Pr0.5          55.8 kB
    stat/RETAU1140_Pr1/stats_out.dat                 RETAU1140_Pr1            55.8 kB
    stat/RETAU1140_Pr2/stats_out.dat                 RETAU1140_Pr2            91.6 kB
    stat/RETAU1140_Pr4/stats_out.dat                 RETAU1140_Pr4            91.6 kB
    stat/RETAU1140_Pr16/stats_out.dat                RETAU1140_Pr16          150.2 kB
    stat/CHF/RETAU180_Pr0.00625/stats_out.dat        CHF/RETAU180_Pr0.00625   19.5 kB
    stat/CHF/RETAU180_Pr0.025/stats_out.dat          CHF/RETAU180_Pr0.025     19.5 kB
    stat/CHF/RETAU180_Pr0.0625/stats_out.dat         CHF/RETAU180_Pr0.0625    19.5 kB
    stat/CHF/RETAU180_Pr0.125/stats_out.dat          CHF/RETAU180_Pr0.125     19.5 kB
    stat/CHF/RETAU180_Pr0.25/stats_out.dat           CHF/RETAU180_Pr0.25      19.5 kB
    stat/CHF/RETAU180_Pr0.5/stats_out.dat            CHF/RETAU180_Pr0.5       19.5 kB
    stat/CHF/RETAU180_Pr1/stats_out.dat              CHF/RETAU180_Pr1         19.5 kB
    stat/CHF/RETAU180_Pr4/stats_out.dat              CHF/RETAU180_Pr4         28.1 kB
    stat/CHF/RETAU180_Pr16/stats_out.dat             CHF/RETAU180_Pr16        41.8 kB
    stat/CHF/RETAU500_Pr0.00625/stats_out.dat        CHF/RETAU500_Pr0.00625   33.5 kB
    stat/CHF/RETAU500_Pr0.0125/stats_out.dat         CHF/RETAU500_Pr0.0125    33.5 kB
    stat/CHF/RETAU500_Pr0.025/stats_out.dat          CHF/RETAU500_Pr0.025     33.5 kB
    stat/CHF/RETAU500_Pr0.0625/stats_out.dat         CHF/RETAU500_Pr0.0625    33.5 kB
    stat/CHF/RETAU500_Pr0.125/stats_out.dat          CHF/RETAU500_Pr0.125     33.5 kB
    stat/CHF/RETAU500_Pr0.25/stats_out.dat           CHF/RETAU500_Pr0.25      33.5 kB
    stat/CHF/RETAU500_Pr0.5/stats_out.dat            CHF/RETAU500_Pr0.5       33.5 kB
    stat/CHF/RETAU500_Pr1/stats_out.dat              CHF/RETAU500_Pr1         33.5 kB
    stat/CHF/RETAU500_Pr4/stats_out.dat              CHF/RETAU500_Pr4         52.3 kB
    stat/CHF/RETAU500_Pr16/stats_out.dat             CHF/RETAU500_Pr16        84.0 kB
    stat/CHF/RETAU1140_Pr0.00625/stats_out.dat       CHF/RETAU1140_Pr0.00625   56.7 kB
    stat/CHF/RETAU1140_Pr0.0125/stats_out.dat        CHF/RETAU1140_Pr0.0125   56.7 kB
    stat/CHF/RETAU1140_Pr0.025/stats_out.dat         CHF/RETAU1140_Pr0.025    56.7 kB
    stat/CHF/RETAU1140_Pr0.0625/stats_out.dat        CHF/RETAU1140_Pr0.0625   56.7 kB
    stat/CHF/RETAU1140_Pr0.125/stats_out.dat         CHF/RETAU1140_Pr0.125    56.7 kB
    stat/CHF/RETAU1140_Pr0.25/stats_out.dat          CHF/RETAU1140_Pr0.25     56.7 kB
    stat/CHF/RETAU1140_Pr0.5/stats_out.dat           CHF/RETAU1140_Pr0.5      56.7 kB
    stat/CHF/RETAU1140_Pr1/stats_out.dat             CHF/RETAU1140_Pr1        56.7 kB
    stat/CHF/RETAU1140_Pr2/stats_out.dat             CHF/RETAU1140_Pr2        92.5 kB
    stat/CHF/RETAU1140_Pr4/stats_out.dat             CHF/RETAU1140_Pr4        92.5 kB
    stat/CHF/RETAU1140_Pr16/stats_out.dat            CHF/RETAU1140_Pr16      151.3 kB
    stat/CHF/RETAU2000_Pr0.00625/stats_out.dat       CHF/RETAU2000_Pr0.00625   83.7 kB
    stat/CHF/RETAU2000_Pr0.0125/stats_out.dat        CHF/RETAU2000_Pr0.0125   83.7 kB
    stat/CHF/RETAU2000_Pr0.025/stats_out.dat         CHF/RETAU2000_Pr0.025    83.7 kB
    stat/CHF/RETAU2000_Pr0.0625/stats_out.dat        CHF/RETAU2000_Pr0.0625   83.7 kB
    stat/CHF/RETAU2000_Pr0.125/stats_out.dat         CHF/RETAU2000_Pr0.125    83.7 kB
    stat/CHF/RETAU2000_Pr0.25/stats_out.dat          CHF/RETAU2000_Pr0.25     83.7 kB
    stat/CHF/RETAU2000_Pr0.5/stats_out.dat           CHF/RETAU2000_Pr0.5      83.7 kB
    stat/CHF/RETAU2000_Pr1/stats_out.dat             CHF/RETAU2000_Pr1        83.6 kB
    stat/CHF/RETAU3000_Pr0.00625/stats_out.dat       CHF/RETAU3000_Pr0.00625  112.3 kB
    stat/CHF/RETAU3000_Pr0.0125/stats_out.dat        CHF/RETAU3000_Pr0.0125  112.4 kB
    stat/CHF/RETAU3000_Pr1/stats_out.dat             CHF/RETAU3000_Pr1       112.3 kB
    stat/CHF/RETAU6000_Pr1/stats_out.dat             CHF/RETAU6000_Pr1       187.0 kB
    stat/CWT/RETAU180_Pr0.00625/stats_out.dat        CWT/RETAU180_Pr0.00625   19.5 kB
    stat/CWT/RETAU180_Pr0.0125/stats_out.dat         CWT/RETAU180_Pr0.0125    19.5 kB
    stat/CWT/RETAU180_Pr0.025/stats_out.dat          CWT/RETAU180_Pr0.025     19.5 kB
    stat/CWT/RETAU180_Pr0.0625/stats_out.dat         CWT/RETAU180_Pr0.0625    19.5 kB
    stat/CWT/RETAU180_Pr0.125/stats_out.dat          CWT/RETAU180_Pr0.125     19.5 kB
    stat/CWT/RETAU180_Pr0.25/stats_out.dat           CWT/RETAU180_Pr0.25      19.5 kB
    stat/CWT/RETAU180_Pr0.5/stats_out.dat            CWT/RETAU180_Pr0.5       19.5 kB
    stat/CWT/RETAU180_Pr1/stats_out.dat              CWT/RETAU180_Pr1         19.5 kB
    stat/CWT/RETAU180_Pr4/stats_out.dat              CWT/RETAU180_Pr4         28.0 kB
    stat/CWT/RETAU180_Pr16/stats_out.dat             CWT/RETAU180_Pr16        41.8 kB
    stat/CWT/RETAU500_Pr0.00625/stats_out.dat        CWT/RETAU500_Pr0.00625   33.5 kB
    stat/CWT/RETAU500_Pr0.0125/stats_out.dat         CWT/RETAU500_Pr0.0125    33.5 kB
    stat/CWT/RETAU500_Pr0.025/stats_out.dat          CWT/RETAU500_Pr0.025     33.5 kB
    stat/CWT/RETAU500_Pr1/stats_out.dat              CWT/RETAU500_Pr1         33.5 kB
    stat/CWT/RETAU500_Pr4/stats_out.dat              CWT/RETAU500_Pr4         52.2 kB
    stat/CWT/RETAU500_Pr16/stats_out.dat             CWT/RETAU500_Pr16        84.0 kB
    stat/CWT/RETAU1140_Pr0.00625/stats_out.dat       CWT/RETAU1140_Pr0.00625   56.7 kB
    stat/CWT/RETAU1140_Pr0.0125/stats_out.dat        CWT/RETAU1140_Pr0.0125   56.7 kB
    stat/CWT/RETAU1140_Pr0.025/stats_out.dat         CWT/RETAU1140_Pr0.025    56.7 kB
    stat/CWT/RETAU1140_Pr0.0625/stats_out.dat        CWT/RETAU1140_Pr0.0625   56.7 kB
    stat/CWT/RETAU1140_Pr0.125/stats_out.dat         CWT/RETAU1140_Pr0.125    56.7 kB
    stat/CWT/RETAU1140_Pr0.25/stats_out.dat          CWT/RETAU1140_Pr0.25     56.7 kB
    stat/CWT/RETAU1140_Pr0.5/stats_out.dat           CWT/RETAU1140_Pr0.5      56.7 kB
    stat/CWT/RETAU1140_Pr1/stats_out.dat             CWT/RETAU1140_Pr1        56.7 kB
    stat/CWT/RETAU1140_Pr2/stats_out.dat             CWT/RETAU1140_Pr2        92.5 kB
    stat/CWT/RETAU1140_Pr4/stats_out.dat             CWT/RETAU1140_Pr4        92.5 kB
    stat/CWT/RETAU1140_Pr16/stats_out.dat            CWT/RETAU1140_Pr16       56.7 kB
    stat/CWT/RETAU2000_Pr1/stats_out.dat             CWT/RETAU2000_Pr1        83.6 kB
    stat/CWT/RETAU3000_Pr0.00625/stats_out.dat       CWT/RETAU3000_Pr0.00625  112.3 kB
    stat/CWT/RETAU3000_Pr1/stats_out.dat             CWT/RETAU3000_Pr1       112.3 kB
    stat/CWT/RETAU6000_Pr1/stats_out.dat             CWT/RETAU6000_Pr1       186.9 kB
    stat/UIH/RETAU180_Pr0.00625/stats_out.dat        UIH/RETAU180_Pr0.00625   19.6 kB
    stat/UIH/RETAU180_Pr0.0125/stats_out.dat         UIH/RETAU180_Pr0.0125    19.6 kB
    stat/UIH/RETAU180_Pr0.025/stats_out.dat          UIH/RETAU180_Pr0.025     19.6 kB
    stat/UIH/RETAU180_Pr0.0625/stats_out.dat         UIH/RETAU180_Pr0.0625    19.6 kB
    stat/UIH/RETAU180_Pr0.125/stats_out.dat          UIH/RETAU180_Pr0.125     19.6 kB
    stat/UIH/RETAU180_Pr0.25/stats_out.dat           UIH/RETAU180_Pr0.25      19.6 kB
    stat/UIH/RETAU180_Pr0.5/stats_out.dat            UIH/RETAU180_Pr0.5       19.6 kB
    stat/UIH/RETAU180_Pr1/stats_out.dat              UIH/RETAU180_Pr1         19.6 kB
    stat/UIH/RETAU180_Pr4/stats_out.dat              UIH/RETAU180_Pr4         28.1 kB
    stat/UIH/RETAU180_Pr16/stats_out.dat             UIH/RETAU180_Pr16        41.8 kB
    stat/UIH/RETAU500_Pr1/stats_out.dat              UIH/RETAU500_Pr1         33.5 kB
    stat/UIH/RETAU500_Pr4/stats_out.dat              UIH/RETAU500_Pr4         52.3 kB
    stat/UIH/RETAU500_Pr16/stats_out.dat             UIH/RETAU500_Pr16        84.0 kB
  Columns:
      1  r/R (face): radial coordinate at radial-velocity nodes (0 = axis)
      2  r/R: radial coordinate at cell centres
      3  U_θ: code units (R = 1, U_b = 0.5)
      4  U_r:
      5  U_z: mean axial velocity
      6  u_θ,rms:
      7  u_r,rms:
      8  u_z,rms:
      9  ⟨u_z'u_r'⟩:
     10  (1/Re) dU_z/dr: viscous stress
     11  Θ: mean temperature, code units
     12  θ_rms:
     13  ⟨p²⟩: raw
     14  ⟨u_r'θ'⟩:
     15  (1/Pe) dΘ/dr: molecular heat flux
     16  P: mean pressure (not wall-referenced)
     17  p_rms:

* Budget of temperature variance (enebal)
  Rows from the axis towards the wall; the wall-adjacent row is omitted. Wall
  units u_τT_τ²/(ν/u_τ). Columns 3 and 4 must be divided by Pr (they are
  computed with 1/Re instead of 1/(Re Pr)); after that, dissipation ≈
  production in the log layer. Not available at Re_τ ≈ 180 and for several
  high-Pr cases.
  Format: ASCII, 8 columns; lines starting with '#' are header/comments
  Files:
    stat/RETAU1140_Pr0.00625/enebal.dat              RETAU1140_Pr0.00625      26.1 kB
    stat/RETAU1140_Pr0.0125/enebal.dat               RETAU1140_Pr0.0125       26.1 kB
    stat/RETAU1140_Pr0.025/enebal.dat                RETAU1140_Pr0.025        26.1 kB
    stat/RETAU1140_Pr0.0625/enebal.dat               RETAU1140_Pr0.0625       26.1 kB
    stat/RETAU1140_Pr0.125/enebal.dat                RETAU1140_Pr0.125        26.1 kB
    stat/RETAU1140_Pr0.25/enebal.dat                 RETAU1140_Pr0.25         26.1 kB
    stat/RETAU1140_Pr0.5/enebal.dat                  RETAU1140_Pr0.5          26.1 kB
    stat/RETAU1140_Pr1/enebal.dat                    RETAU1140_Pr1            26.1 kB
    stat/RETAU1140_Pr2/enebal.dat                    RETAU1140_Pr2            43.0 kB
    stat/RETAU1140_Pr4/enebal.dat                    RETAU1140_Pr4            43.0 kB
    stat/RETAU1140_Pr16/enebal.dat                   RETAU1140_Pr16           70.7 kB
    stat/CHF/RETAU500_Pr0.00625/enebal.dat           CHF/RETAU500_Pr0.00625   16.2 kB
    stat/CHF/RETAU500_Pr0.0125/enebal.dat            CHF/RETAU500_Pr0.0125    16.2 kB
    stat/CHF/RETAU500_Pr0.025/enebal.dat             CHF/RETAU500_Pr0.025     16.2 kB
    stat/CHF/RETAU500_Pr0.125/enebal.dat             CHF/RETAU500_Pr0.125     16.2 kB
    stat/CHF/RETAU500_Pr0.25/enebal.dat              CHF/RETAU500_Pr0.25      16.2 kB
    stat/CHF/RETAU500_Pr0.5/enebal.dat               CHF/RETAU500_Pr0.5       16.2 kB
    stat/CHF/RETAU500_Pr1/enebal.dat                 CHF/RETAU500_Pr1         16.2 kB
    stat/CHF/RETAU1140_Pr0.00625/enebal.dat          CHF/RETAU1140_Pr0.00625   27.1 kB
    stat/CHF/RETAU1140_Pr0.0125/enebal.dat           CHF/RETAU1140_Pr0.0125   27.1 kB
    stat/CHF/RETAU1140_Pr0.025/enebal.dat            CHF/RETAU1140_Pr0.025    27.1 kB
    stat/CHF/RETAU1140_Pr0.0625/enebal.dat           CHF/RETAU1140_Pr0.0625   27.1 kB
    stat/CHF/RETAU1140_Pr0.125/enebal.dat            CHF/RETAU1140_Pr0.125    27.1 kB
    stat/CHF/RETAU1140_Pr0.25/enebal.dat             CHF/RETAU1140_Pr0.25     27.1 kB
    stat/CHF/RETAU1140_Pr0.5/enebal.dat              CHF/RETAU1140_Pr0.5      27.1 kB
    stat/CHF/RETAU1140_Pr1/enebal.dat                CHF/RETAU1140_Pr1        27.1 kB
    stat/CHF/RETAU1140_Pr4/enebal.dat                CHF/RETAU1140_Pr4        44.0 kB
    stat/CHF/RETAU2000_Pr0.00625/enebal.dat          CHF/RETAU2000_Pr0.00625   39.9 kB
    stat/CHF/RETAU2000_Pr0.0125/enebal.dat           CHF/RETAU2000_Pr0.0125   39.9 kB
    stat/CHF/RETAU2000_Pr0.025/enebal.dat            CHF/RETAU2000_Pr0.025    39.9 kB
    stat/CHF/RETAU2000_Pr0.0625/enebal.dat           CHF/RETAU2000_Pr0.0625   39.9 kB
    stat/CHF/RETAU2000_Pr0.125/enebal.dat            CHF/RETAU2000_Pr0.125    39.9 kB
    stat/CHF/RETAU2000_Pr0.25/enebal.dat             CHF/RETAU2000_Pr0.25     39.9 kB
    stat/CHF/RETAU2000_Pr0.5/enebal.dat              CHF/RETAU2000_Pr0.5      39.9 kB
    stat/CHF/RETAU2000_Pr1/enebal.dat                CHF/RETAU2000_Pr1        39.9 kB
    stat/CWT/RETAU500_Pr0.00625/enebal.dat           CWT/RETAU500_Pr0.00625   16.2 kB
    stat/CWT/RETAU500_Pr0.0125/enebal.dat            CWT/RETAU500_Pr0.0125    16.2 kB
    stat/CWT/RETAU500_Pr0.025/enebal.dat             CWT/RETAU500_Pr0.025     16.2 kB
    stat/CWT/RETAU500_Pr1/enebal.dat                 CWT/RETAU500_Pr1         16.2 kB
    stat/CWT/RETAU1140_Pr0.00625/enebal.dat          CWT/RETAU1140_Pr0.00625   27.1 kB
    stat/CWT/RETAU1140_Pr0.0125/enebal.dat           CWT/RETAU1140_Pr0.0125   27.1 kB
    stat/CWT/RETAU1140_Pr0.025/enebal.dat            CWT/RETAU1140_Pr0.025    27.1 kB
    stat/CWT/RETAU1140_Pr0.0625/enebal.dat           CWT/RETAU1140_Pr0.0625   27.1 kB
    stat/CWT/RETAU1140_Pr0.125/enebal.dat            CWT/RETAU1140_Pr0.125    27.1 kB
    stat/CWT/RETAU1140_Pr0.25/enebal.dat             CWT/RETAU1140_Pr0.25     27.1 kB
    stat/CWT/RETAU1140_Pr0.5/enebal.dat              CWT/RETAU1140_Pr0.5      27.1 kB
    stat/CWT/RETAU1140_Pr1/enebal.dat                CWT/RETAU1140_Pr1        27.1 kB
    stat/UIH/RETAU500_Pr1/enebal.dat                 UIH/RETAU500_Pr1         16.2 kB
  Columns:
      1  y⁺: wall distance (cell centres)
      2  P_θ⁺: production −⟨∂Θ/∂r⟩⟨u_r'θ'⟩
      3  Pr ε_θ⁺: dissipation times Pr (divide by Pr)
      4  Pr D_θ⁺: molecular diffusion times Pr (divide by Pr)
      5  ⟨|∇θ|²⟩: raw mean-square temperature gradient, code units
      6  ⟨∂Θ/∂r⟩²: code units
      7  ⟨∂Θ/∂r⟩: mean radial temperature gradient, code units
      8  ⟨u_r'θ'⟩: turbulent heat flux, code units

* Turbulent kinetic energy budget (tkebal)
  Rows from the axis to the wall; the first row (face adjacent to the axis) is
  omitted. The twelve files stat/RETAU1140_Pr*/tkebal.dat are identical and
  contain one TKE budget at Re_τ ≈ 1132 (velocity statistics do not depend on
  Pr). Not provided for the CHF, CWT and new UIH cases.
  Format: ASCII, 4 columns
  Files:
    stat/RETAU1140_Pr0.00625/tkebal.dat              RETAU1140_Pr0.00625      13.2 kB
    stat/RETAU1140_Pr0.0125/tkebal.dat               RETAU1140_Pr0.0125       13.2 kB
    stat/RETAU1140_Pr0.025/tkebal.dat                RETAU1140_Pr0.025        13.2 kB
    stat/RETAU1140_Pr0.0625/tkebal.dat               RETAU1140_Pr0.0625       13.2 kB
    stat/RETAU1140_Pr0.125/tkebal.dat                RETAU1140_Pr0.125        13.2 kB
    stat/RETAU1140_Pr0.25/tkebal.dat                 RETAU1140_Pr0.25         13.2 kB
    stat/RETAU1140_Pr0.5/tkebal.dat                  RETAU1140_Pr0.5          13.2 kB
    stat/RETAU1140_Pr0.72/tkebal.dat                 RETAU1140_Pr0.72         13.2 kB
    stat/RETAU1140_Pr1/tkebal.dat                    RETAU1140_Pr1            13.2 kB
    stat/RETAU1140_Pr2/tkebal.dat                    RETAU1140_Pr2            13.2 kB
    stat/RETAU1140_Pr4/tkebal.dat                    RETAU1140_Pr4            13.2 kB
    stat/RETAU1140_Pr16/tkebal.dat                   RETAU1140_Pr16           13.2 kB
    stat/RETAU500_Pr1/tkebal.dat                     RETAU500_Pr1             11.2 kB
    stat/RETAU2000_Pr1/tkebal.dat                    RETAU2000_Pr1            32.2 kB
    stat/RETAU3000_Pr1/tkebal.dat                    RETAU3000_Pr1            43.6 kB
    stat/RETAU6000_Pr1/tkebal.dat                    RETAU6000_Pr1            73.6 kB
    stat/RE17000_EXPL/tkebal.dat                     RE17000_EXPL             11.2 kB
  Columns:
      1  y⁺: wall distance
      2  P⁺: TKE production
      3  (ε + D_ν)⁺: dissipation plus viscous diffusion (negative; vanishes at
         the wall)
      4  k⁺/|col 3|: turbulence time scale k/(−col 3) in units ν/u_τ²

* Global flow properties, one line per case (flowprop, 36 values)
  Code units: R = 1, U_b = 0.5. The summary table stat/summary_all_cases.dat
  collects the main quantities for all cases.
  Format: ASCII, a single line of 36 values ('-' = not available; header lines
  in new files)
  Files:
    stat/RETAU1140_Pr0.00625/flowprop.dat            RETAU1140_Pr0.00625        960 B
    stat/RETAU1140_Pr0.0125/flowprop.dat             RETAU1140_Pr0.0125         956 B
    stat/RETAU1140_Pr0.025/flowprop.dat              RETAU1140_Pr0.025          956 B
    stat/RETAU1140_Pr0.0625/flowprop.dat             RETAU1140_Pr0.0625         956 B
    stat/RETAU1140_Pr0.125/flowprop.dat              RETAU1140_Pr0.125          955 B
    stat/RETAU1140_Pr0.25/flowprop.dat               RETAU1140_Pr0.25           960 B
    stat/RETAU1140_Pr0.5/flowprop.dat                RETAU1140_Pr0.5            960 B
    stat/RETAU1140_Pr1/flowprop.dat                  RETAU1140_Pr1              960 B
    stat/RETAU1140_Pr2/flowprop.dat                  RETAU1140_Pr2              960 B
    stat/RETAU1140_Pr4/flowprop.dat                  RETAU1140_Pr4              960 B
    stat/RETAU1140_Pr16/flowprop.dat                 RETAU1140_Pr16             960 B
    stat/CHF/RETAU180_Pr0.00625/flowprop.dat         CHF/RETAU180_Pr0.00625    2.7 kB
    stat/CHF/RETAU180_Pr0.025/flowprop.dat           CHF/RETAU180_Pr0.025      2.7 kB
    stat/CHF/RETAU180_Pr0.0625/flowprop.dat          CHF/RETAU180_Pr0.0625     2.7 kB
    stat/CHF/RETAU180_Pr0.125/flowprop.dat           CHF/RETAU180_Pr0.125      2.7 kB
    stat/CHF/RETAU180_Pr0.25/flowprop.dat            CHF/RETAU180_Pr0.25       2.7 kB
    stat/CHF/RETAU180_Pr0.5/flowprop.dat             CHF/RETAU180_Pr0.5        2.7 kB
    stat/CHF/RETAU180_Pr1/flowprop.dat               CHF/RETAU180_Pr1          2.7 kB
    stat/CHF/RETAU180_Pr4/flowprop.dat               CHF/RETAU180_Pr4          2.7 kB
    stat/CHF/RETAU180_Pr16/flowprop.dat              CHF/RETAU180_Pr16         2.8 kB
    stat/CHF/RETAU500_Pr0.00625/flowprop.dat         CHF/RETAU500_Pr0.00625    2.7 kB
    stat/CHF/RETAU500_Pr0.0125/flowprop.dat          CHF/RETAU500_Pr0.0125     2.7 kB
    stat/CHF/RETAU500_Pr0.025/flowprop.dat           CHF/RETAU500_Pr0.025      2.7 kB
    stat/CHF/RETAU500_Pr0.0625/flowprop.dat          CHF/RETAU500_Pr0.0625     2.7 kB
    stat/CHF/RETAU500_Pr0.125/flowprop.dat           CHF/RETAU500_Pr0.125      2.7 kB
    stat/CHF/RETAU500_Pr0.25/flowprop.dat            CHF/RETAU500_Pr0.25       2.7 kB
    stat/CHF/RETAU500_Pr0.5/flowprop.dat             CHF/RETAU500_Pr0.5        2.7 kB
    stat/CHF/RETAU500_Pr1/flowprop.dat               CHF/RETAU500_Pr1          2.7 kB
    stat/CHF/RETAU500_Pr4/flowprop.dat               CHF/RETAU500_Pr4          2.7 kB
    stat/CHF/RETAU500_Pr16/flowprop.dat              CHF/RETAU500_Pr16         2.7 kB
    stat/CHF/RETAU1140_Pr0.00625/flowprop.dat        CHF/RETAU1140_Pr0.00625    2.7 kB
    stat/CHF/RETAU1140_Pr0.0125/flowprop.dat         CHF/RETAU1140_Pr0.0125    2.7 kB
    stat/CHF/RETAU1140_Pr0.025/flowprop.dat          CHF/RETAU1140_Pr0.025     2.7 kB
    stat/CHF/RETAU1140_Pr0.0625/flowprop.dat         CHF/RETAU1140_Pr0.0625    2.7 kB
    stat/CHF/RETAU1140_Pr0.125/flowprop.dat          CHF/RETAU1140_Pr0.125     2.7 kB
    stat/CHF/RETAU1140_Pr0.25/flowprop.dat           CHF/RETAU1140_Pr0.25      2.7 kB
    stat/CHF/RETAU1140_Pr0.5/flowprop.dat            CHF/RETAU1140_Pr0.5       2.7 kB
    stat/CHF/RETAU1140_Pr1/flowprop.dat              CHF/RETAU1140_Pr1         2.7 kB
    stat/CHF/RETAU1140_Pr2/flowprop.dat              CHF/RETAU1140_Pr2         2.7 kB
    stat/CHF/RETAU1140_Pr4/flowprop.dat              CHF/RETAU1140_Pr4         2.7 kB
    stat/CHF/RETAU1140_Pr16/flowprop.dat             CHF/RETAU1140_Pr16        2.8 kB
    stat/CHF/RETAU2000_Pr0.00625/flowprop.dat        CHF/RETAU2000_Pr0.00625    2.7 kB
    stat/CHF/RETAU2000_Pr0.0125/flowprop.dat         CHF/RETAU2000_Pr0.0125    2.7 kB
    stat/CHF/RETAU2000_Pr0.025/flowprop.dat          CHF/RETAU2000_Pr0.025     2.7 kB
    stat/CHF/RETAU2000_Pr0.0625/flowprop.dat         CHF/RETAU2000_Pr0.0625    2.7 kB
    stat/CHF/RETAU2000_Pr0.125/flowprop.dat          CHF/RETAU2000_Pr0.125     2.7 kB
    stat/CHF/RETAU2000_Pr0.25/flowprop.dat           CHF/RETAU2000_Pr0.25      2.7 kB
    stat/CHF/RETAU2000_Pr0.5/flowprop.dat            CHF/RETAU2000_Pr0.5       2.7 kB
    stat/CHF/RETAU2000_Pr1/flowprop.dat              CHF/RETAU2000_Pr1         2.7 kB
    stat/CHF/RETAU3000_Pr0.00625/flowprop.dat        CHF/RETAU3000_Pr0.00625    2.7 kB
    stat/CHF/RETAU3000_Pr0.0125/flowprop.dat         CHF/RETAU3000_Pr0.0125    2.8 kB
    stat/CHF/RETAU3000_Pr1/flowprop.dat              CHF/RETAU3000_Pr1         2.7 kB
    stat/CHF/RETAU6000_Pr1/flowprop.dat              CHF/RETAU6000_Pr1         2.7 kB
    stat/CWT/RETAU180_Pr0.00625/flowprop.dat         CWT/RETAU180_Pr0.00625    2.7 kB
    stat/CWT/RETAU180_Pr0.0125/flowprop.dat          CWT/RETAU180_Pr0.0125     2.7 kB
    stat/CWT/RETAU180_Pr0.025/flowprop.dat           CWT/RETAU180_Pr0.025      2.7 kB
    stat/CWT/RETAU180_Pr0.0625/flowprop.dat          CWT/RETAU180_Pr0.0625     2.7 kB
    stat/CWT/RETAU180_Pr0.125/flowprop.dat           CWT/RETAU180_Pr0.125      2.7 kB
    stat/CWT/RETAU180_Pr0.25/flowprop.dat            CWT/RETAU180_Pr0.25       2.7 kB
    stat/CWT/RETAU180_Pr0.5/flowprop.dat             CWT/RETAU180_Pr0.5        2.7 kB
    stat/CWT/RETAU180_Pr1/flowprop.dat               CWT/RETAU180_Pr1          2.7 kB
    stat/CWT/RETAU180_Pr4/flowprop.dat               CWT/RETAU180_Pr4          2.7 kB
    stat/CWT/RETAU180_Pr16/flowprop.dat              CWT/RETAU180_Pr16         2.8 kB
    stat/CWT/RETAU500_Pr0.00625/flowprop.dat         CWT/RETAU500_Pr0.00625    2.7 kB
    stat/CWT/RETAU500_Pr0.0125/flowprop.dat          CWT/RETAU500_Pr0.0125     2.7 kB
    stat/CWT/RETAU500_Pr0.025/flowprop.dat           CWT/RETAU500_Pr0.025      2.7 kB
    stat/CWT/RETAU500_Pr1/flowprop.dat               CWT/RETAU500_Pr1          2.7 kB
    stat/CWT/RETAU500_Pr4/flowprop.dat               CWT/RETAU500_Pr4          2.7 kB
    stat/CWT/RETAU500_Pr16/flowprop.dat              CWT/RETAU500_Pr16         2.7 kB
    stat/CWT/RETAU1140_Pr0.00625/flowprop.dat        CWT/RETAU1140_Pr0.00625    2.7 kB
    stat/CWT/RETAU1140_Pr0.0125/flowprop.dat         CWT/RETAU1140_Pr0.0125    2.7 kB
    stat/CWT/RETAU1140_Pr0.025/flowprop.dat          CWT/RETAU1140_Pr0.025     2.7 kB
    stat/CWT/RETAU1140_Pr0.0625/flowprop.dat         CWT/RETAU1140_Pr0.0625    2.7 kB
    stat/CWT/RETAU1140_Pr0.125/flowprop.dat          CWT/RETAU1140_Pr0.125     2.7 kB
    stat/CWT/RETAU1140_Pr0.25/flowprop.dat           CWT/RETAU1140_Pr0.25      2.7 kB
    stat/CWT/RETAU1140_Pr0.5/flowprop.dat            CWT/RETAU1140_Pr0.5       2.7 kB
    stat/CWT/RETAU1140_Pr1/flowprop.dat              CWT/RETAU1140_Pr1         2.7 kB
    stat/CWT/RETAU1140_Pr2/flowprop.dat              CWT/RETAU1140_Pr2         2.7 kB
    stat/CWT/RETAU1140_Pr4/flowprop.dat              CWT/RETAU1140_Pr4         2.7 kB
    stat/CWT/RETAU1140_Pr16/flowprop.dat             CWT/RETAU1140_Pr16        2.7 kB
    stat/CWT/RETAU2000_Pr1/flowprop.dat              CWT/RETAU2000_Pr1         2.7 kB
    stat/CWT/RETAU3000_Pr0.00625/flowprop.dat        CWT/RETAU3000_Pr0.00625    2.7 kB
    stat/CWT/RETAU3000_Pr1/flowprop.dat              CWT/RETAU3000_Pr1         2.7 kB
    stat/CWT/RETAU6000_Pr1/flowprop.dat              CWT/RETAU6000_Pr1         2.7 kB
    stat/UIH/RETAU180_Pr0.00625/flowprop.dat         UIH/RETAU180_Pr0.00625    2.7 kB
    stat/UIH/RETAU180_Pr0.0125/flowprop.dat          UIH/RETAU180_Pr0.0125     2.7 kB
    stat/UIH/RETAU180_Pr0.025/flowprop.dat           UIH/RETAU180_Pr0.025      2.7 kB
    stat/UIH/RETAU180_Pr0.0625/flowprop.dat          UIH/RETAU180_Pr0.0625     2.7 kB
    stat/UIH/RETAU180_Pr0.125/flowprop.dat           UIH/RETAU180_Pr0.125      2.7 kB
    stat/UIH/RETAU180_Pr0.25/flowprop.dat            UIH/RETAU180_Pr0.25       2.7 kB
    stat/UIH/RETAU180_Pr0.5/flowprop.dat             UIH/RETAU180_Pr0.5        2.7 kB
    stat/UIH/RETAU180_Pr1/flowprop.dat               UIH/RETAU180_Pr1          2.7 kB
    stat/UIH/RETAU180_Pr4/flowprop.dat               UIH/RETAU180_Pr4          2.7 kB
    stat/UIH/RETAU180_Pr16/flowprop.dat              UIH/RETAU180_Pr16         2.9 kB
    stat/UIH/RETAU500_Pr1/flowprop.dat               UIH/RETAU500_Pr1          2.7 kB
    stat/UIH/RETAU500_Pr4/flowprop.dat               UIH/RETAU500_Pr4          2.7 kB
    stat/UIH/RETAU500_Pr16/flowprop.dat              UIH/RETAU500_Pr16         2.7 kB
  Columns:
      1  Re_b: bulk Reynolds number 2RU_b/ν
      2  Re_τ: friction Reynolds number u_τR/ν
      3  λ: friction factor 8τ_w/(ρU_b²) (= 4C_f)
      4  u_τ: friction velocity, code units (R = 1, U_b = 0.5)
      5  U_CL⁺: centreline velocity
      6  ⟨u_z'²⟩⁺_max: peak axial velocity variance
      7  y⁺: location of col 6
      8  P⁺_max: peak TKE production
      9  y⁺: location of col 8
     10  ε⁺_peak: peak of TKE (dissipation + viscous diffusion); '-' (not
         available) in the 2023–2024 runs
     11  y⁺: location of col 10; '-' where col 10 is not available
     12  d²(⟨u_z'²⟩⁺/2)/dy⁺²|_w: wall curvature of half the axial variance
     13  d²k⁺/dy⁺²|_w: wall curvature of TKE (= wall dissipation)
     14  η⁺_w: Kolmogorov length at the wall, (col 13)^(-1/4)
     15  Θ_m: area-averaged mean temperature, code units
     16  Θ_b: bulk (mixed-mean) temperature, code units
     17  T_τ: friction temperature, code units
     18  Nu: Nusselt number 2Rh/k based on Θ_b
     19  Θ_CL⁺: centreline temperature in wall units
     20  ⟨θ'²⟩⁺_max: peak temperature variance
     21  y⁺: location of col 20
     22  ⟨u_r'²⟩⁺_max: peak radial velocity variance
     23  y⁺: location of col 22
     24  ⟨u_θ'²⟩⁺_max: peak azimuthal velocity variance
     25  y⁺: location of col 24
     26  ⟨u_z'u_r'⟩⁺_max: peak Reynolds shear stress
     27  y⁺: location of col 26
     28  ⟨u_r'θ'⟩⁺_max: peak turbulent heat flux
     29  y⁺: location of col 28
     30  ⟨p'²⟩⁺_w: wall pressure variance
     31  ⟨p'²⟩⁺_max: peak pressure variance
     32  y⁺: location of col 31
     33  P_w: mean wall pressure, code units
     34  Pr: Prandtl number
     35  P_θ⁺_max: peak production of temperature variance
     36  y⁺: location of col 35

* Global flow properties, older format (32 values)
  Written by an older version of the post-processing code: columns 1–32 have
  the same meaning as in the 36-value files; columns 33–36 are missing.
  Format: ASCII, a single line of 32 numbers
  Files:
    stat/RETAU500_Pr1/flowprop.dat                   RETAU500_Pr1               833 B
    stat/RETAU1140_Pr1/RE44000/flowprop.dat          RETAU1140_Pr1/RE44000      833 B
    stat/RETAU2000_Pr1/flowprop.dat                  RETAU2000_Pr1              833 B
    stat/RETAU3000_Pr1/flowprop.dat                  RETAU3000_Pr1              833 B
    stat/RETAU6000_Pr1/flowprop.dat                  RETAU6000_Pr1              833 B
  Columns:
      1  Re_b: bulk Reynolds number 2RU_b/ν
      2  Re_τ: friction Reynolds number u_τR/ν
      3  λ: friction factor 8τ_w/(ρU_b²) (= 4C_f)
      4  u_τ: friction velocity, code units (R = 1, U_b = 0.5)
      5  U_CL⁺: centreline velocity
      6  ⟨u_z'²⟩⁺_max: peak axial velocity variance
      7  y⁺: location of col 6
      8  P⁺_max: peak TKE production
      9  y⁺: location of col 8
     10  ε⁺_peak: peak of TKE (dissipation + viscous diffusion); not valid in
         the 2023–2024 runs and should not be used there
     11  y⁺: location of col 10
     12  d²(⟨u_z'²⟩⁺/2)/dy⁺²|_w: wall curvature of half the axial variance
     13  d²k⁺/dy⁺²|_w: wall curvature of TKE (= wall dissipation)
     14  η⁺_w: Kolmogorov length at the wall, (col 13)^(-1/4)
     15  Θ_m: area-averaged mean temperature, code units
     16  Θ_b: bulk (mixed-mean) temperature, code units
     17  T_τ: friction temperature, code units
     18  Nu: Nusselt number 2Rh/k based on Θ_b
     19  Θ_CL⁺: centreline temperature in wall units
     20  ⟨θ'²⟩⁺_max: peak temperature variance
     21  y⁺: location of col 20
     22  ⟨u_r'²⟩⁺_max: peak radial velocity variance
     23  y⁺: location of col 22
     24  ⟨u_θ'²⟩⁺_max: peak azimuthal velocity variance
     25  y⁺: location of col 24
     26  ⟨u_z'u_r'⟩⁺_max: peak Reynolds shear stress
     27  y⁺: location of col 26
     28  ⟨u_r'θ'⟩⁺_max: peak turbulent heat flux
     29  y⁺: location of col 28
     30  ⟨p'²⟩⁺_w: wall pressure variance
     31  ⟨p'²⟩⁺_max: peak pressure variance
     32  y⁺: location of col 31

* Summary table of global quantities for all cases
  Re_b, Re_τ, Pr, Pe_τ, grid, averaging time, Nu, St, λ, U_CL⁺, Θ_CL⁺, Θ_b⁺,
  folder and reference for every case.
  Format: ASCII columns, '#' header; text columns 1, 16, 17
  Files:
    stat/summary_all_cases.dat                                                19.0 kB
  Columns:
      1  forcing: UIH, CHF or CWT
      2  Re_b:
      3  Re_τ:
      4  Pr:
      5  Pe_τ: Pr Re_τ
      6  N_z:
      7  N_r:
      8  N_φ:
      9  ETT: averaging time in R/u_τ
     10  Nu: bulk-temperature based
     11  St: Nu/(Re_b Pr)
     12  λ: friction factor
     13  U_CL⁺:
     14  Θ_CL⁺:
     15  Θ_b⁺: bulk temperature in wall units
     16  folder: relative to the dataset URL
     17  reference: see file header

OTHER FILES
-----------
  stat/stats.tgz
      Archive (2024) of enebal.dat and tkebal.dat for the UIH cases at Re_τ ≈
      1140 and for six CHF cases at Re_τ ≈ 1140 (folders *_new_heating, Pr =
      0.00625, 0.0125, 0.025, 0.5, 1, 4). Superseded by the individual files;
      the dissipation column of the CHF tkebal.dat files in this archive is
      not valid and should not be used.
  stat/flow.tgz
      Archive of tkebal.dat files (TKE budgets) from velocity-only pipe-flow
      DNS at Re_b = 5300–612000, including grid- and domain-sensitivity tests.
      Not part of the passive-scalar study; see the pipe dataset.
  stat/readme.txt
      Plain-text description of the files; where it differs from this page,
      the column descriptions on this page apply.
  stat/README.txt
      Older version of readme.txt, with errors in the column numbering; use
      readme.txt or this page instead.
  stat/RETAU1140_Pr0.00625/README.txt
      Copy of stat/README.txt.

CONTACT
-------
  sergio.pirozzoli@uniroma1.it

(README generated 2026-11-28)
