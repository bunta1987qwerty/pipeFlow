Code for "Integral boundary-layer prediction of transition, separation and drag on two airfoils, and what it takes to
match the measurements" (AE 550, SDSU, Fall 2026).

ibl_airfoil.cpp   the complete program in one file (C++17, no libraries); its head describes the methods and the options
run_cases.sh      builds it and runs every calculation of the paper that was made with it (about 2 minutes)
data/             naca2412_upper.csv, naca2412_lower.csv: edge velocities x/c, s/c, Ue/Uinf from the pressures measured in
                  NASA CR-197497; eqh1260.csv: the same from the theoretical pressure in Fage & Walker, ARC R&M 2165.
                  *_shape.csv: the sections themselves, x/c, y/c (NACA 2412 from its formula with a closed trailing edge; *_open_* as the formula leaves it).
                  nasa_*.csv are the boundary-layer measurements read from the plots of NASA CR-197497.

Examples: ./ibl_airfoil data/naca2412_upper.csv data/naca2412_lower.csv 2200000 --trip 0.05        (given pressure)
          ./ibl_airfoil --shape data/naca2412_shape.csv 2200000 --cl 1.33 --trip 0.05              (calculated outer flow)
          ./ibl_airfoil --check                                                                    (verification)
