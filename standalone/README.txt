Code for "Integral boundary-layer prediction of transition, separation and drag on two airfoils, and what it takes to
match the measurements" (AE 550, SDSU, Fall 2026).

ibl_airfoil.cpp   the complete program in one file (C++17, no libraries); its head describes the methods and the options
run_cases.sh      builds it and runs the cases of the paper
data/             edge velocities x/c, s/c, Ue/Uinf: NACA 2412 from the pressures measured in NASA CR-197497, or from XFOIL and SU2
                  (incidence in the file name: a10p326 = 10.326 deg); EQH 1260 from Fage & Walker, ARC R&M 2165.
                  nasa_*.csv are the boundary-layer measurements read from the plots of NASA CR-197497.

Example: ./ibl_airfoil data/naca2412_upper.csv data/naca2412_lower.csv 2200000 --trip 0.05
