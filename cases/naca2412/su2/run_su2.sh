#!/bin/bash
# Job script used for the 10.326 deg case. case.cfg = case_a10p326.cfg; solution.dat = 12.4 deg restart.
#SBATCH -J su2-a10p326
#SBATCH -N 1
#SBATCH -n 16
#SBATCH -t 01:00:00
srun SU2_CFD case.cfg
