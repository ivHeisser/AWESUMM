#!/bin/bash
#SBATCH --job-name="wlt_cylinder"
#SBATCH -N 1
#SBATCH --mincpus=8
#SBATCH -p genacc_q
#SBATCH --mail-type="ALL"
#SBATCH -t 96:00:00
mpirun -np 8 wlt_3d_parallel_external_cylinder.out external_cylinder_SA.inp > run_from_t_18.5.log 
