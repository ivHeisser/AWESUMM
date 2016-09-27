#!/bin/bash
#SBATCH --job-name="wlt_cyl"
#SBATCH -n 1
#SBATCH -p hussaini_q
#SBATCH --mail-type="ALL"
#SBATCH -t 96:00:00
srun wlt_3d_parallel_external_cylinder.out external_cylinder_SA.inp > run_from_t_19.7.log 
