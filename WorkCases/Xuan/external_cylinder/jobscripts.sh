#!/bin/bash
#SBATCH --job-name="wlt_cyl"
#SBATCH -n 8
# #SBATCH -p hussaini_q
#SBATCH -p genacc_q
#SBATCH --mail-type="ALL"
#SBATCH -t 96:00:00
srun wlt_3d_parallel_external_cylinder.out external_cylinder_KOME.inp > run_from_t_0_KOME_3D.log 
