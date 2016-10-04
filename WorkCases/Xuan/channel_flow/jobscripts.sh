#!/bin/bash
#SBATCH --job-name="wlt_chnl"
#SBATCH -n 1
#SBATCH -p hussaini_q
#SBATCH --mail-type="ALL"
#SBATCH -t 96:00:00
srun wlt_3d_parallel_channel_isothermal_RANS.out channel_isothermal_RANS_KOME.inp > run_from_t_0.log 
