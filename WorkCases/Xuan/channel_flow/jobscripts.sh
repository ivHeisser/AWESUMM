#!/bin/bash
#SBATCH --job-name="wlt_chnl"
#SBATCH -n 8
#SBATCH -p hussaini_q
# #SBATCH -p genacc_q
#SBATCH --mail-type="ALL"
#SBATCH -t 96:00:00
srun wlt_3d_parallel_channel_isothermal_RANS.out channelCurv_RANS_R3000_Rt200_M0p5_SA.inp > run_from_t_0_SA_2D.log 
