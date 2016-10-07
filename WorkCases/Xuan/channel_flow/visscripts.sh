#!/bin/bash
#SBATCH --job-name="wlt_vis"
#SBATCH -n 1
#SBATCH -p hussaini_q 
# #SBATCH -p genacc_q
#SBATCH --mail-type="FAIL"
#SBATCH -t 96:00:00

$SLURM_SUBMIT_DIR/res2vis_db_tree_channel_isothermal_RANS.out -vt ./channelCurv_RANS_R3000_Rt200_M0p5/channelCurv_RANS_R3000_Rt200_M0p5.0001.p0.res ./channelCurv_RANS_R3000_Rt200_M0p5/channelCurv_RANS_R3000_Rt200_M0p5.0001
