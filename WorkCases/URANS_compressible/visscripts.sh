#!/bin/bash
#SBATCH --job-name="wlt_vis"
#SBATCH -N 1
#SBATCH --mincpus=1
#SBATCH -p genacc_q
#SBATCH --mail-type="FAIL"
#SBATCH -t 96:00:00

$SLURM_SUBMIT_DIR/res2vis_db_tree_external_cylinder.out -ct results/CC_Re3900_Ma02_URANS2_SAmodel.0209.p0.res results/CC_Re3900_Ma02_URANS2_SAmodel.0209
