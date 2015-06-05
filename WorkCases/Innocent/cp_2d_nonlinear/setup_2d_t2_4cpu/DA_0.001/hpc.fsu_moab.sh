#!/bin/bash

#MOAB -l nodes=8
#MOAB -j oe
#MOAB -l walltime=48:00:00
#MOAB -m abe
#MOAB -N OPENMPI_ST_DA_ASSIM_2D
PREFIX="2D_DA_0.001"

echo ------------------------------------------------------
echo -n 'Job is running on node '; cat $PBS_NODEFILE
echo ------------------------------------------------------
echo MOAB: qsub is running on $PBS_O_HOST
echo MOAB: originating queue is $PBS_O_QUEUE
echo MOAB: executing queue is $PBS_QUEUE
echo MOAB: working directory is $PBS_O_WORKDIR
echo MOAB: execution mode is $PBS_ENVIRONMENT
echo MOAB: job identifier is $PBS_JOBID
echo MOAB: job name is $PBS_JOBNAME
echo MOAB: node file is $PBS_NODEFILE
echo MOAB: current home directory is $PBS_O_HOME
echo MOAB: PATH = $PBS_O_PATH
echo ----------------------------------------------
echo ------------------------------------------------------
echo -n 'Job is running on node '; cat $PBS_NODEFILE
echo ------------------------------------------------------

module load intel-openmpi
JOB_RUNDIR="${HOME}/scratch/${PREFIX}_${PBS_JOBID}"
JOB_BINDIR="${HOME}/2012_03_29_distrib/WorkCases/Innocent/cp_2d"
INPUT_DIR=${JOB_RUNDIR}/input
OUTPUT_DIR=${JOB_RUNDIR}/results
#creating the working directory into scratch
mkdir ${JOB_RUNDIR}
#creating the input and the output directories
mkdir ${INPUT_DIR}
mkdir ${OUTPUT_DIR}
#moving to the MOAB wor directory
cd $PBS_O_WORKDIR
#copying programs
cp -pv ${JOB_BINDIR}/simulator ${JOB_BINDIR}/wlt_3d_parallel_proof_of_concept.out ${JOB_RUNDIR}
#copying input parameters
cp -pv simulator_namelist proof_of_concept.inp hpc.fsu_moab.sh ${JOB_RUNDIR}
#copying the input data
cp ../input/*.nc ${INPUT_DIR}
#moving to the working director
cd ${JOB_RUNDIR}
#loading environment
module load intel-openmpi
LD_LIBRARY_PATH=/opt/hpc/intel/lib64:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH
ulimit -s unlimited
#calling the simulator
./simulator
rm simulator *.out

