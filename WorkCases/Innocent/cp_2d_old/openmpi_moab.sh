#!/bin/bash

#MOAB -l nodes=8
#MOAB -j oe
#MOAB -l walltime=10:00:00
#MOAB -m abe 
#MOAB -N OPENMPI_ST_DA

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
MY_WORKDIR="${HOME}/scratch/${PBS_JOBID}"
INPUT_DIR=${MY_WORKDIR}/input
OUTPUT_DIR=${MY_WORKDIR}/results
#creating the working directory into scratch
mkdir ${MY_WORKDIR}
#creating the input and the output directories
mkdir ${INPUT_DIR}
mkdir ${OUTPUT_DIR}
#moving to the MOAB wor directory
cd $PBS_O_WORKDIR
#copying programs and input data
cp -r simulator simulator_namelist *.out proof_of_concept.inp ${MY_WORKDIR}
#copying the input data
cp input/*.dat ${INPUT_DIR}
#moving to the working director
cd ${MY_WORKDIR}
#calling the simulator
./simulator