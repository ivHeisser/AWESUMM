#!/bin/sh -f

# $* will contain the name of the executable to run, as well as
# all the arguments that were passed in from mpirun

# This will run the user program (with all arugments from mpirun
# and direct the output to the files "mpi_output.0" through
# "mpi_output.(n-1)"

$* > logs/mpi_output.$PMI_RANK.log

exit 0
