#!/bin/sh
ulimit -s unlimited
cp -p ../../simulator ../../wlt_3d_parallel_proof_of_concept.out ./
cp -rp ../input ./
mkdir results
nohup ./simulator > run.output 2>&1 &

