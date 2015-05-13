#!/bin/sh
ulimit -s unlimited
rm -rf input results simulator *.out rt_* run.output *.tmp
cp -p ../../simulator ../../*proof_of_concept.out ./
cp -rp ../input ./
mkdir results
nohup ./simulator > run.output 2>&1 &

