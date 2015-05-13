#!/bin/sh
ulimit -s unlimited
rm -rf input results simulator *.out rt_* run.output *.tmp
cp -p ../../simulator ../../*proof_of_concept.out ./
cp -rp ../input ./
mkdir results
start_date=`date`
#./simulator
nohup ./simulator >> run.output 2>&1 &
end_date=`date`
#nohup ./res2vis_db_tree_proof_of_concept.out -tvdgP results/proof.obs.0000.p0.res ../obs2 >> run.output 2>&1 &
echo "Starting date: ${start_date}" >> run.output
echo "Ending   date: ${end_date}" >> run.output


