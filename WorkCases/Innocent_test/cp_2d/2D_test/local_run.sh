#!/bin/sh

shToolsFile="../../shTools.sh"
if [ -f "${shToolsFile}" ]; then
  source "${shToolsFile}"
fi
outFile="run.output"

ulimit -s unlimited
rm -rf input results simulator *.out rt_* "${outFile}" *.tmp
cp -p ../../simulator ../../*proof_of_concept.out ./
cp -rp ../input ./
mkdir results
start_date=`date`
#./simulator
nohup ./simulator >> "${outFile}" 2>&1 &
end_date=`date`
#nohup ./res2vis_db_tree_proof_of_concept.out -tvdgP results/proof.obs.0000.p0.res ../obs2 >> "${outFile}" 2>&1 &
echo "Starting date: ${start_date}" >> "${outFile}"
echo "Ending   date: ${end_date}" >> "${outFile}"

if [ "$( type -t formatDateDiff )" == "function" ]; then
  echo "the process lasted for $( formatDateDiff $(( $( date -d "$end_date" +%s )-$( date -d "$start_date" +%s ) )) )" >> "${outFile}"
fi


