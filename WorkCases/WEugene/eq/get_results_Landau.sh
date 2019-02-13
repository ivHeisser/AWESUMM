#!/bin/bash -e

srv=landau
dest=h_results
case=$(basename $(pwd))
dir="wlt_git/WorkCases/WEugene/$case"
para="/Applications/ParaView-5.4.0.app/Contents/MacOS/paraview"

mkdir -p $dest
rsync -av $srv:$dir/results/*.vtk $dest;
#for n in $(seq -f "%04g" $1 $3 $2); do
#  echo "$1 $2 $3   $n"
#  rsync -av $srv:$dir/results/*.vtk $dest;
#done
# $para --data=$dest/$case...vtk > log.paraview 2>&1 &
