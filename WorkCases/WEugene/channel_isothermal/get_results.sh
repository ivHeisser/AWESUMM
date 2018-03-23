#!/bin/bash -e

srv=h
dest=h_results
case=$(basename $(pwd))
dir="AWESUMM/wlt_git/WorkCases/WEugene/$case"
para="/Applications/ParaView-5.4.0.app/Contents/MacOS/paraview"

mkdir -p $dest
rsync -av $srv:$dir/results/*.vtk $dest
$para --data=$dest/$case...vtk > log.paraview 2>&1 &
