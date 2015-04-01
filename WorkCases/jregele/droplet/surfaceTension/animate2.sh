#!/bin/bash
# ************** GUID ******************* #
# 	This file makes animation out of variables given
# 	You need to set the variables you want to plot as well as the ranges and # of time steps:
# 	DON'T FORGET to indicate the right path file
###########################################
# set the variables:
U1=1
U4=2  # 2 density, 6 pressure, 7 Temp, 8 Vel, 9 Fuel, 10 React

# number of time steps and time step:
Tstep=500
St=1

# set the ranges:
MIN=0.0
MAX=2.0

# make the plot.gpi file:
echo "clear" > plot.gpi
echo "reset" >> plot.gpi
echo "set terminal gif animate delay 0.01" >> plot.gpi
echo "set output \"animate.gif\"" >> plot.gpi
echo "set isosample 40" >> plot.gpi
echo "set hidden3d" >> plot.gpi
for i in `seq 0 1 9`
do
echo "p \"./results/test1.000${i}.dat\" u $U1:(\$$U4)" \
>> plot.gpi
echo "set yrange [$MIN:$MAX];" \
>> plot.gpi
done

for i in `seq 10 1 99`
do
echo "p \"./results/test1.00${i}.dat\" u $U1:(\$$U4)" \
>> plot.gpi
echo "set yrange [$MIN:$MAX];" \
>> plot.gpi
done

for i in `seq 100 1 999`
do
echo "p \"./results/test1.0${i}.dat\" u $U1:(\$$U4)" \
>> plot.gpi
echo "set yrange [$MIN:$MAX];" \
>> plot.gpi
done

for i in `seq 1000 1 5000`
do
echo "p \"./results/test1.${i}.dat\" u $U1:(\$$U4)" \
>> plot.gpi
echo "set yrange [$MIN:$MAX];" \
>> plot.gpi
done

# Run the plot.gpi file with gnuplot  ==>load 'plot.gpi'
gnuplot 'plot.gpi' 


