# Gnuplot script file for plotting data in file "profiles.dat"
# This file is called   profiles.p
#      set terminal enhanced
#      set terminal svg size 410,250 enhanced fname 'Times New Roman' \
#      fsize "12" rounded dashed
      set size 1.0, 0.6
      set terminal postscript portrait enhanced color "Helvetica" 18 # mono dashed lw 1
      set output "my-plot.ps"

      set xtic auto # font 'Verdana,18'        # set xtics automatically
      set ytic auto # font 'Verdana,18'        # set ytics automatically

#      set style line 1 lw 3 lc rgb 'blue'
#      set key at 0,1.1 # font 'Verdana,18'
#      unset key
#      set label "Yield Point" at 0.003,260
#      set arrow from 0.0028,250 to 0.003,280
#      set xr [0.0:0.022]
#      set yr [0:325]

#plot 'test.dat' using 1:4 with linespoints lw 3 lc rgb 'red' lt 3, \
#     'test.dat' using 1:5 with linespoints lw 3 lc rgb 'blue' lt 2

#set key left top
#set key spacing 1.75
set title "Velocity profile" # font 'Verdana,18'
set xlabel "y^+" # font 'Verdana,18'
set ylabel enhanced "u^+" # font 'Verdana,18'
set xrange[0.1:1000]
set yrange[0:25]
set logscale x
plot 'solns_ode.dat' using 2:4 title 'Re_{/Symbol t} 2.763M Ma 0.875' with linespoints lw 3 lc rgb 'red' lt 3, \
#     'solns_ode_tmp.dat' using 2:4 title 'Re_{/Symbol t} 2.763M Ma 0.875' with linespoints lw 3 lc rgb 'blue' lt 3

#set title "Temperature profile" # font 'Verdana,18'
#set xlabel "y" # font 'Verdana,18'
#set ylabel enhanced "T" # font 'Verdana,18'
#plot 'solns_ode.dat' using 5:1 title 'Re_{/Symbol t} 2.763M Ma 0.875' with linespoints lw 3 lc rgb 'red' lt 3
