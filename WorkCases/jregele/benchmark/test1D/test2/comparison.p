# Gnuplot script for comparing wlt and flux limter methods to exact solution
# for a pocket of higher density fluid translating
set xlabel "x"
set ylabel "Density"
set title "Test 2 Comparison"

   p "results/test2.ti6.test_wlt.0000.dat" u 1:2 title "Exact" with lines lw 3, "results/test2.ti6.test_wlt.0020.dat" u 1:2 title "wlt method", "results/test2.ti6.test_limiter.0020.dat" u 1:2 title "Limiter"

   set size 1.0, 1.0
     set terminal postscript eps color enhanced dashed lw 1 "Helvetica" 22 
     set output "test2.eps"
     replot
     set terminal x11
     set size 1,1
      set output "| epstopdf test2.eps"
   
   p "results/test2.ti6.test_wlt.0000.dat" u 1:2 title "Exact" with lines lw 2, "results/test2.ti6.test_wlt.0020.dat" u 1:2 title "wlt method", "results/test2.ti6.test_limiter.0020.dat" u 1:2 title "Limiter"

