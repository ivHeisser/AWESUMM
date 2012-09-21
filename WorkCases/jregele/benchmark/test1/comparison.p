# Gnuplot script for comparing wlt and flux limter methods to exact solution
# for a pocket of higher density fluid translating
set xlabel "x"
set ylabel "Density"
set title "Test 1 Comparison"

   p "results/test1.ti6.test_wlt.0000.dat" u 1:2 title "Exact" with lines lw 3, "results/test1.ti6.test_wlt.0020.dat" u 1:2 title "wlt method", "results/test1.ti6.test_limiter.0020.dat" u 1:2 title "Limiter"

   set size 1.0, 1.0
     set terminal postscript eps color enhanced dashed lw 1 "Helvetica" 22 
     set output "test1.eps"
     replot
     set terminal x11
     set size 1,1
      set output "| epstopdf test1.eps"
   
   p "results/test1.ti6.test_wlt.0000.dat" u 1:2 title "Exact" with lines lw 2, "results/test1.ti6.test_wlt.0020.dat" u 1:2 title "wlt method", "results/test1.ti6.test_limiter.0020.dat" u 1:2 title "Limiter"

