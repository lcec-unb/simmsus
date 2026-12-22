# Variance of the velocities of random arrangements against the size of the
# periodic box, divided by the value for point forces (see postprocess.sh)
load "../style.gnu"
set output "box_size_variance.png"

set xlabel "Inverse size of the box, {/:Italic a/l}"
set ylabel "Variance / value for point forces"
set xrange [0:0.062]
set yrange [0:1.2]
set xtics 0.01
set format x "%.2f"
set format y "%.1f"
set key bottom left

vertical(x)   = a0 + a1*x + a2*x**2
horizontal(x) = b0 + b1*x + b2*x**2
a0 = 1; a1 = -10; a2 = 10; b0 = 1; b1 = -10; b2 = 10
set fit quiet nolog errorvariables
fit vertical(x)   "results/box_size.dat" using ($1 == 0.05 ? $12 : NaN):8:9   yerror via a0, a1, a2
fit horizontal(x) "results/box_size.dat" using ($1 == 0.05 ? $12 : NaN):10:11 yerror via b0, b1, b2
set print "results/box_size_fit.dat"
print "# Fit c0 + c1 a/l + c2 (a/l)^2 to the variances divided by the values for point forces, phi = 0.05"
print sprintf("vertical   c0 = %.3f +- %.3f", a0, a0_err)
print sprintf("horizontal c0 = %.3f +- %.3f", b0, b0_err)
set print

plot \
  1 with lines lw 3 lc rgb BLACK title "point forces (Caflisch and Luke 1985)", \
  vertical(x)   with lines lw 2 dt 2 lc rgb BLUE notitle, \
  horizontal(x) with lines lw 2 dt 2 lc rgb ORANGE notitle, \
  "results/box_size.dat" using ($1 == 0.05 ? $12 : NaN):8:9   with yerrorbars pt 7 ps 2 lw 2 lc rgb BLUE   title "SIMMSUS, vertical", \
  ""                     using ($1 == 0.05 ? $12 : NaN):10:11 with yerrorbars pt 5 ps 2 lw 2 lc rgb ORANGE title "SIMMSUS, horizontal"
