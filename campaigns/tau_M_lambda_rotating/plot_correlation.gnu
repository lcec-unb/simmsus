# Autocorrelation of the nematic tensor for some values of lambda.
# Usage: gnuplot -c plot_correlation.gnu <sweep folder>
load "../../validation/style.gnu"
dir = ARG1."/analysis/"
set output dir."correlation.png"
set xlabel "Time difference, {/:Italic t} ({/:Italic a}^2/{/:Italic D})"
set ylabel "Autocorrelation, {/:Italic C_Q}"
set logscale y
set xrange [0:3]
set yrange [0.02:1]
set format y "%g"
set key top right
f(l) = sprintf("%scorrelation_%.4f.dat", dir, l)
above(c,e) = (c > 2*e ? c : NaN)
plot dir."isolated_dipole.dat" using 1:2 with lines lw 3 dt 2 lc rgb GRAY title "no interactions (exact)", \
  for [i=1:3] f(real(word("1.0 3.2222 5.0",i))) using 1:(above($2,$3)) with lines lw 5 lc rgb word(BLUE." ".AQUA." ".ORANGE,i) title "λ = ".word("1 3.2 5",i), \
  for [i=1:3] f(real(word("1.0 3.2222 5.0",i))) using 1:6 with lines lw 2 dt 3 lc rgb BLACK title (i==1 ? "best single exponential" : "")
