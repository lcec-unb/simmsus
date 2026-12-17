# Autocorrelation of each type of fluctuation, for one value of lambda.
# Usage: gnuplot -c plot_components.gnu <sweep folder> <lambda>
load "../../validation/style.gnu"
dir = ARG1."/analysis/"
set output sprintf("%scomponents_%.4f.png", dir, real(ARG2))
set xlabel "Time difference, {/:Italic t} ({/:Italic a}^2/{/:Italic D})"
set ylabel "Autocorrelation"
set title sprintf("λ = %g", real(ARG2))
set xrange [0:4]
set yrange [-0.2:1]
set key top right
file = sprintf("%scomponents_%.4f.dat", dir, real(ARG2))
plot 0 with lines lw 1.5 lc rgb GRAY notitle, \
  file using 1:8 with lines lw 5 lc rgb ORANGE title "direction, out of the plane of the field", \
  file using 1:2 with lines lw 5 lc rgb AQUA   title "degree of order", \
  file using 1:6 with lines lw 5 lc rgb BLUE   title "direction, in the plane of the field"
