# Gnuplot script for sedimentation validation.
# It expects:
#   simmsus_predictions.dat
#   literature_batchelor.dat
#   literature_brady.dat
#   literature_richardson_zaki.dat
#
# The data files store velocities with the sign convention used by SIMMSUS/literature.
# The plot uses abs(U) to reproduce the usual positive U/U_s representation.

set terminal pngcairo size 1200,900 enhanced font "Times New Roman,28"
set output "sedimentation_validation.png"

set xlabel "{/Symbol f}"
set ylabel "U / U_s"

set xrange [0.0:0.20]
set yrange [0:1.02]

set border linewidth 2.0
set tics out
set mxtics 5
set mytics 5

set key top right spacing 1.2 samplen 3

set style line 1 lc rgb "black" pt 7 ps 1.2 lw 1.6
set style line 2 lc rgb "black" lt 1 lw 2.2
set style line 3 lc rgb "black" dt 4 lw 2.2
set style line 4 lc rgb "black" dt 2 lw 2.2

plot \
    "simmsus_predictions.dat" using 1:(abs($2)):(abs($3)) with yerrorbars title "SIMMSUS" ls 1, \
    "literature_batchelor.dat" using 1:(abs($2)) with lines title "Batchelor" ls 2, \
    "literature_brady.dat" using 1:(abs($2)) with lines title "Brady-Durlofsky" ls 3, \
    "literature_richardson_zaki.dat" using 1:(abs($2)) with lines title "Richardson-Zaki" ls 4
