set terminal pngcairo enhanced size 1200,900 font "Times New Roman,28"
set output "results/openmp_scaling.png"

set xlabel "OpenMP threads"
set ylabel "Total simulation time [s]"

set border linewidth 1.8
set tics out nomirror

set grid

set key off

set style line 1 lc rgb "black" pt 7 ps 1.5 lw 2.5

plot "results/openmp_scaling.dat" using 1:2 with linespoints ls 1
