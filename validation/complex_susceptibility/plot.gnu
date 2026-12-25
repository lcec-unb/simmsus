# Real and imaginary parts of the complex susceptibility against the frequency.
# Lines: Brown (gray), Berkov et al. 2009 (blue), its weak-field limit (blue, dashed).
# Symbols: SIMMSUS with lambda = 0 (gray circles), lambda = 1 (blue triangles),
# lambda = 1 with HI (orange squares).
load "../style.gnu"
set terminal pngcairo enhanced size 1200,1100 font "DejaVu Sans,22" background "#ffffff"
set output "susceptibility.png"
set multiplot layout 2,1
set lmargin 12
unset key
set logscale x
set xrange [0.25:20]
set xtics (0.3, 0.5, 1, 2, 5, 10, 20)
set format x ""
unset xlabel
d = "results/susceptibility_debye.dat"; s = "results/susceptibility_dipolar.dat"; h = "results/susceptibility_dipolar_hi.dat"; th = "results/theory.dat"

set ylabel "{/:Italic χ}'"
set yrange [0:0.35]
set ytics 0.05
set format y "%.2f"
set label 1 "(a)" at graph 0.95, graph 0.88 right
plot th using 2:3  with lines lw 2 lc rgb GRAY, \
     th using 2:7  with lines lw 2 lc rgb BLUE, \
     th using 2:11 with lines lw 2 dt 2 lc rgb BLUE, \
     d using 2:3:4 with yerrorbars pt 7 ps 1.5 lw 2 lc rgb GRAY, \
     s using 2:3:4 with yerrorbars pt 9 ps 1.5 lw 2 lc rgb BLUE, \
     h using 2:3:4 with yerrorbars pt 5 ps 1.2 lw 2 lc rgb ORANGE

set format x "%g"
set xlabel "Frequency, {/:Italic ω τ_B}"
set ylabel "{/:Italic χ}''"
set yrange [0:0.2]
set ytics 0.05
set label 1 "(b)" at graph 0.95, graph 0.88 right
plot th using 2:4  with lines lw 2 lc rgb GRAY, \
     th using 2:8  with lines lw 2 lc rgb BLUE, \
     th using 2:12 with lines lw 2 dt 2 lc rgb BLUE, \
     d using 2:5:6 with yerrorbars pt 7 ps 1.5 lw 2 lc rgb GRAY, \
     s using 2:5:6 with yerrorbars pt 9 ps 1.5 lw 2 lc rgb BLUE, \
     h using 2:5:6 with yerrorbars pt 5 ps 1.2 lw 2 lc rgb ORANGE
unset multiplot
