# Real and imaginary parts of the complex susceptibility against the frequency
load "../style.gnu"
set output "susceptibility.png"
set multiplot layout 2,1
set lmargin 12
set logscale x
set xrange [0.15:25]
set xtics (0.2, 0.5, 1, 2, 5, 10, 20)
set format x ""
unset xlabel
set ylabel "{/:Italic χ}'"
set yrange [0:0.4]
set ytics 0.1
set format y "%.1f"
set key top right
d = "results/susceptibility_debye.dat"; s = "results/susceptibility_dipolar.dat"; h = "results/susceptibility_dipolar_hi.dat"; th = "results/theory.dat"
plot th using 2:3  with lines lw 2 lc rgb GRAY title "Brown, without interactions", \
     th using 2:7  with lines lw 2 lc rgb BLUE title "Berkov et al. (2009), {/:Italic λ} = 1, {/:Italic φ} = 0.05", \
     th using 2:11 with lines lw 2 dt 2 lc rgb BLUE title "linear limit", \
     d using 2:3:4 with yerrorbars pt 7 ps 1.8 lw 2 lc rgb GRAY notitle, \
     s using 2:3:4 with yerrorbars pt 9 ps 1.8 lw 2 lc rgb BLUE notitle, \
     h using 2:3:4 with yerrorbars pt 5 ps 1.6 lw 2 lc rgb ORANGE notitle
set format x "%g"
set xlabel "Frequency, {/:Italic ω τ_B}"
set ylabel "{/:Italic χ}''"
set yrange [0:0.4]
set ytics 0.1
set format y "%.1f"
plot th using 2:4  with lines lw 2 lc rgb GRAY notitle, \
     th using 2:8  with lines lw 2 lc rgb BLUE notitle, \
     th using 2:12 with lines lw 2 dt 2 lc rgb BLUE notitle, \
     d using 2:5:6 with yerrorbars pt 7 ps 1.8 lw 2 lc rgb GRAY title "SIMMSUS, {/:Italic λ} = 0", \
     s using 2:5:6 with yerrorbars pt 9 ps 1.8 lw 2 lc rgb BLUE title "SIMMSUS, {/:Italic λ} = 1", \
     h using 2:5:6 with yerrorbars pt 5 ps 1.6 lw 2 lc rgb ORANGE title "SIMMSUS, {/:Italic λ} = 1, with HI"
unset multiplot
