# Long-time self-diffusion of Brownian hard spheres without hydrodynamic interactions
load "../style.gnu"
set output "self_diffusion.png"

N = 100

set xlabel "Volume fraction, {/:Italic φ}"
set ylabel "Self-diffusion coefficient, {/:Italic D/D_0}"
set xrange [0:0.17]
set yrange [0.6:1.02]
set xtics 0.05
set format x "%.2f"
set format y "%.2f"
set ytics 0.1
set key bottom left

plot \
  (1.0 - 2.0*x) - 1.0/N with lines lw 3 lc rgb BLACK title "Hanna, Hess and Klein (1982)", \
  (1.0 - 2.0*0.87*x) - 1.0/N with lines lw 3 dt 2 lc rgb GRAY title "the same, contact diameter 1.91{/:Italic a}", \
  "results/self_diffusion.dat" using (strstrt(strcol(1),"phi_") ? $2 : NaN):3:4 \
     with yerrorbars pt 7 ps 2 lw 2 lc rgb BLUE title "SIMMSUS"
