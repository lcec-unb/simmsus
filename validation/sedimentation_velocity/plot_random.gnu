# Mean sedimentation velocity of random suspensions
load "../style.gnu"
set output "random_suspension.png"

# dilute suspensions: drawn up to phi = 0.07
batchelor(x)       = (x < 0.07) ? 1.0 - 6.55*x : NaN
brady_durlofsky(x) = (1.0 - x)**3/(1.0 + 2.0*x)
richardson_zaki(x) = (1.0 - x)**5.1

set xlabel "Volume fraction, {/:Italic φ}"
set ylabel "Mean sedimentation velocity, {/:Italic U/U_s}"
set xrange [0:0.21]
set yrange [0.2:1]
set xtics 0.05
set format y "%.1f"
set samples 500
set key top right

plot \
  batchelor(x)       with lines lw 3 dt 3 lc rgb GRAY   title "Batchelor (1972)", \
  brady_durlofsky(x) with lines lw 3      lc rgb BLACK  title "Brady and Durlofsky (1988)", \
  richardson_zaki(x) with lines lw 3 dt 2 lc rgb ORANGE title "Richardson and Zaki (1954), {/:Italic n} = 5.1", \
  "results/homogeneous.dat" using 1:4:3 with yerrorbars pt 7 ps 2 lw 2 lc rgb BLUE title "SIMMSUS, random arrangements", \
  "results/settling.dat" using 1:4:3 with yerrorbars pt 9 ps 2.2 lw 2 lc rgb AQUA title "SIMMSUS, particles free to move"
