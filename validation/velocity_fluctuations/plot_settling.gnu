# Particles free to settle, phi = 0.05: autocorrelation of the velocities,
# variance and density fluctuations of the lowest horizontal mode
load "../style.gnu"
sizes  = "64 128 256"
colors = BLUE." ".ORANGE." ".AQUA
file(kind, i) = sprintf("results/%s_N_%s.dat", kind, word(sizes, i))

set output "settling_autocorrelation.png"
set xlabel "Delay, {/:Italic τ U_s/a}"
set ylabel "Autocorrelation of the velocity, {/:Italic R}"
set xrange [0:45]
set yrange [-0.2:1.05]
set format y "%.1f"
set key top right
plot \
  for [i=1:3] file("autocorrelation", i) using 7:3 with lines lw 3 lc rgb word(colors, i) title sprintf("N = %s, vertical", word(sizes, i)), \
  for [i=1:3] file("autocorrelation", i) using 7:(($1+$2)/2) with lines lw 3 dt 2 lc rgb word(colors, i) title sprintf("N = %s, horizontal", word(sizes, i)), \
  0 with lines lw 1 lc rgb GRAY notitle

set output "settling_variance.png"
set xlabel "Time, {/:Italic t U_s/a}"
set ylabel "Variance of the vertical velocity, {/:Italic ⟨U'_z^2⟩/U_s^2}"
set xrange [0:300]
set autoscale y
set yrange [0:*]
set format y "%.2f"
set key top right
plot for [i=1:3] file("variance", i) using 13:6 with lines lw 2 lc rgb word(colors, i) title sprintf("N = %s", word(sizes, i))

set output "settling_density.png"
set ylabel "Density fluctuation, {/:Italic ⟨n_⊥^2⟩/N}"
set yrange [0:2]
set format y "%.1f"
set key top right
plot \
  1 with lines lw 2 dt 2 lc rgb GRAY title "independent positions", \
  for [i=1:3] file("density", i) using 1:(($2+$3)/2) with lines lw 2 lc rgb word(colors, i) title sprintf("N = %s", word(sizes, i))
