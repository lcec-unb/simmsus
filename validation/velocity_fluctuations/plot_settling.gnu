# Particles free to settle, phi = 0.05: autocorrelation of the velocities,
# variance and density fluctuations of the lowest horizontal mode
load "../style.gnu"
sizes  = "64 128 256"
colors = BLUE." ".ORANGE." ".AQUA
file(kind, i) = sprintf("results/%s_N_%s.dat", kind, word(sizes, i))

set output "settling_autocorrelation.png"
set xlabel "Delay, {/:Italic τ U_s/a}"
set ylabel "Autocorrelation of the velocity, {/:Italic R}"
set xrange [0:*]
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
set xrange [0:*]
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

# Vertical dispersion divided by the scaling phi^(1/2) (l/a)^(3/2), against the
# inverse size of the box, extrapolated to an infinite box and compared with the
# coefficient 0.19 of Cunha, Abade, Sousa and Hinch (2002)
phi = 0.05
scale(l) = sqrt(phi)*l**1.5
c0 = 0.2; c1 = -1.0
set fit quiet nolog errorvariables noerrorscaling
fit c0 + c1*x "results/settling.dat" using (1/$2):($7/scale($2)):($8/scale($2)) yerror via c0, c1
set print "results/settling_fit.dat"
print "# D_zz/(a U_s phi^(1/2) (l/a)^(3/2)) = c0 + c1 a/l, fitted to the three boxes"
print sprintf("c0 = %.4f +- %.4f", c0, c0_err)
print sprintf("c1 = %.4f +- %.4f", c1, c1_err)
set print
set output "settling_dispersion.png"
set xlabel "Inverse size of the box, {/:Italic a/l}"
set ylabel "{/:Italic D_{zz}} / ({/:Italic a U_s} φ^{1/2} ({/:Italic l/a})^{3/2})"
set xrange [0:0.065]
set yrange [0:0.3]
set format x "%.2f"
set format y "%.2f"
set key bottom left
plot \
  0.19 with lines lw 2 dt 2 lc rgb GRAY title "Cunha et al. (2002)", \
  c0 + c1*x with lines lw 2 lc rgb BLUE title "linear fit", \
  "results/settling.dat" using (1/$2):($7/scale($2)):($8/scale($2)) with yerrorbars pt 7 ps 2 lw 2 lc rgb BLUE title "SIMMSUS"
