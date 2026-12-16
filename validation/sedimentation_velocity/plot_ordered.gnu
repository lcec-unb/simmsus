# Sedimentation velocity of a simple cubic arrangement
load "../style.gnu"
set output "ordered_arrangement.png"

# Hasimoto (1959), as a function of x = phi**(1/3): complete expression and
# only the first terms (up to phi)
hasimoto(x)    = 1.0 - 1.7601*x + x**3 - 1.5593*x**6
first_terms(x) = 1.0 - 1.7601*x + x**3

set xlabel "{/:Italic φ}^{1/3}"
set ylabel "Sedimentation velocity, {/:Italic U/U_s}"
set xrange [0:0.62]
set yrange [0:1]
set xtics 0.1
set format x "%.1f"
set format y "%.1f"
set key top right

plot \
  (x < 0.585 ? hasimoto(x) : NaN)    with lines lw 3 lc rgb BLACK title "Hasimoto (1959)", \
  (x < 0.585 ? first_terms(x) : NaN) with lines lw 3 dt 2 lc rgb ORANGE title "Hasimoto, up to order {/:Italic φ}", \
  "results/ordered.dat" using ($1**(1.0/3.0)):2 with points pt 7 ps 2.2 lc rgb BLUE title "SIMMSUS, simple cubic"
