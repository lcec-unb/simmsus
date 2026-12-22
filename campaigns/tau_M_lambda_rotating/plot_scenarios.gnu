# Structure relaxation time against lambda in three scenarios (compare_scenarios.sh)
load "../../validation/style.gnu"
files  = "results/relaxation_lambda_B16_nohi.dat results/relaxation_lambda_B16_hi.dat results/relaxation_lambda_B17_hi.dat"
comps  = "results/components_lambda_B16_nohi.dat results/components_lambda_B16_hi.dat results/components_lambda_B17_hi.dat"
names  = "'without HI' 'HI, old noise (B16)' 'HI, consistent noise (B17)'"
colors = GRAY." ".ORANGE." ".BLUE
points = "7 5 9"
name(i) = word(names, i)

# Total relaxation time, rotating frame. Open symbols: the autocorrelation does
# not reach zero (the structure still drifts), the time is a lower bound
set output "results/tau_lambda_scenarios.png"
set xlabel "Dipolar coupling, {/:Italic λ}"
set ylabel "Structure relaxation time, {/:Italic τ} ({/:Italic a}^2/{/:Italic D})"
set xrange [0.8:5.2]
set yrange [0:2]
set format y "%.1f"
set key top left
plot for [i=1:3] word(files, i) using 1:($13 > 0 ? $2 : NaN):3 with yerrorlines pt (word(points, i)+0) ps 2 lw 2 lc rgb word(colors, i) title name(i), \
     for [i=1:3] word(files, i) using 1:($13 > 0 ? NaN : $2):3 with yerrorbars pt (word(points, i)-1) ps 2 lw 2 lc rgb word(colors, i) notitle

# Relaxation time of each type of fluctuation and angle behind the field
set terminal pngcairo enhanced size 1800,1100 font "DejaVu Sans,17" background "#ffffff"
set output "results/modes_lambda_scenarios.png"
set multiplot layout 2,3
titles = "'degree of order' 'degree of biaxiality' 'biaxial director' 'director, in the plane of the field' 'director, out of the plane'"
set xlabel "{/:Italic λ}"
set ylabel "{/:Italic τ} ({/:Italic a}^2/{/:Italic D})"
set key top left
set format y "%.2f"
do for [m=1:5] {
  set title word(titles, m)
  set autoscale y
  set yrange [0:*]
  c = 3 + 3*(m-1)
  plot for [i=1:3] word(comps, i) using 1:c:c+1 with yerrorlines pt (word(points, i)+0) ps 1.5 lw 2 lc rgb word(colors, i) title (m == 1 ? name(i) : "")
}
set title "angle of the director behind the field"
set ylabel "angle (degrees)"
set format y "%.0f"
set yrange [0:70]
plot for [i=1:3] word(comps, i) using 1:2 with linespoints pt (word(points, i)+0) ps 1.5 lw 2 lc rgb word(colors, i) notitle
unset multiplot
