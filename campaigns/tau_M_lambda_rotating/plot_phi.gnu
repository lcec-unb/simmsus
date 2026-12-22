# Structure relaxation time against the volume fraction at lambda = 3, with and
# without hydrodynamic interactions (compare_scenarios.sh)
load "../../validation/style.gnu"
files  = "results/relaxation_phi_B17_nohi.dat results/relaxation_phi_B17_hi.dat"
comps  = "results/components_phi_B17_nohi.dat results/components_phi_B17_hi.dat"
names  = "'without HI' 'with HI'"
colors = GRAY." ".BLUE
points = "7 9"
name(i) = word(names, i)

# Total relaxation time, rotating frame, and its ratio with and without HI.
# Open symbols: the autocorrelation does not reach zero, the time is a lower bound
set output "results/tau_phi.png"
set multiplot layout 2,1
set lmargin 12
set xrange [0:0.33]
set format x ""
unset xlabel
set ylabel "{/:Italic τ} ({/:Italic a}^2/{/:Italic D})"
set yrange [0:0.6]
set format y "%.1f"
set key bottom right
plot for [i=1:2] word(files, i) using 1:2 with lines lw 2 lc rgb word(colors, i) notitle, \
     for [i=1:2] word(files, i) using 1:($13 > 0 ? $2 : NaN):3 with yerrorbars pt (word(points, i)+0) ps 2 lw 2 lc rgb word(colors, i) title name(i), \
     for [i=1:2] word(files, i) using 1:($13 > 0 ? NaN : $2):3 with yerrorbars pt (word(points, i)-1) ps 2 lw 2 lc rgb word(colors, i) notitle
set format x "%.2f"
set xlabel "Volume fraction, {/:Italic φ}"
set ylabel "{/:Italic τ} with HI / without"
set yrange [0.8:1.4]
set format y "%.1f"
plot "< paste results/relaxation_phi_B17_hi.dat results/relaxation_phi_B17_nohi.dat | grep -v '^#'" \
       using 1:($2/$15):(($2/$15)*sqrt(($3/$2)**2 + ($16/$15)**2)) with yerrorbars pt 7 ps 2 lw 2 lc rgb BLUE notitle, \
     1 with lines lw 1 lc rgb GRAY notitle
unset multiplot

# Relaxation time of each type of fluctuation and angle behind the field
set terminal pngcairo enhanced size 1800,1100 font "DejaVu Sans,17" background "#ffffff"
set output "results/modes_phi.png"
set multiplot layout 2,3
set lmargin
titles = "'degree of order' 'degree of biaxiality' 'biaxial director' 'director, in the plane of the field' 'director, out of the plane'"
set xlabel "{/:Italic φ}"
set ylabel "{/:Italic τ} ({/:Italic a}^2/{/:Italic D})"
set key bottom left
set format y "%.2f"
do for [m=1:5] {
  set title word(titles, m)
  set yrange [0:*]
  c = 3 + 3*(m-1)
  plot for [i=1:2] word(comps, i) using 1:c:c+1 with yerrorlines pt (word(points, i)+0) ps 1.5 lw 2 lc rgb word(colors, i) title (m == 1 ? name(i) : "")
}
set title "angle of the director behind the field"
set ylabel "angle (degrees)"
set format y "%.0f"
set yrange [0:40]
plot for [i=1:2] word(comps, i) using 1:2 with linespoints pt (word(points, i)+0) ps 1.5 lw 2 lc rgb word(colors, i) notitle
unset multiplot
