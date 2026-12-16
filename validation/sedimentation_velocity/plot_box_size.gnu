# Effect of the number of particles in the periodic box, phi = 0.10
load "../style.gnu"
set output "box_size.png"

phi = 0.10
S0  = (1.0 - phi)**4/(1.0 + 2.0*phi)**2
brady_durlofsky = (1.0 - phi)**3/(1.0 + 2.0*phi)

set xlabel "Size of the box, ({/:Italic φ/N})^{1/3}"
set ylabel "Mean sedimentation velocity, {/:Italic U/U_s}"
set xrange [0:0.18]
set yrange [0.45:0.65]
set xtics 0.05
set format x "%.2f"
set format y "%.2f"
set key top right

plot \
  brady_durlofsky - 1.7601*S0*x with lines lw 3 lc rgb BLACK title "Brady and Durlofsky (1988) in a periodic box", \
  "results/box_size.dat" using (($1>0) ? (phi/$1)**(1.0/3.0) : NaN):2:3 with yerrorbars pt 7 ps 2 lw 2 lc rgb BLUE title "SIMMSUS", \
  "" using ((phi/$1)**(1.0/3.0)):2:(sprintf("N = %d",$1)) with labels left offset 0.8,0.9 tc rgb BLACK notitle
