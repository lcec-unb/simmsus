# Equilibrium magnetization versus volume fraction (alpha = 1)
load "../style.gnu"
set output "magnetization.png"

alpha = 1.0
L(x)  = 1.0/tanh(x) - 1.0/x               # Langevin function
dL(x) = 1.0/x**2 - 1.0/sinh(x)**2         # its derivative
chi(lambda,phi) = 8.0*lambda*phi          # Langevin susceptibility

# Ivanov and Kuznetsova (2001), second-order modified mean-field model
ivanov(lambda,phi) = L(alpha + chi(lambda,phi)*L(alpha) \
                       + chi(lambda,phi)**2/16.0*L(alpha)*dL(alpha))

set xlabel "Volume fraction, {/:Italic φ}"
set ylabel "Equilibrium magnetization, {/:Italic M/M_s}"
set xrange [0:0.21]
set yrange [0.28:0.60]
set xtics 0.05
set ytics 0.05
set format y "%.2f"
set key top left Left reverse

plot \
  L(alpha)         with lines lw 3 dt 2 lc rgb GRAY   title "Langevin (no interactions)", \
  NaN              with lines lw 3 lc rgb BLACK       title "Ivanov and Kuznetsova (2001)", \
  NaN              with points pt 7 ps 2 lc rgb BLACK title "SIMMSUS", \
  ivanov(2.0,x) with lines lw 3 lc rgb ORANGE notitle, \
  ivanov(1.0,x) with lines lw 3 lc rgb BLUE   notitle, \
  ivanov(0.5,x) with lines lw 3 lc rgb AQUA   notitle, \
  "results/lambda_2.dat"   using 1:2:3 with yerrorbars pt 7 ps 2 lw 2 lc rgb ORANGE notitle, \
  "results/lambda_1.dat"   using 1:2:3 with yerrorbars pt 5 ps 2 lw 2 lc rgb BLUE   notitle, \
  "results/lambda_0.5.dat" using 1:2:3 with yerrorbars pt 9 ps 2 lw 2 lc rgb AQUA   notitle, \
  "+" using (0.143):(ivanov(2.0,0.143)+0.012):("λ = 2")   every ::0::0 with labels right tc rgb BLACK notitle, \
  "+" using (0.183):(ivanov(1.0,0.183)+0.012):("λ = 1")   every ::0::0 with labels right tc rgb BLACK notitle, \
  "+" using (0.183):(ivanov(0.5,0.183)+0.012):("λ = 0.5") every ::0::0 with labels right tc rgb BLACK notitle
