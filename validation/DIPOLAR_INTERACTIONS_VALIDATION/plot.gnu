set terminal pngcairo enhanced size 1200,900 font "Times New Roman,28"
set output "magnetization_validation.png"

set xlabel "{/Symbol f}"
set ylabel "M_0/M_d"

set xrange [0.0:0.20]

set border linewidth 1.8
set tics out nomirror
set xtics 0.05
set ytics 0.02
set mxtics 5
set mytics 4

set format x "%.2g"
set format y "%.2g"

set key below center horizontal spacing 1.2 samplen 3

set style line 1 lc rgb "black" lw 2.0 dt 1
set style line 2 lc rgb "black" lw 2.0 dt 2
set style line 3 lc rgb "black" lw 2.0 dt 3
set style line 4 lc rgb "black" pt 6 ps 1.4 lw 1.6

langevin = "< awk 'BEGIN{z=0} /^ *zone/{z++; next} /^[[:space:]]*[+-]?[0-9]/{if(z==1) print $1, $2}' literature_database.dat"
ivanov2  = "< awk 'BEGIN{z=0} /^ *zone/{z++; next} /^[[:space:]]*[+-]?[0-9]/{if(z==2) print $1, $2}' literature_database.dat"
ivanov3  = "< awk 'BEGIN{z=0} /^ *zone/{z++; next} /^[[:space:]]*[+-]?[0-9]/{if(z==3) print $1, $2}' literature_database.dat"

plot \
  langevin using 1:2 with lines ls 1 title "Langevin", \
  ivanov2  using 1:2 with lines ls 2 title "Ivanov O({/Symbol f}^2)", \
  ivanov3  using 1:2 with lines ls 3 title "Ivanov O({/Symbol f}^3)", \
  "simmsus_magnetization.dat" using 1:2:3 with yerrorbars ls 4 title "SIMMSUS"
