# Complex susceptibility from magnetization_realizations.plt (t, realization,
# Mx, My, Mz). For each realization, Mz is projected over the last whole number
# of field periods after the transient t0:
#   chi' = (2/alpha) <Mz sin omega t>,   chi'' = -(2/alpha) <Mz cos omega t>
# Prints omega, chi', its standard error, chi'', its standard error, the number
# of periods and of realizations. The errors come from the spread among the
# realizations, which are independent.
# Usage: awk -v omega=1.5 -v alpha=1 -v t0=10 -f susceptibility.awk magnetization_realizations.plt
NR == 1 { next }
{ t[NR] = $1; r[NR] = $2; m[NR] = $5; if ($1 > tend) tend = $1 }
END {
  p = 2*3.14159265358979/omega
  c = int((tend - t0)/p + 1e-6); start = tend - c*p
  for (i in t) if (t[i] > start + 1e-9) {
    j = r[i]; s[j] += m[i]*sin(omega*t[i]); q[j] += m[i]*cos(omega*t[i]); n[j]++
  }
  for (j in n) {
    a = 2*s[j]/(alpha*n[j]); b = -2*q[j]/(alpha*n[j])
    sa += a; saa += a*a; sb += b; sbb += b*b; nr++
  }
  ma = sa/nr; mb = sb/nr
  ea = sqrt((saa - nr*ma*ma)/(nr - 1)/nr); eb = sqrt((sbb - nr*mb*mb)/(nr - 1)/nr)
  printf "%g %.5f %.5f %.5f %.5f %d %d\n", omega, ma, ea, mb, eb, c, nr
}
