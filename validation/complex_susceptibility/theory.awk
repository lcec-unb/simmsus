# Response of the mean dipole to the field alpha sin(omega t), from t = 0 with
# random orientations, projected over the window [t0, t0 + tw] as in the
# simulations:  chi' = (2/alpha) <mu sin omega t>,  chi'' = -(2/alpha) <mu cos omega t>.
#
#   model = "brown"   particles without interactions, exact: moments
#                     a_n = <P_n(cos theta)> of the Fokker-Planck equation (Brown 1963)
#                     (2 tau_B/(n(n+1))) da_n/dt + a_n = (kappa/(2n+1)) (a_{n-1} - a_{n+1})
#   model = "berkov"  effective-field equation of Berkov, Iskakova and Zubarev (2009),
#                     Eqs. (11) and (30), with chi_L = 8 lambda phi
#   model = "linear"  linear limit of "berkov": Debye relaxation with the static value
#                     and the relaxation time multiplied by 1 + chi_L/3
#
# Times in a^2/D, rotational diffusion D_r = 3/4, tau_B = 1/(2 D_r) = 2/3.
# Usage: awk -v model=berkov -v omega=1.5 -v alpha=1 -v chil=0.4 -v t0=10 -v tw=20 -f theory.awk
function coth(x) { return (exp(x) + exp(-x))/(exp(x) - exp(-x)) }
function lan(x)  { return (abs(x) < 0.05) ? x/3 - x^3/45 + 2*x^5/945 : coth(x) - 1/x }
function lan1(x) { return (abs(x) < 0.05) ? 1/3 - x^2/15 + 2*x^4/189 : 1/x^2 - (coth(x)^2 - 1) }
function lan2(x) { return (abs(x) < 0.05) ? -2*x/15 + 8*x^3/189 : -2/x^3 + 2*coth(x)*(coth(x)^2 - 1) }
function abs(x)  { return x < 0 ? -x : x }
function field(t) { return alpha*sin(omega*t) }
# right-hand sides: y[1..nv] -> f[1..nv]
function rhs(t, y, f,    n, k) {
  if (model == "brown") {
    y[0] = 1; y[nv + 1] = 0; k = field(t)
    for (n = 1; n <= nv; n++)
      f[n] = n*(n + 1)/(2*taub)*(-y[n] + k/(2*n + 1)*(y[n - 1] - y[n + 1]))
  } else {
    k = y[1]
    f[1] = -Dr*(2*(abs(k) < 1e-12 ? 1/3 : lan(k)/k))/jfun(k)*(k - field(t))
  }
}
function jfun(x) { return lan1(x) + chil*(lan1(x)^2 + lan(x)*lan2(x)) }
function mu(y) {
  if (model == "brown") return y[1]
  return lan(y[1]) + chil*lan(y[1])*lan1(y[1])
}
BEGIN {
  Dr = 0.75; taub = 1/(2*Dr)
  if (model == "linear") {
    g = 1 + chil/3; chis = g/3; tau = taub*g; x = omega*tau
    printf "%.6f %.6f\n", chis/(1 + x*x), chis*x/(1 + x*x); exit
  }
  nv = (model == "brown") ? 24 : 1
  for (n = 0; n <= nv + 1; n++) y[n] = 0
  period = 2*3.14159265358979/omega
  h = period/1000; if (h > 0.005) h = 0.005
  nsteps = int((t0 + tw)/h + 0.5); h = (t0 + tw)/nsteps
  t = 0; s1 = 0; s2 = 0; ns = 0
  for (i = 1; i <= nsteps; i++) {
    rhs(t, y, k1)
    for (n = 1; n <= nv; n++) z[n] = y[n] + 0.5*h*k1[n]
    rhs(t + 0.5*h, z, k2)
    for (n = 1; n <= nv; n++) z[n] = y[n] + 0.5*h*k2[n]
    rhs(t + 0.5*h, z, k3)
    for (n = 1; n <= nv; n++) z[n] = y[n] + h*k3[n]
    rhs(t + h, z, k4)
    for (n = 1; n <= nv; n++) y[n] += h/6*(k1[n] + 2*k2[n] + 2*k3[n] + k4[n])
    t += h
    if (t > t0 + 0.5*h) { m = mu(y); s1 += m*sin(omega*t); s2 += m*cos(omega*t); ns++ }
  }
  printf "%.6f %.6f\n", 2*s1/(alpha*ns), -2*s2/(alpha*ns)
}
