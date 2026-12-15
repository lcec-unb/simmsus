#!/usr/bin/env python3
"""Generate literature_database.dat (equilibrium magnetization vs phi).

Normalization used by postprocess.sh: phi*M0/Md = phi*<cos theta>,
with Langevin parameter alpha and dipolar coupling
lambda = mu0 m^2 / (4 pi d^3 kT)  (the LAMBDA of simconfig.dat).

Models (Ivanov & Kuznetsova, Phys. Rev. E 64, 041405, 2001):
  Langevin : M/Ms = L(alpha)
  MMF1     : M/Ms = L(alpha_e), alpha_e = alpha + chi_L L(alpha)
  MMF2     : M/Ms = L(alpha_e),
             alpha_e = alpha + chi_L L(alpha) + (chi_L^2/16) L(alpha) L'(alpha)
with the Langevin susceptibility chi_L = 8 lambda phi.

Usage: ./literature_database.py [alpha] [lambda] > literature_database.dat
"""
import math
import sys


def langevin(x):
    return 1.0/math.tanh(x) - 1.0/x


def dlangevin(x):
    return 1.0/x**2 - 1.0/math.sinh(x)**2


def main():
    alpha = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    lam = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    phis = [i*0.001 for i in range(201)]
    L, dL = langevin(alpha), dlangevin(alpha)

    def mmf1(phi):
        chi = 8.0*lam*phi
        return langevin(alpha + chi*L)

    def mmf2(phi):
        chi = 8.0*lam*phi
        return langevin(alpha + chi*L + chi**2/16.0*L*dL)

    print('variables="f","Mo/Md","Erro"')
    print(f'# alpha = {alpha}, lambda = {lam} (mu0 m^2/(4 pi d^3 kT)), chi_L = 8 lambda phi')
    for title, model in (('Langevin', lambda p: L),
                         ('MMF1 (Ivanov-Kuznetsova)', mmf1),
                         ('MMF2 (Ivanov-Kuznetsova)', mmf2)):
        print()
        print(f'zone t="{title}"')
        for phi in phis:
            print(f'{phi:.10f}\t{phi*model(phi):.10f}\t0.0000000')


if __name__ == '__main__':
    main()
