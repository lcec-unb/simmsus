#!/usr/bin/env python3
"""Reference without interactions against the Langevin parameter.

Writes ../data/isolated_dipole_alpha.dat: for a single dipole in the field that
rotates with omega = 1 (omega tau_B = 2/3), the structure time and the
magnetization time in the rotating frame, the norm of the mean nematic tensor,
the magnitude of the mean dipole and their lags behind the field, from the exact
Fokker-Planck solution of the analysis scripts of the campaign
(campaigns/tau_M_lambda_rotating). Run from any folder:

    python3 scripts/isolated_dipole_table.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "campaigns", "tau_M_lambda_rotating"))
import analyze_relaxation as ar        # noqa: E402
import analyze_magnetization as am     # noqa: E402

OMEGA = 1.0


def mean_tensor(alpha, omega=OMEGA, lmax=16):
    """Mean nematic tensor of the isolated dipole in the rotating frame."""
    # the stationary density, as in analyze_relaxation.isolated_dipole
    lm = [(l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
    idx = {k: i for i, k in enumerate(lm)}
    n = len(lm)
    lp = np.zeros((n, n), complex)
    dz = np.zeros((n, n), complex)
    for (l, m), i in idx.items():
        if m < l:
            lp[idx[l, m + 1], i] = np.sqrt(l * (l + 1) - m * (m + 1))
        if l < lmax:
            a = np.sqrt(((l + 1) ** 2 - m * m) / (4 * (l + 1) ** 2 - 1))
            dz[idx[l + 1, m], i] = dz[i, idx[l + 1, m]] = a
    lx, ly = (lp + lp.conj().T) / 2, (lp - lp.conj().T) / 2j
    dy, dx = 1j * (lx @ dz - dz @ lx), -1j * (ly @ dz - dz @ ly)
    l2 = np.diag([l * (l + 1) for l, _ in lm])
    dr = 0.75
    op = -dr * l2 - 1j * (lx @ (dr * alpha * dy + omega * np.eye(n)) - ly @ (dr * alpha * dx))
    one = np.zeros(n); one[0] = 1
    ps = ar.null_space(op, rcond=1e-10)[:, 0]
    ps = ps / ps[0]
    d = [dx, dy, dz]
    dd = np.array([[(one @ d[i] @ d[j] @ ps).real for j in range(3)] for i in range(3)])
    return 1.5 * dd - 0.5 * np.eye(3)


def main():
    lag = np.linspace(0, 6, 1201)
    rows = []
    for alpha in np.concatenate([np.linspace(0.25, 3, 12), np.linspace(3.5, 16, 26)]):
        cq = ar.isolated_dipole(alpha, OMEGA, lag)[0]
        cm, mean_m = am.isolated_dipole(alpha, OMEGA, lag)
        q = mean_tensor(alpha)
        val, vec = np.linalg.eigh(q)
        n = vec[:, -1] * np.sign(vec[2, -1])
        rows.append([alpha, np.trapz(cq, lag), np.linalg.norm(q),
                     np.degrees(np.arctan2(-n[1], n[2])),
                     ar.integral_time(cm, lag[1])[0], np.linalg.norm(mean_m),
                     np.degrees(np.arctan2(-mean_m[1], mean_m[2]))])
    out = os.path.join(HERE, "..", "data", "isolated_dipole_alpha.dat")
    np.savetxt(out, rows, fmt="%.5f",
               header="alpha  tau_Q  norm_of_mean_Q  lag_of_director(deg)  tau_M  "
                      "norm_of_mean_M  lag_of_M(deg)   (omega = 1, rotating frame)")
    print("written", os.path.normpath(out))


if __name__ == "__main__":
    main()
