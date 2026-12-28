#!/usr/bin/env python3
"""Relaxation of the magnetization from the autocorrelation of its fluctuations.

Usage: ./analyze_magnetization.py <sweep folder> [--start 20] [--tmax 6]

The companion of analyze_relaxation.py for the magnetization: it reads
magnetization_realizations.plt (mean dipole of each realization) of every
lambda_*, phi_* or alpha_* folder of a sweep and writes to <sweep>/analysis:

  magnetization.dat          relaxation times against x (lambda, phi or alpha)
  magnetization_<x>.dat      autocorrelation functions
  magnetization_isolated_dipole.dat
                             the same for a particle without interactions

The magnetization is seen in the axes that turn with the field, as the nematic
tensor in analyze_relaxation.py, and its fluctuations around the mean are split
into three parts: along the mean magnetization (its size), across it in the plane
of the field (its lag) and normal to that plane. The relaxation time is the
integral of the normalized autocorrelation up to its first zero. Error bars come
from resampling the realizations.
"""
import argparse
import glob
import os

import numpy as np
from scipy.linalg import null_space

from analyze_relaxation import autocovariance, frame, integral_time, parameter


def read_magnetization(path, nrea):
    data = np.loadtxt(path, skiprows=1)
    nt = len(data) // nrea
    data = data[: nt * nrea].reshape(nt, nrea, 5)
    return data[:, 0, 0], data[:, :, 2:5]


def isolated_dipole(alpha, omega, t, dr=0.75, lmax=16):
    """Exact autocorrelation of the fluctuations of the dipole of a particle
    without interactions, in the rotating frame (Fokker-Planck equation in
    spherical harmonics, as in analyze_relaxation.isolated_dipole), and the mean
    dipole (along x, y, z of the rotating frame)."""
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
    op = -dr * l2 - 1j * (lx @ (dr * alpha * dy + omega * np.eye(n)) - ly @ (dr * alpha * dx))
    one = np.zeros(n); one[0] = 1
    ps = null_space(op, rcond=1e-10)[:, 0]
    ps = ps / ps[0]
    val, right = np.linalg.eig(op)
    left = np.linalg.inv(right)
    weight = np.zeros(n, complex)
    mean = []
    for d in (dx, dy, dz):
        m = one @ d @ ps
        mean.append(m.real)
        weight += (one @ d @ right) * (left @ (d @ ps - m * ps))
    c = (np.exp(np.outer(t, val)) @ weight).real / weight.sum().real
    return c, np.array(mean)


def resampled_times(cv, dt, rng, n=200):
    """Normalized autocorrelation, its error and the time with its error."""
    nrea = cv.shape[1]
    c = cv.mean(1) / cv[0].mean()
    sample = []
    for _ in range(n):
        k = rng.integers(nrea, size=nrea)
        sample.append(cv[:, k].mean(1) / cv[0, k].mean())
    sample = np.array(sample)
    tau, crossed = integral_time(c, dt)
    return c, sample.std(0), tau, np.std([integral_time(s, dt)[0] for s in sample]), crossed


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sweep")
    ap.add_argument("--start", type=float, default=20.0, help="end of the transient")
    ap.add_argument("--tmax", type=float, default=6.0, help="longest delay")
    a = ap.parse_args()
    out = os.path.join(a.sweep, "analysis")
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(1)
    keys = {"lambda": "LAMBDA", "phi": "VOLUME FRACTION OF PARTICLES", "alpha": "ALPHA"}
    paths = []
    for var in keys:
        paths = sorted(glob.glob(os.path.join(a.sweep, var + "_*", "magnetization_realizations.plt")))
        if paths:
            break
    rows = []
    for path in paths:
        folder = os.path.dirname(path)
        if not os.path.exists(os.path.join(folder, "finished")):
            continue
        cfg = os.path.join(folder, "simconfig.dat")
        x = float(parameter(cfg, keys[var]))
        nrea = int(parameter(cfg, "NUMBER OF REALIZATIONS"))
        omega = float(parameter(cfg, "FREQUENCY 1 OF THE MAGNETIC FIELD"))
        t, m = read_magnetization(path, nrea)
        m, t = m[t >= a.start], t[t >= a.start]
        dt = (t[-1] - t[0]) / (len(t) - 1)
        nlag = min(int(a.tmax / dt) + 1, len(t) // 2)
        lag = dt * np.arange(nlag)
        rot = np.einsum("tij,trj->tri", frame(t, omega), m)
        mean = rot.mean((0, 1))
        size = np.linalg.norm(mean)
        angle = np.degrees(np.arctan2(-mean[1], mean[2]))
        rot -= mean
        # axes of the mean magnetization: along it, across it in the plane of the
        # field, and normal to that plane (x)
        e_par = mean / size
        e_x = np.array([1.0, 0.0, 0.0])
        e_perp = np.cross(e_x, e_par)
        e_perp /= np.linalg.norm(e_perp)
        total = resampled_times(autocovariance(rot, nlag), dt, rng)
        line, cols = [x, total[2], total[3], size, angle], [lag, total[0], total[1]]
        var_total = (rot ** 2).sum(2).mean()
        for e in (e_par, e_perp, e_x):
            part = rot @ e
            res = resampled_times(autocovariance(part[..., None], nlag), dt, rng)
            line += [res[2], res[3], (part ** 2).mean() / var_total]
            cols += [res[0], res[1]]
        line.append(total[4])
        rows.append(line)
        np.savetxt(os.path.join(out, f"magnetization_{x:.4f}.dat"), np.column_stack(cols),
                   fmt="%.6e", header="t  C_M  error  then C and error of the parts: along the "
                   "mean magnetization, across it in the plane of the field, normal to the plane")
        print(f"{var} = {x:.3f}   tau_M {total[2]:.3f} +- {total[3]:.3f}   |M| {size:.3f}   "
              f"lag {angle:.1f} degrees")
    rows.sort()
    np.savetxt(os.path.join(out, "magnetization.dat"), rows, fmt="%.5f",
               header=f"{var}  tau_M  error  norm_of_mean_M  angle_behind_the_field(degrees)  then "
               "time, error and weight of the parts along the mean magnetization, across it in "
               "the plane of the field and normal to the plane  reaches_zero")
    alpha = float(parameter(cfg, "ALPHA"))
    lag = np.linspace(0, a.tmax, 1201)
    with open(os.path.join(out, "magnetization_isolated_dipole.dat"), "w") as g:
        if var == "alpha":
            g.write("# alpha  tau_M  norm_of_mean_M  angle_behind_the_field(degrees)\n")
            for x in sorted(r[0] for r in rows):
                c, mean = isolated_dipole(x, omega, lag)
                g.write(f"{x:.4f} {integral_time(c, lag[1])[0]:.5f} {np.linalg.norm(mean):.5f} "
                        f"{np.degrees(np.arctan2(-mean[1], mean[2])):.3f}\n")
        else:
            c, mean = isolated_dipole(alpha, omega, lag)
            g.write(f"# alpha {alpha:g}: tau_M {integral_time(c, lag[1])[0]:.5f}  |M| "
                    f"{np.linalg.norm(mean):.5f}  lag "
                    f"{np.degrees(np.arctan2(-mean[1], mean[2])):.3f} degrees\n# t  C_M\n")
            np.savetxt(g, np.column_stack([lag, c]), fmt="%.6e")


if __name__ == "__main__":
    main()
