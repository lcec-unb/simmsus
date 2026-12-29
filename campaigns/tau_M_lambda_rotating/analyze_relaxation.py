#!/usr/bin/env python3
"""Relaxation of the structure from the autocorrelation of the nematic tensor.

Usage: ./analyze_relaxation.py <sweep folder> [--start 20] [--tmax 6]

Reads nematic_tensor.plt of every lambda_* folder (or phi_*, in a sweep in volume
fraction, or alpha_*, in a sweep in the Langevin parameter) and writes to
<sweep>/analysis, where <x> is the value of lambda, phi or alpha:

  correlation_<x>.dat        autocorrelation function and its fits
  relaxation.dat             relaxation times against x
  fits.dat                   parameters of the fits
  components_<x>.dat         autocorrelation of each type of fluctuation
  components.dat             their relaxation times and weights
  fits_components.dat        and their fits

Two autocorrelation functions are computed from the fluctuations of Q around its
mean:
  fixed frame     the tensor is that of the laboratory. The fluctuations turn
                  together with the field, so this function oscillates and
                  crosses zero even if the structure does not relax;
  rotating frame  the tensor is seen by an observer that turns with the field.
                  Only the relaxation remains.
The relaxation time is the integral of the function up to its first zero.
In the rotating frame the fluctuations are also separated into the five modes of
the nematic tensor (see the formulation, "Fluctuation modes of the nematic
tensor"): degree of order, degree of biaxiality, biaxial director, and director
in the plane of the field and out of it.
Error bars come from resampling the realizations, which are independent.
"""
import argparse
import glob
import os
import re

import numpy as np
from scipy.linalg import expm, null_space
from scipy.optimize import least_squares


def parameter(path, name):
    for line in open(path, errors="replace"):
        key, sep, value = line.partition(": ")
        if sep and key.strip(" .") == name:
            return value.split()[0]
    raise KeyError(name)


def read_tensor(path, nrea):
    data = np.loadtxt(path, skiprows=1)
    nt = len(data) // nrea
    data = data[: nt * nrea].reshape(nt, nrea, 8)
    q = np.empty((nt, nrea, 3, 3))
    for k, (a, b) in enumerate([(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]):
        q[:, :, a, b] = q[:, :, b, a] = data[:, :, 2 + k]
    return data[:, 0, 0], q


def frame(t, omega):
    """Axes that turn with the field h = (0, sin wt, cos wt)."""
    c, s = np.cos(omega * t), np.sin(omega * t)
    r = np.zeros((len(t), 3, 3))
    r[:, 0, 0] = 1
    r[:, 1, 1], r[:, 1, 2] = c, -s
    r[:, 2, 1], r[:, 2, 2] = s, c
    return r


def autocovariance(x, nlag):
    """Mean over time origins, for each realization. x: (time, rea, comp)."""
    nt = len(x)
    f = np.fft.rfft(x, 2 * nt, axis=0)
    c = np.fft.irfft((f * f.conj()).real, axis=0)[:nlag].sum(2)
    return c / (nt - np.arange(nlag))[:, None]


def integral_time(c, dt):
    """Integral up to the first zero, and whether a zero was found."""
    neg = np.nonzero(c <= 0)[0]
    n = neg[0] if len(neg) else len(c)
    tau = dt * (c[:n].sum() - 0.5 * c[0] - 0.5 * c[n - 1])
    if len(neg):
        tau += 0.5 * dt * c[n - 1] ** 2 / (c[n - 1] - c[n])
    return tau, len(neg) > 0


def multi(p, t):
    """Sum of exponentials of unit total amplitude. p: log rates, free weights."""
    n = (len(p) + 1) // 2
    w = np.append(p[n:], 1 - np.sum(p[n:]))
    return np.exp(-np.outer(t, np.exp(p[:n]))) @ w


def fit_multi(t, c, e, n):
    best = None
    for spread in (2.0, 4.0, 8.0):
        rates = np.log(2.0 * spread ** (np.arange(n) - (n - 1) / 2))
        p0 = np.append(rates, np.full(n - 1, 1 / n))
        s = least_squares(lambda p: (multi(p, t) - c) / e, p0,
                          bounds=(np.append(np.full(n, -6.0), np.zeros(n - 1)),
                                  np.append(np.full(n, 6.0), np.ones(n - 1))))
        if best is None or s.cost < best.cost:
            best = s
    p = best.x
    tau = np.exp(-p[:n])
    w = np.append(p[n:], 1 - np.sum(p[n:]))
    order = np.argsort(-tau)
    return p, tau[order], w[order]


def fit_stretched(t, c, e):
    f = lambda p: np.exp(-(t * np.exp(p[0])) ** p[1])
    s = least_squares(lambda p: (f(p) - c) / e, [0.5, 0.9], bounds=([-6, 0.2], [6, 2]))
    return f(s.x), np.exp(-s.x[0]), s.x[1]


def fit_oscillating(t, c, e):
    """Damped oscillation: exp(-t/T) (cos wt + b sin wt), with |b| <= 1."""
    f = lambda p, x: np.exp(-x / p[0]) * (np.cos(p[1] * x) + p[2] * np.sin(p[1] * x))
    best = None
    for tau in (0.3, 1.0):
        for om in (0.3, 1.0, 2.0):
            s = least_squares(lambda p: (f(p, t) - c) / e, [tau, om, 0.0],
                              bounds=([0.01, 0, -1], [50, 10, 1]))
            if best is None or s.cost < best.cost:
                best = s
    return f(best.x, t), best.x


def components(rot, mean):
    """Amplitudes of the five fluctuation modes, projections of dQ on an orthonormal
    basis built on the principal axes e1 = x (normal to the plane of the field),
    e2 = n x e1 and the director n of the mean tensor. The sum of their squares is
    dQ:dQ. Returns also the lag of the director behind the field, in degrees."""
    _, v = np.linalg.eigh(mean)
    n = v[:, 2] if v[2, 2] >= 0 else -v[:, 2]
    axes = np.array([[1, 0, 0], np.cross(n, [1, 0, 0]), n])
    p = np.einsum("ij,trjk,lk->tril", axes, rot, axes)
    lag = np.degrees(np.arctan2(-n[1], n[2]))
    return lag, {"degree_of_order": p[..., 2, 2] * 1.5 ** 0.5,
                 "degree_of_biaxiality": (p[..., 0, 0] - p[..., 1, 1]) / 2 ** 0.5,
                 "biaxial_director": p[..., 0, 1] * 2 ** 0.5,
                 "director_in_plane": p[..., 1, 2] * 2 ** 0.5,
                 "director_out_of_plane": p[..., 0, 2] * 2 ** 0.5}


def isolated_dipole(alpha, omega, t, dr=0.75, lmax=16):
    """Exact correlation function of a particle without interactions, in the
    rotating frame, from the Fokker-Planck equation in spherical harmonics.
    Returns the function, the relaxation modes (time, weight) and M along h."""
    lm = [(l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
    idx = {k: i for i, k in enumerate(lm)}
    n = len(lm)
    lz = np.diag([m for _, m in lm]).astype(complex)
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
    # angular velocity: dr*alpha*(d x h) with h = z, plus omega x (frame)
    op = -dr * l2 - 1j * (lx @ (dr * alpha * dy + omega * np.eye(n)) - ly @ (dr * alpha * dx))
    one = np.zeros(n); one[0] = 1
    ps = null_space(op, rcond=1e-10)[:, 0]
    ps = ps / ps[0]
    d = [dx, dy, dz]
    val, right = np.linalg.eig(op)
    left = np.linalg.inv(right)
    weight = np.zeros(n, complex)
    for i in range(3):
        for j in range(3):
            q = d[i] @ d[j]
            mean = one @ q @ ps
            weight += (one @ q @ right) * (left @ (q @ ps - mean * ps))
    keep = np.abs(weight) > 1e-4 * abs(weight.sum())
    val, weight = val[keep], weight[keep] / weight.sum()
    c = (np.exp(np.outer(t, val)) @ weight).real
    o = np.argsort(-val.real)
    return c, val[o], weight[o], (one @ dz @ ps).real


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
    summary, fits, comps, cfits = [], [], [], []

    paths = []
    for var in ("lambda", "phi", "alpha"):
        paths = paths or sorted(glob.glob(os.path.join(a.sweep, var + "_*", "nematic_tensor.plt")))
        if paths:
            break
    for path in paths:
        folder = os.path.dirname(path)
        if not os.path.exists(os.path.join(folder, "finished")):
            continue
        cfg = os.path.join(folder, "simconfig.dat")
        # value of the parameter of the sweep
        lam = float(parameter(cfg, {"lambda": "LAMBDA", "phi": "VOLUME FRACTION OF PARTICLES",
                                    "alpha": "ALPHA"}[var]))
        nrea = int(parameter(cfg, "NUMBER OF REALIZATIONS"))
        omega = float(parameter(cfg, "FREQUENCY 1 OF THE MAGNETIC FIELD"))
        t, q = read_tensor(path, nrea)
        q = q[t >= a.start]
        t = t[t >= a.start]
        dt = (t[-1] - t[0]) / (len(t) - 1)
        nlag = min(int(a.tmax / dt) + 1, len(t) // 2)
        lag = dt * np.arange(nlag)

        r = frame(t, omega)
        rot = np.einsum("tij,trjk,tlk->tril", r, q, r)
        half = len(t) // 2
        # the mean of the realizations changes little between the two halves of the
        # record if the suspension is stationary
        drift = np.linalg.norm(rot[:half].mean((0, 1)) - rot[half:].mean((0, 1)))
        # In the rotating frame the mean must not depend on the direction of the field.
        # Amplitude of the harmonics allowed (4) and not allowed (2) by a cubic box,
        # from an integer number of turns, and the noise of the same measurement:
        turns = int((t[-1] - t[0]) * omega / (2 * np.pi))
        m = t - t[0] < 2 * np.pi * turns / omega
        harm = []
        for k in (2, 4):
            z = np.einsum("t,trij->rij", np.exp(-1j * k * omega * t[m]), rot[m] - rot[m].mean((0, 1)))
            z *= 2 / m.sum()
            harm += [np.linalg.norm(z.mean(0)),
                     np.sqrt((np.abs(z - z.mean(0)) ** 2).sum((1, 2)).mean() / nrea)]
        mean = rot.mean((0, 1))
        rot -= mean
        fix = np.einsum("tji,trjk,tkl->tril", r, rot, r)
        cov = {"rotating": autocovariance(rot.reshape(len(t), nrea, 9), nlag),
               "fixed": autocovariance(fix.reshape(len(t), nrea, 9), nlag)}

        res, cols = {}, [lag]
        for name, cv in cov.items():
            c = cv.mean(1) / cv[0].mean()
            sample = []
            for _ in range(200):
                k = rng.integers(nrea, size=nrea)
                sample.append(cv[:, k].mean(1) / cv[0, k].mean())
            sample = np.array(sample)
            err = sample.std(0)
            tau, crossed = integral_time(c, dt)
            dtau = np.std([integral_time(s, dt)[0] for s in sample])
            res[name] = (c, err, tau, dtau, crossed)
            cols += [c, err]

        # Fits in the rotating frame, while the function is above the noise
        c, err = res["rotating"][:2]
        low = np.nonzero(c < np.maximum(3 * err, 0.02))[0]
        n = max(low[0] if len(low) else nlag, 20)
        sel = np.arange(1, n)
        e = np.maximum(err[sel], 5e-3)
        row = [lam]
        for k in (1, 2, 3):
            p, tau, w = fit_multi(lag[sel], c[sel], e, k)
            model = multi(p, lag)
            rms = np.sqrt(np.mean((model[sel] - c[sel]) ** 2))
            fits.append((lam, k, rms, np.max(np.abs(model[sel] - c[sel])),
                         np.max(np.abs(model[sel] - c[sel]) / e), tau, w))
            cols.append(model)
        f, ts, beta = fit_stretched(lag[sel], c[sel], e)
        rms = np.sqrt(np.mean((f - c[sel]) ** 2))
        fits.append((lam, 0, rms, np.max(np.abs(f - c[sel])),
                     np.max(np.abs(f - c[sel]) / e), [ts], [beta]))

        angle, parts = components(rot, mean)
        total = sum((x ** 2).mean() for x in parts.values())
        line, table = [lam, angle], [lag]
        for name, x in parts.items():
            cv = autocovariance(x[..., None], nlag)
            cc = cv.mean(1) / cv[0].mean()
            sample = []
            for _ in range(200):
                k = rng.integers(nrea, size=nrea)
                sample.append(cv[:, k].mean(1) / cv[0, k].mean())
            line += [integral_time(cc, dt)[0],
                     np.std([integral_time(y, dt)[0] for y in sample]), (x ** 2).mean() / total]
            err = np.std(sample, axis=0)
            table += [cc, err]
            n = (lag > 0) & (lag <= 3)
            e = np.maximum(err[n], 5e-3)
            (p1, t1, _), (p2, t2, w2) = (fit_multi(lag[n], cc[n], e, k) for k in (1, 2))
            osc, po = fit_oscillating(lag[n], cc[n], e)
            worst = [np.max(np.abs(y - cc[n])) for y in (multi(p1, lag[n]), multi(p2, lag[n]), osc)]
            cfits.append((lam, name, worst[0], *t1, worst[1], *t2, w2[0], worst[2], *po))
        comps.append(line)
        np.savetxt(os.path.join(out, f"components_{lam:.4f}.dat"), np.column_stack(table),
                   fmt="%.6e", header="t  " + "  ".join(f"{k} error" for k in parts))

        np.savetxt(os.path.join(out, f"correlation_{lam:.4f}.dat"), np.column_stack(cols),
                   fmt="%.6e", header="t  C_rotating  error  C_fixed  error  "
                   "fit_1exp  fit_2exp  fit_3exp")
        summary.append([lam, *res["rotating"][2:4], *res["fixed"][2:4], beta,
                        np.sum(mean * mean) ** 0.5, drift, *harm, res["rotating"][4]])
        print(f"{var} = {lam:.3f}   rotating frame {res['rotating'][2]:.3f} +- "
              f"{res['rotating'][3]:.3f}   fixed frame {res['fixed'][2]:.3f} +- "
              f"{res['fixed'][3]:.3f}   drift {drift:.4f}   "
              f"harmonic 2: {harm[0]:.4f} (noise {harm[1]:.4f})  4: {harm[2]:.4f} ({harm[3]:.4f})")

    summary.sort()
    np.savetxt(os.path.join(out, "relaxation.dat"), summary, fmt="%.5f",
               header=f"{var}  tau_rotating  error  tau_fixed  error  "
               "stretching_exponent  norm_of_mean_Q  drift  harmonic_2  noise  harmonic_4  noise  reaches_zero")
    comps.sort()
    np.savetxt(os.path.join(out, "components.dat"), comps, fmt="%.5f",
               header=f"{var}  angle_behind_the_field(degrees)  then time, error and weight of: "
               + ", ".join(parts))
    with open(os.path.join(out, "fits_components.dat"), "w") as g:
        g.write(f"# {var}  component | one exponential: max_deviation  time | two: max_deviation  "
                "time  time  weight_of_first | damped oscillation: max_deviation  time  "
                "frequency  sine_coefficient\n")
        for x in sorted(cfits):
            g.write(f"{x[0]:.4f}  {x[1]:<23s}" + "  ".join("%.4f" % v for v in x[2:]) + "\n")
    with open(os.path.join(out, "fits.dat"), "w") as g:
        g.write(f"# {var}  n_exponentials(0=stretched)  rms  max_deviation  "
                "max_deviation/error  times | weights (stretched: time | exponent)\n")
        for x in sorted(fits, key=lambda v: v[:2]):
            g.write("%.4f %d %.5f %.5f %.2f  " % x[:5]
                    + " ".join("%.4f" % v for v in x[5]) + " | "
                    + " ".join("%.4f" % v for v in x[6]) + "\n")

    # Reference without interactions: one for each alpha in a sweep in alpha
    lag = np.linspace(0, a.tmax, 1201)
    if var == "alpha":
        alphas, names = sorted(x[0] for x in summary), "isolated_dipole_%.4f.dat"
    else:
        alphas, names = [float(parameter(cfg, "ALPHA"))], "isolated_dipole.dat"
    for alpha in alphas:
        c, val, w, _ = isolated_dipole(alpha, omega, lag)
        name = names % alpha if "%" in names else names
        with open(os.path.join(out, name), "w") as g:
            g.write(f"# alpha {alpha:g}: relaxation time {np.trapz(c, lag):.5f}\n"
                    "# t  C_rotating\n")
            np.savetxt(g, np.column_stack([lag, c]), fmt="%.6e")


if __name__ == "__main__":
    main()
