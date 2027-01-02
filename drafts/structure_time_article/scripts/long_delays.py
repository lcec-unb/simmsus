#!/usr/bin/env python3
"""Meaning of the constant c_inf of the relaxation spectrum: the autocorrelation of
the nematic tensor in the rotating frame, and of its five modes, at delays up to 25,
four times longer than those used in the article.

Reads nematic_tensor.plt of the sweeps of campaigns/tau_M_lambda_rotating (not in
the repository) and writes ../data/long_delays.dat, with two checks:
  common   share of the fluctuations that is the same in all realizations at each
           time (a drift of the mean structure would be seen here); its value for
           independent realizations is 1/n_rea;
  frozen   share that remains in the average of each realization over the window.
The slow time is that of an exponential fitted to the function for 3 <= t <= 20,
with its 16-84% interval from resampling the realizations.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.join(HERE, "..", "..", "..", "campaigns", "tau_M_lambda_rotating")
sys.path.insert(0, CAMPAIGN)
from analyze_relaxation import autocovariance, components, frame, read_tensor  # noqa: E402

CASES = [("lambda_B16_nohi", "4.5556"), ("lambda_B17_hi", "4.5556"),
         ("lambda_B16_nohi", "5.0000"), ("lambda_B17_hi", "5.0000"),
         ("lambda_B17_nohi_N500", "5.0000"), ("lambda_B17_hi_N500", "5.0000")]
DELAYS = (2, 4, 6, 10, 15, 20, 25)
START = 20.0
MODES = ("order", "biaxiality", "biaxial_dir", "in_plane", "out_of_plane")


def slow_time(t, c):
    """Exponential a exp(-t/T) fitted to c for 3 <= t <= 20, by a scan in T."""
    m = (t >= 3) & (t <= 20)
    x, y = t[m][::20], c[m][::20]
    ts = np.geomspace(1, 300, 200)
    b = np.exp(-x[None] / ts[:, None])
    a = (b @ y) / (b ** 2).sum(1)
    return ts[np.argmin(((a[:, None] * b - y) ** 2).sum(1))]


def main():
    rng = np.random.default_rng(1)
    lines = ["# function, C at delays " + " ".join(map(str, DELAYS)) + " (standard errors)"]
    for sweep, lam in CASES:
        path = os.path.join(CAMPAIGN, "sweep_" + sweep, "lambda_" + lam, "nematic_tensor.plt")
        first = np.loadtxt(path, skiprows=1, usecols=0)
        nrea = int((first == first[0]).sum())
        t, q = read_tensor(path, nrea)
        r = frame(t, 1.0)
        rot = np.einsum("tij,trjk,tlk->tril", r, q, r)[t >= START]
        t = t[t >= START]
        dt = t[1] - t[0]
        n = int(DELAYS[-1] / dt) + 2
        x = rot - rot.mean((0, 1))
        var = (x ** 2).sum((2, 3)).mean()
        common = (x.mean(1) ** 2).sum((1, 2)).mean() / var
        frozen = (x.mean(0) ** 2).sum((1, 2)).mean() / var
        boot = rng.integers(0, nrea, (200, nrea))
        lag = np.arange(n) * dt
        at = [int(round(d / dt)) for d in DELAYS]
        lines.append(f"# {sweep} lambda {lam}: {nrea} realizations, "
                     f"common {common:.3f}, frozen {frozen:.3f}")
        _, modes = components(x, rot.mean((0, 1)))
        funcs = {"tensor": x.reshape(len(t), nrea, 9)}
        funcs.update((k, v[..., None]) for k, v in zip(MODES, modes.values()))
        for name, v in funcs.items():
            c = autocovariance(v, n)
            m = c.sum(1) / c[0].sum()
            bs = np.array([c[:, i].sum(1) / c[0, i].sum() for i in boot])
            e = bs.std(0)
            txt = f"{name:13s} " + " ".join(f"{m[i]:6.3f}({e[i]:.3f})" for i in at)
            if name == "tensor":
                ts = np.percentile([slow_time(lag, b) for b in bs], (16, 84))
                txt += f"  slow time {slow_time(lag, m):.1f} [{ts[0]:.1f}, {ts[1]:.1f}]"
            lines.append(txt)
    out = os.path.join(HERE, "..", "data", "long_delays.dat")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
