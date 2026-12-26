#!/usr/bin/env python3
"""Figures and fit tables of the article draft on the structure time.

Reads the tables of the campaign copied to ../data and writes ../figures/*.pdf
and ../figures/fit_tables.tex. Run from any folder:

    python3 scripts/make_figures.py
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
FIG = os.path.join(HERE, "..", "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "axes.linewidth": 0.6, "lines.linewidth": 1.2,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})

GRAY, BLUE = "#5f5f5f", "#1f62c4"
SCEN = [("nohi", "without HI", GRAY, "o"), ("hi", "with HI", BLUE, "s")]
LAMBDA_FILES = {"nohi": "lambda_B16_nohi", "hi": "lambda_B17_hi"}
PHI_FILES = {"nohi": "phi_B17_nohi", "hi": "phi_B17_hi"}
MODES = ["degree of order", "degree of biaxiality", "biaxial director",
         "director in the plane", "director out of the plane"]
MODE_SYMB = [r"$\tau_1$", r"$\tau_2$", r"$\tau_3$", r"$\tau_4$", r"$\tau_5$"]
TAU_ISO = 0.19592          # isolated dipole, alpha = 5, omega = 1 (Fokker-Planck)
LAMS_SHOWN = ["1.0000", "3.2222", "5.0000"]
LAM_COLORS = ["#f59a3a", "#d1490a", "#7a2a05"]

tables = []                # LaTeX rows written to fit_tables.tex


def load(name):
    return np.loadtxt(os.path.join(DATA, name + ".dat"))


def fit(model, x, y, e, p0):
    """Weighted least squares. Returns parameters, errors and chi2 per degree."""
    p, c = curve_fit(model, x, y, p0=p0, sigma=e, absolute_sigma=e is not None,
                     maxfev=50000)
    r = (model(x, *p) - y) / (e if e is not None else 1)
    dof = max(len(x) - len(p), 1)
    return p, np.sqrt(np.diag(c)), np.sum(r ** 2) / dof


def fmt(v, e):
    """Value and error with the error rounded to two significant digits."""
    if not np.isfinite(e) or e <= 0:
        return f"{v:.3g}"
    d = max(0, 1 - int(np.floor(np.log10(e))))
    return f"{v:.{d}f} \\pm {e:.{d}f}"


def mark(ax, x, y, e, color, marker, closed, label=None, size=4.0):
    """Symbols with error bars; open symbols for lower bounds."""
    for c, face in ((closed, color), (~closed, "white")):
        if c.any():
            ax.errorbar(x[c], y[c], yerr=None if e is None else e[c], fmt=marker, ms=size,
                        mfc=face, mec=color, color=color, elinewidth=0.8, capsize=1.5,
                        mew=0.9, label=label if face == color else None, zorder=3)


def log_ticks(ax, lo, hi):
    """Major ticks at 1, 2, 3, 5 times powers of ten inside the range, no minor labels."""
    vals = [m * 10.0 ** k for k in range(-3, 2) for m in (1, 1.5, 2, 3, 5, 7)]
    vals = [v for v in vals if lo <= v <= hi]
    if len(vals) > 6:
        vals = [v for v in vals if round(v / 10 ** np.floor(np.log10(v)), 3) in (1, 2, 5)]
    ax.set_yticks(vals)
    ax.set_yticklabels([f"{v:g}" for v in vals])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def top_legend(fig, axs, ncol=2, y=1.0):
    h, l = axs.flat[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, y), ncol=ncol, frameon=False,
               handletextpad=0.3, columnspacing=1.5)


def panel_label(ax, s, loc="upper left"):
    x, ha = (0.04, "left") if "left" in loc else (0.96, "right")
    y, va = (0.95, "top") if "upper" in loc else (0.05, "bottom")
    ax.text(x, y, s, transform=ax.transAxes, ha=ha, va=va)


# --------------------------------------------------------------------------
# 1. Structure time against lambda
# --------------------------------------------------------------------------
def tau_lambda():
    model = lambda l, A, b: TAU_ISO + A * (np.exp(b * l) - 1)
    free = lambda l, t0, A, b: t0 + A * np.exp(b * l)
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    xx = np.linspace(0, 5.2, 300)
    ax.plot(0, TAU_ISO, "*", ms=8, color="black", zorder=4)
    for key, label, color, m in SCEN:
        d = load("relaxation_" + LAMBDA_FILES[key])
        x, y, e, z = d[:, 0], d[:, 1], d[:, 2], d[:, 12] > 0
        p, pe, chi = fit(model, x, y, e, (0.02, 0.8))
        q, qe, _ = fit(free, x, y, e, (0.2, 0.01, 1.0))
        ax.plot(xx, model(xx, *p), color=color, lw=1.2)
        mark(ax, x, y, e, color, m, z, label)
        tables.append(("tau", label, p, pe, chi, q, qe))
    ax.set_yscale("log")
    ax.set_xlim(-0.15, 5.2)
    ax.set_ylim(0.17, 2.1)
    ax.set_yticks([0.2, 0.3, 0.5, 1, 2])
    ax.set_yticklabels(["0.2", "0.3", "0.5", "1", "2"])
    ax.set_xlabel(r"Dipolar coupling, $\lambda$")
    ax.set_ylabel(r"Structure time, $\tau_{Q'}$ ($a^2/D$)")
    ax.legend(loc="upper left", frameon=False, handletextpad=0.3)
    fig.savefig(os.path.join(FIG, "tau_lambda.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
# 2. Relaxation time of each mode and lag angle against lambda
# --------------------------------------------------------------------------
def modes_lambda():
    model = lambda l, y0, A, b: y0 + A * np.exp(b * l)
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.3), sharex=True)
    xx = np.linspace(0.9, 5.1, 300)
    letters = "abcdef"
    for k in range(5):
        ax = axs.flat[k]
        lo, hi = np.inf, 0
        for key, label, color, m in SCEN:
            d = load("components_" + LAMBDA_FILES[key])
            z = load("relaxation_" + LAMBDA_FILES[key])[:, 12] > 0
            x, y, e = d[:, 0], d[:, 2 + 3 * k], d[:, 3 + 3 * k]
            p, pe, chi = fit(model, x, y, e, (0.1, 0.01, 1.0))
            ax.plot(xx, model(xx, *p), color=color, lw=1.1)
            mark(ax, x, y, e, color, m, z, label, size=3.5)
            lo, hi = min(lo, (y - e).min()), max(hi, (y + e).max())
            tables.append(("mode_lambda", f"{MODES[k]}, {label}", p, pe, chi))
        ax.set_yscale("log")
        ax.set_ylim(lo / 1.08, hi * 1.08)
        log_ticks(ax, lo / 1.08, hi * 1.08)
        ax.set_title(f"({letters[k]}) {MODES[k]}")
        if k % 3 == 0:
            ax.set_ylabel(r"$\tau_k$ ($a^2/D$)")
    # lag angle of the director behind the field
    ax = axs.flat[5]
    for key, label, color, m in SCEN:
        d = load("components_" + LAMBDA_FILES[key])
        z = load("relaxation_" + LAMBDA_FILES[key])[:, 12] > 0
        x, y = d[:, 0], d[:, 1]
        p, pe, chi = fit(model, x, y, None, (10, 3, 0.4))
        ax.plot(xx, model(xx, *p), color=color, lw=1.1)
        mark(ax, x, y, None, color, m, z, size=3.5)
        tables.append(("angle_lambda", label, p, pe, chi))
    ax.set_ylim(14, 51.5)
    ax.set_ylabel(r"$\delta$ (degrees)")
    ax.set_title("(f) lag angle of the director")
    for ax in axs[1]:
        ax.set_xlabel(r"Dipolar coupling, $\lambda$")
    ax.set_xlim(0.8, 5.2)
    fig.tight_layout(w_pad=0.6, h_pad=0.6)
    top_legend(fig, axs)
    fig.savefig(os.path.join(FIG, "modes_lambda.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
# 3. Relaxation time of each mode against the volume fraction (lambda = 3)
# --------------------------------------------------------------------------
def modes_phi():
    model = lambda f, A, b: A * np.exp(b * f)
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.1), sharex=True)
    xx = np.linspace(0.04, 0.31, 200)
    letters = "abcdef"
    for k in range(5):
        ax = axs.flat[k]
        lo, hi = np.inf, 0
        for key, label, color, m in SCEN:
            d = load("components_" + PHI_FILES[key])
            z = load("relaxation_" + PHI_FILES[key])[:, 12] > 0
            x, y, e = d[:, 0], d[:, 2 + 3 * k], d[:, 3 + 3 * k]
            p, pe, chi = fit(model, x, y, e, (y[0], -1.0))
            ax.plot(xx, model(xx, *p), color=color, lw=1.1)
            mark(ax, x, y, e, color, m, z, label, size=3.5)
            lo, hi = min(lo, (y - e).min()), max(hi, (y + e).max())
            tables.append(("mode_phi", f"{MODES[k]}, {label}", p, pe, chi))
        pad = 0.05 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_title(f"({letters[k]}) {MODES[k]}")
        if k % 3 == 0:
            ax.set_ylabel(r"$\tau_k$ ($a^2/D$)")
    # weights of the two director modes, whose sum grows with phi
    ax = axs.flat[5]
    for key, label, color, m in SCEN:
        d = load("components_" + PHI_FILES[key])
        x, y = d[:, 0], d[:, 13] + d[:, 16]
        p, pe, chi = fit(lambda f, a, b: a + b * f, x, y, None, (0.6, 0.5))
        ax.plot(xx, p[0] + p[1] * xx, color=color, lw=1.1)
        mark(ax, x, y, None, color, m, np.ones_like(x, bool), size=3.5)
        tables.append(("weight_phi", label, p, pe, chi))
    ax.set_ylim(0.65, 0.815)
    ax.set_ylabel(r"$w_4+w_5$")
    ax.set_title("(f) weight of the director modes")
    for ax in axs[1]:
        ax.set_xlabel(r"Volume fraction, $\phi$")
    ax.set_xlim(0.035, 0.315)
    fig.tight_layout(w_pad=0.6, h_pad=0.6)
    top_legend(fig, axs)
    fig.savefig(os.path.join(FIG, "modes_phi.pdf"))
    plt.close(fig)


def tau_phi():
    """Total time against phi, and the sum of the modes rebuilt from the fits."""
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    xx = np.linspace(0.04, 0.31, 200)
    for key, label, color, m in SCEN:
        d = load("relaxation_" + PHI_FILES[key])
        c = load("components_" + PHI_FILES[key])
        x, y, e, z = d[:, 0], d[:, 1], d[:, 2], d[:, 12] > 0
        total = np.zeros_like(xx)
        for k in range(5):
            pt, _, _ = fit(lambda f, A, b: A * np.exp(b * f), c[:, 0], c[:, 2 + 3 * k],
                           c[:, 3 + 3 * k], (0.3, -1.0))
            pw, _, _ = fit(lambda f, a, b: a + b * f, c[:, 0], c[:, 4 + 3 * k], None, (0.2, 0))
            total += pt[0] * np.exp(pt[1] * xx) * (pw[0] + pw[1] * xx)
        ax.plot(xx, total, color=color, lw=1.1)
        mark(ax, x, y, e, color, m, z, label)
    ax.set_xlim(0.035, 0.315)
    ax.set_ylim(0.3, 0.47)
    ax.set_xlabel(r"Volume fraction, $\phi$")
    ax.set_ylabel(r"Structure time, $\tau_{Q'}$ ($a^2/D$)")
    ax.legend(loc="lower left", frameon=False, handletextpad=0.3)
    fig.savefig(os.path.join(FIG, "tau_phi.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
# 4. Relaxation spectrum: one, two and three exponentials
# --------------------------------------------------------------------------
def multi(p, t):
    n = (len(p) + 1) // 2
    w = np.append(p[n:], 1 - np.sum(p[n:]))
    return np.exp(-np.outer(t, np.exp(p[:n]))) @ w


def fit_multi(t, c, e, n):
    """Sum of n exponentials of unit total amplitude (as analyze_relaxation.py)."""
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
    # errors of times and weights from the Jacobian
    try:
        cov = np.linalg.pinv(best.jac.T @ best.jac)
    except np.linalg.LinAlgError:
        cov = np.full((len(p), len(p)), np.nan)
    perr = np.sqrt(np.abs(np.diag(cov)))
    terr = tau * perr[:n]
    # error of the last weight, 1 minus the sum of the others
    werr = np.append(perr[n:], np.sqrt(abs(np.sum(cov[n:, n:])))) if n > 1 else np.zeros(1)
    order = np.argsort(-tau)
    chi = 2 * best.cost / max(len(t) - len(p), 1)
    return p, tau[order], terr[order], np.asarray(w)[order], np.asarray(werr)[order], chi


def window(c, err):
    low = np.nonzero(c < np.maximum(3 * err, 0.02))[0]
    n = max(low[0] if len(low) else len(c), 20)
    return np.arange(1, n)


def correlation(key, lam):
    d = np.loadtxt(os.path.join(DATA, "sweep_" + LAMBDA_FILES[key], f"correlation_{lam}.dat"))
    return d[:, 0], d[:, 1], d[:, 2]


def fit_plateau(t, c, e):
    """Two exponentials and a constant: c_s e^{-t/tau_s} + c_f e^{-t/tau_f} + c_inf,
    with c_s + c_f + c_inf = 1. The constant stands for the part of the structure
    that does not relax within the window (drift)."""
    def model(p, x):
        cinf, u = p[2], p[3]
        return (u * (1 - cinf) * np.exp(-x * np.exp(p[0]))
                + (1 - u) * (1 - cinf) * np.exp(-x * np.exp(p[1])) + cinf)
    best = None
    for r0, r1 in ((1.0, 5.0), (2.0, 10.0), (0.5, 3.0)):
        s_ = least_squares(lambda p: (model(p, t) - c) / e,
                           [np.log(r0), np.log(r1), 0.0, 0.6],
                           bounds=([-6, -6, 0, 0], [6, 6, 1, 1]))
        if best is None or s_.cost < best.cost:
            best = s_
    p = best.x
    ts, tf = np.exp(-p[0]), np.exp(-p[1])
    cs, cf, ci = p[3] * (1 - p[2]), (1 - p[3]) * (1 - p[2]), p[2]
    if ts < tf:
        ts, tf, cs, cf = tf, ts, cf, cs
    cov = np.linalg.pinv(best.jac.T @ best.jac)
    pe = np.sqrt(np.abs(np.diag(cov)))
    chi = 2 * best.cost / max(len(t) - 4, 1)
    return (lambda x: model(p, x)), (ts, tf, cs, cf, ci), (ts * pe[0], tf * pe[1]), chi


def spectrum():
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.2), sharey=True)
    for row, (key, label, color, m) in enumerate(SCEN):
        for col, lam in enumerate(LAMS_SHOWN):
            ax = axs[row, col]
            t, c, err = correlation(key, lam)
            sel = window(c, err)
            e = np.maximum(err[sel], 5e-3)
            tmax = t[sel[-1]] * 1.1
            show = (t <= tmax) & (c > 0)
            step = max(1, show.sum() // 30)
            idx = np.nonzero(show)[0][::step]
            ax.errorbar(t[idx], c[idx], yerr=err[idx], fmt=m, ms=3, mfc="white", mec=color,
                        color=color, elinewidth=0.7, mew=0.8, zorder=3)
            tt = np.linspace(0, tmax, 300)
            p, *_ = fit_multi(t[sel], c[sel], e, 1)
            ax.plot(tt, multi(p, tt), ls=(0, (4, 2)), color="black", lw=1.0, label="1 exponential")
            p, *_ = fit_multi(t[sel], c[sel], e, 2)
            ax.plot(tt, multi(p, tt), ls="-", color="black", lw=1.0, label="2 exponentials")
            f, *_ = fit_plateau(t[sel], c[sel], e)
            ax.plot(tt, f(tt), ls=(0, (1, 1.2)), color="#c03d00", lw=1.4,
                    label="2 exponentials and a constant")
            ax.set_yscale("log")
            ax.set_ylim(0.015, 1.05)
            ax.set_xlim(0, tmax)
            ax.set_title(f"{label}, $\\lambda = {float(lam):.3g}$")
            if col == 0:
                ax.set_ylabel(r"$C_{Q'}(t)$")
            if row == 1:
                ax.set_xlabel(r"Delay, $t$ ($a^2/D$)")
    fig.tight_layout(w_pad=0.5, h_pad=0.6)
    top_legend(fig, axs, ncol=3)
    fig.savefig(os.path.join(FIG, "spectrum_fits.pdf"))
    plt.close(fig)


def spectrum_times():
    """Times and weights of the fit with two exponentials and a constant."""
    lams = np.array([1.0, 1.4444, 1.8889, 2.3333, 2.7778, 3.2222, 3.6667, 4.1111, 4.5556, 5.0])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.6))
    iso = np.loadtxt(os.path.join(DATA, "sweep_lambda_B17_hi", "isolated_dipole.dat"))
    sel = (iso[:, 0] > 0) & (iso[:, 1] > 0.02)
    _, ti, _, wi, _, _ = fit_multi(iso[sel, 0], iso[sel, 1], np.full(sel.sum(), 5e-3), 2)
    a1.plot([0, 0], ti, "*", ms=8, color="black", label="isolated dipole")
    a2.plot(0, wi[0], "*", ms=8, color="black")
    rows = []
    xx = np.linspace(0, 5.1, 200)
    for key, label, color, m in SCEN:
        z = load("relaxation_" + LAMBDA_FILES[key])[:, 12] > 0
        out = []
        for lam in lams:
            t, c, err = correlation(key, f"{lam:.4f}")
            sel = window(c, err)
            e = np.maximum(err[sel], 5e-3)
            _, (ts, tf, cs, cf, ci), (es, ef), chi = fit_plateau(t[sel], c[sel], e)
            chis = [fit_multi(t[sel], c[sel], e, n)[-1] for n in (1, 2, 3)]
            out.append((ts, es, tf, ef, cs, ci))
            rows.append((label, lam, ts, tf, cs, ci, *chis, chi))
        out = np.array(out)
        mark(a1, lams, out[:, 0], out[:, 1], color, m, z, label, size=3.5)
        mark(a1, lams, out[:, 2], out[:, 3], color, m, z, None, size=3.5)
        mark(a2, lams, out[:, 4], None, color, m, z, None, size=3.5)
        mark(a2, lams, out[:, 5], None, color, "^", z, None, size=3.5)
        # exponential trends of the two times, as for the structure time
        for j, p0 in ((0, (0.2, 1.0)), (2, (0.2, -0.3))):
            p, _, _ = fit(lambda l, A, b: A * np.exp(b * l), lams, out[:, j],
                          np.maximum(out[:, j + 1], 2e-3), p0)
            a1.plot(xx, p[0] * np.exp(p[1] * xx), color=color, lw=1.0)
            tables.append(("spec_trend", f"{('slow', '', 'fast')[j]}, {label}", p, _, 0))
    a1.set_yscale("log")
    a1.set_ylim(0.03, 1.6)
    log_ticks(a1, 0.03, 1.6)
    a1.set_ylabel(r"$\tau_{\mathrm{slow}}$, $\tau_{\mathrm{fast}}$ ($a^2/D$)")
    a2.set_ylabel(r"Weights $c_{\mathrm{slow}}$, $c_\infty$")
    a2.set_ylim(-0.02, 1.0)
    for ax, s_ in ((a1, "(a)"), (a2, "(b)")):
        ax.set_xlabel(r"Dipolar coupling, $\lambda$")
        ax.set_xlim(-0.2, 5.2)
        panel_label(ax, s_, "upper left")
    fig.tight_layout(w_pad=1.5)
    h, l = a1.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False,
               handletextpad=0.3, columnspacing=1.5)
    fig.savefig(os.path.join(FIG, "spectrum_times.pdf"))
    plt.close(fig)
    return rows, ti, wi


# --------------------------------------------------------------------------
# 5. Autocorrelation of each mode
# --------------------------------------------------------------------------
def mode_correlations():
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.3), sharex=True, sharey=True)
    titles = [r"(a) whole tensor, $C_{Q'}$"] + [f"({'bcdef'[k]}) {MODES[k]}" for k in range(5)]
    iso = np.loadtxt(os.path.join(DATA, "sweep_lambda_B17_hi", "isolated_dipole.dat"))
    for j, ax in enumerate(axs.flat):
        for lam, lc in zip(LAMS_SHOWN, LAM_COLORS):
            for key, label, color, m in SCEN:
                ls = "-" if key == "hi" else (0, (3, 1.5))
                if j == 0:
                    t, c, err = correlation(key, lam)
                else:
                    d = np.loadtxt(os.path.join(DATA, "sweep_" + LAMBDA_FILES[key],
                                                f"components_{lam}.dat"))
                    t, c, err = d[:, 0], d[:, 2 * j - 1], d[:, 2 * j]
                ok = c > 2 * err
                stop = np.nonzero(~ok[1:])[0]
                n = stop[0] + 1 if len(stop) else len(c)
                ax.plot(t[:n], c[:n], ls=ls, color=lc, lw=1.1,
                        label=(f"$\\lambda = {float(lam):.3g}$" if key == "hi" else None))
                if key == "hi":
                    ax.fill_between(t[:n], c[:n] - err[:n], c[:n] + err[:n], color=lc,
                                    alpha=0.2, lw=0)
        if j == 0:
            ax.plot(iso[:, 0], iso[:, 1], color="black", lw=0.8, ls=":")
        ax.set_yscale("log")
        ax.set_ylim(0.02, 1.05)
        ax.set_xlim(0, 4)
        ax.set_title(titles[j])
    for ax in axs[1]:
        ax.set_xlabel(r"Delay, $t$ ($a^2/D$)")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$C_k(t)$")
    h, l = axs.flat[0].get_legend_handles_labels()
    from matplotlib.lines import Line2D
    h += [Line2D([], [], color="gray", ls="-"), Line2D([], [], color="gray", ls=(0, (3, 1.5))),
          Line2D([], [], color="black", ls=":", lw=0.8)]
    l += ["with HI", "without HI", "isolated dipole"]
    fig.tight_layout(w_pad=0.4, h_pad=0.6)
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=6, frameon=False,
               handlelength=2.2, columnspacing=1.2)
    fig.savefig(os.path.join(FIG, "mode_correlations.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
def write_tables(rows, ti, wi):
    out = []
    t = [r for r in tables if r[0] == "tau"]
    out.append(r"\begin{table}[ht]\centering\footnotesize")
    out.append(r"\caption{Fits of the structure time against $\lambda$, "
               r"$\tau_{Q'}=\tau_0+A\,(e^{b\lambda}-1)$ with $\tau_0=\tau_{\mathrm{iso}}=0.196$, "
               r"and with $\tau_0$ free.}\label{tab:fit_tau}")
    out.append(r"\begin{tabular}{@{}lccc|ccc@{}}\toprule")
    out.append(r" & $A$ & $b$ & $\chi^2/\nu$ & $\tau_0$ (free) & $A$ & $b$ \\\midrule")
    for _, label, p, pe, chi, q, qe in t:
        out.append(f"{label} & ${fmt(p[0], pe[0])}$ & ${fmt(p[1], pe[1])}$ & {chi:.2f} & "
                   f"${fmt(q[0], qe[0])}$ & $({fmt(q[1] * 100, qe[1] * 100)})\\times10^{{-2}}$ & "
                   f"${fmt(q[2], qe[2])}$ \\\\")
    out.append(r"\bottomrule\end{tabular}\end{table}")

    out.append(r"\begin{table}[ht]\centering\small")
    out.append(r"\caption{Fits of the time of each mode against $\lambda$, "
               r"$\tau_k=y_0+A\,e^{b\lambda}$, and of the lag angle (degrees, unweighted).}"
               r"\label{tab:fit_modes_lambda}")
    out.append(r"\begin{tabular}{@{}lcccc@{}}\toprule")
    out.append(r" & $y_0$ & $A$ & $b$ & $\chi^2/\nu$ \\\midrule")
    for kind, label, p, pe, chi in [r for r in tables if r[0] in ("mode_lambda", "angle_lambda")]:
        name = label if kind == "mode_lambda" else f"lag angle, {label}"
        chis = f"{chi:.2f}" if kind == "mode_lambda" else "--"
        out.append(f"{name} & ${fmt(p[0], pe[0])}$ & ${fmt(p[1], pe[1])}$ & "
                   f"${fmt(p[2], pe[2])}$ & {chis} \\\\")
    out.append(r"\bottomrule\end{tabular}\end{table}")

    out.append(r"\begin{table}[ht]\centering\small")
    out.append(r"\caption{Fits of the time of each mode against $\phi$ at $\lambda=3$, "
               r"$\tau_k=A\,e^{b\phi}$, and of the weight of the two director modes, "
               r"$w_4+w_5=a+b\phi$ (unweighted).}\label{tab:fit_modes_phi}")
    out.append(r"\begin{tabular}{@{}lccc@{}}\toprule")
    out.append(r" & $A$ (or $a$) & $b$ & $\chi^2/\nu$ \\\midrule")
    for kind, label, p, pe, chi in [r for r in tables if r[0] in ("mode_phi", "weight_phi")]:
        name = label if kind == "mode_phi" else f"$w_4+w_5$, {label}"
        chis = f"{chi:.2f}" if kind == "mode_phi" else "--"
        out.append(f"{name} & ${fmt(p[0], pe[0])}$ & ${fmt(p[1], pe[1])}$ & {chis} \\\\")
    out.append(r"\bottomrule\end{tabular}\end{table}")

    out.append(r"\begin{table}[ht]\centering\small")
    out.append(r"\caption{Fits of $C_{Q'}$ with two exponentials and a constant, "
               r"$c_{\mathrm{slow}}e^{-t/\tau_{\mathrm{slow}}}+c_{\mathrm{fast}}e^{-t/\tau_{\mathrm{fast}}}+c_\infty$, "
               r"and reduced $\chi^2$ of the fits with one, two and three exponentials ($\chi^2_p$) "
               r"and with two exponentials and a constant ($\chi^2_c$). "
               f"Isolated dipole (two exponentials): $\\tau_{{\\mathrm{{slow}}}}={ti[0]:.3f}$, "
               f"$\\tau_{{\\mathrm{{fast}}}}={ti[1]:.3f}$, $c_{{\\mathrm{{slow}}}}={wi[0]:.2f}$."
               r"}\label{tab:spectrum}")
    out.append(r"\begin{tabular}{@{}llcccccccc@{}}\toprule")
    out.append(r" & $\lambda$ & $\tau_{\mathrm{slow}}$ & $\tau_{\mathrm{fast}}$ & "
               r"$c_{\mathrm{slow}}$ & $c_\infty$ & $\chi^2_1/\nu$ & $\chi^2_2/\nu$ & $\chi^2_3/\nu$ & $\chi^2_c/\nu$ \\\midrule")
    for label, lam, ts, tf, cs, ci, c1, c2, c3, cc in rows:
        out.append(f"{label} & {lam:.2f} & ${ts:.3f}$ & ${tf:.3f}$ & ${cs:.2f}$ & ${ci:.2f}$ & "
                   f"{c1:.1f} & {c2:.2f} & {c3:.2f} & {cc:.2f} \\\\")
    out.append(r"\bottomrule\end{tabular}\end{table}")
    with open(os.path.join(FIG, "fit_tables.tex"), "w") as g:
        g.write("% written by scripts/make_figures.py\n" + "\n".join(out) + "\n")


if __name__ == "__main__":
    tau_lambda()
    modes_lambda()
    modes_phi()
    spectrum()
    rows, ti, wi = spectrum_times()
    mode_correlations()
    write_tables(rows, ti, wi)
    print("figures in", os.path.normpath(FIG))
