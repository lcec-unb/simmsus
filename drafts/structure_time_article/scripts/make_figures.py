#!/usr/bin/env python3
"""Figures and fit tables of the article draft on the structure time.

Reads the tables of the campaign copied to ../data and writes the figures and tables
of the current version, ../v5/figures (those of the previous versions stay in
../figures, as they were). Run from any folder:

    python3 scripts/make_figures.py
    python3 scripts/make_figures.py --contact    # also the test of the contact stiffness
"""
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
FIG = os.path.join(HERE, "..", "v5", "figures")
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

tables = []                # fits written to tab_fits.tex and fit_numbers.txt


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
    """Filled symbols with error bars; a short upward arrow above the points that
    are lower bounds (closed is False there)."""
    x, y = np.asarray(x), np.asarray(y)
    ax.errorbar(x, y, yerr=e, fmt=marker, ms=size, mfc=color, mec=color, color=color,
                elinewidth=0.8, capsize=1.5, mew=0.9, label=label, zorder=3)
    top = y if e is None else y + np.asarray(e)
    for xi, yi in zip(x[~closed], top[~closed]):
        ax.annotate("", xy=(xi, yi), xycoords="data", xytext=(0, 9),
                    textcoords="offset points",
                    arrowprops=dict(arrowstyle="<|-", color=color, lw=0.8,
                                    mutation_scale=6, shrinkA=0, shrinkB=1.5), zorder=4)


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
    # weights of the two director modes and of the degree of order
    ax = axs.flat[5]
    for key, label, color, m in SCEN:
        d = load("components_" + LAMBDA_FILES[key])
        one = np.ones(len(d), bool)
        mark(ax, d[:, 0], d[:, 13] + d[:, 16], None, color, m, one, size=3.5)
        mark(ax, d[:, 0], d[:, 4], None, color, "^", one, size=3.5)
    ax.set_ylim(0, 1)
    ax.set_ylabel(r"Weights $w_4+w_5$, $w_1$")
    ax.set_title("(f) weights of the modes")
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
def rise_and_fall(f, a, b, c):
    """Fit against the volume fraction: tau = a f^b exp(-c f), a power-law rise
    followed by an exponential decay, with its maximum at f = b/c."""
    return a * f ** b * np.exp(-c * f)


def fit_phi(x, y, e):
    """Weighted fit, started from the linear fit of the logarithm."""
    m = np.column_stack([np.ones_like(x), np.log(x), -x])
    q = np.linalg.lstsq(m, np.log(y), rcond=None)[0]
    return fit(rise_and_fall, x, y, e, (np.exp(q[0]), q[1], q[2]))


def modes_phi():
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.1), sharex=True)
    xx = np.linspace(0.05, 0.30, 200)
    letters = "abcdef"
    for k in range(5):
        ax = axs.flat[k]
        lo, hi = np.inf, 0
        for key, label, color, m in SCEN:
            d = load("components_" + PHI_FILES[key])
            z = load("relaxation_" + PHI_FILES[key])[:, 12] > 0
            x, y, e = d[:, 0], d[:, 2 + 3 * k], d[:, 3 + 3 * k]
            p, pe, chi = fit_phi(x, y, e)
            ax.plot(xx, rise_and_fall(xx, *p), color=color, lw=1.1)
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
        q = np.polyfit(x, y, 2)
        ax.plot(xx, np.polyval(q, xx), color=color, lw=1.1)
        mark(ax, x, y, None, color, m, np.ones_like(x, bool), size=3.5)
        tables.append(("weight_phi", label, q[::-1], q, 0))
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
    """Structure time against phi, with the same form of fit as the modes."""
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    xx = np.linspace(0.05, 0.30, 200)
    for key, label, color, m in SCEN:
        d = load("relaxation_" + PHI_FILES[key])
        x, y, e, z = d[:, 0], d[:, 1], d[:, 2], d[:, 12] > 0
        p, pe, chi = fit_phi(x, y, e)
        ax.plot(xx, rise_and_fall(xx, *p), color=color, lw=1.2)
        mark(ax, x, y, e, color, m, z, label)
        tables.append(("tau_phi", label, p, pe, chi))
    ax.set_xlim(0.035, 0.315)
    ax.set_ylim(0.28, 0.50)
    ax.set_xlabel(r"Volume fraction, $\phi$")
    ax.set_ylabel(r"Structure time, $\tau_{Q'}$ ($a^2/D$)")
    ax.legend(loc="lower left", frameon=False, handletextpad=0.3)
    fig.savefig(os.path.join(FIG, "tau_phi.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
# 3b. Strength of the field (lambda = 3, phi = 0.15) and magnetization time
# --------------------------------------------------------------------------
ALPHA_FILES = {"nohi": "alpha_B17_nohi", "hi": "alpha_B17_hi"}
TAU_B = 2 / 3
TAU_M_ISO = 0.25823        # isolated dipole, alpha = 5, omega = 1: magnetization time


def isolated_alpha():
    """Isolated dipole against alpha (scripts/isolated_dipole_table.py): alpha, tau_Q,
    |Q|, lag of the director, tau_M, |M|, lag of M."""
    return load("isolated_dipole_alpha")


def alpha_table(kind, key):
    """Rows of a table of the sweep in alpha, with alpha = 5 taken from the case
    phi = 0.15 of the sweep in phi (same lambda, phi, seed)."""
    d = load(f"{kind}_" + ALPHA_FILES[key])
    five = load(f"{kind}_" + PHI_FILES[key])
    five = five[np.isclose(five[:, 0], 0.15)].copy()
    five[:, 0] = 5.0
    d = np.vstack([d, five])
    return d[np.argsort(d[:, 0])]


def alpha_axis(ax):
    ax.set_xscale("log")
    ax.set_xlim(0.85, 17.5)
    ax.set_xticks([1, 2, 3, 5, 7, 10, 15])
    ax.set_xticklabels(["1", "2", "3", "5", "7", "10", "15"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"Langevin parameter, $\alpha$")


def tau_alpha():
    """Structure time, order and lag against alpha, with the isolated dipole."""
    iso = isolated_alpha()
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.45))
    for key, label, color, m in SCEN:
        r = alpha_table("relaxation", key)
        c = alpha_table("components", key)
        x, z = r[:, 0], r[:, 12] > 0
        mark(axs[0], x, r[:, 1], r[:, 2], color, m, z, label, size=3.5)
        mark(axs[1], x, r[:, 6], None, color, m, np.ones_like(z), label, size=3.5)
        mark(axs[2], x, c[:, 1], None, color, m, np.ones_like(z), label, size=3.5)
    for ax, col in zip(axs, (1, 2, 3)):
        ax.plot(iso[:, 0], iso[:, col], color="black", lw=1.0, ls=(0, (4, 2)),
                label="isolated dipole", zorder=2)
        alpha_axis(ax)
    axs[0].set_yscale("log")
    axs[0].set_ylim(0.07, 0.9)
    log_ticks(axs[0], 0.07, 0.9)
    axs[0].set_ylabel(r"Structure time, $\tau_{Q'}$ ($a^2/D$)")
    axs[1].set_ylim(0, 1.25)
    axs[1].set_ylabel(r"Order, $|\bar{\mathbf{Q}}|$")
    axs[2].set_ylim(0, 70)
    axs[2].set_ylabel(r"Lag of the director, $\delta$ (degrees)")
    for ax, s_, loc in zip(axs, ("(a)", "(b)", "(c)"),
                           ("lower left", "upper left", "upper right")):
        panel_label(ax, s_, loc)
    fig.tight_layout(w_pad=1.0)
    top_legend(fig, axs, ncol=3)
    fig.savefig(os.path.join(FIG, "tau_alpha.pdf"))
    plt.close(fig)


def modes_alpha():
    """Relaxation time of each mode and weight of the director modes against alpha."""
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.1), sharex=True)
    letters = "abcdef"
    for k in range(5):
        ax = axs.flat[k]
        lo, hi = np.inf, 0
        for key, label, color, m in SCEN:
            d = alpha_table("components", key)
            z = alpha_table("relaxation", key)[:, 12] > 0
            x, y, e = d[:, 0], d[:, 2 + 3 * k], d[:, 3 + 3 * k]
            mark(ax, x, y, e, color, m, z, label, size=3.5)
            lo, hi = min(lo, (y - e).min()), max(hi, (y + e).max())
        ax.set_yscale("log")
        ax.set_ylim(lo / 1.15, hi * 1.15)
        log_ticks(ax, lo / 1.15, hi * 1.15)
        ax.set_title(f"({letters[k]}) {MODES[k]}")
        if k % 3 == 0:
            ax.set_ylabel(r"$\tau_k$ ($a^2/D$)")
    ax = axs.flat[5]
    for key, label, color, m in SCEN:
        d = alpha_table("components", key)
        mark(ax, d[:, 0], d[:, 13] + d[:, 16], None, color, m, np.ones(len(d), bool),
             size=3.5)
        mark(ax, d[:, 0], d[:, 4], None, color, "^", np.ones(len(d), bool), size=3.5)
    ax.set_ylim(0, 1)
    ax.set_ylabel(r"Weights $w_4+w_5$, $w_1$")
    ax.set_title("(f) weights of the modes")
    for ax in axs.flat:
        alpha_axis(ax)
    for ax in axs[0]:
        ax.set_xlabel("")
    fig.tight_layout(w_pad=0.6, h_pad=0.6)
    top_legend(fig, axs)
    fig.savefig(os.path.join(FIG, "modes_alpha.pdf"))
    plt.close(fig)


def magnetization():
    """Magnetization time against lambda, phi and alpha (top) and its ratio to the
    structure time (bottom), with the isolated dipole and the Brownian time."""
    iso = isolated_alpha()
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 4.3), sharex="col")
    sweeps = (("lambda", LAMBDA_FILES, r"Dipolar coupling, $\lambda$"),
              ("phi", PHI_FILES, r"Volume fraction, $\phi$"),
              ("alpha", ALPHA_FILES, None))
    for col, (var, files, xlabel) in enumerate(sweeps):
        top, bot = axs[0, col], axs[1, col]
        for key, label, color, m in SCEN:
            if var == "alpha":
                mg, rl = alpha_table("magnetization", key), alpha_table("relaxation", key)
            else:
                mg, rl = load("magnetization_" + files[key]), load("relaxation_" + files[key])
            x, z = mg[:, 0], mg[:, 14] > 0
            mark(top, x, mg[:, 1], mg[:, 2], color, m, z, label, size=3.5)
            ratio = mg[:, 1] / rl[:, 1]
            err = ratio * np.hypot(mg[:, 2] / mg[:, 1], rl[:, 2] / rl[:, 1])
            mark(bot, x, ratio, err, color, m, np.ones_like(z), None, size=3.5)
        if var == "alpha":
            top.plot(iso[:, 0], iso[:, 4], color="black", lw=1.0, ls=(0, (4, 2)),
                     label="isolated dipole")
            bot.plot(iso[:, 0], iso[:, 4] / iso[:, 1], color="black", lw=1.0, ls=(0, (4, 2)))
            for ax in (top, bot):
                alpha_axis(ax)
            top.set_xlabel("")
        else:
            for ax, v in ((top, TAU_M_ISO), (bot, TAU_M_ISO / TAU_ISO)):
                ax.axhline(v, color="black", lw=1.0, ls=(0, (4, 2)),
                           label="isolated dipole" if ax is top else None)
            bot.set_xlabel(xlabel)
        top.axhline(TAU_B, color="#c03d00", lw=0.9, ls=(0, (1, 1.2)),
                    label=r"Brownian time $\tau_B$")
        top.set_yscale("log")
        top.set_ylim(0.07, 2.6)
        log_ticks(top, 0.07, 2.6)
        bot.set_ylim(0.8, 2.6)
        bot.axhline(1, color="black", lw=0.5, ls=":")
        panel_label(top, f"({'abc'[col]})", "upper left")
        panel_label(bot, f"({'def'[col]})", "upper left" if col < 2 else "upper right")
    axs[0, 0].set_ylabel(r"Magnetization time, $\tau_M$ ($a^2/D$)")
    axs[1, 0].set_ylabel(r"$\tau_M/\tau_{Q'}$")
    axs[0, 0].set_xlim(0.8, 5.2)
    axs[0, 1].set_xlim(0.035, 0.315)
    fig.tight_layout(w_pad=0.8, h_pad=0.5)
    h, l = axs[0, 2].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, frameon=False,
               handletextpad=0.3, columnspacing=1.5)
    fig.savefig(os.path.join(FIG, "magnetization.pdf"))
    plt.close(fig)


def neighbours_alpha(key):
    sweep = "sweep_" + ALPHA_FILES[key]
    out = {}
    for f in sorted(os.listdir(os.path.join(PAIR, sweep))):
        out[float(f[6:-4])] = neighbours(*pair(sweep, f[:-4]), 0.15)
    out[5.0] = neighbours(*pair("sweep_" + PHI_FILES[key], "phi_0.1500"), 0.15)
    return np.array([out[a] for a in sorted(out)])


def table_alpha():
    """Times, order, lag and contacts against alpha, with the isolated dipole."""
    iso = isolated_alpha()
    r = {k: alpha_table("relaxation", k) for k in ("nohi", "hi")}
    c = {k: alpha_table("components", k) for k in ("nohi", "hi")}
    mg = {k: alpha_table("magnetization", k) for k in ("nohi", "hi")}
    nc = {k: neighbours_alpha(k) for k in ("nohi", "hi")}

    def val(v, e, low):
        return f"${v:.3f}({int(round(e * 1000))})" + ("^*" if low else "") + "$"

    out = [r"\begin{table*}[t]\centering\small",
           r"\caption{Effect of the strength of the field at $\lambda=3$, $\phi=0.15$: structure "
           r"time, magnetization time, norm of the mean nematic tensor, lag of the director and "
           r"average number of close neighbours, without and with hydrodynamic interactions (HI), and the same "
           r"quantities for an isolated dipole in the same field (iso). $N=128$, $50$ "
           r"realizations, $\omega\tau_B=2/3$. Numbers in parentheses: standard error in the "
           r"last digits. $^*$The autocorrelation does not reach zero, and the value is a lower "
           r"bound.}\label{tab:alpha}",
           r"\setlength{\tabcolsep}{3pt}",
           r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}c|ccc|ccc|ccc|ccc|cc@{}}"
           r"\toprule",
           r" & \multicolumn{3}{c|}{$\tau_{Q'}$} & \multicolumn{3}{c|}{$\tau_M$} & "
           r"\multicolumn{3}{c|}{$|\bar\bQ|$} & \multicolumn{3}{c|}{$\delta$ (degrees)} & "
           r"\multicolumn{2}{c}{$n_c$} \\",
           r"$\alpha$ & no HI & HI & iso & no HI & HI & iso & no HI & HI & iso & "
           r"no HI & HI & iso & no HI & HI \\\midrule"]
    for i, a in enumerate(r["hi"][:, 0]):
        j = np.argmin(abs(iso[:, 0] - a))
        cells = [f"{a:g}"]
        cells += [val(r[k][i, 1], r[k][i, 2], r[k][i, 12] == 0) for k in ("nohi", "hi")]
        cells.append(f"${iso[j, 1]:.3f}$")
        cells += [val(mg[k][i, 1], mg[k][i, 2], mg[k][i, 14] == 0) for k in ("nohi", "hi")]
        cells.append(f"${iso[j, 4]:.3f}$")
        cells += [f"${r[k][i, 6]:.2f}$" for k in ("nohi", "hi")] + [f"${iso[j, 2]:.2f}$"]
        cells += [f"${c[k][i, 1]:.1f}$" for k in ("nohi", "hi")] + [f"${iso[j, 3]:.1f}$"]
        cells += [f"${nc[k][i]:.2f}$" for k in ("nohi", "hi")]
        out.append(" & ".join(cells) + r" \\")
    out.append(r"\bottomrule\end{tabular*}\end{table*}")
    with open(os.path.join(FIG, "tab_alpha.tex"), "w") as g:
        g.write("% written by scripts/make_figures.py\n" + "\n".join(out) + "\n")


# Test of the contact: target overlap 0.2 (soft), 0.1 (reference) and 0.05 (stiff),
# without HI at phi = 0.15
CONTACT = [("contact_soft_B17_nohi", r"soft, $\epsilon_t=0.2$", "#a3a3a3", "v"),
           ("lambda_B16_nohi", r"reference, $\epsilon_t=0.1$", GRAY, "o"),
           ("contact_stiff_B17_nohi", r"stiff, $\epsilon_t=0.05$", "black", "s")]


def overlaps(sweep):
    """k_n, fraction of overlapping pairs and mean overlap of each lambda of a sweep."""
    out = {}
    with open(os.path.join(DATA, "contact_overlaps.dat")) as f:
        for line in f:
            w = line.split()
            if w and w[0] == "sweep_" + sweep:
                out[float(w[1])] = (float(w[2]), float(w[3]), float(w[4]))
    return out


def contact():
    """Structure time against lambda and against the coupling at the mean overlap."""
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for sweep, label, color, m in CONTACT:
        d, ov = load("relaxation_" + sweep), overlaps(sweep)
        x, y, e, z = d[:, 0], d[:, 1], d[:, 2], d[:, 12] > 0
        eff = np.array([l * (1 + 1.5 * ov[round(l, 4)][2]) for l in x])
        for ax, xs in zip(axs, (x, eff)):
            if sweep.startswith("lambda"):
                ax.plot(xs, y, color=color, lw=0.6, ls=(0, (3, 2)), zorder=1)
            mark(ax, xs, y, e, color, m, z, label, size=3.8)
    for ax, letter in zip(axs, "ab"):
        ax.set_yscale("log")
        ax.set_ylim(0.17, 5.0)
        ax.set_xlim(0.8, 6.0)
        ax.text(0.03, 0.95, f"({letter})", transform=ax.transAxes, va="top")
    log_ticks(axs[0], 0.17, 5.0)
    axs[0].set_xlabel(r"Dipolar coupling, $\lambda$")
    axs[1].set_xlabel(r"Coupling at the mean overlap, $\lambda(1+3\bar\epsilon/2)$")
    axs[0].set_ylabel(r"Structure time, $\tau_{Q'}$ ($a^2/D$)")
    axs[0].legend(loc="upper left", bbox_to_anchor=(0.06, 1.0), frameon=False,
                  handletextpad=0.3)
    fig.savefig(os.path.join(FIG, "contact.pdf"))
    plt.close(fig)


def table_contact():
    """Contact, mean structure and relaxation times at lambda = 3.22, 4.11 and 5 for the
    three stiffnesses of the contact."""
    lams = [3.2222, 4.1111, 5.0]
    cols = []
    for lam in lams:
        for sweep, *_ in CONTACT:
            r, c, mg = (load(k + "_" + sweep) for k in ("relaxation", "components",
                                                         "magnetization"))
            i = int(np.argmin(abs(r[:, 0] - lam)))
            g = pair("sweep_" + sweep, f"lambda_{lam:.4f}")
            cols.append((r[i], c[i], mg[i], overlaps(sweep)[lam], neighbours(*g, 0.15)))

    def val(v, e, low=False):
        txt = (f"{v:.3f}({int(round(e * 1000))})" if e < 0.0995
               else f"{v:.2f}({int(round(e * 100))})")
        return "$" + txt + ("^*" if low else "") + "$"

    rows = [(r"$k_n$", lambda r, c, m, o, n: f"${o[0]:.0f}$"),
            (r"$\bar\epsilon$", lambda r, c, m, o, n: f"${o[2]:.3f}$"),
            (r"$n_c$", lambda r, c, m, o, n: f"${n:.2f}$"),
            (r"$|\bar\bQ|$", lambda r, c, m, o, n: f"${r[6]:.3f}$"),
            (r"$\delta$ (deg.)", lambda r, c, m, o, n: f"${c[1]:.1f}$"),
            (r"$\tau_{Q'}$", lambda r, c, m, o, n: val(r[1], r[2], r[12] == 0))]
    for k, name in enumerate(["order", "biaxiality", "biax.\\ dir.", "in plane",
                              "out of plane"]):
        rows.append((rf"$\tau_{k + 1}$ {name}",
                     lambda r, c, m, o, n, k=k: val(c[2 + 3 * k], c[3 + 3 * k])))
    rows.append((r"$\tau_M$", lambda r, c, m, o, n: val(m[1], m[2], m[14] == 0)))

    out = [r"\begin{table*}[t]\centering\small",
           r"\caption{Effect of the stiffness of the contact at $\phi=0.15$ without "
           r"hydrodynamic interactions: soft, reference and stiff contacts, with target "
           r"overlaps $\epsilon_t=0.2$, $0.1$ and $0.05$. Stiffness $k_n$, mean depth "
           r"$\bar\epsilon$ of the overlaps (in radii), neighbours in contact, norm of the mean "
           r"nematic tensor, lag of the director, structure time, times of the five modes and "
           r"magnetization time. $N=128$, $50$ realizations, $\alpha=5$, $\omega\tau_B=2/3$. "
           r"Numbers in parentheses: standard error in the last digits. $^*$The "
           r"autocorrelation does not reach zero, and the value is a lower bound.}"
           r"\label{tab:contact}",
           r"\setlength{\tabcolsep}{3pt}",
           r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l|ccc|ccc|ccc@{}}\toprule",
           " & " + " & ".join(rf"\multicolumn{{3}}{{c{'|' if j < 2 else ''}}}"
                              rf"{{$\lambda={l:g}$}}" for j, l in enumerate(lams)) + r" \\",
           " & " + " & ".join(["soft & ref. & stiff"] * 3) + r" \\\midrule"]
    for name, f in rows:
        out.append(name + " & " + " & ".join(f(*col) for col in cols) + r" \\")
    out.append(r"\bottomrule\end{tabular*}\end{table*}")
    with open(os.path.join(FIG, "tab_contact.tex"), "w") as g:
        g.write("% written by scripts/make_figures.py\n" + "\n".join(out) + "\n")


DENSE_FILES = {0.15: "lambda_B17_hi", 0.30: "lambda_B17_hi_phi030"}
DENSE_LAMBDAS = [1.0, 1.8889, 2.3333, 3.0, 3.2222, 4.1111, 5.0]


def table_dense():
    """Structure and magnetization times against lambda at phi = 0.15 and 0.30 with
    HI, and their ratios to each other, to the isolated dipole and to tau_B."""
    phi_r, phi_m = load("relaxation_" + PHI_FILES["hi"]), load("magnetization_" + PHI_FILES["hi"])

    def val(v, e, low):
        txt = (f"{v:.3f}({int(round(e * 1000))})" if e < 0.0995
               else f"{v:.2f}({int(round(e * 100))})")
        return "$" + txt + ("^*" if low else "") + "$"

    def ratio(v, low):
        return f"${v:.2f}" + ("^*" if low else "") + "$"

    out = [r"\begin{table*}[t]\centering\small",
           r"\caption{Structure time and magnetization time against the dipolar coupling at "
           r"$\phi=0.15$ and $0.30$ with hydrodynamic interactions, their ratio, their ratios "
           r"to the times of an isolated dipole in the same field, $\tau_{\mathrm{iso}}=0.196$ "
           r"and $\tau_{M,\mathrm{iso}}=0.258$, and to the Brownian time $\tau_B=2/3$, with the "
           r"norm of the mean nematic tensor and the average number of close neighbours. $N=128$, $50$ "
           r"realizations, $\alpha=5$, $\omega\tau_B=2/3$. Numbers in parentheses: standard "
           r"error in the last digits. $^*$The autocorrelation does not reach zero, and the "
           r"value is a lower bound. $^\dagger$The cases $\phi=0.15$ and $0.30$ of the sweep "
           r"in $\phi$.}\label{tab:dense}",
           r"\setlength{\tabcolsep}{4pt}",
           r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}c|ccc|cccc|cc@{}}\toprule",
           r"$\lambda$ & $\tau_{Q'}$ & $\tau_M$ & $\tau_M/\tau_{Q'}$ & "
           r"$\tau_{Q'}/\tau_{\mathrm{iso}}$ & $\tau_M/\tau_{M,\mathrm{iso}}$ & "
           r"$\tau_{Q'}/\tau_B$ & $\tau_M/\tau_B$ & $|\bar\bQ|$ & $n_c$ \\\midrule"]
    for phi, files in DENSE_FILES.items():
        r, mg = load("relaxation_" + files), load("magnetization_" + files)
        out.append(rf"\multicolumn{{10}}{{@{{}}l}}{{$\phi={phi:.2f}$}} \\")
        for lam in DENSE_LAMBDAS:
            if lam == 3.0:
                i = int(np.argmin(abs(phi_r[:, 0] - phi)))
                rr, mm = phi_r[i], phi_m[i]
                g = pair("sweep_" + PHI_FILES["hi"], f"phi_{phi:.4f}")
                label = r"$3^\dagger$"
            else:
                i = int(np.argmin(abs(r[:, 0] - lam)))
                rr, mm = r[i], mg[i]
                g = pair("sweep_" + files, f"lambda_{lam:.4f}")
                label = f"${lam:g}$"
            lq, lm = rr[12] == 0, mm[14] == 0
            tq, tm = rr[1], mm[1]
            cells = [label, val(tq, rr[2], lq), val(tm, mm[2], lm), ratio(tm / tq, lq or lm),
                     ratio(tq / TAU_ISO, lq), ratio(tm / TAU_M_ISO, lm),
                     ratio(tq / TAU_B, lq), ratio(tm / TAU_B, lm),
                     f"${rr[6]:.2f}$", f"${neighbours(*g, phi):.2f}$"]
            out.append(" & ".join(cells) + r" \\")
        if phi != max(DENSE_FILES):
            out.append(r"\midrule")
    out.append(r"\bottomrule\end{tabular*}\end{table*}")
    with open(os.path.join(FIG, "tab_dense.tex"), "w") as g:
        g.write("% written by scripts/make_figures.py\n" + "\n".join(out) + "\n")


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
    es_, ef_ = np.exp(-p[0]) * pe[0], np.exp(-p[1]) * pe[1]
    # errors of the weights, propagated from those of (c_inf, u)
    u, ci0 = p[3], p[2]
    jw = np.array([[-u, 1 - ci0], [-(1 - u), -(1 - ci0)], [1.0, 0.0]])
    werr = np.sqrt(np.abs(np.diag(jw @ cov[2:4, 2:4] @ jw.T)))
    if np.exp(-p[0]) < np.exp(-p[1]):
        es_, ef_, werr = ef_, es_, werr[[1, 0, 2]]
    chi = 2 * best.cost / max(len(t) - 4, 1)
    return (lambda x: model(p, x)), (ts, tf, cs, cf, ci), (es_, ef_, *werr), chi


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
            _, (ts, tf, cs, cf, ci), (es, ef, ecs, ecf, eci), chi = fit_plateau(t[sel], c[sel], e)
            chis = [fit_multi(t[sel], c[sel], e, n)[-1] for n in (1, 2, 3)]
            out.append((ts, es, tf, ef, cs, ci))
            rows.append((label, lam, ts, es, tf, ef, cs, ecs, cf, ecf, ci, eci, *chis, chi))
        out = np.array(out)
        mark(a1, lams, out[:, 0], out[:, 1], color, m, np.ones_like(z), label, size=3.5)
        mark(a1, lams, out[:, 2], out[:, 3], color, m, np.ones_like(z), None, size=3.5)
        mark(a2, lams, out[:, 4], None, color, m, np.ones_like(z), None, size=3.5)
        mark(a2, lams, out[:, 5], None, color, "^", np.ones_like(z), None, size=3.5)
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
# 6. Pair structure: g(r) and neighbours in contact
# --------------------------------------------------------------------------
PAIR = os.path.join(DATA, "pair")
LAMS = ["1.0000", "1.4444", "1.8889", "2.3333", "2.7778", "3.2222", "3.6667", "4.1111",
        "4.5556", "5.0000"]
PHIS = ["0.0500", "0.1000", "0.1500", "0.2000", "0.2500", "0.3000"]
R_CONTACT = 2.2            # centre distance that counts as a contact (gap < 0.1 diameter)


def pair(sweep, case):
    g = np.loadtxt(os.path.join(PAIR, sweep, case + ".dat"), skiprows=1)
    return g[:, 0], g[:, 1]


def neighbours(r, g, phi, rc=R_CONTACT):
    """Mean number of neighbours with centre closer than rc: 4 pi rho int g r^2 dr,
    with rho = 3 phi / 4 pi the number density in units of a^-3."""
    dr = r[1] - r[0]
    m = r < rc
    return float(np.sum(3 * phi * g[m] * r[m] ** 2 * dr))


def structure():
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.45))
    sweeps = {"nohi": ("sweep_lambda_B16_nohi", "sweep_phi_B17_nohi"),
              "hi": ("sweep_lambda_B17_hi", "sweep_phi_B17_hi")}
    ax = axs[0]
    for lam, lc in zip(LAMS_SHOWN, LAM_COLORS):
        for key, label, color, m in SCEN:
            r, g = pair(sweeps[key][0], "lambda_" + lam)
            ax.plot(r, g, color=lc, lw=1.0, ls="-" if key == "hi" else (0, (3, 1.5)),
                    label=f"$\\lambda = {float(lam):.3g}$" if key == "hi" else None)
    ax.axhline(1, color="black", lw=0.5, ls=":")
    ax.set_xlim(1.6, 6.0)
    ax.set_ylim(0, 6.8)
    ax.set_xlabel(r"Distance between centres, $r/a$")
    ax.set_ylabel(r"$g(r)$")
    ax.legend(loc="center right", frameon=False, handlelength=1.8, bbox_to_anchor=(1.0, 0.62))
    panel_label(ax, "(a)", "upper right")
    rows = []
    for key, label, color, m in SCEN:
        z = [neighbours(*pair(sweeps[key][0], "lambda_" + l), 0.15) for l in LAMS]
        x = np.array([float(l) for l in LAMS])
        mark(axs[1], x, np.array(z), None, color, m, np.ones(len(x), bool), label, size=3.5)
        q = np.polyfit(x, z, 2)
        xx = np.linspace(0.8, 5.2, 100)
        axs[1].plot(xx, np.polyval(q, xx), color=color, lw=1.0)
        zf = [neighbours(*pair(sweeps[key][1], "phi_" + f), float(f)) for f in PHIS]
        xf = np.array([float(f) for f in PHIS])
        mark(axs[2], xf, np.array(zf), None, color, m, np.ones(len(xf), bool), label, size=3.5)
        q2 = np.polyfit(xf, zf, 1)
        axs[2].plot([0.03, 0.32], np.polyval(q2, [0.03, 0.32]), color=color, lw=1.0)
        rows.append((label, q, q2, z, zf))
    axs[1].set_xlim(0.8, 5.2)
    axs[1].set_ylim(0.6, 2.4)
    axs[1].set_xlabel(r"Dipolar coupling, $\lambda$")
    axs[1].set_ylabel(r"Close neighbours, $n_c$")
    panel_label(axs[1], "(b)", "upper left")
    axs[1].legend(loc="lower right", frameon=False, handletextpad=0.3)
    axs[2].set_xlim(0.03, 0.32)
    axs[2].set_ylim(0.5, 2.7)
    axs[2].set_xlabel(r"Volume fraction, $\phi$")
    axs[2].set_ylabel(r"$n_c$")
    panel_label(axs[2], "(c)", "upper left")
    fig.tight_layout(w_pad=1.0)
    fig.savefig(os.path.join(FIG, "structure.pdf"))
    plt.close(fig)
    with open(os.path.join(FIG, "structure_numbers.txt"), "w") as f:
        for label, q, q2, z, zf in rows:
            f.write(f"{label}: n_c(lambda) = {q[2]:.3f} + {q[1]:.3f} lambda + {q[0]:.4f} lambda^2; values "
                    + " ".join(f"{v:.2f}" for v in z) + "\n")
            f.write(f"{label}: n_c(phi) = {q2[1]:.3f} + {q2[0]:.3f} phi; values "
                    + " ".join(f"{v:.2f}" for v in zf) + "\n")


def order():
    """Norm of the mean nematic tensor and lag of the director against lambda and phi."""
    iso = isolated_alpha()
    iso = iso[np.argmin(abs(iso[:, 0] - 5.0))]
    fig, axs = plt.subplots(1, 4, figsize=(7.0, 2.1))
    for j, files in enumerate((LAMBDA_FILES, PHI_FILES)):
        for key, label, color, m in SCEN:
            r, c = load("relaxation_" + files[key]), load("components_" + files[key])
            one = np.ones(len(r), bool)
            mark(axs[2 * j], r[:, 0], r[:, 6], None, color, m, one, label, size=3.5)
            mark(axs[2 * j + 1], c[:, 0], c[:, 1], None, color, m, one, None, size=3.5)
        for ax, v in ((axs[2 * j], iso[2]), (axs[2 * j + 1], iso[3])):
            ax.axhline(v, color="black", lw=1.0, ls=(0, (4, 2)), zorder=1,
                       label="isolated dipole")
            ax.set_xlabel((r"$\lambda$", r"$\phi$")[j])
            ax.set_xlim(((0.8, 5.2), (0.035, 0.315))[j])
    for ax in axs[::2]:
        ax.set_ylim(0.50, 0.85)
        ax.set_ylabel(r"Order, $|\bar{\mathbf{Q}}|$")
    for ax in axs[1::2]:
        ax.set_ylim(10, 54)
        ax.set_ylabel(r"Lag, $\delta$ (degrees)")
    for ax, letter in zip(axs, "abcd"):
        panel_label(ax, f"({letter})", "upper left")
    fig.tight_layout(w_pad=0.6)
    top_legend(fig, axs, ncol=3, y=0.98)
    fig.savefig(os.path.join(FIG, "order.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
# 7. Diffusion of a pair of spheres with the RPY mobility
# --------------------------------------------------------------------------
def rpy_pair(r):
    """Pair mobility along and across the line of centres (units of the self mobility)."""
    r = np.asarray(r, float)
    par = np.where(r >= 2, 3 / (2 * r) - 1 / r ** 3, 1 - 3 * r / 16)
    per = np.where(r >= 2, 3 / (4 * r) + 1 / (2 * r ** 3), 1 - 9 * r / 32)
    return par, per


def pair_diffusion():
    r = np.linspace(0.02, 8, 800)
    par, per = rpy_pair(r)
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    ax.axvspan(0, 2, color="#eeeeee", lw=0)
    ax.text(1.0, 2.75, "overlap", ha="center", va="center", fontsize=8, color="#555555")
    ax.axhline(2, color="black", lw=0.8, ls=(0, (4, 2)))
    ax.text(7.9, 2.07, "independent noise", ha="right", va="bottom", fontsize=8)
    ax.plot(r, 2 * (1 - par), color=BLUE, lw=1.3, label="relative, along the line of centres")
    ax.plot(r, 2 * (1 - per), color=BLUE, lw=1.3, ls=(0, (1, 1)),
            label="relative, across the line of centres")
    ax.plot(r, 2 * (1 + par), color="#c03d00", lw=1.3, label="collective, along the line")
    ax.set_xlim(0, 8)
    ax.set_ylim(0, 4.1)
    ax.set_xlabel(r"Distance between centres, $r/a$")
    ax.set_ylabel(r"Pair diffusivity ($D$)")
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.55, 0.97),
               ncol=1, frameon=False, fontsize=7.5, handlelength=2.2)
    fig.savefig(os.path.join(FIG, "pair_diffusion.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
# 8. Validation: equilibrium magnetization and complex susceptibility
# --------------------------------------------------------------------------
def langevin(x):
    return 1 / np.tanh(x) - 1 / x


def validation():
    V = os.path.join(DATA, "validation")
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4))
    ax = axs[0]
    alpha = 1.0
    L, Lp = langevin(alpha), 1 / alpha ** 2 - 1 / np.sinh(alpha) ** 2
    ff = np.linspace(0, 0.21, 100)
    for lam, color, m in ((0.5, "#7fb3e6", "^"), (1, BLUE, "s"), (2, "#0b2f6b", "o")):
        d = np.loadtxt(os.path.join(V, f"lambda_{lam:g}.dat"))
        chi = 8 * lam * ff
        ax.plot(ff, langevin(alpha + chi * L + chi ** 2 / 16 * L * Lp), color=color, lw=1.0)
        mark(ax, d[:, 0], d[:, 1], d[:, 2], color, m, np.ones(len(d), bool),
             f"$\\lambda = {lam:g}$", size=3.5)
    ax.axhline(L, color="black", lw=0.6, ls=":")
    ax.set_xlim(0, 0.21)
    ax.set_ylim(0.3, 0.56)
    ax.set_xlabel(r"Volume fraction, $\phi$")
    ax.set_ylabel(r"$M/M_s$")
    ax.legend(loc="upper left", frameon=False, handletextpad=0.3, fontsize=7,
              bbox_to_anchor=(0.0, 0.92))
    panel_label(ax, "(a)", "upper left")
    th = np.loadtxt(os.path.join(V, "theory.dat"))
    groups = (("debye", "$\\lambda=0$", GRAY, "o", 2, 3),
              ("dipolar", "$\\lambda=1$", BLUE, "s", 6, 7),
              ("dipolar_hi", "$\\lambda=1$, HI", "#c03d00", "D", 6, 7))
    for j, (col, ylab, ylim) in enumerate(((2, r"$\chi'$", (0, 0.35)),
                                           (4, r"$\chi''$", (0, 0.2)))):
        ax = axs[1 + j]
        ax.plot(th[:, 1], th[:, 2 + 2 * 0 + j], color=GRAY, lw=1.0)
        ax.plot(th[:, 1], th[:, 6 + j], color=BLUE, lw=1.0)
        for name, label, color, m, _, _ in groups:
            d = np.loadtxt(os.path.join(V, f"susceptibility_{name}.dat"))
            mark(ax, d[:, 1], d[:, col], d[:, col + 1], color, m, np.ones(len(d), bool),
                 label, size=3.2)
        ax.set_xscale("log")
        ax.set_xlim(0.25, 20)
        ax.set_ylim(*ylim)
        ax.set_xticks([0.3, 1, 3, 10])
        ax.set_xticklabels(["0.3", "1", "3", "10"])
        ax.set_xlabel(r"$\omega\tau_B$")
        ax.set_ylabel(ylab)
        panel_label(ax, "(bc)"[0] + "bc"[j] + ")" if False else f"({'bc'[j]})", "upper right")
    axs[1].legend(loc="lower left", frameon=False, handletextpad=0.3, fontsize=7)
    fig.tight_layout(w_pad=0.8)
    fig.savefig(os.path.join(FIG, "validation.pdf"))
    plt.close(fig)


# --------------------------------------------------------------------------
def write_tables(rows, ti, wi):
    """Compact tables: the spectrum and the parameters of the fits of the modes,
    without errors, which are in fit_numbers.txt."""
    by = {(label, f"{lam:.2f}"): v for label, lam, *v in rows}
    lams = sorted({f"{r[1]:.2f}" for r in rows}, key=float)
    out = [r"\begin{table*}[t]\centering\small",
           r"\caption{Relaxation spectrum of the structure at $\phi=0.15$: times and shares of "
           r"the slow process, time of the fast one and constant, from the fit of $C_{Q'}$ with two "
           r"exponentials and a constant, Eq.~\eqref{eq:plateau} (the share of the fast process "
           r"is $c_{\mathrm{fast}}=1-c_{\mathrm{slow}}-c_\infty$), and reduced chi-square, "
           r"Eq.~\eqref{eq:chi2}, of this fit, $\chi^2_c$, and of those with one and two "
           r"exponentials, $\chi^2_1$ and $\chi^2_2$. $N=128$, $50$ realizations, $\alpha=5$, "
           r"$\omega\tau_B=2/3$. "
           f"Isolated dipole, two exponentials: $\\tau_{{\\mathrm{{slow}}}}={ti[0]:.3f}$, "
           f"$\\tau_{{\\mathrm{{fast}}}}={ti[1]:.3f}$, $c_{{\\mathrm{{slow}}}}={wi[0]:.2f}$."
           r"}\label{tab:spectrum}",
           r"\setlength{\tabcolsep}{3pt}",
           r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}c|cccc|ccc|cccc|ccc@{}}\toprule",
           r" & \multicolumn{7}{c|}{without hydrodynamic interactions} & "
           r"\multicolumn{7}{c}{with hydrodynamic interactions} \\",
           r"$\lambda$" + 2 * (r" & $\tau_{\mathrm{slow}}$ & $\tau_{\mathrm{fast}}$ & "
           r"$c_{\mathrm{slow}}$ & $c_\infty$ & $\chi^2_1$ & $\chi^2_2$ & $\chi^2_c$")
           + r" \\\midrule"]
    for lam in lams:
        cells = [lam]
        for _, label, *_ in SCEN:
            ts, es, tf, ef, cs, ecs, cf, ecf, ci, eci, c1, c2, c3, cc = by[(label, lam)]
            cells += [f"{ts:.2f}", f"{tf:.2f}", f"{cs:.2f}", f"{ci:.2f}",
                      f"{c1:.0f}", f"{c2:.1f}", f"{cc:.1f}"]
        out.append(" & ".join(cells) + r" \\")
    out.append(r"\bottomrule\end{tabular*}\end{table*}")
    files = {"tab_spectrum": out}

    def pick(kind, name):
        return [next(t for t in tables if t[0] == kind and t[1] == f"{name}{label}")
                for _, label, *_ in SCEN]

    def cells(fits):
        return " & ".join(" & ".join(["$0$" if abs(v) < 1e-4 else f"${v:.2g}$" if abs(v) < 0.095
                                      else f"${v:.2f}$"
                                      for v in p] + [f"{chi:.1f}"])
                          for _, _, p, _, chi in fits)

    out = [r"\begin{table*}[t]\centering\small",
           r"\caption{Parameters of the fits of Figs.~\ref{fig:modes_lambda}, \ref{fig:tau_phi} "
           r"and \ref{fig:modes_phi}, weighted by the errors of the points, and their reduced "
           r"chi-square, Eq.~\eqref{eq:chi2}.}\label{tab:fits}",
           r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l|cccc|cccc@{}}\toprule",
           r" & \multicolumn{4}{c|}{without hydrodynamic interactions} & "
           r"\multicolumn{4}{c}{with hydrodynamic interactions} \\\midrule",
           r"$\tau_k=y_0+A\,e^{b\lambda}$" + 2 * r" & $y_0$ & $A$ & $b$ & $\chi^2$"
           + r" \\\midrule"]
    out += [f"{name} & {cells(pick('mode_lambda', name + ', '))} \\\\" for name in MODES]
    out += [r"\midrule", r"$\tau=A\,\phi^{b}e^{-c\phi}$" + 2 * r" & $A$ & $b$ & $c$ & $\chi^2$"
            + r" \\\midrule", f"structure time, $\\tau_{{Q'}}$ & {cells(pick('tau_phi', ''))} \\\\"]
    out += [f"{name} & {cells(pick('mode_phi', name + ', '))} \\\\" for name in MODES]
    out.append(r"\bottomrule\end{tabular*}\end{table*}")
    files["tab_fits"] = out
    for name, lines in files.items():
        with open(os.path.join(FIG, name + ".tex"), "w") as g:
            g.write("% written by scripts/make_figures.py\n" + "\n".join(lines) + "\n")
    with open(os.path.join(FIG, "fit_numbers.txt"), "w") as g:
        g.write("# all the fits, with the errors of the parameters and chi2 per degree of freedom\n")
        for kind, label, p, pe, chi, *free in tables:
            if kind in ("weight_phi", "spec_trend"):
                g.write(f"{kind} | {label} | {np.round(p, 3)}\n")
                continue
            g.write(f"{kind} | {label} | " + ", ".join(f"{a:.4g} +- {b:.2g}" for a, b in zip(p, pe))
                    + f" | chi2/nu {chi:.2f}")
            if free:
                g.write(" | free value at 0: " + ", ".join(f"{a:.4g} +- {b:.2g}"
                                                             for a, b in zip(*free)))
            g.write("\n")
        for r in rows:
            g.write("spectrum | " + r[0] + " | " + " ".join(f"{v:.4g}" for v in r[1:]) + "\n")


if __name__ == "__main__":
    tau_lambda()
    modes_lambda()
    tau_phi()
    modes_phi()
    spectrum()
    rows, ti, wi = spectrum_times()
    mode_correlations()
    write_tables(rows, ti, wi)
    structure()
    order()
    pair_diffusion()
    validation()
    tau_alpha()
    modes_alpha()
    magnetization()
    table_alpha()
    table_dense()
    if "--contact" in sys.argv:
        contact()
        table_contact()
    print("figures in", os.path.normpath(FIG))
