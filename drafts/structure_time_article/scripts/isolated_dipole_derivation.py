#!/usr/bin/env python3
"""Numbers and figures of the detailed derivation of the isolated dipole
(v4/appendix_A_derivation.tex).

The Fokker-Planck equation of the orientation is written here directly as the
recurrence between the coefficients c_lm of the density in spherical harmonics,
independently of the operators used in campaigns/tau_M_lambda_rotating. The
result is compared with those operators and with a Brownian dynamics simulation
of independent dipoles. Run from any folder:

    python3 scripts/isolated_dipole_derivation.py            # numbers
    python3 scripts/isolated_dipole_derivation.py --figure   # and the figures
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.linalg import null_space

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "campaigns", "tau_M_lambda_rotating"))
DR = 0.75


def a_lm(l, m):
    """cos(theta) Y_lm = A_{l+1,m} Y_{l+1,m} + A_lm Y_{l-1,m}."""
    return np.sqrt((l * l - m * m) / (4 * l * l - 1)) if l > abs(m) else 0.0


def index(lmax):
    lm = [(l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
    return lm, {k: i for i, k in enumerate(lm)}


def operator(alpha, omega, lmax=16):
    """Matrix L of dc/dt = L c."""
    lm, idx = index(lmax)
    op = np.zeros((len(lm),) * 2, complex)
    for (l, m), i in idx.items():
        op[i, i] = -DR * l * (l + 1)
        if (l - 1, m) in idx:
            op[i, idx[l - 1, m]] = alpha * DR * (l + 1) * a_lm(l, m)
        if (l + 1, m) in idx:
            op[i, idx[l + 1, m]] = -alpha * DR * l * a_lm(l + 1, m)
        if m > -l:
            op[i, idx[l, m - 1]] = -0.5j * omega * np.sqrt(l * (l + 1) - m * (m - 1))
        if m < l:
            op[i, idx[l, m + 1]] = -0.5j * omega * np.sqrt(l * (l + 1) - m * (m + 1))
    return op


def multiplication(lmax=16):
    """Matrices that multiply a density by d_x, d_y and d_z."""
    lm, idx = index(lmax)
    n = len(lm)
    z, p = np.zeros((n, n), complex), np.zeros((n, n), complex)
    for (l, m), j in idx.items():
        if l < lmax:
            z[idx[l + 1, m], j] = a_lm(l + 1, m)
            p[idx[l + 1, m + 1], j] = -np.sqrt((l + m + 1) * (l + m + 2) / ((2 * l + 1) * (2 * l + 3)))
        if (l - 1, m) in idx:
            z[idx[l - 1, m], j] = a_lm(l, m)
        if (l - 1, m + 1) in idx:
            p[idx[l - 1, m + 1], j] = np.sqrt((l - m) * (l - m - 1) / ((2 * l - 1) * (2 * l + 1)))
    q = p.conj().T              # multiplication by sin(theta) exp(-i phi)
    return (p + q) / 2, (p - q) / 2j, z


def stationary(op):
    c = null_space(op, rcond=1e-10)[:, 0]
    return c / c[0] / np.sqrt(4 * np.pi)


def modes(alpha, omega, kind, lmax=16):
    """Eigenvalues, weights, mean and variance for kind = 'Q' or 'M'."""
    op = operator(alpha, omega, lmax)
    cs = stationary(op)
    d = multiplication(lmax)
    row = np.zeros(len(cs)); row[0] = np.sqrt(4 * np.pi)      # integral over the sphere
    val, right = np.linalg.eig(op)
    left = np.linalg.inv(right)
    if kind == "M":
        obs = list(d)
    else:
        obs = [1.5 * d[i] @ d[j] - (0.5 if i == j else 0) * np.eye(len(cs))
               for i in range(3) for j in range(3)]
    mean = np.array([(row @ o @ cs).real for o in obs])
    w = sum((row @ o @ right) * (left @ (o @ cs - mu * cs)) for o, mu in zip(obs, mean))
    var = w.sum().real
    k = np.argsort(-val.real)
    return val[k], w[k] / var, mean, var


def nematic_modes(alpha, omega, lmax=16):
    """Time (up to the first zero) and weight of each of the five modes of the
    nematic tensor of the isolated dipole, in the order of the article."""
    op = operator(alpha, omega, lmax)
    cs = stationary(op)
    d = multiplication(lmax)
    row = np.zeros(len(cs)); row[0] = np.sqrt(4 * np.pi)
    q = [[1.5 * d[i] @ d[j] - (0.5 if i == j else 0) * np.eye(len(cs)) for j in range(3)]
         for i in range(3)]
    n = np.linalg.eigh([[(row @ q[i][j] @ cs).real for j in range(3)] for i in range(3)])[1][:, -1]
    e1 = np.array([1.0, 0, 0]); e2 = np.cross(n, e1)
    sym = lambda a, b: (np.outer(a, b) + np.outer(b, a)) / np.sqrt(2)
    basis = [(3 * np.outer(n, n) - np.eye(3)) / np.sqrt(6),
             (np.outer(e1, e1) - np.outer(e2, e2)) / np.sqrt(2),
             sym(e1, e2), sym(e2, n), sym(e1, n)]
    val, right = np.linalg.eig(op)
    left = np.linalg.inv(right)
    out = []
    for tk in basis:
        a = sum(tk[i, j] * q[i][j] for i in range(3) for j in range(3))
        w = (row @ a @ right) * (left @ (a @ cs - (row @ a @ cs) * cs))
        out.append((times(val, w / w.sum())[1], w.sum().real))
    out = np.array(out)
    return out[:, 0], out[:, 1] / out[:, 1].sum()


def correlation(val, w, t):
    keep = np.abs(w) > 1e-13
    return (np.exp(np.outer(t, val[keep])) @ w[keep]).real


def times(val, w):
    """Integral to infinity and integral up to the first zero."""
    keep = np.abs(w) > 1e-13
    full = (w[keep] / -val[keep]).sum().real
    t = np.linspace(0, 12, 120001)
    c = correlation(val, w, t)
    neg = np.where(c <= 0)[0]
    n = neg[0] if len(neg) else len(t)
    return full, np.trapz(c[:n], t[:n]), (t[n] if len(neg) else np.inf)


def brownian(alpha, omega, n=100000, dt=2e-3, t_eq=4.0, t_end=1.5, every=25, seed=7):
    """Correlation functions of Q and M from independent dipoles that rotate by
    the angle (Omega dt + noise) at each step, in the rotating frame."""
    rng = np.random.default_rng(seed)
    d = rng.normal(size=(n, 3)); d /= np.linalg.norm(d, axis=1)[:, None]
    ez = np.array([0, 0, 1.0])

    def step(d):
        rot = (DR * alpha * np.cross(d, ez) + omega * np.array([1.0, 0, 0])) * dt \
            + np.sqrt(2 * DR * dt) * rng.normal(size=(n, 3))
        ang = np.linalg.norm(rot, axis=1)[:, None]
        ax = rot / ang
        d = d * np.cos(ang) + np.cross(ax, d) * np.sin(ang) \
            + ax * (ax * d).sum(1)[:, None] * (1 - np.cos(ang))
        return d / np.linalg.norm(d, axis=1)[:, None]

    for _ in range(int(t_eq / dt)):
        d = step(d)
    d0 = d.copy(); out = []
    q = lambda v: (1.5 * v[:, :, None] * v[:, None, :] - 0.5 * np.eye(3)).reshape(n, 9)
    q0 = q(d0)
    for k in range(int(round(t_end / dt)) + 1):
        if k % every == 0:
            qk = q(d)
            cq = (qk * q0).sum(1).mean() - qk.mean(0) @ q0.mean(0)
            cm = (d * d0).sum(1).mean() - d.mean(0) @ d0.mean(0)
            out.append([k * dt, cq, cm])
        d = step(d)
    out = np.array(out)
    out[:, 1:] /= out[0, 1:]
    return out


def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.special import sph_harm
    plt.rcParams.update({
        "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
        "legend.fontsize": 8, "xtick.direction": "in", "ytick.direction": "in",
        "axes.linewidth": 0.6, "lines.linewidth": 1.4,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
    alphas = {1: "#86b6ef", 5: "#2a78d6", 15: "#0d366b"}
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.5), constrained_layout=True)
    # stationary density in the plane of the field; angle chi from the field,
    # positive on the side of the delay (-y)
    chi = np.linspace(-180, 180, 721)
    theta, phi = np.radians(abs(chi)), np.where(chi >= 0, -np.pi / 2, np.pi / 2)
    lm, _ = index(16)
    for al, col in alphas.items():
        cs = stationary(operator(al, 1.0))
        psi = sum(c * sph_harm(m, l, phi, theta) for c, (l, m) in zip(cs, lm)).real
        ax[0].plot(chi, psi, color=col, label=rf"$\alpha={al}$")
        eq = al / (4 * np.pi * np.sinh(al)) * np.exp(al * np.cos(np.radians(chi)))
        ax[0].plot(chi, eq, color=col, lw=0.8, ls=":")
    ax[0].set(xlabel="angle behind the field (degrees)", ylabel=r"$\psi_s$ in the plane $yz$",
              xlim=(-120, 120), ylim=(0, None), title="(a)")
    ax[0].set_xticks([-90, 0, 90])
    ax[0].legend(frameon=False, loc="upper left", handlelength=1.2)
    t = np.linspace(0, 1.5, 301)
    with Pool(len(alphas)) as pool:          # one process for each alpha
        sims = pool.starmap(brownian, [(al, 1.0) for al in alphas])
    for (al, col), bd in zip(alphas.items(), sims):
        for k, kind in enumerate("QM"):
            v, w, _, _ = modes(al, 1.0, kind)
            ax[k + 1].plot(t, correlation(v, w, t), color=col, label=rf"$\alpha={al}$")
            ax[k + 1].plot(bd[::2, 0], bd[::2, k + 1], "o", ms=3, mfc="white", mec=col, mew=0.8)
            dif = bd[:, k + 1] - correlation(v, w, bd[:, 0])
            print("simulation - theory, alpha =", al, kind, "largest %.4f rms %.4f"
                  % (abs(dif).max(), np.sqrt((dif ** 2).mean())))
    for a, n, lab in zip(ax[1:], ("Q", "M"), "bc"):
        a.set(xlabel=r"$t$", ylabel=rf"$C_{{{n},\mathrm{{iso}}}}$", xlim=(0, 1.5), ylim=(-0.03, 1.02),
              title=f"({lab})")
        a.legend(frameon=False, handlelength=1.2)
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.savefig(os.path.join(HERE, "..", "figures", "isolated_dipole_derivation.pdf"))


def coupling_figure():
    """Diagram of the couplings between the coefficients c_lm."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9})
    fig, ax = plt.subplots(figsize=(6.0, 2.5))
    arrow = dict(shrinkA=8, shrinkB=8, mutation_scale=7, lw=1)
    names = ["probability", "magnetization", "nematic tensor", None]
    for l in range(4):
        for m in range(-l, l + 1):
            ax.text(m, -l, f"${m}$", ha="center", va="center", size=8,
                    bbox=dict(boxstyle="circle,pad=0.3", fc="white", ec="0.4", lw=0.7))
            if l < 3:
                ax.annotate("", (m, -l - 1), (m, -l), arrowprops=dict(
                    arrowstyle="-|>" if l == 0 else "<|-|>", color="#2a78d6", **arrow))
            if m < l:
                ax.annotate("", (m + 1, -l), (m, -l), arrowprops=dict(
                    arrowstyle="<|-|>", color="#b5400b", ls=(0, (3, 2)), **arrow))
        ax.text(3.6, -l, f"$l={l}$" + (f": {names[l]}" if names[l] else r", $\ldots$"), va="center")
    ax.set(xlim=(-3.4, 5.9), ylim=(-3.4, 0.4))
    ax.axis("off")
    fig.savefig(os.path.join(HERE, "..", "figures", "isolated_dipole_couplings.pdf"),
                bbox_inches="tight", pad_inches=0.02)


def main():
    import analyze_relaxation as ar
    import analyze_magnetization as am
    t = np.linspace(0, 6, 1201)
    print("check against the operators of the campaign (largest difference of C)")
    for al in (1, 5, 15):
        vq, wq, _, _ = modes(al, 1.0, "Q")
        vm, wm, _, _ = modes(al, 1.0, "M")
        print(al, abs(correlation(vq, wq, t) - ar.isolated_dipole(al, 1.0, t)[0]).max(),
              abs(correlation(vm, wm, t) - am.isolated_dipole(al, 1.0, t)[0]).max())
    print("alpha  tauQ(inf) tauQ(zero) t_z   tauM(inf) tauM(zero) t_z   |Q| |M|  varQ varM")
    for al in (0, 1, 2, 2.5, 3, 5, 5.96, 7, 10, 10.8, 15):
        q, m = modes(al, 1.0, "Q"), modes(al, 1.0, "M")
        print(al, *("%.4f" % x for x in times(*q[:2]) + times(*m[:2])
                    + (np.linalg.norm(q[2]), np.linalg.norm(m[2]), q[3], m[3])))
    for kind in "QM":
        v, w, mean, _ = modes(5, 1.0, kind)
        print("alpha = 5, modes of", kind, "mean", np.round(mean, 4))
        for a, b in zip(v, w):
            if abs(b) > 1e-3:
                print("  %.4f %+.4fi   weight %.4f %+.4fi" % (a.real, a.imag, b.real, b.imag))
    print("alpha = 5, times and weights of the five modes:",
          *(np.round(v, 3) for v in nematic_modes(5, 1.0)))
    print("lowest eigenvalues at alpha = 5:", np.round(modes(5, 1.0, "Q")[0][:14], 3))
    print("convergence with l_max (alpha = 5 and 15): tau_iso")
    for lmax in (2, 3, 4, 6, 8, 12, 16, 24):
        print(lmax, *("%.6f" % times(*modes(al, 1.0, "Q", lmax)[:2])[1] for al in (5, 15)))


if __name__ == "__main__":
    main()
    if "--figure" in sys.argv:
        coupling_figure()
        figure()
