#!/usr/bin/env python3
"""Schematic figures of the article on the structure time.

Writes to ../figures:
  schematic_system.pdf  (a) the suspension in the rotating field, seen in the
                        plane of the field; (b) the axes that turn with the field
                        and the mean orientation of the dipoles in those axes.
  schematic_modes.pdf   the five modes of the fluctuations of the nematic tensor,
                        drawn as changes of the ellipsoid of the orientations
                        (solid: mean structure; dashed: after the fluctuation).
The drawings are qualitative: positions, angles and sizes are chosen to be read.
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, Rectangle, Arc

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9})
INK, LIGHT = "#1f2328", "#8c959f"
FIELD, DIRECTOR, SECOND, NORMAL = "#b42318", "#1f62c4", "#2e7d32", "#7a4fb5"
SPHERE = "#d9dee5"


def arrow(ax, a, b, color, lw=1.4, scale=10, style="-|>", z=5):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=scale, color=color,
                                 lw=lw, shrinkA=0, shrinkB=0, zorder=z))


def arc_arrow(ax, c, r, a0, a1, color, lw=1.1, z=5):
    """Arc of radius r around c from angle a0 to a1 (degrees), with a head at a1."""
    t = np.radians(np.linspace(a0, a1, 60))
    x, y = c[0] + r * np.cos(t), c[1] + r * np.sin(t)
    ax.plot(x, y, color=color, lw=lw, zorder=z)
    arrow(ax, (x[-4], y[-4]), (x[-1], y[-1]), color, lw=lw, scale=8, z=z)


def unit(angle_from_vertical):
    """Unit vector in the plane of the drawing, at an angle (radians) from the
    vertical axis, positive towards the horizontal axis."""
    return np.array([np.sin(angle_from_vertical), np.cos(angle_from_vertical)])


# --------------------------------------------------------------------------
def system():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.1),
                                 gridspec_kw={"width_ratios": [1.7, 1]})
    rng = np.random.default_rng(4)

    # (a) the periodic suspension in the plane of the field (y to the right, z up):
    # the simulated box (solid) and eight of its periodic images (dashed, lighter)
    ax = a1
    L = 6.0
    a = 0.34                       # radius of the spheres in the drawing
    wt = np.radians(50)            # angle of the field from z
    lag = np.radians(28)           # lag of the director
    n = unit(wt - lag)
    centres = [(1.4, 4.4, 3), (4.3, 4.6, 3), (2.1, 1.6, 4), (4.7, 1.7, 2)]
    pos = []
    for cx, cy, k in centres:
        tilt = n + rng.normal(0, 0.10, 2)
        tilt /= np.linalg.norm(tilt)
        for m in range(k):
            p = np.array([cx, cy]) + (m - (k - 1) / 2) * 2 * a * tilt
            pos.append((p, tilt + rng.normal(0, 0.08, 2)))
    for _ in range(4):
        for _try in range(2000):
            p = rng.uniform(0.5, L - 0.5, 2)
            if all(np.linalg.norm(p - q) > 3.2 * a for q, _ in pos):
                break
        pos.append((p, rng.normal(0, 1, 2) + 0.8 * n))
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            image = (i, j) != (0, 0)
            o = np.array([i * L, j * L])
            ax.add_patch(Rectangle(o, L, L, fill=False, zorder=1,
                                   lw=0.6 if image else 1.3, ec=LIGHT if image else INK,
                                   ls=(0, (3, 2)) if image else "-"))
            for p, d in pos:
                d = d / np.linalg.norm(d)
                ax.add_patch(Circle(o + p, a, fc="#eef0f3" if image else SPHERE,
                                    ec=LIGHT if image else INK, lw=0.5, zorder=2))
                arrow(ax, o + p - 0.25 * d, o + p + 0.25 * d, LIGHT if image else INK,
                      lw=0.7, scale=4, z=3)
    ax.text(L / 2, -L - 0.35, "simulated box (solid) and periodic images (dashed)",
            ha="center", va="top", fontsize=7.5, color="#57606a")
    # field and director, beside the periodic structure
    c = np.array([2 * L + 5.6, 1.2])
    R = 4.3
    ax.add_patch(Circle(c, R, fill=False, ec=LIGHT, lw=0.6, ls=(0, (2, 2))))
    ax.plot(*np.c_[c, c + R * unit(0)], color=LIGHT, lw=0.6, ls=(0, (2, 2)), zorder=4)
    arrow(ax, c, c + R * unit(wt), FIELD, lw=1.6, scale=10)
    arrow(ax, c, c + 3.2 * n, DIRECTOR, lw=1.6, scale=10)
    ax.text(*(c + (R + 0.75) * unit(wt + 0.15)), r"$\hat{\mathbf{h}}(t)$",
            color=FIELD, ha="center", va="center")
    ax.text(*(c + 3.3 * n + np.array([-0.6, 0.25])), r"$\mathbf{n}$", color=DIRECTOR,
            ha="center", va="center")
    arc_arrow(ax, c, R, 90, 90 - np.degrees(wt) + 4, FIELD, lw=1.0)
    ax.text(*(c + (R + 0.55) * unit(wt / 2 - 0.12)), r"$\omega t$", color=FIELD,
            ha="center", va="center", fontsize=8)
    arc_arrow(ax, c, 2.0, 90 - np.degrees(wt), 90 - np.degrees(wt - lag) - 3, DIRECTOR,
              lw=0.9)
    ax.text(*(c + 2.6 * unit(wt - lag / 2) + np.array([0.35, 0.0])), r"$\delta$", color=DIRECTOR, ha="center",
            va="center", fontsize=8)
    # axes of the laboratory
    o = np.array([2 * L + 2.2, L + 3.0])
    arrow(ax, o, o + (1.6, 0), INK, lw=0.9, scale=7)
    arrow(ax, o, o + (0, 1.6), INK, lw=0.9, scale=7)
    ax.text(o[0] + 1.85, o[1], r"$y$", va="center")
    ax.text(o[0], o[1] + 1.85, r"$z$", ha="center")
    ax.add_patch(Circle(o, 0.22, fc="white", ec=INK, lw=0.8, zorder=6))
    ax.plot(*o, ".", color=INK, ms=2.5, zorder=7)
    ax.text(o[0] - 0.6, o[1] - 0.45, r"$x$", ha="center", va="center")
    ax.text(-L, 2 * L + 1.3, "(a)", ha="left", va="top")
    ax.set_xlim(-L - 0.2, 2 * L + 11.0)
    ax.set_ylim(-L - 1.4, 2 * L + 1.4)
    ax.set_aspect("equal")
    ax.axis("off")

    # (b) the axes that turn with the field
    ax = a2
    c = np.array([0.0, 0.0])
    ax.add_patch(Circle(c, 3.2, fc="#f3f5f8", ec=LIGHT, lw=0.6, zorder=0))
    ax.text(0.0, -3.4, "plane of the field", color="#57606a", fontsize=8, ha="center",
            va="top")
    lag = np.radians(28)
    n = unit(-lag)
    e2 = unit(np.pi / 2 - lag)
    # ellipse of the orientations of the dipoles (mean structure)
    ax.add_patch(Ellipse(c, 1.25, 4.2, angle=np.degrees(lag), fc=DIRECTOR, alpha=0.12,
                         ec=DIRECTOR, lw=0.8, zorder=1))
    arrow(ax, c, c + 3.0 * unit(0), FIELD, lw=1.8, scale=12)
    ax.text(0.0, 3.35, r"$\hat{\mathbf{h}}=\hat{\mathbf{z}}'$", color=FIELD, ha="center")
    arrow(ax, c, c + 2.75 * n, DIRECTOR, lw=1.8, scale=12)
    ax.text(*(c + 3.1 * n), r"$\mathbf{n}$", color=DIRECTOR, ha="center", va="center")
    arrow(ax, c, c + 2.2 * e2, SECOND, lw=1.6, scale=11)
    ax.text(*(c + 2.55 * e2), r"$\mathbf{e}_2$", color=SECOND, ha="center", va="center")
    ax.add_patch(Circle(c, 0.22, fc="white", ec=NORMAL, lw=1.2, zorder=6))
    ax.plot(*c, ".", color=NORMAL, ms=3, zorder=7)
    ax.text(0.45, -0.42, r"$\mathbf{e}_1=\hat{\mathbf{x}}$", color=NORMAL, ha="left", va="center")
    arc_arrow(ax, c, 1.7, 90, 90 + np.degrees(lag), DIRECTOR, lw=0.9)
    ax.text(*(c + 1.95 * unit(-lag / 2)), r"$\delta$", color=DIRECTOR, ha="center",
            va="center")
    # sense of rotation of the frame
    arc_arrow(ax, c, 3.55, 62, 28, FIELD, lw=0.9)
    ax.text(*(c + 4.0 * unit(np.radians(45))), r"$\omega$",
            color=FIELD, fontsize=9, ha="left", va="bottom")
    ax.text(-4.3, 4.3, "(b)", ha="left", va="top")
    ax.set_xlim(-4.3, 4.6)
    ax.set_ylim(-4.0, 4.3)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.tight_layout(w_pad=0.2)
    fig.savefig(os.path.join(FIG, "schematic_system.pdf"), bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


# --------------------------------------------------------------------------
def modes():
    """Each mode drawn in the view where it acts: the plane (e2, n) for the modes
    that keep the dipoles in the plane of the field, (e1, n) for the director out
    of the plane, and (e1, e2), seen along n, for the two biaxial modes."""
    fig, axs = plt.subplots(1, 5, figsize=(7.0, 2.25))
    long, mid, short = 2.0, 0.78, 0.55           # semi-axes along n, e2, e1
    views = {"e2n": (r"$\mathbf{e}_2$", r"$\mathbf{n}$", SECOND, DIRECTOR, mid, long),
             "e1n": (r"$\mathbf{e}_1$", r"$\mathbf{n}$", NORMAL, DIRECTOR, short, long),
             "e1e2": (r"$\mathbf{e}_1$", r"$\mathbf{e}_2$", NORMAL, SECOND, short, mid)}
    panels = [
        ("degree\nof order", "e2n", dict(w=0.8 * 2 * mid, h=1.18 * 2 * long, a=0),
         r"$\mathbf{T}_1=\frac{3\mathbf{n}\mathbf{n}-\mathbf{I}}{\sqrt{6}}$"),
        ("degree\nof biaxiality", "e1e2", dict(w=1.35 * 2 * short, h=0.8 * 2 * mid, a=0),
         r"$\mathbf{T}_2=\frac{\mathbf{e}_1\mathbf{e}_1-\mathbf{e}_2\mathbf{e}_2}{\sqrt{2}}$"),
        ("biaxial\ndirector", "e1e2", dict(w=2 * short, h=2 * mid, a=28),
         r"$\mathbf{T}_3=\frac{\mathbf{e}_1\mathbf{e}_2+\mathbf{e}_2\mathbf{e}_1}{\sqrt{2}}$"),
        ("director\nin the plane", "e2n", dict(w=2 * mid, h=2 * long, a=-20),
         r"$\mathbf{T}_4=\frac{\mathbf{e}_2\mathbf{n}+\mathbf{n}\mathbf{e}_2}{\sqrt{2}}$"),
        ("director out\nof the plane", "e1n", dict(w=2 * short, h=2 * long, a=-20),
         r"$\mathbf{T}_5=\frac{\mathbf{e}_1\mathbf{n}+\mathbf{n}\mathbf{e}_1}{\sqrt{2}}$"),
    ]
    for k, (ax, (title, view, pert, formula)) in enumerate(zip(axs, panels)):
        hx, vy, chx, cvy, sx, sy = views[view]
        ax.add_patch(Ellipse((0, 0), 2 * sx, 2 * sy, fc=DIRECTOR, alpha=0.10, ec=INK, lw=1.0))
        ax.add_patch(Ellipse((0, 0), pert["w"], pert["h"], angle=pert["a"], fill=False,
                             ec=FIELD, lw=1.2, ls=(0, (3, 1.6))))
        arrow(ax, (0, 0), (2.25, 0), chx, lw=1.0, scale=7)
        arrow(ax, (0, 0), (0, 2.55), cvy, lw=1.0, scale=7)
        ax.text(2.35, 0, hx, color=chx, va="center", ha="left")
        ax.text(0, 2.72, vy, color=cvy, ha="center", va="bottom")
        ax.set_title(f"({'abcde'[k]}) {title}", fontsize=8.5, pad=2)
        ax.text(0.2, -2.75, formula, ha="center", va="top", fontsize=8.5)
        ax.set_xlim(-2.4, 3.0)
        ax.set_ylim(-3.9, 3.2)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.tight_layout(w_pad=0.1)
    fig.savefig(os.path.join(FIG, "schematic_modes.pdf"), bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


if __name__ == "__main__":
    system()
    modes()
    print("schematics in", os.path.normpath(FIG))
