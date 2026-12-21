#!/usr/bin/env python3
"""Schematic of the fluctuation modes of the nematic tensor in a rotating field.

Writes fluctuation_modes.pdf next to this script:
  (a) the axes that turn with the field: field h, director n, the second axis e2
      in the plane of the field and the normal e1; the arrows show the motions
      of the director and of the biaxial director;
  (b) the five modes, drawn as changes of the ellipsoid of the orientations
      (solid: mean, dashed: after the fluctuation).
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 10})
INK, GRID = "#1f2328", "#8c959f"
FIELD, DIRECTOR, SECOND, NORMAL = "#b42318", "#1f5fbf", "#2e7d32", "#7a4fb5"

# ---------------------------------------------------------------- 3-D geometry
LAG = np.radians(35)            # angle of the director behind the field
OBLIQUE = np.array([0.42, -0.20])   # drawing of the unit vector x (towards the reader)


def project(p):
    """Oblique projection of the points (x, y, z) of the rotating frame: the plane
    of the field (y, z) is seen face-on, and x points to the reader."""
    p = np.atleast_2d(np.asarray(p, float))
    return np.c_[p[:, 1], p[:, 2]] + np.outer(p[:, 0], OBLIQUE)


def arrow3(ax, p, q, color, lw=1.6, style="-|>", scale=12):
    a, b = project(np.array([p, q]))
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=scale,
                                 color=color, lw=lw, shrinkA=0, shrinkB=0))


def arc3(ax, centre, u, v, a0, a1, r, color, lw=1.3, heads=1):
    """Arc of radius r around centre, in the plane of the unit vectors u and v,
    with an arrowhead at the end (heads=1), at both ends (2) or none (0)."""
    t = np.linspace(a0, a1, 80)
    xy = project(np.array(centre) + r * (np.outer(np.cos(t), u) + np.outer(np.sin(t), v)))
    ax.plot(xy[:, 0], xy[:, 1], color=color, lw=lw)
    for k in ([-1] if heads == 1 else [0, -1] if heads == 2 else []):
        j = 5 if k == 0 else -6
        ax.add_patch(FancyArrowPatch(xy[j], xy[k], arrowstyle="-|>", mutation_scale=9,
                                     color=color, lw=lw, shrinkA=0, shrinkB=0))


def label3(ax, p, text, color, **kw):
    x, y = project(p)[0]
    kw.setdefault("ha", "center")
    ax.text(x, y, text, color=color, va="center", **kw)


def geometry(ax):
    ex, ey, ez = np.eye(3)
    h = ez
    n = np.array([0, -np.sin(LAG), np.cos(LAG)])
    e2 = np.cross(n, ex)                     # in the plane of the field
    e1 = ex                                   # normal to that plane

    # plane of the field
    t = np.linspace(0, 2 * np.pi, 200)
    ax.fill(1.2 * np.cos(t), 1.2 * np.sin(t), color="#eef2f7", zorder=0)
    ax.plot(1.2 * np.cos(t), 1.2 * np.sin(t), color=GRID, lw=0.8)
    label3(ax, [0, 0.98, -1.12], "plane of the field", GRID, fontsize=9)
    for d, name in ((ey, "y"), (ez, "z")):
        arrow3(ax, -1.2 * d, 1.38 * d, GRID, lw=0.7, scale=8)
        label3(ax, 1.48 * d, f"${name}$", GRID)

    # rotation of the field around the normal
    arc3(ax, [0, 0, 0], ez, ey, 0.12, 1.0, 1.08, FIELD, lw=1.0)
    label3(ax, [0, 0.86, 0.86], r"$\omega t$", FIELD, fontsize=11)

    # vectors
    arrow3(ax, [0, 0, 0], 1.0 * h, FIELD, lw=2)
    label3(ax, [0, 0.07, 1.08], r"$\hat{h}$", FIELD, fontsize=13, ha="left")
    arrow3(ax, [0, 0, 0], 1.0 * n, DIRECTOR, lw=2.2)
    ax.text(-0.5, 0.98, r"$\mathbf{n}$", color=DIRECTOR, fontsize=13, ha="center", va="center")
    arrow3(ax, [0, 0, 0], 0.7 * e2, SECOND, lw=2)
    label3(ax, 0.83 * e2, r"$\mathbf{e}_2$", SECOND, fontsize=13)
    arrow3(ax, [0, 0, 0], 1.25 * e1, NORMAL, lw=2)
    label3(ax, 1.25 * e1 + [0, 0.13, -0.05], r"$\mathbf{e}_1$", NORMAL, fontsize=13)

    # lag of the director behind the field
    arc3(ax, [0, 0, 0], h, -ey, 0.02, LAG - 0.02, 0.3, INK, lw=0.9, heads=0)
    label3(ax, [0, -0.1, 0.4], r"$\delta$", INK, fontsize=11)

    # fluctuations of the director (double arrows) and of the biaxial director
    arc3(ax, [0, 0, 0], n, e2, -0.2, 0.2, 0.92, DIRECTOR, lw=1.3, heads=2)
    ax.text(-0.72, 0.86, "in-plane", color=DIRECTOR, fontsize=9, ha="right", va="center")
    arc3(ax, [0, 0, 0], n, e1, -0.6, 0.6, 0.66, DIRECTOR, lw=1.3, heads=2)
    ax.text(-0.6, 0.58, "out-of-plane", color=DIRECTOR, fontsize=9, ha="right", va="center")
    arc3(ax, 0.36 * n, e2, e1, 0.6, 5.4, 0.16, SECOND, lw=1.1)
    ax.text(-0.42, 0.24, "biaxial director", color=SECOND, fontsize=9, ha="right", va="center")

    ax.set_aspect("equal")
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.3, 1.5)
    ax.axis("off")


# ---------------------------------------------------------------- modes in 2-D
def ellipse(ax, centre, width, height, angle, dashed=False, color=INK):
    ax.add_patch(Ellipse(centre, width, height, angle=angle, fill=not dashed,
                         facecolor="#e8eef7", edgecolor=color,
                         lw=1.4 if dashed else 1.0, ls="--" if dashed else "-"))


def axes2(ax, xname, yname, xcolor, ycolor):
    for d, name, color in (((1, 0), xname, xcolor), ((0, 1), yname, ycolor)):
        ax.add_patch(FancyArrowPatch((0, 0), (1.15 * d[0], 1.15 * d[1]), arrowstyle="-|>",
                                     mutation_scale=8, color=color, lw=0.8, zorder=0))
        ax.text(1.32 * d[0] + 0.02 * d[1], 1.3 * d[1] - 0.02 * d[0], name, color=color,
                ha="center", va="center", fontsize=10)


def mode(ax, title, tensor, kind):
    ax.set_title(title, fontsize=9.5, pad=4)
    ax.text(0, -1.45, tensor, ha="center", va="center", fontsize=10.5)
    if kind in ("order", "in", "out"):
        side = r"$\mathbf{e}_1$" if kind == "out" else r"$\mathbf{e}_2$"
        axes2(ax, side, r"$\mathbf{n}$", NORMAL if kind == "out" else SECOND, DIRECTOR)
        ellipse(ax, (0, 0), 0.62, 1.8, 0)
        if kind == "order":
            ellipse(ax, (0, 0), 0.44, 2.0, 0, dashed=True, color=DIRECTOR)
        else:
            ellipse(ax, (0, 0), 0.62, 1.8, -20, dashed=True, color=DIRECTOR)
            ax.annotate("", xy=(0.36, 0.84), xytext=(0.06, 0.92),
                        arrowprops=dict(arrowstyle="-|>", color=DIRECTOR, lw=1.0,
                                        connectionstyle="arc3,rad=-0.25"))
    else:
        # seen along the director: section of the ellipsoid
        axes2(ax, r"$\mathbf{e}_2$", r"$\mathbf{e}_1$", SECOND, NORMAL)
        ax.text(-0.95, -0.95, r"$\mathbf{n}\odot$", color=DIRECTOR, fontsize=10,
                ha="center", va="center")
        ellipse(ax, (0, 0), 1.25, 0.8, 0)
        if kind == "biaxiality":
            ellipse(ax, (0, 0), 1.0, 1.0, 0, dashed=True, color=SECOND)
        else:
            ellipse(ax, (0, 0), 1.25, 0.8, 30, dashed=True, color=SECOND)
            ax.annotate("", xy=(0.52, 0.42), xytext=(0.66, 0.08),
                        arrowprops=dict(arrowstyle="-|>", color=SECOND, lw=1.0,
                                        connectionstyle="arc3,rad=0.3"))
    ax.set_aspect("equal")
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.6, 1.45)
    ax.axis("off")


def main():
    fig = plt.figure(figsize=(5.6, 5.3))
    top = fig.add_axes([0.1, 0.40, 0.8, 0.58])
    geometry(top)
    fig.text(0.02, 0.96, "(a)", fontsize=11)
    fig.text(0.02, 0.37, "(b)", fontsize=11)
    modes = [("degree of order", r"$\mathbf{T}_1=\frac{3\mathbf{nn}-\mathbf{I}}{\sqrt{6}}$", "order"),
             ("degree of\nbiaxiality", r"$\mathbf{T}_2=\frac{\mathbf{e}_1\mathbf{e}_1-\mathbf{e}_2\mathbf{e}_2}{\sqrt{2}}$",
              "biaxiality"),
             ("biaxial\ndirector", r"$\mathbf{T}_3=\frac{\mathbf{e}_1\mathbf{e}_2+\mathbf{e}_2\mathbf{e}_1}{\sqrt{2}}$",
              "biaxial"),
             ("director,\nin-plane", r"$\mathbf{T}_4=\frac{\mathbf{e}_2\mathbf{n}+\mathbf{n}\mathbf{e}_2}{\sqrt{2}}$", "in"),
             ("director,\nout-of-plane", r"$\mathbf{T}_5=\frac{\mathbf{e}_1\mathbf{n}+\mathbf{n}\mathbf{e}_1}{\sqrt{2}}$",
              "out")]
    w = 0.192
    for k, (title, tensor, kind) in enumerate(modes):
        mode(fig.add_axes([0.02 + k * (w + 0.005), 0.0, w, 0.36]), title, tensor, kind)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fluctuation_modes.pdf")
    fig.savefig(out)
    print(out)


if __name__ == "__main__":
    main()
