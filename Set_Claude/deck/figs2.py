import numpy as np
from matplotlib.patches import Polygon, Rectangle, Circle

import figs
from figs import FIGS, K, R, arrow, box3, fig, lim, poly, txt, P

NEW = []


def reg(name, w, h):
    NEW.append(name)
    return fig(name, round(w * 0.78, 2), round(h * 0.78, 2))


def cell(ax, x, y, s, hatch=None, c=K, lw=0.7, hc=None):
    poly(ax, [(x, y), (x + s, y), (x + s, y + s), (x, y + s)], hatch, c, lw=lw, hc=hc)


def face_v(ax, x, y0, y1, c=R, lw=2.2):
    ax.plot([x, x], [y0, y1], color=c, lw=lw, solid_capstyle="butt", zorder=5)


def face_h(ax, y, x0, x1, c=R, lw=2.2):
    ax.plot([x0, x1], [y, y], color=c, lw=lw, solid_capstyle="butt", zorder=5)


@reg("d_grid", 4.3, 3.7)
def _(f, ax):
    s = 1.7
    lim(ax, -1.6, 2 * s + 3.1, -0.8, 2 * s + 0.7)
    vals = {(0, 0): "50", (0, 1): "30", (1, 0): "20", (1, 1): "10"}
    names = {(0, 0): "SW", (0, 1): "SE", (1, 0): "NW", (1, 1): "NE"}
    for (j, i), v in vals.items():
        cell(ax, i * s, j * s, s)
        txt(ax, i * s + s / 2, j * s + s / 2 + 0.05, v, 13)
        txt(ax, i * s + 0.1, j * s + s - 0.18, names[(j, i)], 7, ha="left")
    U = [[2, 3, 1], [1, 2, 2]]
    for j in range(2):
        for i in range(3):
            y = j * s + 0.42
            arrow(ax, (i * s - 0.25, y), (i * s + 0.25, y), lw=0.7, ms=6)
            txt(ax, i * s - 0.32, y + 0.22, f"{U[j][i]}", 8)
    for i, v in enumerate([1, -1]):
        x = i * s + s - 0.38
        d = 1 if v > 0 else -1
        arrow(ax, (x, s - 0.25 * d), (x, s + 0.25 * d), R, lw=0.7, ms=6)
        txt(ax, x + 0.12, s + 0.05, f"{v}", 8, R, ha="left")
    txt(ax, -0.15, 0.42 + 0.0, "", 8)
    txt(ax, -0.35, s, r"$C_{\rm in}=40$", 8.5, ha="right")
    txt(ax, s, -0.45, "south edge closed", 7.5)
    txt(ax, s, 2 * s + 0.35, "north edge closed", 7.5)
    txt(ax, 2 * s + 0.35, s + 0.3, r"$U$ (m/s) on $x$-faces", 8, ha="left")
    txt(ax, 2 * s + 0.35, s - 0.1, r"$V$ (m/s) on $y$-faces", 8, R, ha="left")


@reg("d_face", 4.3, 3.3)
def _(f, ax):
    lim(ax, -0.8, 7.6, -1.0, 4.6)
    box3(ax, 0.3, 3.0, 0, 2.0, 0.3, 2.6, hidden=True)
    box3(ax, 3.0, 5.7, 0, 2.0, 0.3, 2.6, hidden=True)
    fpts = [P(3.0, 0, 0.3), P(3.0, 2.0, 0.3), P(3.0, 2.0, 2.6), P(3.0, 0, 2.6)]
    ax.add_patch(Polygon(fpts, closed=True, fill=False, hatch="xxxx", edgecolor=R, lw=0))
    ax.add_patch(Polygon(fpts, closed=True, fill=False, edgecolor=R, lw=1.6))
    arrow(ax, P(1.8, 1.0, 1.45), P(4.4, 1.0, 1.45), lw=1.1, ms=9)
    txt(ax, *P(1.6, 1.0, 1.95), r"$U$", 10)
    txt(ax, *P(1.65, 0, -0.25), r"cell $L$", 9)
    txt(ax, *P(4.35, 0, -0.25), r"cell $R$", 9)
    a, b = P(5.7, 0, 0.3), P(5.7, 0, 2.6)
    ax.annotate("", (a[0] + 0.3, a[1]), (b[0] + 0.3, b[1]), arrowprops=dict(arrowstyle="<->", lw=0.6, color=K))
    txt(ax, a[0] + 0.55, 1.45, r"$H$", 10, ha="left")
    a, b = P(5.7, 0, 0.3), P(5.7, 2.0, 0.3)
    txt(ax, (a[0] + b[0]) / 2 + 0.35, (a[1] + b[1]) / 2 - 0.15, r"$h$", 10, ha="left")
    txt(ax, *P(3.0, 2.0, 3.2), r"face $f$: area $h\,H$", 9, R)


@reg("d_upwind", 4.3, 3.5)
def _(f, ax):
    lim(ax, -0.5, 7.5, -0.4, 5.6)
    for row, (sgn, donor) in enumerate([(1, 0), (-1, 1)]):
        y = 3.2 - row * 2.9
        for k in range(2):
            hatch = "xxxx" if k == donor else None
            poly(ax, [(0.6 + 3 * k, y), (3.6 + 3 * k, y), (3.6 + 3 * k, y + 1.6), (0.6 + 3 * k, y + 1.6)], hatch, K, lw=0.7,
                 hc="#C8102E80" if hatch else None)
        face_v(ax, 3.6, y, y + 1.6)
        arrow(ax, (3.6 - 0.75 * sgn, y + 0.8), (3.6 + 0.75 * sgn, y + 0.8), lw=1.2, ms=9)
        txt(ax, 2.1, y + 0.45, r"$C_L$", 10, bbox=dict(fc="white", ec="none", pad=0.5))
        txt(ax, 5.1, y + 0.45, r"$C_R$", 10, bbox=dict(fc="white", ec="none", pad=0.5))
        lab = r"$Q>0$:  $F=Q\,C_L$" if sgn > 0 else r"$Q<0$:  $F=Q\,C_R$"
        txt(ax, 3.6, y + 1.95, lab, 9.5)
    txt(ax, 3.6, -0.2, "hatched = donor cell, red = face being computed", 7.5)


@reg("d_diff", 4.3, 3.3)
def _(f, ax):
    lim(ax, -0.5, 7.5, -1.0, 4.6)
    poly(ax, [(0.6, 0.2), (3.6, 0.2), (3.6, 1.4), (0.6, 1.4)], None, K, lw=0.7)
    poly(ax, [(3.6, 0.2), (6.6, 0.2), (6.6, 1.4), (3.6, 1.4)], None, K, lw=0.7)
    face_v(ax, 3.6, 0.2, 1.4)
    txt(ax, 2.1, 0.8, r"$K_L$", 10)
    txt(ax, 5.1, 0.8, r"$K_R$", 10)
    xs, ys = [2.1, 3.6, 5.1], [3.7, 2.5, 2.0]
    ax.plot(xs, ys, color=K, lw=0.9)
    for x, y, lab in zip(xs, ys, [r"$C_L=50$", r"$C_f$", r"$C_R=30$"]):
        ax.plot(x, y, "o", ms=3, color=K)
        txt(ax, x + 0.15, y + 0.28, lab, 9, ha="left")
    ax.plot([3.6, 3.6], [1.4, 4.1], color=K, lw=0.4, ls=(0, (3, 2)))
    arrow(ax, (2.9, -0.45), (4.3, -0.45), R, lw=1.2, ms=9)
    txt(ax, 3.6, -0.85, r"$F=G\,(C_L-C_R)$, high $\to$ low", 9, R)


@reg("d_top", 4.3, 3.4)
def _(f, ax):
    lim(ax, -1.2, 9.6, -1.4, 5.2)
    for x0, sgn in [(0.0, 1), (5.0, -1)]:
        box3(ax, x0 + 0.4, x0 + 2.4, 0, 1.6, 0.2, 2.2, hidden=False)
        zc = 1.2
        if sgn > 0:
            arrow(ax, P(x0 - 0.5, 0.8, zc), P(x0 + 0.4, 0.8, zc), lw=0.6, ms=6)
            arrow(ax, P(x0 + 2.4, 0.8, zc), P(x0 + 3.6, 0.8, zc), lw=1.4, ms=9)
            arrow(ax, P(x0 + 1.4, 0.8, 3.6), P(x0 + 1.4, 0.8, 2.2), R, lw=1.2, ms=8)
            txt(ax, *P(x0 + 1.4, 0.8, 4.0), r"sinks in, brings $C_{\rm aloft}$", 8, R)
            txt(ax, *P(x0 + 1.4, 0, -0.75), r"$\delta>0$: more out than in", 8.5)
        else:
            arrow(ax, P(x0 - 0.9, 0.8, zc), P(x0 + 0.4, 0.8, zc), lw=1.4, ms=9)
            arrow(ax, P(x0 + 2.4, 0.8, zc), P(x0 + 3.1, 0.8, zc), lw=0.6, ms=6)
            arrow(ax, P(x0 + 1.4, 0.8, 2.2), P(x0 + 1.4, 0.8, 3.6), R, lw=1.2, ms=8)
            txt(ax, *P(x0 + 1.4, 0.8, 4.0), r"rises out, takes $C$", 8, R)
            txt(ax, *P(x0 + 1.4, 0, -0.75), r"$\delta<0$: more in than out", 8.5)


@reg("d_net", 4.3, 3.6)
def _(f, ax):
    s = 2.0
    lim(ax, -2.3, 2 * s + 2.6, -1.4, s + 1.6)
    cell(ax, 0, 0, s, "xxxx", hc="#00000035", lw=0.8)
    ax.plot([s, 2 * s, 2 * s, s], [0, 0, s, s], color=K, lw=0.6, ls=(0, (4, 2)))
    txt(ax, s + s / 2, s * 0.3, "east\nneighbour", 8)
    face_v(ax, 0, 0, s, K, 2.0)
    face_h(ax, 0, 0, s, K, 2.0)
    face_v(ax, s, 0, s, R, 2.0)
    face_h(ax, s, 0, s, R, 2.0)
    arrow(ax, (-0.9, s / 2), (-0.1, s / 2), lw=1.0, ms=8)
    txt(ax, -1.0, s / 2 + 0.35, r"$+F_{\rm W}$", 9.5, ha="right")
    arrow(ax, (s / 2, -0.9), (s / 2, -0.1), lw=1.0, ms=8)
    txt(ax, s / 2 + 0.2, -0.75, r"$+F_{\rm S}$", 9.5, ha="left")
    arrow(ax, (s - 0.4, s * 0.72), (s + 0.4, s * 0.72), R, lw=1.0, ms=8)
    txt(ax, s - 0.15, s * 0.72 + 0.35, r"$-F_{\rm E}$", 9.5, R, ha="right")
    arrow(ax, (s / 2, s + 0.1), (s / 2, s + 0.9), R, lw=1.0, ms=8)
    txt(ax, s / 2 + 0.2, s + 0.75, r"$-F_{\rm N}$", 9.5, R, ha="left")
    txt(ax, s / 2, s / 2 - 0.05, "cell", 9, bbox=dict(fc="white", ec="none", pad=0.5))
    txt(ax, s + 0.15, s * 0.72 + 0.35, r"$+F_{\rm E}$", 9.5, R, ha="left")


@reg("d_dt", 4.3, 3.4)
def _(f, ax):
    s = 2.0
    lim(ax, -2.4, s + 2.6, -1.3, s + 1.6)
    cell(ax, 0, 0, s, "xxxx", hc="#00000035", lw=0.8)
    for p, q, lab, ha, dx, dy in [((s, s / 2), (s + 0.9, s / 2), r"$Q^+_{\rm E}$", "left", 0.95, 0.0),
                                  ((0, s / 2), (-0.9, s / 2), r"$Q^-_{\rm W}$", "right", -0.95, 0.0),
                                  ((s / 2, s), (s / 2, s + 0.9), r"$Q^+_{\rm N}$", "left", 0.15, 0.85),
                                  ((s / 2, 0), (s / 2, -0.9), r"$Q^-_{\rm S}$", "left", 0.15, -0.85)]:
        arrow(ax, p, q, R, lw=1.0, ms=8)
        txt(ax, p[0] + dx, p[1] + dy + 0.3, lab, 9.5, R, ha=ha)
    ax.add_patch(Circle((s / 2, s / 2), 0.22, fill=False, ec=R, lw=1.0))
    ax.add_patch(Circle((s / 2, s / 2), 0.06, color=R))
    txt(ax, s / 2, s / 2 - 0.5, r"$\delta^-$ (up)", 8.5, R, bbox=dict(fc="white", ec="none", pad=0.4))
    txt(ax, s / 2, -1.15, "every route out of the cell, all at its own C", 8)


@reg("d_stencil", 4.3, 3.6)
def _(f, ax):
    s = 1.7
    lim(ax, -0.5, 2 * s + 1.0, -0.9, 2 * s + 0.4)
    vals = {(0, 0): "50", (0, 1): "30", (1, 0): "20", (1, 1): "10"}
    for (j, i), v in vals.items():
        cell(ax, i * s, j * s, s, "xxxx" if (j, i) == (0, 1) else None, R if (j, i) == (0, 1) else K,
             hc="#C8102E70" if (j, i) == (0, 1) else None)
        txt(ax, i * s + s / 2, j * s + s / 2 + 0.25, v, 13, bbox=dict(fc="white", ec="none", pad=0.4))
    arrow(ax, (1.15, 0.45), (2.05, 0.45), R, lw=1.2, ms=8)
    txt(ax, 1.6, 0.72, r"$\times\,0.495$", 9, R, bbox=dict(fc="white", ec="none", pad=0.3))
    txt(ax, 2.2, 0.45, r"$\times\,0.31$ (stays)", 8.5, R, ha="left")
    arrow(ax, (3.05, 2.35), (3.05, 1.45), R, lw=1.2, ms=8)
    txt(ax, 3.15, 1.95, r"$\times\,0.195$", 9, R, ha="left", bbox=dict(fc="white", ec="none", pad=0.3))
    txt(ax, 0.85, 2.3, r"$\times\,0$", 9)
    txt(ax, s, -0.55, r"new SE $=0.495\cdot50+0.31\cdot30+0.195\cdot10=36$", 8.5)


if __name__ == "__main__":
    for n in NEW:
        FIGS[n][0]()
    print(len(NEW), "figures")
