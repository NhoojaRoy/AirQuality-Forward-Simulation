import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.patches import Polygon, Rectangle, FancyArrowPatch, Ellipse, Circle

for f in Path("/Users/nhoojaroy/Desktop/AirQuality/Set_Claude/fonts").glob("*.otf"):
    font_manager.fontManager.addfont(f)
plt.rcParams.update({
    "font.family": "CMU Bright", "font.size": 10, "mathtext.fontset": "custom",
    "mathtext.rm": "CMU Bright", "mathtext.it": "CMU Bright:italic", "mathtext.bf": "CMU Bright:bold",
    "hatch.linewidth": 0.35, "axes.unicode_minus": False, "svg.fonttype": "path",
    "lines.linewidth": 0.7, "patch.linewidth": 0.7, "axes.linewidth": 0.6,
})
K, R = "black", "#C8102E"
LW = 0.7
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "fig")
OUT.mkdir(exist_ok=True)
FIGS = {}


def fig(name, w=3.6, h=3.0):
    def deco(fn):
        def run():
            f = plt.figure(figsize=(w, h))
            ax = f.add_axes([0, 0, 1, 1])
            ax.set_axis_off()
            fn(f, ax)
            for ext in ("svg", "png"):
                f.savefig(OUT / f"{name}.{ext}", dpi=450, transparent=True)
            plt.close(f)
        FIGS[name] = (run, w, h)
        return run
    return deco


def arrow(ax, p, q, c=K, lw=LW, ms=7, style="-|>", **kw):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=ms, color=c, lw=lw, shrinkA=0, shrinkB=0, **kw))


def poly(ax, pts, hatch=None, c=K, fill=False, lw=LW, ls="-", z=1, hc=None):
    ax.add_patch(Polygon(pts, closed=True, fill=False, edgecolor=hc or c, hatch=hatch, lw=0, zorder=z))
    ax.add_patch(Polygon(pts, closed=True, fill=False, edgecolor=c, lw=lw, ls=ls, zorder=z + 0.1))


def txt(ax, x, y, s, size=10, c=K, ha="center", va="center", **kw):
    ax.text(x, y, s, fontsize=size, color=c, ha=ha, va=va, **kw)


def lim(ax, x0, x1, y0, y1):
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")


def P(x, y, z, a=0.42, th=np.radians(32)):
    return (x + a * y * np.cos(th), z + a * y * np.sin(th))


def box3(ax, x0, x1, y0, y1, z0, z1, c=K, lw=LW, hidden=True, hatch_front=None, hatch_top=None, hc=None):
    f = [P(x0, y0, z0), P(x1, y0, z0), P(x1, y0, z1), P(x0, y0, z1)]
    t = [P(x0, y0, z1), P(x1, y0, z1), P(x1, y1, z1), P(x0, y1, z1)]
    s = [P(x1, y0, z0), P(x1, y1, z0), P(x1, y1, z1), P(x1, y0, z1)]
    poly(ax, f, hatch_front, c, lw=lw, hc=hc)
    poly(ax, t, hatch_top, c, lw=lw, hc=hc)
    poly(ax, s, None, c, lw=lw)
    if hidden:
        for a, b in [((x0, y1, z0), (x1, y1, z0)), ((x0, y1, z0), (x0, y1, z1)), ((x0, y0, z0), (x0, y1, z0))]:
            ax.plot(*zip(P(*a), P(*b)), color=c, lw=lw * 0.7, ls=(0, (3, 2)))


@fig("problem", 3.8, 3.0)
def _(f, ax):
    lim(ax, -0.3, 7.2, -0.8, 5.0)
    x = np.linspace(0, 5.5, 200)
    g = 0.25 * np.sin(1.3 * x) + 0.15 * np.sin(3.1 * x + 1)
    ground = [P(xi, 0, gi) for xi, gi in zip(x, g)]
    back = [P(xi, 4, gi + 0.1) for xi, gi in zip(x[::-1], g[::-1])]
    poly(ax, ground + back, "/////", hc="#00000055")
    for xi, gi in zip(x[::40], g[::40]):
        ax.plot(*zip(P(xi, 0, gi), P(xi, 4, gi + 0.1)), color=K, lw=0.3)
    top = [P(0, 0, 2.2), P(5.5, 0, 2.2), P(5.5, 4, 2.2), P(0, 4, 2.2)]
    poly(ax, top, None, K, lw=0.6, ls=(0, (4, 2)))
    for xx in (0, 5.5):
        ax.plot(*zip(P(xx, 0, g[0 if xx == 0 else -1]), P(xx, 0, 2.2)), color=K, lw=0.6)
    sx, sy = 1.4, 1.6
    ax.plot(*zip(P(sx, sy, 0.15), P(sx, sy, 0.75)), color=R, lw=1.2)
    for k, s in enumerate([0.35, 0.6, 0.9]):
        cx, cz = P(sx + 0.9 + 0.9 * k, sy, 1.0 + 0.15 * k)
        ax.add_patch(Ellipse((cx, cz), 0.9 + 0.8 * k, 0.4 + 0.25 * k, fill=False, ec=R, lw=0.6))
    arrow(ax, P(0.3, 3.6, 2.7), P(2.3, 3.6, 2.7), lw=0.8)
    txt(ax, *P(1.3, 3.6, 3.15), r"$\vec{u}$")
    a, b = P(5.5, 0, 0.1), P(5.5, 0, 2.2)
    ax.annotate("", (a[0] + 0.25, a[1]), (b[0] + 0.25, b[1]), arrowprops=dict(arrowstyle="<->", lw=0.6, color=K))
    txt(ax, a[0] + 0.5, 1.15, r"$H$")
    txt(ax, *P(sx, sy - 0.3, -0.35), "source", 8, R)
    txt(ax, *P(2.8, 4.2, 2.25), "lid of the mixed layer", 8, va="bottom")


@fig("control_volume", 3.6, 2.8)
def _(f, ax):
    lim(ax, -1.5, 5.6, -0.8, 4.0)
    box3(ax, 0.8, 3.2, 0, 2.2, 0.3, 2.5, hatch_front="xxxx", hc="#00000040")
    zc = 1.4
    arrow(ax, P(-1.1, 1.1, zc), P(0.8, 1.1, zc), lw=0.9)
    arrow(ax, P(3.2, 1.1, zc), P(5.0, 1.1, zc), R, lw=0.9)
    txt(ax, *P(-0.4, 1.1, zc + 0.4), r"$F_x(x)$", 9)
    txt(ax, *P(4.2, 1.1, zc + 0.4), r"$F_x(x+\delta x)$", 9, R)
    arrow(ax, P(2.0, 1.1, 2.5), P(2.0, 1.1, 3.4), lw=0.7)
    txt(ax, *P(2.45, 1.1, 3.25), r"$F_z$", 9)
    txt(ax, *P(2.0, 0, -0.25), r"$\delta x$", 9)
    txt(ax, 1.9, 1.4, r"$\delta V$", 11)


@fig("profile_assume", 3.6, 3.0)
def _(f, ax):
    lim(ax, -0.4, 7.4, -0.7, 5.2)
    z = np.linspace(0, 4.2, 200)
    c = 0.6 + 2.4 * np.exp(-z / 0.9)
    ax.plot([0, 0], [0, 4.6], color=K, lw=0.6)
    ax.plot([0, 3.3], [0, 0], color=K, lw=0.6)
    ax.plot(c, z, color=K, lw=0.8)
    H = 3.6
    C = np.trapezoid(c[z <= H], z[z <= H]) / H
    ax.plot([C, C], [0, H], color=R, lw=0.9)
    ax.fill_betweenx(z[z <= H], c[z <= H], C, where=c[z <= H] > C, facecolor="none", edgecolor="#00000060", hatch="////", lw=0)
    ax.plot([0, 3.2], [H, H], color=K, lw=0.5, ls=(0, (4, 2)))
    txt(ax, -0.25, H, r"$H$", 9, ha="right")
    txt(ax, 3.3, -0.4, r"$c$", 9)
    txt(ax, -0.25, 4.6, r"$z$", 9, ha="right")
    txt(ax, 2.7, 0.55, r"$c(z)$", 9)
    txt(ax, C + 0.12, 2.6, r"$\overline{C}$", 9, R, ha="left")
    x0 = 4.0
    ax.plot([x0, x0], [0, 4.6], color=K, lw=0.6)
    ax.plot([x0, x0 + 3.2], [0, 0], color=K, lw=0.6)
    u = 2.6 * np.log(1 + z / 0.12) / np.log(1 + 4.2 / 0.12)
    ax.plot(x0 + u, z, color=K, lw=0.8)
    zr = 2.2
    ur = 2.6 * np.log(1 + zr / 0.12) / np.log(1 + 4.2 / 0.12)
    ax.plot([x0 + ur, x0 + ur], [0, H], color=R, lw=0.9)
    ax.plot([x0 + ur], [zr], "o", ms=2.5, color=R)
    txt(ax, x0 + ur + 0.12, zr - 0.35, "100 m", 8, R, ha="left")
    txt(ax, x0 + 3.3, -0.4, r"$u$", 9)
    txt(ax, x0 + 1.1, 4.4, r"$u(z)$", 9)


@fig("inversion", 3.6, 3.0)
def _(f, ax):
    lim(ax, -0.4, 7.4, -0.8, 5.0)
    for x0, H, lab, decay in [(0, 3.8, "day", 3.0), (4.0, 1.0, "night", 0.35)]:
        z = np.linspace(0, 4.2, 300)
        c = 0.4 + 2.2 * np.exp(-z / decay) * (1 if decay > 1 else 1.25)
        ax.plot([x0, x0], [0, 4.5], color=K, lw=0.6)
        ax.plot([x0, x0 + 3.0], [0, 0], color=K, lw=0.6)
        ax.plot(x0 + c, z, color=K, lw=0.8)
        m = z <= H
        C = np.trapezoid(c[m], z[m]) / H
        ax.plot([x0 + C, x0 + C], [0, H], color=R, lw=0.9)
        ax.plot([x0, x0 + 2.9], [H, H], color=K, lw=0.5, ls=(0, (4, 2)))
        ax.fill_betweenx(z[m], x0 + c[m], x0 + C, where=c[m] > C, facecolor="none", edgecolor="#00000060", hatch="xxxx", lw=0)
        txt(ax, x0 + 1.5, -0.45, lab, 9)
        txt(ax, x0 - 0.2, H, r"$H$", 9, ha="right")
    txt(ax, 5.6, 1.6, "missed\nsurface peak", 7.5, ha="left", va="bottom")


@fig("valley", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.2, 7.2, -0.9, 4.2)
    x = np.linspace(0, 7, 400)
    terr = 2.6 - 2.1 * np.exp(-((x - 3.5) / 1.1) ** 2) + 0.15 * np.sin(4 * x)
    ax.fill_between(x, -0.3, terr, facecolor="none", edgecolor="#00000070", hatch="/////", lw=0)
    ax.plot(x, terr, color=K, lw=0.8)
    lid = np.full_like(x, 1.9)
    ax.plot(x, lid, color=R, lw=0.8, ls=(0, (4, 2)))
    txt(ax, 6.9, 2.05, "model lid", 8, R, ha="right", va="bottom")
    for xi in (2.6, 3.5, 4.4):
        arrow(ax, (xi - 0.3, 1.25), (xi + 0.3, 1.25), lw=0.6, ms=5)
    txt(ax, 3.5, 1.55, "valley flow", 8)
    ax.annotate("", (0.2, 3.7), (6.8, 3.7), arrowprops=dict(arrowstyle="|-|", lw=0.6, color=K, mutation_scale=3))
    txt(ax, 3.5, 3.95, "one ERA5 cell (about 28 km)", 8)
    txt(ax, 3.5, -0.6, "terrain", 8)


@fig("fv_grid", 3.6, 3.2)
def _(f, ax):
    lim(ax, -0.6, 5.0, -0.7, 4.5)
    n = 4
    for k in range(n + 1):
        ax.plot([0, n], [k, k], color=K, lw=0.6)
        ax.plot([k, k], [0, n], color=K, lw=0.6)
    poly(ax, [(1, 1), (2, 1), (2, 2), (1, 2)], "xxxx", hc="#00000060")
    for j in range(n):
        for i in range(n + 1):
            arrow(ax, (i - 0.16, j + 0.5), (i + 0.16, j + 0.5), lw=0.5, ms=4, c=R if (j == 1 and i in (1, 2)) else K)
    for j in range(n + 1):
        for i in range(n):
            arrow(ax, (i + 0.5, j - 0.16), (i + 0.5, j + 0.16), lw=0.5, ms=4, c=R if (i == 1 and j in (1, 2)) else K)
    for j in range(n):
        for i in range(n):
            ax.plot(i + 0.5, j + 0.5, "o", ms=1.6, color=K)
    txt(ax, 1.5, 1.28, r"$C_{j,i}$", 9, bbox=dict(fc="white", ec="none", pad=0.5))
    txt(ax, 0.5, -0.35, r"$i=0$", 8)
    txt(ax, -0.4, 0.5, r"$j=0$", 8, ha="center")
    ax.annotate("", (3, 4.2), (4, 4.2), arrowprops=dict(arrowstyle="<->", lw=0.5, color=K))
    txt(ax, 3.5, 4.38, r"$h$", 9)
    txt(ax, 4.15, 2.5, r"$U$ on $x$-faces", 8, ha="left")
    txt(ax, 4.15, 2.1, r"$V$ on $y$-faces", 8, ha="left")


@fig("fd_vs_fv", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.3, 7.3, -0.7, 4.0)
    x = np.linspace(0, 7, 400)
    c = 0.5 + 2.6 * np.exp(-((x - 3.3) / 1.2) ** 2)
    ax.plot([0, 7], [0, 0], color=K, lw=0.6)
    for k in range(7):
        m = (x >= k) & (x <= k + 1)
        avg = np.trapezoid(c[m], x[m])
        poly(ax, [(k, 0), (k + 1, 0), (k + 1, avg), (k, avg)], "xxxx", hc="#00000045", lw=0.6)
        ax.plot(k + 0.5, np.interp(k + 0.5, x, c), "o", ms=2.6, color=R, zorder=5)
    ax.plot(x, c, color=K, lw=0.9, zorder=4)
    txt(ax, 6.2, 2.4, "cell means\n(finite volume)", 8, ha="center")
    txt(ax, 6.2, 1.5, "point values", 8, R)
    txt(ax, 3.5, -0.4, r"$x$", 9)


@fig("advection", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.3, 7.3, -0.8, 3.9)
    x = np.linspace(0, 7, 400)
    ax.plot([0, 7], [0, 0], color=K, lw=0.6)
    c0 = 2.6 * np.exp(-((x - 2.0) / 0.55) ** 2)
    c1 = 2.6 * np.exp(-((x - 4.8) / 0.55) ** 2)
    ax.plot(x, c0, color=K, lw=0.9)
    ax.plot(x, c1, color=R, lw=0.9)
    ax.fill_between(x, 0, c0, facecolor="none", edgecolor="#00000045", hatch="////", lw=0)
    arrow(ax, (2.0, 3.0), (4.8, 3.0), lw=0.7)
    txt(ax, 3.4, 3.3, r"$u\,\Delta t$", 9)
    txt(ax, 2.0, -0.4, r"$C(x,t)$", 8)
    txt(ax, 4.8, -0.4, r"$C(x,t+\Delta t)=C(x-u\Delta t,\,t)$", 8, R)


@fig("divergence", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.2, 7.2, -0.6, 4.2)
    for cx, sgn, lab in [(1.8, -1, r"$\nabla\!\cdot\!\vec u<0$"), (5.4, 1, r"$\nabla\!\cdot\!\vec u>0$")]:
        poly(ax, [(cx - 0.8, 1.0), (cx + 0.8, 1.0), (cx + 0.8, 2.6), (cx - 0.8, 2.6)], "xxxx" if sgn < 0 else None, hc="#00000050")
        for d in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            p_out = (cx + 1.5 * d[0], 1.8 + 1.5 * d[1])
            p_in = (cx + 0.9 * d[0], 1.8 + 0.9 * d[1])
            arrow(ax, p_out, p_in, lw=0.7) if sgn < 0 else arrow(ax, p_in, p_out, R, lw=0.7)
        txt(ax, cx, -0.25, lab, 9)
    txt(ax, 1.8, 1.8, "air\npiles up", 7.5)
    txt(ax, 5.4, 1.8, "air\nempties", 7.5)


@fig("diffusion", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.3, 7.3, -0.7, 3.9)
    x = np.linspace(0, 7, 400)
    ax.plot([0, 7], [0, 0], color=K, lw=0.6)
    for s, c, ls in [(0.35, K, "-"), (0.7, K, (0, (4, 2))), (1.2, R, "-")]:
        y = 1.0 / s * np.exp(-((x - 3.5) / s) ** 2 / 2)
        ax.plot(x, y * 1.0, color=c, lw=0.8, ls=ls)
    ax.fill_between(x, 0, 1 / 1.2 * np.exp(-((x - 3.5) / 1.2) ** 2 / 2), facecolor="none", edgecolor="#C8102E55", hatch="////", lw=0)
    txt(ax, 4.15, 2.7, r"$t_1$", 9, ha="left")
    txt(ax, 4.5, 1.15, r"$t_2$", 9, ha="left")
    txt(ax, 5.4, 0.62, r"$t_3$", 9, R, ha="left")
    txt(ax, 3.5, -0.4, r"$\sigma(t)=\sqrt{2Kt}$", 9)


@fig("variables", 3.6, 3.4)
def _(f, ax):
    lim(ax, -1.6, 5.8, -1.2, 5.6)
    box3(ax, 0.6, 3.0, 0, 2.0, 0.4, 2.8, hatch_front=None)
    g = [P(-0.6, -0.3, 0.4), P(4.2, -0.3, 0.4), P(4.2, 2.5, 0.4), P(-0.6, 2.5, 0.4)]
    ax.add_patch(Polygon([P(-0.6, -0.3, 0.4), P(4.2, -0.3, 0.4), P(4.2, -0.3, 0.0), P(-0.6, -0.3, 0.0)], fill=False, hatch="/////", ec="#00000070", lw=0))
    ax.plot(*zip(*[P(-0.6, -0.3, 0.4), P(4.2, -0.3, 0.4)]), color=K, lw=0.6)
    arrow(ax, P(-0.9, 1.0, 1.6), P(0.6, 1.0, 1.6), lw=0.8)
    txt(ax, *P(-0.6, 1.0, 2.0), r"$u$", 9)
    arrow(ax, P(1.8, -0.9, 1.4), P(1.8, 0.0, 1.4), lw=0.8)
    txt(ax, *P(2.1, -0.9, 1.0), r"$v$", 9)
    arrow(ax, P(1.8, 1.0, 3.7), P(1.8, 1.0, 2.8), R, lw=0.8)
    txt(ax, *P(2.35, 1.0, 3.6), r"$w_H,\ C_{\rm aloft}$", 9, R, ha="left")
    arrow(ax, P(1.2, 1.0, 1.2), P(1.2, 1.0, 0.45), lw=0.7)
    txt(ax, *P(0.3, 1.0, 0.9), r"$v_d$", 9)
    arrow(ax, P(2.6, 1.0, 0.45), P(2.6, 1.0, 1.2), R, lw=0.7)
    txt(ax, *P(3.25, 1.0, 0.85), r"$E$", 9, R)
    xs = np.linspace(0, 1.0, 50)
    pts = [P(1.4 + xx, 1.0, 2.0 + 0.08 * np.sin(18 * xx)) for xx in xs]
    ax.plot(*zip(*pts), color=K, lw=0.6)
    txt(ax, *P(1.9, 1.0, 2.45), r"$K$", 9)
    a, b = P(3.0, 0, 0.4), P(3.0, 0, 2.8)
    ax.annotate("", (a[0] + 0.25, a[1]), (b[0] + 0.25, b[1]), arrowprops=dict(arrowstyle="<->", lw=0.5, color=K))
    txt(ax, a[0] + 0.5, 1.6, r"$H$", 9)
    txt(ax, *P(1.8, 0, -0.6), r"$C$ (unknown)", 9)


@fig("domain", 3.6, 2.9)
def _(f, ax):
    lim(ax, -2.6, 2.8, -2.0, 2.4)
    t = np.linspace(0, 2 * np.pi, 400)
    r = 1.5 + 0.25 * np.sin(3 * t) + 0.12 * np.cos(5 * t)
    x, y = r * np.cos(t), r * np.sin(t) * 0.85
    poly(ax, list(zip(x, y)), "xxxx", hc="#00000040", lw=0.8)
    for k in range(0, 400, 50):
        dx, dy = np.gradient(x)[k], np.gradient(y)[k]
        n = np.array([dy, -dx]) / np.hypot(dx, dy)
        arrow(ax, (x[k], y[k]), (x[k] + 0.55 * n[0], y[k] + 0.55 * n[1]), R, lw=0.6, ms=5)
    txt(ax, 0, 0, r"$\Omega$", 13, bbox=dict(fc="white", ec="none", pad=1))
    txt(ax, 1.95, 1.5, r"$\vec n$", 10, R)
    txt(ax, -1.9, -1.55, r"$\partial\Omega$", 10)


@fig("layer_mean", 3.4, 3.0)
def _(f, ax):
    lim(ax, -0.6, 4.6, -0.7, 4.8)
    z = np.linspace(0, 3.6, 200)
    c = 0.5 + 1.0 * z / 3.6 + 1.4 * np.exp(-z / 0.7)
    C = np.trapezoid(c, z) / 3.6
    ax.plot([0, 0], [0, 4.4], color=K, lw=0.6)
    ax.plot([0, 3.6], [0, 0], color=K, lw=0.6)
    ax.fill_betweenx(z, 0, c, facecolor="none", edgecolor="#00000050", hatch="////", lw=0)
    ax.plot(c, z, color=K, lw=0.9)
    poly(ax, [(0, 0), (C, 0), (C, 3.6), (0, 3.6)], None, R, lw=0.9)
    ax.plot([0, 3.4], [3.6, 3.6], color=K, lw=0.5, ls=(0, (4, 2)))
    txt(ax, -0.25, 3.6, r"$H$", 9, ha="right")
    txt(ax, C, -0.4, r"$\overline{C}$", 9, R)
    txt(ax, 1.6, 3.0, r"$c(z)$", 9)
    txt(ax, 4.5, 2.0, "equal areas:\n" + r"$\int_0^H c\,dz=H\overline{C}$", 8, ha="right", va="top")


@fig("ftc", 3.4, 2.7)
def _(f, ax):
    lim(ax, -0.6, 4.8, -0.8, 3.6)
    z = np.linspace(0, 4, 200)
    g = 0.8 + 0.5 * z + 0.6 * np.sin(1.6 * z)
    ax.plot([0, 4.4], [0, 0], color=K, lw=0.6)
    ax.plot([0, 0], [0, 3.4], color=K, lw=0.6)
    ax.plot(z, g, color=K, lw=0.9)
    for zz, lab in [(0.0, r"$g(0)$"), (4.0, r"$g(H)$")]:
        gg = 0.8 + 0.5 * zz + 0.6 * np.sin(1.6 * zz)
        ax.plot([zz], [gg], "o", ms=3, color=R)
        txt(ax, zz + (0.2 if zz == 0 else -0.15), gg + (-0.35 if zz == 0 else 0.3), lab, 9, R, ha="left" if zz == 0 else "right")
    for zz in np.linspace(0.3, 3.7, 7):
        gg = 0.8 + 0.5 * zz + 0.6 * np.sin(1.6 * zz)
        s = 0.5 + 0.96 * np.cos(1.6 * zz)
        ax.plot([zz - 0.18, zz + 0.18], [gg - 0.18 * s, gg + 0.18 * s], color=K, lw=0.5)
    txt(ax, 4.0, -0.35, r"$H$", 9)
    txt(ax, 0.0, -0.35, r"$0$", 9)
    txt(ax, 2.2, -0.55, "only the end values survive", 8)


@fig("column_fluxes", 3.4, 3.0)
def _(f, ax):
    lim(ax, -1.6, 5.4, -1.0, 5.2)
    box3(ax, 0.6, 2.8, 0, 2.0, 0.4, 3.2)
    arrow(ax, P(-1.2, 1.0, 1.8), P(0.6, 1.0, 1.8), lw=0.8)
    arrow(ax, P(2.8, 1.0, 1.8), P(4.4, 1.0, 1.8), lw=0.8)
    txt(ax, *P(-0.4, 1.0, 2.25), r"$H\overline{u}\,\overline{C}$", 8)
    arrow(ax, P(1.7, 1.0, 3.2), P(1.7, 1.0, 4.2), R, lw=0.8)
    txt(ax, *P(2.1, 1.0, 4.0), r"flux at $z=H$", 8, R, ha="left")
    arrow(ax, P(1.7, 1.0, -0.5), P(1.7, 1.0, 0.4), R, lw=0.8)
    txt(ax, *P(2.1, 1.0, -0.4), r"flux at $z=0$", 8, R, ha="left")


@fig("continuity", 3.4, 3.0)
def _(f, ax):
    lim(ax, -1.8, 5.6, -0.8, 5.2)
    box3(ax, 0.6, 2.8, 0, 2.0, 0.4, 3.2, hatch_front="xxxx", hc="#00000035")
    for d in (-1, 1):
        xa = 0.6 if d < 0 else 2.8
        arrow(ax, P(xa, 1.0, 1.8), P(xa + 1.4 * d, 1.0, 1.8), lw=0.8)
    arrow(ax, P(1.7, 1.0, 4.4), P(1.7, 1.0, 3.2), R, lw=0.9)
    txt(ax, *P(2.1, 1.0, 4.2), r"$w_H=-H\,\nabla_h\!\cdot\overline{\vec u}$", 9, R, ha="left")
    txt(ax, *P(1.7, 0, -0.35), r"$\nabla_h\!\cdot\overline{\vec u}>0$  (outflow)", 8)


@fig("ground_top", 3.6, 3.2)
def _(f, ax):
    lim(ax, -0.3, 7.3, -1.0, 5.4)
    ax.fill_between([0, 7], -0.6, 0, facecolor="none", edgecolor="#00000070", hatch="/////", lw=0)
    ax.plot([0, 7], [0, 0], color=K, lw=0.8)
    ax.plot([0, 7], [3.0, 3.0], color=K, lw=0.7, ls=(0, (4, 2)))
    txt(ax, 7.0, 3.12, r"$z=H$", 9, ha="right", va="bottom")
    arrow(ax, (1.6, 4.6), (1.6, 3.1), R, lw=0.9)
    txt(ax, 1.75, 4.3, r"$w_H<0$: brings $C_{\rm aloft}$", 8, R, ha="left")
    arrow(ax, (5.0, 2.9), (5.0, 4.4), lw=0.9)
    txt(ax, 5.15, 4.5, r"$w_H>0$: removes $C$", 8, ha="left")
    arrow(ax, (2.0, 1.4), (2.0, 0.08), lw=0.8)
    txt(ax, 2.15, 0.8, r"$v_d\,C$", 9, ha="left")
    arrow(ax, (4.6, 0.08), (4.6, 1.4), R, lw=0.8)
    txt(ax, 4.75, 0.8, r"$E$", 9, R, ha="left")
    txt(ax, 3.5, 2.2, r"well-mixed layer, $\overline{C}$", 9)


@fig("entrain", 3.6, 3.0)
def _(f, ax):
    lim(ax, -0.4, 7.4, -0.9, 5.0)
    t = np.linspace(0, 7, 400)
    H = 0.6 + 3.0 * np.clip(np.sin((t - 1.0) / 4.4 * np.pi), 0, None) ** 1.2
    ax.plot([0, 7], [0, 0], color=K, lw=0.6)
    ax.plot([0, 0], [0, 4.6], color=K, lw=0.6)
    ax.plot(t, H, color=K, lw=0.9)
    Hmax = np.maximum.accumulate(H)
    after = t > t[np.argmax(H)]
    ax.fill_between(t, H, Hmax, where=after, facecolor="none", edgecolor="#00000070", hatch="xxxx", lw=0)
    ax.fill_between(t, H, H.max() + 0.6, where=~after & (t > 1.2), facecolor="none", edgecolor="#C8102E50", hatch="////", lw=0)
    txt(ax, 6.0, 3.0, "residual\nlayer", 8)
    txt(ax, 2.0, 4.15, r"aloft air, $C_{\rm aloft}$", 8, R)
    txt(ax, 3.4, -0.4, "hour of day", 8)
    txt(ax, -0.2, 4.6, r"$H$", 9, ha="right")
    txt(ax, 1.3, 0.35, "night", 7.5)


@fig("cell_normals", 3.4, 3.0)
def _(f, ax):
    lim(ax, -1.9, 1.9, -1.7, 1.7)
    poly(ax, [(-0.8, -0.8), (0.8, -0.8), (0.8, 0.8), (-0.8, 0.8)], "xxxx", hc="#00000040", lw=0.9)
    for d, lab in [((1, 0), r"$J_{\rm E}$"), ((-1, 0), r"$J_{\rm W}$"), ((0, 1), r"$J_{\rm N}$"), ((0, -1), r"$J_{\rm S}$")]:
        p0 = (0.8 * d[0], 0.8 * d[1])
        arrow(ax, p0, (1.35 * d[0], 1.35 * d[1]), R, lw=0.8)
        txt(ax, 1.62 * d[0] + 0.0, 1.55 * d[1] + (0.0 if d[1] else 0.18), lab, 9)
    txt(ax, 0, 0, r"$\Omega_{j,i}$", 12, bbox=dict(fc="white", ec="none", pad=1))
    txt(ax, 0.98, 0.32, r"$\vec n$", 9, R)


@fig("upwind", 3.6, 2.4)
def _(f, ax):
    lim(ax, -0.4, 7.4, -0.9, 3.6)
    poly(ax, [(0.5, 0.5), (3.5, 0.5), (3.5, 2.5), (0.5, 2.5)], "xxxx", R, hc="#C8102E70", lw=0.9)
    poly(ax, [(3.5, 0.5), (6.5, 0.5), (6.5, 2.5), (3.5, 2.5)], None, K, lw=0.9)
    arrow(ax, (2.9, 1.5), (4.1, 1.5), lw=1.0)
    txt(ax, 3.5, 1.85, r"$Q>0$", 9, bbox=dict(fc="white", ec="none", pad=0.5))
    txt(ax, 2.0, 1.0, r"$C_L$", 10, R, bbox=dict(fc="white", ec="none", pad=0.5))
    txt(ax, 5.0, 1.0, r"$C_R$", 10)
    txt(ax, 3.5, -0.3, r"face $f$:  $C_f=C_L$", 9)
    txt(ax, 2.0, 3.0, "donor (upwind)", 8, R)


@fig("numdiff", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.3, 7.3, -0.8, 3.9)
    n = 140
    x = np.linspace(0, 7, n)
    c = np.where((x > 0.8) & (x < 2.2), 2.6, 0.0)
    ax.plot(x, c, color=K, lw=0.8, drawstyle="steps-mid")
    nu = 0.5
    cc = c.copy()
    for _ in range(int(3.0 / (7 / n) / nu)):
        cc[1:] = cc[1:] - nu * (cc[1:] - cc[:-1])
    ax.plot(x, cc, color=R, lw=0.9)
    ax.fill_between(x, 0, cc, facecolor="none", edgecolor="#C8102E50", hatch="////", lw=0)
    ax.plot([0, 7], [0, 0], color=K, lw=0.6)
    txt(ax, 1.5, 2.95, "exact", 8)
    txt(ax, 3.0, 1.7, "upwind after\nthe same time", 8, R, ha="center")
    arrow(ax, (2.3, 3.3), (4.4, 3.3), lw=0.6)
    txt(ax, 3.35, 3.55, r"$u\,t$", 8)


@fig("harmonic", 3.6, 2.8)
def _(f, ax):
    lim(ax, -0.4, 7.4, -1.0, 4.4)
    poly(ax, [(0.5, 0.2), (3.5, 0.2), (3.5, 1.4), (0.5, 1.4)], "xxxx", hc="#00000040")
    poly(ax, [(3.5, 0.2), (6.5, 0.2), (6.5, 1.4), (3.5, 1.4)], "////", hc="#00000040")
    txt(ax, 2.0, 0.8, r"$K_L$", 10, bbox=dict(fc="white", ec="none", pad=0.5))
    txt(ax, 5.0, 0.8, r"$K_R$", 10, bbox=dict(fc="white", ec="none", pad=0.5))
    xs = [2.0, 3.5, 5.0]
    ys = [3.6, 2.2, 1.8]
    ax.plot(xs, ys, color=R, lw=0.9)
    for xx, yy, lab in zip(xs, ys, [r"$C_L$", r"$C_f$", r"$C_R$"]):
        ax.plot(xx, yy, "o", ms=2.8, color=R)
        txt(ax, xx + 0.15, yy + 0.25, lab, 9, R, ha="left")
    ax.plot([3.5, 3.5], [0.2, 4.0], color=K, lw=0.5, ls=(0, (3, 2)))
    for a, b in [(2.0, 3.5), (3.5, 5.0)]:
        ax.annotate("", (a, -0.35), (b, -0.35), arrowprops=dict(arrowstyle="<->", lw=0.5, color=K))
        txt(ax, (a + b) / 2, -0.7, r"$h/2$", 8)


@fig("cell_budget", 3.6, 3.0)
def _(f, ax):
    lim(ax, -1.8, 5.8, -0.9, 5.2)
    box3(ax, 0.6, 2.8, 0, 2.0, 0.4, 2.8)
    for d in (-1, 1):
        xa = 0.6 if d < 0 else 2.8
        arrow(ax, P(xa, 1.0, 1.6), P(xa + 1.3 * d, 1.0, 1.6), lw=0.8)
    arrow(ax, P(1.7, 1.0, 4.0), P(1.7, 1.0, 2.8), R, lw=0.9)
    txt(ax, *P(2.1, 1.0, 3.9), r"$D=-A\,w_H>0$", 9, R, ha="left")
    txt(ax, *P(1.7, 0, -0.3), r"$\sum$ face outflow $=D$", 8)


@fig("sparsity", 3.2, 3.2)
def _(f, ax):
    nx = ny = 4
    N = nx * ny
    lim(ax, -1.2, N + 0.6, -1.2, N + 0.6)
    poly(ax, [(0, 0), (N, 0), (N, N), (0, N)], None, K, lw=0.6)
    for p in range(N):
        j, i = divmod(p, nx)
        nb = [(j, i - 1), (j, i + 1), (j - 1, i), (j + 1, i)]
        for jj, ii in nb:
            if 0 <= jj < ny and 0 <= ii < nx:
                q = jj * nx + ii
                ax.add_patch(Rectangle((q + 0.12, N - p - 0.88), 0.76, 0.76, fill=False, hatch="xxxxx", ec="#00000080", lw=0.4))
        ax.add_patch(Rectangle((p + 0.12, N - p - 0.88), 0.76, 0.76, fill=False, ec=R, lw=0.9))
    txt(ax, N / 2, -0.6, r"$\mathbf{L}\in\mathbb{R}^{N\times N}$, $N=n_xn_y$", 9)
    txt(ax, N + 0.3, N - 0.5, "", 8)


@fig("euler_exp", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.4, 7.4, -1.4, 3.6)
    t = np.linspace(0, 6.5, 300)
    ax.plot([0, 7], [0, 0], color=K, lw=0.6)
    ax.plot([0, 0], [-1.2, 3.2], color=K, lw=0.6)
    ax.plot(t, 2.8 * np.exp(-0.55 * t), color=K, lw=0.9)
    ax.plot([0, 6.5], [2.8, 2.8 * (1 - 0.55 * 6.5)], color=R, lw=0.8)
    txt(ax, 4.2, 1.15, r"exact: $c\,e^{-k\Delta t}\geq 0$", 8, ha="left")
    txt(ax, 2.4, -0.9, r"Euler: $c(1-k\Delta t)<0$", 8, R, ha="left")
    txt(ax, 6.9, 0.25, r"$\Delta t$", 9)


@fig("stencil", 3.4, 3.0)
def _(f, ax):
    lim(ax, -2.6, 2.6, -2.2, 2.4)
    for dx, dy in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]:
        poly(ax, [(dx * 1.4 - 0.6, dy * 1.4 - 0.6), (dx * 1.4 + 0.6, dy * 1.4 - 0.6), (dx * 1.4 + 0.6, dy * 1.4 + 0.6), (dx * 1.4 - 0.6, dy * 1.4 + 0.6)],
             "xxxx" if (dx, dy) == (0, 0) else None, R if (dx, dy) == (0, 0) else K, hc="#C8102E60" if (dx, dy) == (0, 0) else None)
    txt(ax, 0, 0, r"$1-\Delta t\,r_p$", 8.5, R, bbox=dict(fc="white", ec="none", pad=0.6))
    for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        txt(ax, dx * 1.4, dy * 1.4, r"$\frac{\Delta t}{V}P_{pq}$", 9)
    txt(ax, 0, -2.05, r"every weight $\geq 0$", 9)


@fig("adaptive", 3.6, 2.0)
def _(f, ax):
    lim(ax, -0.3, 7.3, -0.9, 2.2)
    ax.plot([0, 7], [0.5, 0.5], color=K, lw=0.7)
    for x in (0.2, 6.8):
        ax.plot([x, x], [0.2, 1.3], color=R, lw=1.0)
    txt(ax, 0.2, 1.6, r"$t_{\rm out}$", 8, R)
    txt(ax, 6.8, 1.6, r"$t_{\rm out}+T$", 8, R)
    for x in np.linspace(0.2, 6.8, 8):
        ax.plot([x, x], [0.35, 0.65], color=K, lw=0.6)
    txt(ax, 3.5, -0.25, r"$m$ equal steps $\Delta t=\tau/m\leq\Delta t_{\rm allow}$", 8.5)


@fig("telescoping", 3.6, 2.2)
def _(f, ax):
    lim(ax, -0.5, 7.5, -1.0, 2.6)
    for k in range(5):
        poly(ax, [(0.5 + 1.3 * k, 0.4), (1.8 + 1.3 * k, 0.4), (1.8 + 1.3 * k, 1.6), (0.5 + 1.3 * k, 1.6)], None, K, lw=0.7)
    for k in range(6):
        x = 0.5 + 1.3 * k
        c = R if k in (0, 5) else K
        arrow(ax, (x - 0.32, 1.0), (x + 0.32, 1.0), c, lw=0.8 if c == R else 0.6, ms=6)
        if 0 < k < 5:
            txt(ax, x, 2.0, r"$\pm F$", 8)
    txt(ax, 3.75, -0.4, "interior faces cancel; only the red edge fluxes remain", 8)


@fig("bilinear", 3.4, 3.0)
def _(f, ax):
    lim(ax, -0.9, 4.9, -0.9, 4.2)
    poly(ax, [(0, 0), (4, 0), (4, 3.2), (0, 3.2)], None, K, lw=0.7)
    px, py = 1.4, 1.1
    poly(ax, [(px, py), (4, py), (4, 3.2), (px, 3.2)], "xxxx", hc="#00000045", lw=0.4)
    ax.plot([px, px], [0, 3.2], color=K, lw=0.4, ls=(0, (3, 2)))
    ax.plot([0, 4], [py, py], color=K, lw=0.4, ls=(0, (3, 2)))
    for x, y, lab in [(0, 0, r"$f_{00}$"), (4, 0, r"$f_{10}$"), (0, 3.2, r"$f_{01}$"), (4, 3.2, r"$f_{11}$")]:
        ax.plot(x, y, "o", ms=3, color=K)
        txt(ax, x + (-0.35 if x == 0 else 0.35), y + (-0.3 if y == 0 else 0.3), lab, 9)
    ax.plot(px, py, "o", ms=3, color=R)
    txt(ax, px + 0.2, py - 0.25, "face", 8, R, ha="left")
    txt(ax, 2.7, 2.15, r"weight of $f_{00}$", 8, bbox=dict(fc="white", ec="none", pad=0.5))
    txt(ax, 0.7, -0.45, r"$\lambda$", 9)
    txt(ax, -0.4, 0.55, r"$\mu$", 9)


@fig("terrain", 3.6, 2.8)
def _(f, ax):
    lim(ax, -0.2, 7.2, -0.9, 4.4)
    x = np.linspace(0, 7, 400)
    terr = 0.4 + 2.0 * np.exp(-((x - 3.6) / 0.9) ** 2)
    ax.fill_between(x, -0.4, terr, facecolor="none", edgecolor="#00000070", hatch="/////", lw=0)
    ax.plot(x, terr, color=K, lw=0.8)
    ax.plot(x, np.full_like(x, 3.2), color=R, lw=0.8, ls=(0, (4, 2)))
    txt(ax, 0.1, 3.35, "lid", 8, R, ha="left", va="bottom")
    for xi in np.arange(0.5, 7.0, 0.9):
        ti = 0.4 + 2.0 * np.exp(-((xi - 3.6) / 0.9) ** 2)
        D = 3.2 - ti
        L = 0.9 * (2.8 / D) ** 0.6 * 0.5
        zc = ti + D / 2
        arrow(ax, (xi - L / 2, zc), (xi + L / 2, zc), lw=0.6, ms=5)
    ax.annotate("", (5.9, 0.62), (5.9, 3.2), arrowprops=dict(arrowstyle="<->", lw=0.5, color=K))
    txt(ax, 6.05, 1.9, r"$D$", 9, ha="left")
    txt(ax, 3.5, -0.65, r"$\nabla\!\cdot(D\vec u)=0$: thinner column, faster wind", 8)


@fig("multilayer", 3.4, 3.0)
def _(f, ax):
    lim(ax, -1.6, 5.6, -0.8, 5.6)
    zs = [0.4, 1.2, 2.2, 3.4]
    for k in range(3):
        box3(ax, 0.6, 2.8, 0, 2.0, zs[k], zs[k + 1], hidden=False, hatch_front="xxxx" if k == 0 else None, hc="#00000040")
        arrow(ax, P(2.8, 1.0, (zs[k] + zs[k + 1]) / 2), P(2.8 + 0.6 + 0.5 * k, 1.0, (zs[k] + zs[k + 1]) / 2), lw=0.7)
        txt(ax, *P(-0.2, 1.0, (zs[k] + zs[k + 1]) / 2), rf"$C_{k + 1}$", 9)
    arrow(ax, P(1.7, 1.0, 1.0), P(1.7, 1.0, 1.55), R, lw=0.8)
    arrow(ax, P(1.9, 1.0, 1.55), P(1.9, 1.0, 1.0), R, lw=0.8)
    txt(ax, *P(1.8, 0, -0.35), r"$K_z$ exchange between layers", 8, R)


@fig("budget_bar", 3.6, 2.4)
def _(f, ax):
    lim(ax, -0.4, 7.4, -0.8, 3.4)
    ax.add_patch(Rectangle((0.3, 1.9), 6.4, 0.7, fill=False, hatch="xxxx", ec="#00000070", lw=0))
    ax.add_patch(Rectangle((0.3, 1.9), 6.4, 0.7, fill=False, ec=K, lw=0.7))
    ax.add_patch(Rectangle((0.3, 0.6), 0.22, 0.7, fill=False, hatch="////", ec="#C8102E80", lw=0))
    ax.add_patch(Rectangle((0.3, 0.6), 0.22, 0.7, fill=False, ec=R, lw=0.7))
    txt(ax, 0.3, 2.95, "boundary inflow (placeholder values)", 8, ha="left")
    txt(ax, 0.75, 0.95, "local emissions", 8, R, ha="left")
    txt(ax, 3.5, -0.2, "mass entering the domain, ratio about 20–40 : 1", 8)


@fig("decay", 3.6, 2.6)
def _(f, ax):
    lim(ax, -0.4, 7.4, -0.8, 3.9)
    t = np.linspace(0, 6.6, 300)
    ax.plot([0, 7], [0, 0], color=K, lw=0.6)
    ax.plot([0, 0], [0, 3.6], color=K, lw=0.6)
    cs = 1.6
    ax.plot([0, 6.8], [cs, cs], color=K, lw=0.5, ls=(0, (4, 2)))
    ax.plot(t, cs + (3.2 - cs) * np.exp(-0.7 * t), color=K, lw=0.9)
    ax.plot(t, cs * (1 - np.exp(-0.7 * t)), color=R, lw=0.9)
    ax.fill_between(t, cs * (1 - np.exp(-0.7 * t)), cs, facecolor="none", edgecolor="#C8102E50", hatch="////", lw=0)
    txt(ax, 6.9, cs + 0.25, r"$S/k$", 9, ha="right")
    txt(ax, 1.1, 2.75, r"$C_0>S/k$", 8, ha="left")
    txt(ax, 1.5, 0.45, r"$C_0=0$", 8, R, ha="left")
    txt(ax, 6.8, -0.35, r"$t$", 9)
    txt(ax, -0.2, 3.6, r"$C$", 9, ha="right")


if __name__ == "__main__":
    for name, (run, w, h) in FIGS.items():
        run()
    print(len(FIGS), "figures")
