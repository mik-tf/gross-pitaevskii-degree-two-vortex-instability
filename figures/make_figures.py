# Draws figures/profile.png, figures/rouche.png, figures/zoom.png, figures/spacing.png
# and intro/figures/split.png, intro/figures/disc.png.
# The curves are floating-point illustrations; the certified numbers are copied from logs/.
# Needs matplotlib, numpy, scipy and the Latin Modern fonts of TeX Live.
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, Rectangle
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
INTRO = os.path.join(ROOT, "intro", "figures")
for f in ("lmroman10-regular.otf", "lmroman10-bold.otf", "lmroman10-italic.otf"):
    p = os.path.join("/usr/share/texmf/fonts/opentype/public/lm", f)
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)
plt.rcParams.update({"font.family": ["Latin Modern Roman", "serif"], "mathtext.fontset": "cm", "font.size": 10,
                     "axes.linewidth": 0.8, "savefig.dpi": 300, "axes.unicode_minus": True})
BLUE, RED, GREY, GOLD = "#1f4e79", "#a02020", "#555555", "#b36b00"

W0 = 0.43897 + 0.00243j
RHO = 0.0015
C_BALL = (0.43939659255855656 + 0.0024280461570040644j, 1.0763e-7)
P_BALL = (0.439396592191827761 + 0.00242804599537156023j, 2.754e-10)
TKK = 0.438969 + 0.002429j
D = [-2.860213320448e-02 - 1.702096372807e-02j, 9.955265316674e-02 + 6.133100802802e-02j,
     2.646501084296e-03 - 3.565864828427e-03j, -6.160953066490e-05 - 5.467118159655e-05j,
     -7.226460010658e-07 + 6.839699180684e-07j]
ASTAR = 0.15309910285953932


def profile():
    """f on [0.5, 14] from the power series at 0 with the certified A*, joined to the tail series."""
    A = ASTAR
    n_max = 26
    c = [A]
    for n in range(1, n_max):
        s = -c[n - 1]
        m = n - 3
        if m >= 0:
            s += sum(c[i] * c[j] * c[m - i - j] for i in range(m + 1) for j in range(m + 1 - i))
        c.append(s / (4 * n * (n + 2)))
    r0 = 0.5
    f0 = sum(c[n] * r0 ** (2 * n + 2) for n in range(n_max))
    d0 = sum((2 * n + 2) * c[n] * r0 ** (2 * n + 1) for n in range(n_max))
    sol = solve_ivp(lambda r, y: [y[1], -y[1] / r + 4 * y[0] / r ** 2 - (1 - y[0] ** 2) * y[0]],
                    (r0, 12), [f0, d0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    return (lambda r: sum(c[n] * r ** (2 * n + 2) for n in range(n_max))), sol.sol


def tail(r):
    return 1 - 2 / r ** 2 - 6 / r ** 4 - 68 / r ** 6 - 1514 / r ** 8


def fig_profile():
    inner, outer = profile()
    ri, ro = np.linspace(0, 0.5, 60), np.linspace(0.5, 12, 1200)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.0))
    ax.axhline(1, color=GREY, lw=0.7, ls=":")
    ax.plot(np.r_[ri, ro], np.r_[inner(ri), outer(ro)[0]], color=BLUE, lw=1.7, label=r"profile $f(r)$")
    rt = np.linspace(3.4, 20, 500)
    ax.plot(rt, 1 - 2 / rt ** 2, color=RED, lw=1.2, ls="--", label=r"$1-2/r^2$")
    ax.set_xlim(0, 20); ax.set_ylim(0, 1.05)
    rr = np.linspace(12, 20, 100)
    ax.plot(rr, tail(rr), color=BLUE, lw=1.7)
    ax.set_xlabel(r"$r$"); ax.set_ylabel(r"$f(r)$"); ax.legend(frameon=False, loc="lower right")
    r = np.linspace(2, 11, 700)
    f = outer(r)[0]
    bx.semilogy(r, 1 - f, color=BLUE, lw=1.7, label=r"$1-f(r)$")
    bx.semilogy(rt, 2 / rt ** 2, color=RED, lw=1.2, ls="--", label=r"$2/r^2$")
    bx.semilogy(rr, 1 - tail(rr), color=BLUE, lw=1.7)
    r2 = np.linspace(11, 12, 20)
    bx.semilogy(r2, 1 - outer(r2)[0], color=BLUE, lw=1.7)
    bx.axvline(14, color=GREY, lw=0.8, ls=":")
    bx.text(14.25, 0.3, "barriers\nfrom $r=14$", color=GREY, fontsize=9, va="center")
    bx.set_xlim(2, 20); bx.set_ylim(3e-3, 1)
    bx.set_xlabel(r"$r$"); bx.set_ylabel(r"distance to $1$"); bx.legend(frameon=False, loc="lower left")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "profile.png")); plt.close(fig)


def disc_axes(ax):
    s = 1e3
    ax.add_patch(Circle((0, 0), RHO * s, fc=BLUE, alpha=0.08, ec="none"))
    ax.add_patch(Circle((0, 0), RHO * s, fc="none", ec=BLUE, lw=1.5))
    ax.add_patch(Rectangle((-1, -1), 2, 2, fc="none", ec=GOLD, lw=1.2, ls="--"))
    z = (C_BALL[0] - W0) * s
    ax.plot(z.real, z.imag, "o", color=RED, ms=5, zorder=5)
    t = (TKK - W0) * s
    ax.plot(t.real, t.imag, "x", color="black", ms=7, mew=1.6, zorder=5)
    ax.set_aspect("equal")
    return z, t


def fig_rouche():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.5))
    z, t = disc_axes(ax)
    ax.annotate(r"$\omega_*$", (z.real, z.imag), xytext=(0.52, 0.16), color=RED, fontsize=12)
    ax.annotate("value of [TKK]", (t.real, t.imag), xytext=(-0.95, 0.16), fontsize=9)
    ax.text(0, 1.18, r"$|\omega-\omega_0|=0.0015$", color=BLUE, ha="center", fontsize=9)
    ax.text(0, -0.9, "winding contour", color=GOLD, ha="center", fontsize=9)
    ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.75, 1.75)
    ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1])
    ax.set_xlabel(r"$10^3\,\mathrm{Re}(\omega-\omega_0)$"); ax.set_ylabel(r"$10^3\,\mathrm{Im}(\omega-\omega_0)$")
    th = np.linspace(0, 2 * np.pi, 800)
    zeta = np.exp(1j * th)
    dv = sum(d * zeta ** k for k, d in enumerate(D))
    bx.plot(dv.real, dv.imag, color=BLUE, lw=1.6)
    s = np.linspace(-1, 1, 200)
    q = 2 / 3
    sq = np.r_[s - 1j, 1 + 1j * s, -s + 1j, -1 - 1j * s] * q
    dv = sum(d * sq ** k for k, d in enumerate(D))
    bx.plot(dv.real, dv.imag, color=GOLD, lw=1.2, ls="--")
    bx.plot(0, 0, "+", color="black", ms=9, mew=1.5)
    bx.annotate("0", (0, 0), xytext=(0.006, 0.006))
    bx.plot(D[0].real, D[0].imag, ".", color=GREY)
    bx.annotate(r"$E(\omega_0)$", (D[0].real, D[0].imag), xytext=(-0.052, -0.036), color=GREY, fontsize=9)
    bx.set_aspect("equal"); bx.set_xlabel(r"$\mathrm{Re}\,E$"); bx.set_ylabel(r"$\mathrm{Im}\,E$")
    bx.set_xticks([-0.1, 0, 0.1]); bx.set_yticks([-0.1, 0, 0.1])
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "rouche.png")); plt.close(fig)


def fig_zoom():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.5))
    c, rc = C_BALL
    p, rp = P_BALL
    s = 1e7
    ax.add_patch(Circle((0, 0), rc * s, fc=BLUE, alpha=0.15, ec="none"))
    ax.add_patch(Circle((0, 0), rc * s, fc="none", ec=BLUE, lw=1.5))
    d = (p - c) * s
    ax.plot(d.real, d.imag, "s", color=RED, ms=4)
    ax.annotate("second enclosure", (d.real, d.imag), xytext=(-0.62, 0.35), color=RED, fontsize=9,
                arrowprops=dict(arrowstyle="-", color=RED, lw=0.8))
    ax.text(0, -0.75, "radius $1.0763\\times10^{-7}$", color=BLUE, ha="center", fontsize=9)
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.set_aspect("equal")
    ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1])
    ax.set_title("first program", fontsize=10)
    ax.set_xlabel(r"$10^7\,\mathrm{Re}(\omega-c_1)$"); ax.set_ylabel(r"$10^7\,\mathrm{Im}(\omega-c_1)$")
    s = 1e10
    bx.set_facecolor("#e3eaf1")
    bx.add_patch(Circle((0, 0), rp * s, fc=RED, alpha=0.2, ec="none"))
    bx.add_patch(Circle((0, 0), rp * s, fc="none", ec=RED, lw=1.5))
    d = (c - p) * s
    bx.plot(d.real, d.imag, "+", color=BLUE, ms=9, mew=1.6)
    bx.annotate("$c_1$", (d.real, d.imag), xytext=(d.real + 0.4, d.imag + 0.4), color=BLUE)
    bx.text(0, 0, "radius\n$2.754\\times10^{-10}$", color=RED, ha="center", va="center", fontsize=9)
    bx.set_xlim(-6.5, 6.5); bx.set_ylim(-6.5, 6.5); bx.set_aspect("equal")
    bx.set_xticks([-5, 0, 5]); bx.set_yticks([-5, 0, 5])
    bx.set_title("second program, magnified 200 times", fontsize=10)
    bx.set_xlabel(r"$10^{10}\,\mathrm{Re}(\omega-c_2)$"); bx.set_ylabel(r"$10^{10}\,\mathrm{Im}(\omega-c_2)$")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "zoom.png")); plt.close(fig)


def fig_spacing():
    rows = re.findall(r"dr=(\S+) omega=(\S+)", open(os.path.join(ROOT, "logs", "fd_replication.txt")).read())
    h = np.array([float(a) for a, b in rows]); w = np.array([float(b) for a, b in rows])
    w0 = C_BALL[0].real
    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    ax.axhline(w0, color=RED, lw=1.4)
    ax.text(0.158, w0 + 0.00022, r"certified $\mathrm{Re}\,\omega_*$", color=RED, ha="right", fontsize=9)
    x = np.linspace(0, 0.17, 100)
    ax.plot(x, w0 + 0.0218 * x, color=GREY, lw=0.9, ls="--")
    ax.plot(h ** 2, w, "o", color=BLUE, ms=5)
    for a, b in zip(h[:3], w[:3]):
        ax.annotate(r"$\Delta r=%g$" % a, (a * a, b), xytext=((-8, 4) if a > 0.15 else (14, -5)), textcoords="offset points", ha=("right" if a > 0.15 else "left"), fontsize=9)
    ax.plot(0, TKK.real, "x", color="black", ms=7, mew=1.6, clip_on=False, zorder=6)
    ax.annotate("extrapolated value of [TKK]", (0, TKK.real), xytext=(0.005, TKK.real - 0.00012), fontsize=9, va="center")
    ax.set_xlim(-0.004, 0.17); ax.set_ylim(0.4384, 0.4433)
    ax.set_xlabel(r"$(\Delta r)^2$"); ax.set_ylabel(r"$\mathrm{Re}\,\omega$")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "spacing.png")); plt.close(fig)


def fig_split():
    """Schematic density of a pair of single vortices at three separations."""
    x = np.linspace(-6, 6, 400)
    X, Y = np.meshgrid(x, x)
    one = lambda a: np.hypot(X - a, Y) / np.sqrt(np.hypot(X - a, Y) ** 2 + 2)
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.6))
    for ax, a, t in zip(axs, (0.0, 0.9, 2.4), ("double vortex", "the core stretches", "two single vortices")):
        ax.imshow((one(a) * one(-a)) ** 2, extent=(-6, 6, -6, 6), cmap="Blues", vmin=0, vmax=1.15, origin="lower")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(t, fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(INTRO, "split.png")); plt.close(fig)


def fig_disc():
    fig, ax = plt.subplots(figsize=(3.9, 3.7))
    s = 1e3
    ax.add_patch(Circle((0, 0), RHO * s, fc=BLUE, alpha=0.08, ec="none"))
    ax.add_patch(Circle((0, 0), RHO * s, fc="none", ec=BLUE, lw=1.5))
    z = (C_BALL[0] - W0) * s; t = (TKK - W0) * s
    ax.plot(z.real, z.imag, "o", color=RED, ms=6); ax.plot(t.real, t.imag, "x", color="black", ms=8, mew=1.6)
    ax.text(z.real, 0.17, "proved", color=RED, ha="center"); ax.text(t.real - 0.1, 0.17, "published", ha="right")
    ax.text(0, -0.85, "exactly one oval tone\nin this disc", color=BLUE, ha="center", fontsize=10)
    ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.7, 1.7); ax.set_aspect("equal")
    ax.set_xticks([-1.03 + 0.06, 0.03, 1.03], ["0.4380", "0.4390", "0.4400"])
    ax.set_yticks([-1.43, -0.43, 0.57, 1.57], ["0.0010", "0.0020", "0.0030", "0.0040"])
    ax.set_xlabel("real part (pitch)"); ax.set_ylabel("imaginary part (growth)")
    fig.tight_layout(); fig.savefig(os.path.join(INTRO, "disc.png")); plt.close(fig)


if __name__ == "__main__":
    fig_profile(); fig_rouche(); fig_zoom(); fig_spacing(); fig_split(); fig_disc()
