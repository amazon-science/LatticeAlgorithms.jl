#!/usr/bin/env python3
"""Figs. 2 and 3 of the paper, for the m = 3 squeezed cat codes with p = 1/2 at sigma = 1/sqrt(e).

Fig. 2: the coherent information over the (alpha, r) plane, alpha = 0.5 ... 8 (step 0.25), r = -2 ... 2 (step 0.1), on a symmetric-log
        colour scale; data/data_fig2.csv (make_data.py).  The circle, square and diamond mark the three codes of Fig. 3.
Fig. 3: Wigner functions of the input rho, of the codeword difference Delta = |C_0><C_0| - |C_1><C_1| and of its output N_sigma(Delta) for
        alpha = 17/4 and r = -1 (the code highlighted in the text), 0, 6/5.  Computed here in closed form: each component D(alpha e^{i theta_k}) S(r e^{2 i theta_k})|0>
        is a Gaussian wave packet, so the Wigner function of |phi_k><phi_l| is a Gaussian, and the channel is a Gaussian convolution.
        Conventions: x = (a + a^dag)/sqrt2, vacuum variance 1/2, W normalised to 1.

  python3 make_fig2_fig3.py    -> fig2.pdf and fig3.pdf next to this script
"""
import csv
import math
import os

import matplotlib
import numpy as np
from scipy.signal import fftconvolve

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import SymLogNorm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 8})
S2E = 1.0 / math.e
ROWS = [  # (alpha, r, p, sigma^2, half-width of the panels, row label, marker)
    (4.25, -1.0, 0.5, S2E, 13.0, "$r=-1$", "o"),
    (4.25, 0.0, 0.5, S2E, 13.0, "$r=0$", "s"),
    (4.25, 1.2, 0.5, S2E, 16.0, "$r=6/5$", "D"),
]
H = 0.04                     # phase-space grid step
FS_LAB, FS_TICK, FS_LEG = 9, 8, 6.5


# ------------------------------------------------------------------------------------------------ Wigner functions in closed form
def lobe(alpha, r, theta):
    """(N, Gamma, x0, p0) of phi(z) = N exp(-Gamma (z - x0)^2/2 + i p0 z - i x0 p0/2) = D(alpha e^{i theta}) S(r e^{2 i theta}) |0>."""
    e = np.exp(2j * theta)
    gamma = (math.cosh(r) + e * math.sinh(r)) / (math.cosh(r) - e * math.sinh(r))
    norm = math.pi ** -0.25 / np.sqrt(math.cosh(r) - e * math.sinh(r))
    return norm, gamma, math.sqrt(2) * alpha * math.cos(theta), math.sqrt(2) * alpha * math.sin(theta)


def gauss_int(A, B, C):
    """int exp(-A y^2 + B y + C) dy for Re A > 0."""
    return np.sqrt(math.pi / A) * np.exp(B * B / (4 * A) + C)


def overlap(lk, ll):
    """<phi_l | phi_k>."""
    Nk, Gk, xk, pk = lk
    Nl, Gl, xl, pl = ll
    A = (Gk + np.conj(Gl)) / 2
    B = Gk * xk + np.conj(Gl) * xl + 1j * (pk - pl)
    C = -(Gk * xk * xk + np.conj(Gl) * xl * xl) / 2 + 1j * (xl * pl - xk * pk) / 2
    return Nk * np.conj(Nl) * gauss_int(A, B, C)


def cross_wigner(lk, ll, X, P):
    """Wigner function of |phi_k><phi_l| on the grid (X, P): (1/pi) int phi_l^*(x + y) phi_k(x - y) e^{2 i p y} dy."""
    Nk, Gk, xk, pk = lk
    Nl, Gl, xl, pl = ll
    Glc = np.conj(Gl)
    uk, ul = X - xk, X - xl
    A = (Gk + Glc) / 2
    B = Gk * uk - Glc * ul + 1j * (2 * P - pk - pl)
    C = -(Gk * uk * uk + Glc * ul * ul) / 2 + 1j * (pk - pl) * X + 1j * (xl * pl - xk * pk) / 2
    return Nk * np.conj(Nl) / math.pi * gauss_int(A, B, C)


def blur(W, s2, h):
    """The channel N_sigma on a Wigner function: convolution with a Gaussian of variance s2 per quadrature (grid step h)."""
    n = int(math.ceil(6 * math.sqrt(s2) / h))
    t = np.arange(-n, n + 1) * h
    g = np.exp(-(t[:, None] ** 2 + t[None, :] ** 2) / (2 * s2))
    return fftconvolve(W, g / g.sum(), mode="same")


def code_wigner(alpha, r, grid, m=3):
    """Wigner functions of the two codewords C_j = (1/(m sqrt q_j)) sum_k omega^{-jk} phi_k, phi_k = D(alpha e^{i th_k}) S(r e^{2 i th_k})|0>."""
    om = np.exp(2j * math.pi / m)
    comps = [lobe(alpha, r, 2 * math.pi * k / m) for k in range(m)]
    ov = np.array([[overlap(comps[k], comps[l]) for l in range(m)] for k in range(m)])
    q = [sum(om ** (-j * (k - l)) * ov[k, l] for k in range(m) for l in range(m)).real / m ** 2 for j in range(m)]
    X, P = np.meshgrid(grid, grid, indexing="ij")
    Wkl = [[cross_wigner(comps[k], comps[l], X, P) for l in range(m)] for k in range(m)]
    W = []
    for j in (0, 1):
        c = [om ** (-j * k) / (m * math.sqrt(q[j])) for k in range(m)]
        W.append(sum(c[k] * np.conj(c[l]) * Wkl[k][l] for k in range(m) for l in range(m)))
    return W


def row_data(alpha, r, p, s2, xmax):
    """(grid, W_rho, W_Delta, W_{N(Delta)}) for one row of Fig. 3."""
    grid = np.arange(-xmax, xmax + H / 2, H)
    W0, W1 = code_wigner(alpha, r, grid)
    W_rho = (p * W0 + (1 - p) * W1).real
    W_D = (W0 - W1).real
    return grid, W_rho, W_D, blur(W_D, s2, H)


def load_map(path):
    """data/data_fig2.csv -> (alphas, rs, I_c grid with r along the rows)"""
    pts = {(float(r["alpha"]), float(r["r"])): float(r["Ic"]) for r in csv.DictReader(open(path))}
    al = sorted({a for a, _ in pts})
    rs = sorted({r for _, r in pts})
    Z = np.full((len(rs), len(al)), np.nan)
    for (a, r), v in pts.items():
        Z[rs.index(r), al.index(a)] = v
    return np.array(al), np.array(rs), Z


# ------------------------------------------------------------------------------------------------------------------- the figures
def fig2(al, rs, Z):
    fig = plt.figure(figsize=(3.4, 2.75))
    ax = fig.add_axes([0.125, 0.155, 0.625, 0.80])
    vmax = np.nanmax(np.abs(Z))
    norm = SymLogNorm(linthresh=1e-9, linscale=0.5, vmin=-vmax, vmax=vmax, base=10)
    da, dr = al[1] - al[0], rs[1] - rs[0]
    im = ax.pcolormesh(np.r_[al - da / 2, al[-1] + da / 2], np.r_[rs - dr / 2, rs[-1] + dr / 2], Z, cmap="RdBu_r", norm=norm,
                       shading="flat", rasterized=True)
    ax.axhline(0, color="0.35", lw=0.4, ls=":")
    for row in ROWS:
        ax.plot(row[0], row[1], marker=row[6], ms=5, mfc="none", mec="k", mew=0.9)
    ax.set_xlabel(r"$\alpha$", labelpad=1, fontsize=FS_LAB)
    ax.set_ylabel(r"$r$", labelpad=0, fontsize=FS_LAB)
    ax.set_yticks([-2, -1, 0, 1, 2])
    ax.tick_params(labelsize=FS_TICK, length=2)
    cax = fig.add_axes([0.765, 0.155, 0.03, 0.80])
    cb = fig.colorbar(im, cax=cax)
    ks = [-2, -4, -6, -8]
    cb.set_ticks([-(10.0 ** k) for k in ks] + [0.0] + [10.0 ** k for k in ks[::-1]])
    cb.set_ticklabels([rf"$-10^{{{k}}}$" for k in ks] + ["0"] + [rf"$10^{{{k}}}$" for k in ks[::-1]])
    cb.set_label(r"Coherent information $I_{\rm c}$", labelpad=2, fontsize=FS_LAB)
    cb.ax.tick_params(labelsize=FS_TICK, length=2)
    out = os.path.join(HERE, "fig2.pdf")
    fig.savefig(out)
    pos = Z > 0
    print(f"wrote {out}: {Z.size} points, {int(pos.sum())} positive, max {np.nanmax(Z):+.3e}, min {np.nanmin(Z):+.3e}")


def fig3():
    data = [row_data(*row[:5]) for row in ROWS]
    for row, (grid, W_rho, W_D, W_DB) in zip(ROWS, data):
        print(f"alpha={row[0]} r={row[1]:+.2f}: max|W_rho|={np.abs(W_rho).max():.3e} max|W_Delta|={np.abs(W_D).max():.3e} "
              f"max|W_N(Delta)|={np.abs(W_DB).max():.3e}")
    scales = [max(np.abs(d[k]).max() for d in data) for k in (1, 2, 3)]        # one colour scale per column
    fig = plt.figure(figsize=(3.4, 3.7))
    gs = fig.add_gridspec(3, 3, left=0.235, right=0.985, top=0.925, bottom=0.105, wspace=0.10, hspace=0.14)
    col_titles = [r"input $\hat\rho$", r"input $\hat\Delta$", r"output $\mathcal{N}_\sigma(\hat\Delta)$"]
    labels = "abcdefghi"
    for i, (row, (grid, W_rho, W_D, W_DB)) in enumerate(zip(ROWS, data)):
        alpha, r, p, s2, xmax, title, mk = row
        centres = [(math.sqrt(2) * alpha * math.cos(2 * math.pi * k / 3), math.sqrt(2) * alpha * math.sin(2 * math.pi * k / 3)) for k in range(3)]
        for j, (w, v) in enumerate(zip((W_rho, W_D, W_DB), scales)):
            ax = fig.add_subplot(gs[i, j])
            ax.pcolormesh(grid, grid, np.clip(w / v, -1, 1).T, cmap="RdBu_r", vmin=-1, vmax=1, shading="auto", rasterized=True)
            ax.plot([c[0] for c in centres], [c[1] for c in centres], "o", ms=1.5, color="0.25")
            ax.plot(0, 0, "+", color="0.3", ms=4, mew=0.6)
            ax.set_xlim(-xmax, xmax)
            ax.set_ylim(-xmax, xmax)
            ax.set_aspect("equal")
            ax.set_xticks([-10, 0, 10])
            ax.set_yticks([-10, 0, 10])
            ax.tick_params(length=1.8, pad=1.2, labelsize=FS_TICK)
            if j > 0:
                ax.tick_params(labelleft=False)
            if i == 0:
                ax.set_title(col_titles[j], fontsize=FS_LAB, pad=2.5)
            ax.text(0.04, 0.95, f"({labels[3 * i + j]})", transform=ax.transAxes, fontsize=FS_TICK, va="top", ha="left")
            mant, e = f"{np.abs(w).max():.1e}".split("e")
            ax.text(0.96, 0.04, rf"${mant}\times10^{{{int(e)}}}$", transform=ax.transAxes, fontsize=FS_LEG, va="bottom", ha="right")
            if i == 2:
                ax.set_xlabel(r"$x$", labelpad=0.5, fontsize=FS_LAB)
            if j == 0:
                ax.set_ylabel(r"$p$", labelpad=-1, fontsize=FS_LAB)
                ax.text(-0.66, 0.5, title, transform=ax.transAxes, rotation=90, va="center", ha="center", fontsize=FS_LEG + 0.5)
                ax.plot(0.13, 0.08, marker=mk, ms=4.5, mfc="none", mec="k", mew=0.8, transform=ax.transAxes, clip_on=False)
    out = os.path.join(HERE, "fig3.pdf")
    fig.savefig(out)
    print("wrote", out)


if __name__ == "__main__":
    fig2(*load_map(os.path.join(HERE, "data", "data_fig2.csv")))
    fig3()
