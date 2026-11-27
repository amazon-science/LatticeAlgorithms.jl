#!/usr/bin/env python3
"""Fig. 4 of the paper: the two published upper bounds f_NAJ and f_FKG and the probe bound B_probe of this paper in the high-noise window
sigma in [sqrt(0.4), 1/sqrt(2)].  Closed forms only (bounds.py), no data.

  python3 make_fig4.py   -> fig4.pdf next to this script, plus the numbers quoted in the text (crossing of f_NAJ and
                            f_FKG at sigma = 0.6734; B_probe below both throughout the window).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bounds import SIG_2, b_probe, f_fkg, f_naj  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
C_FKG, C_NAJ, C_PROBE = "tab:orange", "tab:purple", "tab:green"
S_FKG, S_NAJ, S_PROBE = "-.", "--", "-"
LW = 1.7
FS_LAB, FS_TICK, FS_LEG = 9, 8, 6.5
CANVAS = (3.4, 2.45)                                   # same canvas as Fig. 1
AXES_RECT = [0.1720, 0.2438, 0.7680, 0.6621]
X0, X1 = np.sqrt(0.4), SIG_2 + 0.004                   # the window runs slightly past 1/sqrt(2) so that the vertical tails are visible
Y0, Y1 = 1e-3, 1.0

fig = plt.figure(figsize=CANVAS)
a = fig.add_axes(AXES_RECT)
x = np.linspace(X0, X1, 20000)
naj, fkg, probe = f_naj(x), f_fkg(x), b_probe(x)
wall = x < SIG_2                                       # every curve is clipped at the antidegradability point
a.plot(x[wall & (naj > 0)], naj[wall & (naj > 0)], ls=S_NAJ, color=C_NAJ, lw=LW, zorder=3)
a.plot(x[wall], fkg[wall], ls=S_FKG, color=C_FKG, lw=LW, zorder=3)
mp_ = wall & np.isfinite(probe) & (probe > 0)
a.plot(x[mp_], probe[mp_], ls=S_PROBE, color=C_PROBE, lw=LW, zorder=3.4)
a.axvline(SIG_2, color="r", lw=1.2, ls=":", zorder=1.8)
a.set_yscale("log")
a.set_xlim(X0, X1)
a.set_ylim(Y0, Y1)
a.grid(axis="y", alpha=0.25, which="major")
a.set_xticks([0.6400, 0.6600, 0.6800, SIG_2])
a.set_xticklabels(["0.6400", "0.6600", "0.6800", r"$1/\sqrt{2}$"], fontsize=FS_TICK)
for lab, dy in zip(a.get_xticklabels(), [0.0, 0.0, 0.0, 2.4]):     # lift the mathtext label to the baseline of the numerals
    if dy:
        lab.set_y(lab.get_position()[1] + dy / (AXES_RECT[3] * CANVAS[1] * 72))
a.tick_params(axis="y", labelsize=FS_TICK)
a.set_ylabel(r"Upper bound on $Q(\mathcal{N}_\sigma)$", fontsize=FS_LAB)
a.set_xlabel(r"$\sigma$", fontsize=FS_LAB)
handles = [Line2D([], [], color=C_NAJ, lw=LW, ls=S_NAJ, label=r"$f_{\rm NAJ}$"),
           Line2D([], [], color=C_FKG, lw=LW, ls=S_FKG, label=r"$f_{\rm FKG}$"),
           Line2D([], [], color=C_PROBE, lw=LW, ls=S_PROBE, label=r"$B_{\rm probe}$ (this work)")]
a.legend(handles=handles, fontsize=FS_LEG, ncol=1, loc="lower left", bbox_to_anchor=(0.015, 0.015),
         framealpha=0.95, handlelength=2.8, labelspacing=0.25, borderpad=0.35, handletextpad=0.5)
out = os.path.join(HERE, "fig4.pdf")
fig.savefig(out)
print("wrote", out)

xc = brentq(lambda s: f_naj(s) - f_fkg(s), 0.64, 0.70)
print(f"  f_NAJ = f_FKG at sigma = {xc:.6f} (sigma^2 = {xc * xc:.6f}), value {f_naj(xc):.4f}")
print(f"  B_probe below min(f_NAJ, f_FKG) on all {int(np.sum(np.isfinite(probe)))} samples of the window: "
      f"{bool(np.all(probe[np.isfinite(probe)] < np.minimum(naj, fkg)[np.isfinite(probe)]))}")
for s in (X0, np.sqrt(0.45), SIG_2 - 1e-6):
    print(f"  sigma = {s:.6f}: f_NAJ = {f_naj(s):.4f}  f_FKG = {f_fkg(s):.4f}  B_probe = {float(b_probe(np.array([s]))[0]):.4f}")
