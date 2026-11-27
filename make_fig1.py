#!/usr/bin/env python3
"""Fig. 1 of the paper: coherent information of the best squeezed cat code found at each sigma (black dots, codes.json 'envelope'),
the thermal lower bound and the two published upper bounds, the probe bound B_probe of this paper (bounds.py), the rules at 1/sqrt(e) and 1/sqrt(2), and the region left unknown.

  python3 make_fig1.py             -> fig1.pdf next to this script
  python3 make_fig1.py --verify    additionally re-evaluates every code of codes.json with nsigma_channel.py (minutes) and prints the deviation
All dots are double-precision values; the certified values of Table S1 are listed in codes.json ('certified').
"""
import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bounds import SIG_2, SIG_E, b_probe, f_fkg, f_naj, thermal  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
C_LB, C_UB, C_PROBE, C_DOTS = "tab:blue", "tab:orange", "tab:green", "k"
FS_LAB, FS_TICK, FS_LEG = 9, 8, 7.3
CANVAS = (3.4, 2.45)
AXES_RECT = [0.2060, 0.2438, 0.7340, 0.6621]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--verify", action="store_true")
A = ap.parse_args()

J = json.load(open(os.path.join(HERE, "codes.json")))
env = sorted(J["envelope"], key=lambda e: e["sigma"])
xe = np.array([e["sigma"] for e in env])
ye = np.array([e["Ic"] for e in env])
dots = [e for e in env if e["sigma"] in J["fig1_markers"]]

if A.verify:
    import nsigma_channel as ch
    from squeezed_cat import SqueezedCatCode
    worst = 0.0
    for e in env:
        v = ch.coherent_information(SqueezedCatCode(e["alpha"], e["r"], e["p"]).rows(), e["sigma"] ** 2)["Ic"]
        dev = abs(v - e["Ic"]) / max(abs(e["Ic"]), 1e-300)
        worst = max(worst, dev)
        print(f"  sigma={e['sigma']:.6f}: stored {e['Ic']:+.6e}  recomputed {v:+.6e}  rel. dev {dev:.1e}")
    print(f"VERIFY: largest relative deviation {worst:.2e}")

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

X0, X1 = 0.5764, SIG_2 + 0.005
Y0, Y1 = 1e-10, 2.0
fig = plt.figure(figsize=CANVAS)
a = fig.add_axes(AXES_RECT)
x = np.linspace(X0, X1, 1600)
lb, ub = thermal(x), np.minimum(f_naj(x), f_fkg(x))
a.plot(x[lb > 0], lb[lb > 0], "-", color=C_LB, lw=1.7, zorder=3)
a.plot(x[ub > 0], ub[ub > 0], "-", color=C_UB, lw=1.7, zorder=3)
br = b_probe(x)
mb = np.isfinite(br) & (br > 0)
a.plot(x[mb], br[mb], "-", color=C_PROBE, lw=1.7, zorder=3.2)

a.plot([e["sigma"] for e in dots], [e["Ic"] for e in dots], "o", color=C_DOTS, ms=4.8, mew=0, zorder=4.1)
print(f"dots at sigma = {[round(e['sigma'], 4) for e in dots]}")

# shaded region: between the best lower bound (thermal, then the envelope of the codes) and B_probe, up to 1/sqrt(2)
env_lo = np.full_like(x, Y0)
inside = (x >= xe.min()) & (x <= xe.max())
env_lo[inside] = np.exp(np.interp(x[inside], xe, np.log(ye)))
grey_lo = np.maximum(np.where(lb > 0, lb, Y0), env_lo)
grey_hi = np.maximum(np.where(np.isfinite(br), br, 0.0), Y0)
a.fill_between(x, grey_lo, grey_hi, where=(x < SIG_2) & (grey_hi > grey_lo), color="0.55", alpha=0.22, lw=0, zorder=1.0)
a.text(0.6565, 1.6e-2, r"$Q(\mathcal{N}_\sigma)$ unknown", fontsize=FS_LEG, ha="center", va="center", zorder=7)

a.axvline(SIG_E, color="r", lw=1.0, ls="--", zorder=1.8)
a.axvline(SIG_2, color="r", lw=1.2, ls=":", zorder=1.8)
a.set_yscale("log")
a.set_xlim(X0, X1)
a.set_ylim(Y0, Y1)
a.grid(axis="y", alpha=0.25, which="major")
ticks = [0.5800, SIG_E, math.sqrt(159 / 400), SIG_2]
a.set_xticks(ticks)
a.set_xticklabels(["0.5800", r"$1/\sqrt{e}$", "0.6304", r"$1/\sqrt{2}$"], fontsize=FS_TICK)
for lab, dy in zip(a.get_xticklabels(), [0.0, 0.9, 0.0, 2.4]):      # lift the mathtext labels to the baseline of the numerals
    if dy:
        lab.set_y(lab.get_position()[1] + dy / (AXES_RECT[3] * CANVAS[1] * 72))
a.tick_params(axis="y", labelsize=FS_TICK)
a.set_ylabel(r"Coherent information $I_{\rm c}$", fontsize=FS_LAB)
a.set_xlabel(r"$\sigma$", fontsize=FS_LAB)
a.set_title("squeezed cat codes", fontsize=FS_LAB)
handles = [Line2D([], [], color=C_DOTS, lw=0, marker="o", ms=4.8, mew=0, label="best state explored\nat each $\\sigma$"),
           Line2D([], [], color=C_LB, lw=1.7, label="lower bound, Eq. (2)"),
           Line2D([], [], color=C_UB, lw=1.7, label="upper bound, Eq. (2)"),
           Line2D([], [], color=C_PROBE, lw=1.7, label="$B_{\\rm probe}$ (this work)")]
a.legend(handles=handles, fontsize=FS_LEG, ncol=1, loc="lower left", bbox_to_anchor=(0.40, 0.10),
         framealpha=0.95, handlelength=1.5, labelspacing=0.2, borderpad=0.3, handletextpad=0.4)
out = os.path.join(HERE, "fig1.pdf")
fig.savefig(out)
print("wrote", out)
