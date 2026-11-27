#!/usr/bin/env python3
"""Fig. S1 of the Supplemental Material: I_c(sigma) of each of the 25 codes behind the dots of Fig. 1 (thin grey curves), of the six
certified codes of Table S1 (colour), and the dots of Fig. 1 (black).  Data: data/data_figS1.csv (make_data.py).

  python3 make_figS1.py    -> figS1.pdf next to this script
"""
import csv
import json
import math
import os
from collections import defaultdict

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 8})
SIG_E = math.exp(-0.5)
FS_LAB, FS_TICK, FS_LEG = 9, 8, 6.3
CERT_STYLE = {  # SqueezedCatCode.name of the certified codes: (legend label, colour)
    "a2.5_r-0.6_p0.5_m3": (r"$(5/2,\,-3/5)$, $\sigma^2=37/100$", "tab:purple"),
    "a4.25_r-1_p0.5_m3": (r"Eq. (4): $(17/4,\,-1)$, $46/125$", "tab:red"),
    "a4.25_r1.2_p0.5_m3": (r"$(17/4,\,6/5)$, $46/125$", "tab:orange"),
    "a5.02686_r-0.971621_p0.447809_m3": (r"$(5.03,\,-0.97)$, $39/100$", "tab:green"),
    "a7.53703_r-1.1712_p0.458678_m3": (r"$(7.54,\,-1.17)$, $79/200$", "tab:blue"),
    "a10.3222_r-1.3258_p0.466_m3": (r"$(10.32,\,-1.33)$, $159/400$", "tab:cyan"),
}

J = json.load(open(os.path.join(HERE, "codes.json")))
env = sorted(J["envelope"], key=lambda e: e["sigma"])
dots = [e for e in env if e["sigma"] in J["fig1_markers"]]
data = defaultdict(dict)                                   # code id -> {sigma: I_c}
for r in csv.DictReader(open(os.path.join(HERE, "data", "data_figS1.csv"))):
    data[r["code"]][float(r["sigma"])] = float(r["Ic"])

fig = plt.figure(figsize=(3.4, 3.3))
ax = fig.add_axes([0.19, 0.30, 0.79, 0.68])
for k in range(len(env)):                                  # the 25 codes behind the dots, where positive
    cid = "env%02d" % k
    xs = np.array(sorted(data[cid]))
    ys = np.array([data[cid][x] for x in xs])
    ax.plot(xs[ys > 0], ys[ys > 0], "-", color="0.65", lw=0.6, zorder=2)
for cid, (lab, col) in CERT_STYLE.items():                 # the certified codes
    xs = np.array(sorted(data[cid]))
    ys = np.array([data[cid][x] for x in xs])
    ax.plot(xs[ys > 0], ys[ys > 0], "-", color=col, lw=1.1, zorder=3, label=lab)
ax.plot([e["sigma"] for e in dots], [e["Ic"] for e in dots], "o", color="k", ms=4.0, mew=0, zorder=5, label="dots of Fig. 1")
ax.axvline(SIG_E, color="r", lw=0.9, ls="--", zorder=1.5)
ax.set_yscale("log")
ax.set_xlim(0.575, 0.6325)
ax.set_ylim(1e-10, 5e-2)
ax.set_xticks([0.58, 0.59, 0.60, SIG_E, 0.62, 0.63])
ax.set_xticklabels(["0.58", "0.59", "0.60", r"$1/\sqrt{e}$", "0.62", "0.63"], fontsize=FS_TICK)
ax.tick_params(axis="y", labelsize=FS_TICK)
ax.set_xlabel(r"$\sigma$", fontsize=FS_LAB, labelpad=1)
ax.set_ylabel(r"Coherent information $I_{\rm c}$", fontsize=FS_LAB)
ax.grid(axis="y", alpha=0.25)
ax.legend(fontsize=FS_LEG + 0.3, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, handlelength=1.6,
          labelspacing=0.35, columnspacing=1.0, borderpad=0.0, handletextpad=0.5,
          title=r"certified states $(\alpha,\,r)$ at $\sigma^2$", title_fontsize=FS_LEG + 0.3)
out = os.path.join(HERE, "figS1.pdf")
fig.savefig(out, bbox_inches="tight", pad_inches=0.02)
print("wrote", out, "| dots:", len(dots), "| codes:", len(env))
