#!/usr/bin/env python3
"""The two data files behind Figs. 2 and S1, double-precision coherent information from nsigma_channel.py.

  python3 make_data.py fig2  --procs 8    -> data/data_fig2.csv: the m = 3 codes with p = 1/2 at sigma = 1/sqrt(e) over
                                                       alpha = 0.5 ... 8 (step 0.25) and r = -2 ... 2 (step 0.1), 1271 evaluations,
                                                       about an hour on 8 cores (Fig. 2)
  python3 make_data.py figS1 --procs 8    -> data/data_figS1.csv: I_c(sigma) of the 25 envelope codes ('env00' ...) and the
                                                       six certified codes (SqueezedCatCode.name) of codes.json on sigma = 0.575 ... 0.6325
                                                       (step 0.0025) plus the sigma of every envelope code, 31 x 38 evaluations, a few hours
                                                       on one core (Fig. S1)
"""
import argparse
import csv
import json
import math
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nsigma_channel import coherent_information  # noqa: E402
from squeezed_cat import SqueezedCatCode  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def _one(job):
    """(code id, alpha, r, p, sigma) -> (code id, alpha, r, p, sigma, I_c, L)"""
    cid, a, r, p, sig = job
    f = coherent_information(SqueezedCatCode(a, r, p).rows(), sig * sig)
    return cid, a, r, p, sig, f["Ic"], f["L"]


def run(jobs, procs):
    jobs = sorted(jobs, key=lambda j: -(j[1] ** 2 + math.sinh(j[2]) ** 2))        # expensive ones first
    t0 = time.time()
    print(f"{len(jobs)} evaluations on {procs} processes", flush=True)
    rows = []
    with Pool(procs) as pool:
        for k, row in enumerate(pool.imap_unordered(_one, jobs, chunksize=1)):
            rows.append(row)
            if k % 100 == 0:
                print(f"  {k}/{len(jobs)} done, {time.time() - t0:.0f} s", flush=True)
    return sorted(rows)


def fig2(procs):
    alphas = [round(0.5 + 0.25 * i, 2) for i in range(31)]
    rs = [round(-2.0 + 0.1 * i, 1) for i in range(41)]
    rows = run([("", a, r, 0.5, math.exp(-0.5)) for a in alphas for r in rs], procs)
    path = os.path.join(HERE, "data", "data_fig2.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["alpha", "r", "Ic", "L"])
        for _, a, r, _, _, ic, L in rows:
            w.writerow([f"{a:.2f}", f"{r:+.1f}", f"{ic:+.6e}", L])
    print("wrote", path)


def figS1(procs):
    J = json.load(open(os.path.join(HERE, "codes.json")))
    env = sorted(J["envelope"], key=lambda e: e["sigma"])
    codes = [("env%02d" % k, e["alpha"], e["r"], e["p"]) for k, e in enumerate(env)]
    for c in J["certified"]:
        code = SqueezedCatCode(c["alpha"], c["r"], c["p"])          # exact strings -> floats
        codes.append((code.name, code.alpha, code.r, code.p))
    sigmas = sorted({round(0.575 + 0.0025 * i, 6) for i in range(24)} | {round(e["sigma"], 6) for e in env})
    rows = run([(cid, a, r, p, s) for cid, a, r, p in codes for s in sigmas], procs)
    path = os.path.join(HERE, "data", "data_figS1.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["code", "alpha", "r", "p", "sigma", "Ic", "L"])
        for cid, a, r, p, s, ic, L in rows:
            w.writerow([cid, f"{a:.10g}", f"{r:.10g}", f"{p:.10g}", f"{s:.6f}", f"{ic:.10e}", L])
    print("wrote", path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("which", choices=["fig2", "figS1"])
    ap.add_argument("--procs", type=int, default=4)
    A = ap.parse_args()
    (fig2 if A.which == "fig2" else figS1)(A.procs)
