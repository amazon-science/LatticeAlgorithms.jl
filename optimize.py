#!/usr/bin/env python3
"""Maximise the coherent information of the squeezed cat code (squeezed_cat.py) through N_sigma at one value of sigma: how the codes of
Fig. 1 were found.

Nelder-Mead (scipy, adaptive) on -I_c over x = [alpha, r, logit p], started from a given code (seed 0) and from randomly perturbed copies
of it (seeds 1, 2, ...), the best result being kept.  I_c is evaluated by nsigma_channel.coherent_information (input truncated where the
population beyond a level drops below 1e-13, output at L + 160 levels).  Several starts are needed because Nelder-Mead is local and, near
the positivity frontier, the landscape is a narrow positive basin next to a flat plateau at I_c -> 0^-.  The grid of Fig. 1 was filled by
continuation: each sigma was started from the optimum found at the neighbouring sigma (codes.json 'envelope').

  python3 optimize.py --sigma 0.61 --start 4.25,-1,0.5 --starts 4 --procs 4 --out opt_061.json
  python3 optimize.py --sigma 0.585 --m 2 --start 1.5,-0.35,0.45 --out m2.json        # the m = 2 search of the paper finds nothing positive

Output: a JSON with, for every seed, the optimised code, its I_c, mean photon number, input cutoff, number of function evaluations and run
time.  Minutes for alpha < 5, up to an hour next to the frontier (alpha ~ 10, 600 Fock levels, ~1 s per evaluation).
"""
import argparse
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nsigma_channel as ch  # noqa: E402
from squeezed_cat import SqueezedCatCode  # noqa: E402

AMAX, RMAX = 14.0, 2.0        # search box 0.3 <= alpha <= AMAX, |r| <= RMAX: codes beyond it are not represented on the 1000 Fock levels


def from_x(x, m):
    """the optimiser's parameter vector x = [alpha, r, logit p] -> code"""
    return SqueezedCatCode(x[0], x[1], 1.0 / (1.0 + math.exp(-x[2])), m=m)


def to_x(code):
    return [code.alpha, code.r, math.log(code.p / (1.0 - code.p))]


def value(x, m, s2):
    """(I_c, evaluator result) or (-1, None) outside the box or on failure"""
    if not (0.3 <= x[0] <= AMAX and abs(x[1]) <= RMAX):
        return -1.0, None
    try:
        res = ch.coherent_information(from_x(x, m).rows(), s2)
        return res["Ic"], res
    except Exception:
        return -1.0, None


def run_start(args):
    x0, m, s2, maxiter, seed = args
    x0 = np.array(x0, dtype=float)
    if seed > 0:
        x0 = x0 + np.random.default_rng(seed).normal(0, 1, size=3) * np.array([0.3, 0.08, 0.2])
    t0 = time.time()
    out = minimize(lambda x: -value(x, m, s2)[0], x0, method="Nelder-Mead",
                   options=dict(xatol=1e-5, fatol=1e-14, maxiter=maxiter, maxfev=2 * maxiter, adaptive=True))
    v, res = value(out.x, m, s2)
    code = from_x(out.x, m)
    return dict(seed=seed, Ic=v, alpha=code.alpha, r=code.r, p=code.p, nbar=res["nbar"] if res else None, L=res["L"] if res else None,
                nfev=int(out.nfev), seconds=round(time.time() - t0, 1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sigma", type=float, required=True, help="noise standard deviation")
    ap.add_argument("--m", type=int, default=3)
    ap.add_argument("--start", required=True, help="starting code alpha,r,p")
    ap.add_argument("--starts", type=int, default=2, help="number of Nelder-Mead runs: seed 0 from the start itself, seeds > 0 from perturbed copies")
    ap.add_argument("--maxiter", type=int, default=4000)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    s2 = A.sigma ** 2
    start = SqueezedCatCode(*A.start.split(","), m=A.m)
    print(f"sigma = {A.sigma}: start {start}  I_c = {value(to_x(start), A.m, s2)[0]:+.4e}", flush=True)
    results = []
    with Pool(min(A.procs, A.starts)) as pool:
        for res in pool.imap_unordered(run_start, [(to_x(start), A.m, s2, A.maxiter, seed) for seed in range(A.starts)]):
            results.append(res)
            print(f"  seed {res['seed']}: I_c={res['Ic']:+.4e}  alpha={res['alpha']:.4f} r={res['r']:+.4f} p={res['p']:.4f} "
                  f"nbar={res['nbar'] if res['nbar'] is None else round(res['nbar'], 2)} nfev={res['nfev']} ({res['seconds']:.0f} s)", flush=True)
            json.dump(dict(sigma=A.sigma, m=A.m, results=results), open(A.out, "w"), indent=1)
    best = max(results, key=lambda r: r["Ic"])
    print(f"BEST: I_c = {best['Ic']:+.6e}  {SqueezedCatCode(best['alpha'], best['r'], best['p'], m=A.m)}", flush=True)
