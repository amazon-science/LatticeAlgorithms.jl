#!/usr/bin/env python3
"""The squeezed cat codes of the paper, in the Fock basis.

    psi  = D(alpha) S(r) |0>,        D(alpha) = exp[alpha (a^dag - a)],   S(r) = exp[r (a^2 - a^dag^2)/2]
    C_j  = Pi_j psi / ||Pi_j psi||,  Pi_j the projector onto the Fock levels n = j (mod m),   j = 0, 1
    rho  = p |C_0><C_0| + (1 - p) |C_1><C_1|

(alpha > 0, r real; r < 0 stretches each component along its displacement.)  Projecting the primitive onto a residue class is the same as
the rotated superposition (1/m) sum_k e^{-2 pi i j k/m} R(2 pi k/m) psi written in the paper.

    >>> c = SqueezedCatCode(alpha="17/4", r=-1, p=0.5)        # the code highlighted in the text; parameters as numbers or exact strings
    >>> rows = c.rows(L=240)                                  # [sqrt(p) C_0, sqrt(1-p) C_1] on 240 Fock levels, the input of the evaluators
    >>> c.nbar()                                              # mean photon number
    >>> c.name                                                # 'a4.25_r-1_p0.5_m3', the stem of the code's file names

    python3 squeezed_cat.py                                   # evaluates the code alpha = 17/4, r = -1, p = 1/2 at sigma^2 = 46/125
    python3 squeezed_cat.py --alpha 5/2 --r=-3/5 --p 1/2 --s2 0.37                     # parameters exact, fractions or decimals

Only numpy is needed for the states, nsigma_channel.py evaluates the coherent information.
"""
import argparse
import math
from fractions import Fraction

import numpy as np
import nsigma_channel as ch


def primitive(alpha, r, L):
    """Fock amplitudes psi_n, n < L, of D(alpha) S(r) |0> (real alpha, r) by the three-term recursion
    psi_0 = exp(-alpha^2 (1 + tanh r)/2) / sqrt(cosh r),   psi_{n+1} = [alpha e^r psi_n - sqrt(n) sinh r psi_{n-1}] / (sqrt(n+1) cosh r)."""
    psi = np.zeros(L)
    psi[0] = math.exp(-alpha * alpha * (1.0 + math.tanh(r)) / 2.0) / math.sqrt(math.cosh(r))
    if L > 1:
        psi[1] = alpha * math.exp(r) * psi[0] / math.cosh(r)
    for n in range(1, L - 1):
        psi[n + 1] = (alpha * math.exp(r) * psi[n] - math.sqrt(n) * math.sinh(r) * psi[n - 1]) / (math.sqrt(n + 1) * math.cosh(r))
    return psi


class SqueezedCatCode:
    def __init__(self, alpha, r, p, m=3):
        """alpha, r, p as numbers or as exact strings, fractions or decimals ('17/4', '-1', '0.5')"""
        self.alpha, self.r, self.p = (float(Fraction(x)) for x in (alpha, r, p))
        self.m = int(m)

    def codewords(self, L=1000):
        """[C_0, C_1]: normalised real Fock vectors on L levels."""
        psi = primitive(self.alpha, self.r, L)
        n = np.arange(L)
        out = []
        for j in (0, 1):
            v = np.where(n % self.m == j, psi, 0.0)
            out.append(v / np.linalg.norm(v))
        return out

    def rows(self, L=1000):
        """[sqrt(p) C_0, sqrt(1-p) C_1] as a (2, L) array, the input of nsigma_channel.py and certify.py"""
        c0, c1 = self.codewords(L)
        return np.array([math.sqrt(self.p) * c0, math.sqrt(1.0 - self.p) * c1])

    def nbar(self, L=1000):
        rows = self.rows(L)
        return float(np.sum(rows ** 2 * np.arange(L)[None, :]))

    @property
    def name(self):
        """a<alpha>_r<r>_p<p>_m<m>: the stem of the code's file names (certificates, data columns)"""
        return f"a{self.alpha:g}_r{self.r:g}_p{self.p:g}_m{self.m}"

    def __repr__(self):
        return f"SqueezedCatCode(alpha={self.alpha:.6g}, r={self.r:.6g}, p={self.p:.6g}, m={self.m})"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alpha", default="17/4", help="fraction or decimal")
    ap.add_argument("--r", default="-1")
    ap.add_argument("--p", default="1/2")
    ap.add_argument("--m", type=int, default=3)
    ap.add_argument("--s2", type=float, default=46 / 125, help="sigma^2")
    A = ap.parse_args()
    
    code = SqueezedCatCode(A.alpha, A.r, A.p, m=A.m)
    print(code, f"  nbar = {code.nbar():.4f}")
    res = ch.coherent_information(code.rows(), A.s2)
    print(f"sigma^2 = {A.s2:.6f}:  I_c = {res['Ic']:+.6e} bits   (S(B) = {res['SB']:.9f}, S(RB) = {res['SRB']:.9f}; "
          f"{res['L']} input and {res['D']} output levels, population lost to the cutoffs {res['lost_in']:.1e} and {res['lost_out']:.1e})")
    print(f"thermal-state lower bound at this sigma^2: {max(0.0, -math.log2(math.e * A.s2)):+.6e} bits")
