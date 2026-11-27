#!/usr/bin/env python3
"""The additive Gaussian noise channel N_sigma in the Fock basis and the coherent information of a finite-support input, in double precision.

N_sigma is a pure-loss channel followed by a quantum-limited amplifier, N_sigma = A_G o L_eta with eta = 1/(1 + sigma^2) and G = 1 + sigma^2,
whose Kraus operators are known in closed form:
    loss       L[l] = sum_n sqrt(C(n, l) eta^(n-l) (1-eta)^l) |n-l><n|          (l photons lost)
    amplifier  A[k] = sum_n sqrt(C(n+k, k) (G-1)^k / G^(n+k+1)) |n+k><n|        (k photons added)
so that N_sigma(rho) = sum_{l,k} A[k] L[l] rho (A[k] L[l])^T.  For an input rho = sum_r p_r |C_r><C_r| given as the rows P[r] = sqrt(p_r) C_r
of a real (R, L) array P, the purification is |Psi> = sum_r |r>_R |P[r]>, and
    I_c(rho, N_sigma) = S(rho_B) - S(rho_RB),   rho_RB = (1 x N_sigma)(|Psi><Psi|),   rho_B = Tr_R rho_RB = N_sigma(rho)      [bits].
The input is kept on L and the output on D Fock levels, the population lost beyond D (1 - Tr rho_B) is returned alongside (certify.py treats
the cutoff rigorously).
"""
import functools
import math

import numpy as np


def _lchoose(n, k):
    """return log C(n,k)"""
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def entropy_bits(M):
    lam = np.linalg.eigvalsh((M + M.T) / 2)
    lam = lam[lam > 1e-300]
    return float(-np.sum(lam * np.log2(lam)))


class ChannelData:
    """The Kraus matrix elements of N_sigma = A_G o L_eta for inputs on L and outputs on D Fock levels, two tables:
        L[l, n] = <n-l| L[l] |n> = sqrt(C(n, l) eta^(n-l) (1-eta)^l)      n >= l: l of n photons lost, 0 for n < l          (L x L)
        A[m, k] = <m| A[k] |m-k> = sqrt(C(m, k) (G-1)^k / G^(m+1))        m >= k: k photons added, ending at level m, 0 for m < k   (D x D)
    Each element is the square root of a binomial probability.  It is computed as exp(1/2 the sum of the logs of the factors), since the
    binomial coefficient alone overflows and the powers alone underflow in double precision for n ~ 1000, see _lchoose."""

    def __init__(self, s2, L, D):
        eta, G = 1.0 / (1.0 + s2), 1.0 + s2
        self.L = np.zeros((L, L))
        for l in range(L):
            ns = np.arange(l, L)
            self.L[l, l:] = np.exp(0.5 * (np.array([_lchoose(n, l) for n in ns]) + (ns - l) * math.log(eta) + l * math.log(1 - eta)))
        self.A = np.zeros((D, D))
        for k in range(D):
            ms = np.arange(k, D)
            self.A[k:, k] = np.exp(0.5 * (np.array([_lchoose(m, k) for m in ms]) + k * math.log(G - 1) - (ms + 1) * math.log(G)))


def ic_fast(P, cd):
    """I_c [bits], S(B), S(RB) and 1 - Tr rho_B for the input with purification |Psi> = sum_r |r>_R |psi_r>, psi_r[n] = P[r, n], where P is a
    real (R, L) array of unit norm (rows sqrt(p_r) C_r for a mixture of codewords), through the channel data cd (L input, D output levels).

    The channel acts with the Kraus operators A[k] L[l], so rho_RB = sum_{l,k} (1 x A[k] L[l]) |Psi><Psi| (1 x A[k] L[l])^T.  The direct way to
    compute it, with L[l] (L x L) and A[k] (D x L) as explicit matrices, is
        for l in range(L):
            for k in range(D):
                w = np.concatenate([A[k] @ L[l] @ P[r] for r in range(R)])      # (1 x A[k] L[l]) |Psi>, a vector of length R*D
                rhoRB += np.outer(w, w)
    which needs the L + D matrices (gigabytes for L ~ 1000) and L*D outer products of size (R*D)^2.  Here the same sum is organised as
    follows.  L[l] and A[k] have a single non-zero matrix element per column, <n-l|L[l]|n> and <j+k|A[k]|j> (tables cd.L and cd.A), so they are
    applied with those elements directly and no matrix is stored.  For each l, the D vectors A[k] L[l] P[r] (k = 0 .. D-1) are the columns of a
    D x D matrix M[r], so that the sum over k of the outer products is the matrix product M[r] M[s]^T, the block (r, s) of rho_RB before the
    sum over l.  rho_B = Tr_R rho_RB = sum_r rho_RB[r, r] = N(rho)."""
    R, L = P.shape                                                  # R = 2 codewords
    D = cd.A.shape[0]
    rhoRB = np.zeros((R * D, R * D))
    for l in range(L):
        n = np.arange(l, L)                                         # input levels n >= l (fewer than l photons cannot lose l)
        v = np.zeros((R, D))                                        # v[r] = L[l] P[r] on the D output levels
        v[:, n - l] = cd.L[l, n] * P[:, n]                          # (L[l] P[r])[n-l] = <n-l|L[l]|n> P[r, n]
        M = np.zeros((R, D, D))                                     # M[r][:, k] = A[k] L[l] P[r], the r-th piece of w for this (l, k)
        for k in range(D):
            j = np.arange(D - k)                                    # levels j with j + k < D (below the output cutoff)
            M[:, j + k, k] = cd.A[j + k, k] * v[:, j]               # (A[k] L[l] P[r])[j+k] = <j+k|A[k]|j> (L[l] P[r])[j], column k of M[r]
        for r in range(R):
            for s in range(r, R):
                blk = M[r] @ M[s].T                                 # sum over k of (A[k] L[l] P[r])(A[k] L[l] P[s])^T
                rhoRB[r * D:(r + 1) * D, s * D:(s + 1) * D] += blk  # sum over l
                if s != r:
                    rhoRB[s * D:(s + 1) * D, r * D:(r + 1) * D] += blk.T
    rhoB = sum(rhoRB[r * D:(r + 1) * D, r * D:(r + 1) * D] for r in range(R))     # partial trace over R
    SB, SRB = entropy_bits(rhoB), entropy_bits(rhoRB)
    return SB - SRB, SB, SRB, 1.0 - float(np.trace(rhoB))


@functools.lru_cache(maxsize=8)
def channel_data(s2, L, D):
    """ChannelData(s2, L, D), cached: building it takes about a second for L ~ 1000 and the optimiser evaluates many codes at the same (s2, L, D)"""
    return ChannelData(s2, L, D)


def coherent_information(rows, s2, pad=160, lmax=950):
    """I_c of the code with rows [sqrt(p) C_0, sqrt(1-p) C_1] (SqueezedCatCode.rows(), unit total norm) through N_sigma with sigma^2 = s2.
    The input is truncated at L Fock levels, chosen where the population beyond them drops below 1e-13 (plus six levels, at least 12, at most
    lmax), the output at D = L + pad levels.  With the defaults, and codes built on the 1000 levels of SqueezedCatCode.rows(), this is the
    truncation behind every double-precision number of the paper.  Returns dict(Ic, SB, SRB, L, D, lost_in, lost_out, nbar)."""
    rows = np.asarray(rows, dtype=float)
    tail = np.cumsum(np.sum(rows ** 2, axis=0)[::-1])[::-1]          # tail[n] = population on the levels n, n+1, ...
    L = int(np.argmax(tail < 1e-13)) if (tail < 1e-13).any() else rows.shape[1]   # first level with less than 1e-13 beyond it
    L = min(max(L + 6, 12), lmax, rows.shape[1])                     # input cutoff
    lost_in = float(tail[L]) if L < rows.shape[1] else 0.0           # population dropped by the input cutoff
    P = rows[:, :L] / np.linalg.norm(rows[:, :L])                    # the truncated, renormalised input
    D = L + pad                                                      # output cutoff
    Ic, SB, SRB, lost_out = ic_fast(P, channel_data(float(s2), L, D))   # lost_out = 1 - Tr rho_B, output population beyond D
    nbar = float(np.sum(P ** 2 * np.arange(L)))                      # mean photon number of the input
    return dict(Ic=Ic, SB=SB, SRB=SRB, L=L, D=D, lost_in=lost_in, lost_out=lost_out, nbar=nbar)
