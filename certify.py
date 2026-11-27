#!/usr/bin/env python3
"""Certified enclosure of the coherent information of a squeezed cat code through N_sigma (the certification section of the Supplemental Material), and the
re-verification of a certificate.

    python3 certify.py certify --alpha 5/2 --r=-3/5 --p 1/2 --L 150 --s2 37/100 --D 280 --procs 8     (negative fractions need the = form)
    python3 certify.py check   data/certificates/a2.5_r-0.6_p0.5_m3_s2_37-100.json

certify.  The code of squeezed_cat.py with the given parameters (exact: fractions or decimals) is built on L Fock levels in double precision,
rows [sqrt(p) C_0, sqrt(1-p) C_1].
These doubles, read as exact dyadic rationals, define the certified state (normalised by Z = the sum of their squares) and are stored in the
certificate.  For sigma^2 = p/q every entry of the two retained output blocks of the cutoff-erasure channel T_D o N_sigma (keep the Fock levels below D, send the rest to a flag state),
    P rho_B P  (D x D)    and    (1 x P) rho_RB (1 x P)  (2D x 2D),     P = projector onto the Fock levels n < D,
is a finite sum of rationals times square roots of rationals and is enclosed in outward-rounded interval arithmetic (mpmath.iv, 200 bits),
and so are the two flag terms eps = 1 - Tr[P rho_B P] and F = rho_R - Tr_B[(1 x P) rho_RB (1 x P)].  Eigenvalues: the float eigenvector
matrix of the midpoint matrix is written as a product of Householder reflections H(v) = 1 - 2 v v^T / v^T v with float vectors v, which is
exactly orthogonal, [Q] = H(v_0) ... H(v_{n-1}) and [C] = [Q]^T [A] [Q] are formed in interval arithmetic, and Gershgorin's theorem in group
form (a union of k discs disjoint from the others contains exactly k eigenvalues) encloses every eigenvalue of A.  The entropies follow
from the range of h(x) = -x log2 x over each enclosure, and
    I_c(rho, T_D o N_sigma) = [S(P rho_B P) + h(eps)] - [S((1 x P) rho_RB (1 x P)) + S(F)]
is enclosed two-sidedly.  Its lower end is a lower bound on I_c(rho, N_sigma) by data processing.  Output: the JSON certificate
data/certificates/a<alpha>_r<r>_p<p>_m<m>_s2_<sigma^2>.json with the amplitudes, the eigenvalue enclosures, the flag terms and the entropies.
Minutes (L = 150) to hours (L = 660) on tens of cores.

check.  Re-assembles the inequality from the enclosures stored in a certificate, reading every stored decimal outward so that the result is
again a rigorous enclosure (it does not rebuild [Q] and [C]): the stored amplitudes against squeezed_cat.py, the sums of the eigenvalue
enclosures against the traces, the entropies, the flag terms and I_c, and prints the Table S1 entry (I_c rounded outward to 9 significant
digits).
"""
import argparse
import json
import math
import multiprocessing
import os
import sys
import time
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from fractions import Fraction
from dataclasses import dataclass
from typing import Any

if sys.platform == "darwin":          # fork (the Linux default): the workers inherit the shared data instead of unpickling it, see shared()
    multiprocessing.set_start_method("fork", force=True)
from multiprocessing import Pool  # noqa: E402

import numpy as np  # noqa: E402
from mpmath import iv, mp, mpf  # noqa: E402
from mpmath.ctx_iv import ivmpf  # noqa: E402
from mpmath.libmp import from_rational, mpf_pos, round_ceiling, round_floor  # noqa: E402
from numpy.typing import NDArray  # noqa: E402

PREC = 200
iv.prec = mp.prec = PREC
Interval = ivmpf                      # an interval [lo, hi] of PREC-bit numbers (mpmath.iv)
IvMatrix = NDArray[Any]               # numpy object array of Interval
Pair = list[str]                      # an interval stored in a certificate: [lo, hi] as decimal strings
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from squeezed_cat import SqueezedCatCode  # noqa: E402
T0 = time.time()
# ------------------------------------------------------------------------------------------------- data handed to the worker processes
# The three parallel phases each read a few large objects, tables of big integers or interval matrices with ~10^6 entries, which would be
# far too slow to pickle into every task.  Each phase therefore creates its Pool as
#     Pool(procs, initializer=shared, initargs=(data,))
# with data one of the three classes below, and shared() runs once in every worker process and stores it in W, which the worker function
# of that phase reads.  With the fork start method the data is not even copied, the workers inherit it.


@dataclass
class Tables:
    """the exact ingredients of the output blocks, built by build_rho for the state N / 2^E and sigma^2 = p/q, read by build_worker"""
    N: list[list[int]]              # N[r][n]: the state amplitudes times 2^E, exact integers (exact_state)
    L: int                          # number of input Fock levels
    fact: list[int]                 # fact[n] = n!
    C: list[list[int]]              # C[n][k] = n choose k
    pp: list[int]                   # pp[i] = p^i
    qq: list[int]                   # qq[i] = q^i
    pqp: list[int]                  # pqp[i] = (p + q)^i
    gtab: list[list[Interval]]      # gtab[x][y] = sqrt(min(x, y)! / max(x, y)!), x an input and y an output level: the square root of a
                                    # matrix element (Rnum) is gtab[m][a] gtab[n][b], whether a >= m or a < m
    inv_den: list[Interval]         # inv_den[b] = 1 / (Znum (p + q)^(L + b)): Znum normalises the state, (p + q)^(L + b) is the common
                                    # denominator to which build_worker brings every term of output column b


@dataclass
class Reflections:
    """the Householder factorisation of the float eigenvector matrix, built by enclose_spectrum, read by q_rows_worker"""
    n: int                          # matrix size
    vs: list[list[float] | None]    # vs[k]: the n - k nonzero components (indices k .. n-1) of the k-th Householder vector, None if the
                                    # reflection is the identity
    qprec: int                      # bits at which [Q] is built

@dataclass
class Factors:
    """the two interval matrices of the product [C] = [Q]^T [A] [Q], built by enclose_spectrum, read by c_cols_worker"""
    n: int                          # matrix size, D for rho_B and 2 D for rho_RB
    A: IvMatrix                     # [A]: the n x n interval matrix whose exact eigenvalues are wanted (P rho_B P or (1 x P) rho_RB (1 x P))
    Q: IvMatrix                     # [Q]: n x n interval enclosure of the exactly orthogonal Q built from the Householder reflections, so
                                    # that [Q]^T [A] [Q] encloses a matrix with the same eigenvalues as A that is nearly diagonal

W: Tables | Reflections | Factors   # set in every worker process by shared()


def shared(data: Tables | Reflections | Factors) -> None:
    """Pool initializer: runs once in every worker process and stores the data of the current phase in W"""
    global W
    W = data


def log(msg: str) -> None:
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


# ---------------------------------------------------------------------------------------------------------------- interval helpers
# An Interval (mpmath.iv) is a pair [lo, hi] of PREC-bit numbers that certainly contains the exact value.  Arithmetic on intervals rounds
# outward, so the result of any computation certainly contains the exact result.  For example x = iv.mpf(1) / 3 is
#     [0.33333...331259, 0.33333...334371]   (width 3e-61, both ends written with 64 digits by mpmath)
# and x + x, x * x, iv.sqrt(x), iv.log(x) are again intervals containing the exact 2/3, 1/9, 1/sqrt(3), log(1/3).
# Internally the two ends are stored in x._mpi_ = (lo, hi), each end itself a tuple (sign, mantissa, exponent, bit count) representing the
# number +-mantissa * 2^exponent exactly.  For 1/3:  lo = (0, 5356...7125, -200, 199), i.e. +5356...7125 * 2^-200 with a 199-bit mantissa,
# and hi = (0, 1071...4251, -201, 200).  These raw tuples are plain Python objects, so they are
# what the worker processes send back (interval objects themselves cannot be pickled), and mp.mpf(tuple) turns one into a number again.
# Two directed-rounding primitives from mpmath.libmp act on them: from_rational(p, q, prec, round_floor) is the largest prec-bit number
# <= p/q and with round_ceiling the smallest one >= p/q (ivfrac); mpf_pos(t, prec, round_floor / round_ceiling) re-rounds the number t to
# prec bits in the given direction (used when [Q], built at a higher precision, is brought back to PREC bits without losing containment).
def lo(x: Interval) -> mpf:
    """lower end of the interval x, as a number:  lo(iv.mpf(1) / 3) = 0.33333...331259"""
    return mp.mpf(x._mpi_[0])


def hi(x: Interval) -> mpf:
    """upper end of the interval x, as a number:  hi(iv.mpf(1) / 3) = 0.33333...334371"""
    return mp.mpf(x._mpi_[1])


def ivfrac(fr: Fraction) -> Interval:
    """the exact rational fr (a Fraction) as an interval, the PREC-bit numbers just below and just above it:
    ivfrac(Fraction(1, 3)) = [0.33333...331259, 0.33333...334371],  ivfrac(Fraction(1, 2)) = [0.5, 0.5] (exact in binary)"""
    p, q = fr.numerator, fr.denominator
    return iv.make_mpf((from_rational(p, q, iv.prec, round_floor), from_rational(p, q, iv.prec, round_ceiling)))   # [p/q rounded down, up]


def cut01(x: Interval) -> Interval:
    """x intersected with [0, 1], for quantities known to lie there (eigenvalues of density matrices, eps):
    cut01([-1e-70, 0.2]) = [0, 0.2]"""
    return iv.mpf((max(lo(x), mp.mpf(0)), min(hi(x), mp.mpf(1))))


def contains(x: Interval, y: Interval) -> bool:
    """the interval x contains the interval y:  contains([0, 1], [0.2, 0.3]) = True,  contains([0, 1], [0.5, 1.5]) = False"""
    return lo(x) <= lo(y) and hi(x) >= hi(y)


def overlap(x: Interval, y: Interval) -> bool:
    """the intervals x and y have a common point:  overlap([0, 1], [0.5, 1.5]) = True,  overlap([0, 1], [2, 3]) = False.
    Two enclosures of the same exact quantity must overlap, so this is the consistency test between independent enclosures."""
    return lo(x) <= hi(y) and hi(x) >= lo(y)


def pm(x: Interval, n: int = 12) -> str:
    """the interval x as '[lo, hi]' with n significant digits, for log messages:  pm(iv.mpf(1) / 3, 5) = '[0.33333, 0.33333]'"""
    return "[%s, %s]" % (mp.nstr(lo(x), n), mp.nstr(hi(x), n))


def fmt(x: Interval) -> Pair:
    """the interval x as the pair of decimal strings [lo, hi] stored in the certificate, 40 significant digits rounded to nearest:
    fmt(iv.mpf(1) / 3) = ['0.3333333333333333333333333333333333333333', '0.3333333333333333333333333333333333333333']
    (parse_iv reads them back outward, so no rigour is lost)"""
    return [mp.nstr(lo(x), 40, strip_zeros=False), mp.nstr(hi(x), 40, strip_zeros=False)]


def parse_iv(pair: Pair) -> Interval:
    """[lo, hi] decimal strings -> interval widened by one unit of the last stored digit at each end, so that it certainly contains the
    interval that was written:  parse_iv(['0.25', '0.26']) = [0.24, 0.27],  parse_iv(fmt(x)) contains x for every interval x"""
    def ulp(s: str) -> mpf:
        d = Decimal(s)
        return mp.mpf(0) if d == 0 else mp.mpf(10) ** d.as_tuple().exponent
    a, b = pair
    return iv.mpf((mp.mpf(a) - ulp(a), mp.mpf(b) + ulp(b)))


LN2, INV_E = iv.log(2), 1 / iv.e


def h_iv(t: mpf) -> Interval:
    """h(t) = -t log2 t at the point t, as an interval (the log is rounded outward):  h_iv(1/4) = [0.5, 0.5]"""
    if t == 0:
        return iv.mpf(0)
    T = iv.mpf(t)
    return -T * iv.log(T) / LN2


def h_range(x: Interval) -> Interval:
    """interval enclosing the values h(t) = -t log2 t takes for t in the interval x inside [0, 1].  h increases up to 1/e and decreases after,
    so the range is [min(h(lo), h(hi)), max(h(lo), h(hi))], with the maximum replaced by h(1/e) = 0.5307 when 1/e is inside x:
    h_range([0.1, 0.2]) = [0.3322, 0.4644],  h_range([0.3, 0.5]) = [0.5, 0.5307]"""
    a, b = lo(x), hi(x)
    ha, hb = h_iv(a), h_iv(b)
    # We test if the interval that contains 1/e is overlapped with x. If they do not overlap, 1/e is not in x for sure, and we 
    # use max(hi(ha), hi(hb); If they do, 1/e may or may not be in x, so we use h(1/e) for safety
    hmax = hi(INV_E / LN2) if overlap(x, INV_E) else max(hi(ha), hi(hb))
    return iv.mpf((min(lo(ha), lo(hb)), hmax))


def entropy_bounds(lams: list[Interval]) -> Interval:
    """interval enclosing the entropy sum_i h(lambda_i) [bits] when each eigenvalue lambda_i is only known to lie in the interval lams[i]:
    entropy_bounds([[0.5, 0.5], [0.5, 0.5]]) = [1, 1]"""
    S = iv.mpf(0)
    for x in lams:
        S += h_range(x) # [a, b] + [c, d] = [a + c rounded down, b + d rounded up]
    return S


def eig2(F: list[list[Interval]]) -> list[Interval]:
    """enclosures of the two eigenvalues of the symmetric 2 x 2 interval matrix F, cut to [0, 1], by the closed form
    (a + d)/2 -+ sqrt(((a - d)/2)^2 + b^2):  eig2([[0.5, 0.1], [0.1, 0.5]]) = [[0.4, 0.4], [0.6, 0.6]]"""
    a, d, b = F[0][0], F[1][1], (F[0][1] + F[1][0]) / 2
    half, disc = (a + d) / 2, iv.sqrt(((a - d) / 2) ** 2 + b ** 2)
    return [cut01(half - disc), cut01(half + disc)]


# -------------------------------------------------------------------------------------------------------------------------- the state
def exact_state(P: NDArray[np.float64]) -> dict[str, Any]:
    """the doubles of the (2, L) array P as exact dyadic rationals N[r][a] / 2^E, with Znum = sum of the squares of the N (Z = Znum / 4^E)"""
    fr = [[Fraction(float(x)) for x in row] for row in P] # fr = E exactly
    E = max(f.denominator.bit_length() - 1 for row in fr for f in row)
    N = [[int(f * (1 << E)) for f in row] for row in fr]
    assert all(Fraction(x, 1 << E) == f for row, frow in zip(N, fr) for x, f in zip(row, frow)) # testig N[r][a] = fr[r][a] · 2^E
    return dict(L=P.shape[1], N=N, E=E, Znum=sum(x * x for row in N for x in row))


# ------------------------------------------------------------------------------------------------------- the output blocks
def build_tables(nmax: int) -> tuple[list[int], list[list[int]]]:
    """fact[n] = n! and C[n][k] = n choose k for n, k <= nmax, as exact Python integers (nmax ~ 2000: numbers with thousands of digits).
    Lookup tables rather than math.comb because Rnum needs ~1e11 binomials for the largest certificate and math.comb(1500, 700) takes
    a millisecond, a table lookup under a microsecond.  Filled by Pascal's rule, one big-integer addition per entry (seconds)."""
    fact = [1] * (nmax + 1)
    for i in range(1, nmax + 1):
        fact[i] = fact[i - 1] * i
    C = [[0] * (nmax + 1) for _ in range(nmax + 1)]
    for n in range(nmax + 1):
        C[n][0] = 1
        for k in range(1, n + 1):
            C[n][k] = C[n - 1][k - 1] + (C[n - 1][k] if k <= n - 1 else 0)
    return fact, C


def Rnum(x: int, y: int, j: int, T: Tables) -> int:
    """the integer part of a matrix element of the channel, for j >= 0:
        <x+j| N_sigma(|x><y|) |y+j> = sqrt(x! y! / ((x+j)! (y+j)!)) * Rnum(x, y, j) / (p+q)^(x+y+j+1),
        Rnum(x, y, j) = sum_l (x+j)! (y+j)! / (l! (x-l)! (y-l)! (j+l)!) * p^(j+2l) q^(x+y-2l+1).

    The derivation uses sigma^2 = p/q and the Kraus elements of nsigma_channel.py
    """
    C, fact, pp, qq = T.C, T.fact, T.pp, T.qq # C[n][k] = n choose k, fact[n] = n!, pp[i] = p^i, qq[i] = q^i
    mn = min(x, y)
    S = 0
    for l in range(mn + 1):                 # j! C(j+l, l) C(x+j, x-l) C(y+j, y-l) = (x+j)! (y+j)! / (l! (x-l)! (y-l)! (j+l)!)
        S += C[j + l][l] * C[x + j][x - l] * C[y + j][y - l] * pp[2 * l] * qq[2 * (mn - l)]
    return fact[j] * pp[j] * qq[1 + abs(x - y)] * S          # |x-y| + 2 min(x, y) = x + y


def build_worker(a: int) -> list[tuple[int, int, int, tuple]]:
    """the entries rho_RB[(r, a), (s, b)] of output row a, as (b, r, s, interval) for the columns b <= a (the matrix is symmetric) and
    r, s = 0, 1.  One worker per output level a, run in parallel by build_rho.  The intervals are returned as their raw tuples
    (._mpi_, two integers and an exponent each), since mpmath interval objects cannot be pickled back to the parent process.
        rho_RB[(r, a), (s, b)] = sum_{m - n = a - b} N[r][m] N[s][n] / Znum * <a| N_sigma(|m><n|) |b>,
    only input pairs with the level difference of (a, b) contribute since every A[k] L[l] shifts both sides of |m><n| by the same amount.
    Each term is (exact integer) x (interval enclosing a square root, gtab) / (exact integer), see Rnum; the integers are accumulated
    exactly and divided once, outward, at the end.  Rnum is for j = a - m >= 0; when more photons are lost than added (a < m) the element
    is read off <m| N_sigma(|a><b|) |n>, which is equal because N_sigma is self-dual, N_sigma = N_sigma^dagger (its displacement
    distribution is even)."""
    iv.prec = PREC
    T: Tables = W                                                    # built by build_rho, stored here by shared()
    N, L, gtab, inv_den, pqp = T.N, T.L, T.gtab, T.inv_den, T.pqp
    entries = []
    for b in range(max(0, a - L + 1), a + 1):                        # columns b <= a; for a - b >= L no input pair has this level difference
        d = a - b
        acc = [[iv.mpf(0), iv.mpf(0)], [iv.mpf(0), iv.mpf(0)]]       # acc[r][s] = sum over the input pairs, before the common division
        for m in range(d, L):                                        # input pair (m, n = m - d) with the level difference of (a, b)
            n = m - d
            k = a - m                                                # photons added minus photons lost
            num = Rnum(m, n, k, T) if k >= 0 else Rnum(a, b, -k, T)  # the integer of <a| N(|m><n|) |b>, denominator (p+q)^(m+b+1) either way
            num *= pqp[L - 1 - m]                                    # -> common denominator (p+q)^(L+b) for every m
            gg = gtab[m][a] * gtab[n][b]                             # the square root sqrt(min! / max!) sqrt(min! / max!), an interval
            for r in range(2):
                for s in range(2):
                    coef = N[r][m] * N[s][n] * num                   # the state amplitudes are N / 2^E, the 1 / 4^E is absorbed in Znum
                    if coef:
                        acc[r][s] += iv.mpf(coef) * gg
        for r in range(2):
            for s in range(2):
                entries.append((b, r, s, (acc[r][s] * inv_den[b])._mpi_))   # divide by Znum (p+q)^(L+b), outward
    return entries


def build_rho(st: dict[str, Any], D: int, p: int, q: int, procs: int) -> tuple[IvMatrix, IvMatrix]:
    """interval matrices (1 x P) rho_RB (1 x P) (2D x 2D) and P rho_B P (D x D) for the state st (exact_state) and sigma^2 = p/q"""
    L = st["L"]
    # The size limit of fact, pqp, pp, qq can be determined by tracking the indices in build_worker and Rnum to determine
    # the largest n needed for these variables. If the bounds below are wrong, an IndexError will be raised
    fact, C = build_tables(D - 1)
    pqp = [(p + q) ** i for i in range(L + D)]
    pp=[p ** i for i in range(max(D, 2 * L))]
    qq=[q ** i for i in range(2 * L)]
    tables = Tables(N=st["N"], L=L, fact=fact, C=C, pqp=pqp,
                    pp=pp, qq=qq,
                    gtab=[[iv.sqrt(ivfrac(Fraction(fact[min(x, y)], fact[max(x, y)]))) for y in range(D)] for x in range(L)],
                    inv_den=[ivfrac(Fraction(1, st["Znum"] * pqp[L + b])) for b in range(D)])
    rho = np.full((2 * D, 2 * D), iv.mpf(0), dtype=object)           # the entries the workers do not produce (|a - b| >= L) are 0
    with Pool(procs, initializer=shared, initargs=(tables,)) as pool:
        for a, entries in enumerate(pool.imap(build_worker, range(D), chunksize=1)):     # imap keeps the order of the tasks
            for b, r, s, mpi in entries: # r=0,1, s=0,1.
                rho[r * D + a, s * D + b] = rho[s * D + b, r * D + a] = iv.make_mpf(mpi)
    rhoB = np.empty((D, D), dtype=object)
    for a in range(D):
        for b in range(D):
            rhoB[a, b] = rho[a, b] + rho[D + a, D + b]
    return rho, rhoB


# ----------------------------------------------------------------------------------------------------- the flag terms of T_D
def flag_terms(st: dict[str, Any], rhoRB: IvMatrix, rhoB: IvMatrix, D: int) -> tuple[Interval, Interval, list[list[Interval]]]:
    """eps = 1 - Tr[P rho_B P] and the 2 x 2 block F = rho_R - Tr_B[(1 x P) rho_RB (1 x P)], rho_R exact with (rho_R)_rs = sum_n N_rn N_sn / Znum"""
    trB = iv.mpf(0)
    for a in range(D):
        trB += rhoB[a, a]
    eps = cut01(1 - trB)
    F = [[None, None], [None, None]]
    for r in range(2):
        for s in range(2):
            acc = iv.mpf(0)
            for a in range(D):
                acc += rhoRB[r * D + a, s * D + a]
            F[r][s] = ivfrac(Fraction(sum(st["N"][r][n] * st["N"][s][n] for n in range(st["L"])), st["Znum"])) - acc
    trF = F[0][0] + F[1][1]
    assert overlap(trF, eps), "Tr F and eps disagree"
    return trB, eps, F


# ---------------------------------------------------------------------------------- eigenvalue enclosures: Householder + Gershgorin
def householder_vectors(U: NDArray[np.float64]) -> list[list[float] | None]:
    """Householder QR factorisation of U, U = H(v_0) ... H(v_{n-1}) T with T upper triangular, computed in double precision.  Returns the
    float unit vectors v_0 .. v_{n-1}; v_k is zero on the indices < k and is stored without those zeros, as the list of its n - k
    components on the indices k .. n-1.  Since U is (nearly) orthogonal, T = H(v_{n-1}) ... H(v_0) U is (nearly) orthogonal and upper
    triangular, hence diag(+-1) up to rounding, so Q = H(v_0) ... H(v_{n-1}) equals U up to the signs of its columns and rounding.  Q is
    exactly orthogonal for any real vectors v_k, which is all that the enclosure of the spectrum relies on.

    The algorithm is the textbook one.  The reflection H(v) with v = x - alpha e_0, alpha = -sign(x_0) |x| (x_0 the first component of x),
    maps the vector x onto alpha e_0, i.e. zeroes all of its components but the first.  
    Step k takes x = the part of column k on and below the diagonal of the running matrix A (initially U), builds that v, and applies H(v) 
    to the rows k .. n-1 of A: column k is then zero below the diagonal, and the columns before it are untouched because the reflection acts 
    on the rows >= k only.  After n steps A = T is upper triangular."""
    n = U.shape[0]
    A = np.array(U, dtype=float)
    vs = []
    for k in range(n):
        x = A[k:, k].copy()                                             # column k from the diagonal down, n - k components
        nx = np.linalg.norm(x)                                          
        # v = x - alpha e_0 with alpha = -sign(x_0) |x|, x_0 = x[0] = A[k, k].  The sign of alpha makes v_0 = x_0 + sign(x_0) |x| a sum of
        # two numbers of equal sign, so no cancellation when x ~ e_0.  For x_0 = 0 either sign would do, + is taken.
        v = x.copy()
        v[0] += math.copysign(nx, x[0]) if x[0] != 0 else nx
        nv = np.linalg.norm(v)
        if nv == 0:                                                     # v = 0 iff x = 0 (v_0 = 2 x_0 when the other components vanish): H = identity
            vs.append(None)
            continue
        v = v / nv
        vs.append([float(t) for t in v])
        A[k:, :] -= 2.0 * np.outer(v, v @ A[k:, :])                     # A[k:, :] = H(v) A[k:, :]; column k is now (alpha, 0, ..., 0)
    return vs


def q_rows_worker(rows: list[int]) -> list[list[tuple]]:
    """the rows `rows` of [Q] = H(v_0) ... H(v_{n-1}), in that order, built at qprec bits (the widths grow by ~1.5 per reflection) and
    rounded outward to PREC, as raw interval tuples.  Row c = e_c^T H(v_0) ... H(v_{n-1}): each reflection acts as
    row[k:] -= 2 v (v . row[k:]) / (v . v), with the exact float v and v . v enclosed."""
    R: Reflections = W                                             # built by enclose_spectrum, stored here by shared()
    iv.prec = mp.prec = R.qprec
    n = R.n
    Q = [np.array([iv.mpf(1 if j == c else 0) for j in range(n)], dtype=object) for c in rows]   # rows of the identity, reflected below
    for k, vf in enumerate(R.vs):                                    # numpy object arrays: @, * and - act entrywise on the intervals
        if vf is None:
            continue
        v = np.array([iv.mpf(x) for x in vf], dtype=object)          # the nonzero part of v_k, on the indices k .. n-1
        vv = v @ v
        for row in Q:
            row[k:] -= v * (2 * (v @ row[k:]) / vv)                  # H(v) row = row - 2 v (v . row) / (v . v), only indices >= k change
    return [[(mpf_pos(x._mpi_[0], PREC, round_floor),                # each entry from qprec back to PREC bits: lower end rounded down,
              mpf_pos(x._mpi_[1], PREC, round_ceiling))              # upper end rounded up, so the shorter interval still contains Q
             for x in row] for row in Q]


def c_cols_worker(cols: list[int]) -> list[list[tuple]]:
    """the columns `cols` of [C] = [Q]^T [A] [Q], in that order, as C[:, j] = [Q]^T ([A] [Q][:, j]), raw interval tuples"""
    iv.prec = mp.prec = PREC
    F: Factors = W                                                   # built by enclose_spectrum, stored here by shared()
    A, Q, n = F.A, F.Q, F.n
    out = []
    for j in cols:
        w = []
        for i in range(n):
            s = iv.mpf(0)
            for k in range(n):
                s += A[i, k] * Q[k, j]
            w.append(s)
        col = []
        for i in range(n):
            s = iv.mpf(0)
            for k in range(n):
                s += Q[k, i] * w[k]
            col.append(s._mpi_)
        out.append(col)
    return out


def enclose_spectrum(A: IvMatrix, name: str, procs: int) -> tuple[list[Interval], Interval, dict[str, Any]]:
    """enclosures of all n eigenvalues of the exact symmetric matrix contained entrywise in the interval matrix A, cut to [0, 1], sorted
    by lower end, plus the trace of A and a summary of the Gershgorin groups"""
    n = A.shape[0]
    qprec = max(3 * PREC, PREC + 64 + int(math.ceil(n * math.log2(1.6))))
    Amid = np.array([[float((lo(x) + hi(x)) / 2) for x in row] for row in A])
    wfl, Ufl = np.linalg.eigh((Amid + Amid.T) / 2)
    log("  %s: n = %d, max entry width %.1e, float eigenvalues in [%.2e, %.15f], sum %.15f" %
        (name, n, max(float(hi(x) - lo(x)) for x in A.flat), wfl.min(), wfl.max(), wfl.sum()))
    nchunk = 2 * procs
    chunks = [list(range(n))[j::nchunk] for j in range(nchunk)]
    t0 = time.time()
    Q = np.empty((n, n), dtype=object)
    with Pool(procs, initializer=shared, initargs=(Reflections(n=n, vs=householder_vectors(Ufl), qprec=qprec),)) as pool:
        for rows, res in zip(chunks, pool.imap(q_rows_worker, chunks)):             # imap keeps the order of the chunks
            for c, row in zip(rows, res):
                Q[c] = [iv.make_mpf(m) for m in row]
    log("  %s: [Q] built at %d bits in %.0fs, max entry width %.1e" % (name, qprec, time.time() - t0, max(float(hi(x) - lo(x)) for x in Q.flat)))
    t0 = time.time()
    C = np.empty((n, n), dtype=object)
    with Pool(procs, initializer=shared, initargs=(Factors(n=n, A=A, Q=Q),)) as pool:
        for cols, res in zip(chunks, pool.imap(c_cols_worker, chunks)):
            for j, col in zip(cols, res):
                C[:, j] = [iv.make_mpf(m) for m in col]
    log("  %s: [C] = [Q]^T [A] [Q] formed in %.0fs" % (name, time.time() - t0))
    # Gershgorin discs of the exact C: centre in C_ii, radius >= sum_{j != i} |C_ij|
    radii, disc_lo, disc_hi = [], [], []
    for i in range(n):
        r = iv.mpf(0)
        for j in range(n):
            if j != i:
                r += iv.mpf(max(abs(lo(C[i, j])), abs(hi(C[i, j]))))
        radii.append(iv.mpf(hi(r)))
        disc_lo.append(lo(C[i, i] - radii[i]))
        disc_hi.append(hi(C[i, i] + radii[i]))
    order = sorted(range(n), key=lambda i: disc_lo[i])
    groups, cur, cur_hi = [], [order[0]], disc_hi[order[0]]      # merge overlapping discs into groups whose unions are disjoint
    for i in order[1:]:
        if disc_lo[i] <= cur_hi:
            cur.append(i)
            cur_hi = max(cur_hi, disc_hi[i])
        else:
            groups.append(cur)
            cur, cur_hi = [i], disc_hi[i]
    groups.append(cur)
    lam = []
    for g in groups:                                               # the |g| eigenvalues of a group lie in the union of its discs
        lam += [cut01(iv.mpf((min(disc_lo[i] for i in g), max(disc_hi[i] for i in g))))] * len(g)
    lam.sort(key=lo)
    tr = iv.mpf(0)
    tot = iv.mpf(0)
    for i in range(n):
        tr += A[i, i]
        tot += lam[i]
    assert overlap(tot, tr), "trace not inside the sum of the eigenvalue enclosures"
    summary = dict(n_groups=len(groups), n_isolated=sum(len(g) == 1 for g in groups), largest_group=max(len(g) for g in groups),
                   max_radius=mp.nstr(max(hi(r) for r in radii), 5), qprec=qprec)
    log("  %s: %d Gershgorin groups, %d isolated, largest %d, max radius %s, sum of enclosures %s, trace %s" %
        (name, summary["n_groups"], summary["n_isolated"], summary["largest_group"], summary["max_radius"], pm(tot, 25), pm(tr, 25)))
    return lam, tr, summary


# ------------------------------------------------------------------------------------------------------------------------------ certify
def certify(A: argparse.Namespace) -> None:
    s2 = Fraction(A.s2)
    p, q = s2.numerator, s2.denominator
    code = SqueezedCatCode(A.alpha, A.r, A.p, m=A.m)
    L, D = A.L, A.D
    assert D > L
    P = code.rows(L)                                             # the certified state: these doubles, read as exact rationals
    st = exact_state(P)
    log("certify: %s on L = %d Fock levels, sigma^2 = %d/%d, D = %d output levels, PREC = %d bits, %d processes" % (code, L, p, q, D, PREC, A.procs))
    log("amplitudes N / 2^%d, Z = %.17g, population of the untruncated code beyond level %d: %.1e" %
        (st["E"], st["Znum"] / 4.0 ** st["E"], L, float(np.sum(code.rows(2 * L)[:, L:] ** 2))))
    t0 = time.time()
    rho, rhoB = build_rho(st, D, p, q, A.procs)
    log("output blocks built in %.0fs" % (time.time() - t0))
    trB, eps, F = flag_terms(st, rho, rhoB, D)
    lamF = eig2(F)
    log("flag terms: eps in %s, F eigenvalues in %s and %s" % (pm(eps, 6), pm(lamF[0], 6), pm(lamF[1], 6)))
    lamB, _, gB = enclose_spectrum(rhoB, "rho_B", A.procs)
    lamRB, trRB, gRB = enclose_spectrum(rho, "rho_RB", A.procs)
    SB = entropy_bounds(lamB) + h_range(eps)                     # block diagonal: the entropies add, in interval arithmetic
    SRB = entropy_bounds(lamRB) + entropy_bounds(lamF)
    Ic = SB - SRB
    log("CERTIFIED:  S(T_D(rho_B)) in %s,  S((id x T_D)(rho_RB)) in %s" % (pm(SB, 20), pm(SRB, 20)))
    log("CERTIFIED:  I_c(rho, T_D o N_sigma) in %s bits at sigma^2 = %d/%d, so I_c(rho, N_sigma) >= the lower end" % (pm(Ic, 15), p, q))
    verdict = "POSITIVE: I_c > 0 certified" if lo(Ic) > 0 else "UNDECIDED: the lower end of the enclosure is <= 0"
    log("VERDICT: %s   (%.0fs)" % (verdict, time.time() - T0))
    cert = dict(code=dict(alpha=A.alpha, r=A.r, p=A.p, m=A.m), L=L, s2="%d/%d" % (p, q), D=D, PREC=PREC, amplitudes=P.tolist(),
                eps=fmt(eps), F=[[fmt(F[r][s]) for s in range(2)] for r in range(2)],
                B=dict(n=D, trace=fmt(trB), gershgorin=gB, lam=[fmt(x) for x in lamB]),
                RB=dict(n=2 * D, trace=fmt(trRB), gershgorin=gRB, lam=[fmt(x) for x in lamRB]),
                S_B=fmt(SB), S_RB=fmt(SRB), I_c=fmt(Ic), verdict=verdict, runtime_s=round(time.time() - T0))
    out = A.out or os.path.join(HERE, "data", "certificates", "%s_s2_%d-%d.json" % (code.name, p, q))     # sigma^2 as <numerator>-<denominator>
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    json.dump(cert, open(out, "w"), indent=1)
    log("wrote %s" % out)


# -------------------------------------------------------------------------------------------------------------------------------- check
def outward(x: mpf, sig: int, down: bool) -> str:
    """x > 0 rounded to sig significant digits, downward (down=True) or upward, as a decimal string a.bcd...e-k, for the Table S1 entries:
    outward(0.000390399122333071, 9, True) = '3.90399122e-4',  outward(..., 9, False) = '3.90399123e-4'"""
    d = Decimal(mp.nstr(x, 60))                                      # x as an exact decimal with 60 digits (far more than sig)
    e = d.adjusted()                                                 # exponent of the leading digit, -4 for 0.00039...
    r = d.quantize(Decimal(1).scaleb(e - sig + 1), rounding=ROUND_FLOOR if down else ROUND_CEILING)   # keep sig digits, round down or up
    return "%se%d" % (str(r.scaleb(-e)), e)                          # mantissa with the point after the first digit, then e<exponent>


def check(path: str) -> bool:
    """re-verify a certificate: recompute everything that follows from the stored enclosures and compare, print one line per condition
    and OVERALL: PASS if all hold"""
    J = json.load(open(path))
    p, q = (int(x) for x in J["s2"].split("/"))
    code = SqueezedCatCode(**J["code"])
    print("checking %s  (%s on L = %d Fock levels, sigma^2 = %d/%d, D = %d)" % (path, code, J["L"], p, q, J["D"]))
    conditions = []                                                  # (holds, description)

    # 1. the stored amplitudes are the code of the stated parameters
    P = np.array(J["amplitudes"], dtype=float)
    dev = float(np.abs(P - code.rows(J["L"])).max()) if P.shape == (2, J["L"]) else math.inf
    conditions.append((dev < 1e-12, "the stored amplitudes are this code as built by squeezed_cat.py (largest difference %.1e, floating-point environment)" % dev))

    # 2. the eigenvalue enclosures of each block are consistent with its trace, and give its entropy
    S = {}
    for name in ("B", "RB"):
        lam = [cut01(parse_iv(pair)) for pair in J[name]["lam"]]
        tr = parse_iv(J[name]["trace"])
        tot = iv.mpf(0)
        for x in lam:
            tot += x
        conditions.append((len(lam) == J[name]["n"] and overlap(tot, tr),
                           "%s: %d eigenvalue enclosures, their sum %s contains the trace" % (name, len(lam), pm(tot, 22))))
        S[name] = entropy_bounds(lam)

    # 3. the flag terms agree with each other
    eps = cut01(parse_iv(J["eps"]))
    F = [[parse_iv(pair) for pair in row] for row in J["F"]]
    trF = F[0][0] + F[1][1]
    conditions.append((overlap(trF, eps), "Tr F = %s overlaps eps = %s" % (pm(trF, 6), pm(eps, 6))))

    # 4. the two entropies and I_c recomputed from the enclosures agree with the stored values.  The stored decimals are rounded to 40
    #    significant digits and read back outward, so the recomputed intervals contain the stored ones and agree with them to ~1e-39
    SB = S["B"] + h_range(eps)
    SRB = S["RB"] + entropy_bounds(eig2(F))
    Ic = SB - SRB
    for name, x, stored in (("S(T_D(rho_B))", SB, J["S_B"]), ("S((id x T_D)(rho_RB))", SRB, J["S_RB"]), ("I_c(rho, T_D o N_sigma)", Ic, J["I_c"])):
        y = iv.mpf((mp.mpf(stored[0]), mp.mpf(stored[1])))
        conditions.append((contains(x, y) and lo(y) - lo(x) < 1e-25 and hi(x) - hi(y) < 1e-25,
                           "%s recomputed %s, stored [%s, %s]" % (name, pm(x, 18), stored[0][:20], stored[1][:20])))

    # 5. the result
    conditions.append((lo(Ic) > 0, "I_c(rho, T_D o N_sigma) >= %s > 0 at sigma^2 = %d/%d, hence I_c(rho, N_sigma) >= the same by data processing"
                       % (mp.nstr(lo(Ic), 12), p, q)))

    for holds, description in conditions:
        print(("  PASS  " if holds else "  FAIL  ") + description)
    print("  Table S1 entry (rounded outward to 9 significant digits): [%s, %s]" % (outward(lo(Ic), 9, True), outward(hi(Ic), 9, False)))
    ok = all(holds for holds, _ in conditions)
    print("OVERALL:", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("certify", help="produce a certificate")
    c.add_argument("--alpha", required=True, help="exact, a fraction or a decimal (17/4, 4.25)")
    c.add_argument("--r", required=True)
    c.add_argument("--p", required=True)
    c.add_argument("--m", type=int, default=3)
    c.add_argument("--L", type=int, required=True, help="Fock levels of the input state (population beyond them should be below 1e-15)")
    c.add_argument("--s2", required=True, help="sigma^2, exact: a decimal such as 0.368 or a fraction such as 46/125")
    c.add_argument("--D", type=int, required=True, help="output Fock levels kept, 0 .. D-1 (D > L)")
    c.add_argument("--procs", type=int, default=8)
    c.add_argument("--out", default=None, help="output JSON (default data/certificates/a<alpha>_r<r>_p<p>_m<m>_s2_<sigma^2>.json)")
    k = sub.add_parser("check", help="re-verify certificates")
    k.add_argument("certificates", nargs="+")
    A = ap.parse_args()
    if A.cmd == "certify":
        certify(A)
    else:
        sys.exit(0 if all([check(path) for path in A.certificates]) else 1)
