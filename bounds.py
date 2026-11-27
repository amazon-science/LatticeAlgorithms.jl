"""Closed-form bounds on Q(N_sigma) drawn in Figs. 1 and 4 (sigma = noise standard deviation per quadrature, bits). All functions take numpy
arrays of sigma and return the bound without the [.]_+ clipping. f_naj and b_probe are NaN at sigma >= 1/sqrt(2), where N_sigma is
antidegradable and both bounds are zero.
"""
import math

import numpy as np
from numpy.typing import ArrayLike, NDArray

SIG_E: float = math.exp(-0.5)      # 1/sqrt(e): zero of the thermal bound
SIG_2: float = 1 / math.sqrt(2)    # 1/sqrt(2): antidegradability point


def g(x: ArrayLike) -> NDArray[np.float64]:
    """
    g(x) = (x + 1) log2(x + 1) - x log2 x
    """
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    m = x > 1e-300
    out[m] = (x[m] + 1) * np.log2(x[m] + 1) - x[m] * np.log2(x[m])
    return out


def thermal(s: ArrayLike) -> NDArray[np.float64]:
    """
    lower bound from thermal input (Holevo-Werner)
    """
    return np.log2(1 / (np.e * np.asarray(s, float) ** 2))


def f_naj(s: ArrayLike) -> NDArray[np.float64]:
    """
    upper bound from Noh-Albert-Jiang, for sigma < 1/sqrt(2)
    """
    s = np.asarray(s, float)
    out = np.full_like(s, np.nan)
    m = s < SIG_2
    out[m] = np.log2((1 - s[m] ** 2) / s[m] ** 2)
    return out


def f_fkg(s: ArrayLike) -> NDArray[np.float64]:
    """
    upper bound from Fanizza-Kianvash-Giovannetti
    """
    s2 = np.asarray(s, float) ** 2
    return -np.log2(np.e * s2) + 2 * g((np.sqrt(1 + s2 ** 2) - 1) / 2)


def b_probe(s: ArrayLike) -> NDArray[np.float64]:
    """
    upper bound from this paper, for sigma < 1/sqrt(2)
    """
    s = np.asarray(s, float)
    out = np.full_like(s, np.nan)
    m = s < SIG_2
    M = (1 - 4 * s[m] ** 4) ** -0.5
    out[m] = g((M - 1) / 2) - np.log2(np.e * s[m] ** 2 * M)
    return out
