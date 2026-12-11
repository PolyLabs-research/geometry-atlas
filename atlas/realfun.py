"""Tools for stop 31: Takagi's and Weierstrass's functions on exact grids, variation by critical points, Minkowski's
question-mark function, discrete Legendre transforms, the arithmetic-geometric mean, Thomae's function.
"""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
from scipy.optimize import brentq


# ---------------------------------------------------------------- nowhere differentiable functions
def takagi_dyadic(m):
    """4^m times T(k/2^m) for k = 0 .. 2^m, as whole numbers (exact)."""
    k = np.arange(2 ** m + 1, dtype=np.int64)
    total = np.zeros_like(k)
    for n in range(m):
        r = (k << n) % (1 << m)
        total += np.minimum(r, (1 << m) - r) << (m - n)
    return total


def takagi(x, terms=60):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    for n in range(terms):
        y = x * 2.0 ** n
        out += np.abs(y - np.rint(y)) / 2.0 ** n
    return out


def weierstrass_grid(K):
    """sum of 2^-n cos(3^n pi x) at x = j/3^K, j = 0 .. 3^K (terms with n >= K summed exactly)."""
    N = 3 ** K
    j = np.arange(N + 1, dtype=np.int64)
    out = np.zeros(N + 1)
    for n in range(K):
        out += 0.5 ** n * np.cos(math.pi * ((j * 3 ** n) % (2 * N)) / N)
    return out + 2.0 ** (1 - K) * np.where(j % 2 == 0, 1.0, -1.0)


def structure_slope(values, base, K, levels):
    """Slope of log(mean |f(x + h) - f(x)|) against log h for h = base^-k, k in levels, on a grid of base^K steps."""
    hs, means = [], []
    for k in levels:
        lag = base ** (K - k)
        means.append(float(np.abs(values[lag:] - values[:-lag]).mean()))
        hs.append(float(base) ** -k)
    return float(np.polyfit(np.log(hs), np.log(means), 1)[0]), means


def box_slope(values, base, K, levels):
    """Box-counting slope of the graph: columns of width base^-k need (oscillation/width + 1) boxes each."""
    counts = []
    for k in levels:
        w = base ** (K - k)
        cols = np.lib.stride_tricks.sliding_window_view(values, w + 1)[::w]
        osc = cols.max(axis=1) - cols.min(axis=1)
        counts.append(float((osc * float(base) ** k + 1).sum()))
    return float(np.polyfit([k * math.log(base) for k in levels], np.log(counts), 1)[0]), counts


# ---------------------------------------------------------------- variation
def variation_x_power_sin(a, eps_list):
    """Total variation of x^a sin(1/x) on [e, 1] for each e, from its turning points (tan u = u/a, u = 1/x)."""
    f = lambda u: u ** -a * math.sin(u)
    g = lambda u: math.sin(u) - u / a * math.cos(u)
    u_max = 1 / min(eps_list)
    roots = [brentq(g, k * math.pi, k * math.pi + math.pi / 2, xtol=1e-13) for k in range(1, int(u_max / math.pi) + 1)]
    out = {}
    for eps in eps_list:
        us = [1.0] + [u for u in roots if u < 1 / eps] + [1 / eps]
        vals = np.array([f(u) for u in us])
        out[eps] = float(np.abs(np.diff(vals)).sum())
    return out, len(roots)


# ---------------------------------------------------------------- Minkowski's question mark
def question_mark_from_quotients(quotients):
    """?([0; a1, a2, ...]) = 2 * sum of (-1)^(k+1) 2^-(a1 + ... + ak)."""
    total, s, sign = Fraction(0), 0, 1
    for a in quotients:
        s += a
        total += sign * Fraction(1, 2 ** s)
        sign = -sign
    return 2 * total


def convergent(quotients):
    p0, q0, p1, q1 = 1, 0, 0, 1                                        # for [0; a1, a2, ...]
    for a in quotients:
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
    return Fraction(p1, q1)


def stern_brocot_slope(x, depth):
    """2^-depth over the length of the Stern-Brocot interval of that depth containing x (a Fraction standing for an
    irrational number): the slope of ? over that interval."""
    L, R = (0, 1), (1, 1)
    for _ in range(depth):
        M = (L[0] + R[0], L[1] + R[1])
        if x < Fraction(*M):
            R = M
        else:
            L = M
    return float(Fraction(1, 2 ** depth) / (Fraction(*R) - Fraction(*L))), L, R


def stern_brocot_level(n):
    """Numerators and denominators of the 2^n + 1 end points of the intervals of depth n."""
    p = np.array([0, 1], dtype=np.int64)
    q = np.array([1, 1], dtype=np.int64)
    for _ in range(n):
        mp, mq = p[:-1] + p[1:], q[:-1] + q[1:]
        np_, nq = np.empty(2 * len(p) - 1, dtype=np.int64), np.empty(2 * len(p) - 1, dtype=np.int64)
        np_[0::2], np_[1::2], nq[0::2], nq[1::2] = p, mp, q, mq
        p, q = np_, nq
    return p, q


def staircase_exact(j, n):
    """2^n times the devil's staircase at j/3^n, as whole numbers (exact): read the ternary digits of j from the top;
    a digit 2 gives a binary digit 1, the first digit 1 gives a final binary digit 1."""
    j = np.asarray(j, dtype=np.int64)
    out = np.zeros_like(j)
    done = j >= 3 ** n                                                  # the point 1
    out[done] = 2 ** n
    for i in range(n):
        d = (j // 3 ** (n - 1 - i)) % 3
        bit = 2 ** (n - 1 - i)
        live = ~done
        out[live & (d >= 1)] += bit
        done |= live & (d == 1)
    return out


# ---------------------------------------------------------------- Legendre transforms on grids
def legendre(xs, fs, ys):
    return np.array([float((xs * y - fs).max()) for y in ys])


# ---------------------------------------------------------------- means
def agm_steps(a, b, steps=8):
    out = [(a, b)]
    for _ in range(steps):
        a, b = (a + b) / 2, math.sqrt(a * b)
        out.append((a, b))
    return out


# ---------------------------------------------------------------- Thomae
def smallest_denominator(an, ad, bn, bd):
    """The smallest denominator of a fraction in the closed interval [an/ad, bn/bd]."""
    fl = an // ad
    if fl * ad == an or (fl + 1) * bd <= bn:
        return 1
    n = _simplest(bd, bn - fl * bd, ad, an - fl * ad)                  # between the reciprocals of the fractional parts
    return n[0]


def _simplest(an, ad, bn, bd):
    """(numerator, denominator) of the fraction of smallest denominator in [an/ad, bn/bd]."""
    fl = an // ad
    if fl * ad == an:
        return fl, 1
    if (fl + 1) * bd <= bn:
        return fl + 1, 1
    n, d = _simplest(bd, bn - fl * bd, ad, an - fl * ad)
    return fl * n + d, n
