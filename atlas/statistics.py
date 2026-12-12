"""Tools for stop 43 (statistics): spherical designs by Gegenbauer sums and by monomial averages, the chi-square
statistic, Marchenko and Pastur's law."""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.special import eval_gegenbauer, gammaln


def gegenbauer_sums(X, top):
    """For k = 1 .. top: the sum over all ordered pairs of C_k^{(d-2)/2}(x . y), divided by N^2 C_k(1). A set is a
    t-design exactly when these vanish for k = 1 .. t."""
    N, d = X.shape
    G = np.clip(X @ X.T, -1, 1)
    a = (d - 2) / 2
    out = []
    for k in range(1, top + 1):
        out.append(float(eval_gegenbauer(k, a, G).sum() / (N * N * eval_gegenbauer(k, a, 1.0))))
    return out


def sphere_moment(exponents):
    """Average of x_1^a_1 ... x_d^a_d over the unit sphere in d dimensions."""
    if any(e % 2 for e in exponents):
        return 0.0
    d = len(exponents)
    b = [e / 2 for e in exponents]
    k = sum(b)
    return math.exp(sum(gammaln(bi + 0.5) for bi in b) - d * gammaln(0.5) + gammaln(d / 2) - gammaln(d / 2 + k))


def monomial_strength(X, top):
    """Largest t such that the points average every monomial of degree up to t as the sphere does (to 1e-10)."""
    N, d = X.shape
    for deg in range(1, top + 1):
        for combo in itertools.combinations_with_replacement(range(d), deg):
            e = [combo.count(i) for i in range(d)]
            avg = float(np.prod(X ** np.array(e)[None, :], axis=1).mean())
            if abs(avg - sphere_moment(e)) > 1e-10:
                return deg - 1
    return top


def chi_square(counts, n):
    k = counts.shape[1]
    e = n / k
    return ((counts - e) ** 2 / e).sum(axis=1)


def marchenko_pastur_cdf(x, y):
    """Distribution function of Marchenko and Pastur's law with ratio y <= 1 (variance 1), by integrating the density."""
    a, b = (1 - math.sqrt(y)) ** 2, (1 + math.sqrt(y)) ** 2
    t = np.linspace(a, b, 200001)
    dens = np.sqrt(np.maximum((b - t) * (t - a), 0)) / (2 * math.pi * y * t)
    cdf = np.concatenate([[0], np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(t))])
    return np.interp(x, t, cdf / cdf[-1]), float(cdf[-1])
