"""Tools for stop 54 (harmonic analysis on Euclidean spaces): lattice enumeration (Fincke-Pohst) and theta sums,
lattice points in disks, Fourier transforms of polygons, Hermite functions, Gauss sums."""
from __future__ import annotations

import math
import sys

import numpy as np


def cartan(kind, n):
    G = 2 * np.eye(n)
    edges = {"A": [(i, i + 1) for i in range(n - 1)], "D": [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)],
             "E": [(0, 2), (2, 3), (3, 4), (1, 3)] + [(i, i + 1) for i in range(4, n - 1)]}[kind]
    for a, b in edges:
        G[a, b] = G[b, a] = -1
    return G


def enumerate_norms(G, R):
    """All values x^T G x <= R over integer x (Fincke-Pohst)."""
    n = len(G)
    U = np.linalg.cholesky(G).T                      # G = U^T U, U upper triangular
    q = np.array([[U[i, j] / U[i, i] if j > i else 0.0 for j in range(n)] for i in range(n)])
    d = np.diag(U) ** 2
    out = []
    z = [0] * n
    sys.setrecursionlimit(10000)

    def go(i, budget):
        c = -sum(q[i, j] * z[j] for j in range(i + 1, n))
        r = math.sqrt(max(budget, 0) / d[i])
        for zi in range(math.ceil(c - r - 1e-12), math.floor(c + r + 1e-12) + 1):
            used = d[i] * (zi - c) ** 2
            if used > budget + 1e-9:
                continue
            z[i] = zi
            if i == 0:
                out.append(R - (budget - used))
            else:
                go(i - 1, budget - used)
        z[i] = 0
    go(n - 1, R)
    return np.array(out)


def theta(norms, t):
    return float(np.sort(np.exp(-np.pi * t * norms)).sum())


def circle_count(r):
    """N(r) = #{(a, b): a^2 + b^2 <= r^2} for real r > 0."""
    m = int(math.floor(r))
    a = np.arange(-m, m + 1, dtype=np.float64)
    return int((2 * np.floor(np.sqrt(np.maximum(r * r - a * a, 0.0))) + 1).sum())


def circle_count_exact(r):
    return sum(2 * math.isqrt(r * r - a * a) + 1 for a in range(-r, r + 1))


def polygon_edges(V):
    V = V - V.mean(axis=0)
    V = V[np.argsort(np.arctan2(V[:, 1], V[:, 0]))]
    a, b = V, np.roll(V, -1, axis=0)
    e = b - a
    L = np.linalg.norm(e, axis=1)
    nrm = np.stack([e[:, 1], -e[:, 0]], axis=1) / L[:, None]          # outward for counter-clockwise order
    return V, a, b, (a + b) / 2, L, nrm


def polygon_ft(V, xi):
    """Closed form of the Fourier transform of the polygon's indicator at points xi (k x 2)."""
    _, a, b, m, L, nrm = polygon_edges(V)
    xi = np.atleast_2d(xi)
    s2 = (xi ** 2).sum(1)
    dn = xi @ nrm.T
    arg = np.pi * (xi @ (b - a).T)
    sinc = np.where(np.abs(arg) < 1e-12, 1.0, np.sin(arg) / np.where(np.abs(arg) < 1e-12, 1.0, arg))
    S = (dn * L[None, :] * np.exp(-2j * np.pi * (xi @ m.T)) * sinc).sum(1)
    return 1j / (2 * np.pi * s2) * S


def polygon_area(V):
    V, a, b, *_ = polygon_edges(V)
    return 0.5 * float((a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]).sum())


def polygon_ft_quadrature(V, xi, k=40):
    V, a, b, *_ = polygon_edges(V)
    g, w = np.polynomial.legendre.leggauss(k)
    g, w = (g + 1) / 2, w / 2
    U, Vv = np.meshgrid(g, g, indexing="ij")
    W = np.outer(w, w)
    out = np.zeros(len(xi), dtype=complex)
    for ai, bi in zip(a, b):
        P = U[..., None] * ai + (U * Vv)[..., None] * (bi - ai)                     # centre at the origin
        jac = U * abs(ai[0] * (bi - ai)[1] - ai[1] * (bi - ai)[0])
        ph = np.exp(-2j * np.pi * np.einsum("uvk,mk->muv", P, xi))
        out += (ph * (W * jac)[None]).sum((1, 2))
    return out


def hermite_function(n, x):
    from scipy.special import eval_hermite
    return eval_hermite(n, np.sqrt(2 * np.pi) * x) * np.exp(-np.pi * x * x)


def gauss_sum(n):
    x = np.arange(n, dtype=np.int64)
    return complex(np.exp(2j * np.pi * ((x * x) % n) / n).sum())
