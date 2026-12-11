"""Tools for stop 29: polar bodies of polytopes, slices of the cube, Khinchin's averages, the reproducing kernel of
H^1(0, 1), frames and lines, exact Gram determinants, Lebesgue constants.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.spatial import ConvexHull


# ---------------------------------------------------------------- polytopes as unit balls
def facets_of(X):
    """Facets a.x <= b of the convex hull of X (the origin inside): arrays a (unit normals) and b > 0, and the volume."""
    hull = ConvexHull(X)
    _, first = np.unique(np.round(hull.equations, 6), axis=0, return_index=True)    # rounding only to tell the facets apart
    eq = hull.equations[first]
    return eq[:, :-1], -eq[:, -1], float(hull.volume)


def polar(X):
    """Corners of the polar body, the volume of the body, its inradius, and for each corner the number of facets through it."""
    a, b, vol = facets_of(X)
    through = (np.abs(X @ a.T - b[None, :]) < 1e-7).sum(axis=1)
    return a / b[:, None], vol, float(b.min()), through


def same_point_set(A, B):
    """Largest distance from a point of A to the nearest point of B, and the other way round."""
    d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
    return float(max(d.min(axis=1).max(), d.min(axis=0).max()))


# ---------------------------------------------------------------- the cube
def cube_slice(a):
    """Volume of the slice of the unit cube [-1/2, 1/2]^d by the hyperplane through the centre perpendicular to a."""
    a = np.asarray(a, dtype=float)
    a = a / np.linalg.norm(a)
    d = len(a)
    V = np.array(list(itertools.product((-0.5, 0.5), repeat=d)))
    s = V @ a
    pts = [V[np.abs(s) < 1e-12]]
    idx = np.arange(len(V))
    for k in range(d):                                                # edges along axis k: from x_k = -1/2 to x_k = +1/2
        low = idx[V[:, k] < 0]
        high = low + 2 ** (d - 1 - k)
        cross = (s[low] * s[high] < 0) & (np.abs(s[low]) >= 1e-12) & (np.abs(s[high]) >= 1e-12)
        t = s[low][cross] / (s[low][cross] - s[high][cross])
        pts.append(V[low][cross] + t[:, None] * (V[high][cross] - V[low][cross]))
    P = np.concatenate(pts)
    basis = np.linalg.qr(np.column_stack([a, np.eye(d)]))[0][:, 1:d]   # an orthonormal basis of the hyperplane
    return float(ConvexHull(P @ basis).volume)


def khinchin_means(A):
    """For each row a of A: the mean of |sum of +-a_i| over all sign choices."""
    d = A.shape[1]
    signs = np.array(list(itertools.product((-1.0, 1.0), repeat=d)))
    return np.abs(A @ signs.T).mean(axis=1)


# ---------------------------------------------------------------- functions on [0, 1]
def legendre_with_derivative(N, x):
    """Orthonormal Legendre functions of [0, 1] (degrees < N) and their derivatives at the points x."""
    x = np.atleast_1d(np.asarray(x, dtype=float))
    t = 2 * x - 1
    P = np.zeros((len(x), N))
    dP = np.zeros((len(x), N))
    P[:, 0] = 1
    if N > 1:
        P[:, 1], dP[:, 1] = t, 1
    for n in range(1, N - 1):
        P[:, n + 1] = ((2 * n + 1) * t * P[:, n] - n * P[:, n - 1]) / (n + 1)
        dP[:, n + 1] = dP[:, n - 1] + (2 * n + 1) * P[:, n]
    scale = np.sqrt(2 * np.arange(N) + 1)
    return P * scale, 2 * dP * scale


def h1_kernel_diagonal(x, N=30):
    """K(x, x) for the space with norm^2 = integral of u^2 + u'^2 on [0, 1]: the squared best constant for |u(x)|."""
    g, w = np.polynomial.legendre.leggauss(N + 2)
    g, w = (g + 1) / 2, w / 2
    _, dP = legendre_with_derivative(N, g)
    gram = np.eye(N) + (dP * w[:, None]).T @ dP
    P, _ = legendre_with_derivative(N, x)
    return np.einsum("xn,nm,xm->x", P, np.linalg.inv(gram), P)


def h1_kernel_diagonal_split(x, N=12, normal_equations=False):
    """The same K(x, x), with a basis that can follow the kink of K(., x) at x: the Legendre functions and |y - x| times
    them. Exact integration on [0, x] and [x, 1] separately."""
    g, w = np.polynomial.legendre.leggauss(N + 4)
    values, slopes, weights = [], [], []
    for a, b, sgn in ((0.0, x, -1.0), (x, 1.0, 1.0)):
        if b - a < 1e-14:
            continue
        y = (b - a) / 2 * g + (a + b) / 2
        P, dP = legendre_with_derivative(N, y)
        dist = np.abs(y - x)[:, None]
        values.append(np.concatenate([P, dist * P], axis=1))
        slopes.append(np.concatenate([dP, sgn * P + dist * dP], axis=1))
        weights.append(w * (b - a) / 2)
    F, dF, W = np.concatenate(values), np.concatenate(slopes), np.concatenate(weights)
    rhs = np.concatenate([legendre_with_derivative(N, np.array([x]))[0][0], np.zeros(N)])
    if normal_equations:                                              # the first way: squares the condition number, good to 1.5e-8 only
        gram = (F * W[:, None]).T @ F + (dF * W[:, None]).T @ dF
        return float(rhs @ np.linalg.pinv(gram, rcond=1e-13, hermitian=True) @ rhs)
    A = np.concatenate([F * np.sqrt(W)[:, None], dF * np.sqrt(W)[:, None]])       # gram = A^T A; rhs^T gram^-1 rhs = |least-norm z with A^T z = rhs|^2
    z = np.linalg.lstsq(A.T, rhs, rcond=1e-13)[0]
    return float(z @ z)


def h1_kernel_pieces(x, N=12):
    """The same K(x, x) once more, with continuous functions that are polynomials on [0, x] and on [x, 1] separately:
    the constant 1 and (y - x) times Legendre functions of each piece. No two of them are nearly the same function."""
    g, w = np.polynomial.legendre.leggauss(N + 4)
    g, w = (g + 1) / 2, w / 2
    pieces = [(a, b) for a, b in ((0.0, x), (x, 1.0)) if b - a > 1e-14]
    size = 1 + N * len(pieces)
    F, dF, W = [], [], []
    for k, (a, b) in enumerate(pieces):
        y = a + (b - a) * g
        P, dP = legendre_with_derivative(N, g)
        f, df = np.zeros((len(y), size)), np.zeros((len(y), size))
        f[:, 0] = 1.0
        f[:, 1 + k * N:1 + (k + 1) * N] = (y - x)[:, None] * P
        df[:, 1 + k * N:1 + (k + 1) * N] = P + (y - x)[:, None] * dP / (b - a)
        F.append(f)
        dF.append(df)
        W.append(w * (b - a))
    F, dF, W = np.concatenate(F), np.concatenate(dF), np.concatenate(W)
    gram = (F * W[:, None]).T @ F + (dF * W[:, None]).T @ dF
    rhs = np.zeros(size)
    rhs[0] = 1.0                                                      # only the constant is not zero at x
    return float(rhs @ np.linalg.solve(gram, rhs)), float(np.linalg.cond(gram))


# ---------------------------------------------------------------- exact determinants
def exact_det(M):
    M = [[Fraction(v) for v in row] for row in M]
    n, det = len(M), Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return det


def power_gram(exponents):
    """Gram matrix of the powers x^e in L^2(0, 1)."""
    return [[Fraction(1, a + b + 1) for b in exponents] for a in exponents]


# ---------------------------------------------------------------- Lebesgue constants
def gauss_pieces(f, breaks, n=24):
    g, w = np.polynomial.legendre.leggauss(n)
    total = 0.0
    for a, b in zip(breaks[:-1], breaks[1:]):
        total += float((w * f((b - a) / 2 * g + (a + b) / 2)).sum() * (b - a) / 2)
    return total


def fourier_lebesgue(n):
    """(1/(2 pi)) * integral over a period of |sin((n + 1/2) t)/sin(t/2)|."""
    breaks = [k * math.pi / (n + 0.5) for k in range(n + 1)] + [math.pi]
    return gauss_pieces(lambda t: np.abs(np.sin((n + 0.5) * t) / np.sin(t / 2)), breaks) / math.pi


def fejer_lebesgue(n):
    breaks = [k * 2 * math.pi / (n + 1) for k in range((n + 1) // 2 + 1)] + [math.pi]
    return gauss_pieces(lambda t: (np.sin((n + 1) * t / 2) / np.sin(t / 2)) ** 2 / (n + 1), sorted(set(breaks))) / math.pi


def barycentric(nodes):
    w = np.array([1 / np.prod([nodes[j] - nodes[k] for k in range(len(nodes)) if k != j]) for j in range(len(nodes))])
    return w / np.abs(w).max()


def lebesgue_function(nodes, x):
    """Sum of |l_j(x)| for the Lagrange polynomials of the nodes (x not a node)."""
    w = barycentric(nodes)
    C = w[None, :] / (x[:, None] - nodes[None, :])
    return np.abs(C).sum(axis=1) / np.abs(C.sum(axis=1))


def interpolate(nodes, values, x):
    w = barycentric(nodes)
    C = w[None, :] / (x[:, None] - nodes[None, :])
    return (C * values[None, :]).sum(axis=1) / C.sum(axis=1)


def fine_grid(nodes, per=2000):
    """Points strictly between neighbouring nodes and out to the ends of [-1, 1]."""
    edges = np.unique(np.concatenate([[-1.0], np.sort(nodes), [1.0]]))
    return np.concatenate([a + (b - a) * (np.arange(per) + 0.5) / per for a, b in zip(edges[:-1], edges[1:])])
