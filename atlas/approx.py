"""Tools for stop 53 (approximations and expansions): a Remez exchange, Fourier partial sums, second moments of
polytopes and lattice quantizers, nearest-lattice-point decoders, Pade approximants in exact fractions."""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.optimize import minimize_scalar
from scipy.spatial import ConvexHull


# ---------------------------------------------------------------- Remez
def remez(f, deg, a, b, grid, ref, iters=60, tol=1e-12):
    """Best uniform approximation of f on [a, b] by degree deg (Chebyshev basis). grid: dense sorted points; ref: deg + 2
    starting points. Returns (levelled error |E|, largest error found, extremes, coefficients, iterations)."""
    s = lambda x: (2 * np.asarray(x) - (a + b)) / (b - a)
    m = deg + 2
    ref = np.array(ref, dtype=float)
    for it in range(iters):
        A = np.hstack([C.chebvander(s(ref), deg), ((-1.0) ** np.arange(m))[:, None]])
        sol = np.linalg.solve(A, f(ref))
        c, E = sol[:-1], sol[-1]
        err = lambda x: f(x) - C.chebval(s(x), c)
        e = err(grid)
        sign = np.sign(e)
        runs, start = [], 0
        for i in range(1, len(grid) + 1):
            if i == len(grid) or sign[i] != sign[start]:
                k = start + int(np.argmax(np.abs(e[start:i])))
                runs.append((k, start, i - 1))
                start = i
        runs = [r for r in runs if sign[r[0]] != 0]
        while len(runs) > m:
            runs.pop(0 if abs(e[runs[0][0]]) < abs(e[runs[-1][0]]) else -1)
        if len(runs) < m:
            raise RuntimeError("too few alternations")
        new = []
        for k, lo, hi in runs:
            l, h = grid[max(k - 1, lo)], grid[min(k + 1, hi)]
            sg = sign[k]
            if h > l:
                r = minimize_scalar(lambda x: -sg * err(np.array([x]))[0], bounds=(l, h), method="bounded", options={"xatol": 1e-15})
                x = r.x if -r.fun >= sg * e[k] else grid[k]
            else:
                x = grid[k]
            new.append(x)
        new = np.array(new)
        top = float(np.abs(err(new)).max())
        ref = new
        if top - abs(E) <= tol * abs(E):
            return abs(E), top, new, c, it + 1
    return abs(E), top, ref, c, iters


# ---------------------------------------------------------------- Fourier
def square_wave_sum(x, K):
    j = 2 * np.arange(K + 1) + 1
    return 4 / np.pi * (np.sin(np.outer(x, j)) / j).sum(1)


def fejer_square_wave(x, N):
    j = np.arange(1, N + 1, 2)
    w = 1 - j / (N + 1)
    return 4 / np.pi * (np.sin(np.outer(x, j)) * (w / j)).sum(1)


# ---------------------------------------------------------------- second moments
def polytope_G(X):
    """Normalized second moment of the convex hull of X (centred at its mean): cones from the centre over the hull's
    simplicial facets."""
    X = X - X.mean(axis=0)
    n = X.shape[1]
    hull = ConvexHull(X)
    vol, mom = 0.0, 0.0
    for s in hull.simplices:
        V = X[s]
        v = abs(np.linalg.det(V)) / math.factorial(n)
        vol += v
        mom += v / ((n + 1) * (n + 2)) * ((V ** 2).sum() + (V.sum(0) ** 2).sum())
    return mom / (n * vol ** (1 + 2 / n)), vol


def polar_vertices(X):
    hull = ConvexHull(X - X.mean(axis=0))
    eq = np.unique(np.round(hull.equations, 9), axis=0)
    return eq[:, :-1] / (-eq[:, -1])[:, None]


def decode_Z(x):
    return np.round(x)


def decode_D(x):
    f = np.round(x)
    odd = (f.sum(1) % 2) != 0
    if odd.any():
        d = x - f
        k = np.argmax(np.abs(d), axis=1)
        rows = np.nonzero(odd)[0]
        step = np.sign(d[rows, k[rows]])
        step[step == 0] = 1
        f[rows, k[rows]] += step
    return f


def decode_A(x):
    """A_n in coordinates summing to 0 (x has n+1 coordinates summing to 0)."""
    f = np.round(x)
    d = x - f
    delta = f.sum(1).astype(int)
    order = np.argsort(d, axis=1)
    for i in np.nonzero(delta)[0]:
        if delta[i] > 0:
            f[i, order[i, :delta[i]]] -= 1
        else:
            f[i, order[i, delta[i]:]] += 1
    return f


def nearer(x, a, b):
    da, db = ((x - a) ** 2).sum(1), ((x - b) ** 2).sum(1)
    return np.where((da <= db)[:, None], a, b)


def decode_bcc(x):
    return nearer(x, decode_Z(x), decode_Z(x - 0.5) + 0.5)


def decode_E8(x):
    return nearer(x, decode_D(x), decode_D(x - 0.5) + 0.5)


def monte_carlo_G(sampler, decoder, n, volume, N, rng, chunk=500000):
    sq = []
    done = 0
    while done < N:
        m = min(chunk, N - done)
        x = sampler(m, rng)
        sq.append(((x - decoder(x)) ** 2).sum(1))
        done += m
    sq = np.concatenate(sq)
    scale = n * volume ** (2 / n)
    return float(sq.mean() / scale), float(sq.std(ddof=1) / math.sqrt(N) / scale), float(np.sqrt(sq).max())


# ---------------------------------------------------------------- Pade
def pade_exp(m, n):
    c = [Fraction(1, math.factorial(i)) for i in range(m + n + 2)]
    cc = lambda i: c[i] if i >= 0 else Fraction(0)
    q = [Fraction(1)] + [Fraction(0)] * n
    if n:
        A = [[cc(k - j) for j in range(1, n + 1)] for k in range(m + 1, m + n + 1)]
        rhs = [-cc(k) for k in range(m + 1, m + n + 1)]
        M = [row + [r] for row, r in zip(A, rhs)]
        for col in range(n):
            piv = next(r for r in range(col, n) if M[r][col] != 0)
            M[col], M[piv] = M[piv], M[col]
            M[col] = [v / M[col][col] for v in M[col]]
            for r in range(n):
                if r != col and M[r][col] != 0:
                    M[r] = [a - M[r][col] * b for a, b in zip(M[r], M[col])]
        q = [Fraction(1)] + [M[r][-1] for r in range(n)]
    p = [sum(q[j] * cc(k - j) for j in range(n + 1)) for k in range(m + 1)]
    lead = sum(q[j] * cc(m + n + 1 - j) for j in range(n + 1))
    gap = [sum(q[j] * cc(k - j) for j in range(n + 1)) for k in range(m + 1, m + n + 1)]
    assert all(g == 0 for g in gap)
    return p, q, lead
