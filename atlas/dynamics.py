"""Tools for stop 27: gaps and return times of rotations, continued fractions of long fractions, the logistic map's
superstable parameters and periodic points, words without neighbouring 1s, the cat map, billiards in polygons,
ellipses and a stadium, Lyapunov exponents of the Lorenz equations.
"""
from __future__ import annotations

import math

import numpy as np


def clusters(values, tol=1e-9):
    """Sorted representatives of the values, two values being the same when they differ by less than tol."""
    v = np.sort(np.asarray(values, dtype=float))
    keep = np.concatenate([[True], np.diff(v) > tol])
    return v[keep]


# ---------------------------------------------------------------- rotations and continued fractions
def gap_lengths(alpha, N):
    """For n = 2 .. N: the distinct lengths of the arcs cut by k alpha mod 1, k < n."""
    pts = (np.arange(N) * alpha) % 1.0
    out = []
    for n in range(2, N + 1):
        s = np.sort(pts[:n])
        out.append(clusters(np.concatenate([np.diff(s), [1 - s[-1] + s[0]]])))
    return out


def continued_fraction(p, q):
    """Partial quotients of p/q (after the whole part), by Euclid's algorithm on whole numbers."""
    out = []
    p, q = q, p % q
    while q:
        a, r = divmod(p, q)
        out.append(a)
        p, q = q, r
    return out


# ---------------------------------------------------------------- the logistic map
def superstable(n, guess):
    """The r near guess at which 1/2 has period 2^n: Newton's method on f^(2^n)(1/2) - 1/2."""
    r = guess
    for _ in range(60):
        x, dx = 0.5, 0.0
        for _ in range(2 ** n):
            dx = x * (1 - x) + r * (1 - 2 * x) * dx
            x = r * x * (1 - x)
        step = (x - 0.5) / dx
        r -= step
        if abs(step) < 1e-15:
            break
    return r


def iterate(r, x, n):
    for _ in range(n):
        x = r * x * (1 - x)
    return x


def sign_change_roots(F, grid):
    """Brackets [a, b] of neighbouring grid points where F changes sign."""
    v = F(grid)
    k = np.where(np.sign(v[1:]) * np.sign(v[:-1]) < 0)[0]
    return grid[k], grid[k + 1]


def bisect_all(F, a, b, steps=60):
    a, b = a.copy(), b.copy()
    fa = F(a)
    for _ in range(steps):
        m = (a + b) / 2
        fm = F(m)
        left = np.sign(fm) == np.sign(fa)
        a = np.where(left, m, a)
        fa = np.where(left, fm, fa)
        b = np.where(left, b, m)
    return (a + b) / 2


# ---------------------------------------------------------------- the cat map
CAT = np.array([[2, 1], [1, 1]], dtype=object)


def int_power(A, n):
    out = np.array([[1, 0], [0, 1]], dtype=object)
    for _ in range(n):
        out = out.dot(A)
    return out


def cat_periodic_points(n):
    """Points of the torus fixed by the n-th power of the cat map, counted on the grid where they must lie."""
    B = int_power(CAT, n) - np.array([[1, 0], [0, 1]], dtype=object)
    m = abs(int(B[0, 0] * B[1, 1] - B[0, 1] * B[1, 0]))
    i, j = np.meshgrid(np.arange(m), np.arange(m), indexing="ij")
    ok = ((int(B[0, 0]) * i + int(B[0, 1]) * j) % m == 0) & ((int(B[1, 0]) * i + int(B[1, 1]) * j) % m == 0)
    return m, int(ok.sum())


def cat_grid_period(N):
    A = np.array([[2, 1], [1, 1]]) % N
    P, k = A.copy(), 1
    while not np.array_equal(P, np.eye(2, dtype=int) % N):
        P = (P @ A) % N
        k += 1
    return k


# ---------------------------------------------------------------- billiards
def polygon_billiard(V, p, d, bounces, last=None):
    """Bounce points, directions after each bounce and segment lengths in the convex polygon with corners V."""
    n = len(V)
    E = np.roll(V, -1, axis=0) - V
    pts, dirs, lens = [], [], []
    for _ in range(bounces):
        best, side = math.inf, None
        for k in range(n):
            if k == last:
                continue
            den = d[0] * E[k, 1] - d[1] * E[k, 0]
            if abs(den) < 1e-14:
                continue
            w = V[k] - p
            t = (w[0] * E[k, 1] - w[1] * E[k, 0]) / den
            s = (w[0] * d[1] - w[1] * d[0]) / den
            if t > 1e-12 and -1e-12 <= s <= 1 + 1e-12 and t < best:
                best, side = t, k
        p = p + best * d
        nrm = np.array([E[side, 1], -E[side, 0]]) / np.hypot(*E[side])
        d = d - 2 * (d @ nrm) * nrm
        last = side
        pts.append(p)
        dirs.append(d)
        lens.append(best)
    return np.array(pts), np.array(dirs), np.array(lens)


def ellipse_billiard(a, b, p, d, bounces):
    """Bounce points and directions after each bounce in the ellipse x^2/a^2 + y^2/b^2 = 1."""
    pts, dirs = [], []
    for _ in range(bounces):
        A = d[0] ** 2 / a ** 2 + d[1] ** 2 / b ** 2
        B = 2 * (p[0] * d[0] / a ** 2 + p[1] * d[1] / b ** 2)
        C = p[0] ** 2 / a ** 2 + p[1] ** 2 / b ** 2 - 1
        t = (-B + math.sqrt(max(B * B - 4 * A * C, 0.0))) / (2 * A)
        p = p + t * d
        nrm = np.array([p[0] / a ** 2, p[1] / b ** 2])
        nrm = nrm / np.hypot(*nrm)
        d = d - 2 * (d @ nrm) * nrm
        pts.append(p)
        dirs.append(d)
    return np.array(pts), np.array(dirs)


def stadium_billiard(p, d, bounces):
    """Bounce points in the stadium: half circles of radius 1 centred at (-1, 0) and (1, 0), joined by y = 1 and y = -1."""
    pts = []
    for _ in range(bounces):
        best, nrm = math.inf, None
        for sgn in (1.0, -1.0):                                       # the straight sides
            if d[1] * sgn > 1e-14:
                t = (sgn - p[1]) / d[1]
                if t > 1e-9 and abs(p[0] + t * d[0]) <= 1 and t < best:
                    best, nrm = t, np.array([0.0, sgn])
        for cx in (1.0, -1.0):                                        # the half circles
            w = p - np.array([cx, 0.0])
            B, C = w @ d, w @ w - 1
            disc = B * B - C
            if disc >= 0:
                t = -B + math.sqrt(disc)
                hit = p + t * d
                if t > 1e-9 and hit[0] * cx >= 1 and t < best:
                    best, nrm = t, hit - np.array([cx, 0.0])
        p = p + best * d
        nrm = nrm / np.hypot(*nrm)
        d = d - 2 * (d @ nrm) * nrm
        pts.append(p)
    return np.array(pts)


# ---------------------------------------------------------------- Lorenz
def lorenz_jacobian(X, s, r, b):
    J = np.zeros((len(X), 3, 3))
    J[:, 0, 0], J[:, 0, 1] = -s, s
    J[:, 1, 0], J[:, 1, 1], J[:, 1, 2] = r - X[:, 2], -1.0, -X[:, 0]
    J[:, 2, 0], J[:, 2, 1], J[:, 2, 2] = X[:, 1], X[:, 0], -b
    return J


def lorenz_field(X, s, r, b):
    return np.stack([s * (X[:, 1] - X[:, 0]), X[:, 0] * (r - X[:, 2]) - X[:, 1], X[:, 0] * X[:, 1] - b * X[:, 2]], axis=1)


def lorenz_lyapunov(s, r, b, orbits, settle, warm, length, dt, rng, every=10):
    """Lyapunov exponents averaged over `orbits` orbits: `settle` time units to reach the attractor, `warm` units to
    align the tangent frame, then `length` units of accumulation (QR every `every` steps, fourth-order Runge-Kutta)."""
    X = rng.normal(size=(orbits, 3)) + np.array([0.0, 0.0, 25.0])
    Q = np.tile(np.eye(3), (orbits, 1, 1))
    f = lambda X: lorenz_field(X, s, r, b)
    g = lambda X, Q: lorenz_jacobian(X, s, r, b) @ Q

    def step(X, Q, tangent):
        k1 = f(X)
        k2 = f(X + dt / 2 * k1)
        k3 = f(X + dt / 2 * k2)
        k4 = f(X + dt * k3)
        if tangent:
            q1 = g(X, Q)
            q2 = g(X + dt / 2 * k1, Q + dt / 2 * q1)
            q3 = g(X + dt / 2 * k2, Q + dt / 2 * q2)
            q4 = g(X + dt * k3, Q + dt * q3)
            Q = Q + dt / 6 * (q1 + 2 * q2 + 2 * q3 + q4)
        return X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), Q

    for _ in range(int(round(settle / dt))):
        X, Q = step(X, Q, False)
    sums = np.zeros((orbits, 3))
    for phase, steps in (("warm", int(round(warm / dt))), ("count", int(round(length / dt)))):
        for i in range(steps):
            X, Q = step(X, Q, True)
            if (i + 1) % every == 0:
                Q, R = np.linalg.qr(Q)
                diag = np.einsum("mii->mi", R)
                Q = Q * np.sign(diag)[:, None, :]
                if phase == "count":
                    sums += np.log(np.abs(diag))
    per_orbit = sums / length
    return per_orbit.mean(axis=0), per_orbit.std(axis=0) / math.sqrt(orbits)
