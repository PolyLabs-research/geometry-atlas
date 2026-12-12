"""Tools for stop 41 (systems theory and control): graphs of polytopes as networks, exact Krylov ranks, the eigenvector
test for steering from chosen corners, Routh's table, Kharitonov's polynomials, winding numbers."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
import scipy.sparse as sp


# ---------------------------------------------------------------- graphs
def adjacency_lists(X, rel=1e-6):
    """Corners joined when at the smallest distance between corners."""
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    d = D[D > 1e-9].min()
    A = np.abs(D - d) < rel * d
    np.fill_diagonal(A, False)
    return [list(np.where(row)[0]) for row in A]


def laplacian(adj, sparse=True):
    n = len(adj)
    rows, cols, vals = [], [], []
    for i, nb in enumerate(adj):
        rows.append(i); cols.append(i); vals.append(float(len(nb)))
        for j in nb:
            rows.append(i); cols.append(j); vals.append(-1.0)
    L = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    return L if sparse else L.toarray()


# ---------------------------------------------------------------- exact ranks
def krylov_columns(adj, start, count):
    """b, Lb, L^2 b, ... as lists of whole numbers (b the indicator of `start`, a list of corners)."""
    n = len(adj)
    v = [0] * n
    for s in start:
        v[s] = 1
    cols = [v]
    for _ in range(count - 1):
        v = [len(adj[i]) * v[i] - sum(v[j] for j in adj[i]) for i in range(n)]
        cols.append(v)
    return cols


def exact_rank(cols):
    """Rank of a matrix given by columns of whole numbers: elimination with whole numbers, rows kept primitive."""
    rows = [list(r) for r in zip(*cols)]
    rank, ncol = 0, len(cols)
    for c in range(ncol):
        piv = next((i for i in range(rank, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        p = rows[rank]
        for i in range(len(rows)):
            if i != rank and rows[i][c] != 0:
                f, g = rows[i][c], p[c]
                r = [g * x - f * y for x, y in zip(rows[i], p)]
                h = 0
                for x in r:
                    h = math.gcd(h, x)
                rows[i] = [x // h for x in r] if h > 1 else r
        rank += 1
    return rank


def pbh_controllable(eigvecs_by_value, corners, tol=1e-8):
    """For each eigenvalue, the rows of its eigenvectors at the chosen corners must have full rank (the projections of
    the corners' indicators span the eigenspace)."""
    for V in eigvecs_by_value:
        M = V[list(corners), :]
        if M.shape[0] < M.shape[1] or np.linalg.matrix_rank(M, tol=tol) < M.shape[1]:
            return False
    return True


def eigen_groups(L, tol=1e-8):
    w, V = np.linalg.eigh(L)
    groups, start = [], 0
    for i in range(1, len(w) + 1):
        if i == len(w) or w[i] - w[i - 1] > tol:
            groups.append((float(w[start:i].mean()), V[:, start:i]))
            start = i
    return groups


# ---------------------------------------------------------------- stability of polynomials
def routh_first_column(coeffs):
    """First column of Routh's table for a polynomial with coefficients from the highest power down (arrays: the last axis
    holds the coefficients, so many polynomials of one degree at once). A zero pivot makes the rest infinite."""
    c = np.atleast_2d(np.asarray(coeffs, dtype=float))
    deg = c.shape[1] - 1
    r1 = c[:, 0::2]
    r2 = c[:, 1::2]
    width = r1.shape[1]
    r2 = np.concatenate([r2, np.zeros((c.shape[0], width - r2.shape[1]))], axis=1)
    first = [r1[:, 0], r2[:, 0]]
    for _ in range(deg - 1):
        with np.errstate(divide="ignore", invalid="ignore"):
            nxt = (r2[:, :1] * r1[:, 1:] - r1[:, :1] * r2[:, 1:]) / r2[:, :1]
        nxt = np.concatenate([nxt, np.zeros((c.shape[0], 1))], axis=1)
        r1, r2 = r2, nxt
        first.append(r2[:, 0])
    return np.stack(first, axis=1)


def routh_stable(coeffs):
    fc = routh_first_column(coeffs)
    return np.all(np.isfinite(fc) & (fc > 0), axis=1)


def kharitonov(lo, hi):
    """The four Kharitonov polynomials of the interval family with coefficients lo[k] <= a_k <= hi[k] (a_k multiplies s^k),
    returned with coefficients from the highest power down."""
    patterns = [(0, 0, 1, 1), (1, 1, 0, 0), (1, 0, 0, 1), (0, 1, 1, 0)]                  # 0 = lower end, 1 = upper end
    out = []
    for pat in patterns:
        a = [hi[k] if pat[k % 4] else lo[k] for k in range(len(lo))]
        out.append(a[::-1])
    return out


def winding_about_zero(values):
    """Turns of a closed path of complex numbers round 0."""
    ang = np.unwrap(np.angle(values))
    return (ang[-1] - ang[0]) / (2 * math.pi)
