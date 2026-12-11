"""Tools for stop 30: Cantor sets and the devil's staircase, self-similar sets and their dimensions, gauges of
difference bodies, Haar-distributed rotations.
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.spatial import ConvexHull, cKDTree

from atlas.functional import facets_of


# ---------------------------------------------------------------- Cantor sets
def cantor_indices(k):
    """The 2^k whole numbers below 3^k whose ternary digits are 0 or 2: the cells of Cantor's k-th stage."""
    idx = np.array([0], dtype=np.int64)
    for _ in range(k):
        idx = np.concatenate([3 * idx, 3 * idx + 2])
    return np.sort(idx)


def cantor_cells_meeting(k):
    """Number of closed cells [j, j + 1] 3^-k that contain a point of Cantor's set."""
    s = cantor_indices(k)
    cells = np.unique(np.concatenate([s, s - 1, s + 1]))
    return int(((cells >= 0) & (cells < 3 ** k)).sum())


def fat_cantor_gaps(stages, unit):
    """The open intervals removed in the first `stages` steps (step n removes middles of length 4^-n), as whole numbers
    of 1/unit."""
    intervals, gaps = [(0, unit)], []
    for n in range(1, stages + 1):
        w = unit // 4 ** n
        nxt = []
        for l, r in intervals:
            a = (l + r - w) // 2
            assert 2 * a == l + r - w
            gaps.append((a, a + w))
            nxt += [(l, a), (a + w, r)]
        intervals = nxt
    return gaps


def cantor_function(x, digits=40):
    """The devil's staircase at the points x of [0, 1]."""
    x = np.asarray(x, dtype=float).copy()
    out = np.zeros_like(x)
    done = np.zeros(x.shape, dtype=bool)
    scale = 0.5
    for _ in range(digits):
        x = x * 3
        d = np.minimum(np.floor(x), 2)
        x = x - d
        hit = (d == 1) & ~done
        out[hit] += scale
        done |= hit
        out[~done] += scale * (d[~done] / 2)
        scale /= 2
    return out


# ---------------------------------------------------------------- self-similar sets
def gauge_of_difference_body(X, t):
    """The size of t in the norm whose unit ball is P - P, P the convex hull of X."""
    D = (X[:, None, :] - X[None, :, :]).reshape(-1, X.shape[1])
    a, b, _ = facets_of(D)
    return float((a @ t / b).max())


def chaos_game(maps, n, rng, burn=60):
    """n points of the attractor of the similarities x -> A x + c, chosen at random with equal weights."""
    d = len(maps[0][1])
    A = np.array([m[0] for m in maps])
    c = np.array([m[1] for m in maps])
    x = np.zeros(d)
    out = np.empty((n, d))
    choice = rng.integers(len(maps), size=n + burn)
    for i, k in enumerate(choice):
        x = A[k] @ x + c[k]
        if i >= burn:
            out[i - burn] = x
    return out


def flake_maps(X, ratio):
    d = X.shape[1]
    return [(ratio * np.eye(d), (1 - ratio) * v) for v in X]


def correlation_dimension(P, lo, hi, count=12):
    """Slope of log(fraction of pairs closer than r) against log r, r from lo to hi times the set's diameter."""
    diam = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))
    radii = np.geomspace(lo * diam, hi * diam, count)
    tree = cKDTree(P)
    pairs = (tree.count_neighbors(tree, radii) - len(P)) / 2
    return float(np.polyfit(np.log(radii), np.log(pairs), 1)[0]), int(pairs[0])


def menger_maps(d):
    """Similarities of ratio 1/3 onto the subcubes kept by the carpet (d = 2) or the sponge (d = 3)."""
    out = []
    for digits in itertools.product(range(3), repeat=d):
        if sum(x == 1 for x in digits) <= 1:                           # at most one middle coordinate: 8 of 9 squares, 20 of 27 cubes
            out.append((np.eye(d) / 3, np.array(digits, dtype=float) / 3))
    return out


def level_cells(maps, k):
    """The number of different cells of side 3^-k that the k-fold compositions of the maps (all of ratio 1/3, no turning)
    send the unit cube to."""
    c = np.array([m[1] for m in maps])
    P = np.zeros((1, c.shape[1]))
    for _ in range(k):
        P = (P[:, None, :] / 3 + c[None, :, :]).reshape(-1, c.shape[1])
    cells = np.rint(P * 3 ** k).astype(np.int64)
    key = cells[:, 0].copy()
    for j in range(1, cells.shape[1]):
        key = key * 3 ** k + cells[:, j]
    return int(len(np.unique(key))), int(len(P))


def koch_maps():
    c, s = math.cos(math.pi / 3), math.sin(math.pi / 3)
    R = lambda cc, ss: np.array([[cc, -ss], [ss, cc]]) / 3
    return [(R(1, 0), np.array([0.0, 0.0])), (R(c, s), np.array([1 / 3, 0.0])), (R(c, -s), np.array([0.5, s / 3])), (R(1, 0), np.array([2 / 3, 0.0]))]


# ---------------------------------------------------------------- rotations
def random_quaternions(n, rng):
    q = rng.normal(size=(n, 4))
    return q / np.linalg.norm(q, axis=1)[:, None]
