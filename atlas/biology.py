"""Tools for stop 46 (biology): Caspar-Klug lattices folded onto the icosahedron, Vogel's sunflower, fixation chains,
trees by their splits."""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
from scipy.spatial import ConvexHull, cKDTree


def capsid(ico, faces, h, k):
    """Points of the triangular lattice inside the triangle 0, (h, k), (h, k) turned by 60 degrees, mapped affinely onto
    each face of the icosahedron (corners ico, faces counter-clockwise from outside), merged, pushed onto the sphere.
    Returns (points, triangles of their convex hull)."""
    e1, e2 = np.array([1.0, 0.0]), np.array([0.5, math.sqrt(3) / 2])
    P1 = h * e1 + k * e2
    P2 = -k * e1 + (h + k) * e2
    M = np.column_stack([P1, P2])
    pts = []
    R = h + k + 1
    for f in faces:
        A, B, C = (ico[v] for v in f)
        for i in range(-R, R + 1):
            for j in range(-R, R + 1):
                q = i * e1 + j * e2
                l1, l2 = np.linalg.solve(M, q)
                l0 = 1 - l1 - l2
                if min(l0, l1, l2) >= -1e-9:
                    pts.append(l0 * A + l1 * B + l2 * C)
    P = np.array(pts)
    P = P / np.linalg.norm(P, axis=1, keepdims=True)
    _, first = np.unique(np.round(P, 9), axis=0, return_index=True)
    P = P[np.sort(first)]
    return P, ConvexHull(P).simplices


def sunflower(n_seeds, angle_degrees):
    n = np.arange(1, n_seeds + 1)
    th = np.radians(angle_degrees) * n
    return np.stack([np.sqrt(n) * np.cos(th), np.sqrt(n) * np.sin(th)], axis=1)


def moran_fixation_exact(N, r):
    """Chance that one mutant of fitness r (a Fraction) takes over a Moran population of N, by solving the chain exactly."""
    # u_i = up_i u_(i+1) + down_i u_(i-1) + (1 - up_i - down_i) u_i, u_0 = 0, u_N = 1; ratio down/up = 1/r at every i
    # solve the tridiagonal system directly in fractions
    n = N - 1
    A = [[Fraction(0)] * (n + 1) for _ in range(n)]
    for i in range(1, N):
        up = r * i / (r * i + N - i) * Fraction(N - i, N)
        down = Fraction(N - i) / (r * i + N - i) * Fraction(i, N)
        row = A[i - 1]
        row[i - 1] += up + down
        if i + 1 <= N - 1:
            row[i] -= up
        else:
            row[n] += up
        if i - 1 >= 1:
            row[i - 2] -= down
    for c in range(n):
        piv = next(rr for rr in range(c, n) if A[rr][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        A[c] = [x / A[c][c] for x in A[c]]
        for rr in range(n):
            if rr != c and A[rr][c] != 0:
                f = A[rr][c]
                A[rr] = [x - f * y for x, y in zip(A[rr], A[c])]
    return A[0][n]


def wright_fisher_fixation(N, s):
    """Chance of fixation from each count, for the haploid Wright-Fisher chain with selection s (exact chain, solved)."""
    from scipy.stats import binom
    i = np.arange(N + 1)
    p = (1 + s) * i / ((1 + s) * i + N - i)
    P = binom.pmf(i[None, :], N, p[:, None])
    Q = P[1:N, 1:N]
    Rv = P[1:N, N]
    u = np.linalg.solve(np.eye(N - 1) - Q, Rv)
    return np.concatenate([[0.0], u, [1.0]])


def unrooted_trees(n):
    """All unrooted binary trees on leaves 0 .. n-1 by adding leaves on edges, each as the set of its splits (the side of
    each internal edge without leaf 0)."""
    trees = [[(0, n), (1, n), (2, n)]]
    for leaf in range(3, n):
        node = n + leaf - 2
        nxt = []
        for t in trees:
            for i, (a, b) in enumerate(t):
                nxt.append(t[:i] + t[i + 1:] + [(a, node), (node, b), (leaf, node)])
        trees = nxt
    out = []
    for t in trees:
        adj = {}
        for a, b in t:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
        splits = set()
        for a, b in t:
            if a < n or b < n:
                continue
            side, stack = {b}, [b]                                      # the leaves reached from b without crossing back to a
            while stack:
                u = stack.pop()
                for w in adj[u]:
                    if w not in side and w != a:
                        side.add(w)
                        stack.append(w)
            leaves = frozenset(x for x in side if x < n)
            if 0 in leaves:
                leaves = frozenset(range(n)) - leaves
            splits.add(leaves)
        out.append(frozenset(splits))
    return out
