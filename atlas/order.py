"""Tools for stop 57 (order and lattices): face lattices of polytopes and Moebius functions, the weak order, Boolean
widths by matching, Young's lattice, the Tamari lattice, Farey sequences."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial import ConvexHull


def face_lattice(X, tol=1e-7):
    X = X - X.mean(axis=0)
    hull = ConvexHull(X)
    _, idx = np.unique(np.round(hull.equations, 7), axis=0, return_index=True)
    eq = hull.equations[idx]                       # first run tested points against the rounded planes, which missed corners
    scale = float(np.abs(X).max())
    facets = {frozenset(np.nonzero(np.abs(X @ e[:-1] + e[-1]) < tol * scale)[0].tolist()) for e in eq}
    faces = set(facets)
    frontier = set(facets)
    while frontier:
        new = set()
        for a in frontier:
            for b in facets:
                c = a & b
                if c and c not in faces:
                    new.add(c)
        faces |= new
        frontier = new
    faces.add(frozenset())
    faces.add(frozenset(range(len(X))))
    def rank(f):
        if not f:
            return 0
        P = X[list(f)]
        return int(np.linalg.matrix_rank(P[1:] - P[0], tol=1e-7)) + 1 if len(f) > 1 else 1
    return {f: rank(f) for f in faces}


def eulerian_check(faces):
    """Moebius function on every interval; returns (pairs checked, pairs breaking mu = (-1)^(rank difference))."""
    order = sorted(faces, key=lambda f: (faces[f], len(f)))
    below = {g: [h for h in order if h <= g and h != g] for g in order}
    checked = bad = 0
    for F in order:
        mu = {F: 1}
        for G in order:
            if G == F or not F <= G:
                continue
            mu[G] = -sum(mu[H] for H in below[G] if F <= H)
        for G, m in mu.items():
            checked += 1
            bad += m != (-1) ** (faces[G] - faces[F])
    return checked, bad


def inversions(w):
    return frozenset((w[i], w[j]) for i in range(len(w)) for j in range(i + 1, len(w)) if w[i] > w[j])


def weak_order(n):
    perms = list(itertools.permutations(range(n)))
    inv = {p: inversions(p) for p in perms}
    covers = sum(1 for u in perms for w in perms if inv[u] < inv[w] and len(inv[w]) == len(inv[u]) + 1)
    def has_extreme(sets):
        m = min(sets, key=len)
        return all(m <= s for s in sets)
    lattice = True
    for u, w in itertools.combinations(perms, 2):
        ups = [inv[z] for z in perms if inv[u] | inv[w] <= inv[z]]
        downs = [inv[z] for z in perms if inv[z] <= inv[u] & inv[w]]
        if not ups or not downs or not has_extreme(ups) or not all(max(downs, key=len) >= d for d in downs):
            lattice = False
            break
    e = tuple(range(n))
    mu = {e: 1}
    for w in sorted(perms, key=lambda p: len(inv[p])):
        if w != e:
            mu[w] = -sum(mu[z] for z in perms if inv[z] < inv[w])
    longest = {}
    for J in itertools.chain.from_iterable(itertools.combinations(range(n - 1), k) for k in range(n)):
        w = list(range(n))
        i = 0
        while i < n:
            j = i
            while j < n - 1 and j in J:
                j += 1
            w[i:j + 1] = w[i:j + 1][::-1]
            i = j + 1
        longest[tuple(w)] = (-1) ** len(J)
    nonzero = {w: m for w, m in mu.items() if m != 0}
    return len(perms), covers, lattice, nonzero == longest, len(nonzero)


def boolean_width(n):
    N = 1 << n
    rows, cols = [], []
    for a in range(N):
        for b in range(N):
            if a != b and a & b == a:
                rows.append(a); cols.append(b)
    G = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
    match = maximum_bipartite_matching(G, perm_type="column")
    return N - int((match >= 0).sum())


def partitions(n, largest=None):
    if largest is None:
        largest = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, largest), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def chain_counts(nmax):
    f = {(): 1}
    for n in range(1, nmax + 1):
        for lam in partitions(n):
            total = 0
            for i in range(len(lam)):
                if i == len(lam) - 1 or lam[i] > lam[i + 1]:
                    mu = list(lam)
                    mu[i] -= 1
                    total += f[tuple(x for x in mu if x > 0)]
            f[lam] = total
    return f


def hook_count(lam):
    n = sum(lam)
    conj = [sum(1 for x in lam if x > j) for j in range(lam[0])] if lam else []
    prod = 1
    for i, row in enumerate(lam):
        for j in range(row):
            prod *= (row - j - 1) + (conj[j] - i - 1) + 1
    return math.factorial(n) // prod


def binary_trees(n):
    if n == 0:
        return ["x"]
    out = []
    for k in range(n):
        for a in binary_trees(k):
            for b in binary_trees(n - 1 - k):
                out.append((a, b))
    return out


def rotations(t):
    """All trees one right rotation above t: ((A, B), C) -> (A, (B, C)) at any node."""
    if t == "x":
        return []
    a, b = t
    out = []
    if a != "x":
        out.append((a[0], (a[1], b)))
    out += [(x, b) for x in rotations(a)] + [(a, y) for y in rotations(b)]
    return out


def tamari(n):
    T = binary_trees(n)
    up = {}
    for t in T:
        seen, todo = {t}, [t]
        while todo:
            for s in rotations(todo.pop()):
                if s not in seen:
                    seen.add(s); todo.append(s)
        up[t] = seen
    down = {t: {s for s in T if t in up[s]} for t in T}
    lattice = True
    for a, b in itertools.combinations(T, 2):
        ub = up[a] & up[b]
        lb = down[a] & down[b]
        if not ub or not lb or not any(ub <= up[z] for z in ub) or not any(lb <= down[z] for z in lb):
            lattice = False
            break
    return len(T), sum(len(v) for v in up.values()), lattice


def farey(n):
    a, b, c, d = 0, 1, 1, n
    out = [(0, 1)]
    while c <= n:
        k = (n + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b
        out.append((a, b))
    return out


def ford_tangent(p, q, r, s):
    x1, y1, r1 = Fraction(p, q), Fraction(1, 2 * q * q), Fraction(1, 2 * q * q)
    x2, y2, r2 = Fraction(r, s), Fraction(1, 2 * s * s), Fraction(1, 2 * s * s)
    return (x1 - x2) ** 2 + (y1 - y2) ** 2 == (r1 + r2) ** 2


def totient_sum(n):
    phi = list(range(n + 1))
    for i in range(2, n + 1):
        if phi[i] == i:
            for j in range(i, n + 1, i):
                phi[j] -= phi[j] // i
    return sum(phi[1:])
