"""Tools for stop 50 (computer science): a brute-force convex hull, random hull sizes, sorting with counted
comparisons, Gray codes, Hamiltonian cycle counting, graph automorphism counting, sorting networks, monotone Boolean
functions and the sensitivity of the cube."""
from __future__ import annotations

import itertools
import math
from collections import Counter

import numpy as np
from scipy.spatial import ConvexHull


# ---------------------------------------------------------------- hulls
def brute_hull(X, tol=1e-7, chunk=20000):
    """Every plane through three corners with all corners on one side. Returns (faces as sorted tuples of corner numbers)."""
    n = len(X)
    T = np.array(list(itertools.combinations(range(n), 3)))
    faces = set()
    for a in range(0, len(T), chunk):
        t = T[a:a + chunk]
        N = np.cross(X[t[:, 1]] - X[t[:, 0]], X[t[:, 2]] - X[t[:, 0]])
        L = np.linalg.norm(N, axis=1)
        ok = L > 1e-9
        t, N = t[ok], N[ok] / L[ok][:, None]
        c = (N * X[t[:, 0]]).sum(1)
        S = X @ N.T - c[None, :]
        side = (S <= tol).all(0) | (S >= -tol).all(0)
        for k in np.nonzero(side)[0]:
            faces.add(tuple(np.nonzero(np.abs(S[:, k]) < tol)[0]))
    return sorted(faces)


def random_hull_sizes(kind, n, trials, rng):
    out = []
    for _ in range(trials):
        if kind == "square":
            P = rng.random((n, 2))
        elif kind == "triangle":
            P = rng.random((n, 2))
            flip = P.sum(1) > 1
            P[flip] = 1 - P[flip]
        else:
            r, t = np.sqrt(rng.random(n)), 2 * math.pi * rng.random(n)
            P = np.stack([r * np.cos(t), r * np.sin(t)], 1)
        out.append(len(ConvexHull(P).vertices))
    return np.array(out)


# ---------------------------------------------------------------- sorting with counted comparisons
class Counted:
    def __init__(self):
        self.n = 0

    def less(self, a, b):
        self.n += 1
        return a < b


def binary_insertion(xs, c):
    out = []
    for x in xs:
        lo, hi = 0, len(out)
        while lo < hi:
            mid = (lo + hi) // 2
            if c.less(x, out[mid]):
                hi = mid
            else:
                lo = mid + 1
        out.insert(lo, x)
    return out


def merge_sort(xs, c):
    if len(xs) <= 1:
        return list(xs)
    h = (len(xs) + 1) // 2
    a, b = merge_sort(xs[:h], c), merge_sort(xs[h:], c)
    out, i, j = [], 0, 0
    while i < len(a) and j < len(b):
        if c.less(b[j], a[i]):
            out.append(b[j]); j += 1
        else:
            out.append(a[i]); i += 1
    return out + a[i:] + b[j:]


def ford_johnson(xs, c):
    """Merge insertion: pair, sort the larger ones recursively, insert the smaller ones in Jacobsthal groups by binary
    search into the chain up to their partner."""
    n = len(xs)
    if n <= 1:
        return list(xs)
    pairs = []
    for i in range(0, n - 1, 2):
        a, b = xs[i], xs[i + 1]
        pairs.append((a, b) if c.less(b, a) else (b, a))
    left = xs[-1] if n % 2 else None
    big = ford_johnson([p[0] for p in pairs], c)
    partner = {p[0]: p[1] for p in pairs}
    chain = [partner[big[0]]] + big
    pend = [partner[a] for a in big[1:]]
    bounds = list(big[1:])
    if left is not None:
        pend.append(left); bounds.append(None)
    m = len(pend) + 1
    order, prev, k = [], 1, 2
    while prev < m:
        t = min((2 ** (k + 1) + (-1) ** k) // 3, m)
        order += list(range(t, prev, -1))
        prev, k = t, k + 1
    for bi in order:
        x, a = pend[bi - 2], bounds[bi - 2]
        lo, hi = 0, (chain.index(a) if a is not None else len(chain))
        while lo < hi:
            mid = (lo + hi) // 2
            if c.less(x, chain[mid]):
                hi = mid
            else:
                lo = mid + 1
        chain.insert(lo, x)
    return chain


def worst_case(sorter, n):
    worst, total = 0, 0
    for p in itertools.permutations(range(n)):
        c = Counted()
        out = sorter(list(p), c)
        assert out == list(range(n)), (sorter.__name__, p, out)
        worst, total = max(worst, c.n), total + c.n
    return worst, total / math.factorial(n)


# ---------------------------------------------------------------- graphs
def neighbours(n, pairs):
    nb = [[] for _ in range(n)]
    for a, b in pairs:
        nb[int(a)].append(int(b)); nb[int(b)].append(int(a))
    return nb


def count_hamiltonian_cycles(nb):
    """Undirected Hamiltonian cycles, by exhaustive search from corner 0 (each cycle met in both directions)."""
    n = len(nb)
    masks = [sum(1 << w for w in x) for x in nb]
    count = 0
    stack = [(0, 1)]
    while stack:
        v, seen = stack.pop()
        if seen == (1 << n) - 1:
            if masks[v] & 1:
                count += 1
            continue
        for w in nb[v]:
            if not (seen >> w) & 1:
                stack.append((w, seen | (1 << w)))
    return count // 2


def count_automorphisms(nb):
    """Automorphisms of a connected graph by backtracking: corners in breadth-first order, each after the first mapped to an
    unused neighbour of its parent's image, kept only if adjacency to every mapped corner is preserved."""
    n = len(nb)
    nbs = [set(x) for x in nb]
    order, parent, seen = [0], [-1], {0}
    for v in order:
        for w in nb[v]:
            if w not in seen:
                seen.add(w); order.append(w); parent.append(v)
    pos = {v: i for i, v in enumerate(order)}
    earlier = [[w for w in nb[v] if pos[w] < pos[v]] for v in order]
    phi, inv = [-1] * n, [-1] * n
    count = 0

    def ok(i, x):
        v = order[i]
        if inv[x] != -1:
            return False
        for w in earlier[i]:
            if phi[w] not in nbs[x]:
                return False
        mapped_nb = sum(1 for z in nb[x] if inv[z] != -1)
        return mapped_nb == len(earlier[i]) and len(nb[x]) == len(nb[v])

    def extend(i):
        nonlocal count
        if i == n:
            count += 1
            return
        v = order[i]
        for x in nb[phi[parent[i]]]:
            if ok(i, x):
                phi[v], inv[x] = x, v
                extend(i + 1)
                phi[v], inv[x] = -1, -1

    import sys
    sys.setrecursionlimit(max(10000, 4 * n))
    for u in range(n):
        if len(nb[u]) == len(nb[0]):
            phi[0], inv[u] = u, 0
            extend(1)
            phi[0], inv[u] = -1, -1
    return count


def colour_refinement_classes(nb):
    col = [0] * len(nb)
    while True:
        sig = [(col[v], tuple(sorted(col[w] for w in nb[v]))) for v in range(len(nb))]
        ids = {s: i for i, s in enumerate(sorted(set(sig)))}
        new = [ids[s] for s in sig]
        if len(set(new)) == len(set(col)):
            return len(set(new))
        col = new


# ---------------------------------------------------------------- sorting networks
def batcher(n):
    def merge(lo, m, r):
        step = r * 2
        if step < m:
            yield from merge(lo, m, step)
            yield from merge(lo + r, m, step)
            for i in range(lo + r, lo + m - r, step):
                yield (i, i + r)
        else:
            yield (lo, lo + r)

    def sort(lo, hi):
        if hi - lo >= 1:
            mid = lo + (hi - lo) // 2
            yield from sort(lo, mid)
            yield from sort(mid + 1, hi)
            yield from merge(lo, hi - lo + 1, 1)
    return list(sort(0, n - 1))


def bitonic(n):
    out, k = [], 2
    while k <= n:
        j = k // 2
        while j >= 1:
            for i in range(n):
                l = i ^ j
                if l > i:
                    out.append((i, l) if (i & k) == 0 else (l, i))
            j //= 2
        k *= 2
    return out


def depth(net, n):
    layer = [0] * n
    for a, b in net:
        d = max(layer[a], layer[b]) + 1
        layer[a] = layer[b] = d
    return max(layer) if net else 0


def run_network(net, X):
    X = X.copy()
    for a, b in net:
        lo, hi = np.minimum(X[:, a], X[:, b]), np.maximum(X[:, a], X[:, b])
        X[:, a], X[:, b] = lo, hi
    return X


# ---------------------------------------------------------------- Boolean functions on the cube
def monotone_functions(n):
    """Truth tables (as integers over the 2^n inputs) of the monotone functions of n variables, by doubling."""
    fs = [0, 1]
    for k in range(1, n + 1):
        half = 1 << (k - 1)
        fs = [f0 | (f1 << half) for f0 in fs for f1 in fs if f0 & ~f1 == 0]
    return fs


def count_monotone_by_doubling(prev):
    a = np.array(prev, dtype=np.uint64)
    total = 0
    for s in range(0, len(a), 512):
        total += int(((a[s:s + 512, None] & ~a[None, :]) == 0).sum())
    return total


def min_max_degree(n):
    size = 2 ** (n - 1) + 1
    best = None
    for S in itertools.combinations(range(2 ** n), size):
        s = set(S)
        m = max(sum((v ^ (1 << b)) in s for b in range(n)) for v in S)
        best = m if best is None else min(best, m)
    return best
