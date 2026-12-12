"""Tools for stop 44 (probability): hitting times by distance layers, cover times over (visited set, position), the
ballot count, Watson's lattice integral, exact sums of dice, Bareiss determinants, connected edge sets."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.integrate import quad
from scipy.special import i0e


def distance_layers(adj, start=0):
    n = len(adj)
    dist = [-1] * n
    dist[start] = 0
    front = [start]
    while front:
        nxt = []
        for u in front:
            for w in adj[u]:
                if dist[w] < 0:
                    dist[w] = dist[u] + 1
                    nxt.append(w)
        front = nxt
    return dist


def intersection_numbers(adj, start=0):
    """(c_i, a_i, b_i) for each layer if the distance layers from `start` are equitable (every corner of a layer has the
    same numbers of neighbours one layer in, in the same layer, one layer out); None otherwise."""
    dist = distance_layers(adj, start)
    D = max(dist)
    out = []
    for i in range(D + 1):
        seen = {tuple(sum(1 for w in adj[u] if dist[w] == i + s) for s in (-1, 0, 1)) for u in range(len(adj)) if dist[u] == i}
        if len(seen) != 1:
            return None
        out.append(seen.pop())
    return out


def layered_hitting(cab, degree):
    """Exact mean hitting times to layer 0 from each layer, for the walk on the layers."""
    D = len(cab) - 1
    # h_i = 1 + (c_i h_(i-1) + a_i h_i + b_i h_(i+1))/d, h_0 = 0; solve by expressing h_(i+1) through h_i, h_(i-1)
    # easier: the walk on layers is a birth-death chain; use the formula with flows: from i to i-1 takes
    # g_i = (d + b_i g_(i+1)... ) -- solve the tridiagonal system directly in fractions
    n = D
    A = [[Fraction(0)] * (n + 1) for _ in range(n)]
    for i in range(1, D + 1):
        c, a, b = cab[i]
        row = A[i - 1]
        row[i - 1] += Fraction(degree - a)
        if i - 1 >= 1:
            row[i - 2] -= c
        if i + 1 <= D:
            row[i] -= b
        row[n] = Fraction(degree)
    for col in range(n):                                                # Gauss on fractions (small)
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        A[col] = [x / A[col][col] for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    return [Fraction(0)] + [A[i][n] for i in range(n)]


def full_hitting(adj, target):
    """Exact hitting times to `target` from every corner (fractions; for small graphs)."""
    n = len(adj)
    idx = [v for v in range(n) if v != target]
    pos = {v: i for i, v in enumerate(idx)}
    m = len(idx)
    A = [[Fraction(0)] * (m + 1) for _ in range(m)]
    for v in idx:
        r = A[pos[v]]
        d = len(adj[v])
        r[pos[v]] += d
        for w in adj[v]:
            if w != target:
                r[pos[w]] -= 1
        r[m] = Fraction(d)
    for col in range(m):
        piv = next(r for r in range(col, m) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        A[col] = [x / A[col][col] for x in A[col]]
        for r in range(m):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    out = [Fraction(0)] * n
    for v in idx:
        out[v] = A[pos[v]][m]
    return out


def cover_time(adj, start=0):
    """Mean time for the walk from `start` to visit every corner: over states (visited set, position), sets taken
    from the largest down, a linear system over the positions in each set."""
    n = len(adj)
    full = (1 << n) - 1
    E = {}
    for size in range(n, 0, -1):
        for combo in itertools.combinations(range(n), size):
            S = sum(1 << v for v in combo)
            if S == full:
                for v in combo:
                    E[(S, v)] = 0.0
                continue
            k = len(combo)
            pos = {v: i for i, v in enumerate(combo)}
            M = np.eye(k)
            rhs = np.ones(k)
            for v in combo:
                d = len(adj[v])
                for w in adj[v]:
                    if S >> w & 1:
                        M[pos[v], pos[w]] -= 1 / d
                    else:
                        rhs[pos[v]] += E[(S | 1 << w, w)] / d
            x = np.linalg.solve(M, rhs)
            for v in combo:
                E[(S, v)] = float(x[pos[v]])
    return E[(1 << start, start)]


def ballot_ahead(a, b):
    """Number of orders of a A's and b B's in which A is strictly ahead after every count."""
    ways = {(0, 0): 1}
    for i in range(a + 1):
        for j in range(b + 1):
            if (i, j) == (0, 0):
                continue
            if i <= j:
                ways[(i, j)] = 0
                continue
            ways[(i, j)] = ways.get((i - 1, j), 0) + ways.get((i, j - 1), 0)
    return ways[(a, b)]


def watson_integral(T=1e4):
    """u = integral over t > 0 of exp(-t) I_0(t/3)^3, numerically to T plus the first two terms of the tail."""
    f = lambda t: i0e(t / 3) ** 3
    total = 0.0
    edges = [0, 1, 10, 100, 1000, T]
    for a, b in zip(edges, edges[1:]):
        total += quad(f, a, b, epsabs=1e-14, epsrel=1e-13, limit=500)[0]
    c = (3 / (2 * math.pi)) ** 1.5
    tail = c * (2 / math.sqrt(T) + (9 / 8) * (2 / 3) * T ** -1.5)
    return total + tail


def dice_sum(k, n):
    """Exact probabilities of the sums n .. nk of n fair k-sided dice (floats by repeated convolution)."""
    p = np.ones(k) / k
    out = np.array([1.0])
    for _ in range(n):
        out = np.convolve(out, p)
    return out


def bareiss_det(M):
    """Determinant of a whole-number matrix by Bareiss's fraction-free elimination."""
    A = [list(map(int, r)) for r in M]
    n = len(A)
    prev, sign = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]
            sign = -sign
        akk = A[k][k]
        for i in range(k + 1, n):
            aik = A[i][k]
            rowi, rowk = A[i], A[k]
            for j in range(k + 1, n):
                rowi[j] = (rowi[j] * akk - aik * rowk[j]) // prev
            rowi[k] = 0
        prev = akk
    return sign * A[n - 1][n - 1]


def connected(n, edges):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    comps = n
    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
            comps -= 1
    return comps == 1


def equitable_refinement(adj, target):
    """Colour refinement from the partition {target}, rest: each corner's colour is refined by the counts of its
    neighbours' colours until nothing changes. The result is equitable with {target} a class of its own."""
    n = len(adj)
    col = [0 if v == target else 1 for v in range(n)]
    while True:
        sig = [(col[v], tuple(sorted(col[w] for w in adj[v]))) for v in range(n)]
        names = {s: i for i, s in enumerate(sorted(set(sig)))}
        new = [names[s] for s in sig]
        if len(set(new)) == len(set(col)):
            return new
        col = new


def quotient_hitting(adj, target):
    """Exact hitting times to `target`, constant on the classes of an equitable partition with {target} alone; solved on
    the quotient in fractions. Returns (times per corner, number of classes)."""
    col = equitable_refinement(adj, target)
    k = max(col) + 1
    rep = {}
    for v in range(len(adj)):
        rep.setdefault(col[v], v)
    t = col[target]
    others = [c for c in range(k) if c != t]
    pos = {c: i for i, c in enumerate(others)}
    m = len(others)
    A = [[Fraction(0)] * (m + 1) for _ in range(m)]
    for c in others:
        v = rep[c]
        d = len(adj[v])
        row = A[pos[c]]
        row[pos[c]] += d
        for w in adj[v]:
            if col[w] != t:
                row[pos[col[w]]] -= 1
        row[m] = Fraction(d)
    for cc in range(m):
        piv = next(r for r in range(cc, m) if A[r][cc] != 0)
        A[cc], A[piv] = A[piv], A[cc]
        A[cc] = [x / A[cc][cc] for x in A[cc]]
        for r in range(m):
            if r != cc and A[r][cc] != 0:
                f = A[r][cc]
                A[r] = [x - f * y for x, y in zip(A[r], A[cc])]
    h = {t: Fraction(0)}
    for c in others:
        h[c] = A[pos[c]][m]
    return [h[col[v]] for v in range(len(adj))], k
