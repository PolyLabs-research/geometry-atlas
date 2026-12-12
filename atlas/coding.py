"""Tools for stop 51 (information and communication): binary codes as sets of cube corners, Construction A, the
sphere-packing parameters, Blahut-Arimoto, Lovasz's theta, independence numbers."""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.optimize import minimize_scalar


def popcount(a):
    a = np.asarray(a, dtype=np.uint64)
    c = np.zeros(a.shape, dtype=np.int64)
    for s in range(64):
        c += ((a >> np.uint64(s)) & np.uint64(1)).astype(np.int64)
    return c


def hamming_code(r):
    """Words of length n = 2^r - 1 whose syndrome (xor of the positions 1..n of their ones) is 0, as integers."""
    n = 2 ** r - 1
    w = np.arange(2 ** n, dtype=np.int64)
    syn = np.zeros(2 ** n, dtype=np.int64)
    for j in range(n):
        syn ^= np.where((w >> j) & 1, j + 1, 0)
    return n, w[syn == 0]


def weight_counts(code):
    vals, counts = np.unique(popcount(code), return_counts=True)
    return {str(int(v)): int(c) for v, c in zip(vals, counts)}


def balls_cover_once(code, n, t):
    """True if every word of length n is within distance t of exactly one codeword."""
    words = np.arange(2 ** n, dtype=np.uint64)
    cnt = np.zeros(2 ** n, dtype=np.int64)
    for c in np.asarray(code, dtype=np.uint64):
        cnt += popcount(words ^ c) <= t
    return bool((cnt == 1).all())


def supports(code, w):
    return [tuple(j for j in range(64) if (int(c) >> j) & 1) for c in code if bin(int(c)).count("1") == w]


def covers_each_once(blocks, points, k):
    """Every k-subset of the points lies in exactly one block."""
    seen = {}
    for b in blocks:
        for s in itertools.combinations(b, k):
            seen[s] = seen.get(s, 0) + 1
    return len(seen) == math.comb(points, k) and set(seen.values()) == {1}


def gf2_mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a, b = a << 1, b >> 1
    return out


def gf2_mod(a, m):
    dm = m.bit_length() - 1
    while a and a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a


def code_automorphisms(code, n):
    S = set(int(c) for c in code)
    count = 0
    for p in itertools.permutations(range(n)):
        if all(sum(1 << p[j] for j in range(n) if (c >> j) & 1) in S for c in S):
            count += 1
    return count


def isomorphic_blocks(a, b, n):
    B = {frozenset(x) for x in b}
    for p in itertools.permutations(range(n)):
        if {frozenset(p[i] for i in x) for x in a} == B:
            return list(p)
    return None


def construction_a(code, n, box=3, max_norm2=12):
    """Integer vectors with entries in [-box, box] whose residues mod 2 form a codeword; returns them with |x|^2 <= max_norm2."""
    S = set(int(c) for c in code)
    rng = np.arange(-box, box + 1)
    X = np.array(np.meshgrid(*[rng] * n, indexing="ij")).reshape(n, -1).T.astype(np.int8)
    res = ((X % 2) * (1 << np.arange(n))).sum(1)
    keep = np.isin(res, list(S)) & ((X.astype(np.int64) ** 2).sum(1) <= max_norm2)
    return X[keep].astype(np.int64)


def perfect_parameters(nmax, tmax):
    out = []
    for t in range(2, tmax + 1):
        for n in range(2 * t + 2, nmax + 1):
            v = sum(math.comb(n, i) for i in range(t + 1))
            if v & (v - 1) == 0:
                out.append((n, t, v))
    return out


def blahut_arimoto(W, tol=1e-13, iters=100000):
    """Capacity (bits) of the channel W[x, y] = P(y | x); returns (capacity, input distribution, gap between bounds)."""
    W = np.asarray(W, dtype=float)
    p = np.full(W.shape[0], 1 / W.shape[0])
    for _ in range(iters):
        r = p @ W
        with np.errstate(divide="ignore", invalid="ignore"):
            D = np.where(W > 0, W * np.log2(np.where(W > 0, W, 1) / r[None, :]), 0).sum(1)
        lower, upper = float(np.log2((p * 2 ** D).sum())), float(D.max())
        if upper - lower < tol:
            break
        p = p * 2 ** D
        p /= p.sum()
    return lower, p, upper - lower


def lovasz_theta_symmetric(A):
    """min over x of the largest eigenvalue of J + x A (Lovasz's theta when the symmetries move any edge to any edge)."""
    n = len(A)
    J = np.ones((n, n))
    f = lambda x: float(np.linalg.eigvalsh(J + x * A).max())
    res = minimize_scalar(f, bounds=(-float(n), 0.0), method="bounded", options={"xatol": 1e-13})
    return res.fun, res.x


def independence_number(adj):
    """Exact, by branch and bound over bitmasks; adj = list of neighbour bitmasks."""
    n = len(adj)
    best = 0

    def go(cand, size):
        nonlocal best
        if cand == 0:
            best = max(best, size)
            return
        if size + bin(cand).count("1") <= best:
            return
        v = (cand & -cand).bit_length() - 1
        go(cand & ~adj[v] & ~(1 << v), size + 1)
        go(cand & ~(1 << v), size)
    go((1 << n) - 1, 0)
    return best


def lovasz_theta_ternary(A, steps=200):
    """Amendment 1: the same minimum by ternary search on [-n, 0] (the function is convex in x)."""
    n = len(A)
    J = np.ones((n, n))
    f = lambda x: float(np.linalg.eigvalsh(J + x * A).max())
    lo, hi = -float(n), 0.0
    for _ in range(steps):
        a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if f(a) <= f(b):
            hi = b
        else:
            lo = a
    x = (lo + hi) / 2
    return f(x), x
