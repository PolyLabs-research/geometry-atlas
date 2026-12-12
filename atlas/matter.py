"""Tools for stop 45 (statistical mechanics, structure of matter): Ising ground states by enumeration, perfect
matchings, the square-lattice Ising transfer matrix without storing it, Voronoi cells, finite subgroups of a point
group, the six-vertex (ice) transfer matrix in its half-filled sector."""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh


def antiferro_ground(n, edges):
    """Enumerate all 2^n spin assignments (bits); return (least number of unsatisfied edges, the assignments reaching it)."""
    x = np.arange(1 << n, dtype=np.uint32)
    bad = np.zeros(len(x), dtype=np.int16)
    for a, b in edges:
        bad += (((x >> a) ^ (x >> b)) & 1) == 0
    m = int(bad.min())
    return m, x[bad == m]


def perfect_matchings(adj):
    n = len(adj)
    def count(free):
        if not free:
            return 1
        v = min(free)
        return sum(count(free - {v, w}) for w in adj[v] if w in free)
    return count(frozenset(range(n)))


def ising_transfer_logmax(K, L):
    """ln of the largest eigenvalue of the symmetric row-to-row transfer matrix of the square-lattice Ising model on a
    cylinder of circumference L (applied without storing it)."""
    n = 1 << L
    spins = 1 - 2 * ((np.arange(n)[:, None] >> np.arange(L)[None, :]) & 1)
    horiz = np.exp(0.5 * K * (spins * np.roll(spins, -1, axis=1)).sum(axis=1))       # D^(1/2)
    m = np.array([[math.exp(K), math.exp(-K)], [math.exp(-K), math.exp(K)]])

    def apply(v):
        w = (horiz * v).reshape([2] * L)
        for ax in range(L):
            w = np.moveaxis(np.tensordot(m, w, axes=([1], [ax])), 0, ax)
        return horiz * w.reshape(n)

    op = LinearOperator((n, n), matvec=apply, dtype=float)
    val = eigsh(op, k=1, which="LA", return_eigenvectors=False, tol=1e-14)[0]
    return math.log(val)


def subgroups(elements, key, mul):
    """All subgroups of a finite group (elements hashable via key), by closing generating sets, growing one generator at a time."""
    def close(gens):
        S = {key(g): g for g in gens}
        front = list(gens)
        while front:
            nxt = []
            for a in front:
                for b in gens:
                    c = mul(a, b)
                    if key(c) not in S:
                        S[key(c)] = c
                        nxt.append(c)
            front = nxt
        return S

    ident = mul(elements[0], np.linalg.inv(elements[0]))
    found = {frozenset([key(ident)]): [ident]}
    frontier = list(found.items())
    while frontier:
        nxt = []
        for ks, gs in frontier:
            for g in elements:
                if key(g) in ks:
                    continue
                S = close(gs + [g])
                fk = frozenset(S)
                if fk not in found:
                    found[fk] = list(S.values())
                    nxt.append((fk, found[fk]))
        frontier = nxt
    return list(found.values())


def ice_logmax(L):
    """ln of the largest eigenvalue of the six-vertex (ice rule, all weights 1) transfer matrix on a cylinder of even
    circumference L, within the sector with L/2 up arrows. Rows of vertical arrows a (below) and b (above); the
    horizontal arrows round the row must make two arrows in and two out at every vertex."""
    states = [s for s in range(1 << L) if bin(s).count("1") == L // 2]
    S = np.array(states)
    bits = (S[:, None] >> np.arange(L)[None, :]) & 1
    N = len(S)
    A = np.repeat(bits, N, axis=0)
    B = np.tile(bits, (N, 1))
    P = np.broadcast_to(np.eye(2), (N * N, 2, 2)).copy()
    for i in range(L):
        a, b = A[:, i], B[:, i]
        M = np.zeros((N * N, 2, 2))
        for h in (0, 1):
            for hp in (0, 1):
                into = a + (1 - b) + h + (1 - hp)                   # up below, down above, right on the left, left on the right
                M[:, h, hp] = into == 2
        P = np.einsum("nij,njk->nik", P, M)
    T = (P[:, 0, 0] + P[:, 1, 1]).reshape(N, N)
    return math.log(float(np.max(np.linalg.eigvals(T).real))), T


def ice_full_logmax(L):
    """The same over all 2^L rows (all sectors), for small L: ln of the largest eigenvalue of the whole transfer matrix."""
    S = np.arange(1 << L)
    bits = (S[:, None] >> np.arange(L)[None, :]) & 1
    N = len(S)
    A = np.repeat(bits, N, axis=0)
    B = np.tile(bits, (N, 1))
    P = np.broadcast_to(np.eye(2), (N * N, 2, 2)).copy()
    for i in range(L):
        a, b = A[:, i], B[:, i]
        M = np.zeros((N * N, 2, 2))
        for h in (0, 1):
            for hp in (0, 1):
                M[:, h, hp] = (a + (1 - b) + h + (1 - hp)) == 2
        P = np.einsum("nij,njk->nik", P, M)
    T = (P[:, 0, 0] + P[:, 1, 1]).reshape(N, N)
    return math.log(float(np.max(np.linalg.eigvals(T).real)))
