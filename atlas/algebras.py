"""Tools for stop 58 (general algebraic systems): Todd-Coxeter coset enumeration for Coxeter presentations, Latin squares,
semigroups, free distributive lattices, Steiner quasigroups."""
from __future__ import annotations

import itertools
import math
from collections import deque


# ---------------------------------------------------------------- Todd-Coxeter (generators are involutions)
def coxeter_relators(M):
    n = len(M)
    return [[i, j] * M[i][j] for i in range(n) for j in range(i + 1, n)]


def todd_coxeter(ngens, relators, subgroup, limit=2_000_000):
    """Haselgrove-Leech-Trotter enumeration of the cosets of <subgroup words>; every generator is its own inverse.
    Returns (index, coset table of the live cosets renumbered from 0, cosets defined)."""
    table = [[None] * ngens]
    parent = [0]
    defined = 1

    def rep(c):
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    def merge(a, b, q):
        a, b = rep(a), rep(b)
        if a == b:
            return
        if a > b:
            a, b = b, a
        parent[b] = a
        q.append(b)

    def coincidence(a, b):
        q = []
        merge(a, b, q)
        i = 0
        while i < len(q):
            e = q[i]
            i += 1
            for x in range(ngens):
                f = table[e][x]
                if f is None:
                    continue
                table[e][x] = None
                if table[f][x] == e:
                    table[f][x] = None
                e1, f1 = rep(e), rep(f)
                if table[e1][x] is not None:
                    merge(f1, table[e1][x], q)
                elif table[f1][x] is not None:
                    merge(e1, table[f1][x], q)
                else:
                    table[e1][x] = f1
                    table[f1][x] = e1

    def new_coset(c, x):
        nonlocal defined
        d = len(table)
        if d >= limit:
            raise RuntimeError("coset limit")
        table.append([None] * ngens)
        parent.append(d)
        table[c][x] = d
        table[d][x] = c
        defined += 1
        return d

    def scan_fill(c, w):
        while True:
            if rep(c) != c:
                return
            f, i = c, 0
            b, j = c, len(w) - 1
            while i <= j and table[f][w[i]] is not None:
                f = table[f][w[i]]
                i += 1
            if i > j:
                if f != b:
                    coincidence(f, b)
                return
            while j >= i and table[b][w[j]] is not None:
                b = table[b][w[j]]
                j -= 1
            if j < i:
                coincidence(f, b)
                return
            if i == j:
                table[f][w[i]] = b
                table[b][w[i]] = f
                return
            new_coset(f, w[i])

    for w in subgroup:
        scan_fill(0, w)
    c = 0
    while c < len(table):
        if rep(c) == c:
            for r in relators:
                scan_fill(c, r)
                if rep(c) != c:
                    break
            if rep(c) == c:
                for x in range(ngens):
                    if table[c][x] is None:
                        new_coset(c, x)
        c += 1
    live = [k for k in range(len(table)) if rep(k) == k]
    num = {k: i for i, k in enumerate(live)}
    out = [[num[rep(table[k][x])] for x in range(ngens)] for k in live]
    return len(live), out, defined


def chain_order(M):
    n = len(M)
    if n == 1:
        return 2, [2]
    idx, _, _ = todd_coxeter(n, coxeter_relators(M), [[i] for i in range(n - 1)])
    sub, steps = chain_order([row[:n - 1] for row in M[:n - 1]])
    return idx * sub, steps + [idx]


def lengths_from_table(table):
    dist = [None] * len(table)
    dist[0] = 0
    q = deque([0])
    while q:
        c = q.popleft()
        for d in table[c]:
            if dist[d] is None:
                dist[d] = dist[c] + 1
                q.append(d)
    counts = [0] * (max(dist) + 1)
    for d in dist:
        counts[d] += 1
    return counts


def poincare(degrees):
    p = [1]
    for d in degrees:
        q = [0] * (len(p) + d - 1)
        for i, a in enumerate(p):
            for k in range(d):
                q[i + k] += a
        p = q
    return p


# ---------------------------------------------------------------- Latin squares
def reduced_latin(n):
    if n <= 2:
        return 1
    grid = [[None] * n for _ in range(n)]
    for j in range(n):
        grid[0][j] = j
        grid[j][0] = j
    rows = [set(range(n)) - {i} for i in range(n)]
    cols = [set(range(n)) - {j} for j in range(n)]
    rows[0] = set(); cols[0] = set()
    cells = [(i, j) for i in range(1, n) for j in range(1, n)]
    count = 0

    def go(k):
        nonlocal count
        if k == len(cells):
            count += 1
            return
        i, j = cells[k]
        for v in list(rows[i] & cols[j]):
            rows[i].discard(v); cols[j].discard(v)
            go(k + 1)
            rows[i].add(v); cols[j].add(v)
    go(0)
    return count


# ---------------------------------------------------------------- semigroups
def count_semigroups(n):
    T = [[-1] * n for _ in range(n)]
    cells = [(a, b) for a in range(n) for b in range(n)]
    count = 0

    def consistent():
        for x in range(n):
            for y in range(n):
                xy = T[x][y]
                if xy < 0:
                    continue
                for z in range(n):
                    yz = T[y][z]
                    if yz < 0:
                        continue
                    l, r = T[xy][z], T[x][yz]
                    if l >= 0 and r >= 0 and l != r:
                        return False
        return True

    def go(k):
        nonlocal count
        if k == len(cells):
            count += 1
            return
        a, b = cells[k]
        for v in range(n):
            T[a][b] = v
            if consistent():
                go(k + 1)
        T[a][b] = -1
    go(0)
    return count


# ---------------------------------------------------------------- free distributive lattices
def free_distributive(n):
    N = 1 << n
    gens = [sum(1 << t for t in range(N) if (t >> i) & 1) for i in range(n)]
    S = set(gens)
    todo = list(gens)
    while todo:
        a = todo.pop()
        for b in list(S):
            for c in (a & b, a | b):
                if c not in S:
                    S.add(c)
                    todo.append(c)
    return len(S)


# ---------------------------------------------------------------- Steiner quasigroups
def steiner_quasigroups(v):
    T = [[None] * v for _ in range(v)]
    for x in range(v):
        T[x][x] = x
    pairs = [(x, y) for x in range(v) for y in range(x + 1, v)]
    count, latin_ok = 0, True

    def setp(x, y, z):
        T[x][y] = T[y][x] = z

    def go(k):
        nonlocal count, latin_ok
        while k < len(pairs) and T[pairs[k][0]][pairs[k][1]] is not None:
            k += 1
        if k == len(pairs):
            count += 1
            latin_ok = latin_ok and all(sorted(r) == list(range(v)) for r in T) and all(sorted(T[i][j] for i in range(v)) == list(range(v)) for j in range(v))
            return
        x, y = pairs[k]
        for z in range(v):
            if z in (x, y) or T[x][z] is not None or T[y][z] is not None:
                continue
            setp(x, y, z); setp(x, z, y); setp(y, z, x)
            go(k + 1)
            T[x][y] = T[y][x] = T[x][z] = T[z][x] = T[y][z] = T[z][y] = None
    go(0)
    return count, latin_ok
