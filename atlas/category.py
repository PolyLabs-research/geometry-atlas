"""Tools for stop 11: quotient complexes with their cell maps, the orbit category of a finite group,
mapping cones, lattices of boundaries, the bar resolution.
"""
from __future__ import annotations

import itertools
from collections import defaultdict, deque

import numpy as np

from atlas.ktheory import xgcd
from atlas.stop08.build import smith
from atlas.topology import generated, invariant_factors, sort_sign


# ---------------------------------------------------------------- whole-number linear algebra on sparse matrices
def smith_sparse(rows):
    """(rank, invariant factors above 1) of a sparse whole-number matrix given as a list of {column: value}.
    Entries +1 and -1 are used as pivots, pass after pass; what is left goes to a dense Smith form."""
    R = [dict(r) for r in rows]
    cols = defaultdict(set)
    for i, r in enumerate(R):
        for c in r:
            cols[c].add(i)
    rank, again = 0, True
    while again:
        again = False
        for i in range(len(R)):
            prow = R[i]
            units = [c for c, v in prow.items() if v == 1 or v == -1]
            if not units:
                continue
            c = min(units, key=lambda c: len(cols[c]))
            u = prow[c]
            for i2 in list(cols[c]):
                if i2 == i:
                    continue
                r2 = R[i2]
                f = r2[c] * u
                for c2, v in prow.items():
                    nv = r2.get(c2, 0) - f * v
                    if nv:
                        r2[c2] = nv
                        cols[c2].add(i2)
                    else:
                        r2.pop(c2, None)
                        cols[c2].discard(i2)
                if i2 < i:
                    again = True
            for c2 in prow:
                cols[c2].discard(i)
            R[i] = {}
            rank += 1
    live = [r for r in R if r]
    if not live:
        return rank, []
    used = sorted({c for r in live for c in r})
    pos = {c: k for k, c in enumerate(used)}
    dense = [[0] * len(used) for _ in live]
    for a, r in enumerate(live):
        for c, v in r.items():
            dense[a][pos[c]] = v
    diag = smith(dense)
    return rank + len(diag), [d for d in diag if d > 1]


def homology_from(cells, matrices):
    """cells[n] = number of n-cells; matrices[n - 1] = rows of the boundary from n-cells to (n-1)-cells.
    Returns [(betti, torsion)] for degrees 0 .. len(matrices) - 1 (the top degree is left out: it would need
    the next boundary)."""
    info = [(0, [])] + [smith_sparse(m) for m in matrices]
    return [(cells[n] - info[n][0] - info[n + 1][0], info[n + 1][1]) for n in range(len(matrices))]


class Lattice:
    """A lattice of whole-number vectors (sparse, {index: value}) kept in echelon form, for membership tests."""

    def __init__(self, vectors=()):
        self.basis = {}
        for v in vectors:
            self.add(v)

    def add(self, v):
        v = {i: x for i, x in v.items() if x}
        while v:
            i = max(v)
            b = self.basis.get(i)
            if b is None:
                self.basis[i] = v if v[i] > 0 else {j: -x for j, x in v.items()}
                return
            g, s, t = xgcd(b[i], v[i])
            p, q = v[i] // g, b[i] // g
            nb, nv = {}, {}
            for j in set(b) | set(v):
                x, y = b.get(j, 0), v.get(j, 0)
                a, c = s * x + t * y, p * x - q * y
                if a:
                    nb[j] = a
                if c:
                    nv[j] = c
            self.basis[i], v = nb, nv

    def contains(self, v):
        v = {i: x for i, x in v.items() if x}
        while v:
            i = max(v)
            b = self.basis.get(i)
            if b is None or v[i] % b[i]:
                return False
            q = v[i] // b[i]
            for j, x in b.items():
                y = v.get(j, 0) - q * x
                if y:
                    v[j] = y
                else:
                    v.pop(j, None)
        return True


# ---------------------------------------------------------------- quotient complexes and cell maps
class Quotient:
    """The quotient of a simplicial complex by a group acting freely on its simplices.
    simplices[k] = k-simplices as sorted vertex tuples; perms = the group as vertex permutations.
    reps[k]: one simplex per orbit; where[k][simplex] = (orbit number, sign): the simplex with its vertices
    in increasing order is sign times the orbit's cell. cols[k][j] = boundary of k-cell j as {(k-1)-cell: value}."""

    def __init__(self, simplices, perms):
        self.reps, self.where = [], []
        for simp in simplices:
            seen, replist = {}, []
            for s in simp:
                if s in seen:
                    continue
                ri, before = len(replist), len(seen)
                replist.append(s)
                for p in perms:
                    img = [int(p[v]) for v in s]
                    seen[tuple(sorted(img))] = (ri, sort_sign(img))
                if len(seen) - before != len(perms):
                    raise RuntimeError("the action is not free on simplices")
            self.reps.append(replist)
            self.where.append(seen)
        self.cells = [len(r) for r in self.reps]
        self.cols = [None]
        for k in range(1, len(simplices)):
            out = []
            for s in self.reps[k]:
                col = defaultdict(int)
                for i in range(len(s)):
                    ri, sg = self.where[k - 1][s[:i] + s[i + 1:]]
                    col[ri] += (-1) ** i * sg
                out.append({i: v for i, v in col.items() if v})
            self.cols.append(out)

    def rows(self, k):
        """The boundary from k-cells to (k-1)-cells as rows {column: value}."""
        R = [dict() for _ in range(self.cells[k - 1])]
        for j, col in enumerate(self.cols[k]):
            for i, v in col.items():
                R[i][j] = v
        return R

    def transposed(self, k):
        return [dict(col) for col in self.cols[k]]


def cell_map(source, target, vertex_map):
    """The map of cells induced by a vertex map that sends simplices to simplices and orbits into orbits.
    Returns, per dimension, (target cell numbers, signs) as arrays."""
    out = []
    for k, reps in enumerate(source.reps):
        idx, sgn = np.empty(len(reps), dtype=np.int64), np.empty(len(reps), dtype=np.int64)
        for j, s in enumerate(reps):
            w = [int(vertex_map[v]) for v in s]
            ri, sg = target.where[k][tuple(sorted(w))]
            idx[j], sgn[j] = ri, sg * sort_sign(w)
        out.append((idx, sgn))
    return out


def is_chain_map(source, target, F):
    """Does the cell map commute with the boundaries?"""
    for k in range(1, len(source.cells)):
        idx, sgn = F[k]
        idx1, sgn1 = F[k - 1]
        for j, col in enumerate(source.cols[k]):
            left = defaultdict(int)
            for i, c in col.items():
                left[int(idx1[i])] += c * int(sgn1[i])
            right = target.cols[k][int(idx[j])]
            s = int(sgn[j])
            if {i: v for i, v in left.items() if v} != {i: s * v for i, v in right.items()}:
                return False
    return True


def fundamental_cycle(top):
    """Signs on the top simplices (sorted tuples) of a closed oriented pseudo-manifold that make their sum a cycle."""
    by_face = defaultdict(list)
    for a, s in enumerate(top):
        for i in range(len(s)):
            by_face[s[:i] + s[i + 1:]].append((a, (-1) ** i))
    assert all(len(v) == 2 for v in by_face.values())
    coef, queue = {0: 1}, deque([0])
    while queue:
        a = queue.popleft()
        s = top[a]
        for i in range(len(s)):
            (a1, e1), (a2, e2) = by_face[s[:i] + s[i + 1:]]
            other, e_other, e_self = (a2, e2, e1) if a1 == a else (a1, e1, e2)
            want = -coef[a] * e_self * e_other
            if other not in coef:
                coef[other] = want
                queue.append(other)
            elif coef[other] != want:
                raise RuntimeError("not orientable")
    return [coef[a] for a in range(len(top))]


def cone_homology(source, target, F):
    """Homology (degrees 0 .. top + 1) of the mapping cone of a cell map: cone_n = source_(n-1) + target_n,
    boundary (c, d) -> (-boundary c, F c + boundary d)."""
    top = len(source.cells) - 1
    size = lambda X, n: X.cells[n] if 0 <= n <= top else 0
    cells = [size(source, n - 1) + size(target, n) for n in range(top + 2)]
    mats = []
    for n in range(1, top + 2):
        off = size(source, n - 2)                                    # rows: source_(n-2) then target_(n-1)
        R = [dict() for _ in range(cells[n - 1])]
        for j in range(size(source, n - 1)):                         # columns: source_(n-1) then target_n
            if n >= 2:
                for i, v in source.cols[n - 1][j].items():
                    R[i][j] = -v
            R[off + int(F[n - 1][0][j])][j] = int(F[n - 1][1][j])
        base = size(source, n - 1)
        for j in range(size(target, n)):
            for i, v in target.cols[n][j].items():
                R[off + i][base + j] = v
        mats.append(R)
    mats.append([])                                                  # nothing above the top degree
    info = [(0, [])] + [smith_sparse(m) for m in mats]
    return [(cells[n] - info[n][0] - info[n + 1][0], info[n + 1][1]) for n in range(top + 2)]


# ---------------------------------------------------------------- the orbit category of a finite group
def conjugate(T, inv, a, S):
    """a^-1 S a."""
    return frozenset(int(T[T[inv[a], s], a]) for s in S)


def arrows(T, inv, H, K):
    """The maps G/H -> G/K: cosets aK with a^-1 H a inside K, each given by its smallest element."""
    out = set()
    for a in range(len(T)):
        if conjugate(T, inv, a, H) <= K:
            out.add(min(int(T[a, k]) for k in K))
    return sorted(out)


def commutator_subgroup(T, inv, H, e):
    return generated(T, sorted({int(T[T[a, b], T[inv[a], inv[b]]]) for a in H for b in H}), e)


def abelian_quotient(T, big, small, e):
    """Invariant factors of big / small, for a normal subgroup with abelian quotient."""
    coset = {h: frozenset(int(T[h, k]) for k in small) for h in big}
    cosets = sorted(set(coset.values()), key=sorted)
    rep = {c: min(c) for c in cosets}
    return invariant_factors(cosets, lambda c1, c2: coset[int(T[rep[c1], rep[c2]])], coset[e])


def paths_from(edges, n, start):
    """Breadth-first tree in a graph: for each vertex the list of directed edges (u, v) from start to it."""
    nb = defaultdict(list)
    for u, v in edges:
        nb[u].append(v)
        nb[v].append(u)
    parent, queue = {start: None}, deque([start])
    while queue:
        u = queue.popleft()
        for v in sorted(nb[u]):
            if v not in parent:
                parent[v] = u
                queue.append(v)
    assert len(parent) == n
    out = {}
    for v in range(n):
        path, x = [], v
        while parent[x] is not None:
            path.append((parent[x], x))
            x = parent[x]
        out[v] = path[::-1]
    return out


def path_chain(X, path, vertex_map=None):
    """The 1-chain of the quotient X that a path of directed edges becomes (after an optional vertex map)."""
    z = defaultdict(int)
    for u, v in path:
        if vertex_map is not None:
            u, v = int(vertex_map[u]), int(vertex_map[v])
        ri, sg = X.where[1][(u, v) if u < v else (v, u)]
        z[ri] += sg if u < v else -sg
    return {i: c for i, c in z.items() if c}


# ---------------------------------------------------------------- the bar resolution
def bar_matrices(T, H, e, top):
    """Boundary matrices (as rows) of the normalised bar complex of the group H with trivial coefficients,
    degrees 1 .. top. Returns (cells, matrices)."""
    els = [h for h in sorted(H) if h != e]
    m = len(els)
    num = {h: i for i, h in enumerate(els)}
    index = lambda tup: sum(num[h] * m ** i for i, h in enumerate(tup))
    cells = [m ** n for n in range(top + 1)]
    mats = []
    for n in range(1, top + 1):
        R = [dict() for _ in range(cells[n - 1])]
        for tup in itertools.product(els, repeat=n):
            col = defaultdict(int)
            col[index(tup[1:])] += 1
            for i in range(n - 1):
                p = int(T[tup[i], tup[i + 1]])
                if p != e:
                    col[index(tup[:i] + (p,) + tup[i + 2:])] += (-1) ** (i + 1)
            col[index(tup[:-1])] += (-1) ** n
            jj = index(tup)
            for i, v in col.items():
                if v:
                    R[i][jj] = v
        mats.append(R)
    return cells, mats
