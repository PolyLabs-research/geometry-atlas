"""Cartan matrices, root systems and Lie algebra data. Exact whole-number arithmetic throughout,
except the first sieve of the search (floating point, then every survivor is re-tested exactly).

Convention: A[i][j] = <alpha_i, coroot_j> = 2 (alpha_i . alpha_j) / (alpha_j . alpha_j).
So A[long][short] = -2 or -3 and A[short][long] = -1.
Roots are whole-number vectors in the basis of simple roots; weights in the basis of fundamental weights.
"""
from __future__ import annotations

import itertools
from fractions import Fraction
from math import gcd

import numpy as np

# (A[new][old], A[old][new]) for one old node. Any other pair of negative whole numbers has
# product >= 5, so its 2x2 minor 4 - product is negative: neither finite nor affine.
PAIRS = [(0, 0), (-1, -1), (-1, -2), (-2, -1), (-1, -3), (-3, -1), (-2, -2), (-1, -4), (-4, -1)]
CHUNK = 500_000


# ---------------------------------------------------------------- small exact tools
def det(M):
    """Exact determinant of a whole-number matrix (Bareiss)."""
    M = [list(r) for r in M]
    n = len(M)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if swap is None:
                return 0
            M[k], M[swap] = M[swap], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def sub(M, idx):
    return [[M[i][j] for j in idx] for i in idx]


def inverse(M):
    n = len(M)
    a = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                a[r] = [x - a[r][c] * y for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


def null_vector(M):
    """The positive whole-number vector v, entries with no common factor, with M v = 0 (M has corank 1)."""
    n = len(M)
    rows = [[Fraction(x) for x in r] for r in M]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, n) if rows[i][c] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        rows[r] = [x / rows[r][c] for x in rows[r]]
        for i in range(n):
            if i != r and rows[i][c] != 0:
                rows[i] = [x - rows[i][c] * y for x, y in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    if len(free) != 1:
        raise ValueError("corank is not 1")
    v = [Fraction(0)] * n
    v[free[0]] = Fraction(1)
    for i, c in enumerate(piv):
        v[c] = -rows[i][free[0]]
    lcm = 1
    for x in v:
        lcm = lcm * x.denominator // gcd(lcm, x.denominator)
    w = [int(x * lcm) for x in v]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    w = [x // g for x in w]
    if all(x <= 0 for x in w):
        w = [-x for x in w]
    if not all(x > 0 for x in w):
        raise ValueError("null vector is not positive")
    return w


def transpose(M):
    return [list(r) for r in zip(*M)]


def components(M):
    n, seen, out = len(M), set(), []
    for s in range(n):
        if s in seen:
            continue
        comp, stack = [], [s]
        seen.add(s)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in range(n):
                if v not in seen and v != u and (M[u][v] != 0 or M[v][u] != 0):
                    seen.add(v)
                    stack.append(v)
        out.append(sorted(comp))
    return out


def isos(M1, M2, first_only=True):
    """Relabellings p of M1's nodes onto M2's with M1[i][k] = M2[p[i]][p[k]] for all i, k."""
    n = len(M1)
    if n != len(M2):
        return []
    sig = lambda M, i: (tuple(sorted(M[i])), tuple(sorted(M[k][i] for k in range(n))))
    s1, s2 = [sig(M1, i) for i in range(n)], [sig(M2, i) for i in range(n)]
    if sorted(s1) != sorted(s2):
        return []
    out, perm, used = [], [-1] * n, [False] * n

    def bt(i):
        if i == n:
            out.append(perm[:])
            return first_only
        for j in range(n):
            if not used[j] and s1[i] == s2[j] and all(
                    M1[i][k] == M2[j][perm[k]] and M1[k][i] == M2[perm[k]][j] for k in range(i)):
                perm[i], used[j] = j, True
                if bt(i + 1):
                    return True
                used[j] = False
        return False

    bt(0)
    return out


def iso(M1, M2):
    r = isos(M1, M2)
    return r[0] if r else None


def automorphisms(M):
    return isos(M, M, first_only=False)


# ---------------------------------------------------------------- reference matrices
def cartan_ref(name):
    fam, n = name[0], int(name[1:])
    A = [[2 if i == j else 0 for j in range(n)] for i in range(n)]

    def edge(i, j, a=-1, b=-1):
        A[i][j], A[j][i] = a, b

    if fam in "ABCF" or fam == "G":
        for i in range(n - 1):
            edge(i, i + 1)
    if fam == "B" and n >= 2:
        edge(n - 2, n - 1, -2, -1)
    if fam == "C" and n >= 2:
        edge(n - 2, n - 1, -1, -2)
    if fam == "F":
        edge(1, 2, -2, -1)
    if fam == "G":
        edge(0, 1, -1, -3)
    if fam == "D":
        for i in range(n - 2):
            edge(i, i + 1)
        edge(n - 3, n - 1)
    if fam == "E":
        for i in range(n - 2):
            edge(i, i + 1)
        edge(2, n - 1)
    return A


def finite_names(rank):
    n = rank
    names = [f"A{n}"]
    if n >= 2:
        names.append(f"B{n}")
    if n >= 3:
        names.append(f"C{n}")
    if n >= 4:
        names.append(f"D{n}")
    if n in (6, 7, 8):
        names.append(f"E{n}")
    if n == 4:
        names.append("F4")
    if n == 2:
        names.append("G2")
    return names


def name_finite(M):
    """Name of a connected finite-type matrix, by matching the references."""
    for nm in finite_names(len(M)):
        if iso(M, cartan_ref(nm)) is not None:
            return nm
    return None


# ---------------------------------------------------------------- the search
def exact_kind(C):
    """'finite', 'affine' or None for C = (finite matrix) + one new last node, by exact principal minors.
    Minors inside the old part are already positive; every minor that uses the new node is tested."""
    n = len(C) - 1
    d = det(C)
    if d < 0:
        return None
    for size in range(0, n):
        for S in itertools.combinations(range(n), size):
            if det(sub(C, list(S) + [n])) <= 0:
                return None
    return "finite" if d > 0 else "affine"


def extend_cartan(D):
    """Attach one new node to the finite connected matrix D in every way allowed by PAIRS."""
    n = len(D)
    Dinv = np.linalg.inv(np.array(D, dtype=float))
    R = np.array([p[0] for p in PAIRS], dtype=float)
    Cc = np.array([p[1] for p in PAIRS], dtype=float)
    # With two or more old nodes the pair (new, old) is a proper 2x2 minor: product 4 gives minor 0, rejected.
    nopt = 9 if n == 1 else 6
    total = nopt ** n
    stats = {"candidates": 9 ** n - 1, "rejected_by_2x2_minor": 9 ** n - total, "sieved": total - 1, "survivors": 0}
    hits = []
    for start in range(1, total, CHUNK):
        idx = np.arange(start, min(total, start + CHUNK), dtype=np.int64)
        digs = np.empty((len(idx), n), dtype=np.int64)
        t = idx.copy()
        for j in range(n):
            digs[:, j] = t % nopt
            t //= nopt
        s = 2.0 - np.einsum("ij,jk,ik->i", R[digs], Dinv, Cc[digs])  # det C = det D * s
        for q in np.where(s > -1e-9)[0]:
            stats["survivors"] += 1
            dg = digs[q]
            C = [list(row) + [PAIRS[dg[j]][1]] for j, row in enumerate(D)] + [[PAIRS[dg[j]][0] for j in range(n)] + [2]]
            k = exact_kind(C)
            if k:
                hits.append((k, C))
    return hits, stats


def classify_cartan(max_rank=9, log=print):
    out = {"finite": {1: [[[2]]]}, "affine": {1: []}, "stats": {}}
    for r in range(2, max_rank + 1):
        cls = {"finite": [], "affine": []}
        tot = {"candidates": 0, "rejected_by_2x2_minor": 0, "sieved": 0, "survivors": 0, "raw_finite": 0, "raw_affine": 0}
        for D in out["finite"][r - 1]:
            hits, st = extend_cartan(D)
            for k in st:
                tot[k] += st[k]
            for kind, C in hits:
                tot["raw_" + kind] += 1
                if not any(iso(C, X) is not None for X in cls[kind]):
                    cls[kind].append(C)
        out["finite"][r], out["affine"][r], out["stats"][r] = cls["finite"], cls["affine"], tot
        log(f"rank {r}: {tot['candidates']:,} matrices ({tot['survivors']:,} past the sieve) -> finite {len(cls['finite'])}, affine {len(cls['affine'])}")
    return out


# ---------------------------------------------------------------- root systems
def roots(A):
    """All roots of a finite-type matrix, by reflecting the simple roots. s_i(b) = b - <b, coroot_i> alpha_i."""
    n = len(A)
    simple = [tuple(int(k == i) for k in range(n)) for i in range(n)]
    seen, frontier = set(simple), list(simple)
    while frontier:
        new = []
        for b in frontier:
            for i in range(n):
                p = sum(b[k] * A[k][i] for k in range(n))
                if p:
                    c = list(b)
                    c[i] -= p
                    c = tuple(c)
                    if c not in seen:
                        seen.add(c)
                        new.append(c)
        frontier = new
        if len(seen) > 100_000:
            raise RuntimeError("root system is not finite")
    return sorted(seen, key=lambda r: (sum(r), r))


def norms(A):
    """d[i] = squared length of simple root i, scaled so the shortest is 2."""
    n = len(A)
    d = [None] * n
    for comp in components(A):
        d[comp[0]] = Fraction(1)
        stack = [comp[0]]
        while stack:
            i = stack.pop()
            for j in comp:
                if j != i and A[i][j] != 0:
                    val = d[i] * Fraction(A[j][i], A[i][j])
                    if d[j] is None:
                        d[j] = val
                        stack.append(j)
                    elif d[j] != val:
                        raise ValueError("matrix is not symmetrisable")
    m = min(d)
    d = [x / m * 2 for x in d]
    if any(x.denominator != 1 for x in d):
        raise ValueError("length ratios are not whole numbers")
    return [int(x) for x in d]


def inner(A, d, b, c):
    """b . c for vectors in the simple-root basis; alpha_k . alpha_l = A[k][l] d[l] / 2."""
    n = len(A)
    twice = sum(b[k] * c[l] * A[k][l] * d[l] for k in range(n) for l in range(n))
    assert twice % 2 == 0
    return twice // 2


def weyl_dim(pos, d, lam):
    """Weyl's dimension formula for highest weight lam (fundamental-weight coordinates)."""
    num = den = 1
    for b in pos:
        num *= sum(bk * dk * (lk + 1) for bk, dk, lk in zip(b, d, lam))
        den *= sum(bk * dk for bk, dk in zip(b, d))
    assert num % den == 0
    return num // den


def to_weight(A, b):
    """A vector in the simple-root basis, as a weight: lam_j = <b, coroot_j>."""
    n = len(A)
    return [sum(b[k] * A[k][j] for k in range(n)) for j in range(n)]


class RootSystem:
    def __init__(self, name, A):
        self.name, self.A, self.n = name, A, len(A)
        self.d = norms(A)
        self.roots = roots(A)
        self.pos = [r for r in self.roots if sum(r) > 0]
        assert len(self.pos) * 2 == len(self.roots) and all(min(r) >= 0 for r in self.pos)
        self.norm = {r: inner(A, self.d, r, r) for r in self.roots}
        self.short = min(self.norm.values())
        self.long = max(self.norm.values())
        self.highest = max(self.pos, key=sum)
        self.highest_short = max((r for r in self.pos if self.norm[r] == self.short), key=sum)
        assert sum(1 for r in self.pos if sum(r) == sum(self.highest)) == 1
        self.h = 1 + sum(self.highest)
        g2 = self.norm[self.highest]
        self.comarks = [Fraction(c * dk, g2) for c, dk in zip(self.highest, self.d)]
        assert all(x.denominator == 1 for x in self.comarks)
        self.comarks = [int(x) for x in self.comarks]
        self.h_dual = 1 + sum(self.comarks)
        heights = {}
        for r in self.pos:
            heights[sum(r)] = heights.get(sum(r), 0) + 1
        self.exponents = sorted(sum(1 for k in heights if heights[k] >= j) for j in range(1, self.n + 1))
        self.dim = self.n + len(self.roots)

    def dim_rep(self, lam):
        return weyl_dim(self.pos, self.d, lam)

    def extend(self, gamma):
        """The matrix of the simple roots plus a new node 0 = -gamma (gamma in the simple-root basis)."""
        A, d, n = self.A, self.d, self.n
        g2 = inner(A, d, gamma, gamma)
        row0 = [-sum(gamma[k] * A[k][j] for k in range(n)) for j in range(n)]
        col0 = [Fraction(-sum(gamma[k] * A[j][k] * d[k] for k in range(n)), g2) for j in range(n)]
        assert all(x.denominator == 1 for x in col0)
        return [[2] + row0] + [[int(col0[j])] + list(A[j]) for j in range(n)]


# ---------------------------------------------------------------- centre and compact groups
class Centre:
    """Weights modulo roots, as an explicit finite group, with the diagram symmetries acting on it."""

    def __init__(self, A):
        self.A, self.n = A, len(A)
        self.order = det(A)
        inv = inverse(A)
        self.adj = [[int(x * self.order) for x in row] for row in inv]
        zero = self.key([0] * self.n)
        self.rep = {zero: [0] * self.n}
        frontier = [zero]
        while frontier:
            nxt = []
            for k in frontier:
                for i in range(self.n):
                    lam = list(self.rep[k])
                    lam[i] += 1
                    kk = self.key(lam)
                    if kk not in self.rep:
                        self.rep[kk] = lam
                        nxt.append(kk)
            frontier = nxt
        assert len(self.rep) == self.order
        self.zero = zero
        self.auts = automorphisms(A)

    def key(self, lam):
        n, D = self.n, self.order
        return tuple(sum(lam[i] * self.adj[i][j] for i in range(n)) % D for j in range(n))

    def add(self, a, b):
        return tuple((x + y) % self.order for x, y in zip(a, b))

    def span(self, gens):
        S = {self.zero}
        frontier = [self.zero]
        while frontier:
            nxt = []
            for a in frontier:
                for g in gens:
                    s = self.add(a, g)
                    if s not in S:
                        S.add(s)
                        nxt.append(s)
            frontier = nxt
        return frozenset(S)

    def act(self, perm, k):
        lam = self.rep[k]
        out = [0] * self.n
        for i in range(self.n):
            out[perm[i]] = lam[i]
        return self.key(out)

    def structure(self, quotient_by=None):
        """Name of the group (or of its quotient by a subgroup): '1', 'Zn' or 'Z2xZ2'."""
        H = quotient_by or frozenset([self.zero])
        size = self.order // len(H)
        if size == 1:
            return "1"

        def coset_order(g):
            k, x = 1, g
            while x not in H:
                x = self.add(x, g)
                k += 1
            return k

        if any(coset_order(g) == size for g in self.rep):
            return f"Z{size}"
        if size == 4:
            return "Z2xZ2"
        raise ValueError("unexpected centre")

    def sub_structure(self, H):
        if len(H) == 1:
            return "1"
        if any(len(self.span([g])) == len(H) for g in H):
            return f"Z{len(H)}"
        if len(H) == 4:
            return "Z2xZ2"
        raise ValueError("unexpected subgroup")

    def subgroups(self):
        els = list(self.rep)
        return {self.span([a, b]) for a in els for b in els}

    def subgroup_orbits(self):
        left, out = set(self.subgroups()), []
        while left:
            H = min(left, key=lambda h: (len(h), sorted(h)))
            orb = {frozenset(self.act(p, k) for k in H) for p in self.auts}
            left -= orb
            out.append((H, len(orb)))
        return sorted(out, key=lambda t: len(t[0]))


# ---------------------------------------------------------------- involutions and real forms
def involution_classes(Aaff, marks, r):
    """Kac: automorphisms of order 2 <-> labels s >= 0 on the affine diagram with r * sum(marks * s) = 2,
    no common factor, up to diagram symmetry. Returns the sets of nodes with s != 0."""
    n = len(Aaff)
    if r == 1:
        sols = [(i,) for i in range(n) if marks[i] == 2]
        sols += [(i, j) for i in range(n) for j in range(i + 1, n) if marks[i] == 1 and marks[j] == 1]
    elif r == 2:
        sols = [(i,) for i in range(n) if marks[i] == 1]
    else:
        sols = []
    auts = automorphisms(Aaff)
    seen, out = set(), []
    for s in sols:
        orbit = {tuple(sorted(p[i] for i in s)) for p in auts}
        canon = min(orbit)
        if canon not in seen:
            seen.add(canon)
            out.append(canon)
    return sorted(out)


def fixed_subalgebra(Aaff, removed):
    """Types of the pieces left when `removed` nodes are deleted, and the dimension of the centre."""
    keep = [i for i in range(len(Aaff)) if i not in removed]
    M = sub(Aaff, keep)
    parts = []
    for comp in components(M):
        nm = name_finite(sub(M, comp))
        if nm is None:
            raise ValueError("a piece is not of finite type")
        parts.append(nm)
    return sorted(parts), len(removed) - 1


def so_type(N):
    """so(N) as (sorted simple pieces, centre dimension), with the low-rank coincidences."""
    table = {1: ([], 0), 2: ([], 1), 3: (["A1"], 0), 4: (["A1", "A1"], 0), 5: (["B2"], 0), 6: (["A3"], 0)}
    if N in table:
        return table[N]
    return ([f"B{(N - 1) // 2}"] if N % 2 else [f"D{N // 2}"], 0)


def so_index(name):
    """N if the simple type `name` is so(N), else None."""
    fam, n = name[0], int(name[1:])
    if name == "A1":
        return 3
    if name == "A3":
        return 6
    if fam == "B":
        return 2 * n + 1
    if fam == "D":
        return 2 * n
    return None
