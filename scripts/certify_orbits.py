"""Exact certificates for the A4+, B4+, F4+ examples of the note (docs/symmetry/certificate-4d-predictions.md).

For each rotation group W+ (A4: 60, B4: 192, F4: 576 elements), with a rational seed in the open chamber:
D1 groups and seeds; D2 the hull of the seed's orbit, exactly, with edge graph G+; D3 the theta_2-realization
X_theta(w) = rho(w) p, p the top eigenvector of T = sum of rho over the neighbours of the identity, exact in K = Q(theta_2);
D4 the multiplicity by Sylvester's law of inertia (blocks by the even sign changes for B4+, F4+); D5 the hull of X_theta,
exactly; D6 Izmestiev's squared edge entries, exactly, one per edge orbit.

Every decision is exact. Floating point only proposes candidate facets, which are then verified exactly; one facet per
W+-orbit is verified and its images are facets by symmetry. Writes data/symmetry/certificate_orbits.json.

    OMP_NUM_THREADS=1 uv run python scripts/certify_orbits.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import deque
from decimal import Decimal, getcontext
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from beyond_data import facet_data, izmestiev  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()
getcontext().prec = 60
F0, F1 = Fr(0), Fr(1)


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def sgn(r):
    return (r > 0) - (r < 0)


# ------------------------------------------------------------------ rational 4x4 matrices (tuples of tuples)
def mmul(A, B):
    return tuple(tuple(sum((A[i][k] * B[k][j] for k in range(4)), F0) for j in range(4)) for i in range(4))


def mvec(A, v):
    return tuple(sum((A[i][k] * v[k] for k in range(4)), F0) for i in range(4))


I4 = tuple(tuple(F1 if i == j else F0 for j in range(4)) for i in range(4))


def solve_q(M, b):
    n = len(M)
    A = [list(M[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        r = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[r] = A[r], A[c]
        piv = A[c][c]
        A[c] = [x / piv for x in A[c]]
        for r2 in range(n):
            if r2 != c and A[r2][c] != 0:
                f = A[r2][c]
                A[r2] = [x - f * y for x, y in zip(A[r2], A[c])]
    return [A[i][n] for i in range(n)]


def minv(M):
    cols = [solve_q(M, [F1 if i == j else F0 for i in range(4)]) for j in range(4)]
    return tuple(tuple(cols[j][i] for j in range(4)) for i in range(4))


def mT(M):
    return tuple(tuple(M[j][i] for j in range(4)) for i in range(4))


def mdet(M):
    A = [list(r) for r in M]
    det = F1
    for c in range(4):
        r = next((r for r in range(c, 4) if A[r][c] != 0), None)
        if r is None:
            return F0
        if r != c:
            A[c], A[r] = A[r], A[c]
            det = -det
        det *= A[c][c]
        for r2 in range(c + 1, 4):
            f = A[r2][c] / A[c][c]
            A[r2] = [x - f * y for x, y in zip(A[r2], A[c])]
    return det


def reflection(alpha):
    a = [Fr(x) for x in alpha]
    aa = sum(x * x for x in a)
    return tuple(tuple((F1 if i == j else F0) - 2 * a[i] * a[j] / aa for j in range(4)) for i in range(4))


def group_data(name):
    if name == "A4":   # transpositions of 5 coordinates, written in the first 4 coordinates of the hyperplane sum = 0
        def swap(i, j):
            return tuple(tuple(F1 if (r == c and r not in (i, j)) or {r, c} == {i, j} else F0 for c in range(4)) for r in range(4))
        s4 = tuple(tuple(F1 if r == c else F0 for c in range(4)) for r in range(3)) + ((-F1, -F1, -F1, -F1),)
        return [swap(0, 1), swap(1, 2), swap(2, 3), s4], (Fr(7), Fr(3), Fr(0), Fr(-2))
    if name == "B4":
        return [reflection((1, -1, 0, 0)), reflection((0, 1, -1, 0)), reflection((0, 0, 1, -1)), reflection((0, 0, 0, 1))], \
            (Fr(13), Fr(6), Fr(4), Fr(1))
    if name == "F4":
        return [reflection((0, 1, -1, 0)), reflection((0, 0, 1, -1)), reflection((0, 0, 0, 1)),
                reflection((Fr(1, 2), Fr(-1, 2), Fr(-1, 2), Fr(-1, 2)))], (Fr(13), Fr(6), Fr(4), Fr(1))
    if name == "D4":   # Bourbaki: e1-e2, e2-e3, e3-e4, e3+e4 (node 2 is the centre)
        return [reflection((1, -1, 0, 0)), reflection((0, 1, -1, 0)), reflection((0, 0, 1, -1)), reflection((0, 0, 1, 1))], \
            (Fr(13), Fr(6), Fr(4), Fr(1))
    raise ValueError(name)


# ------------------------------------------------------------------ polynomials over Q (lists, low degree first)
def peval(p, x):
    acc = F0
    for c in reversed(p):
        acc = acc * x + c
    return acc


def pdiv(a, b):
    a = [Fr(c) for c in a]
    q = [F0] * max(len(a) - len(b) + 1, 1)
    while len(a) >= len(b) and any(a):
        c = a[-1] / b[-1]
        d = len(a) - len(b)
        q[d] = c
        for i, bc in enumerate(b):
            a[d + i] -= c * bc
        a.pop()
    while a and a[-1] == 0:
        a.pop()
    return q, a


def sturm_count(p, lo, hi):
    seq = [[Fr(c) for c in p], [Fr(c) * i for i, c in enumerate(p)][1:]]
    while len(seq[-1]) > 1 or (seq[-1] and seq[-1][0] != 0):
        _, r = pdiv(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-c for c in r])
    def changes(x):
        vals = [sgn(peval(s, x)) for s in seq]
        vals = [v for v in vals if v != 0]
        return sum(1 for a, b in zip(vals, vals[1:]) if a != b)
    return changes(lo) - changes(hi)


def charpoly(T):
    """Faddeev-LeVerrier: coefficients of det(tI - T), low degree first."""
    n = 4
    c = [F0] * (n + 1)
    c[n] = F1
    M = tuple(tuple(F0 for _ in range(n)) for _ in range(n))
    for k in range(1, n + 1):
        TM = mmul(T, M)
        M = tuple(tuple(TM[i][j] + (c[n - k + 1] if i == j else F0) for j in range(n)) for i in range(n))
        TM2 = mmul(T, M)
        c[n - k] = -sum(TM2[i][i] for i in range(n)) / k
    return c


def factor_monic(f):
    """Irreducible monic integer factors of a monic integer polynomial of degree <= 4."""
    f = [int(c) for c in f]
    if len(f) <= 2:
        return [f]
    c0 = f[0]
    cands = [0] if c0 == 0 else sorted({d for k in range(1, math.isqrt(abs(c0)) + 1) if c0 % k == 0 for d in (k, abs(c0) // k)})
    for r in [x for d in cands for x in (d, -d)]:
        if peval(f, Fr(r)) == 0:
            q, _ = pdiv(f, [-r, 1])
            return [[-r, 1]] + factor_monic([int(c) for c in q])
    if len(f) <= 4:
        return [f]
    roots = np.roots([float(c) for c in reversed(f)])
    for i, j in itertools.combinations(range(4), 2):
        s, p = roots[i] + roots[j], roots[i] * roots[j]
        if abs(s.imag) < 1e-9 and abs(p.imag) < 1e-9:
            quad = [int(round(p.real)), -int(round(s.real)), 1]
            q, r = pdiv(f, quad)
            if not r:
                return factor_monic(quad) + factor_monic([int(c) for c in q])
    return [f]


# ------------------------------------------------------------------ the number field K = Q[t]/(m), signs by interval arithmetic
class NF:
    def __init__(self, m, lo=None, hi=None):
        self.m = [Fr(c) for c in m]
        self.k = k = len(m) - 1
        self.Z = tuple([F0] * k)
        self.O = tuple([F1] + [F0] * (k - 1))
        base = [-c for c in self.m[:k]]
        red = [base]
        for _ in range(1, max(k - 1, 1)):
            prev = red[-1]
            nxt = [F0] + prev[:k - 1]
            top = prev[k - 1]
            red.append([nxt[j] + top * base[j] for j in range(k)])
        self.red = red
        self.lo, self.hi = lo, hi

    def emb(self, q):
        return (Fr(q),) + (F0,) * (self.k - 1)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def scal(self, a, q):
        return tuple(x * q for x in a)

    def mul(self, a, b):
        k = self.k
        if k == 1:
            return (a[0] * b[0],)
        prod = [F0] * (2 * k - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        prod[i + j] += ai * bj
        res = prod[:k]
        for i in range(k - 1):
            c = prod[k + i]
            if c:
                r = self.red[i]
                res = [res[j] + c * r[j] for j in range(k)]
        return tuple(res)

    def inv(self, a):
        k = self.k
        if k == 1:
            return (1 / a[0],)
        cols = [self.mul(a, tuple(F1 if i == j else F0 for i in range(k))) for j in range(k)]
        return tuple(solve_q([[cols[j][i] for j in range(k)] for i in range(k)], [F1] + [F0] * (k - 1)))

    def zero(self, a):
        return all(c == 0 for c in a)

    def enclose(self, a):
        L = H = F0
        plo = phi = F1
        for c in a:
            if c >= 0:
                L, H = L + c * plo, H + c * phi
            else:
                L, H = L + c * phi, H + c * plo
            plo, phi = plo * self.lo, phi * self.hi
        return L, H

    def refine(self):
        mid = (self.lo + self.hi) / 2
        v = peval(self.m, mid)
        assert v != 0
        if sgn(v) == sgn(peval(self.m, self.lo)):
            self.lo = mid
        else:
            self.hi = mid

    def sign(self, a):
        if self.k == 1:
            return sgn(a[0])
        if self.zero(a):
            return 0
        while True:
            L, H = self.enclose(a)
            if L > 0:
                return 1
            if H < 0:
                return -1
            self.refine()

    def dec(self, a):
        """60-digit value (reporting only)."""
        th = (Decimal(self.lo.numerator) / Decimal(self.lo.denominator) + Decimal(self.hi.numerator) / Decimal(self.hi.denominator)) / 2 \
            if self.k > 1 else Decimal(0)
        acc = Decimal(0)
        for c in reversed(a):
            acc = acc * th + Decimal(c.numerator) / Decimal(c.denominator)
        return acc

    def dot(self, u, v):
        acc = self.Z
        for a, b in zip(u, v):
            acc = self.add(acc, self.mul(a, b))
        return acc

    def solve(self, M, rhs):
        n = len(M)
        A = [list(M[i]) + [rhs[i]] for i in range(n)]
        for c in range(n):
            r = next((r for r in range(c, n) if not self.zero(A[r][c])), None)
            if r is None:
                return None
            A[c], A[r] = A[r], A[c]
            iv = self.inv(A[c][c])
            A[c] = [self.mul(iv, x) for x in A[c]]
            for r2 in range(n):
                if r2 != c and not self.zero(A[r2][c]):
                    f = A[r2][c]
                    A[r2] = [self.sub(x, self.mul(f, y)) for x, y in zip(A[r2], A[c])]
        return [A[i][n] for i in range(n)]

    def rank(self, vecs):
        rows = [list(v) for v in vecs]
        rk, col = 0, 0
        while rk < len(rows) and col < 4:
            r = next((r for r in range(rk, len(rows)) if not self.zero(rows[r][col])), None)
            if r is None:
                col += 1
                continue
            rows[rk], rows[r] = rows[r], rows[rk]
            iv = self.inv(rows[rk][col])
            for r2 in range(rk + 1, len(rows)):
                if not self.zero(rows[r2][col]):
                    f = self.mul(rows[r2][col], iv)
                    rows[r2] = [self.sub(x, self.mul(f, y)) for x, y in zip(rows[r2], rows[rk])]
            rk += 1
            col += 1
        return rk

    def nullvec(self, M):
        """A nonzero vector in the kernel of the 4 x 4 matrix M (rank 3 expected)."""
        A = [list(r) for r in M]
        piv_cols, row = [], 0
        for c in range(4):
            r = next((r for r in range(row, 4) if not self.zero(A[r][c])), None)
            if r is None:
                continue
            A[row], A[r] = A[r], A[row]
            iv = self.inv(A[row][c])
            A[row] = [self.mul(iv, x) for x in A[row]]
            for r2 in range(4):
                if r2 != row and not self.zero(A[r2][c]):
                    f = A[r2][c]
                    A[r2] = [self.sub(x, self.mul(f, y)) for x, y in zip(A[r2], A[row])]
            piv_cols.append(c)
            row += 1
        free = [c for c in range(4) if c not in piv_cols]
        assert len(free) == 1, ("kernel dimension", len(free))
        v = [self.Z] * 4
        v[free[0]] = self.O
        for i, c in enumerate(piv_cols):
            v[c] = self.sub(self.Z, A[i][free[0]])
        return v


def qvec_K(F, M, v):
    """Rational 4x4 matrix times a vector over K."""
    return tuple(F.add(F.add(F.scal(v[0], M[i][0]), F.scal(v[1], M[i][1])), F.add(F.scal(v[2], M[i][2]), F.scal(v[3], M[i][3])))
                 for i in range(4))


# ------------------------------------------------------------------ exact inertia
def count_above(M, t):
    """Number of eigenvalues of the symmetric integer matrix M above the rational t (Jacobi's rule, fraction-free)."""
    p, q = t.numerator, t.denominator
    n = len(M)
    B = [[q * M[i][j] - (p if i == j else 0) for j in range(n)] for i in range(n)]
    prev, minors = 1, []
    for k in range(n):
        piv = B[k][k]
        if piv == 0:
            return None
        minors.append(piv)
        Bk = B[k]
        for i in range(k + 1, n):
            Bi, Bik = B[i], B[i][k]
            for j in range(k + 1, n):
                Bi[j] = (Bi[j] * piv - Bik * Bk[j]) // prev
        prev = piv
    seq = [1] + minors
    return n - sum(1 for i in range(n) if (seq[i] > 0) != (seq[i + 1] > 0))


# ------------------------------------------------------------------ exact hull with symmetry
def polygon_sides(F, X, T):
    if len(T) == 3:
        return [tuple(sorted(e)) for e in itertools.combinations(T, 2)]
    o = X[T[0]]
    d = [[F.sub(c, e) for c, e in zip(X[t], o)] for t in T[1:]]
    pair = None
    for i, j in itertools.combinations(range(4), 2):
        for a, b in itertools.combinations(range(len(d)), 2):
            if not F.zero(F.sub(F.mul(d[a][i], d[b][j]), F.mul(d[a][j], d[b][i]))):
                pair = (i, j)
                break
        if pair:
            break
    i, j = pair
    sides = []
    for u, v in itertools.combinations(T, 2):
        s = set()
        for w in T:
            if w in (u, v):
                continue
            cr = F.sub(F.mul(F.sub(X[w][i], X[u][i]), F.sub(X[v][j], X[u][j])),
                       F.mul(F.sub(X[w][j], X[u][j]), F.sub(X[v][i], X[u][i])))
            s.add(F.sign(cr))
        if len(s) == 1 and 0 not in s:
            sides.append((u, v))
    assert len(sides) == len(T), ("polygon", T, sides)
    return sides


def affine_rank(F, X, T):
    T = sorted(T)
    o = X[T[0]]
    return F.rank([[F.sub(c, e) for c, e in zip(X[t], o)] for t in T[1:]])


def certify_hull_sym(F, X, L, label):
    """X: exact points; L: list of permutations (one per group element) acting on the indices."""
    n = len(X)
    Xf = np.array([[float(F.dec(c)) for c in row] for row in X])
    _, _, members = facet_data(Xf)
    facets, reps, mismatches, rejected = {}, [], 0, 0
    for mem in members:
        S = frozenset(int(v) for v in mem)
        if S in facets:
            continue
        Sl = sorted(S)
        normal = None
        for quad in itertools.combinations(Sl, 4):
            normal = F.solve([X[v] for v in quad], [F.O] * 4)
            if normal is not None:
                break
        if normal is None:
            rejected += 1
            continue
        tight, beyond = [], False
        for v in range(n):
            g = F.sub(F.O, F.dot(normal, X[v]))
            if F.zero(g):
                tight.append(v)
            elif F.sign(g) < 0:
                beyond = True
                break
        if beyond or len(tight) < 4:
            rejected += 1            # not a facet; completeness is decided by the closure test, not by the candidates
            continue
        T = frozenset(tight)
        mismatches += T != S
        if T in facets:
            continue
        r = len(reps)
        reps.append((T, normal))
        for h, perm in enumerate(L):
            img = frozenset(int(perm[v]) for v in T)
            if img not in facets:
                facets[img] = (r, h)
    log(f"{label}: {len(reps)} facet orbits verified exactly, {len(facets)} facets")
    flist = list(facets)
    by_vertex = [[] for _ in range(n)]
    for S in flist:
        for v in S:
            by_vertex[v].append(S)
    closed, rep_twofaces, sides_all = True, [], set()
    for T, _ in reps:
        near = {S2 for v in T for S2 in by_vertex[v]} - {T}
        Ts = set()
        for S2 in near:
            R = T & S2
            if len(R) >= 3 and affine_rank(F, X, R) == 2:
                Ts.add(frozenset(R))
        count = {}
        for R in Ts:
            for e in polygon_sides(F, X, sorted(R)):
                count[e] = count.get(e, 0) + 1
        if not count or any(c != 2 for c in count.values()) or len(T) - len(count) + len(Ts) != 2:
            closed = False
        rep_twofaces.append(Ts)
        sides_all |= set(count)
    edges = set()
    for (u, v) in sides_all:
        for perm in L:
            a, b = int(perm[u]), int(perm[v])
            edges.add((min(a, b), max(a, b)))
    twofaces = set()
    for Ts in rep_twofaces:
        for R in Ts:
            for perm in L:
                twofaces.add(frozenset(int(perm[v]) for v in R))
    verts = {v for e in edges for v in e}
    sizes = {}
    for S in flist:
        sizes[len(S)] = sizes.get(len(S), 0) + 1
    return {"facets": facets, "reps": reps, "edges": sorted(edges), "twofaces": twofaces, "closed": closed,
            "f": [len(verts), len(edges), len(twofaces), len(flist)], "facet_sizes": dict(sorted(sizes.items())),
            "candidate_mismatches": mismatches, "candidates_rejected": rejected}


def run(name, res, stash=None):
    S, seed = group_data(name)
    log(f"== {name}")
    # ---- D1: the rotation group, its elements as matrices, the orbit
    gens = [(i, j, mmul(S[i], S[j])) for i, j in itertools.combinations(range(4), 2)]
    els, idx = [I4], {I4: 0}
    q = deque([0])
    while q:
        w = q.popleft()
        for _, _, g in gens:
            for gg in (g, minv(g)):
                x = mmul(els[w], gg)
                if x not in idx:
                    idx[x] = len(els)
                    els.append(x)
                    q.append(idx[x])
    n = len(els)
    dets = {mdet(w) for w in els}
    X1 = [mvec(w, seed) for w in els]
    pts = {x: i for i, x in enumerate(X1)}
    bary = [sum((x[k] for x in X1), F0) for k in range(4)]
    # left multiplication permutations (all elements), by composing generator permutations along a BFS tree
    Lg = {}
    for _, _, g in gens:
        for gg in (g, minv(g)):
            Lg[gg] = np.array([pts[mvec(gg, x)] for x in X1])
    L = [None] * n
    L[0] = np.arange(n)
    q = deque([0])
    while q:
        w = q.popleft()
        for gg, perm in Lg.items():
            x = idx[mmul(gg, els[w])]
            if L[x] is None:
                L[x] = perm[L[w]]
                q.append(x)
    assert all(p is not None for p in L)
    # check the composed permutations against direct computation on a sample
    for w in range(0, n, max(1, n // 7)):
        assert all(L[w][i] == pts[mvec(els[w], X1[i])] for i in range(n))
    # G+: right multiplication by r_ij^(+-1)
    Gp = set()
    for _, _, g in gens:
        for gg in (g, minv(g)):
            for w in range(n):
                u = idx[mmul(els[w], gg)]
                Gp.add((min(w, u), max(w, u)))
    Gp = sorted(Gp)
    d1 = {"order": n, "dets": sorted(str(d) for d in dets), "distinct_points": len(pts), "barycenter_zero": all(b == 0 for b in bary)}
    d1["held"] = bool(n == {"A4": 60, "B4": 192, "F4": 576}[name] and dets == {F1} and len(pts) == n and d1["barycenter_zero"])
    log("D1", d1)
    # ---- D2: the seed's hull
    Q = NF([0, 1])                       # Q itself, as K with m(t) = t
    X1K = [tuple(Q.emb(c) for c in x) for x in X1]
    h1 = certify_hull_sym(Q, X1K, L, f"{name}+ seed hull")
    G = h1["edges"]
    d2 = {"closed": h1["closed"], "f_vector": h1["f"], "edges": len(G), "edges_equal_Gplus": G == Gp,
          "facet_sizes": h1["facet_sizes"], "candidate_mismatches": h1["candidate_mismatches"]}
    d2["held"] = bool(h1["closed"] and G == Gp and len(G) == {"A4": 270, "B4": 864, "F4": 2592}[name])
    log("D2", d2)
    # ---- D3: T, its characteristic polynomial, theta_2, p, X_theta
    adj = [[] for _ in range(n)]
    for u, v in G:
        adj[u].append(v)
        adj[v].append(u)
    T = tuple(tuple(sum((els[g][i][j] for g in adj[0]), F0) for j in range(4)) for i in range(4))
    f = charpoly(T)
    f_int = all(c.denominator == 1 for c in f)
    roots = np.roots([float(c) for c in reversed(f)])
    th_f = max(r.real for r in roots if abs(r.imag) < 1e-9)
    factors = factor_monic([int(c) for c in f])
    m = min(factors, key=lambda fac: abs(np.polyval([float(c) for c in reversed(fac)], th_f)))
    if len(m) == 2:
        K = NF([0, 1])
        theta = K.emb(Fr(-m[0]))
        lo = hi = Fr(-m[0])
    else:
        lo = Fr(th_f - 1e-9).limit_denominator(10 ** 12)
        hi = Fr(th_f + 1e-9).limit_denominator(10 ** 12)
        assert lo < hi and sturm_count(m, lo, hi) == 1, "isolating interval"
        K = NF(m, lo, hi)
        for _ in range(140):
            K.refine()
        theta = tuple([F0, F1] + [F0] * (len(m) - 3))
    TK = [[K.sub(K.emb(T[i][j]), theta if i == j else K.Z) for j in range(4)] for i in range(4)]
    p = K.nullvec(TK)
    Xt = [qvec_K(K, els[w], p) for w in range(n)]
    eig_ok = all(K.zero(K.sub(sumK(K, (Xt[u][j] for u in adj[w])), K.mul(theta, Xt[w][j]))) for w in range(n) for j in range(4))
    rank4 = K.rank([list(r) for r in Xt[:40]]) == 4
    d3 = {"T_char_poly": [str(c) for c in f], "integer": f_int, "factors": factors, "theta2_min_poly": m,
          "theta2": str(K.dec(theta))[:22], "eigen_equation_exact": eig_ok, "rank4": rank4}
    d3["held"] = bool(f_int and len(f) == 5 and eig_ok and rank4)
    log("D3", d3)
    # ---- D4: multiplicity by exact inertia
    th = float(K.dec(theta))
    t1 = Fr(math.floor(th * 10 ** 6), 10 ** 6)
    t2 = t1 + Fr(1, 10 ** 6)
    below = K.sign(K.sub(theta, K.emb(t1))) > 0
    above = K.sign(K.sub(K.emb(t2), theta)) > 0
    E = set(G)
    def a(u, v):
        return 1 if (min(u, v), max(u, v)) in E else 0
    if name == "A4":
        M = [[a(u, v) for v in range(n)] for u in range(n)]
        blocks = [M]
    else:
        Hs = []
        for eps in itertools.product((1, -1), repeat=4):
            if eps[0] * eps[1] * eps[2] * eps[3] == 1:
                D = tuple(tuple(Fr(eps[i]) if i == j else F0 for j in range(4)) for i in range(4))
                Hs.append((eps, idx[D]))
        commute = all(all(((min(int(L[h][u]), int(L[h][v])), max(int(L[h][u]), int(L[h][v]))) in E) for u, v in G) for _, h in Hs)
        assert commute
        repsH, seen = [], set()
        for v in range(n):
            if v not in seen:
                repsH.append(v)
                seen |= {int(L[h][v]) for _, h in Hs}
        blocks = []
        for Sset in itertools.chain.from_iterable(itertools.combinations((1, 2, 3), r) for r in range(4)):
            chi = [(math.prod(eps[i] for i in Sset), h) for eps, h in Hs]
            blocks.append([[sum(c * a(ra, int(L[h][rb])) for c, h in chi) for rb in repsH] for ra in repsH])
    n1 = sum(count_above(B, t1) for B in blocks)
    n2 = sum(count_above(B, t2) for B in blocks)
    d4 = {"t1": str(t1), "t2": str(t2), "t1_below": below, "t2_above": above, "blocks": len(blocks),
          "block_size": len(blocks[0]), "above_t1": n1, "above_t2": n2}
    d4["held"] = bool(below and above and n1 == 5 and n2 == 1)
    log("D4", d4)
    # ---- D5: the hull of X_theta
    ht = certify_hull_sym(K, Xt, L, f"{name}+ theta_2-realization")
    same = set(ht["facets"]) == set(h1["facets"])
    d5 = {"closed": ht["closed"], "f_vector": ht["f"], "edges_equal_G": ht["edges"] == G, "same_facets_as_seed_hull": same,
          "facet_sizes": ht["facet_sizes"], "candidate_mismatches": ht["candidate_mismatches"]}
    d5["held"] = bool(ht["closed"] and ht["edges"] == G and same)
    log("D5", d5)
    # ---- D6: Izmestiev's squared entries, one per edge orbit (edge identity -- r_ij)
    def normal_of(S_):
        r, h = ht["facets"][S_]
        n_rep = ht["reps"][r][1]
        return qvec_K(K, mT(minv(els[h])), n_rep)
    by_vertex = [[] for _ in range(n)]
    for S_ in ht["facets"]:
        for v in S_:
            by_vertex[v].append(S_)
    values, per_pair = {}, {}
    for i, j, g in gens:
        u, v = 0, idx[g]
        Fs = [S_ for S_ in by_vertex[u] if v in S_]
        nb = {S_: [S2 for S2 in Fs if S2 != S_ and affine_rank(K, Xt, S_ & S2) == 2] for S_ in Fs}
        assert all(len(x) == 2 for x in nb.values()), ("facets around an edge", name, i, j)
        cyc, prev = [Fs[0]], None
        while len(cyc) < len(Fs):
            nxt = [S2 for S2 in nb[cyc[-1]] if S2 != prev][0]
            prev = cyc[-1]
            cyc.append(nxt)
        y = [normal_of(S_) for S_ in cyc]
        B = {}
        for k in range(1, len(y) - 1):
            a_ = [K.sub(c, e) for c, e in zip(y[k], y[0])]
            b_ = [K.sub(c, e) for c, e in zip(y[k + 1], y[0])]
            for s_, t_ in itertools.combinations(range(4), 2):
                B[(s_, t_)] = K.add(B.get((s_, t_), K.Z), K.sub(K.mul(a_[s_], b_[t_]), K.mul(a_[t_], b_[s_])))
        area2 = K.Z
        for val in B.values():
            area2 = K.add(area2, K.mul(val, val))
        area2 = K.scal(area2, Fr(1, 4))
        xu, xv = Xt[u], Xt[v]
        wedge2 = K.sub(K.mul(K.dot(xu, xu), K.dot(xv, xv)), K.mul(K.dot(xu, xv), K.dot(xu, xv)))
        w2 = K.mul(area2, K.inv(wedge2))
        per_pair[f"{i + 1}{j + 1}"] = w2
        values.setdefault(w2, []).append(f"{i + 1}{j + 1}")
    vals = sorted(values, key=K.dec)
    increasing = all(K.sign(K.sub(vals[s + 1], vals[s])) > 0 for s in range(len(vals) - 1))
    ratio_d = (K.dec(vals[-1]) / K.dec(vals[0])).sqrt()
    ratio2_exact = K.mul(vals[-1], K.inv(vals[0]))
    # floating-point cross-check on every edge
    Xf = np.array([[float(K.dec(c)) for c in row] for row in Xt])
    z = izmestiev(Xf, np.array(G))
    wf = {e: float(x) for e, x in zip(G, z["w"])}
    cross = max(abs(float(K.dec(per_pair[f"{i + 1}{j + 1}"]).sqrt()) - wf[(0, idx[g])]) / wf[(0, idx[g])] for i, j, g in gens)
    target = {"A4": 2.000, "B4": 2.108, "F4": 2.000}[name]
    d6 = {"distinct_values": len(vals), "pairs_per_value": [values[v] for v in vals],
          "entries": [float(K.dec(v).sqrt()) for v in vals], "increasing_exact": increasing,
          "max_min_ratio_30_digits": str(ratio_d)[:32], "ratio_squared_exact": [str(c) for c in ratio2_exact],
          "float_crosscheck_rel_diff": cross, "float_spread_within_orbits": float(max(
              np.ptp([wf[(min(w, idx[mmul(els[w], g)]), max(w, idx[mmul(els[w], g)]))] for w in range(n)]) /
              wf[(0, idx[g])] for _, _, g in gens))}
    d6["held"] = bool(len(vals) >= 2 and increasing and abs(float(ratio_d) - target) <= 0.001)
    log("D6", d6)
    res[name] = {"D1": d1, "D2": d2, "D3": d3, "D4": d4, "D5": d5, "D6": d6}
    if stash is not None:      # for scripts/factor2_checks.py; no effect on the certificate
        stash[name] = {"K": K, "theta": theta, "p": p, "els": els, "idx": idx, "gens": gens, "per_pair": per_pair, "S": S}


def sumK(F, it):
    acc = F.Z
    for x in it:
        acc = F.add(acc, x)
    return acc


def main():
    res = {}
    for name in ("A4", "B4", "F4"):
        run(name, res)
    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "certificate_orbits.json", "w"), indent=1, default=str)
    for name in ("A4", "B4", "F4"):
        print(name, " ".join(f"{k}:{'HELD' if v['held'] else 'FAILED'}" for k, v in res[name].items()))


if __name__ == "__main__":
    main()
