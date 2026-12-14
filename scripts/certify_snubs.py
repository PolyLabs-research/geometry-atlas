"""Winter's Question 3.20 in dimensions 3 and 4: checks U2, S1-S3 of docs/symmetry/snubs-predictions.md.

U2: the {p} x {p} duoprisms are theta_2-spectral as they stand (numerical confirmation of the explicit spectrum).
S1 snub cube (B3+), S2 snub dodecahedron (H3+), S3 snub 24-cell (D4+), each exactly:
  (a) the uniform polytope: equal edges, hull certified, edges G+, f-vector;
  (b) the theta_2-realization X(w) = rho(w) p, p the top eigenvector of T = sum of rho over the neighbours of the identity;
  (c) exact inertia: multiplicity exactly d, second largest;
  (d) its hull certified, edges G+, the same faces as the uniform polytope under the group labelling.
Every decision is exact (number fields with interval signs, as in scripts/certify_orbits.py); floating point only proposes
candidate facets and the simple roots of H3, which are then verified. Writes data/symmetry/snubs_checks.json.

    OMP_NUM_THREADS=1 uv run python scripts/certify_snubs.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import deque
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import certify_orbits as co  # noqa: E402
from beyond_data import facet_data  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()
F0, F1 = Fr(0), Fr(1)


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


# ------------------------------------------------------------------ base rings: Q (Fractions) and Q(sqrt5) (pairs)
class RQ:
    zero, one = F0, F1
    @staticmethod
    def add(a, b): return a + b
    @staticmethod
    def sub(a, b): return a - b
    @staticmethod
    def mul(a, b): return a * b
    @staticmethod
    def flt(a): return float(a)


class RQ5:
    zero, one = (F0, F0), (F1, F0)
    @staticmethod
    def add(a, b): return (a[0] + b[0], a[1] + b[1])
    @staticmethod
    def sub(a, b): return (a[0] - b[0], a[1] - b[1])
    @staticmethod
    def mul(a, b): return (a[0] * b[0] + 5 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])
    @staticmethod
    def flt(a): return float(a[0]) + float(a[1]) * math.sqrt(5)


def mm(R, A, B):
    n = len(A)
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            acc = R.zero
            for k in range(n):
                acc = R.add(acc, R.mul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(tuple(row))
    return tuple(out)


def mT(A):
    return tuple(tuple(A[j][i] for j in range(len(A))) for i in range(len(A)))


def ident(R, d):
    return tuple(tuple(R.one if i == j else R.zero for j in range(d)) for i in range(d))


def closure(R, gens, d):
    I = ident(R, d)
    els, idx, q = [I], {I: 0}, deque([0])
    while q:
        w = q.popleft()
        for g in gens:
            x = mm(R, els[w], g)
            if x not in idx:
                idx[x] = len(els)
                els.append(x)
                q.append(idx[x])
    return els, idx


# ------------------------------------------------------------------ fields
class NF(co.NF):
    """co.NF with rank and kernel in any dimension."""
    def rank(self, vecs):
        rows = [list(v) for v in vecs]
        ncol = len(rows[0]) if rows else 0
        rk, col = 0, 0
        while rk < len(rows) and col < ncol:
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
        n = len(M)
        A = [list(r) for r in M]
        piv_cols, row = [], 0
        for c in range(n):
            r = next((r for r in range(row, n) if not self.zero(A[r][c])), None)
            if r is None:
                continue
            A[row], A[r] = A[r], A[row]
            iv = self.inv(A[row][c])
            A[row] = [self.mul(iv, x) for x in A[row]]
            for r2 in range(n):
                if r2 != row and not self.zero(A[r2][c]):
                    f = A[r2][c]
                    A[r2] = [self.sub(x, self.mul(f, y)) for x, y in zip(A[r2], A[row])]
            piv_cols.append(c)
            row += 1
        free = [c for c in range(n) if c not in piv_cols]
        assert len(free) == 1, ("kernel dimension", len(free))
        v = [self.Z] * n
        v[free[0]] = self.O
        for i, c in enumerate(piv_cols):
            v[c] = self.sub(self.Z, A[i][free[0]])
        return v


def make_field(m, approx):
    """K = Q[t]/(m) at the real root near approx, isolated (Sturm) and refined."""
    if len(m) == 2:
        K = NF([0, 1])
        return K, K.emb(Fr(-m[0]))
    lo = Fr(approx - 1e-9).limit_denominator(10 ** 12)
    hi = Fr(approx + 1e-9).limit_denominator(10 ** 12)
    assert lo < hi and co.sturm_count(m, lo, hi) == 1, ("isolating interval", m, approx)
    K = NF(m, lo, hi)
    for _ in range(160):
        K.refine()
    return K, tuple([F0, F1] + [F0] * (len(m) - 3))


def poly_mul(a, b):
    out = [F0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def factor_monic(f):
    """Monic integer factors (irreducible over Q) of a monic integer polynomial of degree <= 6, by integer roots and by
    monic integer factors of degree 2 and 3 proposed from numerical roots and confirmed by exact division (Gauss's lemma)."""
    f = [int(c) for c in f]
    deg = len(f) - 1
    if deg <= 1:
        return [f]
    c0 = f[0]
    cands = [0] if c0 == 0 else sorted({d for k in range(1, math.isqrt(abs(c0)) + 1) if c0 % k == 0 for d in (k, abs(c0) // k)})
    for r in [x for d in cands for x in (d, -d)]:
        if co.peval(f, Fr(r)) == 0:
            q, _ = co.pdiv(f, [-r, 1])
            return [[-r, 1]] + factor_monic([int(c) for c in q])
    if deg <= 3:
        return [f]
    roots = np.roots([float(c) for c in reversed(f)])
    for size in range(2, deg // 2 + 1):
        for sub in itertools.combinations(range(deg), size):
            poly = np.poly(roots[list(sub)])
            if np.max(np.abs(poly.imag)) > 1e-7:
                continue
            g = [int(round(c)) for c in reversed(poly.real)]
            if max(abs(c - r) for c, r in zip(g, reversed(poly.real))) > 1e-6:
                continue
            q, r = co.pdiv(f, g)
            if not r and all(c.denominator == 1 for c in q):
                return factor_monic(g) + factor_monic([int(c) for c in q])
    return [f]


# ------------------------------------------------------------------ hull certificate with symmetry, d = 3 or 4
def polygon_sides(F, X, T):
    if len(T) == 3:
        return [tuple(sorted(e)) for e in itertools.combinations(T, 2)]
    d = len(X[T[0]])
    o = X[T[0]]
    dv = [[F.sub(c, e) for c, e in zip(X[t], o)] for t in T[1:]]
    pair = None
    for i, j in itertools.combinations(range(d), 2):
        for a, b in itertools.combinations(range(len(dv)), 2):
            if not F.zero(F.sub(F.mul(dv[a][i], dv[b][j]), F.mul(dv[a][j], dv[b][i]))):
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


def certify_hull(F, X, L, d, label):
    n = len(X)
    Xf = np.array([[float(F.dec(c)) for c in row] for row in X])
    _, _, members = facet_data(Xf)
    facets, reps, rejected = {}, [], 0
    for mem in members:
        S = frozenset(int(v) for v in mem)
        if S in facets:
            continue
        normal = None
        for sub in itertools.combinations(sorted(S), d):
            normal = F.solve([X[v] for v in sub], [F.O] * d)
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
        if beyond or len(tight) < d:
            rejected += 1
            continue
        T = frozenset(tight)
        if T in facets:
            continue
        r = len(reps)
        reps.append((T, normal))
        for h, perm in enumerate(L):
            img = frozenset(int(perm[v]) for v in T)
            if img not in facets:
                facets[img] = (r, h)
    flist = list(facets)
    by_vertex = [[] for _ in range(n)]
    for S in flist:
        for v in S:
            by_vertex[v].append(S)
    closed, sides_all, twofaces = True, set(), set()
    for T, _ in reps:
        if d == 3:
            for (u, v) in polygon_sides(F, X, sorted(T)):
                others = [S2 for S2 in by_vertex[u] if S2 != T and v in S2]
                closed &= len(others) == 1
                sides_all.add((min(u, v), max(u, v)))
        else:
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
            closed &= bool(count) and all(c == 2 for c in count.values()) and len(T) - len(count) + len(Ts) == 2
            sides_all |= set(count)
            for R in Ts:
                for perm in L:
                    twofaces.add(frozenset(int(perm[v]) for v in R))
    edges = set()
    for (u, v) in sides_all:
        for perm in L:
            a, b = int(perm[u]), int(perm[v])
            edges.add((min(a, b), max(a, b)))
    verts = {v for e in edges for v in e}
    sizes = {}
    for S in flist:
        sizes[len(S)] = sizes.get(len(S), 0) + 1
    f = [len(verts), len(edges), len(flist)] if d == 3 else [len(verts), len(edges), len(twofaces), len(flist)]
    log(f"{label}: {len(reps)} facet orbits verified exactly, f-vector {f}, closed {closed}")
    return {"facets": set(flist), "edges": sorted(edges), "closed": closed, "f": f, "sizes": dict(sorted(sizes.items())),
            "rejected": rejected}


# ------------------------------------------------------------------ groups and points
def reflection_q(alpha):
    a = [Fr(x) for x in alpha]
    aa = sum(x * x for x in a)
    d = len(a)
    return tuple(tuple((F1 if i == j else F0) - 2 * a[i] * a[j] / aa for j in range(d)) for i in range(d))


def h3_group():
    """The icosahedral group in the frame of the icosahedron (0, +-1, +-phi) (cyclic), entries in Q(sqrt5)."""
    z, o = RQ5.zero, RQ5.one
    m1 = (F0 - 1, F0)
    phi, iphi, half = (Fr(1, 2), Fr(1, 2)), (Fr(-1, 2), Fr(1, 2)), Fr(1, 2)
    diag = [tuple(tuple((m1 if (i == j == k) else (o if i == j else z)) for j in range(3)) for i in range(3)) for k in range(3)]
    cyc = ((z, z, o), (o, z, z), (z, o, z))
    n = [(phi[0] * half, phi[1] * half), (half, F0), (iphi[0] * half, iphi[1] * half)]       # (phi, 1, 1/phi)/2, a unit vector
    refl = tuple(tuple(RQ5.sub(o if i == j else z, RQ5.mul((F0 + 2, F0), RQ5.mul(n[i], n[j]))) for j in range(3)) for i in range(3))
    els, _ = closure(RQ5, diag + [cyc, refl], 3)
    ico = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            base = [z, (Fr(s1), F0), (phi[0] * s2, phi[1] * s2)]
            for k in range(3):
                ico.append(tuple(base[(i - k) % 3] for i in range(3)))
    icoset = set(ico)
    ok = all(tuple(sum_r(RQ5, [RQ5.mul(g[i][k], v[k]) for k in range(3)]) for i in range(3)) in icoset for g in els for v in ico)
    return els, ok


def sum_r(R, xs):
    acc = R.zero
    for x in xs:
        acc = R.add(acc, x)
    return acc


def det3(R, A):
    t1 = R.mul(A[0][0], R.sub(R.mul(A[1][1], A[2][2]), R.mul(A[1][2], A[2][1])))
    t2 = R.mul(A[0][1], R.sub(R.mul(A[1][0], A[2][2]), R.mul(A[1][2], A[2][0])))
    t3 = R.mul(A[0][2], R.sub(R.mul(A[1][0], A[2][1]), R.mul(A[1][1], A[2][0])))
    return R.add(R.sub(t1, t2), t3)


def embed_matrix(K, R, M, s5=None):
    if R is RQ:
        return [[K.emb(x) for x in row] for row in M]
    return [[K.add(K.emb(x[0]), K.scal(s5, x[1])) for x in row] for row in M]


def kvec(K, Mk, v):
    return tuple(sumK(K, [K.mul(Mk[i][k], v[k]) for k in range(len(v))]) for i in range(len(v)))


def sumK(K, xs):
    acc = K.Z
    for x in xs:
        acc = K.add(acc, x)
    return acc


def charpoly(R, T, d):
    """Faddeev-LeVerrier over the base ring R (division only by integers)."""
    c = [R.zero] * (d + 1)
    c[d] = R.one
    M = tuple(tuple(R.zero for _ in range(d)) for _ in range(d))
    for k in range(1, d + 1):
        TM = mm(R, T, M)
        M = tuple(tuple(R.add(TM[i][j], c[d - k + 1] if i == j else R.zero) for j in range(d)) for i in range(d))
        TM2 = mm(R, T, M)
        tr = sum_r(R, [TM2[i][i] for i in range(d)])
        c[d - k] = (-tr / k) if R is RQ else (-tr[0] / k, -tr[1] / k)
    return c


# ------------------------------------------------------------------ one snub
def run(name, R, S, d, Ku, s5u, pu, res):
    log(f"== {name}")
    gens = [(i, j, mm(R, S[i], S[j])) for i, j in itertools.combinations(range(d), 2)]
    gset = []
    for _, _, g in gens:
        gset += [g, mT(g)]
    els, idx = closure(R, gset, d)
    n = len(els)
    # left multiplication permutations
    L = [np.array([idx[mm(R, h, w)] for w in els]) for h in els]
    # G+ : right multiplication by r_ij^(+-1)
    Gp = set()
    for _, _, g in gens:
        for gg in (g, mT(g)):
            for w in range(n):
                u = idx[mm(R, els[w], gg)]
                Gp.add((min(w, u), max(w, u)))
    Gp = sorted(Gp)
    out = {"order": n, "edges_Gplus": len(Gp)}
    # (a) the uniform polytope
    Ek = [embed_matrix(Ku, R, w, s5u) for w in els]
    Xu = [kvec(Ku, Ek[w], pu) for w in range(n)]
    lens = set()
    for _, _, g in gens:
        u = idx[g]
        dvec = [Ku.sub(a, b) for a, b in zip(Xu[0], Xu[u])]
        lens.add(Ku.dot(dvec, dvec))
    hu = certify_hull(Ku, Xu, L, d, f"{name} uniform")
    out["a"] = {"equal_edges": len(lens) == 1, "closed": hu["closed"], "edges_equal_Gplus": hu["edges"] == Gp, "f_vector": hu["f"],
                "facet_sizes": hu["sizes"]}
    # (b) theta_2-realization
    T = tuple(tuple(sum_r(R, [els[g][i][j] for (a_, b_) in Gp if 0 in (a_, b_) for g in [b_ if a_ == 0 else a_]]) for j in range(d))
              for i in range(d))
    cp = charpoly(R, T, d)
    if R is RQ:
        f = [int(c) for c in cp]
        assert all(Fr(c) == cc for c, cc in zip(f, cp))
        roots = np.roots([float(c) for c in reversed(cp)])
        th = max(r.real for r in roots if abs(r.imag) < 1e-9)
        fac = factor_monic(f)
        m = min(fac, key=lambda q: abs(np.polyval([float(c) for c in reversed(q)], th)))
        K, theta = make_field(m, th)
        s5 = None
        Kemb = lambda M: embed_matrix(K, R, M)
        fstr = [str(c) for c in f]
    else:
        conj = [(c[0], -c[1]) for c in cp]
        N = [F0] * (2 * d + 1)
        for i, a in enumerate(cp):
            for j, b in enumerate(conj):
                prod = RQ5.mul(a, b)
                N[i + j] += prod[0]
        roots = np.roots([RQ5.flt(c) for c in reversed(cp)])
        th = max(r.real for r in roots if abs(r.imag) < 1e-9)
        assert all(c.denominator == 1 for c in N), ('norm polynomial not integral', N)
        fac = factor_monic([int(c) for c in N])
        m = min(fac, key=lambda q: abs(np.polyval([float(c) for c in reversed(q)], th)))
        K, theta = make_field(m, th)
        # sqrt5 is recovered from f(theta) = 0 below; its square and sign are then checked exactly
        num = K.emb(F0)
        tp = K.O
        for k in range(d + 1):                       # theta^3 + c2' theta^2 + ... (rational parts)
            num = K.add(num, K.scal(tp, cp[k][0]))
            tp = K.mul(tp, theta)
        den = K.Z
        tp = K.O
        for k in range(d):                           # c2'' theta^2 + c1'' theta + c0''
            den = K.add(den, K.scal(tp, cp[k][1]))
            tp = K.mul(tp, theta)
        assert not K.zero(den), "sqrt5 is not in Q(theta_2)"
        s5 = K.sub(K.Z, K.mul(num, K.inv(den)))
        assert K.zero(K.sub(K.mul(s5, s5), K.emb(5))) and K.sign(s5) > 0
        Kemb = lambda M: embed_matrix(K, R, M, s5)
        fstr = [f"{c[0]} + {c[1]}*sqrt5" for c in cp]
    Tk = Kemb(T)
    p = K.nullvec([[K.sub(Tk[i][j], theta if i == j else K.Z) for j in range(d)] for i in range(d)])
    Ekt = [Kemb(w) for w in els]
    Xt = [kvec(K, Ekt[w], p) for w in range(n)]
    adj = [[] for _ in range(n)]
    for u, v in Gp:
        adj[u].append(v)
        adj[v].append(u)
    eig_ok = all(K.zero(K.sub(sumK(K, [Xt[u][j] for u in adj[w]]), K.mul(theta, Xt[w][j]))) for w in range(n) for j in range(d))
    rank_ok = K.rank([list(r) for r in Xt[:40]]) == d
    out["b"] = {"char_poly_of_T": fstr, "theta2_min_poly": m, "theta2": str(K.dec(theta))[:20], "eigen_exact": eig_ok, "rank": rank_ok}
    # (c) inertia
    tf = float(K.dec(theta))
    t1 = Fr(math.floor(tf * 10 ** 6), 10 ** 6)
    t2 = t1 + Fr(1, 10 ** 6)
    below = K.sign(K.sub(theta, K.emb(t1))) > 0
    above = K.sign(K.sub(K.emb(t2), theta)) > 0
    E = set(Gp)
    A = [[1 if (min(u, v), max(u, v)) in E else 0 for v in range(n)] for u in range(n)]
    n1, n2 = co.count_above(A, t1), co.count_above(A, t2)
    out["c"] = {"t1_below": below, "t2_above": above, "above_t1": n1, "above_t2": n2, "multiplicity": (n1 - n2) if n1 and n2 else None}
    # (d) hull of the realization
    ht = certify_hull(K, Xt, L, d, f"{name} theta_2-realization")
    out["d"] = {"closed": ht["closed"], "edges_equal_Gplus": ht["edges"] == Gp, "same_faces_as_uniform": ht["facets"] == hu["facets"],
                "f_vector": ht["f"]}
    # read: is the uniform polytope itself theta_2-spectral? Only if p_u is an eigenvector of T (Schur), i.e. T p_u parallel to p_u.
    Tu = embed_matrix(Ku, R, T, s5u)
    out["read_uniform_not_theta2_spectral_exact"] = Ku.rank([list(pu), list(kvec(Ku, Tu, pu))]) == 2
    pu_f = np.array([float(Ku.dec(c)) for c in Xu[0]])
    pt_f = np.array([float(K.dec(c)) for c in Xt[0]])
    out["read_cos_angle_uniform_vs_theta2_point"] = float(abs(pu_f @ pt_f) / (np.linalg.norm(pu_f) * np.linalg.norm(pt_f)))
    exp_f = {"snub cube": [24, 60, 38], "snub dodecahedron": [60, 150, 92], "snub 24-cell": [96, 432, 480, 144]}[name]
    out["held"] = bool(out["a"]["equal_edges"] and hu["closed"] and hu["edges"] == Gp and hu["f"] == exp_f and eig_ok and rank_ok
                       and below and above and n1 == d + 1 and n2 == 1 and ht["closed"] and ht["edges"] == Gp
                       and ht["facets"] == hu["facets"])
    log(name, json.dumps({k: v for k, v in out.items() if k in ("a", "b", "c", "d")}, default=str)[:900])
    res[name] = out


def main():
    res = {}
    # ---- U2: duoprisms
    worst = 0.0
    u2 = True
    for p in range(3, 21):
        Cp = np.zeros((p, p))
        for i in range(p):
            Cp[i, (i + 1) % p] = Cp[(i + 1) % p, i] = 1
        Lc = np.diag(Cp.sum(1)) - Cp
        L2 = np.kron(Lc, np.eye(p)) + np.kron(np.eye(p), Lc)
        ev, U = np.linalg.eigh(L2)
        lam = 2 - 2 * math.cos(2 * math.pi / p)
        mult = int(np.sum(np.abs(ev - lam) < 1e-9))
        ang = 2 * math.pi * np.arange(p) / p
        X = np.array([[math.cos(ang[a]), math.sin(ang[a]), math.cos(ang[b]), math.sin(ang[b])] for a in range(p) for b in range(p)])
        resid = float(np.linalg.norm(L2 @ X - lam * X) / np.linalg.norm(X))
        u2 &= mult == 4 and abs(ev[1] - lam) < 1e-9 and resid < 1e-9 and np.linalg.matrix_rank(X) == 4
        worst = max(worst, resid)
    res["U2"] = {"p_range": [3, 20], "worst_residual": worst, "held": bool(u2)}
    log("U2", res["U2"])
    # ---- S1: snub cube (B3+), uniform point (t, 1, 1/t), t tribonacci
    Kt, t = make_field([-1, -1, -1, 1], 1.839286755214161)
    it = Kt.inv(t)
    S_b3 = [reflection_q((1, -1, 0)), reflection_q((0, 1, -1)), reflection_q((0, 0, 1))]
    run("snub cube", RQ, S_b3, 3, Kt, None, (t, Kt.O, it), res)
    # ---- S2: snub dodecahedron (H3+), the article's point, xi root of x^3 + 2x^2 - phi^2
    mu = [1, 0, -6, -3, 4, 4, 1]          # x^6 + 4x^5 + 4x^4 - 3x^3 - 6x^2 + 1 = (x^3+2x^2)^2 - 3(x^3+2x^2) + 1
    fac = factor_monic(mu)
    assert fac == [mu], ("xi's polynomial factors", fac)
    Kx, xi = make_field(mu, 0.94315125924)
    x2 = Kx.mul(xi, xi)
    x3 = Kx.mul(x2, xi)
    phi = Kx.sub(Kx.add(x3, Kx.scal(x2, Fr(2))), Kx.O)
    s5x = Kx.sub(Kx.scal(phi, Fr(2)), Kx.O)
    assert Kx.zero(Kx.sub(Kx.mul(s5x, s5x), Kx.emb(5))) and Kx.sign(s5x) > 0
    phi2 = Kx.mul(phi, phi)
    phi3 = Kx.mul(phi2, phi)
    pu = (Kx.sub(phi2, Kx.mul(phi2, xi)), Kx.add(Kx.sub(Kx.mul(phi, xi), phi3), Kx.scal(Kx.mul(phi, x2), Fr(2))), xi)
    h3, ico_ok = h3_group()
    assert len(h3) == 120 and ico_ok, ("H3", len(h3), ico_ok)
    # simple roots for the chamber of pu: reflections, roots, positive roots, extreme rays (floating point), verified exactly
    refls = [g for g in h3 if det3(RQ5, g) == (F0 - 1, F0) and sum_r(RQ5, [g[i][i] for i in range(3)]) == (F1, F0)]
    assert len(refls) == 15
    roots = []
    for g in refls:
        Ig = [[RQ5.sub(RQ5.one if i == j else RQ5.zero, g[i][j]) for j in range(3)] for i in range(3)]
        col = next(c for c in range(3) if any(Ig[i][c] != RQ5.zero for i in range(3)))
        r = tuple(Ig[i][col] for i in range(3))
        rk = [Kx.add(Kx.emb(x[0]), Kx.scal(s5x, x[1])) for x in r]
        sg = Kx.sign(Kx.dot(rk, list(pu)))
        assert sg != 0
        roots.append((g, r if sg > 0 else tuple((-x[0], -x[1]) for x in r)))
    puf = np.array([float(Kx.dec(c)) for c in pu])
    P = np.array([[RQ5.flt(x) for x in r] for _, r in roots])
    P = P / (P @ puf)[:, None]
    base = np.linalg.svd(np.c_[P - P.mean(0)])[2][:2]
    hull2 = ConvexHull((P - P.mean(0)) @ base.T)
    simple = [roots[i] for i in hull2.vertices]
    assert len(simple) == 3
    Sk = [[[Kx.add(Kx.emb(x[0]), Kx.scal(s5x, x[1])) for x in r] for r in [rr for _, rr in simple]]][0]
    nonneg = True
    for _, r in roots:
        rk = [Kx.add(Kx.emb(x[0]), Kx.scal(s5x, x[1])) for x in r]
        cf = Kx.solve([[Sk[j][i] for j in range(3)] for i in range(3)], rk)
        nonneg &= all(Kx.sign(c) >= 0 for c in cf)
    assert nonneg, "positive roots are not nonnegative combinations of the chosen simple roots"
    run("snub dodecahedron", RQ5, [g for g, _ in simple], 3, Kx, s5x, pu, res)
    # ---- S3: snub 24-cell (D4+), uniform point (phi, 1, 1/phi, 0)/2
    K5, r5 = make_field([-5, 0, 1], math.sqrt(5))
    phi5 = K5.scal(K5.add(K5.O, r5), Fr(1, 2))
    S_d4, _ = co.group_data("D4")
    pu4 = (K5.scal(phi5, Fr(1, 2)), K5.emb(Fr(1, 2)), K5.scal(K5.sub(phi5, K5.O), Fr(1, 2)), K5.Z)
    run("snub 24-cell", RQ, S_d4, 4, K5, None, pu4, res)
    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "snubs_checks.json", "w"), indent=1, default=str)
    for k in ("U2", "snub cube", "snub dodecahedron", "snub 24-cell"):
        print(k, "HELD" if res[k]["held"] else "FAILED")


if __name__ == "__main__":
    main()
