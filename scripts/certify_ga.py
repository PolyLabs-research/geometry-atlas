"""Exact certificate for Observation C(a): the theta_2-realization of the grand antiprism.

Checks C1-C6 of docs/symmetry/certificate-predictions.md. Every decision is exact: coordinates lie in Q(sqrt5), the
eigenvectors in K = Q(sqrt5)(sqrt Delta), and signs are decided by comparing squares. Floating point is used only to
propose candidate facets, and each candidate is then verified exactly. Writes data/symmetry/certificate_ga.json.

    uv run python scripts/certify_ga.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from beyond_data import facet_data, izmestiev  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.1f}s]", *a, flush=True)


# ------------------------------------------------------------------ Q(sqrt5): pairs (a, b) = a + b sqrt5
Z5, O5 = (Fr(0), Fr(0)), (Fr(1), Fr(0))


def qa(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qs(x, y):
    return (x[0] - y[0], x[1] - y[1])


def qm(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def qsc(x, r):
    return (x[0] * r, x[1] * r)


def qinv(x):
    n = x[0] * x[0] - 5 * x[1] * x[1]
    return (x[0] / n, -x[1] / n)


def sgn(r):
    return (r > 0) - (r < 0)


def qsign(x):
    """Exact sign of a + b sqrt5: if the signs differ, compare a^2 with 5 b^2 (never equal unless both are 0)."""
    sa, sb = sgn(x[0]), sgn(x[1])
    if sb == 0 or sa == sb:
        return sa
    if sa == 0:
        return sb
    return sa if x[0] * x[0] > 5 * x[1] * x[1] else sb


def qf(x):
    return float(x[0]) + float(x[1]) * math.sqrt(5)


getcontext().prec = 60
SQRT5 = Decimal(5).sqrt()


def qd(x):
    """60-digit value of a + b sqrt5 (for reporting only; no decision uses it)."""
    return Decimal(x[0].numerator) / Decimal(x[0].denominator) + Decimal(x[1].numerator) / Decimal(x[1].denominator) * SQRT5


def kd(F, x):
    return qd(x[0]) + qd(x[1]) * qd(F.D).sqrt()


def qstr(x):
    return f"{x[0]} + {x[1]}*sqrt5"


# ------------------------------------------------------------------ K = Q(sqrt5)(s), s = sqrt(D): pairs (p, q) = p + q s
class Field:
    def __init__(self, D):
        self.D = D
        assert qsign(D) > 0
        self.Z, self.O = (Z5, Z5), (O5, Z5)

    def emb(self, x):
        return (x, Z5)

    def add(self, x, y):
        return (qa(x[0], y[0]), qa(x[1], y[1]))

    def sub(self, x, y):
        return (qs(x[0], y[0]), qs(x[1], y[1]))

    def mul(self, x, y):
        return (qa(qm(x[0], y[0]), qm(qm(x[1], y[1]), self.D)), qa(qm(x[0], y[1]), qm(x[1], y[0])))

    def inv(self, x):
        n = qs(qm(x[0], x[0]), qm(qm(x[1], x[1]), self.D))
        ni = qinv(n)
        return (qm(x[0], ni), qm((-x[1][0], -x[1][1]), ni))

    def zero(self, x):
        return x[0] == Z5 and x[1] == Z5

    def sign(self, x):
        sp, sq = qsign(x[0]), qsign(x[1])
        if sq == 0 or sp == sq:
            return sp
        if sp == 0:
            return sq
        return sp if qsign(qs(qm(x[0], x[0]), qm(qm(x[1], x[1]), self.D))) > 0 else sq

    def flt(self, x):
        return qf(x[0]) + qf(x[1]) * math.sqrt(qf(self.D))

    def dot(self, u, v):
        acc = self.Z
        for a, b in zip(u, v):
            acc = self.add(acc, self.mul(a, b))
        return acc

    def solve(self, M, rhs):
        """Exact Gaussian elimination; returns None if M is singular."""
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
        rk, col, m = 0, 0, len(rows[0]) if rows else 0
        while rk < len(rows) and col < m:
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


def kstr(F, x):
    return f"({qstr(x[0])}) + ({qstr(x[1])})*sqrtDelta"


# ------------------------------------------------------------------ the shape
def parity(p):
    return sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j]) % 2


def cell600():
    V = []
    for i in range(4):
        for s in (1, -1):
            v = [Z5] * 4
            v[i] = (Fr(s), Fr(0))
            V.append(tuple(v))
    for sg in itertools.product((Fr(1, 2), Fr(-1, 2)), repeat=4):
        V.append(tuple((s, Fr(0)) for s in sg))
    base = [(Fr(1, 4), Fr(1, 4)), (Fr(1, 2), Fr(0)), (Fr(-1, 4), Fr(1, 4))]   # phi/2, 1/2, 1/(2 phi)
    for p in itertools.permutations(range(4)):
        if parity(p):
            continue
        for sg in itertools.product((1, -1), repeat=3):
            vals = [qsc(base[k], sg[k]) for k in range(3)] + [Z5]
            V.append(tuple(vals[p[k]] for k in range(4)))
    return sorted(set(V))


def qdot(u, v):
    acc = Z5
    for a, b in zip(u, v):
        acc = qa(acc, qm(a, b))
    return acc


# ------------------------------------------------------------------ exact inertia (Sylvester) of q A - p I
def eigen_count_above(adj, n, t):
    """Number of eigenvalues of the adjacency matrix above the rational t, by fraction-free elimination of q A - p I."""
    p, q = t.numerator, t.denominator
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        M[i][i] = -p
        for j in adj[i]:
            M[i][j] = q
    prev, minors = 1, []
    for k in range(n):
        piv = M[k][k]
        if piv == 0:
            return None
        minors.append(piv)
        for i in range(k + 1, n):
            Mi, Mik = M[i], M[i][k]
            Mk = M[k]
            for j in range(k + 1, n):
                Mi[j] = (Mi[j] * piv - Mik * Mk[j]) // prev
        prev = piv
    seq = [1] + minors
    neg = sum(1 for i in range(n) if (seq[i] > 0) != (seq[i + 1] > 0))
    return n - neg


# ------------------------------------------------------------------ exact hull certificate
def certify_hull(F, X, label):
    """Verify the candidate facets exactly, test closure, and return facets, 2-faces and edges."""
    n = len(X)
    Xf = np.array([[F.flt(c) for c in row] for row in X])
    _, _, members = facet_data(Xf)
    facets = {}
    for mem in members:
        S = sorted(int(v) for v in mem)
        normal = None
        for quad in itertools.combinations(S, 4):
            normal = F.solve([X[v] for v in quad], [F.O] * 4)
            if normal is not None:
                break
        assert normal is not None, (label, "no 4 independent vertices", S)
        tight = []
        for v in range(n):
            g = F.sub(F.O, F.dot(normal, X[v]))
            if F.zero(g):
                tight.append(v)
            else:
                assert F.sign(g) > 0, (label, "a vertex beyond a candidate facet")
        facets[frozenset(tight)] = normal
    flist = list(facets.items())
    log(f"{label}: {len(flist)} facets verified exactly")
    # 2-faces: intersections of two facets in affine dimension 2
    twofaces_of = {S: set() for S, _ in flist}
    twofaces = set()
    for (S1, _), (S2, _) in itertools.combinations(flist, 2):
        T = S1 & S2
        if len(T) < 3:
            continue
        T = sorted(T)
        o = X[T[0]]
        if F.rank([[F.sub(c, d) for c, d in zip(X[t], o)] for t in T[1:]]) == 2:
            fT = frozenset(T)
            twofaces.add(fT)
            twofaces_of[S1].add(fT)
            twofaces_of[S2].add(fT)
    sides_of = {T: polygon_sides(F, X, sorted(T)) for T in twofaces}
    closed = True
    for S, Ts in twofaces_of.items():
        count = {}
        for T in Ts:
            for e in sides_of[T]:
                count[e] = count.get(e, 0) + 1
        if not count or any(c != 2 for c in count.values()):
            closed = False
        if len(S) - len(count) + len(Ts) != 2:        # Euler on the facet
            closed = False
    edges = sorted({e for T in twofaces for e in sides_of[T]})
    verts = sorted({v for e in edges for v in e})
    return {"facets": flist, "twofaces": twofaces, "twofaces_of": twofaces_of, "edges": edges, "closed": closed,
            "f": [len(verts), len(edges), len(twofaces), len(flist)]}


def polygon_sides(F, X, T):
    """Sides of a convex polygon with vertex set T (exact): pairs with all other vertices strictly on one side."""
    if len(T) == 3:
        return [tuple(sorted(e)) for e in itertools.combinations(T, 2)]
    o = X[T[0]]
    d = [[F.sub(c, e) for c, e in zip(X[t], o)] for t in T[1:]]
    # a coordinate pair on which the plane projects injectively
    pair = None
    for i, j in itertools.combinations(range(4), 2):
        for a, b in itertools.combinations(range(len(d)), 2):
            det = F.sub(F.mul(d[a][i], d[b][j]), F.mul(d[a][j], d[b][i]))
            if not F.zero(det):
                pair = (i, j)
                break
        if pair:
            break
    i, j = pair
    P = {t: (X[t][i], X[t][j]) for t in T}
    sides = []
    for u, v in itertools.combinations(T, 2):
        s = set()
        for w in T:
            if w in (u, v):
                continue
            cr = F.sub(F.mul(F.sub(P[w][0], P[u][0]), F.sub(P[v][1], P[u][1])),
                       F.mul(F.sub(P[w][1], P[u][1]), F.sub(P[v][0], P[u][0])))
            s.add(F.sign(cr))
        if len(s) == 1 and 0 not in s:
            sides.append((u, v))
    assert len(sides) == len(T), ("polygon", T, sides)
    return sides


# ------------------------------------------------------------------ Izmestiev's entries, exactly squared
def izmestiev_squares(F, X, cert):
    flist = dict(cert["facets"])
    w2 = {}
    for (u, v) in cert["edges"]:
        Fs = [S for S in flist if u in S and v in S]
        nb = {S: [S2 for S2 in Fs if S2 != S and frozenset(S & S2) in cert["twofaces"] and u in (S & S2) and v in (S & S2)]
              for S in Fs}
        assert all(len(x) == 2 for x in nb.values()), ("facets around an edge", u, v)
        cyc, prev = [Fs[0]], None
        while len(cyc) < len(Fs):
            nxt = [S for S in nb[cyc[-1]] if S != prev][0]
            prev = cyc[-1]
            cyc.append(nxt)
        assert cyc[0] in nb[cyc[-1]]
        y = [flist[S] for S in cyc]
        B = {}
        for k in range(1, len(y) - 1):
            a = [F.sub(c, e) for c, e in zip(y[k], y[0])]
            b = [F.sub(c, e) for c, e in zip(y[k + 1], y[0])]
            for i, j in itertools.combinations(range(4), 2):
                B[(i, j)] = F.add(B.get((i, j), F.Z), F.sub(F.mul(a[i], b[j]), F.mul(a[j], b[i])))
        area2 = F.Z
        for val in B.values():
            area2 = F.add(area2, F.mul(val, val))
        area2 = F.mul(area2, F.emb((Fr(1, 4), Fr(0))))
        xu, xv = X[u], X[v]
        wedge2 = F.sub(F.mul(F.dot(xu, xu), F.dot(xv, xv)), F.mul(F.dot(xu, xv), F.dot(xu, xv)))
        w2[(u, v)] = F.mul(area2, F.inv(wedge2))
    return w2


def main():
    res = {}
    # ---- C1
    V = cell600()
    norms_ok = all(qdot(x, x) == O5 for x in V)
    phi = (Fr(1, 2), Fr(1, 2))
    inplane = [x for x in V if x[3] == Z5 and qm(phi, x[2]) == x[1]]
    perp = [x for x in V if x[0] == Z5 and qa(qm(phi, x[1]), x[2]) == Z5]
    X1 = [x for x in V if x not in inplane and x not in perp]
    n = len(X1)
    half_phi = (Fr(1, 4), Fr(1, 4))                                   # <x, y> = phi/2 on edges
    adj = [[j for j in range(n) if j != i and qdot(X1[i], X1[j]) == half_phi] for i in range(n)]
    G = sorted((i, j) for i in range(n) for j in adj[i] if i < j)
    res["C1"] = {"cell600": len(V), "unit_norms": norms_ok, "removed": [len(inplane), len(perp)], "vertices": n, "edges": len(G),
                 "degrees": sorted({len(a) for a in adj})}
    res["C1"]["held"] = bool(len(V) == 120 and norms_ok and len(inplane) == 10 and len(perp) == 10 and n == 100 and len(G) == 500
                             and res["C1"]["degrees"] == [10])
    log("C1", res["C1"])

    # ---- C2
    X2 = [tuple(qa_sum(X1[u][j] for u in adj[v]) for j in range(4)) for v in range(n)]
    AX2 = [tuple(qa_sum(X2[u][j] for u in adj[v]) for j in range(4)) for v in range(n)]
    sol = None
    for (v1, j1), (v2, j2) in itertools.combinations([(v, j) for v in range(4) for j in range(4)], 2):
        det = qs(qm(X1[v1][j1], X2[v2][j2]), qm(X1[v2][j2], X2[v1][j1]))
        if det != Z5:
            di = qinv(det)
            a = qm(qs(qm(AX2[v1][j1], X2[v2][j2]), qm(AX2[v2][j2], X2[v1][j1])), di)
            b = qm(qs(qm(X1[v1][j1], AX2[v2][j2]), qm(X1[v2][j2], AX2[v1][j1])), di)
            sol = (a, b)
            break
    a, b = sol
    invariant = all(AX2[v][j] == qa(qm(a, X1[v][j]), qm(b, X2[v][j])) for v in range(n) for j in range(4))
    D = qa(qm(b, b), qsc(a, 4))
    N = D[0] * D[0] - 5 * D[1] * D[1]
    norm_is_square = N >= 0 and math.isqrt(N.numerator) ** 2 == N.numerator and math.isqrt(N.denominator) ** 2 == N.denominator
    assert not norm_is_square, "Delta might be a square in Q(sqrt5): handle separately"
    K = Field(D)
    theta = (qsc(b, Fr(1, 2)), (Fr(1, 2), Fr(0)))                    # (b + s)/2
    th_minus_b = (qsc(b, Fr(-1, 2)), (Fr(1, 2), Fr(0)))               # (s - b)/2
    Xt = [tuple(K.add(K.mul(th_minus_b, K.emb(X1[v][j])), K.emb(X2[v][j])) for j in range(4)) for v in range(n)]
    eig_ok = all(K.zero(K.sub(sumK(K, (Xt[u][j] for u in adj[v])), K.mul(theta, Xt[v][j]))) for v in range(n) for j in range(4))
    rank4 = K.rank([list(r) for r in Xt]) == 4
    tf = float(kd(K, theta))
    # minimal polynomial over Q: (t^2 - b t - a)(t^2 - b' t - a'), ' = conjugation sqrt5 -> -sqrt5
    bc, ac = (b[0], -b[1]), (a[0], -a[1])
    c3 = -(qa(b, bc)[0])
    c2 = qa(qm(b, bc), (-(qa(a, ac)[0]), Fr(0)))[0]
    c1 = qa(qm(b, ac), qm(a, bc))[0]
    c0 = qm(a, ac)[0]
    res["C2"] = {"a": qstr(a), "b": qstr(b), "Delta": qstr(D), "Delta_float": qf(D), "norm_of_Delta": str(N),
                 "invariant_400_entries": invariant, "theta2": tf, "theta2_minus_8.228511": tf - 8.228511,
                 "eigen_equation_exact": eig_ok, "rank4": rank4,
                 "quartic_over_Q_irreducibility_not_checked": f"t^4 + ({c3}) t^3 + ({c2}) t^2 + ({c1}) t + ({c0})"}
    res["C2"]["held"] = bool(invariant and qsign(D) > 0 and abs(tf - 8.228511) < 1e-6 and eig_ok and rank4)
    log("C2", res["C2"])

    # ---- C3
    t1, t2 = Fr(82285, 10000), Fr(82286, 10000)
    below = K.sign(K.sub(theta, K.emb((t1, Fr(0))))) > 0
    above = K.sign(K.sub(K.emb((t2, Fr(0))), theta)) > 0
    n1, n2 = eigen_count_above(adj, n, t1), eigen_count_above(adj, n, t2)
    res["C3"] = {"t1": str(t1), "t2": str(t2), "t1_below_theta": below, "t2_above_theta": above,
                 "eigenvalues_above_t1": n1, "eigenvalues_above_t2": n2}
    res["C3"]["held"] = bool(below and above and n1 == 5 and n2 == 1)
    log("C3", res["C3"])

    # ---- C4, C5
    cert_t = certify_hull(K, Xt, "theta_2-realization")
    res["C4"] = {"closed": cert_t["closed"], "f_vector": cert_t["f"], "edges_equal_G": cert_t["edges"] == G}
    res["C4"]["held"] = bool(cert_t["closed"] and cert_t["f"] == [100, 500, 720, 320] and cert_t["edges"] == G)
    log("C4", res["C4"])
    X1K = [tuple(K.emb(c) for c in row) for row in X1]
    cert_1 = certify_hull(K, X1K, "standard grand antiprism")
    same_facets = {S for S, _ in cert_t["facets"]} == {S for S, _ in cert_1["facets"]}
    cells = sorted({len(S) for S, _ in cert_t["facets"]})
    res["C5"] = {"standard_closed": cert_1["closed"], "standard_f_vector": cert_1["f"], "standard_edges_equal_G": cert_1["edges"] == G,
                 "same_facet_vertex_sets": same_facets, "facet_sizes": cells,
                 "facet_counts": {str(k): sum(1 for S, _ in cert_t["facets"] if len(S) == k) for k in cells}}
    res["C5"]["held"] = bool(cert_1["closed"] and cert_1["f"] == [100, 500, 720, 320] and cert_1["edges"] == G and same_facets)
    log("C5", res["C5"])

    # ---- C6
    w2 = izmestiev_squares(K, Xt, cert_t)
    values = {}
    for e, val in w2.items():
        values.setdefault(val, []).append(e)
    vals = sorted(values, key=lambda v: kd(K, v))
    distinct_exact = all(K.sign(K.sub(vals[i + 1], vals[i])) > 0 for i in range(len(vals) - 1))
    ratio_d = (kd(K, vals[-1]) / kd(K, vals[0])).sqrt()
    ratio = float(ratio_d)
    # floating-point cross-check against the all-facets implementation
    Xf = np.array([[K.flt(c) for c in row] for row in Xt])
    z = izmestiev(Xf, np.array(G))
    wf = {e: float(x) for e, x in zip(G, z["w"])}
    cross = max(abs(float(kd(K, w2[e]).sqrt()) - wf[e]) / wf[e] for e in G)
    res["C6"] = {"distinct_values": len(vals), "edges_per_value": [len(values[v]) for v in vals],
                 "values_float": [float(kd(K, v).sqrt()) for v in vals], "values_strictly_increasing_exact": distinct_exact,
                 "max_min_ratio": ratio, "max_min_ratio_30_digits": str(ratio_d)[:32], "float_crosscheck_rel_diff": cross,
                 "squared_values_exact": [kstr(K, v) for v in vals]}
    res["C6"]["held"] = bool(len(vals) >= 2 and distinct_exact and abs(ratio - 1.569) <= 0.001)
    log("C6", {k: v for k, v in res["C6"].items() if k != "squared_values_exact"})

    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "certificate_ga.json", "w"), indent=1, default=str)
    for k in ("C1", "C2", "C3", "C4", "C5", "C6"):
        print(k, "HELD" if res[k]["held"] else "FAILED")


def qa_sum(it):
    acc = Z5
    for x in it:
        acc = qa(acc, x)
    return acc


def sumK(F, it):
    acc = F.Z
    for x in it:
        acc = F.add(acc, x)
    return acc


if __name__ == "__main__":
    main()
