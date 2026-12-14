"""Checks A1-D3 of docs/symmetry/leads-predictions.md: the -1 of the 3D snubs and the factor 2 between the snub cube and the
snub 24-cell, explained by star diagrams.

A: exact polynomial identities over Q in the root basis, every cosine a symbol (own small polynomial class, no new dependency).
B: exact values against stored data (Q and Q(sqrt5)).
C: the actual snub graphs (Cayley graphs of W+), floating point.
D: controls (antiprisms, folding without a star, random stars).
Writes data/symmetry/leads_checks.json.

    OMP_NUM_THREADS=1 uv run python scripts/leads_checks.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import deque
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.1f}s]", *a, flush=True)


# ------------------------------------------------------------------ exact multivariate polynomials over Q
class Poly:
    __slots__ = ("t", "n")

    def __init__(self, terms, n):
        self.n = n
        self.t = {e: c for e, c in terms.items() if c != 0}

    @staticmethod
    def const(c, n):
        return Poly({(0,) * n: Fr(c)}, n)

    @staticmethod
    def var(i, n):
        e = [0] * n
        e[i] = 1
        return Poly({tuple(e): Fr(1)}, n)

    def _lift(self, o):
        return o if isinstance(o, Poly) else Poly.const(o, self.n)

    def __add__(self, o):
        o = self._lift(o)
        r = dict(self.t)
        for e, c in o.t.items():
            r[e] = r.get(e, 0) + c
        return Poly(r, self.n)

    __radd__ = __add__

    def __neg__(self):
        return Poly({e: -c for e, c in self.t.items()}, self.n)

    def __sub__(self, o):
        return self + (-self._lift(o))

    def __rsub__(self, o):
        return self._lift(o) - self

    def __mul__(self, o):
        o = self._lift(o)
        r = {}
        for e1, c1 in self.t.items():
            for e2, c2 in o.t.items():
                e = tuple(a + b for a, b in zip(e1, e2))
                r[e] = r.get(e, 0) + c1 * c2
        return Poly(r, self.n)

    __rmul__ = __mul__

    def __pow__(self, k):
        r = Poly.const(1, self.n)
        for _ in range(k):
            r = r * self
        return r

    def is_zero(self):
        return not self.t


def mat_mul(X, Y):
    n = len(X)
    return [[sum((X[i][l] * Y[l][j] for l in range(n)), Poly.const(0, X[0][0].n)) for j in range(n)] for i in range(n)]


def mat_add(X, Y):
    return [[X[i][j] + Y[i][j] for j in range(len(X))] for i in range(len(X))]


def det(M):
    """Determinant by Laplace expansion along rows with memoized minors (fine up to 6 x 6)."""
    n = len(M)
    nv = M[0][0].n

    @lru_cache(maxsize=None)
    def minor(r, cols):
        if r == n:
            return Poly.const(1, nv)
        total = Poly.const(0, nv)
        for pos, c in enumerate(cols):
            if M[r][c].is_zero():
                continue
            rest = cols[:pos] + cols[pos + 1:]
            term = M[r][c] * minor(r + 1, rest)
            total = total + (term if pos % 2 == 0 else -term)
        return total

    return minor(0, tuple(range(n)))


def binom2(k):
    return k * (k - 1) // 2


def check_A1(k):
    """Star with center 0 and leaves 1..k; variables A_1..A_k and t (index k)."""
    nv = k + 1
    A = [None] + [Poly.var(i, nv) for i in range(k)]
    t = Poly.var(k, nv)
    zero, one = Poly.const(0, nv), Poly.const(1, nv)
    n = k + 1
    C = [[zero] * n for _ in range(n)]
    for i in range(n):
        C[i][i] = one
    for l in range(1, n):
        C[0][l] = C[l][0] = -A[l]
    S = []
    for i in range(n):
        M = [[one if r == c else zero for c in range(n)] for r in range(n)]
        M[i] = [(one if c == i else zero) - 2 * C[i][c] for c in range(n)]
        S.append(M)
    T = [[zero] * n for _ in range(n)]
    for l in range(1, n):
        T = mat_add(T, mat_add(mat_mul(S[0], S[l]), mat_mul(S[l], S[0])))
    for i in range(1, n):
        for j in range(i + 1, n):
            T = mat_add(T, mat_mul(S[i], S[j]))
    col = lambda j: [T[r][j] for r in range(n)]
    Ssum = sum((A[l] * A[l] for l in range(1, n)), zero)
    D = one - Ssum
    lam = Fr(k * k - k - 4, 2)
    w = [zero] + [A[l] for l in range(1, n)]
    e = lambda j: [one if r == j else zero for r in range(n)]
    vec_eq = lambda x, y: all((a - b).is_zero() for a, b in zip(x, y))
    lin = lambda *pairs: [sum((c * v[r] for c, v in pairs), zero) for r in range(n)]
    ok_leaves = all(vec_eq(col(l), lin((lam, e(l)), (4 * (k - 1) * A[l], e(0)), (4 * A[l], w))) for l in range(1, n))
    ok_center = vec_eq(col(0), lin((binom2(k) + 4 * Ssum - 2 * k, e(0)), (2 * (k - 1), w)))
    u = [e(0)[r] + w[r] for r in range(n)]
    Tu = [sum((T[r][c] * u[c] for c in range(n)), zero) for r in range(n)]
    ok_u = vec_eq(Tu, lin((2 * k + binom2(k) - 4 * D, u), (-4 * (k - 1) * D, e(0))))
    # characteristic polynomial
    tI_T = [[(t if r == c else zero) - T[r][c] for c in range(n)] for r in range(n)]
    m11 = binom2(k) - 4 * k + 6 - 4 * D
    m22 = 2 * k + binom2(k) - 4 * D
    tau = m11 + m22
    delta = m11 * m22 + 8 * (k - 1) ** 2 * D
    predicted = (t - lam) ** (k - 1) * (t * t - tau * t + delta)
    ok_charpoly = (det(tI_T) - predicted).is_zero()
    # (iii): M(k, D) = (k - 1) M(2, D) + (k - 2)((k - 5)/2 + 4D) I, entrywise in the symbol D
    Dv = Poly.var(0, 1)
    Mk = lambda kk: [[binom2(kk) - 4 * kk + 6 - 4 * Dv, Poly.const(-4 * (kk - 1), 1)],
                     [2 * (kk - 1) * Dv, 2 * kk + binom2(kk) - 4 * Dv]]
    shift = (k - 2) * (Fr(k - 5, 2) + 4 * Dv)
    lhs, m2 = Mk(k), Mk(2)
    ok_iii = all((lhs[i][j] - (k - 1) * m2[i][j] - (shift if i == j else 0)).is_zero() for i in range(2) for j in range(2))
    res = {"T_on_leaves": ok_leaves, "T_on_center": ok_center, "T_on_u": ok_u, "charpoly": ok_charpoly,
           "identity_iii": ok_iii, "lambda_k": str(lam)}
    if k == 2:
        v = lin((A[2], e(1)), (-A[1], e(2)))
        Tv = [sum((T[r][c] * v[c] for c in range(n)), zero) for r in range(n)]
        res["A2_minus_one_eigenvector"] = vec_eq(Tv, [-x for x in v])
        pred2 = (t + 1) * (t * t - (4 - 8 * D) * t + 16 * D * D - 8 * D - 5)
        res["A2_charpoly"] = (det(tI_T) - pred2).is_zero()
    return res


# ------------------------------------------------------------------ exact values: Q(sqrt5) as pairs (a, b) = a + b sqrt5
def qa(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qm(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def qp_mul(p, q):
    r = [(Fr(0), Fr(0))] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] = qa(r[i + j], qm(a, b))
    return r


def Q(a, b=0):
    return (Fr(a), Fr(b))


def plane_factor(k, D):
    """t^2 - tau t + delta over Q(sqrt5), constant first; D a pair."""
    c = lambda x: Q(x)
    m11 = qa(c(binom2(k) - 4 * k + 6), qm(c(-4), D))
    m22 = qa(c(2 * k + binom2(k)), qm(c(-4), D))
    tau = qa(m11, m22)
    delta = qa(qm(m11, m22), qm(c(8 * (k - 1) ** 2), D))
    return [delta, qm(c(-1), tau), c(1)]


def full_charpoly(k, D):
    lam = Fr(k * k - k - 4, 2)
    p = plane_factor(k, D)
    for _ in range(k - 1):
        p = qp_mul(p, [Q(-lam), Q(1)])
    return p


def parse_q5(s):
    s = str(s).replace(" ", "")
    if "sqrt5" not in s:
        return Q(Fr(s))
    a, b = s.split("+", 1) if not s.startswith("-") or "+" in s[1:] else (s, "0*sqrt5")
    return Q(Fr(a), Fr(b.replace("*sqrt5", "")))


def check_B():
    snubs = json.load(open(OUT / "snubs_checks.json"))
    cos2 = {3: Q(Fr(1, 4)), 4: Q(Fr(1, 2)), 5: Q(Fr(3, 8), Fr(1, 8)), 6: Q(Fr(3, 4))}
    Dval = lambda ms: (Fr(1) - sum((cos2[m][0] for m in ms), Fr(0)), -sum((cos2[m][1] for m in ms), Fr(0)))
    D_A3, D_B3, D_H3, D_D4, D_G2 = Dval([3, 3]), Dval([4, 3]), Dval([5, 3]), Dval([3, 3, 3]), Dval([6])
    res = {"D": {"A3": str(D_A3), "B3": str(D_B3), "H3": str(D_H3), "D4": str(D_D4), "G2": str(D_G2)}}
    res["B2_D_equal_quarter"] = all(d == Q(Fr(1, 4)) for d in (D_B3, D_D4, D_G2))
    # exact D of D4 from its Gram matrix, by Fractions
    G = [[Fr(1) if i == j else Fr(0) for j in range(4)] for i in range(4)]
    for l in (1, 2, 3):
        G[0][l] = G[l][0] = Fr(-1, 2)
    detG = Fr(0)
    for perm in itertools.permutations(range(4)):
        sgn = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if perm[i] > perm[j]:
                    sgn = -sgn
        term = Fr(sgn)
        for i in range(4):
            term *= G[i][perm[i]]
        detG += term
    res["D4_gram_det"] = str(detG)
    res["B2_D_equal_quarter"] &= detG == Fr(1, 4)
    # B1: minimal polynomials
    stored = lambda name: [Fr(x) for x in snubs[name]["b"]["theta2_min_poly"]]
    pf = lambda k, D: plane_factor(k, D)
    rational = lambda p: [x[0] for x in p] if all(x[1] == 0 for x in p) else None
    b1 = {}
    b1["icosahedron"] = rational(pf(2, D_A3)) == [Fr(-5), Fr(0), Fr(1)]
    b1["snub cube"] = rational(pf(2, D_B3)) == stored("snub cube")
    quad = pf(2, D_H3)
    quartic = qp_mul(quad, [(a, -b) for a, b in quad])
    b1["snub dodecahedron"] = rational(quartic) == stored("snub dodecahedron")
    b1["snub 24-cell"] = rational(pf(3, D_D4)) == stored("snub 24-cell")
    # icosahedron against stop 20's stored spectrum (floating point)
    import pyarrow.parquet as pq
    rows = {r["name"]: json.loads(r["spectrum"]) for r in pq.read_table(ROOT / "data/globalanalysis/graph_spectra.parquet").to_pylist()}
    lam2 = rows["icosahedron"][1][0]
    b1["icosahedron_vs_stop20_float"] = abs((5 - lam2) ** 2 - 5) < 1e-12
    res["B1"] = b1
    # B2: stored characteristic polynomials of T
    b2 = {}
    for name, k, D in (("snub cube", 2, D_B3), ("snub dodecahedron", 2, D_H3), ("snub 24-cell", 3, D_D4)):
        got = [parse_q5(x) for x in snubs[name]["b"]["char_poly_of_T"]]
        b2[name] = full_charpoly(k, D) == got
    res["B2_charpolys"] = b2
    res["B1_held"] = all(b1.values())
    res["B2_held"] = res["B2_D_equal_quarter"] and all(b2.values())
    return res


# ------------------------------------------------------------------ floating point: groups and graphs
def gram(n, edges):
    G = np.eye(n)
    for i, j, m in edges:
        G[i, j] = G[j, i] = -math.cos(math.pi / m)
    return G


def all_pairs(n, edges):
    m = {(min(i, j), max(i, j)): mm for i, j, mm in edges}
    return [(i, j, m.get((i, j), 2)) for i in range(n) for j in range(i + 1, n)]


def generators(N, pairs):
    d = N.shape[1]
    s = [np.eye(d) - 2 * np.outer(v, v) for v in N]
    gens = []
    for i, j, m in pairs:
        gens.append(s[i] @ s[j])
        if m >= 3:
            gens.append(s[j] @ s[i])
    return gens


def cayley(gens):
    d = gens[0].shape[0]
    key = lambda g: tuple((np.round(g, 7) + 0.0).ravel())
    elems = [np.eye(d)]
    index = {key(elems[0]): 0}
    edges = []
    q = deque([0])
    while q:
        i = q.popleft()
        for r in gens:
            h = elems[i] @ r
            kh = key(h)
            if kh not in index:
                index[kh] = len(elems)
                elems.append(h)
                q.append(index[kh])
            edges.append((i, index[kh]))
    n = len(elems)
    A = np.zeros((n, n))
    for i, j in edges:
        A[i, j] += 1
    return elems, A


def field_residual(elems, A, v, lam):
    F = np.array([g @ v for g in elems])
    return float(np.linalg.norm(A @ F - lam * F) / np.linalg.norm(F))


STARS = {  # name: (center-leaf m's, d, expected group order, k)
    "icosahedron (A3)": ([3, 3], 12),
    "snub cube (B3)": ([4, 3], 24),
    "snub dodecahedron (H3)": ([5, 3], 60),
    "snub 24-cell (D4)": ([3, 3, 3], 96),
}


def closed_theta(k, D):
    th2 = 2 - 4 * D + math.sqrt(9 - 8 * D)
    return (k - 1) * th2 + (k - 2) * ((k - 5) / 2 + 4 * D)


def check_C():
    out = {}
    for name, (ms, order) in STARS.items():
        k = len(ms)
        edges = [(0, l, ms[l - 1]) for l in range(1, k + 1)]
        G = gram(k + 1, edges)
        N = np.linalg.cholesky(G)
        pairs = all_pairs(k + 1, edges)
        gens = generators(N, pairs)
        elems, A = cayley(gens)
        D = float(np.linalg.det(G))
        Avals = [math.cos(math.pi / m) for m in ms]
        lam_k = (k * k - k - 4) / 2
        theta = closed_theta(k, D)
        ev = np.sort(np.linalg.eigvalsh(A))[::-1]
        deg = len(gens)
        theta2 = max(x for x in ev if x < deg - 1e-8)
        mult = int(np.sum(np.abs(ev - theta2) < 1e-8))
        T = sum(gens)
        tv, tvec = np.linalg.eigh(T)
        p_star = tvec[:, np.argmax(tv)]
        Omega = np.linalg.inv(N).T
        B = np.column_stack([N[0], Omega[0]])
        coef, *_ = np.linalg.lstsq(B, p_star, rcond=None)
        plane_res = float(np.linalg.norm(B @ coef - p_star))
        if k == 2:
            vs = [Avals[1] * N[1] - Avals[0] * N[2]]
        else:
            vs = [N[l] - N[l + 1] for l in range(1, k)]
        off_res = [field_residual(elems, A, v, lam_k) for v in vs]
        th_res = field_residual(elems, A, p_star, float(np.max(tv)))
        row = {"vertices": len(elems), "order_ok": len(elems) == order, "degree": deg,
               "symmetric": bool(np.array_equal(A, A.T)), "D": D, "theta2_graph": float(theta2),
               "theta2_closed_form": theta, "theta2_diff": abs(theta2 - theta), "theta2_multiplicity": mult,
               "lambda_k": lam_k, "offplane_field_residuals": off_res, "theta2_field_residual": th_res,
               "theta2_vector_plane_residual": plane_res}
        if k == 3:
            f = N[1] + N[2] + N[3]
            perp = [abs(float(p_star @ (N[i] - N[j]))) for i, j in ((1, 2), (2, 3), (1, 3))]
            Bt = np.column_stack([N[0], f])
            c2, *_ = np.linalg.lstsq(Bt, p_star, rcond=None)
            row["C3_triality_plane_residual"] = float(np.linalg.norm(Bt @ c2 - p_star))
            row["C3_orthogonal_to_leaf_differences"] = max(perp)
        pts = np.array([g @ vs[0] for g in elems])
        uniq = np.unique(np.round(pts, 7) + 0.0, axis=0)
        dists = sorted({round(float(np.linalg.norm(a - b)), 6) for a, b in itertools.combinations(uniq, 2)})
        row["minus_one_drawing"] = {"distinct_points": len(uniq), "distinct_distances": dists[:8],
                                    "norms": sorted({round(float(np.linalg.norm(p)), 6) for p in uniq})}
        if k == 2 and ms == [3, 3]:
            dcount = {}
            for a, b in itertools.combinations(uniq, 2):
                dd = round(float(np.linalg.norm(a - b)), 6)
                dcount[dd] = dcount.get(dd, 0) + 1
            vals = sorted(dcount)
            octa = (len(uniq) == 6 and len(vals) == 2 and dcount[vals[0]] == 12 and dcount[vals[1]] == 3
                    and abs(vals[1] / vals[0] - math.sqrt(2)) < 1e-6)
            row["C4_octahedron"] = octa
            row["C4_each_point_twice"] = len(elems) == 2 * len(uniq)
        out[name] = row
        log("C", name, {kk: row[kk] for kk in ("vertices", "theta2_graph", "theta2_closed_form", "theta2_multiplicity")},
            "off", [f"{x:.1e}" for x in off_res], "theta", f"{th_res:.1e}")
    d_expect = {"icosahedron (A3)": 3, "snub cube (B3)": 3, "snub dodecahedron (H3)": 3, "snub 24-cell (D4)": 4}
    c1 = all(r["order_ok"] and r["symmetric"] and r["theta2_diff"] < 1e-9 and r["theta2_multiplicity"] == d_expect[n]
             for n, r in out.items())
    c2 = all(max(r["offplane_field_residuals"]) < 1e-9 and r["theta2_field_residual"] < 1e-9 and
             r["theta2_vector_plane_residual"] < 1e-9 for r in out.values())
    d4 = out["snub 24-cell (D4)"]
    c3 = d4["C3_triality_plane_residual"] < 1e-9 and d4["C3_orthogonal_to_leaf_differences"] < 1e-9
    ico = out["icosahedron (A3)"]
    c4 = ico["C4_octahedron"] and ico["C4_each_point_twice"]
    return out, {"C1": c1, "C2": c2, "C3": c3, "C4": c4}


def check_D1():
    rows, ok = {}, True
    for n in range(3, 13):
        edges = [(0, 1, n)]
        G = gram(3, edges)
        N = np.linalg.cholesky(G)
        gens = generators(N, all_pairs(3, edges))
        T = sum(gens)
        ev = np.sort(np.linalg.eigvalsh(T))
        pred = np.sort([0.0, 2 * math.cos(2 * math.pi / n) + 2 * math.cos(math.pi / n),
                        2 * math.cos(2 * math.pi / n) - 2 * math.cos(math.pi / n)])
        has_m1 = bool(np.any(np.abs(ev + 1) < 1e-9))
        row = {"T_eigenvalues": [float(x) for x in ev], "matches_formula": bool(np.max(np.abs(ev - pred)) < 1e-9),
               "has_minus_one": has_m1}
        if has_m1:
            elems, A = cayley(gens)
            tv, tvec = np.linalg.eigh(T)
            v = tvec[:, np.argmin(np.abs(tv + 1))]
            row["graph_vertices"] = len(elems)
            row["minus_one_field_residual"] = field_residual(elems, A, v, -1.0)
        rows[n] = row
        ok &= row["matches_formula"] and (has_m1 == (n == 5))
    if 5 in rows:
        ok &= rows[5].get("minus_one_field_residual", 1) < 1e-9
    return rows, bool(ok)


def top_T(n, edges):
    G = gram(n, edges)
    N = np.linalg.cholesky(G)
    T = sum(generators(N, all_pairs(n, edges)))
    return float(np.max(np.linalg.eigvalsh(T))), float(np.linalg.det(G)), sorted(float(x) for x in np.linalg.eigvalsh(T))


def near_fraction(x, qmax=12, tol=1e-9):
    return any(abs(x * q - round(x * q)) < tol * q for q in range(1, qmax + 1))


def check_D2():
    diagrams = {
        "A5": (5, [(0, 1, 3), (1, 2, 3), (2, 3, 3), (3, 4, 3)], Fr(3, 16)),
        "B3": (3, [(0, 1, 3), (1, 2, 4)], Fr(1, 4)),
        "D4": (4, [(0, 1, 3), (0, 2, 3), (0, 3, 3)], Fr(1, 4)),
        "E6": (6, [(0, 2, 3), (2, 3, 3), (3, 4, 3), (4, 5, 3), (1, 3, 3)], Fr(3, 64)),
        "F4": (4, [(0, 1, 3), (1, 2, 4), (2, 3, 3)], Fr(1, 16)),
    }
    top, rows = {}, {}
    for name, (n, edges, Dexp) in diagrams.items():
        th, D, ev = top_T(n, edges)
        top[name] = th
        rows[name] = {"top_eigenvalue_T": th, "D": D, "D_expected": str(Dexp), "D_ok": abs(D - float(Dexp)) < 1e-12,
                      "T_eigenvalues": ev}
    ratios = {"D4/B3": top["D4"] / top["B3"], "A5/B3": top["A5"] / top["B3"], "E6/F4": top["E6"] / top["F4"]}
    ok = (abs(ratios["D4/B3"] - 2) < 1e-12 and not near_fraction(ratios["A5/B3"]) and not near_fraction(ratios["E6/F4"])
          and all(r["D_ok"] for r in rows.values()))
    return {"diagrams": rows, "ratios": ratios}, bool(ok)


def tits_T(C, pairs):
    n = C.shape[0]
    S = []
    for i in range(n):
        M = np.eye(n)
        M[i, :] -= 2 * C[i, :]
        S.append(M)
    T = np.zeros((n, n))
    for i, j, m in pairs:
        T += S[i] @ S[j]
        if m >= 3:
            T += S[j] @ S[i]
    return T


def plane_eigs(cos_list):
    k = len(cos_list)
    C = np.eye(k + 1)
    for l, a in enumerate(cos_list, 1):
        C[0, l] = C[l, 0] = -a
    pairs = [(0, l, 3) for l in range(1, k + 1)] + [(i, j, 2) for i in range(1, k + 1) for j in range(i + 1, k + 1)]
    ev = np.linalg.eigvals(tits_T(C, pairs))
    lam = (k * k - k - 4) / 2
    order = np.argsort(np.abs(ev - lam))
    removed, kept = ev[order[: k - 1]], ev[order[k - 1:]]
    return np.sort(kept.real), float(np.max(np.abs(removed - lam))) if k > 1 else 0.0, float(np.max(np.abs(ev.imag)))


def check_D3():
    rng = np.random.default_rng(20261214)
    rows, ok = [], True
    while len(rows) < 20:
        a3 = rng.uniform(0.1, 0.9, 3)
        S = float(np.sum(a3 ** 2))
        if S / 2 >= 0.95:
            continue
        a2 = [math.sqrt(S / 2)] * 2
        D = 1 - S
        p3, rem3, im3 = plane_eigs(list(a3))
        p2, rem2, im2 = plane_eigs(a2)
        diff = p3 - 2 * p2
        row = {"cosines_k3": [float(x) for x in a3], "D": D, "shift_measured": [float(x) for x in diff],
               "shift_predicted": 4 * D - 1, "max_error": float(np.max(np.abs(diff - (4 * D - 1)))),
               "lambda_k_removed_error": max(rem3, rem2), "max_imag": max(im3, im2)}
        rows.append(row)
        ok &= row["max_error"] < 1e-9 and row["lambda_k_removed_error"] < 1e-9 and row["max_imag"] < 1e-9
        if abs(D - 0.25) > 0.01:
            ok &= abs(float(diff[-1])) > 1e-3
    return rows, bool(ok)


def read_paths():
    out = {}
    for name, (n, edges) in {"A4": (4, [(0, 1, 3), (1, 2, 3), (2, 3, 3)]), "B4": (4, [(0, 1, 3), (1, 2, 3), (2, 3, 4)]),
                             "F4": (4, [(0, 1, 3), (1, 2, 4), (2, 3, 3)]), "H4": (4, [(0, 1, 5), (1, 2, 3), (2, 3, 3)])}.items():
        _, D, ev = top_T(n, edges)
        out[name] = {"D": D, "T_eigenvalues": [round(x, 9) for x in ev]}
    return out


def main():
    res = {}
    a = {}
    for k in range(1, 6):
        a[k] = check_A1(k)
        log("A1 k =", k, a[k])
    res["A1"] = a
    res["A1_held"] = all(all(v for kk, v in r.items() if kk not in ("lambda_k",) and not kk.startswith("A2"))
                         for r in a.values())
    res["A2_held"] = a[2]["A2_minus_one_eigenvector"] and a[2]["A2_charpoly"]
    res["B"] = check_B()
    log("B", res["B"])
    res["C"], cflags = check_C()
    res.update(cflags)
    res["D1"], res["D1_held"] = check_D1()
    log("D1", {n: (r["has_minus_one"], r["matches_formula"]) for n, r in res["D1"].items()}, res["D1_held"])
    res["D2"], res["D2_held"] = check_D2()
    log("D2", res["D2"]["ratios"], res["D2_held"])
    res["D3"], res["D3_held"] = check_D3()
    log("D3 worst error", max(r["max_error"] for r in res["D3"]), res["D3_held"])
    res["read_paths"] = read_paths()
    res["seconds"] = round(time.time() - T0, 1)
    verdicts = {"A1": res["A1_held"], "A2": res["A2_held"], "B1": res["B"]["B1_held"], "B2": res["B"]["B2_held"],
                "C1": res["C1"], "C2": res["C2"], "C3": res["C3"], "C4": res["C4"], "D1": res["D1_held"],
                "D2": res["D2_held"], "D3": res["D3_held"]}
    res["verdicts"] = verdicts
    json.dump(res, open(OUT / "leads_checks.json", "w"), indent=1, default=str)
    for kk, v in verdicts.items():
        print(kk, "HELD" if v else "FAILED")


if __name__ == "__main__":
    main()
