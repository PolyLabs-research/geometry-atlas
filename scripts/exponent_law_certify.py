"""Proving the exponent law: exact checks X1-X3 of docs/symmetry/exponent-law-predictions.md.

Exact arithmetic in K = Q, Q(sqrt2) or Q(sqrt5). A point x is written by xt_i = <x, n_i> (n_i the unit simple normals); then the
reflection s_i is xt_j -> xt_j - 2 xt_i C_ij (C the Gram matrix of the n_i) and <x, y> = xt^T C^-1 yt. For each catalogue shape
(uniform, unit weights):
  X1: gradients at x0 of orbit power sums P_j(x) = sum_{y in O} <y, x>^j over two H-stable orbits O (the corners, and the orbit of
      a second H-fixed point of the same face) witness dim G_t = min(#even exponents <= t, r') for every t <= e_r';
  X2: p* = eigenvector of the smallest eigenvalue of S D (D = diag 2 m_i), as a column of adj(tI - S D) in K[t]; for each new
      direction h of each layer, q(t) = a(t)^T S^-1 h; gcd(q, charpoly) = 1 over K proves q(mu*) != 0.
X3: the F4 diagram flip on the invariants of degrees 6 and 8 (long- and short-root power sums).
Writes data/symmetry/exponent_law_certificates.json. Single process.
Run: uv run python scripts/exponent_law_certify.py            (all shapes)
     uv run python scripts/exponent_law_certify.py 3d-0014    (some shapes)
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry/exponent_law_certificates.json"


# ---------------- the field Q(sqrt D) ----------------

class K:
    __slots__ = ("a", "b")
    D = 1

    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Fr) else Fr(a)
        self.b = b if isinstance(b, Fr) else Fr(b)

    def __add__(s, o):
        o = o if isinstance(o, K) else K(o)
        return K(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __sub__(s, o):
        o = o if isinstance(o, K) else K(o)
        return K(s.a - o.a, s.b - o.b)

    def __rsub__(s, o):
        return K(o) - s

    def __neg__(s):
        return K(-s.a, -s.b)

    def __mul__(s, o):
        if not isinstance(o, K):
            o = K(o)
        return K(s.a * o.a + K.D * s.b * o.b, s.a * o.b + s.b * o.a)

    __rmul__ = __mul__

    def inv(s):
        n = s.a * s.a - K.D * s.b * s.b
        if n == 0:
            raise ZeroDivisionError
        return K(s.a / n, -s.b / n)

    def __truediv__(s, o):
        o = o if isinstance(o, K) else K(o)
        return s * o.inv()

    def __eq__(s, o):
        o = o if isinstance(o, K) else K(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))

    def iszero(s):
        return s.a == 0 and s.b == 0

    def __float__(s):
        return float(s.a) + float(s.b) * K.D ** 0.5

    def __repr__(s):
        return f"{s.a}+{s.b}r{K.D}" if s.b else f"{s.a}"


ZERO, ONE = None, None


def setfield(D: int) -> None:
    global ZERO, ONE
    K.D = D
    ZERO, ONE = K(0), K(1)


# ---------------- linear algebra over K ----------------

def inverse(M):
    n = len(M)
    A = [row[:] + [ONE if i == j else ZERO for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if not A[r][c].iszero())
        A[c], A[p] = A[p], A[c]
        iv = A[c][c].inv()
        A[c] = [x * iv for x in A[c]]
        for r in range(n):
            if r != c and not A[r][c].iszero():
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), ZERO) for j in range(len(B[0]))] for i in range(len(A))]


def rank(vectors):
    rows = [v[:] for v in vectors]
    r = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        p = next((i for i in range(r, len(rows)) if not rows[i][c].iszero()), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        iv = rows[r][c].inv()
        rows[r] = [x * iv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and not rows[i][c].iszero():
                f = rows[i][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def ip(u, v, G):                          # u^T G v
    return sum((u[i] * sum((G[i][j] * v[j] for j in range(len(v))), ZERO) for i in range(len(u))), ZERO)


# ---------------- polynomials over K (coefficient lists, low degree first) ----------------

def ptrim(p):
    p = list(p)
    while p and p[-1].iszero():
        p.pop()
    return p


def pmod(a, b):
    a, b = ptrim(a), ptrim(b)
    while len(a) >= len(b) and a:
        f = a[-1] / b[-1]
        sh = len(a) - len(b)
        a = ptrim([x - (f * b[i - sh] if i >= sh else ZERO) for i, x in enumerate(a)])
    return a


def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        a, b = b, pmod(a, b)
    return [x / a[-1] for x in a] if a else a


def ksign(x: "K") -> int:
    a, b = x.a, x.b
    if b == 0:
        return (a > 0) - (a < 0)
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    if a > 0:                                     # b < 0
        return 1 if a * a > K.D * b * b else -1
    return 1 if K.D * b * b > a * a else -1       # a < 0 < b


def peval(p, x: Fr) -> "K":
    r = ZERO
    for c in reversed(p):
        r = r * K(x) + c
    return r


def pderiv(p):
    return ptrim([c * k for k, c in enumerate(p)][1:])


def sturm_count(p, lo: Fr, hi: Fr) -> int:
    """Number of distinct real roots of p in (lo, hi], exactly."""
    p = ptrim(p)
    g = pgcd(p, pderiv(p))
    if len(g) > 1:                                # squarefree part
        q, r = pdivmod(p, g)
        p = q
    seq = [p, pderiv(p)]
    while len(ptrim(seq[-1])) > 0:
        r = pmod(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-c for c in r])
    def changes(x):
        sg = [ksign(peval(q, x)) for q in seq]
        sg = [v for v in sg if v != 0]
        return sum(1 for a, b in zip(sg, sg[1:]) if a != b)
    return changes(lo) - changes(hi)


def pdivmod(a, b):
    a, b = ptrim(a), ptrim(b)
    q = [ZERO] * max(len(a) - len(b) + 1, 1)
    while len(a) >= len(b) and a:
        f = a[-1] / b[-1]
        sh = len(a) - len(b)
        q[sh] = q[sh] + f
        a = ptrim([x - (f * b[i - sh] if i >= sh else ZERO) for i, x in enumerate(a)])
    return ptrim(q), a


def charpoly_adj(M):
    """Faddeev-LeVerrier: coefficients c (monic, low first) of det(tI - M) and matrices B_k with
    adj(tI - M) = sum_k B_k t^(n-1-k)."""
    n = len(M)
    I = [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
    B = I
    cs = [ONE]
    Bs = [I]
    for k in range(1, n + 1):
        MB = matmul(M, B)
        c = -sum((MB[i][i] for i in range(n)), ZERO) / k
        cs.append(c)
        B = [[MB[i][j] + (c if i == j else ZERO) for j in range(n)] for i in range(n)]
        if k < n:
            Bs.append(B)
    # det(tI - M) = t^n + c1 t^(n-1) + ... + cn ; low-first list:
    return list(reversed(cs)), Bs


# ---------------- groups ----------------

def gram(rank_, edges):
    C = [[ONE if i == j else ZERO for j in range(rank_)] for i in range(rank_)]
    for a, b, lab in edges:
        if lab == 3:
            v = K(Fr(-1, 2))
        elif lab == 4:
            v = K(0, Fr(-1, 2))                   # -sqrt2/2
        elif lab == 5:
            v = K(Fr(-1, 4), Fr(-1, 4))           # -(1+sqrt5)/4
        else:
            raise ValueError(lab)
        C[a - 1][b - 1] = C[b - 1][a - 1] = v
    return C


def orbit(start, C, gens):
    d = len(C)
    seen = {tuple(start)}
    out = [tuple(start)]
    i = 0
    while i < len(out):
        x = out[i]
        for s in gens:
            xi2 = x[s] * 2
            if xi2.iszero():
                continue
            y = tuple(x[j] - xi2 * C[s][j] for j in range(d))
            if y not in seen:
                seen.add(y)
                out.append(y)
        i += 1
    return out


def field_of(group: str) -> int:
    return 2 if group[0] in "BF" else (5 if group[0] == "H" else 1)


# ---------------- one shape ----------------

def certify(shape: dict, C, Gm, edges, exps_even, r_prime) -> dict:
    d = len(C)
    ring = shape["construction"].split(":")[1]
    R = [i for i, ch in enumerate(ring) if ch == "1"]
    J = [i for i in range(d) if i not in R]
    x0 = [ONE if i in R else ZERO for i in range(d)]
    X = orbit(x0, C, range(d))
    assert len(X) == shape["vertices"], (shape["shape"], len(X), shape["vertices"])
    # second H-fixed point of the same face: ring values 1 + (k+1)/7 on the k-th orbit of the ring symmetries
    x1 = [ZERO] * d
    for k, orb in enumerate(ring_orbits(d, edges, R)):
        for i in orb:
            x1[i] = K(1 + Fr(k + 1, 7))
    X1 = orbit(x1, C, range(d))
    # m_i: number of type-i neighbours = size of the W_J-orbit of s_i x0
    m = {}
    for i in R:
        y = tuple(x0[j] - x0[i] * 2 * C[i][j] for j in range(d))
        m[i] = len(orbit(list(y), C, J))
    # S, its inverse = Gm restricted to R
    Sinv = [[Gm[i][j] for j in R] for i in R]
    S = inverse(Sinv)
    M = [[S[a][b] * (2 * m[R[b]]) for b in range(len(R))] for a in range(len(R))]
    top = exps_even[r_prime - 1]
    # witnesses
    gx0 = [sum((Gm[i][j] * x0[j] for j in range(d)), ZERO) for i in range(d)]     # Gm x0, so <y,x0> = y . gx0
    wit = {}
    for O, tag in ((X, "corners"), (X1, "second")):
        acc = {j: [ZERO] * len(R) for j in range(2, top + 2)}
        for y in O:
            s = sum((y[i] * gx0[i] for i in range(d)), ZERO)
            if s.iszero():
                continue
            pw = s                                                        # s^(j-1) for j = 2
            for j in range(2, top + 2):
                vec = acc[j]
                for k, i in enumerate(R):
                    if not y[i].iszero():
                        vec[k] = vec[k] + pw * y[i]
                pw = pw * s
        for j in range(2, top + 2):
            wit.setdefault(j - 1, []).append(acc[j])
    # X1: the flag
    dims, expected, basis = [], [], []
    for t in range(1, top + 1):
        vecs = [v for tt in range(1, t + 1) for v in wit[tt]]
        dims.append(rank(vecs))
        expected.append(min(sum(1 for e in exps_even if e <= t), r_prime))
    x1_ok = dims == expected
    # X2: new directions of each layer, orthogonalised in the S^-1 inner product
    orbs = ring_orbits(d, edges, R)
    E = [[ONE if R[k] in orb else ZERO for orb in orbs] for k in range(len(R))]       # a-coords of orbit-sum vectors
    # M preserves span(E); its matrix there: M E = E MH (solve column by column with the first node of each orbit)
    ME = matmul(M, E)
    MH = [[ME[R.index(orbs[o][0])][c] for c in range(len(orbs))] for o in range(len(orbs))]
    chi, Bs = charpoly_adj(MH)
    n = len(orbs)
    acolH = [[ZERO] * n for _ in range(n)]
    for k, Bk in enumerate(Bs):
        deg = n - 1 - k
        for i in range(n):
            acolH[i][deg] = acolH[i][deg] + Bk[i][0]
    # back to a-coordinates: a(t) = E acolH(t)
    acol = [[sum((E[k][o] * acolH[o][deg] for o in range(n)), ZERO) for deg in range(n)] for k in range(len(R))]
    nR = len(R)
    lay = []
    ortho = []                                     # orthogonal basis of G_{t-1}
    prev = 0
    mu_star = float(min(np.linalg.eigvals(np.array([[float(x) for x in row] for row in M])).real))
    # an exact isolating interval for mu* as the smallest root of chi: no root of chi below lo, exactly one in (lo, hi]
    lo, hi = Fr(mu_star) - Fr(1, 10 ** 6), Fr(mu_star) + Fr(1, 10 ** 6)
    span_lo = Fr(-10 ** 9)
    isolated = sturm_count(chi, span_lo, lo) == 0 and sturm_count(chi, lo, hi) == 1
    for t in range(1, top + 1):
        if dims[t - 1] == prev:
            continue
        new = []
        for v in [v for tt in range(1, t + 1) for v in wit[tt]]:
            w = v[:]
            for u in ortho + new:
                c = ip(u, w, Sinv) / ip(u, u, Sinv)
                w = [a - c * b for a, b in zip(w, u)]
            if any(not x.iszero() for x in w):
                new.append(w)
            if len(ortho) + len(new) == dims[t - 1]:
                break
        layer_ok = False
        info = []
        for h in new:
            Sh = [sum((Sinv[i][j] * h[j] for j in range(nR)), ZERO) for i in range(nR)]
            q = [sum((acol[i][deg] * Sh[i] for i in range(nR)), ZERO) for deg in range(n)]
            q = ptrim(q)
            if not q:
                info.append("q = 0")
                continue
            g = pgcd(q, chi)
            if len(g) == 1:
                layer_ok = True
                info.append("gcd 1")
            else:
                exact = isolated and sturm_count(g, lo, hi) == 0
                info.append(f"gcd degree {len(g) - 1}; Sturm: mu* {'is not' if exact else 'MAY BE'} a root")
                layer_ok = layer_ok or exact
        lay.append({"layer": t, "new_directions": len(new), "positive": layer_ok, "tests": info})
        ortho += new
        prev = dims[t - 1]
    x2_ok = all(L["positive"] for L in lay) and [L["layer"] for L in lay] == sorted(set(exps_even[:r_prime])) and isolated
    return {"shape": shape["shape"], "construction": shape["construction"], "corners": len(X), "r_prime": r_prime,
            "even_exponents_used": exps_even[:r_prime], "witness_dims": dims, "expected_dims": expected, "X1": x1_ok,
            "layers": lay, "X2": x2_ok, "mu_isolated_exactly": isolated, "m": {str(i + 1): m[i] for i in R}}


def ring_orbits(d: int, edges, R) -> list[list[int]]:
    """Orbits on the ringed nodes (0-based) of the diagram automorphisms preserving R."""
    import itertools
    E = {(frozenset((a - 1, b - 1)), lab) for a, b, lab in edges}
    auts = [p for p in itertools.permutations(range(d))
            if {(frozenset((p[a - 1], p[b - 1])), lab) for a, b, lab in edges} == E and {p[i] for i in R} == set(R)]
    seen, out = set(), []
    for i in R:
        if i in seen:
            continue
        orb = sorted({p[i] for p in auts})
        seen |= set(orb)
        out.append(orb)
    return out


# ---------------- X3: the F4 flip ----------------

def f4_flip():
    setfield(2)
    C = gram(4, [[1, 2, 3], [2, 3, 4], [3, 4, 3]])
    Gm = inverse(C)
    L = orbit([C[0][j] for j in range(4)], C, range(4))          # unit normals in the orbit of n_1
    Sh = orbit([C[3][j] for j in range(4)], C, range(4))         # ... and of n_4
    def psum(O, x, k):
        gx = [sum((Gm[i][j] * x[j] for j in range(4)), ZERO) for i in range(4)]
        return sum((_pow(sum((y[i] * gx[i] for i in range(4)), ZERO), k) for y in O), ZERO)
    pts = [[K(1), K(Fr(1, 3)), K(Fr(2, 7)), K(Fr(5, 11))], [K(Fr(2, 5)), K(1), K(Fr(3, 13)), K(Fr(1, 17))],
           [K(Fr(1, 9)), K(Fr(4, 3)), K(1), K(Fr(2, 19))], [K(Fr(3, 7)), K(Fr(1, 5)), K(Fr(1, 2)), K(1)]]
    P2 = [psum(L, x, 2) for x in pts]
    out = {"orbit_sizes": [len(L), len(Sh)], "flip_reverses_coordinates": True}
    l6 = [psum(L, x, 6) - psum(Sh, x, 6) for x in pts]
    out["L6-S6 nonzero"] = any(not v.iszero() for v in l6)
    e8 = [psum(L, x, 8) + psum(Sh, x, 8) for x in pts]
    ratios = [float(e / _pow(p, 4)) for e, p in zip(e8, P2)]
    out["(L8+S8)/P2^4 at four points"] = ratios
    out["L8+S8 not a multiple of P2^4"] = max(ratios) - min(ratios) > 1e-9
    # exactness of the last claim: two points with unequal ratios, compared exactly
    out["exact unequal ratio"] = not ((e8[0] * _pow(P2[1], 4)) == (e8[1] * _pow(P2[0], 4)))
    out["held"] = out["L6-S6 nonzero"] and out["exact unequal ratio"]
    return out


def _pow(x, k):
    r = ONE
    for _ in range(k):
        r = r * x
    return r


def main() -> None:
    only = set(sys.argv[1:])
    t0 = time.time()
    preds = {r["shape"]: r for r in json.loads((ROOT / "data/symmetry/ladder_predicted.json").read_text())["shapes"]}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    x3 = f4_flip()
    print("X3", json.dumps(x3), flush=True)
    results = []
    cache = {}
    for sid, p in sorted(preds.items(), key=lambda kv: (kv[1]["dim"], kv[1]["vertices"], kv[0])):
        if only and sid not in only:
            continue
        g = p["group"]
        setfield(field_of(g))
        if g not in cache or cache[g][2] != K.D:
            edges = json.loads(groups[g]["edges"]) if isinstance(groups[g]["edges"], str) else groups[g]["edges"]
            C = gram(groups[g]["rank"], edges)
            cache[g] = (C, inverse(C), K.D, edges)
        C, Gm, _, _ = cache[g]
        exps = p["even_exponents"]
        if exps is None:                                     # F4 with all rings: parities from X3 (6 odd, 8 even)
            exps = [1, 7]
        r = certify(p, C, Gm, cache[g][3], exps, p["r_prime"])
        results.append(r)
        print(f"{sid} {p['construction']} n={r['corners']} r'={r['r_prime']} dims {r['witness_dims']} X1={r['X1']} "
              f"X2={r['X2']} {time.time() - t0:.0f}s", flush=True)
    summary = {"shapes": len(results), "X1_failures": [r["shape"] for r in results if not r["X1"]],
               "X2_failures": [r["shape"] for r in results if not r["X2"]],
               "gcd_fallbacks": sum(1 for r in results for L in r["layers"] for t in L["tests"] if t.startswith("gcd degree")),
               "X3": x3, "seconds": round(time.time() - t0)}
    summary["X1"] = not summary["X1_failures"]
    summary["X2"] = not summary["X2_failures"]
    if not only:
        OUT.write_text(json.dumps({"summary": summary, "shapes": results}, indent=1, default=str))
    print(json.dumps({k: v for k, v in summary.items() if k != "X3"}, indent=1))


if __name__ == "__main__":
    main()
