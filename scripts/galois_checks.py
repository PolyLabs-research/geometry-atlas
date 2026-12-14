"""Checks G1-G6 of docs/symmetry/galois-predictions.md: what the Galois conjugates of theta_2 draw.

For each graph (Cayley graph of W+ with the note's neighbour maps), each root of theta_2's minimal polynomial is an eigenvalue;
an orthonormal basis of its eigenspace draws the graph. Convexity is tested by linear programming, windings of faces and vertex
figures in the plane of the polygon, and the Galois action on edge-length ratios by interpolating over the conjugates.
Writes data/symmetry/galois_checks.json and data/symmetry/galois_drawings.json (coordinates for the page).

    OMP_NUM_THREADS=1 uv run python scripts/galois_checks.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import deque
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
sys.path.insert(0, str(ROOT / "scripts"))
from leads_checks import gram  # noqa: E402

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def load_minpolys():
    sn = json.load(open(OUT / "snubs_checks.json"))
    co = json.load(open(OUT / "certificate_orbits.json"))
    mp = {"icosahedron": [-5, 0, 1]}  # theta_2 = sqrt5 (stop 20's stored lambda_2 = 5 - sqrt5; leads check B1)
    for k in ("snub cube", "snub dodecahedron", "snub 24-cell"):
        mp[k] = [int(x) for x in sn[k]["b"]["theta2_min_poly"]]
    for k in ("A4", "B4", "F4"):
        mp[k + "+"] = [int(x) for x in co[k]["D3"]["theta2_min_poly"]]
    return mp


GRAPHS = {  # name: (number of nodes, diagram edges (i, j, m), d, expected order)
    "icosahedron": (3, [(0, 1, 3), (0, 2, 3)], 3, 12),
    "snub cube": (3, [(0, 1, 4), (0, 2, 3)], 3, 24),
    "snub dodecahedron": (3, [(0, 1, 5), (0, 2, 3)], 3, 60),
    "snub 24-cell": (4, [(0, 1, 3), (0, 2, 3), (0, 3, 3)], 4, 96),
    "A4+": (4, [(0, 1, 3), (1, 2, 3), (2, 3, 3)], 4, 60),
    "B4+": (4, [(0, 1, 3), (1, 2, 3), (2, 3, 4)], 4, 192),
    "F4+": (4, [(0, 1, 3), (1, 2, 4), (2, 3, 3)], 4, 576),
}


def labelled_cayley(n, dedges):
    G = gram(n, dedges)
    N = np.linalg.cholesky(G)
    s = [np.eye(n) - 2 * np.outer(v, v) for v in N]
    m = {(min(i, j), max(i, j)): mm for i, j, mm in dedges}
    gens, types = [], []
    for i in range(n):
        for j in range(i + 1, n):
            mm = m.get((i, j), 2)
            gens.append(s[i] @ s[j])
            types.append((i, j))
            if mm >= 3:
                gens.append(s[j] @ s[i])
                types.append((i, j))
    key = lambda g: tuple((np.round(g, 7) + 0.0).ravel())
    elems = [np.eye(n)]
    index = {key(elems[0]): 0}
    edges = {}
    q = deque([0])
    while q:
        a = q.popleft()
        for g, t in zip(gens, types):
            h = elems[a] @ g
            kh = key(h)
            if kh not in index:
                index[kh] = len(elems)
                elems.append(h)
                q.append(index[kh])
            b = index[kh]
            edges[(min(a, b), max(a, b))] = t
    nv = len(elems)
    A = np.zeros((nv, nv))
    for (a, b) in edges:
        A[a, b] = A[b, a] = 1
    return elems, A, edges


def extreme(X, i):
    others = [j for j in range(len(X)) if j != i]
    Aeq = np.vstack([X[others].T, np.ones(len(others))])
    beq = np.concatenate([X[i], [1.0]])
    r = linprog(np.zeros(len(others)), A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(others), method="highs")
    return r.status != 0  # infeasible: not a convex combination of the others


def hull_edge(X, u, v):
    n = len(X)
    c = np.ones(n)
    c[u] = c[v] = 0
    Aeq = np.vstack([X.T, np.ones(n)])
    beq = np.concatenate([(X[u] + X[v]) / 2, [1.0]])
    r = linprog(-c, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * n, method="highs")
    return r.status == 0 and -r.fun < 1e-9


def convexity(X, edges, full):
    """Counts of extreme vertices and of graph edges that are hull edges; full or at vertex 0 only (symmetry)."""
    verts = range(len(X)) if full else [0]
    ext = sum(extreme(X, i) for i in verts)
    E = list(edges) if full else [e for e in edges if 0 in e]
    he = sum(hull_edge(X, u, v) for u, v in E)
    return {"checked_vertices": len(verts), "extreme": int(ext), "checked_edges": len(E), "hull_edges": int(he),
            "convex": ext == len(verts) and he == len(E)}


def faces_from_hull(X):
    hull = ConvexHull(X)
    groups = {}
    for simp, eq in zip(hull.simplices, hull.equations):
        k = tuple(np.round(eq, 6))
        groups.setdefault(k, set()).update(int(x) for x in simp)
    faces = []
    for k, vs in groups.items():
        vs = sorted(vs)
        P = X[vs]
        c = P.mean(0)
        nrm = np.array(k[:3])
        e1 = P[0] - c
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(nrm, e1)
        ang = [math.atan2((p - c) @ e2, (p - c) @ e1) for p in P]
        faces.append([vs[i] for i in np.argsort(ang)])
    return faces


def winding(P, axis=None):
    """Winding number of the closed polygon P (rows) around its centroid's axis; signed relative to `axis` if given."""
    c = P.mean(0)
    Q = P - c
    if axis is None:
        _, _, vt = np.linalg.svd(Q)
        nrm = vt[-1]
    else:
        nrm = axis / np.linalg.norm(axis)
    e1 = Q[0] - (Q[0] @ nrm) * nrm
    if np.linalg.norm(e1) < 1e-12:
        e1 = Q[1] - (Q[1] @ nrm) * nrm
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(nrm, e1)
    ang = [math.atan2(q @ e2, q @ e1) for q in Q]
    tot = 0.0
    for a, b in zip(ang, ang[1:] + ang[:1]):
        d = b - a
        while d <= -math.pi:
            d += 2 * math.pi
        while d > math.pi:
            d -= 2 * math.pi
        tot += d
    return tot / (2 * math.pi)


def vertex_cycles(X, A):
    """For each vertex, its neighbours in cyclic order around it in drawing X (the convex theta_2 drawing)."""
    cyc = []
    for i in range(len(X)):
        nb = list(np.nonzero(A[i])[0])
        ax = X[i] / np.linalg.norm(X[i])
        e1 = X[nb[0]] - (X[nb[0]] @ ax) * ax
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(ax, e1)
        ang = [math.atan2(X[j] @ e2, X[j] @ e1) for j in nb]
        cyc.append([nb[k] for k in np.argsort(ang)])
    return cyc


def vf_winding(Y, i, cyc):
    """Winding of vertex i's neighbours (in the given cyclic order) around the axis through 0 and Y[i]."""
    ax = Y[i] / np.linalg.norm(Y[i])
    P = np.array([Y[j] - (Y[j] @ ax) * ax for j in cyc])
    e1 = P[0] / np.linalg.norm(P[0])
    e2 = np.cross(ax, e1)
    ang = [math.atan2(p @ e2, p @ e1) for p in P]
    tot = 0.0
    for a, b in zip(ang, ang[1:] + ang[:1]):
        d = b - a
        while d <= -math.pi:
            d += 2 * math.pi
        while d > math.pi:
            d -= 2 * math.pi
        tot += d
    return tot / (2 * math.pi)


def type_lengths(X, edges):
    out = {}
    for (u, v), t in edges.items():
        out.setdefault(t, []).append(float(np.sum((X[u] - X[v]) ** 2)))
    return {t: (float(np.mean(v)), float(np.max(v) - np.min(v)) / max(float(np.mean(v)), 1e-300)) for t, v in out.items()}


# ------------------------------------------------------------------ exact arithmetic in Q(theta) = Q[t]/(minimal polynomial)
class NF:
    def __init__(self, minpoly):
        self.m = [Fraction(c) for c in minpoly]
        self.n = len(minpoly) - 1
        assert self.m[-1] == 1

    def c(self, q):
        return [Fraction(q)] + [Fraction(0)] * (self.n - 1)

    def gen(self):
        return [Fraction(0), Fraction(1)] + [Fraction(0)] * (self.n - 2)

    def add(self, a, b):
        return [x + y for x, y in zip(a, b)]

    def sub(self, a, b):
        return [x - y for x, y in zip(a, b)]

    def mul(self, a, b):
        n = self.n
        pr = [Fraction(0)] * (2 * n - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        pr[i + j] += x * y
        for k in range(2 * n - 2, n - 1, -1):
            cf = pr[k]
            if cf:
                pr[k] = Fraction(0)
                for j in range(n):
                    pr[k - n + j] -= cf * self.m[j]
        return pr[:n]

    def inv(self, a):
        n = self.n
        cols = []
        tj = self.c(1)
        for _ in range(n):
            cols.append(self.mul(a, tj))
            tj = self.mul(tj, self.gen())
        M = [[cols[j][i] for j in range(n)] + [Fraction(1 if i == 0 else 0)] for i in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if M[r][col] != 0)
            M[col], M[piv] = M[piv], M[col]
            pv = M[col][col]
            M[col] = [x / pv for x in M[col]]
            for r in range(n):
                if r != col and M[r][col] != 0:
                    f = M[r][col]
                    M[r] = [x - f * y for x, y in zip(M[r], M[col])]
        return [M[i][n] for i in range(n)]

    def is_zero(self, a):
        return all(x == 0 for x in a)

    def ev(self, a, x):
        return sum(float(cf) * x ** i for i, cf in enumerate(a))


def exact_form(name, K):
    """Bilinear form B of the simple roots (rational lengths for Weyl groups; unit normals for H3) as K-elements."""
    q = lambda v: K.c(Fraction(v))
    if name == "snub dodecahedron":
        t = K.gen()
        u = K.sub(K.mul(K.sub(t, q(Fraction(1, 2))), K.sub(t, q(Fraction(1, 2)))), q(Fraction(19, 4)))
        s5 = K.mul(u, K.inv(K.add(t, q(Fraction(1, 2)))))
        assert K.mul(s5, s5) == q(5)
        half_phi = K.mul(K.add(q(1), s5), q(Fraction(1, 4)))
        return [[q(1), K.sub(q(0), half_phi), q(Fraction(-1, 2))], [K.sub(q(0), half_phi), q(1), q(0)],
                [q(Fraction(-1, 2)), q(0), q(1)]], s5
    forms = {
        "icosahedron": [[2, -1, -1], [-1, 2, 0], [-1, 0, 2]],
        "snub cube": [[2, -1, -1], [-1, 1, 0], [-1, 0, 2]],
        "snub 24-cell": [[2, -1, -1, -1], [-1, 2, 0, 0], [-1, 0, 2, 0], [-1, 0, 0, 2]],
        "A4+": [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]],
        "B4+": [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 1]],
        "F4+": [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 1, Fraction(-1, 2)], [0, 0, Fraction(-1, 2), 1]],
    }
    return [[q(x) for x in row] for row in forms[name]], None


def exact_ratios(name, n, dedges, minpoly):
    """Exact squared edge lengths by type, for the theta-eigenvector of T, as elements of Q(theta)."""
    K = NF(minpoly)
    B, _ = exact_form(name, K)
    d = n
    zero, one = K.c(0), K.c(1)
    def dot(xs):
        acc = zero
        for x in xs:
            acc = K.add(acc, x)
        return acc

    def mm(X, Y):
        return [[dot(K.mul(X[i][l], Y[l][j]) for l in range(d)) for j in range(d)] for i in range(d)]
    S = []
    for i in range(d):
        inv_bii = K.inv(B[i][i])
        M = [[one if r == c else zero for c in range(d)] for r in range(d)]
        M[i] = [K.sub(one if c == i else zero, K.mul(K.c(2), K.mul(B[i][c], inv_bii))) for c in range(d)]
        S.append(M)
    m = {(min(i, j), max(i, j)): x for i, j, x in dedges}
    T = [[zero] * d for _ in range(d)]
    rot = {}
    for i in range(d):
        for j in range(i + 1, d):
            r = mm(S[i], S[j])
            rot[(i, j)] = r
            T = [[K.add(T[a][b], r[a][b]) for b in range(d)] for a in range(d)]
            if m.get((i, j), 2) >= 3:
                ri = mm(S[j], S[i])
                T = [[K.add(T[a][b], ri[a][b]) for b in range(d)] for a in range(d)]
    t = K.gen()
    Mx = [[K.sub(T[a][b], t if a == b else zero) for b in range(d)] for a in range(d)]
    # null vector of Mx over K: row-reduce, take the free column
    R = [row[:] for row in Mx]
    piv_cols, r0 = [], 0
    for col in range(d):
        pr = next((r for r in range(r0, d) if not K.is_zero(R[r][col])), None)
        if pr is None:
            continue
        R[r0], R[pr] = R[pr], R[r0]
        ip = K.inv(R[r0][col])
        R[r0] = [K.mul(x, ip) for x in R[r0]]
        for r in range(d):
            if r != r0 and not K.is_zero(R[r][col]):
                f = R[r][col]
                R[r] = [K.sub(x, K.mul(f, y)) for x, y in zip(R[r], R[r0])]
        piv_cols.append(col)
        r0 += 1
    free = [c for c in range(d) if c not in piv_cols]
    assert len(free) == 1, (name, free)
    p = [zero] * d
    p[free[0]] = one
    for k, col in enumerate(piv_cols):
        p[col] = K.sub(zero, R[k][free[0]])
    for a in range(d):
        acc = zero
        for b in range(d):
            acc = K.add(acc, K.mul(Mx[a][b], p[b]))
        assert K.is_zero(acc)
    lengths = {}
    for (i, j), r in rot.items():
        v = [K.sub(dot(K.mul(r[a][b], p[b]) for b in range(d)), p[a]) for a in range(d)]
        L = zero
        for a in range(d):
            for b in range(d):
                L = K.add(L, K.mul(v[a], K.mul(B[a][b], v[b])))
        lengths[(i, j)] = L
    return K, lengths


def main():
    mp = load_minpolys()
    res, draw_out = {}, {}
    verdict = {k: True for k in ("G1", "G2", "G3", "G4", "G5", "G6")}
    for name, (n, dedges, d, order) in GRAPHS.items():
        elems, A, edges = labelled_cayley(n, dedges)
        assert len(elems) == order, (name, len(elems))
        vals, vecs = np.linalg.eigh(A)
        coeffs = mp[name]
        roots = np.roots(coeffs[::-1])
        assert np.max(np.abs(roots.imag)) < 1e-9
        thetas = sorted(roots.real, reverse=True)
        full = len(elems) <= 96
        row = {"vertices": len(elems), "edges": len(edges), "d": d, "min_poly": coeffs, "conjugates": {}}
        drawings = {}
        for th in thetas:
            idx = np.nonzero(np.abs(vals - th) < 1e-6)[0]
            X = vecs[:, idx]
            drawings[th] = X
            cv = convexity(X, edges, full)
            tl = type_lengths(X, edges)
            row["conjugates"][f"{th:.10f}"] = {"multiplicity": int(len(idx)), "convexity": cv,
                                               "distinct_vertices": int(len(np.unique(np.round(X, 7) + 0.0, axis=0))),
                                               "type_sq_lengths": {str(t): v for t, v in tl.items()}}
            verdict["G1"] &= len(idx) == d
        th2 = thetas[0]
        verdict["G2"] &= row["conjugates"][f"{th2:.10f}"]["convexity"]["convex"]
        for th in thetas[1:]:
            verdict["G2"] &= not row["conjugates"][f"{th:.10f}"]["convexity"]["convex"]
        # G5 (amendment 1): exact ratios in Q(theta_2), conjugated, against the measured drawings
        K, L = exact_ratios(name, n, dedges, coeffs)
        types = sorted(L)
        ref = types[0]
        Lref_inv = K.inv(L[ref])
        g5 = {}
        meas = {th: type_lengths(drawings[th], edges) for th in thetas}
        for t in types[1:]:
            g = K.mul(L[t], Lref_inv)
            pred = [K.ev(g, th) for th in thetas]
            got = [meas[th][t][0] / meas[th][ref][0] for th in thetas]
            ok = all(abs(x - y) <= 1e-9 * max(1.0, abs(y)) for x, y in zip(pred, got))
            irr = any(cf != 0 for cf in g[1:])
            entry = {"g_coefficients": [str(cf) for cf in g], "predicted": pred, "measured": got, "match": ok,
                     "irrational": irr}
            verdict["G5"] &= ok
            if irr:
                ctl = all(abs(pred[0] - y) > 1e-6 * max(1.0, abs(y)) for y in got[1:])
                entry["control_unconjugated_misses"] = ctl
                verdict["G5"] &= ctl
                if name == "snub dodecahedron":
                    phib = -(math.sqrt(5) - 1) / 2
                    j3 = int(np.argmin([abs(th - (phib + math.sqrt(6 - math.sqrt(5)))) for th in thetas]))
                    j2 = int(np.argmin([abs(th - ((1 + math.sqrt(5)) / 2 - math.sqrt(6 + math.sqrt(5)))) for th in thetas]))
                    ctl2 = abs(got[j3] - pred[j2]) > 1e-6 * max(1.0, abs(got[j3]))
                    entry["control_non_galois_pairing_misses"] = ctl2
                    verdict["G5"] &= ctl2
            g5[str(t)] = entry
        row["G5"] = g5
        # windings (3D)
        if d == 3:
            X2 = drawings[th2]
            faces = faces_from_hull(X2)
            cyc = vertex_cycles(X2, A)
            row["faces_by_size"] = {str(k): sum(1 for f in faces if len(f) == k) for k in sorted({len(f) for f in faces})}
            draw_out[name] = {"edges": [list(e) for e in edges], "edge_types": [list(t) for t in edges.values()],
                              "faces": faces, "drawings": {}}
            for th in thetas:
                Y = drawings[th]
                fw = {}
                for f in faces:
                    w = winding(Y[f], axis=Y[f].mean(0) if np.linalg.norm(Y[f].mean(0)) > 1e-9 else None)
                    fw.setdefault(len(f), []).append(w)
                vw = [vf_winding(Y, i, cyc[i]) for i in range(len(Y))]
                summ = {str(k): sorted({round(x, 6) for x in v}) for k, v in fw.items()}
                row["conjugates"][f"{th:.10f}"]["face_windings"] = summ
                row["conjugates"][f"{th:.10f}"]["vertex_figure_windings"] = sorted({round(x, 6) for x in vw})
                draw_out[name]["drawings"][f"{th:.10f}"] = np.round(Y, 6).tolist()
            # G6: theta_2 drawings convex, windings 1
            c2 = row["conjugates"][f"{th2:.10f}"]
            verdict["G6"] &= all(abs(abs(w) - 1) < 1e-6 for v in c2["face_windings"].values() for w in v) and \
                all(abs(abs(w) - 1) < 1e-6 for w in c2["vertex_figure_windings"])
            if name == "icosahedron":
                c = row["conjugates"][f"{thetas[1]:.10f}"]
                cv = c["convexity"]
                eq = max(v[1] for v in c["type_sq_lengths"].values())
                lens = [v[0] for v in c["type_sq_lengths"].values()]
                g3 = (cv["extreme"] == 12 and cv["hull_edges"] == 0 and max(lens) - min(lens) < 1e-9 * max(lens) and eq < 1e-9
                      and all(abs(abs(w) - 1) < 1e-6 for w in c["face_windings"]["3"])
                      and all(abs(abs(w) - 2) < 1e-6 for w in c["vertex_figure_windings"]))
                row["G3"] = g3
                verdict["G3"] &= g3
            if name == "snub dodecahedron":
                vprime = [th for th in thetas if abs(th - (-(math.sqrt(5) - 1) / 2 + math.sqrt(6 - math.sqrt(5)))) < 1e-6 or
                          abs(th - (-(math.sqrt(5) - 1) / 2 - math.sqrt(6 - math.sqrt(5)))) < 1e-6]
                g4 = len(vprime) == 2
                for th in vprime:
                    c = row["conjugates"][f"{th:.10f}"]
                    g4 &= all(abs(abs(w) - 2) < 1e-6 for w in c["face_windings"]["5"])
                    g4 &= all(abs(abs(w) - 1) < 1e-6 for w in c["face_windings"]["3"])
                row["G4"] = {"vprime_conjugates": vprime, "held": g4}
                verdict["G4"] &= g4
        res[name] = row
        log(name, "order", len(elems), "conjugates", [round(t, 6) for t in thetas],
            "mult", [row["conjugates"][f"{t:.10f}"]["multiplicity"] for t in thetas],
            "convex", [row["conjugates"][f"{t:.10f}"]["convexity"]["convex"] for t in thetas])
    res["verdicts"] = verdict
    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "galois_checks.json", "w"), indent=1, default=str)
    json.dump(draw_out, open(OUT / "galois_drawings.json", "w"))
    for k, v in verdict.items():
        print(k, "HELD" if v else "FAILED")


if __name__ == "__main__":
    main()
