"""Izmestiev's matrix in dimensions 5 to 8: checks I1-I4 of docs/symmetry/izmestiev-high-predictions.md.

Local method: at one corner v, the facets through v are the facets of the cone of v's edge directions; an edge's polar face is the
hull of normal/offset over the facets through it; its (d-2)-volume / (|x_v||x_u| sin) is the edge weight; the diagonal comes from
balance; symmetry gives the rest. Inertia from the top d+3 eigenvalues of the weighted adjacency. Writes
data/symmetry/izmestiev_high.parquet and izmestiev_high_checks.json. Single process.
Run: OMP_NUM_THREADS=1 uv run python scripts/izmestiev_high.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.sparse.csgraph import connected_components
from scipy.spatial import ConvexHull, cKDTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from atlas.coxeter import gram  # noqa: E402
import beyond_data as b  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def volume(P, k):
    """k-volume of the convex hull of points P lying in a k-dimensional affine subspace."""
    c = P.mean(axis=0)
    Q = P - c
    _, s, vt = np.linalg.svd(Q, full_matrices=False)
    if len(s) < k or s[k - 1] < 1e-9 * max(s[0], 1e-300):
        return 0.0, len(P)
    Y = Q @ vt[:k].T
    if k == 1:
        return float(Y.max() - Y.min()), len(P)
    return float(ConvexHull(Y).volume), len(P)


def local_izmestiev(X, nbrs, v):
    """Izmestiev weights on the edges at corner v (one per neighbour), the diagonal entry and the balance residual."""
    d = X.shape[1]
    xv = X[v]
    D = X[nbrs] - xv
    e = D / np.linalg.norm(D, axis=1, keepdims=True)
    hull = ConvexHull(np.vstack([np.zeros(d), e]), qhull_options="Qt")
    eqs = hull.equations
    through = np.abs(eqs[:, -1]) < 1e-9
    normals = eqs[through, :-1]
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    pairs = cKDTree(normals).query_pairs(1e-7, output_type="ndarray")
    n = len(normals)
    comp = connected_components(sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)),
                                directed=False)[1] if len(pairs) else np.arange(n)
    facets = []
    for cidx in np.unique(comp):
        nu = normals[comp == cidx].mean(axis=0)
        nu /= np.linalg.norm(nu)
        h = float(xv @ nu)
        if h <= 0:
            raise RuntimeError("a facet through v does not have the origin inside")
        on = np.flatnonzero(np.abs(e @ nu) < 1e-8)
        facets.append((nu / h, set(on.tolist())))
    w = np.zeros(len(nbrs))
    pts_max = 0
    for a, u in enumerate(nbrs):
        Y = np.array([y for y, on in facets if a in on])
        vol, m = volume(Y, d - 2)
        pts_max = max(pts_max, m)
        xu = X[u]
        w[a] = vol / math.sqrt(max((xv @ xv) * (xu @ xu) - (xv @ xu) ** 2, 1e-300))
    S = w @ X[nbrs]
    diag = -float(S @ xv) / float(xv @ xv)
    bal = float(np.linalg.norm(S + diag * xv) / (w @ np.linalg.norm(X[nbrs], axis=1)))
    return w, diag, bal, len(facets), pts_max


def inertia(V, E, ew, diag, d, Y):
    """Signature test of M = diag I + weighted adjacency (amendment 1): positive on the constant vector, zero on the d
    coordinate functions of Y (checked on every corner), strictly negative on everything orthogonal to those."""
    A = sp.coo_matrix((ew, (E[:, 0], E[:, 1])), shape=(V, V))
    A = (A + A.T).tocsr()
    wdeg = float(np.asarray(A.sum(axis=1)).ravel()[0])
    scale = max(abs(diag), wdeg)
    top = (diag + wdeg) / scale
    kernel = float(np.linalg.norm(diag * Y + A @ Y) / (np.linalg.norm(Y) * scale))
    Qb, _ = np.linalg.qr(np.c_[np.ones(V), Y])
    if V <= 1500:
        Mx = diag * np.eye(V) + A.toarray()
        Cc = np.linalg.svd(Qb.T, full_matrices=True)[2][Qb.shape[1]:].T       # orthonormal basis of the complement
        rest = float(np.linalg.eigvalsh(Cc.T @ Mx @ Cc).max()) / scale if Cc.shape[1] else -np.inf   # simplex: nothing left
    else:
        shift = 10.0 * scale

        def mv(x):
            x = np.asarray(x).ravel()
            px = x - Qb @ (Qb.T @ x)
            y = diag * px + A @ px
            return y - Qb @ (Qb.T @ y) - shift * (Qb @ (Qb.T @ x))

        op = sla.LinearOperator((V, V), matvec=mv, dtype=float)
        rest = float(sla.eigsh(op, k=1, which="LA", tol=1e-12, return_eigenvectors=False)[0]) / scale
    ok = bool(top > 1e-8 and kernel < 1e-9 and rest < -1e-8)
    return ok, {"top": top, "kernel_residual": kernel, "largest_on_rest": rest}


def catalogue_shape(sid, shapes, groups, coords, spec):
    s = shapes[sid]
    d = s["dim"]
    g, ring = s["constructions"][0].split(":")
    Mx = groups[g]["matrix"]
    Mx = np.array(json.loads(Mx) if isinstance(Mx, str) else Mx)
    N = np.linalg.cholesky(gram(Mx))
    ringed = [i for i, ch in enumerate(ring) if ch == "1"]
    free = [i for i, ch in enumerate(ring) if ch == "0"]
    X = np.array([row[:d] for row in coords[sid]], dtype=float)
    X -= X.mean(axis=0)
    V = len(X)
    scale = float(np.linalg.norm(X, axis=1).max())
    tree = cKDTree(X)
    a = float(tree.query(X, k=2)[0][:, 1].min())
    E = np.sort(tree.query_pairs(a * (1 + 1e-6), output_type="ndarray"), axis=1)
    dots = X @ N.T
    ok = np.all(dots[:, ringed] > 1e-8 * scale, axis=1)
    if free:
        ok &= np.all(np.abs(dots[:, free]) < 1e-8 * scale, axis=1)
    seed = int(np.flatnonzero(ok)[0])
    perms = [tree.query(X - 2 * np.outer(X @ N[i], N[i]))[1] for i in range(len(N))]
    basis0 = np.linalg.svd(N[free])[2][len(free):] if free else np.eye(d)
    fields = []
    for bvec in basis0:
        delta = np.zeros((V, d))
        seen = np.zeros(V, bool)
        delta[seed], seen[seed] = bvec, True
        q = deque([seed])
        while q:
            v = q.popleft()
            for i, pm in enumerate(perms):
                u = pm[v]
                if not seen[u]:
                    delta[u], seen[u] = delta[v] - 2 * (delta[v] @ N[i]) * N[i], True
                    q.append(u)
        fields.append(delta)
    Ls = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(V, V))
    Ls = (Ls + Ls.T).tocsr()
    deg = int(np.asarray(Ls.sum(axis=1)).ravel()[0])
    Ls = (sp.diags(np.asarray(Ls.sum(axis=1)).ravel()) - Ls).tocsr()
    wq, F = b.restricted(Ls, fields)
    R = F[:, 0].reshape(V, d)
    R /= np.linalg.norm(R, axis=1).max()
    ek = b.edge_kinds_gens(E, perms, V)
    return {"X": X / scale, "R": R, "E": E, "ek": ek, "seed": seed, "deg": deg, "lam": spec[sid]["lambda_2"],
            "lam_sym": float(wq[0]), "d": d, "V": V}


def weights_on_all_edges(E, ek, seed, nbrs, w):
    """Spread the seed's weights to every edge by edge kind; report the spread within each kind at the seed."""
    kw, spread = {}, 0.0
    for a, u in enumerate(nbrs):
        e = (min(seed, u), max(seed, u))
        k = int(ek[np.flatnonzero((E[:, 0] == e[0]) & (E[:, 1] == e[1]))[0]])
        kw.setdefault(k, []).append(w[a])
    for k, vals in kw.items():
        spread = max(spread, float(np.ptp(vals) / np.mean(vals)))
    kmean = {k: float(np.mean(v)) for k, v in kw.items()}
    return np.array([kmean[int(k)] for k in ek]), kmean, spread


def main() -> None:
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    spec = {r["shape"]: r for r in pq.read_table(OUT / "spectral_shapes.parquet").to_pylist()}
    rule = {r["shape"]: r["one_orbit_rule"] for r in pq.read_table(OUT / "spectral_rule.parquet").to_pylist()}
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for i in range(len(vt["shape"])):
        coords[vt["shape"][i]].append([vt[f"x{k}"][i] for k in range(1, 9)])
    order = sorted(spec, key=lambda s: (shapes[s]["dim"], shapes[s]["vertices"], s))

    # I1: local versus global on the 3D and 4D shapes
    f_i1, i1_worst = [], 0.0
    for sid in [s for s in order if shapes[s]["dim"] in (3, 4)]:
        c = catalogue_shape(sid, shapes, groups, coords, spec)
        nbrs = [int(u) for u in np.concatenate([c["E"][c["E"][:, 0] == c["seed"], 1], c["E"][c["E"][:, 1] == c["seed"], 0]])]
        for tag in ("X", "R"):
            Y = c[tag]
            wl, _, _, _, _ = local_izmestiev(Y, nbrs, c["seed"])
            zg = b.izmestiev(Y, c["E"])
            gw = []
            for u in nbrs:
                e = (min(c["seed"], u), max(c["seed"], u))
                gw.append(zg["w"][np.flatnonzero((c["E"][:, 0] == e[0]) & (c["E"][:, 1] == e[1]))[0]])
            rel = float(np.max(np.abs(wl - np.array(gw)) / np.abs(np.array(gw))))
            i1_worst = max(i1_worst, rel)
            if not rel < 1e-9:
                f_i1.append([sid, tag, rel])
    log(f"I1 done: worst relative difference {i1_worst:.2e}, failures {len(f_i1)}")

    # I2-I4 on dimensions 5-8
    rows, f_i2, f_i3, f_i4 = [], [], [], []
    for sid in [s for s in order if shapes[s]["dim"] >= 5]:
        c = catalogue_shape(sid, shapes, groups, coords, spec)
        d, V, E, seed = c["d"], c["V"], c["E"], c["seed"]
        nbrs = [int(u) for u in np.concatenate([E[E[:, 0] == seed, 1], E[E[:, 1] == seed, 0]])]
        row = {"shape": sid, "name": shapes[sid]["name"], "dim": d, "corners": V, "degree": len(nbrs), "edge_kinds": int(c["ek"].max() + 1),
               "one_orbit_rule": bool(rule[sid]), "lambda_2": c["lam"]}
        for tag in ("X", "R"):
            w, diag, bal, nfac, pmax = local_izmestiev(c[tag], nbrs, seed)
            ew, kmean, kspread = weights_on_all_edges(E, c["ek"], seed, nbrs, w)
            ok, info = inertia(V, E, ew, diag, d, c[tag])
            wr = float(max(kmean.values()) / min(kmean.values()))
            row.update({f"{tag}_balance": bal, f"{tag}_inertia_ok": ok, f"{tag}_top": info["top"], f"{tag}_kernel_residual": info["kernel_residual"],
                        f"{tag}_largest_on_rest": info["largest_on_rest"], f"{tag}_weight_ratio": wr, f"{tag}_within_kind_spread": kspread,
                        f"{tag}_facets_at_corner": nfac, f"{tag}_max_points_per_face": pmax})
            if not (bal < 1e-9 and ok and kspread < 1e-8):
                f_i2.append([sid, tag, bal, info, kspread])
            if tag == "R":
                ratio_diag = diag / float(np.mean(w))
                want = c["lam"] - c["deg"]
                row["R_diag_over_w"] = ratio_diag
                row["R_diag_expected"] = want
                if not (wr - 1 < 1e-8 and abs(ratio_diag - want) <= 1e-8 * max(1.0, abs(want))):
                    f_i3.append([sid, wr, ratio_diag, want])
            else:
                if (wr - 1 < 1e-8) != bool(rule[sid]):
                    f_i4.append([sid, wr, bool(rule[sid])])
        rows.append(row)
        if len(rows) % 25 == 0:
            log(f"{len(rows)} shapes (last {sid}, {d}D, {V} corners)")
    n = len(rows)
    checks = [{"check": "I1", "statement": "local method = global method on 3D and 4D shapes (uniform and R*), relative 1e-9",
               "cases_checked": 112, "held": not f_i1, "worst": i1_worst, "failures": f_i1[:12]},
              {"check": "I2", "statement": "5D-8D: balance, one positive eigenvalue, corank exactly d (uniform and R*)",
               "cases_checked": 2 * n, "held": not f_i2, "failures": f_i2[:12], "failure_count": len(f_i2)},
              {"check": "I3", "statement": "5D-8D: R*'s weights all equal and diagonal/weight = lambda_2 - degree",
               "cases_checked": n, "held": not f_i3, "failures": f_i3[:12], "failure_count": len(f_i3)},
              {"check": "I4", "statement": "5D-8D: uniform shape's weights all equal exactly when the one-orbit rule holds",
               "cases_checked": n, "held": not f_i4, "failures": f_i4[:12], "failure_count": len(f_i4)}]
    pq.write_table(pa.Table.from_pylist(rows), OUT / "izmestiev_high.parquet")
    (OUT / "izmestiev_high_checks.json").write_text(json.dumps({"checks": checks}, indent=1, default=float))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c.get("failure_count", len(c["failures"])), c["failures"][:3])
    log("done")


if __name__ == "__main__":
    main()
