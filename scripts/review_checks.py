"""Checks of the independent review's computational claims about the note (docs/symmetry/review-predictions.md).

RV1: the review's counterexample to Remark 4.1(b) as worded (A3, end nodes ringed, x0 = omega_1 + 2 omega_3).
RV2: Izmestiev's matrix of every Wythoffian polytope has the closed form
     kappa [(1 - sum_l beta_l/(2 a_l)) I + sum_i beta_i/(2 m_i a_i) A_i], beta = S^-1 a (3D and 4D, all facets).
RV3: with c_i = beta_i/(m_i a_i) the weighted Laplacian has lambda_2 = 2, multiplicity d, eigenspace = coordinates.
RV4: for uniform shapes, S m is proportional to 1 on R exactly when the one-orbit rule holds (all 373 shapes).

    OMP_NUM_THREADS=1 uv run python scripts/review_checks.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import deque
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from atlas.coxeter import gram  # noqa: E402
from beyond_data import edge_kinds_gens, facet_data  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def load():
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    rule = {r["shape"]: bool(r["one_orbit_rule"]) for r in pq.read_table(OUT / "spectral_rule.parquet").to_pylist()}
    spec = [r["shape"] for r in pq.read_table(OUT / "spectral_shapes.parquet").to_pylist()]
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = {}
    for i in range(len(vt["shape"])):
        coords.setdefault(vt["shape"][i], []).append([vt[f"x{k}"][i] for k in range(1, 9)])
    return shapes, groups, rule, spec, coords


def setup(sid, shapes, groups, coords, need_edges=True):
    s = shapes[sid]
    d = s["dim"]
    g, ring = s["constructions"][0].split(":")
    Mx = groups[g]["matrix"]
    Mx = np.array(json.loads(Mx) if isinstance(Mx, str) else Mx)
    C = gram(Mx)
    N = np.linalg.cholesky(C)                       # rows: unit normals n_i, <n_i, n_j> = C_ij
    Om = np.linalg.inv(N).T                         # rows: fundamental weights, <omega_i, n_j> = delta_ij
    R = [i for i, ch in enumerate(ring) if ch == "1"]
    J = [i for i, ch in enumerate(ring) if ch == "0"]
    X = np.array([row[:d] for row in coords[sid]], dtype=float)
    scale = float(np.linalg.norm(X, axis=1).max())
    tree = cKDTree(X)
    elen = float(tree.query(X, k=2)[0][:, 1].min())
    dots = X @ N.T
    ok = np.all(dots[:, R] > 1e-8 * scale, axis=1)
    if J:
        ok &= np.all(np.abs(dots[:, J]) < 1e-8 * scale, axis=1)
    seed = int(np.flatnonzero(ok)[0])
    a_uni = dots[seed, R].copy()
    # S = Schur complement of C onto R; the pi(n_i) and the projector onto Fix(W_J) = span{omega_i : i in R}
    S = C[np.ix_(R, R)] - (C[np.ix_(R, J)] @ np.linalg.solve(C[np.ix_(J, J)], C[np.ix_(J, R)]) if J else 0)
    B = Om[R].T                                     # d x |R| basis of Fix(W_J)
    Pfix = B @ np.linalg.solve(B.T @ B, B.T)
    pin = (Pfix @ N[R].T).T                          # rows pi(n_i), i in R
    # type of each edge at the seed: pi(x0 - q) = 2 a_i pi(n_i)
    nb = [int(q) for q in tree.query_ball_point(X[seed], elen * (1 + 1e-6)) if q != seed]
    kind_at_seed = {}
    for q in nb:
        v = Pfix @ (X[seed] - X[q])
        coef = np.linalg.lstsq(pin.T, v, rcond=None)[0]
        k = int(np.argmax(np.abs(coef)))
        assert np.allclose(coef, np.eye(len(R))[k] * coef[k], atol=1e-8 * max(1.0, abs(coef[k]))), (sid, coef)
        kind_at_seed[q] = k
    m = np.array([sum(1 for k in kind_at_seed.values() if k == r) for r in range(len(R))], dtype=float)
    out = {"sid": sid, "name": s["name"], "d": d, "group": g, "ring": ring, "R": R, "J": J, "C": C, "N": N, "Om": Om,
           "S": S, "X": X, "seed": seed, "a_uni": a_uni, "m": m, "scale": scale}
    if need_edges:
        E = np.sort(tree.query_pairs(elen * (1 + 1e-6), output_type="ndarray"), axis=1)
        E = E[np.lexsort((E[:, 1], E[:, 0]))]
        perms = []
        for i in range(d):
            dist, idx = tree.query(X - 2 * np.outer(X @ N[i], N[i]))
            assert dist.max() < 1e-8 * scale, sid
            perms.append(idx)
        lab = edge_kinds_gens(E, perms, len(X))
        index = {(int(u), int(v)): e for e, (u, v) in enumerate(E)}
        lab_kind = {}
        for q, k in kind_at_seed.items():
            lab_kind[int(lab[index[(min(seed, q), max(seed, q))]])] = k
        kind = np.array([lab_kind[int(t)] for t in lab])
        out.update(E=E, perms=perms, kind=kind)
    return out


def orbit_at(sh, a):
    """Corners for ring values a (same labelling as the stored shape): x0 = sum a_i omega_i, spread by the reflections."""
    X, N, perms, seed = sh["X"], sh["N"], sh["perms"], sh["seed"]
    x0 = np.asarray(a) @ sh["Om"][sh["R"]]
    Y = np.zeros_like(X)
    seen = np.zeros(len(X), bool)
    Y[seed], seen[seed] = x0, True
    q = deque([seed])
    while q:
        v = q.popleft()
        for i, pm in enumerate(perms):
            u = int(pm[v])
            if not seen[u]:
                Y[u], seen[u] = Y[v] - 2 * (Y[v] @ N[i]) * N[i], True
                q.append(u)
    assert seen.all()
    return Y


def izm_weights(X, E):
    """Izmestiev's edge entries from the polar (all facets) and the diagonal from balance; no dense matrix."""
    V, d = X.shape
    normals, offsets, members = facet_data(X)
    Yp = normals / offsets[:, None]
    inc = [set() for _ in range(V)]
    for f, mem in enumerate(members):
        for v in mem:
            inc[int(v)].add(f)
    w = np.zeros(len(E))
    for e, (i, j) in enumerate(E):
        F = sorted(inc[i] & inc[j])
        P = Yp[F]
        if d == 3:
            assert len(F) == 2
            vol = float(np.linalg.norm(P[0] - P[1]))
        else:
            assert len(F) >= 3
            Q = P - P.mean(axis=0)
            vt = np.linalg.svd(Q, full_matrices=False)[2]
            uv = Q @ vt[:2].T
            uv = uv[np.argsort(np.arctan2(uv[:, 1], uv[:, 0]))]
            vol = 0.5 * abs(float(uv[:, 0] @ np.roll(uv[:, 1], -1) - uv[:, 1] @ np.roll(uv[:, 0], -1)))
        xi, xj = X[i], X[j]
        w[e] = vol / math.sqrt((xi @ xi) * (xj @ xj) - (xi @ xj) ** 2)
    Wm = sp.coo_matrix((np.r_[w, w], (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(V, V)).tocsr()
    WX = Wm @ X
    diag = -np.einsum("ij,ij->i", WX, X) / np.einsum("ij,ij->i", X, X)
    resid = np.linalg.norm(WX + diag[:, None] * X, axis=1) / (abs(Wm) @ np.linalg.norm(X, axis=1))
    return w, diag, float(resid.max())


def closed_form(sh, a):
    beta = np.linalg.solve(sh["S"], a)
    return 1 - float(np.sum(beta / (2 * a))), beta / (2 * sh["m"] * a), beta


def compare(sh, a):
    """Worst relative difference between the polar-computed Izmestiev matrix and kappa x closed form."""
    X = orbit_at(sh, a)
    w, diag, resid = izm_weights(X, sh["E"])
    c0, gam, beta = closed_form(sh, a)
    g = gam[sh["kind"]]
    kappa = float(w @ g / (g @ g))
    big = max(float(np.abs(w).max()), float(np.abs(diag).max()))
    err = max(float(np.abs(w - kappa * g).max()), float(np.abs(diag - kappa * c0).max())) / big
    per_kind = [float(w[sh["kind"] == r].mean()) for r in range(len(a))]
    spread = max(float(np.ptp(w[sh["kind"] == r]) / w[sh["kind"] == r].max()) for r in range(len(a)))
    return X, {"err": err, "kappa": kappa, "balance": resid, "within_kind_spread": spread, "edge_entries": per_kind,
               "diag": float(diag.mean()), "beta": beta.tolist()}


def weighted_drawing(sh, X, a):
    """RV3: c_i = beta_i/(m_i a_i); lambda_2 should be 2 with multiplicity d and eigenspace = coordinates."""
    _, _, beta = closed_form(sh, a)
    c = beta / (sh["m"] * a)
    V, d, E = len(X), sh["d"], sh["E"]
    we = c[sh["kind"]]
    Wm = sp.coo_matrix((np.r_[we, we], (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(V, V)).tocsr()
    L = (sp.diags(np.asarray(Wm.sum(axis=1)).ravel()) - Wm).tocsc()
    k = min(d + 2, V - 1)
    if V <= 400:
        ev = np.linalg.eigvalsh(L.toarray())  # amendment 1: keep every eigenvalue (simplices have only d + 1)
    else:
        ev = np.sort(spl.eigsh(L, k=k, sigma=-0.05, which="LM", return_eigenvectors=False))
    resid = float(np.linalg.norm(L @ X - 2.0 * X) / np.linalg.norm(2.0 * X))
    mult = int(np.sum(np.abs(ev - 2.0) < 1e-8 * 2.0))
    gap = float((ev[d + 1] - 2.0) / 2.0) if len(ev) > d + 1 else None
    return {"lambda_2": float(ev[1]), "mult": mult, "resid": resid, "gap": gap, "c": c.tolist()}


def main():
    shapes, groups, rule, spec, coords = load()
    rng = np.random.default_rng(20261213)
    res = {}

    # ---- RV1
    sh = setup("3d-0005", shapes, groups, coords)
    assert sh["group"] == "A3" and sh["ring"] == "101"
    a = np.array([1.0, 2.0])
    X, cmp = compare(sh, a)
    Wm = np.zeros((len(X), len(X)))
    Wm[sh["E"][:, 0], sh["E"][:, 1]] = Wm[sh["E"][:, 1], sh["E"][:, 0]] = 1
    Lp = np.diag(Wm.sum(1)) - Wm
    ev, U = np.linalg.eigh(Lp)
    d = sh["d"]
    lam2 = ev[1]
    mult2 = int(np.sum(np.abs(ev - lam2) < 1e-9 * ev[-1]))
    Ue = U[:, 1:1 + mult2]
    Xc = X - X.mean(axis=0)
    outside = float(np.linalg.norm(Xc - Ue @ (Ue.T @ Xc)) / np.linalg.norm(Xc))
    e1, e2 = sorted(cmp["edge_entries"])
    lengths = sorted({round(float(np.linalg.norm(X[u] - X[v])), 9) for u, v in sh["E"]})
    rv1 = {"edge_entries": cmp["edge_entries"], "ratio": e1 / e2, "edge_lengths": lengths, "closed_form_err": cmp["err"],
           "plain_lambda_2": float(lam2), "plain_mult": mult2, "coords_outside_lambda2_space": outside}
    rv1["held"] = bool(abs(rv1["ratio"] - 0.70) <= 0.01 and outside > 1e-3)
    res["RV1"] = rv1
    log("RV1", json.dumps({k: rv1[k] for k in ("ratio", "edge_lengths", "coords_outside_lambda2_space", "held")}))

    # ---- RV2, RV3 on the 3D and 4D shapes
    rows = []
    small = [s for s in spec if shapes[s]["dim"] in (3, 4)]
    for n, sid in enumerate(small):
        sh = setup(sid, shapes, groups, coords)
        settings = [("uniform", sh["a_uni"])] + [(f"random{t}", rng.uniform(0.2, 2.0, len(sh["R"]))) for t in range(3)]
        for tag, a in settings:
            X, cmp = compare(sh, a)
            wd = weighted_drawing(sh, X, a)
            rows.append({"shape": sid, "name": sh["name"], "dim": sh["d"], "construction": f"{sh['group']}:{sh['ring']}",
                         "setting": tag, "a": json.dumps([float(x) for x in a]), "m": json.dumps(sh["m"].tolist()),
                         "corners": len(X), "edges": len(sh["E"]), "closed_form_err": cmp["err"], "balance": cmp["balance"],
                         "within_kind_spread": cmp["within_kind_spread"], "kappa": cmp["kappa"],
                         "edge_entries": json.dumps(cmp["edge_entries"]), "diag": cmp["diag"],
                         "w_lambda_2": wd["lambda_2"], "w_mult": wd["mult"], "w_resid": wd["resid"], "w_gap": wd["gap"],
                         "weights_c": json.dumps(wd["c"])})
        if (n + 1) % 14 == 0:
            log(f"RV2/RV3: {n + 1} of {len(small)} shapes")
    worst2 = max(r["closed_form_err"] for r in rows)
    # simplices have no eigenvalue after lambda_2 (w_gap None): the gap condition is vacuous there
    bad3 = [r for r in rows if not (r["w_mult"] == r["dim"] and r["w_resid"] < 1e-9 and (r["w_gap"] is None or r["w_gap"] > 1e-6))]
    res["RV2"] = {"cases": len(rows), "worst_rel_diff": worst2, "worst_balance": max(r["balance"] for r in rows),
                  "held": bool(worst2 < 1e-9)}
    res["RV3"] = {"cases": len(rows), "failures": [(r["shape"], r["setting"]) for r in bad3],
                  "worst_resid": max(r["w_resid"] for r in rows), "smallest_gap": min(r["w_gap"] for r in rows if r["w_gap"] is not None),
                  "no_next_eigenvalue": sorted({r["name"] for r in rows if r["w_gap"] is None}),
                  "held": not bad3}
    log("RV2", json.dumps(res["RV2"]))
    log("RV3", json.dumps({k: v for k, v in res["RV3"].items() if k != "failures"}), len(bad3), "failures")
    named = {}
    for r in rows:
        if r["setting"] == "uniform" and r["name"] in ("truncated tetrahedron", "truncated cuboctahedron", "cuboctahedron"):
            e = json.loads(r["edge_entries"])
            named[r["name"]] = [x / max(e) for x in e]
    res["named_uniform_ratios"] = named

    # ---- RV4 on all 373 shapes
    rows4 = []
    for sid in spec:
        sh = setup(sid, shapes, groups, coords, need_edges=False)
        Sm = sh["S"] @ sh["m"]
        spread = float(np.ptp(Sm) / np.abs(Sm).max())
        rows4.append({"shape": sid, "name": sh["name"], "dim": sh["d"], "construction": f"{sh['group']}:{sh['ring']}",
                      "rings": len(sh["R"]), "m": json.dumps(sh["m"].tolist()), "S_m": json.dumps(Sm.tolist()),
                      "spread": spread, "proportional": spread < 1e-9, "one_orbit_rule": rule[sid]})
    agree = sum(r["proportional"] == r["one_orbit_rule"] for r in rows4)
    margin = min((r["spread"] for r in rows4 if not r["one_orbit_rule"]), default=None)
    res["RV4"] = {"shapes": len(rows4), "agree": agree, "proportional": sum(r["proportional"] for r in rows4),
                  "smallest_spread_where_rule_fails": margin,
                  "largest_spread_where_rule_holds": max(r["spread"] for r in rows4 if r["one_orbit_rule"]),
                  "held": bool(agree == len(rows4) and (margin is None or margin > 1e-6))}
    log("RV4", json.dumps(res["RV4"]))

    pq.write_table(pa.Table.from_pylist(rows), OUT / "review_closed_form.parquet", compression="zstd")
    pq.write_table(pa.Table.from_pylist(rows4), OUT / "review_uniform_criterion.parquet", compression="zstd")
    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "review_checks.json", "w"), indent=1)
    for k in ("RV1", "RV2", "RV3", "RV4"):
        print(k, "HELD" if res[k]["held"] else "FAILED")


if __name__ == "__main__":
    main()
