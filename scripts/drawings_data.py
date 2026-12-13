"""Data for docs/symmetry/slowest-drawing.html: each shape next to its slowest-vibration drawing. Checks G1-G3 of
docs/symmetry/drawings-predictions.md.

Shapes: the 16 catalogue 3D shapes, six without mirrors (snubs, random rotation orbits), three products, four Catalan solids,
five star networks. For convex shapes the drawing is the slowest symmetric field; for stars it is lambda_2's eigenspace.
Writes data/symmetry/drawings.json. Single process. Run: OMP_NUM_THREADS=1 uv run python scripts/drawings_data.py
"""

from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from atlas.coxeter import gram  # noqa: E402
import beyond_data as b  # noqa: E402

OUT = ROOT / "data/symmetry"
REL = 1e-7
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def procrustes(D, X):
    U, _, Vt = np.linalg.svd(D.T @ X)
    return D @ (U @ Vt)


def build(name, group, X, edges=None, star=False, ring=None):
    X = X - X.mean(axis=0)
    X = X / np.linalg.norm(X, axis=1).max()
    V, d = X.shape
    mats, perms = b.find_symmetries(X)
    if edges is None:
        edges, _, _ = b.hull_edges(X, perms)
    E = np.sort(np.asarray(edges, dtype=np.int64), axis=1)
    E = E[np.lexsort((E[:, 1], E[:, 0]))]          # same row order as b.hull_edges, so the two can be compared
    ek = b.edge_kinds(E, perms)
    L = b.laplacian(V, E)
    lam, mult, comps, ev = b.lambda2(L)
    fields, ck, reps, fixdims, _ = b.sym_fields(mats, perms)
    w, F = b.restricted(L, fields)
    P = bool(comps == 1 and abs(w[0] - lam) <= REL * max(1.0, lam))
    rec = {"name": name, "group": group, "dim": d, "corners": V, "edges": int(len(E)), "kinds": int(ek.max() + 1),
           "lambda_2": lam, "mult": mult, "P": P, "symmetric_min": float(w[0]), "symmetries_shape": int(len(mats)),
           "symmetries_drawing": None, "status": None, "edge_spread_drawing": None, "kind_lengths_shape": [], "kind_lengths_drawing": [],
           "izm_ratio_shape": None, "izm_ratio_drawing": None, "ring_weights": None}
    D = None
    if not star:
        simple = len(w) == 1 or (w[1] - w[0]) > REL * max(1.0, w[0])
        if P and simple:
            D = F[:, 0].reshape(V, d)
            if np.sum(D * X) < 0:
                D = -D
            rank = int(np.linalg.matrix_rank(D, tol=1e-8))
            if rank < d:
                rec["status"] = "flat"
            else:
                Er, _, _ = b.hull_edges(D, perms)
                rec["status"] = "convex copy" if (len(Er) == len(E) and np.array_equal(Er, E)) else "folds faces"
        else:
            rec["status"] = "tie" if P else "lambda_2 not symmetric"
    else:
        idx = np.flatnonzero(np.abs(ev - lam) <= REL * max(1.0, lam))
        if len(idx) == d:
            U = np.linalg.eigh(L)[1][:, idx]
            D = procrustes(U, X)
            m2, p2 = b.find_symmetries(D / np.linalg.norm(D, axis=1).max())
            Er, _, _ = b.hull_edges(D / np.linalg.norm(D, axis=1).max(), p2)
            rec["status"] = "convex twin" if (len(Er) == len(E) and np.array_equal(Er, E)) else "not convex"
        else:
            rec["status"] = f"lambda_2 eigenspace has {len(idx)} dimensions"
    if D is not None:
        D = D / np.linalg.norm(D, axis=1).max()
        if rec["status"] != "flat":
            rec["symmetries_drawing"] = int(len(b.find_symmetries(D)[0]))
        lens = np.linalg.norm(D[E[:, 0]] - D[E[:, 1]], axis=1)
        rec["edge_spread_drawing"] = float(np.ptp(lens) / lens.mean())
        rec["kind_lengths_drawing"] = [float(lens[ek == k].mean()) for k in range(rec["kinds"])]
        if d == 3 and rec["status"] in ("convex copy", "convex twin"):
            z = b.izmestiev(D, E)
            rec["izm_ratio_drawing"] = float(z["w"].max() / z["w"].min())
        if ring is not None:
            Nr, seed = ring
            aw = Nr @ D[seed]
            rec["ring_weights"] = [float(x) for x in aw]
    lens0 = np.linalg.norm(X[E[:, 0]] - X[E[:, 1]], axis=1)
    rec["kind_lengths_shape"] = [float(lens0[ek == k].mean()) for k in range(rec["kinds"])]
    rec["kind_counts"] = [int(np.sum(ek == k)) for k in range(rec["kinds"])]
    if d == 3 and not star and group != "products":
        z = b.izmestiev(X, E)
        rec["izm_ratio_shape"] = float(z["w"].max() / z["w"].min())
    pad = lambda A: np.c_[A, np.zeros(len(A))] if A.shape[1] == 2 else A
    rec["X"] = np.round(pad(X), 5).tolist()
    rec["D"] = None if D is None else np.round(pad(D), 5).tolist()
    rec["E"] = E.tolist()
    rec["ek"] = ek.tolist()
    log(f"{group:10s} {name}: V={V} E={len(E)} kinds={rec['kinds']} lambda2={lam:.5f} mult={mult} P={P} -> {rec['status']}")
    return rec


def main() -> None:
    rng = np.random.default_rng(20261213)
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    spec = {r["shape"]: r for r in pq.read_table(OUT / "spectral_shapes.parquet").to_pylist()}
    bcat = {r["shape"]: r for r in pq.read_table(OUT / "beyond_catalogue.parquet").to_pylist()}
    bsh = {r["name"]: r for r in pq.read_table(OUT / "beyond_shapes.parquet").to_pylist()}
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for i in range(len(vt["shape"])):
        coords[vt["shape"][i]].append([vt[f"x{k}"][i] for k in range(1, 9)])
    out, g2 = [], []

    three = sorted([s for s in spec if shapes[s]["dim"] == 3], key=lambda s: (shapes[s]["vertices"], s))
    for sid in three:
        s = shapes[sid]
        g, ringstr = s["constructions"][0].split(":")
        Mx = groups[g]["matrix"]
        Mx = np.array(json.loads(Mx) if isinstance(Mx, str) else Mx)
        N = np.linalg.cholesky(gram(Mx))
        ringed = [i for i, ch in enumerate(ringstr) if ch == "1"]
        free = [i for i, ch in enumerate(ringstr) if ch == "0"]
        X = np.array([row[:3] for row in coords[sid]], dtype=float)
        scale = float(np.linalg.norm(X, axis=1).max())
        dots = X @ N.T
        ok = np.all(dots[:, ringed] > 1e-8 * scale, axis=1)
        if free:
            ok &= np.all(np.abs(dots[:, free]) < 1e-8 * scale, axis=1)
        seed = int(np.flatnonzero(ok)[0])
        tree = cKDTree(X)
        a = float(tree.query(X, k=2)[0][:, 1].min())
        E = tree.query_pairs(a * (1 + 1e-6), output_type="ndarray")
        rec = build(s["name"], "catalogue", X, edges=E, ring=(N[ringed], seed))
        rec["id"] = sid
        out.append(rec)
        g2.append([s["name"], rec["lambda_2"], spec[sid]["lambda_2"], rec["P"], True])
    # no mirrors
    X = b.snub_cube()
    out.append(build("snub cube", "no mirrors", X))
    X, _ = b.snub_dodecahedron()
    out.append(build("snub dodecahedron", "no mirrors", X))
    cube = np.array([[x, y, z] for x in (1.0, -1.0) for y in (1.0, -1.0) for z in (1.0, -1.0)])
    tetra = cube[np.prod(cube, axis=1) > 0]
    T, O, I = b.rotations(tetra), b.rotations(cube), b.rotations(b.icosahedron())
    for gname, G, ref in (("T", T, "random orbit T #1"), ("O", O, "random orbit O #1"), ("I", I, "random orbit I #1"),
                          ("T_h", np.concatenate([T, -T]), "random orbit T_h #1")):
        x = rng.standard_normal(3)
        x /= np.linalg.norm(x)
        rec = build(f"random orbit of {gname}", "no mirrors", G @ x)
        out.append(rec)
        g2.append([rec["name"], rec["lambda_2"], bsh[ref]["lambda_2"], rec["P"], bsh[ref]["P"]])
    # products
    for nm, X, ref in (("triangular prism", b.prism(3), "prism 3"), ("pentagonal prism", b.prism(5), "prism 5"),
                       ("square antiprism", b.antiprism(4), "antiprism 4")):
        rec = build(nm, "products", X)
        out.append(rec)
        g2.append([nm, rec["lambda_2"], bsh[ref]["lambda_2"], rec["P"], bsh[ref]["P"]])
        if rec["status"] != bsh[ref]["rstar"]:
            g2.append([nm, "status", rec["status"], bsh[ref]["rstar"]])
    # Catalan solids
    dual_of = {"triakis tetrahedron": "3d-0004", "rhombic dodecahedron": "3d-0005", "rhombic triacontahedron": "3d-0011",
               "pentakis dodecahedron": "3d-0014"}
    for nm, sid in dual_of.items():
        Xp = np.array([row[:3] for row in coords[sid]], dtype=float)
        rec = build(nm, "Catalan", b.polar_dual(Xp - Xp.mean(axis=0)))
        out.append(rec)
        g2.append([nm, rec["lambda_2"], bsh[nm]["lambda_2"], rec["P"], bsh[nm]["P"]])
        want = {"same network": "convex copy", "different network": "folds faces"}.get(bsh[nm]["rstar"], bsh[nm]["rstar"])
        if rec["status"] != want:
            g2.append([nm, "status", rec["status"], bsh[nm]["rstar"]])
    # stars
    stars = []
    for sid, nm, cls, ref in (("3d-0006", "icosahedron corners at the 2nd distance", 2, "icosahedron class 2"),
                              ("3d-0007", "dodecahedron corners at the 4th distance", 4, "dodecahedron class 4")):
        X = np.array([row[:3] for row in coords[sid]], dtype=float)
        X -= X.mean(axis=0)
        Dm = squareform(pdist(X))
        vals = np.unique(np.round(Dm[np.triu_indices(len(X), 1)] / Dm.max(), 6))
        iu = np.triu_indices(len(X), 1)
        sel = np.abs(Dm[iu] / Dm.max() - vals[cls - 1]) < 1e-5
        rec = build(nm, "stars", X, edges=np.stack([iu[0][sel], iu[1][sel]], axis=1), star=True)
        out.append(rec)
        stars.append(rec)
        g2.append([nm, rec["lambda_2"], bsh[ref]["lambda_2"], rec["P"], bsh[ref]["P"]])
    for p, q in ((5, 2), (7, 2), (7, 3)):
        X = b.polygon(p)
        E = np.array([(k, (k + q) % p) for k in range(p)])
        rec = build(f"star polygon {{{p}/{q}}}", "stars", X, edges=E, star=True)
        out.append(rec)
        stars.append(rec)
        ref = f"{p}-gon class {q}"
        g2.append([rec["name"], rec["lambda_2"], bsh[ref]["lambda_2"], rec["P"], bsh[ref]["P"]])

    f_g1 = [[r["name"], r["status"], r["edge_spread_drawing"]] for r in stars
            if not (r["status"] == "convex twin" and r["edge_spread_drawing"] is not None and r["edge_spread_drawing"] < 1e-9)]
    f_g2 = [x for x in g2 if len(x) != 5 or not (abs(x[1] - x[2]) <= REL * max(1.0, x[2]) and x[3] == x[4])]
    cat = [r for r in out if r["group"] == "catalogue"]
    f_g3 = [[r["name"], r["ring_weights"]] for r in cat if not (r["ring_weights"] and (all(v > 1e-9 for v in r["ring_weights"])
                                                                                        or all(v < -1e-9 for v in r["ring_weights"])))]
    checks = [{"check": "G1", "statement": "star networks: lambda_2 draws the convex twin, all edges equal", "cases_checked": len(stars),
               "held": not f_g1, "failures": f_g1},
              {"check": "G2", "statement": "page numbers agree with the earlier data", "cases_checked": len(g2), "held": not f_g2, "failures": f_g2},
              {"check": "G3", "statement": "catalogue drawings: ring weights all of one sign", "cases_checked": len(cat), "held": not f_g3, "failures": f_g3}]
    (OUT / "drawings.json").write_text(json.dumps({"shapes": out, "checks": checks}, separators=(",", ":")))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:4])
    log("done")


if __name__ == "__main__":
    main()
