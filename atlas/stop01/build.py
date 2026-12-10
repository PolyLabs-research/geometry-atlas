"""Stop 1 build: classify the reflection groups, then make every Wythoff polytope.

  uv run python -m atlas.stop01.build

Writes data/coxeter/{groups,constructions,shapes,vertices}.parquet, groups.csv, build_log.json.
"""
import csv
import json
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.coxeter import (Group, affine_refs, classify, cluster_values, coords, count_reflections,
                           coxeter_data, eigen_kind, fingerprint, finite_refs, iso, orbit_size, order,
                           polygon_name, polygon_ref, ring_of, ring_string, schlafli)

OUT = Path("data/coxeter")
MAX_RANK, LMAX, POLY_RANK, P_MAX = 9, 7, 8, 12
DIRECT_CAP, VERTEX_CAP = 400_000, 5_000

# Names are labels from memory of the literature; every number beside them is computed here.
REGULAR_NAMES = {(3, 3): "tetrahedron", (4, 3): "cube", (3, 4): "octahedron", (5, 3): "dodecahedron",
                 (3, 5): "icosahedron", (3, 3, 3): "5-cell", (4, 3, 3): "tesseract", (3, 3, 4): "16-cell",
                 (3, 4, 3): "24-cell", (5, 3, 3): "120-cell", (3, 3, 5): "600-cell"}
NAMES_3D = {"A3:110": "truncated tetrahedron", "B3:110": "truncated cube", "B3:010": "cuboctahedron",
            "B3:011": "truncated octahedron", "B3:101": "rhombicuboctahedron", "B3:111": "truncated cuboctahedron",
            "H3:110": "truncated dodecahedron", "H3:010": "icosidodecahedron", "H3:011": "truncated icosahedron",
            "H3:101": "rhombicosidodecahedron", "H3:111": "truncated icosidodecahedron"}


def regular_name(sym):
    sym = tuple(sym)
    if len(sym) == 0:
        return "segment"
    if len(sym) == 1:
        return f"regular {sym[0]}-gon"
    if sym in REGULAR_NAMES:
        return REGULAR_NAMES[sym]
    n = len(sym) + 1
    if all(s == 3 for s in sym):
        return f"{n}-simplex"
    if sym[0] == 4 and all(s == 3 for s in sym[1:]):
        return f"{n}-cube"
    if sym[-1] == 4 and all(s == 3 for s in sym[:-1]):
        return f"{n}-orthoplex"
    return None


def edges(M):
    n = len(M)
    return [[i + 1, j + 1, int(M[i][j])] for i in range(n) for j in range(i + 1, n) if M[i][j] > 2]


def write(rows, path):
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    log, t0 = {}, time.time()

    # ---- 1. classification
    cls = classify(max_rank=MAX_RANK, lmax=LMAX)
    log["tested_per_rank"] = cls["tested"]
    log["raw_hits_per_rank"] = cls["raw_hits"]
    log["classify_seconds"] = round(time.time() - t0, 1)

    rows, finite = [], []  # finite: (name, M in reference node order)
    for r in range(1, MAX_RANK + 1):
        refs = finite_refs(r) if r != 2 else {polygon_name(p): polygon_ref(p) for p in range(3, LMAX + 1)}
        for k, M in enumerate(cls["finite"][r]):
            name = next((nm for nm, R in refs.items() if iso(M, R) is not None), None)
            finite.append((name or f"?F{r}-{k}", refs[name] if name else M, r, True))
        arefs = affine_refs(r)
        for k, M in enumerate(cls["affine"][r]):
            name = next((nm for nm, R in arefs.items() if iso(M, R) is not None), None)
            Mx = arefs[name] if name else M
            rows.append({"group": name or f"?flat{r}-{k}", "kind": "flat", "rank": r, "space": f"flat {r - 1}-space",
                         "in_tested_range": True, "edges": json.dumps(edges(Mx)), "matrix": json.dumps(Mx.tolist()),
                         "eigen_check": eigen_kind(Mx)})
        for k, M in enumerate(cls["lanner"][r]):
            rows.append({"group": f"L{r}-{k + 1}", "kind": "hyperbolic compact", "rank": r,
                         "space": f"hyperbolic {r - 1}-space", "in_tested_range": True,
                         "edges": json.dumps(edges(M)), "matrix": json.dumps(M.tolist()), "eigen_check": eigen_kind(M)})
    for p in range(LMAX + 1, P_MAX + 1):  # polygon groups beyond the tested labels: finite for every p
        finite.append((polygon_name(p), polygon_ref(p), 2, False))

    t1 = time.time()
    for name, M, r, in_range in finite:
        cd = coxeter_data(M)
        o1 = order(M)
        o3 = orbit_size(M, range(r), cap=DIRECT_CAP) if o1 <= DIRECT_CAP else None
        nref = count_reflections(M)
        labs = {int(x) for x in M[np.triu_indices(r, 1)]}
        rows.append({"group": name, "kind": "finite", "rank": r, "space": f"sphere in {r}-space",
                     "in_tested_range": in_range, "edges": json.dumps(edges(M)), "matrix": json.dumps(M.tolist()),
                     "eigen_check": eigen_kind(M), "order": o1, "order_from_degrees": cd["order_from_degrees"],
                     "order_direct": o3, "coxeter_number": cd["h"], "degrees": cd["degrees"],
                     "exponents": cd["exponents"], "reflections": nref,
                     "crystallographic": labs <= {2, 3, 4, 6}, "contains_minus_one": all(d % 2 == 0 for d in cd["degrees"]),
                     "number_ring": ring_of(M) or "float"})
    log["group_seconds"] = round(time.time() - t1, 1)
    order_key = {"finite": 0, "flat": 1, "hyperbolic compact": 2}
    rows.sort(key=lambda x: (order_key[x["kind"]], x["rank"], x["group"]))
    write(rows, OUT / "groups.parquet")
    cols = ["group", "kind", "rank", "space", "in_tested_range", "order", "order_from_degrees", "order_direct",
            "coxeter_number", "degrees", "exponents", "reflections", "crystallographic", "contains_minus_one",
            "number_ring", "eigen_check", "edges"]
    with open(OUT / "groups.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for x in rows:
            w.writerow({k: (json.dumps(x[k]) if isinstance(x.get(k), list) else x.get(k)) for k in cols})

    # ---- 2. Wythoff polytopes
    t2 = time.time()
    groups = [Group(name, M) for name, M, r, _ in finite if r <= POLY_RANK]
    groups.sort(key=lambda g: (g.n, g.name))
    for g in groups:
        for R in range(1, g.full + 1):
            g.node(g.full, R)
    cid, min_gap = cluster_values([nd["r2"] for g in groups for nd in g._node.values()])
    log["circumradius_min_gap_between_clusters"] = min_gap
    memo, cons = {}, []
    for g in groups:
        for R in range(1, g.full + 1):
            f = g.fvector(R)[:-1]
            nd = g.node(g.full, R)
            agg = {}
            for K2, R2, cnt in nd["facets"]:
                fp = fingerprint(g, K2, R2, cid, memo)
                a = agg.setdefault(fp, {"count": 0, "vertices": g.node(K2, R2)["V"], "fingerprint": fp})
                a["count"] += cnt
            sym = schlafli(g.M, R)
            euler = sum((-1) ** k * x for k, x in enumerate(f))
            cons.append({"construction": f"{g.name}:{ring_string(g.n, R)}", "group": g.name, "dim": g.n,
                         "rings": ring_string(g.n, R), "group_order": g.order(g.full), "f_vector": f,
                         "vertices": f[0], "edges": f[1] if g.n > 1 else None, "facets": f[-1],
                         "vertex_degree": (2 * f[1] // f[0]) if g.n > 1 else None,
                         "circumradius": float(np.sqrt(nd["r2"]) / 2), "euler_sum": euler,
                         "euler_ok": euler == 1 - (-1) ** g.n, "schlafli": sym,
                         "fingerprint": fingerprint(g, g.full, R, cid, memo),
                         "facet_types": sorted(agg.values(), key=lambda a: (a["vertices"], a["fingerprint"]))})
    by_fp = {}
    for c in cons:
        by_fp.setdefault(c["fingerprint"], []).append(c)
    shapes = sorted(by_fp.values(), key=lambda cs: (cs[0]["dim"], cs[0]["vertices"], cs[0]["f_vector"], cs[0]["fingerprint"]))
    counter, shape_rows, fp_to_id = {}, [], {}
    for cs in shapes:
        d = cs[0]["dim"]
        counter[d] = counter.get(d, 0) + 1
        sid = f"{d}d-{counter[d]:04d}"
        fp_to_id[cs[0]["fingerprint"]] = sid
        sym = next((c["schlafli"] for c in cs if c["schlafli"] is not None), None)
        if d == 2:
            sym = [cs[0]["vertices"]]
        name = regular_name(sym) if sym is not None else next((NAMES_3D[c["construction"]] for c in cs if c["construction"] in NAMES_3D), None)
        shape_rows.append({"shape": sid, "dim": d, "f_vector": cs[0]["f_vector"], "vertices": cs[0]["vertices"],
                           "circumradius": cs[0]["circumradius"], "regular": sym is not None, "schlafli": sym,
                           "name": name, "n_constructions": len(cs), "constructions": [c["construction"] for c in cs],
                           "groups": sorted({c["group"] for c in cs}),
                           "largest_constructing_group_order": max(c["group_order"] for c in cs),
                           "fingerprint": cs[0]["fingerprint"]})
    for c in cons:
        c["shape"] = fp_to_id[c["fingerprint"]]
        for a in c["facet_types"]:
            a["shape"] = fp_to_id.get(a["fingerprint"])
        c["facet_types"] = json.dumps(c["facet_types"])
    write(cons, OUT / "constructions.parquet")
    write(shape_rows, OUT / "shapes.parquet")
    log["wythoff_seconds"] = round(time.time() - t2, 1)

    # ---- 3. vertex coordinates of the smaller shapes (edge length 2)
    t3 = time.time()
    Mof = {g.name: g for g in groups}
    vrows = {"shape": [], "i": []} | {f"x{k + 1}": [] for k in range(POLY_RANK)}
    for s in shape_rows:
        if s["vertices"] > VERTEX_CAP:
            continue
        gname, rings = s["constructions"][0].split(":")
        X = coords(Mof[gname].M, [i for i, ch in enumerate(rings) if ch == "1"])
        assert len(X) == s["vertices"], (s["shape"], len(X))
        vrows["shape"] += [s["shape"]] * len(X)
        vrows["i"] += list(range(len(X)))
        for k in range(POLY_RANK):
            vrows[f"x{k + 1}"] += (X[:, k].tolist() if k < X.shape[1] else [None] * len(X))
    pq.write_table(pa.table(vrows), OUT / "vertices.parquet", compression="zstd")
    log["vertex_rows"] = len(vrows["i"])
    log["vertex_seconds"] = round(time.time() - t3, 1)
    log["counts"] = {"group_rows": len(rows), "constructions": len(cons), "shapes": len(shape_rows)}
    log["total_seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
