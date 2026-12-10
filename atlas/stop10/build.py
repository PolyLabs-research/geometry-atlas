"""Stop 10 build: homology of spaces made from shapes of earlier stops.

  uv run python -m atlas.stop10.build

Reads data/coxeter, data/lie, data/combinatorics, data/special. Writes data/topology/*.parquet.
"""
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import ConvexHull

from atlas.topology import (abelianisation, antipodal_mod2, antipode, betti_mod_p, binary_icosahedral, containment,
                            faces_by_dimension, faces_of_simplices, generated, group_name, homology,
                            multiplication_table, quotient_boundaries, subgroup_classes, surface_mod2)

OUT = Path("data/topology")
FACE_CAP = 20000                                                     # shapes with more faces in total are left out

GROUP_LABEL = {1: "trivial", 2: "cyclic of order 2", 3: "cyclic of order 3", 4: "cyclic of order 4", 5: "cyclic of order 5",
               6: "cyclic of order 6", 8: "quaternion group", 10: "cyclic of order 10", 12: "binary dihedral of order 12",
               20: "binary dihedral of order 20", 24: "binary tetrahedral", 120: "binary icosahedral"}
SPACE_LABEL = {1: "3-sphere", 2: "real projective 3-space", 3: "lens space L(3,1)", 4: "lens space L(4,1)", 5: "lens space L(5,1)",
               6: "lens space L(6,1)", 8: "quaternionic space (flags in real 3-space)", 10: "lens space L(10,1)",
               12: "prism space", 20: "prism space", 24: "tetrahedral space", 120: "Poincare homology sphere"}


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def projective_rule(m):
    """Whole-number homology of real projective space of dimension m, as names by degree (from memory)."""
    out = ["Z"]
    for k in range(1, m + 1):
        out.append(("Z" if m % 2 else "0") if k == m else ("Z2" if k % 2 else "0"))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    load = lambda p: pq.read_table(p).to_pylist()
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    vt = pq.read_table("data/coxeter/vertices.parquet")
    vshape = np.array(vt.column("shape").to_pylist())
    vcols = [vt.column(f"x{i + 1}").to_numpy(zero_copy_only=False) for i in range(8)]
    order_in_file = {}
    for i, s in enumerate(vshape.tolist()):
        order_in_file.setdefault(s, [i, i])[1] = i

    def coords(shape):
        a, b = order_in_file[shape]
        assert (vshape[a:b + 1] == shape).all()
        return np.column_stack([vcols[i][a:b + 1] for i in range(shapes[shape]["dim"])]).astype(float)

    log = {}

    # ---- 1. the 120 quaternions and the 600-cell
    Q = binary_icosahedral()
    T = multiplication_table(Q)
    closed = bool((T >= 0).all())
    e = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    inv = [int(np.where(T[i] == e)[0][0]) for i in range(len(Q))]
    orders = [len(generated(T, [g], e)) for g in range(len(Q))]
    top = sorted({tuple(sorted(map(int, s))) for s in ConvexHull(Q).simplices})
    simp = faces_of_simplices(top)
    cell600 = next(s for s in shapes.values() if s["schlafli"] == [3, 3, 5])
    X1 = coords(cell600["shape"])
    angles = lambda X: np.sort(np.round((X / np.linalg.norm(X, axis=1)[:, None]) @ (X / np.linalg.norm(X, axis=1)[:, None]).T, 6).ravel())
    log["quaternions"] = {"count": len(Q), "closed": closed, "associative_sample": bool((T[T[:, :20][:, :, None], np.arange(120)[None, None, :]] ==
                          T[np.arange(120)[:, None, None], T[:20][None, :, :]]).all()),
                          "hull_faces": [len(x) for x in simp], "stop1_600_cell": cell600["shape"], "stop1_f_vector": cell600["f_vector"],
                          "same_mutual_angles_as_stop1_vertices": bool(np.array_equal(angles(Q), angles(X1))),
                          "element_orders": dict(sorted(Counter(orders).items()))}
    write([{"element": i, "a": float(Q[i, 0]), "b": float(Q[i, 1]), "c": float(Q[i, 2]), "d": float(Q[i, 3]), "order": orders[i],
            "inverse": inv[i], "products": [int(x) for x in T[i]]} for i in range(len(Q))], OUT / "binary_icosahedral.parquet")
    print(f"  group: closed {closed}, faces {[len(x) for x in simp]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. one subgroup of each kind, its quotient of the 3-sphere
    classes, n_subgroups = subgroup_classes(T, e)
    log["subgroups"] = {"generated_by_at_most_two_elements": n_subgroups, "classes": len(classes)}
    srows, brows = [], []
    for H, class_size in classes:
        members = sorted(H)
        cells, D = quotient_boundaries(simp, [T[g] for g in members])
        hom = homology(cells, D)
        ab, abelian = abelianisation(T, H, e)
        modp = {p: betti_mod_p(cells, D, p) for p in (2, 3, 5)}
        implied = {p: [hom[k][0] + sum(1 for t in hom[k][1] if t % p == 0) + (sum(1 for t in hom[k - 1][1] if t % p == 0) if k else 0)
                       for k in range(4)] for p in (2, 3, 5)}
        n = len(H)
        srows.append({"subgroup_order": n, "conjugate_subgroups": class_size, "group_label": GROUP_LABEL.get(n, ""), "space_label": SPACE_LABEL.get(n, ""),
                      "abelian": abelian, "cyclic": max(orders[g] for g in members) == n,
                      "element_orders": json.dumps(dict(sorted(Counter(orders[g] for g in members).items()))),
                      "elements": members, "cells": cells, "euler_characteristic": cells[0] - cells[1] + cells[2] - cells[3],
                      "H0": group_name(*hom[0]), "H1": group_name(*hom[1]), "H2": group_name(*hom[2]), "H3": group_name(*hom[3]),
                      "h1_invariant_factors": hom[1][1], "h1_free_rank": hom[1][0], "subgroup_made_abelian": ab,
                      "betti_mod_2": modp[2], "betti_mod_3": modp[3], "betti_mod_5": modp[5],
                      "implied_mod_2": implied[2], "implied_mod_3": implied[3], "implied_mod_5": implied[5],
                      "homology_of_the_3_sphere": [group_name(*h) for h in hom] == ["Z", "0", "0", "Z"]})
        for k, (rows, _) in enumerate(D, start=1):
            for i, r in enumerate(rows):
                for c, v in sorted(r.items()):
                    brows.append({"subgroup_order": n, "k": k, "cell_below": i, "cell": c, "coefficient": v})
        print(f"  order {n:3d}: cells {cells}, homology {[group_name(*h) for h in hom]}, made abelian {ab} [{time.time() - t0:.0f}s]", flush=True)
    write(srows, OUT / "spherical_spaces.parquet")
    write(brows, OUT / "spherical_boundaries.parquet")

    # ---- 3. polytope surfaces mod 2; antipodal quotients mod 2 and, for simplicial shapes, over the whole numbers
    chosen = sorted((s for s in shapes.values() if s["shape"] in order_in_file and s["dim"] >= 2 and sum(s["f_vector"]) <= FACE_CAP),
                    key=lambda s: (s["dim"], s["shape"]))
    prow = []
    for s in chosen:
        t1 = time.time()
        X = coords(s["shape"])
        d = s["dim"]
        faces = faces_by_dimension(X)
        inside = containment(faces, len(X))
        perm = antipode(X)
        simplicial = all(len(f) == d for f in faces[-1])
        row = {"shape": s["shape"], "name": s["name"], "dim": d, "surface_dim": d - 1, "f_vector": [len(f) for f in faces],
               "f_vector_matches_stop1": [len(f) for f in faces] == s["f_vector"], "betti_mod_2": surface_mod2(faces, inside),
               "centrally_symmetric": perm is not None, "all_faces_simplices": simplicial,
               "quotient_cells": None, "quotient_betti_mod_2": None, "quotient_homology": None, "quotient_matches_projective_space": None}
        if perm is not None:
            row["quotient_cells"], row["quotient_betti_mod_2"] = antipodal_mod2(faces, inside, perm)
            if simplicial:
                cells, D = quotient_boundaries(faces, [list(range(len(X))), perm])
                assert cells == row["quotient_cells"]
                row["quotient_homology"] = [group_name(*h) for h in homology(cells, D)]
                row["quotient_matches_projective_space"] = row["quotient_homology"] == projective_rule(d - 1)
        row["seconds"] = round(time.time() - t1, 2)
        prow.append(row)
        if row["seconds"] > 5:
            print(f"    {s['shape']} ({sum(s['f_vector']):,} faces) took {row['seconds']} s", flush=True)
    write(prow, OUT / "polytope_surfaces.parquet")
    log["surfaces"] = {"shapes": len(prow), "by_dimension": dict(sorted(Counter(r["dim"] for r in prow).items())),
                       "centrally_symmetric": sum(r["centrally_symmetric"] for r in prow),
                       "simplicial_and_symmetric": sum(1 for r in prow if r["quotient_homology"] is not None), "face_cap": FACE_CAP,
                       "largest_face_count": max(sum(r["f_vector"]) for r in prow)}
    print(f"  surfaces: {log['surfaces']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. compact Lie groups: Betti numbers from the degrees of stop 2
    algebras = load("data/lie/algebras.parquet")
    compact = load("data/lie/compact_groups.parquet")
    lrows = []
    for a in algebras:
        poly = [1]
        for dg in a["degrees"]:
            poly = poly_mul(poly, [1] + [0] * (2 * dg - 2) + [1])
        lrows.append({"algebra": a["algebra"], "rank": a["rank"], "dimension": a["dimension"], "sphere_dimensions": [2 * dg - 1 for dg in a["degrees"]],
                      "matches_stop2_cohomology_degrees": sorted(2 * dg - 1 for dg in a["degrees"]) == sorted(a["cohomology_degrees"]),
                      "betti": poly, "total": sum(poly), "top_degree": len(poly) - 1, "symmetric": poly == poly[::-1],
                      "b1": poly[1], "b2": poly[2], "b3": poly[3], "euler_characteristic": sum((-1) ** k * b for k, b in enumerate(poly)),
                      "largest_betti": max(poly)})
    write(lrows, OUT / "lie_group_betti.parquet")
    sphere = next(r for r in srows if r["subgroup_order"] == 1)
    rp3 = next(r for r in srows if r["subgroup_order"] == 2)
    so3 = next(c for c in compact if c["algebra"] == "A1" and c["adjoint"])
    log["a1_join"] = {"betti_from_degrees": lrows[0]["betti"], "computed_3_sphere": [sphere[f"H{k}"] for k in range(4)],
                      "h1_of_quotient_by_order_2": rp3["H1"], "stop2_group": so3["label"], "stop2_fundamental_group": so3["fundamental_group"]}

    # ---- 5. flag manifolds: Betti numbers in even degrees = number of Weyl group elements of each length
    stats = {g["group"]: g for g in load("data/combinatorics/coxeter_statistics.parquet")}
    frows = []
    for a in algebras:
        poly = [1]
        for dg in a["degrees"]:
            poly = poly_mul(poly, [1] * dg)
        st = stats.get(a["coxeter_group"])
        frows.append({"algebra": a["algebra"], "weyl_group": a["coxeter_group"], "complex_dimension": a["positive_roots"], "real_dimension": 2 * a["positive_roots"],
                      "betti_even_degrees": poly, "euler_characteristic": sum(poly), "weyl_order": a["weyl_order"],
                      "total_is_weyl_order": sum(poly) == a["weyl_order"], "symmetric": poly == poly[::-1], "top_is_positive_roots": len(poly) - 1 == a["positive_roots"],
                      "in_stop5": st is not None, "equals_stop5_direct_count": None if st is None else st["length_counts"] == poly})
    write(frows, OUT / "flag_manifolds.parquet")

    # ---- 6. Grassmannians: Betti numbers in even degrees = partitions in a box (stop 6)
    lines = {r["dim"]: r["quotient_betti_mod_2"] for r in prow if r["name"] and r["name"].endswith("orthoplex") or r["name"] in ("octahedron", "16-cell")}
    grows = []
    for g in load("data/special/gaussian_binomials.parquet"):
        c = g["box_partition_counts"]
        grows.append({"n": g["n"], "k": g["k"], "complex_dimension": g["k"] * (g["n"] - g["k"]), "betti_even_degrees": c,
                      "equals_gaussian_coefficients": c == g["coefficients"], "euler_characteristic": sum(c), "binomial": g["binomial"],
                      "symmetric": c == c[::-1], "real_case_mod_2_betti": c,
                      "computed_mod_2_of_orthoplex_quotient": lines.get(g["n"]) if g["k"] == 1 else None})
    write(grows, OUT / "grassmannians.parquet")
    flags3 = next(r for r in srows if r["subgroup_order"] == 8)
    log["real_flags_join"] = {"computed_mod_2": flags3["betti_mod_2"], "stop5_A2_length_counts": stats["A2"]["length_counts"]}
    log["orthoplex_dimensions_joined"] = sorted(lines)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
