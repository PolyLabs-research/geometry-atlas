"""Stop 2 build: Cartan matrices, root systems, representations, compact groups, real forms.

  uv run python -m atlas.stop02.build

Reads stop 1's tables (data/coxeter) for the joins. Writes data/lie/*.parquet and build_log.json.
"""
import json
import time
from math import factorial
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas import coxeter
from atlas.lie import (Centre, RootSystem, automorphisms, cartan_ref, classify_cartan, det, finite_names,
                       fixed_subalgebra, involution_classes, iso, name_finite, null_vector, so_index, so_type,
                       to_weight, transpose)

OUT, S1 = Path("data/lie"), Path("data/coxeter")
MAX_RANK, ALG_RANK = 9, 8


def write(rows, path):
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coxeter_matrix(A):
    """Stop 1's kind of diagram for a Cartan matrix, or None if some pair has product 4 (label infinity)."""
    lab = {0: 2, 1: 3, 2: 4, 3: 6}
    n = len(A)
    M = np.full((n, n), 2, dtype=np.int64)
    np.fill_diagonal(M, 1)
    for i in range(n):
        for j in range(i + 1, n):
            p = A[i][j] * A[j][i]
            if p not in lab:
                return None
            M[i, j] = M[j, i] = lab[p]
    return M


def twisted_name(base, how):
    """Kac's name for the diagram made from `base` by adding minus the (twice) highest short root,
    with the order r and the big algebra it belongs to. This table is from memory; S1 tests it."""
    fam, n = base[0], int(base[1:])
    if how == "minus twice the highest short root":      # base B_n, or A1 read as B1
        return f"A{2 * n}^(2)", 2, f"A{2 * n}"
    if fam == "B":
        return f"D{n + 1}^(2)", 2, (f"D{n + 1}" if n + 1 >= 4 else "A3")
    if fam == "C":
        return f"A{2 * n - 1}^(2)", 2, f"A{2 * n - 1}"
    if fam == "F":
        return "E6^(2)", 2, "E6"
    if fam == "G":
        return "D4^(3)", 3, "D4"
    raise ValueError(base)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    log, t0 = {}, time.time()
    s1_groups = pq.read_table(S1 / "groups.parquet").to_pylist()
    s1_mat = {g["group"]: np.array(json.loads(g["matrix"])) for g in s1_groups if g["kind"] in ("finite", "flat")}
    s1_fin = {g["group"]: g for g in s1_groups if g["kind"] == "finite"}
    s1_vertices = {c["construction"]: c["vertices"] for c in pq.read_table(S1 / "constructions.parquet").to_pylist()}

    def s1_match(A):
        M = coxeter_matrix(A)
        if M is None:
            return None, None
        for name, X in s1_mat.items():
            if len(X) == len(M):
                p = coxeter.iso(M, X)
                if p is not None:
                    return name, p
        return None, None

    # ---- 1. the search
    cls = classify_cartan(MAX_RANK)
    log["search"] = cls["stats"]
    log["search_seconds"] = round(time.time() - t0, 1)

    # ---- 2. root systems of the finite types
    systems = {}
    for r in range(1, MAX_RANK + 1):
        for nm in finite_names(r):
            systems[nm] = RootSystem(nm, cartan_ref(nm))

    def system(name):  # big algebras of the twisted diagrams can have rank above 9
        if name not in systems:
            systems[name] = RootSystem(name, cartan_ref(name))
        return systems[name]

    # ---- 3. affine references, built from the finite root systems
    refs = {}  # name -> dict
    for r in range(1, MAX_RANK):
        for nm in finite_names(r):
            rs = systems[nm]
            refs[f"{nm}^(1)"] = {"matrix": rs.extend(rs.highest), "base": nm, "added": "minus the highest root",
                                 "order": 1, "big": nm, "gamma": rs.highest}
            if rs.short != rs.long:
                tn, order, big = twisted_name(nm, "minus the highest short root")
                refs[tn] = {"matrix": rs.extend(rs.highest_short), "base": nm, "added": "minus the highest short root",
                            "order": order, "big": big, "gamma": rs.highest_short}
            if nm[0] == "B" or nm == "A1":
                g = tuple(2 * x for x in rs.highest_short)
                tn, order, big = twisted_name(nm if nm != "A1" else "B1", "minus twice the highest short root")
                refs[tn] = {"matrix": rs.extend(g), "base": nm, "added": "minus twice the highest short root",
                            "order": order, "big": big, "gamma": g}
    for name, ref in refs.items():
        M = ref["matrix"]
        ref["marks"] = null_vector(transpose(M))
        ref["comarks"] = null_vector(M)
        if ref["order"] > 1:
            base, big = systems[ref["base"]], system(ref["big"])
            rep_dim = base.dim_rep(to_weight(base.A, ref["gamma"]))
            ref["rep_dim"] = rep_dim
            ref["dim_check"] = big.dim - base.dim == (ref["order"] - 1) * rep_dim
            ref["comark_check"] = sum(ref["comarks"]) == big.h_dual
        else:
            assert ref["marks"] == [1] + list(systems[ref["base"]].highest)

    # ---- 4. cartan table
    rows, found_affine = [], {}
    for r in range(1, MAX_RANK + 1):
        for M in cls["finite"][r]:
            nm = name_finite(M)
            A = cartan_ref(nm) if nm else M
            cg, _ = s1_match(A)
            rows.append({"name": nm or f"?finite{r}", "kind": "finite", "nodes": r, "matrix": json.dumps(A),
                         "determinant": det(A), "symmetries": len(automorphisms(A)), "transpose": name_finite(transpose(A)),
                         "coxeter_group": cg})
        for M in cls["affine"][r]:
            nm = next((k for k, ref in refs.items() if len(ref["matrix"]) == r and iso(M, ref["matrix"]) is not None), None)
            ref = refs.get(nm)
            A = ref["matrix"] if ref else M
            cg, _ = s1_match(A)
            tr = next((k for k, x in refs.items() if len(x["matrix"]) == r and iso(transpose(A), x["matrix"]) is not None), None)
            row = {"name": nm or f"?affine{r}", "kind": "affine", "nodes": r, "matrix": json.dumps(A), "determinant": det(A),
                   "symmetries": len(automorphisms(A)), "transpose": tr, "coxeter_group": cg}
            if ref:
                found_affine[nm] = True
                row |= {"base": ref["base"], "added": ref["added"], "order": ref["order"], "big_algebra": ref["big"],
                        "marks": ref["marks"], "comarks": ref["comarks"], "dim_check": ref.get("dim_check"),
                        "comark_check": ref.get("comark_check"), "added_rep_dim": ref.get("rep_dim")}
            rows.append(row)
    log["affine_refs_built"] = len(refs)
    log["affine_refs_not_found_by_search"] = sorted(k for k in refs if k not in found_affine)
    rows.sort(key=lambda x: (x["kind"] != "finite", x["nodes"], x["name"]))
    # every row gets every column: the Parquet writer takes its columns from the first row only
    cols = ["name", "kind", "nodes", "matrix", "determinant", "symmetries", "transpose", "coxeter_group", "base", "added",
            "order", "big_algebra", "marks", "comarks", "dim_check", "comark_check", "added_rep_dim"]
    rows = [{k: r.get(k) for k in cols} for r in rows]
    pq.write_table(pa.Table.from_pylist(rows, schema=pa.schema([
        ("name", pa.string()), ("kind", pa.string()), ("nodes", pa.int64()), ("matrix", pa.string()),
        ("determinant", pa.int64()), ("symmetries", pa.int64()), ("transpose", pa.string()), ("coxeter_group", pa.string()),
        ("base", pa.string()), ("added", pa.string()), ("order", pa.int64()), ("big_algebra", pa.string()),
        ("marks", pa.list_(pa.int64())), ("comarks", pa.list_(pa.int64())), ("dim_check", pa.bool_()),
        ("comark_check", pa.bool_()), ("added_rep_dim", pa.int64())])), OUT / "cartan.parquet", compression="zstd")

    # ---- 5. algebras, roots, representations, compact groups
    alg, root_rows, rep_rows, grp_rows = [], [], [], []
    types = [nm for r in range(1, ALG_RANK + 1) for nm in finite_names(r)]
    for nm in types:
        rs = systems[nm]
        n = rs.n
        cen = Centre(rs.A)
        cg, perm = s1_match(rs.A)
        s1 = s1_fin[cg]
        prod = 1
        for m in rs.highest:
            prod *= m
        degrees = [e + 1 for e in rs.exponents]
        alg.append({"algebra": nm, "rank": n, "dimension": rs.dim, "roots": len(rs.roots), "positive_roots": len(rs.pos),
                    "short_roots": sum(1 for x in rs.roots if rs.norm[x] == rs.short) if rs.short != rs.long else None,
                    "long_roots": sum(1 for x in rs.roots if rs.norm[x] == rs.long) if rs.short != rs.long else None,
                    "simply_laced": rs.short == rs.long, "highest_root": list(rs.highest),
                    "highest_short_root": list(rs.highest_short), "comarks": rs.comarks,
                    "coxeter_number": rs.h, "dual_coxeter_number": rs.h_dual, "exponents": rs.exponents, "degrees": degrees,
                    "det_cartan": cen.order, "centre": cen.structure(), "diagram_symmetries": len(cen.auts),
                    "transpose": name_finite(transpose(rs.A)), "coxeter_group": cg, "weyl_order": s1["order"],
                    "weyl_order_from_roots": factorial(n) * prod * cen.order, "stop1_exponents": s1["exponents"],
                    "stop1_reflections": s1["reflections"], "cohomology_degrees": [2 * d - 1 for d in degrees],
                    "adjoint_dim_by_weyl": rs.dim_rep(to_weight(rs.A, rs.highest)), "cartan": json.dumps(rs.A)})
        for i, x in enumerate(rs.roots):
            root_rows.append({"algebra": nm, "i": i} | {f"c{k + 1}": (x[k] if k < n else None) for k in range(ALG_RANK)}
                             | {"height": sum(x), "positive": sum(x) > 0, "norm2": rs.norm[x], "long": rs.norm[x] == rs.long})
        for k in range(n):
            rings = ["0"] * n
            rings[perm[k]] = "1"
            v = s1_vertices[f"{cg}:{''.join(rings)}"]
            d = rs.dim_rep([int(i == k) for i in range(n)])
            rep_rows.append({"algebra": nm, "node": k + 1, "dimension": d, "weyl_orbit": v, "minuscule": d == v,
                             "stop1_construction": f"{cg}:{''.join(rings)}"})
        fam = nm[0]
        for H, orb in cen.subgroup_orbits():
            d = len(H)
            if fam == "A":
                label = f"SU({n + 1})" if d == 1 else (f"PSU({n + 1})" if d == n + 1 else f"SU({n + 1})/Z{d}")
            elif fam == "B":
                label = f"Spin({2 * n + 1})" if d == 1 else f"SO({2 * n + 1})"
            elif fam == "C":
                label = f"Sp({n})" if d == 1 else f"PSp({n})"
            elif fam == "D":
                label = {1: f"Spin({2 * n})", 4: f"PSO({2 * n})"}.get(d) or (f"SemiSpin({2 * n})" if orb == 2 else f"SO({2 * n})")
            else:
                label = nm if d == 1 else f"{nm}/Z{d} (adjoint)"
            grp_rows.append({"algebra": nm, "label": label, "dimension": rs.dim, "rank": n, "fundamental_group": cen.sub_structure(H),
                             "fundamental_group_order": d, "centre": cen.structure(quotient_by=H),
                             "simply_connected": d == 1, "adjoint": d == cen.order, "subgroups_in_orbit": orb})
    write(alg, OUT / "algebras.parquet")
    write(root_rows, OUT / "roots.parquet")
    write(rep_rows, OUT / "fundamental_reps.parquet")
    write(grp_rows, OUT / "compact_groups.parquet")

    # ---- 6. real forms
    twisted2 = {ref["big"]: (name, ref) for name, ref in refs.items() if ref["order"] == 2}
    dims = {nm: systems[nm].dim for nm in systems}
    forms = []
    for nm in types:
        rs = systems[nm]
        todo = [("inner", f"{nm}^(1)", refs[f"{nm}^(1)"], 1)]
        if nm in twisted2:
            todo.append(("outer", twisted2[nm][0], twisted2[nm][1], 2))
        for kind, dname, ref, r in todo:
            for removed in involution_classes(ref["matrix"], ref["marks"], r):
                parts, centre = fixed_subalgebra(ref["matrix"], removed)
                dk = sum(dims[p] for p in parts) + centre
                N = so_index(nm)
                sphere = N - 1 if N and (parts, centre) == so_type(N - 1) else None
                if sphere is not None:
                    assert rs.dim - dk == sphere
                forms.append({"algebra": nm, "kind": kind, "affine_diagram": dname, "nodes_removed": [i for i in removed],
                              "fixed": "+".join(parts + (["T1"] if centre else [])), "fixed_parts": parts, "centre_dim": centre,
                              "dim_fixed": dk, "dim_space": rs.dim - dk, "hermitian": centre == 1,
                              "split": dk == len(rs.pos), "sphere_dim": sphere})
    write(forms, OUT / "real_forms.parquet")
    log["counts"] = {"cartan_rows": len(rows), "algebras": len(alg), "roots": len(root_rows), "fundamental_reps": len(rep_rows),
                     "compact_groups": len(grp_rows), "real_forms": len(forms)}
    log["total_seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log["counts"]), log["total_seconds"], "s;", "refs not found:", log["affine_refs_not_found_by_search"])


if __name__ == "__main__":
    main()
