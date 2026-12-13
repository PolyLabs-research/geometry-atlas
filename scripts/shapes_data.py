"""The hub shapes: a passport per shape, Coxeter-plane pictures, and the checks of docs/shapes/predictions.md.

Reads only files already in the repository (stop 1's catalogue and every stop's tables). Writes data/shapes/.
Run: uv run python scripts/shapes_data.py   (single process, a few seconds)
"""

from __future__ import annotations

import json
import re
import sys
from collections import deque
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from atlas.coxeter import coords, gram  # noqa: E402

OUT = ROOT / "data/shapes"
NOT_HUBS = {"8d-0011": "E8's 240-corner shape (Gosset 4_21)", "3d-0009": "permutohedron of 4 things",
            "4d-0019": "permutohedron of 5 things", "5d-0045": "permutohedron of 6 things"}
SKIP_DIRS = {"expected", "shapes", "collection", "education", "msc", "sources", "history"}
ID = re.compile(r"^\dd-\d{4}$")
ID_COLS = ["shape", "stop1_shape", "stop1_shape_id", "shell_shape"]
NAME_COLS = ["solid", "graph", "polytope", "die", "name"]
# E8 the shape is also E8 the root system, lattice, group and algebra; most stops stored it under that name.
E8_COLS = ["lattice", "algebra", "group", "singularity", "finite_type", "stop2_type", "lattice_type",
           "coxeter_group", "weyl_group", "name", "label"]
NOT_SHAPE = {"seconds", "i"}  # run times and row numbers are not properties of a shape


def stop_of_dir() -> dict[str, int]:
    out = {}
    for j in sorted(ROOT.glob("atlas/stop*/judge.py")):
        m = re.search(r'OUT = Path\("data/([^"]+)"\)', j.read_text())
        if m:
            out[m.group(1)] = int(j.parent.name[4:])
    return out


def areas() -> dict[int, tuple[str, str]]:
    rows = {}
    for line in (ROOT / "docs/route.md").read_text().splitlines():
        m = re.match(r"\| (\d+) \| (\d\d) \| ([^|]+?) \|", line)
        if m:
            rows[int(m.group(1))] = (m.group(2), m.group(3).strip())
    return {k: rows[k] if k <= 5 else rows[k + 1] for k in range(1, 62)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    cons = {r["construction"]: r for r in pq.read_table(ROOT / "data/coxeter/constructions.parquet").to_pylist()}

    regular = [k for k, r in shapes.items() if r["regular"] and 3 <= r["dim"] <= 8]
    targets = sorted(regular) + sorted(NOT_HUBS)
    assert len(regular) == 23, len(regular)
    label = {k: (shapes[k]["name"] or NOT_HUBS[k]) for k in targets}
    by_name = {shapes[k]["name"]: k for k in targets if shapes[k]["name"]}
    tset = set(targets)

    # ---------- 1. passport: every value any stop stored for a target shape ----------
    sod, area = stop_of_dir(), areas()
    rec = {c: [] for c in ("shape", "via", "stop", "area", "table", "row", "context", "quantity", "kind", "value")}
    tables_seen = 0
    for f in sorted((ROOT / "data").rglob("*.parquet")):
        rel = f.relative_to(ROOT / "data")
        if rel.parts[0] in SKIP_DIRS or any(p.startswith("first_run") for p in rel.parts):
            continue
        stop = sod.get(rel.parts[0])
        if stop is None:
            continue
        t = pq.read_table(f)
        names = t.schema.names
        string_cols = [c for c in names if str(t.schema.field(c).type) in ("string", "large_string")]
        key = next((c for c in ID_COLS if c in string_cols and any(isinstance(v, str) and ID.match(v) for v in t.column(c).to_pylist())), None)
        mapping, via = None, "shape id"
        if key is None:
            key = next((c for c in NAME_COLS if c in string_cols and any(v in by_name for v in t.column(c).to_pylist())), None)
            mapping, via = by_name, "shape name"
        e8key = next((c for c in E8_COLS if c in string_cols and "E8" in t.column(c).to_pylist()), None)
        if key is None and e8key is None:
            continue
        num_cols = [c for c in names if c not in NOT_SHAPE and (pa.types.is_integer(t.schema.field(c).type)
                    or pa.types.is_floating(t.schema.field(c).type) or pa.types.is_boolean(t.schema.field(c).type))]
        kinds = {c: ("bool" if pa.types.is_boolean(t.schema.field(c).type) else
                     "int" if pa.types.is_integer(t.schema.field(c).type) else "float") for c in num_cols}
        rows = t.to_pylist()
        hit = False
        done = set()
        for kc, mp, vv in ((key, mapping, via), (e8key, {"E8": "8d-0011"}, "name E8")):
            if kc is None:
                continue
            ctx_cols = [c for c in string_cols if c != kc and c not in ("name", "shape", "stop1_shape", "stop1_name", "family")]
            for i, r in enumerate(rows):
                sid = r[kc] if mp is None else mp.get(r[kc])
                if sid not in tset or (sid, i) in done:
                    continue
                done.add((sid, i))
                hit = True
                ctx = "; ".join(f"{c}={r[c]}" for c in ctx_cols if r[c] not in (None, ""))[:160]
                for c in num_cols:
                    v = r[c]
                    if v is None or (isinstance(v, float) and not np.isfinite(v)):
                        continue
                    for k, x in (("shape", sid), ("via", vv), ("stop", stop), ("area", area[stop][0]), ("table", str(rel.with_suffix(""))),
                                 ("row", i), ("context", ctx), ("quantity", c), ("kind", kinds[c]), ("value", float(v))):
                        rec[k].append(x)
        tables_seen += hit
    pq.write_table(pa.table(rec), OUT / "passport.parquet", compression="zstd")

    # ---------- 2. pictures and graphs from stop 1's coordinates ----------
    spectra = {r["shape"]: r for r in pq.read_table(ROOT / "data/globalanalysis/graph_spectra.parquet").to_pylist()}
    pics, summary = {}, []
    for k in targets:
        s = shapes[k]
        cands = [(cons[c]["group_order"], c) for c in s["constructions"]]
        order, cname = max(cands)
        gname, rings = cname.split(":")
        M = np.array(json.loads(groups[gname]["matrix"]))
        X = coords(M, [i for i, ch in enumerate(rings) if ch == "1"])
        V = len(X)
        assert V == s["vertices"], (k, V)
        D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1))
        np.fill_diagonal(D, np.inf)
        edge = D.min()
        A = np.abs(D - edge) < 1e-6 * max(1.0, edge)
        E = int(A.sum() // 2)
        assert E == s["f_vector"][1], (k, E, s["f_vector"][1])
        nbr = [np.flatnonzero(A[i]) for i in range(V)]
        ecc = []
        for src in range(V):
            dist = np.full(V, -1)
            dist[src] = 0
            q = deque([src])
            while q:
                u = q.popleft()
                for w in nbr[u]:
                    if dist[w] < 0:
                        dist[w] = dist[u] + 1
                        q.append(w)
            ecc.append(int(dist.max()))
        diameter = max(ecc)
        Lap = np.diag(A.sum(1)) - A.astype(float)
        ev = np.sort(np.linalg.eigvalsh(Lap))
        distinct = 1 + int((np.diff(ev) > 1e-6).sum())
        # S4: are the corner coordinates eigenvectors of the Laplace matrix, at lambda = d a^2 / (2 R^2)?
        deg = A.sum(1)
        Rn = np.linalg.norm(X, axis=1)
        lam = float(deg[0] * edge ** 2 / (2 * Rn.mean() ** 2))
        coord_resid = float(np.abs(Lap @ X - lam * X).max() / (lam * np.abs(X).max()))
        nz = ev[ev > 1e-8]
        lam2 = float(nz[0])
        lam2_mult = int((np.abs(nz - lam2) < 1e-6 * max(1.0, lam2)).sum())
        uniform = bool(np.all(deg == deg[0]) and np.ptp(Rn) < 1e-9 * Rn.mean())

        # Coxeter element in the same frame as the corners; its eigenplanes give the symmetric views
        N = np.linalg.cholesky(gram(M))
        C = np.eye(len(M))
        for i in range(len(M)):
            C = C @ (np.eye(len(M)) - 2 * np.outer(N[i], N[i]))
        h = int(groups[gname]["coxeter_number"])
        w, U = np.linalg.eig(C)
        exps = groups[gname]["exponents"]
        exps = json.loads(exps) if isinstance(exps, str) else exps
        cols, ms = [], []
        for m in sorted(set(exps)):
            if 2 * m >= h:
                continue
            j = int(np.argmin(np.abs(w - np.exp(2j * np.pi * m / h))))
            cols += [U[:, j].real, U[:, j].imag]
            ms.append(m)
        # orthonormal basis: the eigenplanes first (Coxeter plane = first two columns), then the rest of the space
        B, _ = np.linalg.qr(np.column_stack(cols + [np.eye(len(M))[:, i] for i in range(len(M))]))
        B = B[:, :len(M)]
        scale = float(np.linalg.norm(X, axis=1).max())
        iu = np.argwhere(np.triu(A, 1))
        pics[k] = {"n": len(M), "X": np.round(X / scale, 5).ravel().tolist(), "edges": iu.ravel().tolist(),
                   "basis": np.round(B, 7).ravel().tolist(), "planes": ms}

        sch = s["schlafli"]
        summary.append({
            "shape": k, "name": label[k], "dim": s["dim"], "regular": bool(s["regular"]),
            "schlafli": "{" + ",".join(map(str, sch)) + "}" if sch else "",
            "f_vector": list(s["f_vector"]), "vertices": V, "edges": E,
            "group": gname, "construction": cname, "group_order": int(order),
            "symmetry_order": int(s["largest_constructing_group_order"]), "coxeter_number": h,
            "diameter": diameter, "distinct_laplace_eigenvalues": distinct,
            "stop20_distinct": spectra[k]["distinct_eigenvalues"] if k in spectra else None,
            "edge_length": round(float(edge), 9),
            "coordinate_lambda": lam, "coordinate_residual": coord_resid, "lambda_2": lam2, "lambda_2_multiplicity": lam2_mult,
            "degree": int(deg[0]), "same_degree_and_radius": uniform,
        })

    # ---------- 3. the checks ----------
    regs = {r["shape"]: r for r in summary if r["regular"]}
    by_sch = {tuple(r["schlafli"]): k for k, r in shapes.items() if r["regular"] and r["schlafli"]}

    def flags(sch: tuple) -> int:
        if len(sch) == 1:
            return 2 * sch[0]
        facets = shapes[by_sch[sch]]["f_vector"][-1]
        return facets * flags(sch[:-1])

    s1 = []
    for k in regular:
        sch = tuple(shapes[k]["schlafli"])
        fl = flags(sch)
        s1.append({"shape": k, "name": label[k], "flags": fl, "symmetry_order": regs[k]["symmetry_order"], "equal": fl == regs[k]["symmetry_order"]})
        regs[k]["flags"] = fl
    s2 = []
    for k in regular:
        r = regs[k]
        s2.append({"shape": k, "name": label[k], "diameter": r["diameter"], "distinct": r["stop20_distinct"],
                   "equal": r["stop20_distinct"] == r["diameter"] + 1,
                   "recomputed_distinct_agrees": r["distinct_laplace_eigenvalues"] == r["stop20_distinct"]})
    expected_not_equal = {"4d-0007": (5, 4), "4d-0020": (9, 6), "4d-0031": (27, 16)}
    s3 = []
    for k in regular:
        ev = [e for e, _ in json.loads(spectra[k]["spectrum"])]
        s3.append({"shape": k, "name": label[k], "all_whole": all(abs(e - round(e)) < 1e-9 for e in ev)})
    five_fold = {"3d-0006", "3d-0007", "4d-0020", "4d-0031"}

    neq = {r["shape"] for r in s2 if not r["equal"]}
    s2_split = neq == set(expected_not_equal)
    s2_counts = all((next(r for r in s2 if r["shape"] == k)["distinct"],
                     next(r for r in s2 if r["shape"] == k)["diameter"] + 1) == v for k, v in expected_not_equal.items())
    checks = [
        {"check": "S1", "statement": "flags = symmetry order for all 23 regular shapes",
         "held": all(r["equal"] for r in s1) and len(s1) == 23, "rows_checked": len(s1), "rows": s1},
        {"check": "S2", "statement": "distinct eigenvalues = diameter + 1 for exactly the 20 other than the 24-, 600-, 120-cell; "
                                     "those three at 5/4, 9/6, 27/16",
         "held": s2_split and s2_counts and len(s2) == 23, "split_held": s2_split, "counts_held": s2_counts,
         "all_at_least_diameter_plus_1": all(r["distinct"] >= r["diameter"] + 1 for r in s2),
         "recomputed_counts_agree_with_stop20": all(r["recomputed_distinct_agrees"] for r in s2),
         "rows_checked": len(s2), "rows": s2},
        {"check": "S3", "statement": "whole-number Laplace spectra for all but icosahedron, dodecahedron, 600-cell, 120-cell",
         "held": {r["shape"] for r in s3 if not r["all_whole"]} == five_fold and len(s3) == 23,
         "rows_checked": len(s3), "rows": s3},
    ]
    s4 = []
    for r in summary:
        eig = r["coordinate_residual"] < 1e-9
        if r["shape"] in NOT_HUBS and r["shape"] != "8d-0011":
            ok = (not eig) and r["same_degree_and_radius"]
        else:
            ok = eig and r["same_degree_and_radius"] and abs(r["lambda_2"] - r["coordinate_lambda"]) < 1e-9 * r["coordinate_lambda"] \
                and r["lambda_2_multiplicity"] == r["dim"]
        s4.append({"shape": r["shape"], "name": r["name"], "coordinates_are_eigenvectors": eig,
                   "coordinate_lambda": r["coordinate_lambda"], "residual": r["coordinate_residual"], "lambda_2": r["lambda_2"],
                   "lambda_2_multiplicity": r["lambda_2_multiplicity"], "dim": r["dim"], "as_predicted": ok})
    checks.append({"check": "S4", "statement": "coordinates are Laplace eigenvectors at d a^2/(2R^2) = lambda_2 with multiplicity = dim "
                   "for the 23 regular shapes and E8's; not eigenvectors for the three permutohedra (amendment 1)",
                   "held": all(x["as_predicted"] for x in s4) and len(s4) == 27, "rows_checked": len(s4), "rows": s4})
    (OUT / "checks.json").write_text(json.dumps(checks, indent=1))

    pp = pq.read_table(OUT / "passport.parquet").to_pylist()
    for r in summary:
        mine = [x for x in pp if x["shape"] == r["shape"]]
        r["stops"] = len({x["stop"] for x in mine})
        r["tables"] = len({x["table"] for x in mine})
        r["values"] = len(mine)
        r["flags"] = regs.get(r["shape"], {}).get("flags")
    pq.write_table(pa.Table.from_pylist(summary), OUT / "shapes.parquet")

    # ---------- 4. numbers that several stops reached for the same shape (read from the data, not predicted) ----------
    # Left out: booleans; columns that copy or bound another value (stopNN, expected, recalled, error ...);
    # the shape's basic counts, which most stops record as input; coordinates; values below 1e-6.
    echo = re.compile(r"stop\d|stop_?\d|expected|recalled|predicted|bound|error|residual|difference|departure|spread|"
                      r"standard_|relative|tolerance|_ok$|matches|agree|equals|^dim$|seconds|step|^i$|^row|^n$|^t$|^p$|"
                      r"least_energy|at_least|at_most|theory|formula|exact_|_from_|from_")
    basic = {"vertices", "corners", "edges", "faces", "facets", "dim", "points", "charges", "vortices", "corners_on_faces",
             "corners_per_face", "corners_of_a_face", "lines_or_vectors", "objects", "cells", "surface_dim", "elements",
             "elements_examined", "mesh_points", "points_of_the_finest_mesh", "panels", "unknowns", "rays", "hits",
             "cuts_per_edge", "layers", "degree"}
    # Only tables with one row for the shape (a value of the shape, not a row index or one of many cases).
    rows_per = {}
    for x in pp:
        rows_per.setdefault((x["shape"], x["table"]), set()).add(x["row"])
    rec_rows = []
    for r in summary:
        k = r["shape"]
        vals = {}
        for x in pp:
            if x["shape"] != k or x["kind"] == "bool" or len(rows_per[(k, x["table"])]) != 1:
                continue
            q = x["quantity"]
            if q in basic or echo.search(q) or abs(x["value"]) < 1e-6:
                continue
            key = float(f"{x['value']:.6g}")
            vals.setdefault(key, {}).setdefault(x["stop"], set()).add(f"{x['table']}.{q}")
        for v, st in vals.items():
            whole = abs(v - round(v)) < 1e-6
            if len(st) >= (3 if whole else 2):
                rec_rows.append({"shape": k, "value": v, "whole": whole, "stops": len(st), "stop_list": sorted(st),
                                 "quantities": " | ".join(f"{a}: " + ", ".join(sorted(b)) for a, b in sorted(st.items()))})
    rec_rows.sort(key=lambda d: (d["shape"], d["whole"], -d["stops"], d["value"]))
    pq.write_table(pa.Table.from_pylist(rec_rows), OUT / "recurring.parquet")
    (OUT / "pictures.json").write_text(json.dumps(pics, separators=(",", ":")))

    print(f"passport: {len(pp)} values from {tables_seen} tables")
    for r in summary:
        print(f"  {r['shape']} {r['name'][:28]:28s} {r['group']:5s} h={r['coxeter_number']:2d} V={r['vertices']:4d} "
              f"diam={r['diameter']:2d} distinct={r['distinct_laplace_eigenvalues']:3d} stops={r['stops']:2d} values={r['values']}")
    for c in checks:
        extra = {k: v for k, v in c.items() if k not in ("rows", "statement")}
        print(c["check"], extra)


if __name__ == "__main__":
    main()
