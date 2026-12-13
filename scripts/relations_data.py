"""Relations between the hub shapes: facets (stop 1), duals, corners inside, shared groups.

Checks D1, F1, C1-C5 of docs/shapes/relations-predictions.md. Writes data/shapes/relations.json and
data/shapes/relations_checks.json. Single process; reads only files in the repository.
Run: uv run python scripts/relations_data.py
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from atlas.coxeter import coords, gram  # noqa: E402

OUT = ROOT / "data/shapes"
NAMES = {"8d-0011": "E8's 240-corner shape", "3d-0009": "truncated octahedron (permutohedron of 4)",
         "4d-0019": "permutohedron of 5", "5d-0045": "permutohedron of 6", "2d-0004": "6-gon (permutohedron of 3)"}
POLYGONS = ["2d-0001", "2d-0002", "2d-0003", "2d-0004"]
BUDGET_NODES = 400_000      # search steps per pair before giving up on a full count
TOL = 1e-6

shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
cons = {r["construction"]: r for r in pq.read_table(ROOT / "data/coxeter/constructions.parquet").to_pylist()}


def matrix(g: str) -> np.ndarray:
    m = groups[g]["matrix"]
    return np.array(json.loads(m) if isinstance(m, str) else m)


def name(sid: str) -> str:
    return NAMES.get(sid) or shapes[sid]["name"] or sid


def build(sid: str) -> dict:
    s = shapes[sid]
    order, cname = max((cons[c]["group_order"], c) for c in s["constructions"])
    g, rings = cname.split(":")
    M = matrix(g)
    ring = [i for i, ch in enumerate(rings) if ch == "1"]
    X = coords(M, ring)
    assert len(X) == s["vertices"], sid
    R = float(np.linalg.norm(X, axis=1).max())
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
    np.fill_diagonal(D, np.inf)
    a = D.min()
    A = np.abs(D - a) < 1e-6 * a
    edges = np.argwhere(np.triu(A, 1))
    n = len(M)
    N = np.linalg.cholesky(gram(M))
    C = np.eye(n)
    for i in range(n):
        C = C @ (np.eye(n) - 2 * np.outer(N[i], N[i]))
    h = int(groups[g]["coxeter_number"])
    exps = groups[g]["exponents"]
    exps = json.loads(exps) if isinstance(exps, str) else exps
    w, U = np.linalg.eig(C)
    cols, ms = [], []
    for m in sorted(set(exps)):
        if 2 * m >= h and n > 2:
            continue
        j = int(np.argmin(np.abs(w - np.exp(2j * np.pi * m / h))))
        cols += [U[:, j].real, U[:, j].imag]
        ms.append(m)
        if n == 2:
            break
    B, _ = np.linalg.qr(np.column_stack(cols + [np.eye(n)[:, i] for i in range(n)]))
    return {"sid": sid, "construction": cname, "group": g, "M": M, "ring": ring, "N": N, "X": X / R, "R": R,
            "edge": float(a), "edges": edges, "basis": B[:, :n], "planes": ms, "dim": s["dim"], "h": h}


def ends(M: np.ndarray) -> list[int]:
    deg = [(M[i] != 2).sum() - 1 for i in range(len(M))]
    return [i for i, d in enumerate(deg) if d <= 1]


# ---------------------------------------------------------------- corners inside
def frame(X: np.ndarray, d: int) -> list[int]:
    """Corner 0, then greedily the corner farthest from the span so far: d independent corners."""
    idx = [0]
    while len(idx) < d:
        Q, _ = np.linalg.qr(X[idx].T)
        res = np.linalg.norm(X - (X @ Q) @ Q.T, axis=1)
        idx.append(int(np.argmax(res)))
    return idx


def inside(A: dict, B: dict, GB: np.ndarray) -> dict:
    XA, XB = A["X"], B["X"]
    VA, VB, dA = len(XA), len(XB), XA.shape[1]
    fr = frame(XA, dA)
    G = XA[fr] @ XA[fr].T
    coef = XA @ np.linalg.pinv(XA[fr])
    vals_B = np.unique(np.round(GB, 6))
    need = np.unique(np.round(G[np.triu_indices(dA, 1)], 6))
    if not all(np.min(np.abs(vals_B - v)) < 1e-5 for v in need):
        return {"found": False, "complete": True, "reason": "an inner product of A's corners never occurs between B's corners",
                "steps": 0}
    nb2 = (XB ** 2).sum(1)
    subsets, first, steps = set(), None, 0
    stack = [[0]]
    complete = True
    while stack:
        path = stack.pop()
        steps += 1
        if steps > BUDGET_NODES:
            complete = False
            break
        i = len(path)
        if i == dA:
            img = coef @ XB[path]
            d2 = (img ** 2).sum(1)[:, None] + nb2[None] - 2 * img @ XB.T
            j = np.argmin(d2, axis=1)
            if np.all(d2[np.arange(VA), j] < 1e-8) and len(set(j.tolist())) == VA:
                key = frozenset(j.tolist())
                if key not in subsets:
                    subsets.add(key)
                    if first is None:
                        first = j.tolist()
            continue
        mask = np.ones(VB, bool)
        for k, b in enumerate(path):
            mask &= np.abs(GB[b] - G[i, k]) < TOL
        mask[path] = False
        for c in np.flatnonzero(mask)[::-1]:
            stack.append(path + [int(c)])
    out = {"found": first is not None, "complete": complete, "steps": steps}
    if first is not None:
        out["corners"] = first
        out["edges"] = [[first[a], first[b]] for a, b in A["edges"].tolist()]
        if complete:
            through = len(subsets)
            total = through * VB / VA
            out["copies_through_a_corner"] = through
            out["copies"] = int(round(total)) if abs(total - round(total)) < 1e-9 else total
    return out


def main() -> None:
    t0 = time.time()
    hub = json.loads((OUT / "checks.json").read_text())
    ids = sorted({r["shape"] for c in hub for r in c["rows"]}) + POLYGONS
    ids = sorted(set(ids), key=lambda k: (int(k[0]), k))
    S = {k: build(k) for k in ids}
    print(f"built {len(S)} shapes [{time.time() - t0:.0f}s]")
    by_sch = {tuple(r["schlafli"]): k for k, r in shapes.items() if r["regular"] and r["schlafli"]}
    rel, checks = [], {}

    # ---- facets (stop 1) and one facet of each type for the pictures
    f1 = []
    for k, B in S.items():
        if B["dim"] < 3:
            continue
        ftypes = json.loads(cons[B["construction"]]["facet_types"])
        Om = np.linalg.inv(B["N"])            # columns: fundamental weights (dual to the mirror normals)
        found = {}
        for node in range(len(B["M"])):
            s = B["X"] @ Om[:, node]
            face = np.flatnonzero(s > s.max() - 1e-9)
            P = B["X"][face] - B["X"][face].mean(0)
            if len(face) > 1 and np.linalg.matrix_rank(P, tol=1e-8) == B["dim"] - 1:
                found.setdefault(len(face), face.tolist())
        for ft in ftypes:
            corners = found.get(ft["vertices"])
            fs = set(corners or [])
            fedges = [e for e in B["edges"].tolist() if e[0] in fs and e[1] in fs]
            rel.append({"kind": "facet", "a": ft["shape"], "a_name": name(ft["shape"]) if ft["shape"] else
                        f"{ft['vertices']}-corner facet (not named in stop 1)", "b": k, "count": ft["count"],
                        "corners": corners, "edges": fedges, "source": "stop 1 construction " + B["construction"]})
        if shapes[k]["regular"]:
            sch = tuple(shapes[k]["schlafli"])
            want = by_sch.get(sch[:-1]) if len(sch) > 1 else None
            got = [ft["shape"] for ft in ftypes]
            f1.append({"shape": k, "facet_expected": want, "facet_stop1": got, "held": got == [want]})
    checks["F1"] = {"held": all(r["held"] for r in f1) and len(f1) == 23, "rows": f1}

    # ---- duals: reversed symbol; drawn by ringing the other end node of the same group
    d1 = []
    for k, B in S.items():
        s = shapes[k]
        if not s["regular"]:
            continue
        sch = tuple(s["schlafli"])
        rev = by_sch.get(sch[::-1])
        e = [x for x in ends(B["M"]) if x not in B["ring"]]
        other = e[0] if e else B["ring"][0]
        rings = "".join("1" if i == other else "0" for i in range(len(B["M"])))
        cname = f"{B['group']}:{rings}"
        dual_id = cons[cname]["shape"] if cname in cons else None
        Y = coords(B["M"], [other])
        Y = Y / np.linalg.norm(Y, axis=1).max()
        D = np.sqrt(((Y[:, None] - Y[None]) ** 2).sum(-1))
        np.fill_diagonal(D, np.inf)
        ye = np.argwhere(np.triu(np.abs(D - D.min()) < 1e-6 * D.min(), 1)).tolist()
        # compound picture: scale the dual so both shapes have the same midradius (edges cross at midpoints)
        mid = lambda edge: np.sqrt(1 - (edge / 2) ** 2)
        scale = float(mid(B["edge"] / B["R"]) / mid(D.min()))
        fv_ok = rev is not None and list(shapes[rev]["f_vector"]) == list(s["f_vector"])[::-1]
        held = rev is not None and fv_ok and dual_id == rev
        d1.append({"shape": k, "reversed_symbol_shape": rev, "other_end_construction": cname, "other_end_shape": dual_id,
                   "faces_reversed": fv_ok, "self_dual": rev == k, "held": held})
        if rev in S:
            rel.append({"kind": "dual", "a": rev, "a_name": name(rev), "b": k, "self_dual": rev == k,
                        "dual_X": np.round(Y * scale, 5).ravel().tolist(), "dual_edges": ye, "scale": scale,
                        "source": f"reversed symbol; drawn as {cname}"})
    d1 = [r for r in d1 if shapes[r["shape"]]["dim"] >= 3]   # the check is about the 23; polygons are drawn too
    checks["D1"] = {"held": all(r["held"] for r in d1) and len(d1) == 23, "rows": d1}

    # ---- same group
    member = {k: sorted(set(shapes[k]["groups"])) for k in S}

    # ---- corners inside
    GBs = {k: B["X"] @ B["X"].T for k, B in S.items()}
    ins = []
    for kb, B in S.items():
        for ka, A in S.items():
            if ka == kb or A["dim"] < 2 or A["dim"] > B["dim"] or len(A["X"]) >= len(B["X"]):
                continue
            t1 = time.time()
            r = inside(A, B, GBs[kb])
            r.update({"a": ka, "b": kb, "seconds": round(time.time() - t1, 2)})
            ins.append(r)
            if r["found"] or not r["complete"]:
                tag = (f"x{r['copies']}" if "copies" in r else "found, count not finished") if r["found"] else "UNDECIDED"
                print(f"  {name(ka)[:30]:30s} in {name(kb)[:30]:30s} {tag} [{r['steps']} steps, {r['seconds']}s]")
    for r in ins:
        if r["found"]:
            rel.append({"kind": "inside", "a": r["a"], "a_name": name(r["a"]), "b": r["b"], "count": r.get("copies"),
                        "complete": r["complete"], "corners": r["corners"], "edges": r["edges"],
                        "source": "computed here: inner-product search from one corner"})
    look = {(r["a"], r["b"]): r for r in ins}

    def has(a, b):
        r = look.get((a, b))
        return None if r is None or (not r["found"] and not r["complete"]) else r["found"]

    def count(a, b):
        r = look.get((a, b))
        return r.get("copies") if r and r["found"] else 0

    three = ["3d-0001", "3d-0002", "3d-0003", "3d-0006", "3d-0007"]
    c1 = {"tetrahedra in cube = 2": count("3d-0001", "3d-0003") == 2,
          "cubes in dodecahedron = 5": count("3d-0003", "3d-0007") == 5,
          "tetrahedra in dodecahedron = 10": count("3d-0001", "3d-0007") == 10,
          "squares in octahedron = 3": count("2d-0002", "3d-0002") == 3,
          "no 3D shape inside tetrahedron, octahedron, icosahedron":
              all(has(a, b) is False for b in ("3d-0001", "3d-0002", "3d-0006") for a in S if S[a]["dim"] == 3 and (a, b) in look)}
    c2 = {"16-cells in tesseract = 2": count("4d-0002", "4d-0004") == 2,
          "16-cells in 24-cell = 3": count("4d-0002", "4d-0007") == 3,
          "tesseracts in 24-cell = 3": count("4d-0004", "4d-0007") == 3,
          "24-cells in 600-cell = 25": count("4d-0007", "4d-0020") == 25,
          "16-cells in 600-cell = 75": count("4d-0002", "4d-0020") == 75,
          "tesseracts in 600-cell = 75": count("4d-0004", "4d-0020") == 75,
          "no 5-cell in 600-cell": has("4d-0001", "4d-0020") is False,
          "5-cells in 120-cell = 120": count("4d-0001", "4d-0031") == 120,
          "a 24-cell in 120-cell": has("4d-0007", "4d-0031") is True,
          "a 600-cell in 120-cell": has("4d-0020", "4d-0031") is True}
    cube = {3: "3d-0003", 4: "4d-0004", 5: "5d-0008", 6: "6d-0010", 7: "7d-0012", 8: "8d-0015"}
    orth = {3: "3d-0002", 4: "4d-0002", 5: "5d-0002", 6: "6d-0002", 7: "7d-0002", 8: "8d-0002"}
    simp = {3: "3d-0001", 4: "4d-0001", 5: "5d-0001", 6: "6d-0001", 7: "7d-0001", 8: "8d-0001"}
    c3 = {}
    for n in range(3, 9):
        c3[f"{n}-orthoplex in {n}-cube: {'yes' if n in (4, 8) else 'no'}"] = has(orth[n], cube[n]) is (n in (4, 8))
        c3[f"{n}-simplex in {n}-cube: {'yes' if n in (3, 7) else 'no'}"] = has(simp[n], cube[n]) is (n in (3, 7))
        for m in range(3, n):
            c3[f"{m}-cube in {n}-cube: no"] = has(cube[m], cube[n]) is False
        if n >= 4:
            c3[f"{n - 1}-orthoplex in {n}-orthoplex: {n} copies"] = count(orth[n - 1], orth[n]) == n
    e8 = "8d-0011"
    c4 = {f"{name(a)} in E8's shape": has(a, e8) is True for a in ("4d-0007", "4d-0002", "4d-0004", "8d-0002", "2d-0001", "2d-0002", "2d-0004")}
    c4["no 600-cell in E8's shape"] = has("4d-0020", e8) is False
    for n in range(3, 9):
        c4[f"no {n}-simplex in E8's shape"] = has(simp[n], e8) is False
    for n in range(5, 9):
        c4[f"no {n}-cube in E8's shape"] = has(cube[n], e8) in (False,) or (cube[n], e8) not in look
    c5 = {"no 6-gon corners in the truncated octahedron": has("2d-0004", "3d-0009") is False,
          "no truncated octahedron in permutohedron of 5": has("3d-0009", "4d-0019") is False,
          "no permutohedron of 5 in permutohedron of 6": has("4d-0019", "5d-0045") is False}
    for key, parts in (("C1", c1), ("C2", c2), ("C3", c3), ("C4", c4), ("C5", c5)):
        checks[key] = {"held": all(parts.values()), "parts": parts}

    # pictures for every shape in the explorer
    pics = {k: {"n": B["X"].shape[1], "X": np.round(B["X"], 5).ravel().tolist(), "edges": B["edges"].ravel().tolist(),
                "basis": np.round(B["basis"], 7).ravel().tolist(), "planes": B["planes"]} for k, B in S.items()}
    nodes = [{"id": k, "name": name(k), "dim": B["dim"], "corners": len(B["X"]), "edges": len(B["edges"]),
              "regular": bool(shapes[k]["regular"]), "schlafli": shapes[k]["schlafli"], "f_vector": list(shapes[k]["f_vector"]),
              "construction": B["construction"], "group": B["group"], "coxeter_number": B["h"], "groups": member[k],
              "symmetries": int(shapes[k]["largest_constructing_group_order"])} for k, B in S.items()]
    (OUT / "relations.json").write_text(json.dumps({"nodes": nodes, "relations": rel, "pictures": pics,
                                                    "searches": [{k: v for k, v in r.items() if k not in ("corners", "edges")} for r in ins]},
                                                   separators=(",", ":")))
    (OUT / "relations_checks.json").write_text(json.dumps(checks, indent=1, default=str))
    print(f"relations: {sum(r['kind'] == 'facet' for r in rel)} facet, {sum(r['kind'] == 'dual' for r in rel)} dual, "
          f"{sum(r['kind'] == 'inside' for r in rel)} inside; searches {len(ins)}, undecided "
          f"{sum(1 for r in ins if not r['found'] and not r['complete'])}, counts unfinished "
          f"{sum(1 for r in ins if r['found'] and not r['complete'])} [{time.time() - t0:.0f}s]")
    for k, c in checks.items():
        print(k, "HELD" if c["held"] else "FAILED", {p: v for p, v in c.get("parts", {}).items() if not v} or "")


if __name__ == "__main__":
    main()
