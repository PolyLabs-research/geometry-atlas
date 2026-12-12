"""Stop 56 build: mathematical logic and foundations. Writes data/logic/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.logic import (DPLL, busy_beavers, charpoly, colouring_cnf, duplicator_wins, fails_extension_axiom, random_3sat, sturm_distinct_real_roots)
from atlas.oprog import adjacency, edge_graph

OUT = Path("data/logic")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def main():
    t0 = time.time()
    log = {}
    OUT.mkdir(parents=True, exist_ok=True)
    exp = json.load(open("data/expected/stop-56.json"))
    shapes = {s["shape"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist()}
    by_name = {s["name"]: k for k, s in shapes.items() if s["name"]}

    def graph(sid):
        X = coordinates(sid, shapes[sid]["dim"])
        pairs, _ = edge_graph(X)
        return len(X), pairs

    # ---- 1. Sturm
    srow = []
    for name, v in exp["L1"]["graphs_stop41"].items():
        n, pairs = graph(v["shape"])
        A = adjacency(n, pairs).toarray().astype(int)
        p = charpoly(A)
        real, positive, sf_degree = sturm_distinct_real_roots(p)
        srow.append({"graph": name, "corners": n, "charpoly": json.dumps(p), "distinct_real_roots": real, "distinct_positive_roots": positive,
                     "squarefree_degree": sf_degree, "stop41_distinct": v["distinct"], "numeric_distinct": len({round(float(x), 6) for x in np.linalg.eigvalsh(A)})})
    write(srow, OUT / "sturm.parquet")
    print(f"  Sturm done [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. colourings
    crow = []
    names = list(exp["L2"]["chromatic"]) + ["rhombicuboctahedron", "rhombicosidodecahedron", "24-cell"]
    for name in names:
        n, pairs = graph(by_name[name])
        res = {}
        for k in range(1, 11):                       # first run stopped at 6, too few for the 6- to 8-simplices and 7-, 8-orthoplexes
            nv, cl = colouring_cnf(n, pairs, k)
            s = DPLL(nv, cl)
            ok = s.start() and s.search(False, list(range(1, nv + 1))) > 0
            res[k] = (ok, s.nodes)
            if ok:
                break
        chi = min(k for k, (ok, _) in res.items() if ok) if any(ok for ok, _ in res.values()) else None
        count = None
        if name in exp["L2"]["colourings_at_chi"] and chi is not None:
            nv, cl = colouring_cnf(n, pairs, chi)
            s = DPLL(nv, cl)
            count = s.search(True, list(range(1, nv + 1))) if s.start() else 0
        crow.append({"graph": name, "corners": n, "chromatic": chi, "nodes_by_k": json.dumps({str(k): res[k][1] for k in res}), "colourings_at_chi": count})
        print(f"    {name}: chi {chi}, count {count} [{time.time() - t0:.0f}s]", flush=True)
    write(crow, OUT / "colourings.parquet")

    # ---- 3. busy beavers
    brow = []
    for st in (2, 3):
        S, Sig, halting, capped = busy_beavers(st, exp["L3"]["cap"])
        brow.append({"states": st, "longest_run": S, "most_ones": Sig, "halting_leaves": halting, "capped_runs": capped})
        print(f"    busy beaver {st}: {S}, {Sig}, halting {halting}, capped {capped} [{time.time() - t0:.0f}s]", flush=True)
    write(brow, OUT / "busy_beavers.parquet")

    # ---- 4. EF games
    erow = []
    for k in (1, 2, 3):
        for m in range(1, 9):
            for n in range(m, 9):
                erow.append({"rounds": k, "m": m, "n": n, "duplicator_wins": duplicator_wins(m, n, k)})
    write(erow, OUT / "ef_games.parquet")

    # ---- 5. random 3-SAT
    rng = np.random.default_rng(56)
    rrow = []
    n = exp["L5"]["n"]
    for ratio in np.arange(3.0, 6.01, 0.25):
        m = int(round(ratio * n))
        sat, nodes = 0, 0
        for _ in range(100):
            cl = random_3sat(n, m, rng)
            occ = np.zeros(n + 1)
            for c in cl:
                for l in c:
                    occ[abs(l)] += 1
            order = [int(v) for v in np.argsort(-occ[1:]) + 1]
            s = DPLL(n, cl)
            ok = s.start() and s.search(False, order) > 0
            sat += ok
            nodes += s.nodes
        rrow.append({"ratio": float(ratio), "clauses": m, "share_satisfiable": sat / 100, "mean_nodes": nodes / 100})
    write(rrow, OUT / "random_3sat.parquet")
    sh = [(r["ratio"], r["share_satisfiable"]) for r in rrow]
    half = next((a[0] + (a[1] - 0.5) / (a[1] - b[1]) * (b[0] - a[0]) for a, b in zip(sh, sh[1:]) if a[1] >= 0.5 > b[1]), None)
    log["sat_half_point"] = half
    print(f"  3-SAT half point {half} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. extension axiom
    xrow = []
    for nn in (30, 40, 60):
        fails = 0
        for _ in range(exp["L6"]["samples"]):
            U = np.triu(rng.integers(0, 2, size=(nn, nn)), 1)
            A = U + U.T
            fails += fails_extension_axiom(A)
        p = fails / exp["L6"]["samples"]
        xrow.append({"n": nn, "failures": fails, "share": p, "standard_error": math.sqrt(max(p * (1 - p), 1e-12) / exp["L6"]["samples"]), "union_bound": nn * (nn - 1) * 0.75 ** (nn - 2)})
    write(xrow, OUT / "extension_axiom.parquet")

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
