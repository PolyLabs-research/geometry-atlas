"""Stop 49 build: operations research, mathematical programming. Writes data/oprog/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.oprog import (adjacency, assignment_lp, bipartite, brute_force_assignment, cover_ip, cover_lp, distances_from, edge_flow, edge_graph,
                         hamiltonian_cycle, hamiltonian_pruned, held_karp, hungarian, klee_minty, simplex, vertex_paths)

OUT = Path("data/oprog")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    t0 = time.time()
    log = {}
    OUT.mkdir(parents=True, exist_ok=True)
    exp = json.load(open("data/expected/stop-49.json"))
    shapes = {s["shape"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist()}
    vt = pq.read_table("data/coxeter/vertices.parquet")
    sid = np.array(vt["shape"].to_pylist())
    order = np.lexsort((np.array(vt["i"].to_pylist()), sid))
    cols = np.stack([np.array(vt[f"x{k}"].to_pylist(), dtype=float) for k in range(1, 9)], axis=1)[order]
    sid = sid[order]
    starts = {s: (a, b) for s, a, b in zip(*np.unique(sid, return_index=True), np.r_[np.unique(sid, return_index=True)[1][1:], len(sid)])}
    graphs = {}

    def graph(s):
        if s not in graphs:
            a, b = starts[s]
            X = cols[a:b, :shapes[s]["dim"]]
            pairs, m = edge_graph(X)
            graphs[s] = (X / m, pairs)
        return graphs[s]

    # ---- 1. Klee-Minty
    krow = []
    for d in range(2, 9):
        for rule in ("dantzig", "bland"):
            pivots, path, value = simplex(*klee_minty(d), rule=rule)
            krow.append({"d": d, "rule": rule, "pivots": pivots, "distinct_corners_visited": len(set(path)), "optimum": str(value),
                         "final_x": json.dumps([str(v) for v in path[-1]])})
    write(krow, OUT / "klee_minty.parquet")
    print(f"  Klee-Minty: {[(r['d'], r['rule'][0], r['pivots']) for r in krow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. diameters and the Hirsch bound
    drow = []
    for s in exp["O2"]["sweep"] + [k for k in exp["O2"]["permutohedra"] if shapes[k]["dim"] == 2]:
        sh = shapes[s]
        X, pairs = graph(s)
        A = adjacency(len(X), pairs)
        dist = distances_from(A, 0)
        diam = int(dist.max())
        drow.append({"shape": s, "name": sh["name"], "dim": sh["dim"], "vertices": sh["vertices"], "edges": int(len(pairs)), "stop1_edges": sh["f_vector"][1],
                     "facets": sh["f_vector"][-1], "diameter": diam, "hirsch_bound": sh["f_vector"][-1] - sh["dim"], "slack": sh["f_vector"][-1] - sh["dim"] - diam,
                     "connected": bool(np.isfinite(dist).all())})
    write(drow, OUT / "diameters.parquet")
    print(f"  diameters: {len(drow)} shapes, edge mismatches {sum(r['edges'] != r['stop1_edges'] for r in drow)}, Hirsch broken {sum(r['slack'] < 0 for r in drow)}, "
          f"tight {sum(r['slack'] == 0 for r in drow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. assignment
    rng = np.random.default_rng(49)
    arow = []
    for n in range(3, 9):
        for k in range(100):
            C = rng.integers(0, 100, size=(n, n)).astype(float)
            X, val, dual = assignment_lp(C)
            frac = float(np.minimum(np.abs(X), np.abs(X - 1)).max())
            perm = bool(frac < 1e-9 and np.allclose(X.sum(0), 1) and np.allclose(X.sum(1), 1))
            arow.append({"n": n, "instance": k, "lp_value": val, "dual_value": dual, "brute_force": brute_force_assignment(C), "hungarian": hungarian(C),
                         "largest_distance_from_0_or_1": frac, "lp_is_permutation": perm})
    write(arow, OUT / "assignment.parquet")
    print(f"  assignment: {len(arow)} instances, fractional {sum(not r['lp_is_permutation'] for r in arow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. flows
    frow = []
    for s in exp["O4"]["sweep"]:
        sh = shapes[s]
        X, pairs = graph(s)
        A = adjacency(len(X), pairs)
        dist = distances_from(A, 0)
        t = int(np.argmax(dist))
        deg = 2 * len(pairs) / len(X)
        frow.append({"shape": s, "name": sh["name"], "dim": sh["dim"], "vertices": len(X), "degree": deg, "sink": t, "distance": int(dist[t]),
                     "edge_flow": edge_flow(len(X), pairs, 0, t), "corner_disjoint_paths": vertex_paths(len(X), pairs, 0, t)})
    write(frow, OUT / "flows.parquet")
    print(f"  flows: {len(frow)} shapes [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. tours
    trow = []
    for s in exp["O5"]["held_karp"]:
        X, pairs = graph(s)
        D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
        trow.append({"shape": s, "name": shapes[s]["name"], "dim": shapes[s]["dim"], "vertices": len(X), "method": "Held-Karp",
                     "tour": held_karp(D), "lower_bound": float(len(X)), "found": True, "search_steps": None})
    rng = np.random.default_rng(4949)
    for s in exp["O5"]["hamiltonian"]:
        X, pairs = graph(s)
        cyc, steps = hamiltonian_cycle(len(X), pairs, rng)
        tour = float(sum(np.linalg.norm(X[cyc[i]] - X[cyc[(i + 1) % len(cyc)]]) for i in range(len(cyc)))) if cyc else None
        ok = cyc is not None and len(set(cyc)) == len(X)
        trow.append({"shape": s, "name": shapes[s]["name"], "dim": shapes[s]["dim"], "vertices": len(X), "method": "cycle along edges",
                     "tour": tour, "lower_bound": float(len(X)), "found": ok, "search_steps": steps})
    write(trow, OUT / "tours.parquet")
    hrow = []
    for s in [k for k in exp["O6"]["lp_sweep"]]:
        X, pairs = graph(s)
        cyc, steps = hamiltonian_cycle(len(X), pairs, rng, attempts=5, limit=50000)
        hrow.append({"shape": s, "dim": shapes[s]["dim"], "vertices": len(X), "found": cyc is not None, "search_steps": steps})
    write(hrow, OUT / "hamiltonian_sweep.parquet")
    print(f"  tours: {sum(r['found'] for r in trow)} of {len(trow)}; sweep found {sum(r['found'] for r in hrow)} of {len(hrow)} [{time.time() - t0:.0f}s]", flush=True)
    # amendment 1: the pruned search
    rng = np.random.default_rng(49001)
    prow = []
    for s in exp["O5"]["hamiltonian"]:
        X, pairs = graph(s)
        t1 = time.time()
        cyc, steps = hamiltonian_pruned(len(X), pairs, rng)
        ok = cyc is not None and len(set(cyc)) == len(X) and all(np.isclose(np.linalg.norm(X[cyc[i]] - X[cyc[(i + 1) % len(cyc)]]), 1.0) for i in range(len(cyc)))
        tour = float(sum(np.linalg.norm(X[cyc[i]] - X[cyc[(i + 1) % len(cyc)]]) for i in range(len(cyc)))) if cyc else None
        prow.append({"shape": s, "name": shapes[s]["name"], "dim": shapes[s]["dim"], "vertices": len(X), "found": ok, "tour": tour, "search_steps": steps,
                     "seconds": time.time() - t1, "cycle": json.dumps(cyc) if cyc else None})
        print(f"    {s} {shapes[s]['name']}: {'found' if ok else 'NOT found'} in {steps} steps [{time.time() - t0:.0f}s]", flush=True)
    write(prow, OUT / "tours_pruned.parquet")
    srow = []
    for s in exp["O6"]["lp_sweep"]:
        X, pairs = graph(s)
        cyc, steps = hamiltonian_pruned(len(X), pairs, rng, attempts=3, limit=200000)
        srow.append({"shape": s, "dim": shapes[s]["dim"], "vertices": len(X), "found": cyc is not None, "search_steps": steps})
    write(srow, OUT / "hamiltonian_sweep_pruned.parquet")
    print(f"  pruned: {sum(r['found'] for r in prow)} of {len(prow)}; sweep {sum(r['found'] for r in srow)} of {len(srow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. vertex cover
    vrow = []
    ip_set = set(exp["O6"]["ip_sweep"])
    for s in exp["O6"]["lp_sweep"]:
        X, pairs = graph(s)
        A = adjacency(len(X), pairs)
        lpv, _ = cover_lp(len(X), pairs)
        ipv, status, gap = cover_ip(len(X), pairs) if s in ip_set else (None, None, None)
        vrow.append({"shape": s, "name": shapes[s]["name"], "dim": shapes[s]["dim"], "vertices": len(X), "edges": int(len(pairs)), "degree": 2 * len(pairs) / len(X),
                     "bipartite": bipartite(A), "lp_value": lpv, "ip_value": ipv, "ip_status": status, "ip_gap": gap})
    write(vrow, OUT / "vertex_cover.parquet")
    print(f"  vertex cover: {len(vrow)} LPs, {sum(r['ip_value'] is not None for r in vrow)} IPs, bipartite {sum(r['bipartite'] for r in vrow)} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
