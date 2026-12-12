"""Stop 50 build: computer science. Writes data/compsci/."""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.sparse.csgraph import shortest_path

from atlas.compsci import (batcher, binary_insertion, bitonic, brute_hull, colour_refinement_classes, count_automorphisms, count_hamiltonian_cycles,
                           count_monotone_by_doubling, depth, ford_johnson, merge_sort, min_max_degree, monotone_functions, neighbours,
                           random_hull_sizes, run_network, worst_case)
from atlas.oprog import adjacency, edge_graph

OUT = Path("data/compsci")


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
    exp = json.load(open("data/expected/stop-50.json"))
    shapes = {s["shape"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist()}

    def graph(s):
        X = coordinates(s, shapes[s]["dim"])
        pairs, m = edge_graph(X)
        return X / m, pairs

    # ---- 1. hulls
    hrow = []
    for s in sorted(exp["C1"]["f_vectors"]):
        X, _ = graph(s)
        faces = brute_hull(X)
        sizes = Counter(len(f) for f in faces)
        E = sum(len(f) for f in faces) // 2
        hrow.append({"shape": s, "name": shapes[s]["name"], "corners_on_faces": len(set(itertools.chain(*faces))), "edges": E, "faces": len(faces),
                     "face_sizes": json.dumps({str(k): v for k, v in sorted(sizes.items())}), "euler": len(X) - E + len(faces)})
    write(hrow, OUT / "hulls.parquet")
    print(f"  hulls: {[(r['name'], r['corners_on_faces'], r['edges'], r['faces']) for r in hrow][:4]} ... [{time.time() - t0:.0f}s]", flush=True)
    rng = np.random.default_rng(50)
    rrow = []
    for kind in ("square", "triangle", "disk"):
        for n in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6):
            h = random_hull_sizes(kind, n, 400, rng)
            rrow.append({"region": kind, "points": n, "sets": 400, "mean_hull_corners": float(h.mean()), "standard_error": float(h.std(ddof=1) / math.sqrt(len(h))),
                         "variance": float(h.var(ddof=1))})
        print(f"  random hulls {kind} [{time.time() - t0:.0f}s]", flush=True)
    write(rrow, OUT / "random_hulls.parquet")
    for kind in ("square", "triangle", "disk"):
        r = [x for x in rrow if x["region"] == kind]
        xs = np.log([x["points"] for x in r])
        ys = np.array([x["mean_hull_corners"] for x in r])
        log[f"{kind}_slope_against_ln_n"] = float(np.polyfit(xs, ys, 1)[0])
        log[f"{kind}_slope_log_log"] = float(np.polyfit(xs, np.log(ys), 1)[0])

    # ---- 2. sorting
    lrow = []
    for s in sorted(exp["C2"]["permutohedra"]):
        X, pairs = graph(s)
        d = shortest_path(adjacency(len(X), pairs), method="D", unweighted=True, indices=0).astype(int)
        layers = np.bincount(d).tolist()
        lrow.append({"shape": s, "objects": exp["C2"]["permutohedra"][s], "corners": len(X), "layers": layers, "mean_distance": float(d.mean())})
    write(lrow, OUT / "permutohedron_layers.parquet")
    srow = []
    for n in range(1, 10):
        for name, f in (("binary insertion", binary_insertion), ("merge sort", merge_sort), ("Ford-Johnson", ford_johnson)):
            w, avg = worst_case(f, n)
            srow.append({"n": n, "method": name, "worst_case": w, "average": avg, "information_bound": math.ceil(math.log2(math.factorial(n)) - 1e-12) if n > 1 else 0})
        print(f"  sorting n = {n} [{time.time() - t0:.0f}s]", flush=True)
    write(srow, OUT / "sorting.parquet")

    # ---- 3. Gray codes and Hamiltonian cycles
    grow = []
    cubes = {s["dim"]: k for k, s in shapes.items() if s["regular"] and s["vertices"] == 2 ** s["dim"] and s["dim"] >= 2 and (s["dim"] == 2 or s["f_vector"][-1] == 2 * s["dim"])}
    for d in exp["C3"]["gray_dims"]:
        X = coordinates(cubes[d], d)
        ok_coords = bool(np.abs(np.abs(X) - 1).max() < 1e-9)
        index = {tuple((X[i] > 0).astype(int)): i for i in range(len(X))}
        seq = [index.get(tuple((((i ^ (i >> 1)) >> b) & 1) for b in range(d))) for i in range(2 ** d)]
        steps = [float(np.linalg.norm(X[seq[i]] - X[seq[(i + 1) % len(seq)]])) for i in range(len(seq))] if None not in seq else []
        grow.append({"d": d, "shape": cubes[d], "coordinates_are_plus_minus_1": ok_coords, "all_corners_once": None not in seq and len(set(seq)) == 2 ** d,
                     "every_step_one_edge": bool(steps) and max(abs(x - 2) for x in steps) < 1e-9})
    write(grow, OUT / "gray_codes.parquet")
    names = {s["name"]: k for k, s in shapes.items() if s["name"]}
    crow = []
    for nm in exp["C3"]["hamiltonian_cycles_recalled"]:
        X, pairs = graph(names[nm])
        t1 = time.time()
        crow.append({"name": nm, "shape": names[nm], "corners": len(X), "hamiltonian_cycles": count_hamiltonian_cycles(neighbours(len(X), pairs)), "seconds": time.time() - t1})
    for s in ("3d-0004", "3d-0005", "4d-0002", "4d-0001"):
        X, pairs = graph(s)
        t1 = time.time()
        crow.append({"name": shapes[s]["name"], "shape": s, "corners": len(X), "hamiltonian_cycles": count_hamiltonian_cycles(neighbours(len(X), pairs)), "seconds": time.time() - t1})
    write(crow, OUT / "hamiltonian_counts.parquet")
    print(f"  Hamiltonian counts: {[(r['name'], r['hamiltonian_cycles']) for r in crow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. automorphisms
    arow = []
    for s in sorted(exp["C4"]["automorphisms"]):
        X, pairs = graph(s)
        nb = neighbours(len(X), pairs)
        t1 = time.time()
        arow.append({"shape": s, "name": shapes[s]["name"], "corners": len(X), "automorphisms": count_automorphisms(nb),
                     "stop1_group_order": shapes[s]["largest_constructing_group_order"], "colour_refinement_classes": colour_refinement_classes(nb), "seconds": time.time() - t1})
        print(f"    {s} {shapes[s]['name']}: {arow[-1]['automorphisms']} [{time.time() - t0:.0f}s]", flush=True)
    write(arow, OUT / "automorphisms.parquet")
    xrow = []
    for s in sorted(k for k, v in shapes.items() if v["dim"] == 4 and v["vertices"] <= 600 and k not in exp["C4"]["automorphisms"]):
        X, pairs = graph(s)
        t1 = time.time()
        xrow.append({"shape": s, "corners": len(X), "automorphisms": count_automorphisms(neighbours(len(X), pairs)),
                     "stop1_group_order": shapes[s]["largest_constructing_group_order"], "seconds": time.time() - t1})
    write(xrow, OUT / "automorphisms_4d_sweep.parquet")
    print(f"  automorphisms: sweep of {len(xrow)} 4D shapes, larger than stop 1's order on {sum(r['automorphisms'] > r['stop1_group_order'] for r in xrow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. sorting networks
    nrow = []
    for n in (2, 4, 8, 16):
        bits = ((np.arange(2 ** n)[:, None] >> np.arange(n)[None, :]) & 1).astype(np.int8)
        for name, net in (("Batcher odd-even merge", batcher(n)), ("bitonic", bitonic(n))):
            out = run_network(net, bits)
            perms_ok = None
            if n <= 8:
                P = np.array(list(itertools.permutations(range(n))), dtype=np.int8)
                perms_ok = bool((np.diff(run_network(net, P), axis=1) >= 0).all())
            nrow.append({"n": n, "network": name, "comparators": len(net), "depth": depth(net, n), "sorts_all_01_inputs": bool((np.diff(out, axis=1) >= 0).all()),
                         "sorts_all_permutations": perms_ok})
    write(nrow, OUT / "sorting_networks.parquet")

    # ---- 6. Boolean functions on the cube
    brow = []
    prev = None
    for n in range(0, 7):
        if n <= 5:
            fs = monotone_functions(n)
            count = len(fs)
            brute = None
            if n <= 4:
                N = 1 << n
                brute = sum(1 for f in range(1 << N) if all(not ((f >> x) & 1) or ((f >> (x | (1 << b))) & 1) for x in range(N) for b in range(n)))
            prev = fs
        else:
            count = count_monotone_by_doubling(prev)
            brute = None
        brow.append({"n": n, "monotone_functions": count, "by_brute_force": brute})
    write(brow, OUT / "dedekind.parquet")
    hrow2 = [{"n": n, "subset_size": 2 ** (n - 1) + 1, "smallest_largest_degree": min_max_degree(n), "huang_bound": math.sqrt(n)} for n in (2, 3, 4)]
    write(hrow2, OUT / "sensitivity.parquet")
    print(f"  Dedekind {[r['monotone_functions'] for r in brow]}; sensitivity {[r['smallest_largest_degree'] for r in hrow2]} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
