"""Stop 51 build: information and communication, circuits. Writes data/coding/."""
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

from atlas.coding import (balls_cover_once, blahut_arimoto, code_automorphisms, construction_a, covers_each_once, gf2_mod, gf2_mul, hamming_code,
                          independence_number, isomorphic_blocks, lovasz_theta_symmetric, lovasz_theta_ternary, perfect_parameters, popcount, supports, weight_counts)
from atlas.oprog import adjacency, edge_graph

OUT = Path("data/coding")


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

    # ---- 1. Hamming codes
    hrow = []
    codes = {}
    for r in (2, 3, 4):
        n, C = hamming_code(r)
        codes[n] = C
        dmin = int(popcount(C[C != 0]).min())
        hrow.append({"n": n, "words": int(len(C)), "minimum_distance": dmin, "perfect": balls_cover_once(C, n, 1), "weights": json.dumps(weight_counts(C))})
    ext = np.array([int(c) | ((bin(int(c)).count("1") % 2) << 7) for c in codes[7]], dtype=np.int64)
    log["extended_hamming_weights"] = weight_counts(ext)
    write(hrow, OUT / "hamming.parquet")
    fano = supports(codes[7], 3)
    inc = [r for r in pq.read_table("data/combinatorics/incidences.parquet").to_pylist() if r["geometry"] == "PG(2,2)"]
    pg = [[x["point"] for x in inc if x["block"] == b] for b in sorted({x["block"] for x in inc})]
    perm = isomorphic_blocks(fano, pg, 7)
    log["hamming7_weight3_supports"] = fano
    log["hamming7_triple_system"] = covers_each_once(fano, 7, 2)
    log["hamming7_relabelling_to_stop5_pg22"] = perm
    log["hamming7_code_automorphisms"] = code_automorphisms(codes[7], 7)
    lines15 = supports(codes[15], 3)
    log["hamming15_weight3_words"] = len(lines15)
    log["hamming15_pairs_once"] = covers_each_once(lines15, 15, 2)
    print(f"  Hamming: {[(r['n'], r['words'], r['minimum_distance'], r['perfect']) for r in hrow]}; automorphisms {log['hamming7_code_automorphisms']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. Golay
    g = sum(1 << e for e in (0, 2, 4, 5, 6, 10, 11))
    log["golay_g_divides_x23_minus_1"] = gf2_mod((1 << 23) | 1, g) == 0
    G = np.array([gf2_mul(m, g) for m in range(1 << 12)], dtype=np.int64)
    pats = [sum(1 << j for j in s) for t in range(4) for s in itertools.combinations(range(23), t)]
    syn = {gf2_mod(e, g) for e in pats}
    G24 = np.array([int(c) | ((bin(int(c)).count("1") % 2) << 23) for c in G], dtype=np.int64)
    octads, heptads = supports(G24, 8), supports(G, 7)
    grow = [{"code": "[23,12,7]", "words": int(len(set(G.tolist()))), "minimum_distance": int(popcount(G[G != 0]).min()), "weights": json.dumps(weight_counts(G))},
            {"code": "[24,12,8]", "words": int(len(set(G24.tolist()))), "minimum_distance": int(popcount(G24[G24 != 0]).min()), "weights": json.dumps(weight_counts(G24))}]
    write(grow, OUT / "golay.parquet")
    log.update({"golay_error_patterns": len(pats), "golay_distinct_syndromes": len(syn), "octads": len(octads), "octads_S5_8_24": covers_each_once(octads, 24, 5),
                "heptads": len(heptads), "heptads_S4_7_23": covers_each_once(heptads, 23, 4)})
    print(f"  Golay: {[(r['code'], r['words'], r['minimum_distance']) for r in grow]}, syndromes {len(syn)}, S(5,8,24) {log['octads_S5_8_24']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Construction A
    X = construction_a(ext, 8)
    norms = (X ** 2).sum(1) / 2
    shells = Counter(norms.tolist())
    log["construction_a_shells"] = {str(int(k)): int(v) for k, v in sorted(shells.items())}
    log["construction_a_covolume"] = (2 ** 8 / len(ext)) / (math.sqrt(2) ** 8)
    m = X[norms == 2] / math.sqrt(2)
    ip = Counter(np.round(m @ m.T).astype(int).ravel().tolist())
    Y = coordinates("8d-0011", 8)
    Y = Y - Y.mean(axis=0)
    Y = Y * math.sqrt(2) / np.linalg.norm(Y, axis=1)[:, None]
    ip1 = Counter(np.round(Y @ Y.T, 9).ravel().tolist())
    log["construction_a_inner_products_per_vector"] = {str(k): v // 240 for k, v in sorted(ip.items())}
    log["stop1_8d0011_inner_products_per_vector"] = {str(k): v // len(Y) for k, v in sorted(ip1.items())}
    print(f"  Construction A: shells {log['construction_a_shells']}, inner products {log['construction_a_inner_products_per_vector']}, stop 1 {log['stop1_8d0011_inner_products_per_vector']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. perfect parameters
    pp = perfect_parameters(1000, 10)
    write([{"n": n, "t": t, "ball_volume": str(v), "log2": int(math.log2(v))} for n, t, v in pp], OUT / "perfect_parameters.parquet")
    log["t1_lengths_to_1000"] = [n for n in range(3, 1001) if (n + 1) & n == 0]

    # ---- 5. channels
    crow = []
    for p in (0.01, 0.05, 0.11, 0.2, 0.3):
        c, q, gap = blahut_arimoto([[1 - p, p], [p, 1 - p]])
        crow.append({"channel": "symmetric", "parameter": p, "capacity": c, "p_input_1": float(q[1]), "bound_gap": gap})
    for e in (0.1, 0.3, 0.5):
        c, q, gap = blahut_arimoto([[1 - e, e, 0], [0, e, 1 - e]])
        crow.append({"channel": "erasure", "parameter": e, "capacity": c, "p_input_1": float(q[1]), "bound_gap": gap})
    for p in (0.1, 0.3, 0.5):
        c, q, gap = blahut_arimoto([[1, 0], [p, 1 - p]])
        crow.append({"channel": "Z", "parameter": p, "capacity": c, "p_input_1": float(q[1]), "bound_gap": gap})
    write(crow, OUT / "channels.parquet")
    brow = []
    for p in (0.01, 0.1):
        fail = 0.0
        for e in range(128):
            s = 0
            for j in range(7):
                if (e >> j) & 1:
                    s ^= j + 1
            decoded_error = e ^ (1 << (s - 1)) if s else e
            if decoded_error != 0:
                w = bin(e).count("1")
                fail += p ** w * (1 - p) ** (7 - w)
        brow.append({"p": p, "block_error": fail})
    write(brow, OUT / "hamming_block_error.parquet")

    # ---- 6. Lovasz theta
    trow = []
    for n in (5, 7, 9, 11):
        A = np.zeros((n, n))
        for i in range(n):
            A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
        th, x = lovasz_theta_symmetric(A)
        trow.append({"graph": f"cycle {n}", "corners": n, "theta": th, "best_x": x, "theta_ternary": lovasz_theta_ternary(A)[0], "independence": independence_number([int(sum(1 << j for j in range(n) if A[i, j])) for i in range(n)])})
    shapes = {s["name"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist() if s["name"]}
    for nm in ("tetrahedron", "octahedron", "cube", "icosahedron", "dodecahedron"):
        X = coordinates(shapes[nm]["shape"], 3)
        pairs, _ = edge_graph(X)
        A = adjacency(len(X), pairs).toarray()
        th, x = lovasz_theta_symmetric(A)
        trow.append({"graph": nm, "corners": len(X), "theta": th, "best_x": x, "theta_ternary": lovasz_theta_ternary(A)[0], "independence": independence_number([int(sum(1 << j for j in range(len(X)) if A[i, j])) for i in range(len(X))])})
    write(trow, OUT / "lovasz_theta.parquet")
    adj = []
    for a, b in itertools.product(range(5), repeat=2):
        m = 0
        for c, d in itertools.product(range(5), repeat=2):
            if (a, b) != (c, d) and (c - a) % 5 in (0, 1, 4) and (d - b) % 5 in (0, 1, 4):
                m |= 1 << (5 * c + d)
        adj.append(m)
    log["pentagon_strong_square_independence"] = independence_number(adj)
    print(f"  theta {[(r['graph'], round(r['theta'], 6), r['independence']) for r in trow]}; C5^2 alpha {log['pentagon_strong_square_independence']} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
