"""Stop 57 build: order, lattices, ordered algebraic structures. Writes data/order/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.order import (boolean_width, chain_counts, eulerian_check, face_lattice, farey, ford_tangent, hook_count, partitions, tamari, totient_sum,
                         weak_order)

OUT = Path("data/order")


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
    exp = json.load(open("data/expected/stop-57.json"))
    shapes = {s["shape"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist()}

    # ---- 1. face lattices
    frow = []
    for sid in exp["O1"]["shapes"]:
        d = shapes[sid]["dim"]
        faces = face_lattice(coordinates(sid, d))
        counts = [sum(1 for r in faces.values() if r == k) for k in range(1, d + 1)]
        checked, bad = eulerian_check(faces)
        frow.append({"shape": sid, "name": shapes[sid]["name"], "dim": d, "faces_by_rank": json.dumps(counts), "stop1_f_vector": json.dumps(shapes[sid]["f_vector"]),
                     "intervals_checked": checked, "intervals_not_eulerian": bad})
        print(f"    {sid} {shapes[sid]['name']}: {counts}, {checked} intervals, {bad} bad [{time.time() - t0:.0f}s]", flush=True)
    write(frow, OUT / "face_lattices.parquet")

    # ---- 2. weak order
    wrow = []
    for n in (3, 4, 5):
        size, covers, lattice, mobius_ok, nonzero = weak_order(n)
        wrow.append({"n": n, "elements": size, "covers": covers, "lattice": lattice, "mobius_is_parabolic_rule": mobius_ok, "nonzero_mobius_from_identity": nonzero})
    write(wrow, OUT / "weak_order.parquet")
    print(f"  weak order {wrow} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Boolean widths
    write([{"n": n, "width": boolean_width(n), "sperner": math.comb(n, n // 2)} for n in range(1, 8)], OUT / "boolean_width.parquet")

    # ---- 4. Young's lattice
    f = chain_counts(10)
    yrow = []
    for n in range(1, 11):
        lams = list(partitions(n))
        yrow.append({"n": n, "partitions": len(lams), "chains_equal_hooks": all(f[l] == hook_count(l) for l in lams), "sum_of_squares": sum(f[l] ** 2 for l in lams),
                     "largest_chain_count": max(f[l] for l in lams)})
    write(yrow, OUT / "young.parquet")

    # ---- 5. Tamari
    trow = []
    for n in range(1, 7):
        size, intervals, lattice = tamari(n)
        trow.append({"n": n, "elements": size, "intervals": intervals, "lattice": lattice})
    write(trow, OUT / "tamari.parquet")
    print(f"  Tamari {[(r['n'], r['elements'], r['intervals'], r['lattice']) for r in trow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. Farey and Ford
    bad, pairs = 0, 0
    for n in range(1, 101):
        F = farey(n)
        for (a, b), (c, d) in zip(F, F[1:]):
            pairs += 1
            bad += b * c - a * d != 1
    F100 = farey(100)
    log.update({"farey_10_length": len(farey(10)), "farey_1000_length": 1 + totient_sum(1000), "farey_1000_listed": len(farey(1000)), "neighbour_pairs_checked": pairs,
                "neighbour_pairs_failing": bad, "ford_pairs_checked": len(F100) - 1, "ford_pairs_tangent": sum(ford_tangent(a, b, c, d) for (a, b), (c, d) in zip(F100, F100[1:]))})
    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"  Farey {log} [{time.time() - t0:.0f}s]", flush=True)


if __name__ == "__main__":
    main()
