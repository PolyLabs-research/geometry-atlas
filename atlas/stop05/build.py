"""Stop 5 build: finite geometries and designs, matroids of mirrors, face-count vectors and descents.

  uv run python -m atlas.stop05.build

Reads data/coxeter and data/harmonic. Writes data/combinatorics/*.parquet and build_log.json.
"""
import json
import time
from math import factorial
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.arrangement import count_bases, flats, mirror_normals, moebius
from atlas.combinat import (Collineations, Field, affine_plane, bruck_ryser_excludes, design_check, g_conditions, h_simple,
                            h_simplicial, prime_power, projective_completion, projective_plane, projective_space_lines,
                            steiner_triple_systems)
from atlas.finite import PermGroup, generator_perms

OUT = Path("data/combinatorics")
QS, FLAT_CAP, BASES_CAP, ORDER_CAP = [2, 3, 4, 5, 7, 8, 9], 30_000, 3_000_000, 400_000


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), f"rows of {path} do not share one set of columns"
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def poly_from_roots(roots, sign=-1):
    """Coefficients, highest power first, of the product of (t + sign * m)."""
    c = [1]
    for m in roots:
        c = [a + sign * m * b for a, b in zip(c + [0], [0] + c)]
    return c


def designs(log):
    t0 = time.time()
    frows, grows, irows = [], [], []
    for q in QS:
        F = Field(q)
        frows.append({"q": q, "p": F.p, "e": F.e, "modulus": F.modulus,
                      "is_field": bool(all(F.mul[a, F.inv[a]] == 1 for a in range(1, q)))})
        todo = [(f"PG(2,{q})", "projective plane", projective_plane(F), F.e * q ** 3 * (q ** 3 - 1) * (q ** 2 - 1)),
                (f"AG(2,{q})", "affine plane", affine_plane(F), F.e * q ** 2 * (q ** 2 - 1) * (q ** 2 - q))]
        if q in (2, 3):
            todo.append((f"PG(3,{q})", "projective 3-space, points and lines", projective_space_lines(F),
                         F.e * q ** 6 * (q ** 4 - 1) * (q ** 3 - 1) * (q ** 2 - 1)))
        for name, kind, (v, blocks), formula in todo:
            t = time.time()
            par = design_check(v, blocks)
            if kind == "affine plane":      # symmetries counted on the plane completed with its points at infinity
                v2, blocks2, colour = projective_completion(v, blocks)
                assert design_check(v2, blocks2)["blocks_meet_in"] == [1]
                col = Collineations(v2, blocks2, colour)
            else:
                col = Collineations(v, blocks)
            aut, base = col.order()
            grows.append({"geometry": name, "kind": kind, "q": q} | par |
                         {"symmetries": aut, "symmetries_by_formula": formula, "base_points": base, "searches": col.calls,
                          "seconds": round(time.time() - t, 2)})
            for j, b in enumerate(blocks):
                irows += [{"geometry": name, "block": j, "point": int(x)} for x in b]
            print(f"  {name}: v={v} b={len(blocks)} symmetries {aut:,} [{time.time() - t:.1f}s]", flush=True)
    write(frows, OUT / "fields.parquet")
    write(grows, OUT / "geometries.parquet")
    write(irows, OUT / "incidences.parquet")
    srows = []
    for v in (7, 9):
        n, one = steiner_triple_systems(v)
        aut, _ = Collineations(v, one).order()
        srows.append({"points": v, "labelled_systems": n, "symmetries_of_one": aut, "v_factorial_over_symmetries": factorial(v) // aut,
                      "unique": n == factorial(v) // aut, "one_system": json.dumps(one)})
    write(srows, OUT / "steiner_triple_systems.parquet")
    prow = []
    for n in range(2, 31):
        pp, br = prime_power(n) is not None, bruck_ryser_excludes(n)
        status = "exists" if pp else ("excluded by Bruck-Ryser" if br else ("excluded by computer search" if n == 10 else "open"))
        prow.append({"order": n, "prime_power": pp, "bruck_ryser_excludes": br, "status": status,
                     "status_known_by": "computed here" if (pp or br) else "from memory"})
    write(prow, OUT / "plane_orders.parquet")
    log["designs"] = {"geometries": len(grows), "incidences": len(irows), "seconds": round(time.time() - t0, 1)}


def arrangements(log, groups, s3):
    t0 = time.time()
    arows, frows = [], []
    for g in groups:
        t = time.time()
        name, M, n = g["group"], np.array(json.loads(g["matrix"])), g["rank"]
        nm = mirror_normals(M)
        res = flats(nm, FLAT_CAP)
        if res is None:
            arows.append({"group": name, "rank": n, "mirrors": len(nm), "built": False, "flats": None, "flats_per_rank": None,
                          "characteristic_polynomial": None, "expected_polynomial": poly_from_roots(g["exponents"]),
                          "regions": None, "group_order": g["order"], "moebius_abs_per_rank": None,
                          "stop3_fixed_space_counts": s3[name]["fixed_space_counts"], "rank2_flat_sizes": None,
                          "pairs_of_mirrors": None, "pairs_covered_by_rank2_flats": None, "bases": None,
                          "seconds": round(time.time() - t, 2)})
            print(f"  {name}: more than {FLAT_CAP:,} flats, skipped", flush=True)
            continue
        masks, ranks, lower = res
        mu = moebius(ranks, lower)
        ranks_a = np.array(ranks)
        per = [int((ranks_a == k).sum()) for k in range(n + 1)]
        chi = [int(mu[ranks_a == k].sum()) for k in range(n + 1)]
        wabs = [int(np.abs(mu[ranks_a == k]).sum()) for k in range(n + 1)]
        sizes2 = sorted(bin(masks[i]).count("1") for i in np.where(ranks_a == 2)[0])
        hist = {}
        for s in sizes2:
            hist[str(s)] = hist.get(str(s), 0) + 1
        N = len(nm)
        arows.append({"group": name, "rank": n, "mirrors": N, "built": True, "flats": len(masks), "flats_per_rank": per,
                      "characteristic_polynomial": chi, "expected_polynomial": poly_from_roots(g["exponents"]),
                      "regions": abs(sum(c * (-1) ** (n - k) for k, c in enumerate(chi))), "group_order": g["order"],
                      "moebius_abs_per_rank": wabs, "stop3_fixed_space_counts": s3[name]["fixed_space_counts"],
                      "rank2_flat_sizes": json.dumps(hist), "pairs_of_mirrors": N * (N - 1) // 2,
                      "pairs_covered_by_rank2_flats": int(sum(s * (s - 1) // 2 for s in sizes2)),
                      "bases": count_bases(nm, BASES_CAP), "seconds": round(time.time() - t, 2)})
        for i in range(len(masks)):
            frows.append({"group": name, "flat": i, "rank": ranks[i], "mirrors": bin(masks[i]).count("1"),
                          "moebius": int(mu[i]), "mirror_set": format(masks[i], "x")})
        print(f"  {name}: {N} mirrors, {len(masks):,} flats [{time.time() - t:.1f}s]", flush=True)
    write(arows, OUT / "arrangements.parquet")
    write(frows, OUT / "flats.parquet")
    log["arrangements"] = {"groups": len(arows), "built": sum(a["built"] for a in arows), "flats": len(frows), "seconds": round(time.time() - t0, 1)}


def faces(log, groups):
    t0 = time.time()
    cons = pq.read_table("data/coxeter/constructions.parquet").to_pylist()
    byc = {c["construction"]: c for c in cons}
    shapes = pq.read_table("data/coxeter/shapes.parquet").to_pylist()
    hrows = []
    for s in shapes:
        d = s["dim"]
        if d < 2:
            continue
        c = byc[s["constructions"][0]]
        simple = c["vertex_degree"] == d
        simplicial = all(a["vertices"] == d for a in json.loads(c["facet_types"]))
        if not (simple or simplicial):
            continue
        h = h_simple(s["f_vector"]) if simple else h_simplicial(s["f_vector"])
        g, nonneg, mseq = g_conditions(h)
        hrows.append({"shape": s["shape"], "dim": d, "simple": simple, "simplicial": simplicial, "f_vector": s["f_vector"],
                      "h_vector": [str(x) for x in h], "g_vector": [str(x) for x in g],
                      "dehn_sommerville_ok": h == h[::-1], "g_nonnegative": nonneg, "m_sequence_ok": mseq})
    write(hrows, OUT / "shape_h_vectors.parquet")
    srows = []
    for g in groups:
        name, M, n = g["group"], np.array(json.loads(g["matrix"])), g["rank"]
        perms, deg, _ = generator_perms(M)
        grp = PermGroup(perms, deg, g["order"])
        des = np.bincount(grp.descents(), minlength=n + 1).tolist()
        lengths = np.bincount(grp.depth).tolist()
        expected = [1]
        for dgr in g["degrees"]:
            expected = np.convolve(expected, np.ones(dgr, dtype=np.int64)).astype(np.int64).tolist()
        f = byc[f"{name}:{'1' * n}"]["f_vector"]
        srows.append({"group": name, "rank": n, "order": g["order"], "descent_counts": des, "h_of_fully_ringed_polytope": h_simple(f),
                      "length_counts": lengths, "length_counts_from_degrees": expected, "longest_length": len(lengths) - 1,
                      "longest_elements": lengths[-1], "stop1_reflections": g["reflections"]})
        print(f"  {name}: descents {des[:6]}{'...' if n > 5 else ''}", flush=True)
    write(srows, OUT / "coxeter_statistics.parquet")
    log["faces"] = {"shapes_with_h": len(hrows), "simple": sum(r["simple"] for r in hrows), "simplicial": sum(r["simplicial"] for r in hrows),
                    "groups": len(srows), "seconds": round(time.time() - t0, 1)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    log, t0 = {}, time.time()
    groups = [g for g in pq.read_table("data/coxeter/groups.parquet").to_pylist()
              if g["kind"] == "finite" and g["order"] <= ORDER_CAP and g["rank"] <= 8]
    groups.sort(key=lambda g: (g["rank"], g["group"]))
    s3 = {g["group"]: g for g in pq.read_table("data/harmonic/finite_groups.parquet").to_pylist()}
    designs(log)
    arrangements(log, groups, s3)
    faces(log, groups)
    log["total_seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log))


if __name__ == "__main__":
    main()
