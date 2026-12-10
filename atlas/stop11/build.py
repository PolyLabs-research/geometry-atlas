"""Stop 11 build: the orbit category of the 600-cell's group, a functor to chain complexes, mapping cones,
a natural transformation, group homology from two resolutions, and the atlas itself as a category.

  uv run python -m atlas.stop11.build

Reads data/topology (through the same construction), and the schemas of every earlier stop. Writes data/category/*.parquet.
"""
import json
import random
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import ConvexHull

from atlas.category import (Lattice, Quotient, abelian_quotient, arrows, bar_matrices, cell_map, commutator_subgroup, cone_homology,
                            conjugate, fundamental_cycle, homology_from, is_chain_map, path_chain, paths_from, smith_sparse)
from atlas.lie import inverse
from atlas.topology import binary_icosahedral, faces_of_simplices, group_name, multiplication_table, subgroup_classes

OUT = Path("data/category")
BAR_LIMIT = 24                                                       # largest subgroup order given the bar resolution
STOP_DIRS = ["coxeter", "lie", "harmonic", "summability", "combinatorics", "special", "numbers", "linear", "ktheory", "topology"]
DECLARED = {"shape": ("coxeter/shapes", "shape"), "group": ("coxeter/groups", "group"), "algebra": ("lie/algebras", "algebra"),
            "construction": ("coxeter/constructions", "construction"), "coxeter_group": ("coxeter/groups", "group"),
            "weyl_group": ("coxeter/groups", "group")}


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def name_of(factors):
    return " + ".join(f"Z{t}" for t in factors) if factors else "0"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    rng = random.Random(11)
    log = {}

    # ---- the group, the 600-cell, the 12 quotient complexes (as in stop 10)
    Q = binary_icosahedral()
    T = multiplication_table(Q)
    n = len(Q)
    e = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    inv = [int(np.where(T[i] == e)[0][0]) for i in range(n)]
    simp = faces_of_simplices(sorted({tuple(sorted(map(int, s))) for s in ConvexHull(Q).simplices}))
    classes, _ = subgroup_classes(T, e)
    subs = [H for H, _ in classes]
    orders = [len(H) for H in subs]
    N = len(subs)
    X = [Quotient(simp, [T[g] for g in sorted(H)]) for H in subs]
    comm = [commutator_subgroup(T, inv, H, e) for H in subs]
    ab = [abelian_quotient(T, H, comm[i], e) for i, H in enumerate(subs)]
    spaces = {r["subgroup_order"]: r for r in pq.read_table("data/topology/spherical_spaces.parquet").to_pylist()}
    log["stop10_join"] = {"cells_equal": all(X[i].cells == spaces[orders[i]]["cells"] for i in range(N)),
                          "abelianised_equal": all(ab[i] == spaces[orders[i]]["subgroup_made_abelian"] for i in range(N))}
    mu_up = fundamental_cycle(simp[3])
    tet_number = {s: a for a, s in enumerate(simp[3])}
    mu = [np.array([mu_up[tet_number[s]] for s in x.reps[3]], dtype=np.int64) for x in X]
    ok_mu = True
    for i, x in enumerate(X):
        total = np.zeros(x.cells[3], dtype=np.int64)
        for s, c in zip(simp[3], mu_up):
            ri, sg = x.where[3][s]
            total[ri] += c * sg
        ok_mu &= bool((total == orders[i] * mu[i]).all())
    log["fundamental_cycle_projects_to_order_times_generator"] = ok_mu
    print(f"  12 quotient complexes [{time.time() - t0:.0f}s]", flush=True)

    # ---- 1. the orbit category: objects, arrows, composition
    arr = {(i, j): arrows(T, inv, subs[i], subs[j]) for i in range(N) for j in range(N)}
    marks = [[len(arr[i, j]) for j in range(N)] for i in range(N)]
    coset_rep = lambda j, a: min(int(T[a, k]) for k in subs[j])
    members = [sorted(H) for H in subs]
    comp_rows, well_defined, identity_ok = [], True, True
    for i in range(N):
        for j in range(N):
            for a in arr[i, j]:
                identity_ok &= coset_rep(j, int(T[min(subs[i]), a])) == a and coset_rep(j, int(T[a, min(subs[j])])) == a
                for k in range(N):
                    for b in arr[j, k]:
                        c = coset_rep(k, int(T[a, b]))
                        a2 = int(T[a, rng.choice(members[j])])  # another element of the same coset aK
                        b2 = int(T[b, rng.choice(members[k])])
                        well_defined &= c in arr[i, k] and coset_rep(k, int(T[a2, b2])) == c
                        comp_rows.append({"source_order": orders[i], "middle_order": orders[j], "target_order": orders[k], "first": a, "second": b, "composite": c})
    triples, assoc = 0, True
    all_arrows = [(i, j, a) for (i, j), v in arr.items() for a in v]
    while triples < 20000:
        i, j, a = rng.choice(all_arrows)
        k = rng.randrange(N)
        if not arr[j, k]:
            continue
        b = rng.choice(arr[j, k])
        l = rng.randrange(N)
        if not arr[k, l]:
            continue
        c = rng.choice(arr[k, l])
        assoc &= coset_rep(l, int(T[coset_rep(k, int(T[a, b])), c])) == coset_rep(l, int(T[a, coset_rep(l, int(T[b, c]))]))
        triples += 1
    log["category"] = {"objects": N, "arrows": sum(map(sum, marks)), "isomorphisms": sum(marks[i][i] for i in range(N)), "composable_pairs": len(comp_rows),
                       "composition_well_defined": well_defined, "identities": identity_ok, "associative_on_sampled_triples": assoc, "triples_sampled": triples}
    write(comp_rows, OUT / "compositions.parquet")
    write([{"source_order": orders[i], "target_order": orders[j], "arrows": marks[i][j]} for i in range(N) for j in range(N)], OUT / "table_of_marks.parquet")
    print(f"  category: {log['category']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. products of G-sets (the Burnside ring) and the lattice of all subgroups
    kind = {}
    for i, H in enumerate(subs):
        for g in range(n):
            kind[conjugate(T, inv, g, H)] = i
    brow = []
    for i in range(N):
        for j in range(i, N):
            seen, parts = set(), Counter()
            for g in range(n):
                if g in seen:
                    continue
                seen |= {int(T[T[h, g], k]) for h in subs[i] for k in subs[j]}
                parts[kind[subs[i] & conjugate(T, inv, inv[g], subs[j])]] += 1
            points = sum(c * n // orders[k] for k, c in parts.items())
            mult = all(marks[l][i] * marks[l][j] == sum(c * marks[l][k] for k, c in parts.items()) for l in range(N))
            brow.append({"order_1": orders[i], "order_2": orders[j], "double_cosets": sum(parts.values()),
                         "decomposition": json.dumps({str(orders[k]): c for k, c in sorted(parts.items())}),
                         "points": points, "points_expected": (n // orders[i]) * (n // orders[j]), "marks_multiply": mult})
    write(brow, OUT / "burnside_products.parquet")
    all_subs = sorted(kind, key=lambda S: (len(S), sorted(S)))
    moebius = {}
    for S in all_subs:                                               # mu(1, S): sum over all R inside S is 0 unless S is trivial
        moebius[S] = 1 if len(S) == 1 else -sum(moebius[R] for R in all_subs if len(R) < len(S) and R <= S)
    zeta_inverse = inverse([[Fraction(x) for x in row] for row in marks])
    log["extras"] = {"subgroups": len(all_subs), "moebius_trivial_to_whole_group": moebius[subs[-1]],
                     "euler_characteristic_of_the_category": str(sum(sum(row) for row in zeta_inverse))}
    normaliser = [sum(1 for g in range(n) if conjugate(T, inv, g, H) == H) for H in subs]
    write([{"subgroup_order": orders[i], "conjugates": classes[i][1], "normaliser_order": normaliser[i], "automorphisms": marks[i][i],
            "arrows_out": sum(marks[i]), "arrows_in": sum(marks[l][i] for l in range(N)), "made_abelian": ab[i],
            "commutator_subgroup_order": len(comm[i]), "moebius_from_trivial": moebius[subs[i]], "elements": sorted(subs[i])} for i in range(N)],
          OUT / "orbit_objects.parquet")
    print(f"  Burnside products: {len(brow)} pairs; extras {log['extras']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. the functor to chain complexes
    F = {(i, j, a): cell_map(X[i], X[j], T[inv[a]]) for i, j, a in all_arrows}
    chain_ok = {key: is_chain_map(X[key[0]], X[key[1]], f) for key, f in F.items()}
    ident = all(all((f[k][0] == np.arange(X[i].cells[k])).all() and (f[k][1] == 1).all() for k in range(4))
                for (i, j, a), f in F.items() if i == j and a == min(subs[i]))
    functorial = True
    lookup = {o: i for i, o in enumerate(orders)}
    for r in comp_rows:
        i, j, k = lookup[r["source_order"]], lookup[r["middle_order"]], lookup[r["target_order"]]
        f, g, h = F[i, j, r["first"]], F[j, k, r["second"]], F[i, k, r["composite"]]
        for d in range(4):
            if not ((g[d][0][f[d][0]] == h[d][0]).all() and (f[d][1] * g[d][1][f[d][0]] == h[d][1]).all()):
                functorial = False
    log["functor"] = {"arrows": len(F), "all_chain_maps": all(chain_ok.values()), "identities_to_identities": ident,
                      "composition_respected": functorial, "pairs_checked": len(comp_rows)}
    print(f"  functor: {log['functor']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. the natural transformation (paths from 1 to h) and 5. what homology does to each arrow
    paths = paths_from(simp[1], n, e)
    lattice = [Lattice(x.cols[2]) for x in X]
    z = [{h: path_chain(X[i], paths[h]) for h in subs[i]} for i in range(N)]
    minus = lambda u, v: {k: u.get(k, 0) - v.get(k, 0) for k in set(u) | set(v) if u.get(k, 0) != v.get(k, 0)}
    hrow = []
    for i in range(N):
        cycles = True
        for h in subs[i]:
            bd = Counter()
            for edge, c in z[i][h].items():
                for v, s in X[i].cols[1][edge].items():
                    bd[v] += c * s
            cycles &= not any(bd.values())
        hom = all(lattice[i].contains(minus(z[i][int(T[h1, h2])], {k: z[i][h1].get(k, 0) + z[i][h2].get(k, 0) for k in set(z[i][h1]) | set(z[i][h2])}))
                  for h1 in subs[i] for h2 in subs[i])
        ker = all(lattice[i].contains(z[i][h]) == (h in comm[i]) for h in subs[i])
        h1_order = int(np.prod(spaces[orders[i]]["h1_invariant_factors"])) if spaces[orders[i]]["h1_invariant_factors"] else 1
        hrow.append({"subgroup_order": orders[i], "loops_are_cycles": cycles, "homomorphism": hom, "kernel_is_commutator_subgroup": ker,
                     "classes_reached": orders[i] // len(comm[i]), "order_of_h1": h1_order, "onto": orders[i] // len(comm[i]) == h1_order,
                     "pairs_checked": orders[i] ** 2})
    write(hrow, OUT / "hurewicz.parquet")
    print(f"  path rule on 12 spaces [{time.time() - t0:.0f}s]", flush=True)

    arows = []
    for i, j, a in all_arrows:
        f = F[i, j, a]
        image = np.zeros(X[j].cells[3], dtype=np.int64)
        np.add.at(image, f[3][0], f[3][1] * mu[i])
        nz = np.nonzero(mu[j])[0][0]
        degree = int(image[nz] // mu[j][nz])
        degree_ok = bool((image == degree * mu[j]).all())
        him = conjugate(T, inv, a, subs[i])
        big = frozenset(int(T[h, c]) for h in him for c in comm[j])
        coker = abelian_quotient(T, subs[j], big, e)
        inside = frozenset(h for h in subs[i] if int(T[T[inv[a], h], a]) in comm[j])
        kernel = abelian_quotient(T, inside, comm[i], e)
        cone = [group_name(*h) for h in cone_homology(X[i], X[j], f)]
        index = orders[j] // orders[i]
        natural = all(lattice[j].contains(minus(path_chain(X[j], paths[h], T[inv[a]]), z[j][int(T[T[inv[a], h], a])])) for h in subs[i])
        arows.append({"source_order": orders[i], "target_order": orders[j], "coset": a, "isomorphism": i == j, "index": index,
                      "chain_map": chain_ok[i, j, a], "degree_in_dimension_3": degree, "degree_is_exact_multiple": degree_ok,
                      "kernel_on_h1": kernel, "cokernel_on_h1": coker, "cone_homology": cone,
                      "cone_as_expected": cone == ["0", name_of(coker), name_of(kernel), "0" if index == 1 else f"Z{index}", "0"],
                      "cone_has_no_homology": cone == ["0"] * 5, "natural": natural, "loops_checked": orders[i]})
    write(arows, OUT / "arrows.parquet")
    print(f"  {len(arows)} arrows: cones and naturality [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. group homology from the spliced resolution and from the bar resolution; 7. cohomology of the spaces
    grow = []
    for i, x in enumerate(X):
        d = {1: x.rows(1), 2: x.rows(2), 3: x.rows(3),
             0: [{v: int(orders[i] * mu[i][t]) for v in range(x.cells[0])} for t in range(x.cells[3])]}   # vertices -> order * fundamental cycle
        info = {k: smith_sparse(m) for k, m in d.items()}
        hom = []
        for deg in range(9):
            below = info[deg % 4][0] if deg else 0
            above = info[(deg + 1) % 4]
            hom.append(group_name(x.cells[deg % 4] - below - above[0], above[1]))
        co = {k: smith_sparse(x.transposed(k + 1)) for k in range(3)}  # cochains in degree k -> degree k + 1
        cohom = [group_name(x.cells[k] - (co[k][0] if k < 3 else 0) - (co[k - 1][0] if k else 0), co[k - 1][1] if k else []) for k in range(4)]
        bar, secs = None, None
        if 1 < orders[i] <= BAR_LIMIT:
            t1 = time.time()
            cells, mats = bar_matrices(T, subs[i], e, 4)
            bar = [group_name(*h) for h in homology_from(cells, mats)]
            secs = round(time.time() - t1, 2)
            print(f"    bar resolution, order {orders[i]}: {cells[4]:,} generators in degree 4, {bar}, {secs} s", flush=True)
        grow.append({"subgroup_order": orders[i], "made_abelian": name_of(ab[i]), "group_homology_degrees_0_to_8": hom,
                     "bar_resolution_degrees_0_to_3": bar, "bar_seconds": secs, "space_cohomology": cohom})
    write(grow, OUT / "group_homology.parquet")
    print(f"  group homology [{time.time() - t0:.0f}s]", flush=True)

    # ---- 8. the atlas as a category: tables, join columns, triangles
    tables, columns = {}, {}
    for d in STOP_DIRS:
        for p in sorted(Path("data", d).glob("*.parquet")):
            pf = pq.ParquetFile(p)
            tables[f"{d}/{p.stem}"] = (pf.metadata.num_rows, pf.schema_arrow.names, p)
    read = lambda t, c: pq.read_table(tables[t][2], columns=[c]).column(c).to_pylist()
    keysets, key_unique = {}, {}
    for t, c in sorted(set(DECLARED.values())):
        vals = read(t, c)
        keysets[t, c], key_unique[f"{t}.{c}"] = set(vals), len(vals) == len(set(vals))
    srow, trow = [], []
    for t, (rows, names, _) in tables.items():
        for c in names:
            if c not in DECLARED or DECLARED[c] == (t, c):
                continue
            vals = read(t, c)
            columns[t, c] = vals
            present = [v for v in vals if v is not None]
            dangling = sorted({str(v) for v in present if not isinstance(v, str) or v not in keysets[DECLARED[c]]})
            srow.append({"table": t, "column": c, "target": DECLARED[c][0], "target_key": DECLARED[c][1], "rows": rows, "distinct_values": len(set(map(str, present))),
                         "missing": rows - len(present), "dangling_values": len(dangling), "examples_of_dangling": json.dumps(dangling[:5]),
                         "total_function": not dangling and len(present) == rows})
    write(srow, OUT / "schema_arrows.parquet")
    write([{"table": t, "rows": rows, "columns": len(names), "declared_arrows": sum(1 for s in srow if s["table"] == t)} for t, (rows, names, _) in tables.items()],
          OUT / "schema_tables.parquet")
    for (t, c1) in list(columns):
        mid, mid_key = DECLARED[c1]
        for c3 in tables[mid][1]:
            if c3 not in DECLARED or DECLARED[c3] == (mid, c3):
                continue
            for c2 in tables[t][1]:
                if (t, c2) in columns and c2 != c1 and DECLARED[c2] == DECLARED[c3]:
                    through = dict(zip(read(mid, mid_key), read(mid, c3)))
                    pairs = list(zip(columns[t, c1], columns[t, c2]))
                    trow.append({"table": t, "first": c1, "through": mid, "then": c3, "direct": c2, "rows": len(pairs),
                                 "mismatches": sum(1 for u, v in pairs if through.get(u) != v)})
    write(trow if trow else [{"table": "", "first": "", "through": "", "then": "", "direct": "", "rows": 0, "mismatches": 0}], OUT / "schema_triangles.parquet")
    log["schema"] = {"tables": len(tables), "rows_in_all_tables": sum(v[0] for v in tables.values()), "arrows": len(srow), "total": sum(s["total_function"] for s in srow),
                     "keys_unique": key_unique, "triangles": len(trow), "triangle_rows": sum(r["rows"] for r in trow), "triangle_mismatches": sum(r["mismatches"] for r in trow)}
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
