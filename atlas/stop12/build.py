"""Stop 12 build: a census of the 3-manifolds that the 600-cell's rotations cut out of the 3-sphere, their
fundamental groups and linking numbers; surfaces; products of spheres.

  uv run python -m atlas.stop12.build

Reads data/topology, data/coxeter, data/combinatorics, data/numbers. Writes data/manifolds/*.parquet.
"""
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import ConvexHull

from atlas.category import Quotient, fundamental_cycle
from atlas.manifolds import (Flags, Rotations, chain_homology, classes_of_subgroups, free_subgroups, group_order, linking_class,
                             local_table, presentation, product, psl2_surface, simplify_presentation, sphere)
from atlas.topology import abelianisation, binary_icosahedral, faces_of_simplices, generated, group_name, multiplication_table

OUT = Path("data/manifolds")
GROUP_LABEL = {(8, (2, 2)): "quaternion group", (12, (4,)): "binary dihedral of order 12", (20, (4,)): "binary dihedral of order 20",
               (24, (3,)): "binary tetrahedral", (120, ()): "binary icosahedral", (24, (2, 6)): "quaternion group x Z3",
               (40, (2, 10)): "quaternion group x Z5", (60, (20,)): "binary dihedral of order 12 x Z5",
               (60, (12,)): "binary dihedral of order 20 x Z3", (120, (15,)): "binary tetrahedral x Z5"}


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def names(hom):
    return [group_name(*h) for h in hom]


def complex_homology(top):
    """Homology of a simplicial complex given by its top simplices (sorted vertex tuples)."""
    simp = faces_of_simplices(top)
    n = 1 + max(v for s in top for v in s)
    X = Quotient(simp, [list(range(n))])
    return X.cells, chain_homology(X.cells, [X.rows(k) for k in range(1, len(X.cells))])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()

    # ---- the 600-cell and its rotations
    Q = binary_icosahedral()
    T = multiplication_table(Q)
    e = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    R = Rotations(Q, T, e)
    simp = faces_of_simplices(sorted({tuple(sorted(map(int, s))) for s in ConvexHull(Q).simplices}))
    flags = Flags(simp)

    # ---- 1. the census of freely acting subgroups
    found, n_rot, n_free, n_reps = free_subgroups(R)
    reps, mirror, sizes = classes_of_subgroups(R, found)
    kind_of = {}
    for i, m in enumerate(mirror):
        kind_of.setdefault(min(i, m), len(kind_of) + 1)
    log["census"] = {"rotations": n_rot, "rotations_without_fixed_points": n_free, "classes_of_such_rotations": n_reps, "subgroups_examined": len(found),
                     "classes_under_rotations": len(reps), "kinds_up_to_mirror": len(kind_of), "self_mirror": sum(1 for i, m in enumerate(mirror) if i == m)}
    print(f"  census: {log['census']} [{time.time() - t0:.0f}s]", flush=True)
    stop10 = {r["subgroup_order"]: r for r in load("data/topology/spherical_spaces.parquet")}

    crow = []
    for i, S in enumerate(reps):
        els, TL, one = local_table(R, S)
        m = len(els)
        mul = lambda a, b: int(TL[a, b])
        inv_of = [int(np.where(TL[a] == one)[0][0]) for a in range(m)]
        inverse = lambda a: inv_of[a]
        perms = [R.perm(x) for x in els]
        X = Quotient(simp, perms)
        hom = chain_homology(X.cells, [X.rows(k) for k in (1, 2, 3)])
        ab, abelian = abelianisation(TL, frozenset(range(m)), one)
        # fundamental group from the cells
        vertex_label = {}
        for (rho,) in X.reps[0]:
            for k, p in enumerate(perms):
                vertex_label[int(p[rho])] = k
        n_gens, relators, images, hold = presentation(X, vertex_label, mul, inverse, one)
        n_small, small = simplify_presentation(n_gens, relators)
        order = group_order(n_small, small)
        onto = len(generated(TL, images, one)) == m if images else m == 1
        # cyclic groups: the lens space, from the two angles of a generator
        orders = []
        for k in range(m):
            x, c = k, 1
            while x != one:
                x, c = mul(x, k), c + 1
            orders.append(c)
        lens_n = lens_q = lens_q_up_to_mirror = None
        if max(orders) == m:
            a, b = divmod(els[orders.index(m)], 120)
            u, v = (R.angle(a) - R.angle(b)) * m, (R.angle(a) + R.angle(b)) * m
            assert u.denominator == 1 and v.denominator == 1 and np.gcd(int(u), m) == 1 and np.gcd(int(v), m) == 1
            q = int(v) * pow(int(u), -1, m) % m if m > 1 else 1
            lens_n = m
            lens_q = min(q, pow(q, -1, m)) if m > 1 else 1
            lens_q_up_to_mirror = min(lens_q, (-q) % m, pow((-q) % m, -1, m)) if m > 2 else 1
        # the linking number, when H1 is cyclic
        link = link_class = link_signed = None
        if len(ab) == 1:
            n = ab[0]
            comm = generated(TL, sorted({int(TL[TL[a, b], TL[inv_of[a], inv_of[b]]]) for a in range(m) for b in range(m)}), one)
            coset = {k: frozenset(int(TL[k, c]) for c in comm) for k in range(m)}
            g = next(k for k in range(m) if len({frozenset(coset[x]) for x in generated(TL, [k], one)}) == n)
            chi, x = {}, one
            for j in range(n):
                for y in coset[x]:
                    chi[y] = j
                x = mul(x, g)
            link = flags.linking_number(flags.labels(perms), [chi[k] for k in range(m)], n, one)
            link_class = linking_class(link, n)
            link_signed = None if link_class is None else min((link * k * k) % n for k in range(1, n + 1) if np.gcd(k, n) == 1)
        left = len({x // 120 for x in els} | {R.neg[x // 120] for x in els})
        right = len({x % 120 for x in els} | {R.neg[x % 120] for x in els})
        key = (m, tuple(ab))
        label = (f"L({lens_n},{lens_q_up_to_mirror})" if lens_n and lens_n > 2 else {1: "3-sphere", 2: "real projective 3-space"}[m]) if lens_n else \
            f"3-sphere / {GROUP_LABEL.get(key, 'unnamed group')}"
        crow.append({"class": i + 1, "kind": kind_of[min(i, mirror[i])], "mirror_class": mirror[i] + 1, "equals_its_mirror": mirror[i] == i,
                     "group_order": m, "conjugate_subgroups": sizes[i], "group_abelian": abelian, "group_cyclic": lens_n is not None,
                     "left_factor_order": left, "right_factor_order": right, "label": label,
                     "cells": X.cells, "H0": group_name(*hom[0]), "H1": group_name(*hom[1]), "H2": group_name(*hom[2]), "H3": group_name(*hom[3]),
                     "h1_invariant_factors": hom[1][1], "group_made_abelian": ab,
                     "generators_from_cells": n_gens, "generators_after_simplifying": n_small, "relators_after_simplifying": len(small),
                     "order_by_coset_enumeration": order, "relators_hold_in_group": hold, "generators_reach_whole_group": onto,
                     "lens_n": lens_n, "lens_q": lens_q, "lens_q_up_to_mirror": lens_q_up_to_mirror,
                     "linking_number": link, "linking_class": link_class, "linking_class_with_sign": link_signed,
                     "presentation": json.dumps({"generators": n_small, "relators": small}) if n_small <= 12 else None,
                     "rotations": json.dumps([[x // 120, x % 120] for x in els])})
    write(crow, OUT / "census.parquet")
    one_sided = [c for c in crow if c["right_factor_order"] <= 2]
    log["stop10_join"] = {"one_sided_classes": len(one_sided), "orders": sorted(c["group_order"] for c in one_sided),
                          "h1_equal": all(c["h1_invariant_factors"] == stop10[c["group_order"]]["h1_invariant_factors"] and c["cells"] == stop10[c["group_order"]]["cells"]
                                          for c in one_sided)}
    print(f"  census computed: {len(crow)} classes; one-sided {log['stop10_join']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. surfaces
    shapes = {s["name"]: s for s in load("data/coxeter/shapes.parquet") if s["name"]}
    fano = next(g for g in load("data/combinatorics/geometries.parquet") if g["geometry"] == "PG(2,2)")
    srow = []

    def add_surface(name, source, cells, hom, note):
        orientable = hom[2] == (1, [])
        b1, tors = hom[1]
        euler = cells[0] - cells[1] + cells[2]
        genus = b1 // 2 if orientable else None
        crosscaps = None if orientable else b1 + 1
        srow.append({"surface": name, "source": source, "cells": cells, "euler_characteristic": euler, "orientable": orientable,
                     "H1": (" + ".join(([f"Z^{b1}"] if b1 else []) + [f"Z{t}" for t in tors]) or "0"), "H2": group_name(*hom[2]), "genus": genus, "crosscaps": crosscaps,
                     "matches_classification": (orientable and tors == [] and b1 % 2 == 0 and euler == 2 - b1) or
                                               (not orientable and tors == [2] and euler == 2 - (b1 + 1)),
                     "kind": (f"orientable, genus {genus}" if orientable else f"non-orientable, {crosscaps} crosscap(s)"), "note": note})

    psl = {}
    for p in (3, 5, 7, 11, 13):
        cells, mats, order = psl2_surface(p)
        psl[p] = {"cells": cells, "group_order": order}
        note = {3: f"stop 1's tetrahedron has faces {shapes['tetrahedron']['f_vector']}", 5: f"stop 1's icosahedron has faces {shapes['icosahedron']['f_vector']}",
                7: f"group of order {order}; stop 5's Fano plane has {fano['symmetries']} symmetries"}.get(p, f"group of order {order}")
        add_surface(f"X({p})", f"PSL(2,{p})", cells, chain_homology(cells, mats), note)
    D = next(r for r in load("data/numbers/singer_difference_sets.parquet") if r["q"] == 2)
    tri = sorted({tuple(sorted((d + i) % 7 for d in D["difference_set"])) for i in range(7)} | {tuple(sorted((i - d) % 7 for d in D["difference_set"])) for i in range(7)})
    edge_use = Counter(pair for t in tri for pair in ((t[0], t[1]), (t[0], t[2]), (t[1], t[2])))
    link_ok = True
    for v in range(7):
        link = [tuple(x for x in t if x != v) for t in tri if v in t]
        nxt, seen, x = {}, set(), link[0][0]
        for a, b in link:
            nxt.setdefault(a, []).append(b)
            nxt.setdefault(b, []).append(a)
        prev = None
        while x not in seen:
            seen.add(x)
            x, prev = next((y for y in nxt[x] if y != prev), None), x
        link_ok &= len(seen) == len(link) and all(len(v2) == 2 for v2 in nxt.values())
    cells, hom = complex_homology(tri)
    add_surface("7-point torus", f"stop 7's difference set {D['difference_set']} mod 7 and its negative", cells, hom,
                f"every edge in two triangles: {set(edge_use.values()) == {2}}; every vertex link one cycle: {link_ok}; all 21 pairs of points are edges: {len(edge_use) == 21}")
    for r in load("data/topology/polytope_surfaces.parquet"):
        if r["dim"] == 3 and r["quotient_homology"]:
            h = r["quotient_homology"]
            add_surface(f"{r['name']} / opposite points", "stop 10", r["quotient_cells"], [(1, []), (0, [2]) if h[1] == "Z2" else (0, []), (1, []) if h[2] == "Z" else (0, [])],
                        "homology as computed at stop 10")
    for name in ("tetrahedron", "octahedron", "icosahedron"):
        s = shapes[name]
        vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", s["shape"])]).to_pylist()
        P = np.array([[v["x1"], v["x2"], v["x3"]] for v in sorted(vt, key=lambda v: v["i"])])
        cells, hom = complex_homology(sorted({tuple(sorted(map(int, t))) for t in ConvexHull(P).simplices}))
        add_surface(f"{name} surface", "stop 1", cells, hom, "")
    write(srow, OUT / "surfaces.parquet")
    log["psl2"] = psl
    print(f"  surfaces: {[(s['surface'], s['kind']) for s in srow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. products of spheres
    prow = []
    for dims in ((1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3), (1, 1, 1)):
        top, n = sphere(dims[0])
        for k in dims[1:]:
            tb, nb = sphere(k)
            top, n = product(top, n, tb, nb)
        cells, hom = complex_homology(top)
        form = None
        if dims == (2, 2):
            mu = fundamental_cycle(top)
            omega = lambda tri3, part: 1 if tuple(x // 4 if part == 0 else x % 4 for x in tri3) == (0, 1, 2) else 0
            form = [[sum(s * omega(t[:3], i) * omega(t[2:], j) for t, s in zip(top, mu)) for j in (0, 1)] for i in (0, 1)]
        prow.append({"product": "x".join(f"S{k}" for k in dims), "dimension": sum(dims), "vertices": n, "top_simplices": len(top), "cells": cells,
                     "betti": [h[0] for h in hom], "torsion_free": all(not h[1] for h in hom),
                     "euler_characteristic": sum((-1) ** k * c for k, c in enumerate(cells)), "intersection_form": json.dumps(form) if form else None})
    write(prow, OUT / "products.parquet")
    print(f"  products: {[(p['product'], p['betti']) for p in prow]} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
