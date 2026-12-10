"""Stop 14 build: invariant rings, face rings, functions on orbits, Groebner bases, Betti numbers of face rings.

  uv run python -m atlas.stop14.build

Reads data/algebraic, data/coxeter, data/topology, data/combinatorics, data/lie. Writes data/rings/*.parquet.
"""
import itertools
import json
import time
from math import comb
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.algebraic import molien_coefficients
from atlas.lie import RootSystem
from atlas.rings import (FaceRing, Polynomials, count_products, elementary_symmetric, float_rank, hilbert_function_of_points, hochster_betti,
                         invariant_ring, power_sum, primes_with_roots, quaternion_matrix, sqrt_mod)
from atlas.topology import binary_icosahedral, faces_by_dimension, generated, multiplication_table, subgroup_classes
from atlas.weights import WeightSystem

OUT = Path("data/rings")
ORBIT_GROUPS = ["A1", "A2", "B2", "G2", "A3", "B3", "A4", "B4", "D4", "A5", "F4"]
ORBIT_PRIMES = (1000003, 999983)


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def poly_times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def h_from_f(f, d):
    """h-vector of a (d-1)-dimensional simplicial complex with f = (f_0, .., f_(d-1))."""
    full = [1] + list(f)
    h = [0] * (d + 1)
    for i, fi in enumerate(full):                                    # f_(i-1) t^i (1 - t)^(d - i)
        term = [0] * i + [fi]
        for _ in range(d - i):
            term = poly_times(term, [1, -1])
        for k, c in enumerate(term):
            h[k] += c
    return h


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()

    # ---- 1. invariant rings of the 12 groups, over two prime fields
    Q = binary_icosahedral()
    T = multiplication_table(Q)
    e = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    classes, _ = subgroup_classes(T, e)
    primes = primes_with_roots(10 ** 8, 2)
    stop13 = {r["group_order"]: r for r in load("data/algebraic/binary_groups.parquet")}
    irow, drow = [], []
    for H, _ in classes:
        n = len(H)
        els = sorted(H)
        gens = next([a, b] for a in els for b in els if generated(T, [a, b], e) == H)
        deg13 = stop13[n]["invariant_degrees"]
        r = sum(deg13) - 2 if n > 1 else None
        top = min(80, r + max(deg13)) if r else 6
        molien, _ = molien_coefficients([Q[g, 0] for g in els], top)
        per_prime = []
        for p in primes:
            s5, iota = sqrt_mod(5, p), sqrt_mod(p - 1, p)
            mats = [quaternion_matrix(Q[g], p, s5, iota) for g in gens]
            assert all((M[0][0] * M[1][1] - M[0][1] * M[1][0]) % p == 1 for M in mats)
            per_prime.append(invariant_ring(mats, top, p))
        degs, rows = per_prime[0]
        same = per_prime[0][0] == per_prime[1][0] and per_prime[0][1] == per_prime[1][1]
        first = next((x["degree"] for x in rows if x["relations"]), None)
        expected_rel = [count_products(degs, x["degree"] - r) if r else 0 for x in rows]
        irow.append({"group_order": n, "primes": list(primes), "both_primes_agree": same, "generator_degrees": degs, "checked_to_degree": top,
                     "invariants_equal_molien": all(x["invariants"] == molien[x["degree"]] for x in rows),
                     "molien_equals_stop13": molien[:top + 1] == stop13[n]["molien_coefficients"][:top + 1],
                     "products_are_invariant": all(x["products_are_invariant"] for x in rows),
                     "products_span_all_invariants": all(x["rank_of_products"] + x["new_generators"] == x["invariants"] for x in rows),
                     "first_relation_degree": first, "predicted_relation_degree": r,
                     "relations_at_first_degree": next((x["relations"] for x in rows if x["relations"]), 0),
                     "relations_are_multiples_of_one": [x["relations"] for x in rows] == expected_rel,
                     "relations_by_degree": json.dumps({x["degree"]: x["relations"] for x in rows if x["relations"]})})
        drow += [{"group_order": n, **x, "molien": molien[x["degree"]]} for x in rows]
    write(irow, OUT / "invariant_rings.parquet")
    write(drow, OUT / "invariants_by_degree.parquet")
    print(f"  invariant rings: {[(r['group_order'], r['generator_degrees'], r['first_relation_degree']) for r in irow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. face rings of simplicial shapes
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    h5 = {r["shape"]: [int(x) for x in r["h_vector"]] for r in load("data/combinatorics/shape_h_vectors.parquet") if r["simplicial"]}
    surfaces = [r for r in load("data/topology/polytope_surfaces.parquet") if r["all_faces_simplices"]]
    frow, icosa_faces = [], None
    for r in surfaces:
        s = shapes[r["shape"]]
        d, nv = s["dim"], s["vertices"]
        if d > 5 and nv <= 2 * d:                                    # simplices and orthoplexes above dimension 5: too large
            continue
        partial = nv > 60                                            # the 600-cell: degrees up to 3 only
        vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", s["shape"])]).to_pylist()
        X = np.array([[v[f"x{i + 1}"] for i in range(d)] for v in sorted(vt, key=lambda v: v["i"])])
        faces = [f for level in faces_by_dimension(X) for f in level]
        if s["name"] == "icosahedron":
            icosa_faces = faces
        ring = FaceRing(faces, X)
        h = h_from_f(s["f_vector"], d)
        top = 3 if partial else d
        dims, gaps = [], []
        ranks = {}
        for j in range(top + 1):
            W = ring.parameter_image(j)
            rk, kept, dropped = float_rank(W)
            ranks[j] = (W, rk)
            dims.append(len(ring.monomials(j)) - rk)
            if kept is not None:
                gaps.append((kept, dropped))
        lef = []
        if not partial:
            omega = [1.0] * ring.n
            for j in range(0, (d + 1) // 2):
                k = d - 2 * j
                M = np.eye(len(ring.monomials(j)))
                for step in range(k):
                    M = ring.times_linear(j + step, omega) @ M
                W, rk = ranks[d - j]
                both, kept, dropped = float_rank(np.hstack([M, W]))
                lef.append(both - rk)
                gaps.append((kept, dropped))
        frow.append({"shape": s["shape"], "name": s["name"], "dim": d, "vertices": nv, "f_vector": s["f_vector"], "h_vector": h,
                     "degrees_computed": top, "quotient_dimensions": dims, "equals_h_vector": dims == h[:top + 1],
                     "stop5_h_vector": h5.get(s["shape"]), "lefschetz_ranks": lef if not partial else None,
                     "lefschetz_full": (lef == h[:len(lef)]) if not partial else None,
                     "largest_monomial_space": max(len(ring.monomials(j)) for j in range(top + 1)),
                     "smallest_kept_singular_ratio": min(g[0] for g in gaps), "largest_dropped_singular_ratio": max(g[1] for g in gaps)})
        if time.time() - t0 > 400:
            break
    write(frow, OUT / "face_rings.parquet")
    print(f"  face rings: {[(f['name'], f['quotient_dimensions']) for f in frow if f['dim'] > 2]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. functions on orbits of Weyl groups
    algebras = {a["algebra"]: a for a in load("data/lie/algebras.parquet")}
    stats = {g["group"]: g for g in load("data/combinatorics/coxeter_statistics.parquet")}
    flags = {f["algebra"]: f for f in load("data/topology/flag_manifolds.parquet")}
    orow = []
    for name in ORBIT_GROUPS:
        ws = WeightSystem(RootSystem(name, json.loads(algebras[name]["cartan"])))
        orbit, frontier = {ws.rho}, [ws.rho]
        while frontier:
            v = frontier.pop()
            for j in range(ws.n):
                w = ws.reflect(v, j)
                if w not in orbit:
                    orbit.add(w)
                    frontier.append(w)
        pts = sorted(orbit)
        hf = [hilbert_function_of_points(pts, p, len(pts)) for p in ORBIT_PRIMES]
        inc = [hf[0][0]] + [hf[0][i] - hf[0][i - 1] for i in range(1, len(hf[0]))]
        lengths = stats[algebras[name]["coxeter_group"]]["length_counts"]
        orow.append({"algebra": name, "weyl_group": algebras[name]["coxeter_group"], "points": len(pts), "weyl_order": algebras[name]["weyl_order"],
                     "functions_up_to_degree": hf[0], "new_in_each_degree": inc, "stop5_length_counts": lengths, "equal": inc == lengths,
                     "both_primes_agree": hf[0] == hf[1], "stop10_flag_manifold_betti": flags[name]["betti_even_degrees"]})
    write(orow, OUT / "orbit_functions.parquet")
    print(f"  orbits: {[(o['algebra'], o['points'], o['equal']) for o in orow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Groebner bases
    srow = []
    for n in range(2, 6):
        R = Polynomials(n, "lex")
        G = R.groebner([R.make(elementary_symmetric(n, k)) for k in range(1, n + 1)])
        leads = [R.lead(g) for g in G]
        std = R.standard_monomials(leads, tuple(n + 1 for _ in range(n)))
        by_degree = [sum(1 for m in std if sum(m) == k) for k in range(max(map(sum, std)) + 1)]
        same = None
        if n <= 4:
            G2 = R.groebner([R.make(power_sum(n, k)) for k in range(1, n + 1)])
            same = G2 == G
        srow.append({"variables": n, "leading_terms": json.dumps(sorted(leads, reverse=True)),
                     "leading_terms_as_predicted": sorted(leads) == sorted(tuple((i + 1) if j == i else 0 for j in range(n)) for i in range(n)),
                     "basis_size": len(G), "largest_basis_element_terms": max(len(g) for g in G), "standard_monomials": len(std),
                     "standard_monomials_by_degree": by_degree, "stop5_length_counts": stats[f"A{n - 1}"]["length_counts"],
                     "power_sums_give_same_basis": same})
    write(srow, OUT / "groebner_symmetric.parquet")
    curves = load("data/algebraic/elliptic_curves.parquet")
    klein = {k["q"]: k["points"] for k in load("data/algebraic/klein_quartic.parquet")}
    prow = []
    for p in (5, 7, 11, 13):
        R = Polynomials(2, "lex", p=p)
        field = [R.make({(p, 0): 1, (1, 0): -1}), R.make({(0, p): 1, (0, 1): -1})]
        for c in [c for c in curves if c["p"] == p][:6]:
            G = R.groebner([R.make({(0, 2): 1, (3, 0): -1, (1, 0): -c["a"], (0, 0): -c["b"]})] + field)
            n_std = len(R.standard_monomials([R.lead(g) for g in G], (p + 1, p + 1)))
            prow.append({"curve": f"y^2 = x^3 + {c['a']}x + {c['b']}", "p": p, "quotient_dimension": n_std, "stop13_points_not_at_infinity": c["points"] - 1})
    for p in (2, 3, 5, 7, 11, 13):
        R = Polynomials(2, "lex", p=p)
        G = R.groebner([R.make({(3, 1): 1, (0, 3): 1, (1, 0): 1}), R.make({(p, 0): 1, (1, 0): -1}), R.make({(0, p): 1, (0, 1): -1})])
        n_std = len(R.standard_monomials([R.lead(g) for g in G], (p + 1, p + 1)))
        prow.append({"curve": "x^3 y + y^3 + x = 0 (Klein's quartic, z = 1)", "p": p, "quotient_dimension": n_std, "stop13_points_not_at_infinity": klein[p] - 2})
    write(prow, OUT / "groebner_points.parquet")
    erow = []
    for n in range(2, 7):
        R = Polynomials(5, "lex")
        G = R.groebner([R.make({(0, 0, 1, 0, 0): 1, (1, 1, 0, 0, 0): -1}), R.make({(0, 0, 0, 1, 0): 1, (n, 0, 0, 0, 0): -1}), R.make({(0, 0, 0, 0, 1): 1, (0, n, 0, 0, 0): -1})])
        elim = [g for g in G if all(m[0] == 0 and m[1] == 0 for m in g)]
        want = R.make({(0, 0, n, 0, 0): 1, (0, 0, 0, 1, 1): -1})
        erow.append({"n": n, "basis_size": len(G), "elements_without_x_y": len(elim), "is_X_to_n_minus_YZ": elim == [want]})
    write(erow, OUT / "groebner_elimination.parquet")
    print(f"  Groebner: symmetric {[(s['variables'], s['leading_terms_as_predicted']) for s in srow]}; points {len(prow)}; elimination {[e['is_X_to_n_minus_YZ'] for e in erow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Betti numbers of face rings (Hochster)
    def simplex_surface(d):
        return [c for k in range(1, d + 1) for c in itertools.combinations(range(d + 1), k)]

    def orthoplex(d):
        return [tuple(c) for k in range(1, d + 1) for pairs in itertools.combinations(range(d), k) for c in itertools.product(*[(2 * i, 2 * i + 1) for i in pairs])]

    def polygon(n):
        return [(i,) for i in range(n)] + [tuple(sorted((i, (i + 1) % n))) for i in range(n)]

    cases = [(f"surface of the {d}-simplex", "simplex", simplex_surface(d), d + 1, d) for d in range(2, 6)]
    cases += [(f"{n}-gon", "polygon", polygon(n), n, 2) for n in range(4, 13)]
    cases += [(f"{d}-orthoplex", "orthoplex", orthoplex(d), 2 * d, d) for d in range(2, 7)]
    cases += [("icosahedron", "icosahedron", icosa_faces, 12, 3)]
    brow = []
    for name, family, faces, n, d in cases:
        beta = hochster_betti(faces, n)
        length = max(i for i, _ in beta)
        totals = [sum(v for (i, j), v in beta.items() if i == k) for k in range(length + 1)]
        f = [sum(1 for x in faces if len(x) == k) for k in range(1, d + 1)]
        K = [0] * (n + 1)                                            # sum over faces of t^|F| (1 - t)^(n - |F|)
        for i, fi in enumerate([1] + f):
            term = [0] * i + [fi]
            for _ in range(n - i):
                term = poly_times(term, [1, -1])
            for k, c in enumerate(term):
                K[k] += c
        alt = [sum((-1) ** i * v for (i, j), v in beta.items() if j == k) for k in range(n + 1)]
        expected = {"simplex": [1, 1], "orthoplex": [comb(d, i) for i in range(d + 1)],
                    "polygon": [1] + [i * (n - i - 2) * comb(n, i + 1) // (n - 1) for i in range(1, n - 2)] + [1]}.get(family)
        brow.append({"complex": name, "family": family, "vertices": n, "dimension": d, "f_vector": f, "betti_numbers": totals, "expected": expected,
                     "resolution_length": length, "vertices_minus_dimension": n - d, "symmetric": totals == totals[::-1],
                     "alternating_sum_matches_hilbert_series": alt == K,
                     "betti_table": json.dumps({f"{i},{j}": v for (i, j), v in sorted(beta.items())})})
    write(brow, OUT / "betti_numbers.parquet")
    print(f"  Betti numbers: {[(b['complex'], b['betti_numbers']) for b in brow if b['family'] in ('icosahedron', 'orthoplex')]} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    log["primes_for_invariants"] = list(primes)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
