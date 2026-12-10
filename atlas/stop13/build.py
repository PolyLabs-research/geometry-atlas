"""Stop 13 build: curves over finite fields, the binary groups' graphs and invariants, the 27 lines,
blow-up lattices, reflexive polygons.

  uv run python -m atlas.stop13.build

Reads data/numbers, data/lie, data/linear, data/topology, data/coxeter, data/combinatorics. Writes data/algebraic/*.parquet.
"""
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.algebraic import (Arithmetic, automorphism_count, blow_up_classes, blow_up_simple_roots, character_table, cliques, count_y2_equals,
                             elliptic_table, extend_isomorphism, fermat_cubic, graph_from_meeting, intersect, klein_quartic_points,
                             kronecker_class_number, mckay_matrix, molien_coefficients, polygon_data, reflexive_polygons, series_of_degrees,
                             squarefree_mod_p)
from atlas.lie import RootSystem, iso, name_finite
from atlas.numtheory import GF, is_prime, reduced_forms
from atlas.stop08.build import smith
from atlas.topology import binary_icosahedral, multiplication_table, subgroup_classes
from atlas.weights import WeightSystem

OUT = Path("data/algebraic")
P_MAX, P_STORE, DEGREE_TOP = 151, 47, 80
INVARIANT_DEGREES = {1: [2, 1, 1], 2: [2, 2, 2], 3: [2, 3, 3], 4: [2, 4, 4], 5: [2, 5, 5], 6: [2, 6, 6], 10: [2, 10, 10],
                     8: [4, 4, 6], 12: [4, 6, 8], 20: [4, 10, 12], 24: [6, 8, 12], 120: [12, 20, 30]}
AFFINE = {2: "A1^(1)", 3: "A2^(1)", 4: "A3^(1)", 5: "A4^(1)", 6: "A5^(1)", 10: "A9^(1)", 8: "D4^(1)", 12: "D5^(1)", 20: "D7^(1)", 24: "E6^(1)", 120: "E8^(1)"}
FIELDS = {2: (2, 1), 3: (3, 1), 4: (2, 2), 5: (5, 1), 7: (7, 1), 8: (2, 3), 9: (3, 2), 11: (11, 1), 13: (13, 1), 16: (2, 4), 25: (5, 2), 27: (3, 3)}


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    field = {}

    def F(q):
        if q not in field:
            field[q] = Arithmetic(GF(*FIELDS[q]) if q in FIELDS else GF(q, 1))
        return field[q]

    # ---- 1. elliptic curves over prime fields
    stop7 = {r["minus_discriminant"]: r["class_number"] for r in load("data/numbers/class_numbers.parquet")}
    primes = [p for p in range(5, P_MAX + 1) if is_prime(p)]
    trows, prow, crows, used_fundamental, agree_fundamental = [], [], [], 0, 0
    seen_disc = set()
    for p in primes:
        N, smooth, key = elliptic_table(p)
        t = p + 1 - N
        bound = 2 * math.sqrt(p)
        cls_trace = {}
        for k, tt in zip(key[smooth].tolist(), t[smooth].tolist()):
            assert cls_trace.setdefault(k, tt) == tt                 # isomorphic curves have the same number of points
        by_trace = Counter(cls_trace.values())
        curves_by_trace = Counter(t[smooth].tolist())
        for tt in range(-math.isqrt(4 * p), math.isqrt(4 * p) + 1):
            D = 4 * p - tt * tt
            H = kronecker_class_number(D)
            trows.append({"p": p, "trace": tt, "points": p + 1 - tt, "curves": curves_by_trace.get(tt, 0), "classes": by_trace.get(tt, 0),
                          "minus_discriminant": D, "kronecker_class_number": H})
            if D in stop7 and D not in seen_disc:
                seen_disc.add(D)
                used_fundamental += 1
                agree_fundamental += stop7[D] == len(reduced_forms(D))
        expected = 2 * p + {1: 6, 5: 2, 7: 4, 11: 0}[p % 12]
        prow.append({"p": p, "smooth_curves": int(smooth.sum()), "classes": len(cls_trace), "classes_expected": expected,
                     "largest_trace": int(np.abs(t[smooth]).max()), "hasse_bound": bound, "hasse_holds": bool((np.abs(t[smooth]) <= bound).all()),
                     "every_trace_occurs": all(by_trace.get(tt, 0) > 0 for tt in range(-math.isqrt(4 * p), math.isqrt(4 * p) + 1))})
        if p <= P_STORE:
            a, b = np.nonzero(smooth)
            crows += [{"p": p, "a": int(x), "b": int(y), "points": int(N[x, y]), "class": int(key[x, y])} for x, y in zip(a, b)]
    write(trows, OUT / "elliptic_traces.parquet")
    write(prow, OUT / "elliptic_primes.parquet")
    write(crows, OUT / "elliptic_curves.parquet")
    log["stop7_join"] = {"fundamental_discriminants_used": used_fundamental, "class_numbers_agree": agree_fundamental}
    ext = []
    for p in (5, 7, 11, 13):
        N, smooth, _ = elliptic_table(p)
        K = F(p * p) if p * p in FIELDS else Arithmetic(GF(p, 2))
        for a in range(p):
            for b in range(p):
                if smooth[a, b]:
                    t = p + 1 - int(N[a, b])
                    n2 = 1 + count_y2_equals(K, [b, a, 0, 1])
                    ext.append({"p": p, "a": a, "b": b, "trace": t, "points_over_p_squared": n2, "predicted": p * p + 1 - (t * t - 2 * p)})
    write(ext, OUT / "elliptic_extensions.parquet")
    print(f"  elliptic curves: {len(primes)} primes, {sum(r['smooth_curves'] for r in prow):,} curves, {sum(r['classes'] for r in prow):,} classes [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. genus 2 and Klein's quartic
    grow = []
    for p in (3, 5, 7):
        K1, K2, K3 = Arithmetic(GF(p, 1)), Arithmetic(GF(p, 2)), Arithmetic(GF(p, 3))
        for a in range(p):
            for b in range(p):
                if not squarefree_mod_p([b, a, 0, 0, 0, 1], p):
                    continue
                n1, n2, n3 = (1 + count_y2_equals(K, [b, a, 0, 0, 0, 1]) for K in (K1, K2, K3))
                a1 = n1 - p - 1
                a2, rem = divmod(n2 - p * p - 1 + a1 * a1, 2)
                e1, e2, e3 = -a1, a2, -p * a1
                s1 = e1
                s2 = e1 * s1 - 2 * e2
                s3 = e1 * s2 - e2 * s1 + 3 * e3
                grow.append({"p": p, "a": a, "b": b, "points_p": n1, "points_p2": n2, "points_p3": n3, "a1": a1, "a2": a2, "a2_is_whole": rem == 0,
                             "points_p3_from_zeta": p ** 3 + 1 - s3, "weil_bound": 4 * math.sqrt(p), "weil_holds": abs(a1) <= 4 * math.sqrt(p)})
    write(grow, OUT / "genus2_curves.parquet")
    krow = []
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 25, 27):
        n = klein_quartic_points(F(q))
        char = FIELDS[q][0]
        krow.append({"q": q, "characteristic": char, "points": n, "smooth": char != 7, "weil_bound": 6 * math.sqrt(q),
                     "weil_holds": abs(n - q - 1) <= 6 * math.sqrt(q) if char != 7 else None})
    write(krow, OUT / "klein_quartic.parquet")
    print(f"  genus 2: {len(grow)} curves; Klein quartic {[(k['q'], k['points']) for k in krow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. the binary groups: characters, McKay graphs, invariants
    Q = binary_icosahedral()
    T = multiplication_table(Q)
    e = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    classes, _ = subgroup_classes(T, e)
    cartan = {r["name"]: r for r in load("data/lie/cartan.parquet")}
    algebras = {r["algebra"]: r for r in load("data/lie/algebras.parquet")}
    smith8 = {r["algebra"]: r["invariant_factors"] for r in load("data/linear/smith_normal_forms.parquet") if r["matrix"] == "Cartan matrix"}
    stop10 = {r["subgroup_order"]: r for r in load("data/topology/spherical_spaces.parquet")}
    shapes = {s["name"]: s for s in load("data/coxeter/shapes.parquet") if s["name"]}
    mrow = []
    for H, _ in classes:
        els = sorted(H)
        n = len(els)
        pos = {g: i for i, g in enumerate(els)}
        TL = np.array([[pos[int(T[x, y])] for y in els] for x in els], dtype=np.int64)
        cls, sizes, reps, X, err = character_table(TL, pos[e])
        chi_v = np.array([2 * Q[els[r], 0] for r in reps])
        m, merr = mckay_matrix(X, sizes, chi_v, n)
        k = len(reps)
        dims = [int(round(X[i, cls[pos[e]]].real)) for i in range(k)]
        C = [[2 * (i == j) - m[i][j] for j in range(k)] for i in range(k)]
        trivial = next(i for i in range(k) if np.allclose(X[i], 1))
        finite = [[C[i][j] for j in range(k) if j != trivial] for i in range(k) if i != trivial]
        factors = [d for d in smith(finite) if d > 1] if finite else []
        det_finite = 1
        for d in (smith(finite) if finite else []):
            det_finite *= d
        fname = name_finite(finite) if 0 < len(finite) <= 8 else None
        aff = AFFINE.get(n)
        ref = json.loads(cartan[aff]["matrix"]) if aff in cartan else None
        cycle = [[2 * (i == j) - ((j - i) % k in (1, k - 1)) for j in range(k)] for i in range(k)] if k >= 3 else None
        coeffs, cerr = molien_coefficients([Q[g, 0] for g in els], DEGREE_TOP)
        deg = INVARIANT_DEGREES[n]
        mrow.append({"group_order": n, "classes": k, "character_rounding_error": err, "irrep_dimensions": sorted(dims),
                     "mckay_matrix": json.dumps(m), "mckay_rounding_error": merr, "mckay_symmetric": m == [list(r) for r in zip(*m)],
                     "dimension_vector_is_null": all(sum(C[i][j] * dims[j] for j in range(k)) == 0 for i in range(k)),
                     "affine_type": aff or "one node", "in_stop2": ref is not None,
                     "equals_stop2_affine_matrix": (iso(C, ref) is not None) if ref is not None else None,
                     "equals_cycle": (iso(C, cycle) is not None) if (cycle is not None and aff and aff.startswith("A")) else None,
                     "stop2_marks": sorted(cartan[aff]["marks"]) if ref is not None else None,
                     "finite_type": fname, "finite_cartan": json.dumps(finite), "finite_determinant": det_finite, "finite_invariant_factors": factors,
                     "stop10_h1": stop10[n]["h1_invariant_factors"], "stop8_invariant_factors": smith8.get(fname) if fname else None,
                     "group_made_abelian_order": int(np.prod(stop10[n]["subgroup_made_abelian"])) if stop10[n]["subgroup_made_abelian"] else 1,
                     "molien_coefficients": coeffs, "molien_rounding_error": cerr, "invariant_degrees": deg,
                     "molien_matches_degrees": coeffs == series_of_degrees(deg, DEGREE_TOP),
                     "characters": json.dumps([[[round(float(v.real), 9), round(float(v.imag), 9)] for v in row] for row in X]),
                     "class_sizes": [int(s) for s in sizes]})
    write(mrow, OUT / "binary_groups.parquet")
    ico, octa = shapes["icosahedron"]["f_vector"], shapes["octahedron"]["f_vector"]
    log["klein_join"] = {"icosahedron_vertices_faces_edges": [ico[0], ico[2], ico[1]], "octahedron_vertices_faces_edges": [octa[0], octa[2], octa[1]]}
    print(f"  binary groups: {[(r['group_order'], r['affine_type'], r['finite_type']) for r in mrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. the cubic surface
    frow, graphs, lines4 = [], {}, None
    for q in (4, 5, 7, 8, 11, 13, 16):
        n_points, lines, total = fermat_cubic(F(q))
        row = {"q": q, "points": n_points, "lines_in_space": total, "lines_on_surface": len(lines), "each_meets": None, "triangles": None,
               "sixes_of_skew_lines": None, "symmetries": None, "isomorphic_to_q4": None}
        if len(lines) == 27:
            adj = graph_from_meeting(lines)
            skew = [[i != j and not adj[i][j] for j in range(27)] for i in range(27)]
            graphs[q] = adj
            if q == 4:
                lines4 = lines
            row.update({"each_meets": sorted(set(sum(r) for r in adj)), "triangles": cliques(adj, 3), "sixes_of_skew_lines": cliques(skew, 6),
                        "symmetries": automorphism_count(adj), "isomorphic_to_q4": extend_isomorphism(graphs[4], adj, {}) is not None})
        frow.append(row)
    write(frow, OUT / "fermat_cubic.parquet")
    print(f"  cubic surface: {[(r['q'], r['points'], r['lines_on_surface']) for r in frow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. blow-up lattices and the three models of the 27
    brow = []
    names = {4: "A4", 5: "D5", 6: "E6", 7: "E7", 8: "E8"}
    for n in range(1, 9):
        ex, ro = blow_up_classes(n, -1, -1), blow_up_classes(n, -2, 0)
        simple = blow_up_simple_roots(n)
        gram = [[-intersect(u, v) for v in simple] for u in simple]
        ref = json.loads(algebras[names[n]]["cartan"]) if n in names else None
        brow.append({"points_blown_up": n, "exceptional_classes": len(ex), "roots": len(ro), "simple_root_gram": json.dumps(gram),
                     "stop2_type": names.get(n), "equals_stop2_cartan": (iso(gram, ref) is not None) if ref else None,
                     "stop2_roots": algebras[names[n]]["roots"] if n in names else None,
                     "intersection_numbers_between_classes": sorted(set(intersect(u, v) for u in ex for v in ex if u != v))})
    write(brow, OUT / "blow_ups.parquet")
    ex6 = blow_up_classes(6, -1, -1)
    g_classes = [[u != v and intersect(u, v) == 1 for v in ex6] for u in ex6]
    ws = WeightSystem(RootSystem("E6", json.loads(algebras["E6"]["cartan"])))
    weights = None
    for i in range(6):
        orbit, frontier = set(), [tuple(int(j == i) for j in range(6))]
        orbit.add(frontier[0])
        while frontier:
            v = frontier.pop()
            for j in range(6):
                w = ws.reflect(v, j)
                if w not in orbit:
                    orbit.add(w)
                    frontier.append(w)
        if len(orbit) == 27:
            weights = sorted(orbit)
            node = i + 1
            break
    values = Counter(ws.ip(u, v) for u in weights for v in weights if u != v)
    rare = min(values, key=values.get)
    g_weights = [[u != v and ws.ip(u, v) == rare for v in weights] for u in weights]
    to_lines = extend_isomorphism(g_classes, graphs[4], {})
    to_weights = extend_isomorphism(g_classes, g_weights, {})
    point = lambda i: [i // 64, i // 16 % 4, i // 4 % 4, i % 4]
    write([{"class": list(c), "meets": [j for j in range(27) if g_classes[i][j]], "line_over_4_elements": to_lines[i] if to_lines else None,
            "points_of_that_line": json.dumps([point(x) for x in sorted(lines4[to_lines[i]])]) if to_lines else None,
            "e6_weight": list(weights[to_weights[i]]) if to_weights else None} for i, c in enumerate(ex6)], OUT / "twenty_seven.parquet")
    log["twenty_seven"] = {"classes_to_lines": to_lines is not None, "classes_to_weights": to_weights is not None, "e6_node": node,
                           "inner_products_between_weights": {str(k): v for k, v in values.items()}, "weights_degree": sorted(set(sum(r) for r in g_weights)),
                           "stop2_dimension_of_that_representation": next(r["dimension"] for r in load("data/lie/fundamental_reps.parquet")
                                                                          if r["algebra"] == "E6" and r["node"] == node)}
    print(f"  blow-ups: {[(b['points_blown_up'], b['exceptional_classes'], b['roots']) for b in brow]}; the 27: {log['twenty_seven']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. reflexive polygons and toric joins
    found = reflexive_polygons()
    seqs = sorted(found, key=lambda s: (len(s), s))
    index = {s: i + 1 for i, s in enumerate(seqs)}
    hvec = {tuple(r["f_vector"]): r["h_vector"] for r in load("data/combinatorics/shape_h_vectors.parquet") if r["dim"] == 2}

    def canonical(seq):
        k = len(seq)
        rots = [tuple(seq[(i + j) % k] for j in range(k)) for i in range(k)] + [tuple(seq[::-1][(i + j) % k] for j in range(k)) for i in range(k)]
        return min(rots)

    rrow = []
    for s in seqs:
        d = polygon_data(found[s], s)
        dv = d["dual_vertices"]
        pts = []
        for i in range(len(dv)):                                     # boundary points of the dual, in order
            (x1, y1), (x2, y2) = dv[i], dv[(i + 1) % len(dv)]
            g = math.gcd(abs(x2 - x1), abs(y2 - y1))
            pts += [(x1 + (x2 - x1) // g * j, y1 + (y2 - y1) // g * j) for j in range(g)]
        k2 = len(pts)
        dual_seq = []
        for i in range(k2):
            sx, sy = pts[i - 1][0] + pts[(i + 1) % k2][0], pts[i - 1][1] + pts[(i + 1) % k2][1]
            dual_seq.append(sx // pts[i][0] if pts[i][0] else sy // pts[i][1])
        k = d["boundary_points"]
        rrow.append({"polygon": index[s], "boundary_points": k, "sequence": list(s), "sum_of_sequence": sum(s), "vertices": json.dumps(d["vertices"]),
                     "n_vertices": len(d["vertices"]), "twice_area": d["twice_area"], "dual_polygon": index.get(canonical(dual_seq)),
                     "dual_boundary_points": d["dual_boundary_points"], "sum_with_dual": k + d["dual_boundary_points"], "smooth": d["smooth"],
                     "toric_betti_numbers": [1, k - 2, 1] if d["smooth"] else None, "canonical_degree": 12 - k if d["smooth"] else None,
                     "stop5_h_vector": [int(x) for x in hvec[(k, k)]] if d["smooth"] and (k, k) in hvec else None})
    write(rrow, OUT / "reflexive_polygons.parquet")
    groups = {g["group"]: g for g in load("data/coxeter/groups.parquet")}
    cons = {c["construction"]: c for c in load("data/coxeter/constructions.parquet")}
    trow = []
    for st in load("data/combinatorics/coxeter_statistics.parquet"):
        g = st["group"]
        c = cons.get(f"{g}:{'1' * st['rank']}")
        if not groups[g]["crystallographic"] or c is None:
            continue
        f = list(c["f_vector"]) + [1]
        h = st["descent_counts"]
        trow.append({"group": g, "rank": st["rank"], "construction": c["construction"], "betti_even_degrees": h, "euler_characteristic": sum(h),
                     "group_order": st["order"], "points_over_2_3_4": [sum(hk * q ** k for k, hk in enumerate(h)) for q in (2, 3, 4)],
                     "identity_holds": all(sum(fi * (q - 1) ** i for i, fi in enumerate(f)) == sum(hk * q ** k for k, hk in enumerate(h)) for q in (2, 3, 4))})
    write(trow, OUT / "toric_coxeter.parquet")
    print(f"  reflexive polygons: {len(rrow)}; toric joins: {len(trow)} groups [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
