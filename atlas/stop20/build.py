"""Stop 20 build: global analysis. Laplace operators on the atlas's cell complexes, spectra of vertex graphs and of
the 42 quotients of the 3-sphere, Morse counts, Lefschetz numbers, perturbed singularities, angle defects.
Writes data/globalanalysis/."""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import ConvexHull

from atlas.globalanalysis import (QuaternaryForms, angle_defects, chebyshev_products, critical_points, dense, descending_counts,
                                  dual_polyhedron, edges_of, enumerate_group, geodesic_hessian, graph_laplacian, grouped,
                                  laplace_spectra, lefschetz_numbers, matrices_of, random_elements, reflections_of, rotation_matrix,
                                  same_spectrum, simplicial_faces, supertrace)
from atlas.manifolds import Rotations, product, psl2_surface, sphere
from atlas.topology import antipode, binary_icosahedral, faces_of_simplices, multiplication_table, quotient_boundaries

OUT = Path("data/globalanalysis")
ZERO = 1e-8
TIMES = (0.1, 1.0, 10.0)


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    rng = np.random.default_rng(20)
    load = lambda p: pq.read_table(p).to_pylist()
    shapes = load("data/coxeter/shapes.parquet")
    by_name = {s["name"]: s for s in shapes if s["name"]}
    with_coords = set(pq.read_table("data/coxeter/vertices.parquet", columns=["shape"]).column("shape").unique().to_pylist())

    # ---- the 600-cell, its rotations, stop 12's census
    Q = binary_icosahedral()
    T = multiplication_table(Q)
    e = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    R = Rotations(Q, T, e)
    simp600 = faces_of_simplices(sorted({tuple(sorted(map(int, s))) for s in ConvexHull(Q).simplices}))
    census = load("data/manifolds/census.parquet")

    # ---- 1. Hodge theory on the complexes of stop 12
    hrow, vertex_spectra = [], {}

    def add_complex(name, source, cells, D, betti):
        spectra = laplace_spectra(cells, D)
        zeros = [int((ev < ZERO).sum()) for ev in spectra]
        positive = np.concatenate([ev[ev >= ZERO] for ev in spectra])
        euler = sum((-1) ** k * c for k, c in enumerate(cells))
        hrow.append({"complex": name, "source": source, "cells": cells, "zero_eigenvalues": zeros, "betti_expected": betti,
                     "euler_characteristic": euler, "supertrace_t_0_1": supertrace(spectra, 0.1), "supertrace_t_1": supertrace(spectra, 1.0),
                     "supertrace_t_10": supertrace(spectra, 10.0), "smallest_positive_eigenvalue": float(positive.min()),
                     "largest_eigenvalue": float(positive.max()), "most_negative_eigenvalue": float(min(ev.min() for ev in spectra))})
        return spectra

    def from_quotient(simp, perms):
        cells, D = quotient_boundaries(simp, perms)
        return cells, [dense(rows, n) for rows, n in D]

    for c in census:
        pairs = json.loads(c["rotations"])
        perms = [R.perm(R.canon(a, b)) for a, b in pairs]
        cells, D = from_quotient(simp600, perms)
        spectra = add_complex(f"class {c['class']}: {c['label']}", "stop 12 census", cells, D, [1, 0, 0, 1])
        vertex_spectra[c["class"]] = spectra[0]
    print(f"  Hodge, 42 three-manifolds [{time.time() - t0:.0f}s]", flush=True)
    surf = {s["surface"]: s for s in load("data/manifolds/surfaces.parquet")}

    def surface_betti(s):
        b1 = int(s["H1"].split("^")[1].split()[0]) if s["H1"].startswith("Z^") else 0
        return [1, b1, 1 if s["H2"] == "Z" else 0]

    for p in (3, 5, 7, 11, 13):
        cells, mats, _ = psl2_surface(p)
        add_complex(f"X({p})", "stop 12 surfaces", cells, [dense(mats[0], cells[1]), dense(mats[1], cells[2])], surface_betti(surf[f"X({p})"]))
    dset = next(r for r in load("data/numbers/singer_difference_sets.parquet") if r["q"] == 2)["difference_set"]
    tri = sorted({tuple(sorted((d + i) % 7 for d in dset)) for i in range(7)} | {tuple(sorted((i - d) % 7 for d in dset)) for i in range(7)})
    cells, D = from_quotient(faces_of_simplices(tri), [list(range(7))])
    add_complex("7-point torus", "stop 12 surfaces", cells, D, surface_betti(surf["7-point torus"]))
    for name in ("tetrahedron", "octahedron", "icosahedron"):
        P = coordinates(by_name[name]["shape"], 3)
        simp = faces_of_simplices(sorted({tuple(sorted(map(int, t))) for t in ConvexHull(P).simplices}))
        ident = list(range(len(P)))
        if name != "tetrahedron":
            cells, D = from_quotient(simp, [ident, antipode(P)])
            add_complex(f"{name} / opposite points", "stop 12 surfaces", cells, D, surface_betti(surf[f"{name} / opposite points"]))
        cells, D = from_quotient(simp, [ident])
        add_complex(f"{name} surface", "stop 12 surfaces", cells, D, surface_betti(surf[f"{name} surface"]))
    for pr in load("data/manifolds/products.parquet"):
        dims = [int(x[1:]) for x in pr["product"].split("x")]
        top, n = sphere(dims[0])
        for k in dims[1:]:
            tb, nb = sphere(k)
            top, n = product(top, n, tb, nb)
        cells, D = from_quotient(faces_of_simplices(top), [list(range(n))])
        assert cells == pr["cells"], pr["product"]
        add_complex(pr["product"], "stop 12 products", cells, D, pr["betti"])
    write(hrow, OUT / "hodge.parquet")
    print(f"  Hodge, {len(hrow)} complexes: zero eigenvalues equal Betti numbers for {sum(r['zero_eigenvalues'] == r['betti_expected'] for r in hrow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. vertex graphs: the regular polytopes, and the 42 quotients against the characters of the group of 120
    s5 = math.sqrt(5)
    special = {"icosahedron": [[0, 1], [5 - s5, 3], [6, 5], [5 + s5, 3]],
               "dodecahedron": [[0, 1], [3 - s5, 3], [2, 5], [3, 4], [5, 4], [3 + s5, 3]],
               "24-cell": [[0, 1], [4, 4], [8, 9], [10, 8], [12, 2]],
               "600-cell": [[0, 1], [9 - 3 * s5, 4], [10 - 2 * s5, 9], [9, 16], [12, 25], [14, 36], [10 + 2 * s5, 9], [15, 16], [9 + 3 * s5, 4]]}
    grow = []
    for s in shapes:
        if not (s["regular"] and s["dim"] >= 3 and s["shape"] in with_coords):
            continue
        n, sch = s["dim"], list(s["schlafli"])
        X = coordinates(s["shape"], n)
        E = edges_of(X)
        spec = grouped(np.linalg.eigvalsh(graph_laplacian(len(X), E)))
        if s["name"] in special:
            pred, family = special[s["name"]], "listed"
        elif sch == [3] * (n - 1):
            pred, family = [[0, 1], [n + 1, n]], "simplex"
        elif sch == [4] + [3] * (n - 2):
            pred, family = [[2 * j, math.comb(n, j)] for j in range(n + 1)], "cube"
        elif sch == [3] * (n - 2) + [4]:
            pred, family = [[0, 1], [2 * n - 2, n], [2 * n, n - 1]], "orthoplex"
        else:
            pred, family = None, "not predicted"
        grow.append({"shape": s["shape"], "name": s["name"], "dim": n, "vertices": len(X), "edges": len(E), "family": family,
                     "spectrum": json.dumps(spec), "predicted": json.dumps(pred) if pred else None,
                     "matches": same_spectrum(spec, pred, 1e-9) if pred else None, "distinct_eigenvalues": len(spec)})
    write(grow, OUT / "graph_spectra.parquet")
    print(f"  graph spectra: {[(g['name'], g['matches']) for g in grow]} [{time.time() - t0:.0f}s]", flush=True)

    big = next(b for b in load("data/algebraic/binary_groups.parquet") if b["group_order"] == 120)
    chars = np.array([[v[0] for v in row] for row in json.loads(big["characters"])])          # [irrep][class], real
    sizes = list(big["class_sizes"])
    ident_col = next(c for c in range(len(sizes)) if sizes[c] == 1 and (chars[:, c] > 0).all())
    degs = chars[:, ident_col]
    natural = next(i for i in range(len(chars)) if abs(degs[i] - 2) < 1e-6)
    col_of = np.array([int(np.argmin(np.abs(chars[natural] - 2 * q[0]))) for q in Q])
    assert [int((col_of == c).sum()) for c in range(len(sizes))] == sizes
    near = int(np.argmin(np.abs(chars[natural] - 2 * math.cos(math.pi / 5))))
    eig_of = 12 * (1 - chars[:, near] / degs)                                                  # one value per character
    order_by_value = np.argsort(eig_of)
    log["characters"] = {"degrees": [int(round(d)) for d in degs], "eigenvalue_per_character": [float(x) for x in eig_of],
                         "class_of_the_neighbours_has_size": sizes[near]}

    # ---- 3. the smooth Laplace operator on the 42 quotients
    forms = QuaternaryForms(12)
    molien = {b["group_order"]: list(b["molien_coefficients"]) for b in load("data/algebraic/binary_groups.parquet")}
    sphere_counts = np.array([(k + 1) ** 2 for k in range(1001)], dtype=float)
    ks = np.arange(1001)
    qrow, srow, mrow = [], [], []
    for c in census:
        pairs = json.loads(c["rotations"])
        A, B = np.array([p[0] for p in pairs]), np.array([p[1] for p in pairs])
        order = len(pairs)
        # the vertex graph of the quotient, by characters
        mult = [float((chars[i, col_of[A]] * chars[i, col_of[B]]).mean()) for i in range(len(chars))]
        predicted = [[float(eig_of[i]), int(round(mult[i]))] for i in order_by_value]
        measured = grouped(vertex_spectra[c["class"]])
        # the smooth spectrum, by characters
        m = chebyshev_products(Q[A, 0], Q[B, 0], 1000)
        mi = np.rint(m).astype(np.int64)
        rounding = float(np.abs(m - mi).max())
        # the same by averaging on polynomials in four variables
        inv, proj_err = forms.invariants([rotation_matrix(Q[a], Q[b]) for a, b in pairs])
        inv_i = [int(round(x)) for x in inv]
        direct = [inv_i[k] - (inv_i[k - 2] if k >= 2 else 0) for k in range(13)]
        one_sided = c["left_factor_order"] == 2 or c["right_factor_order"] == 2
        mol = molien.get(order) if one_sided else None
        first = next(k for k in range(1, 1001) if mi[k] > 0)
        heat = lambda t: float((mi * np.exp(-t * ks * (ks + 2))).sum() * order * 4 * t ** 1.5 * math.exp(-t) / math.sqrt(math.pi))
        qrow.append({"class": c["class"], "kind": c["kind"], "label": c["label"], "group_order": order, "vertices": len(vertex_spectra[c["class"]]),
                     "spectrum_measured": json.dumps(measured), "spectrum_by_characters": json.dumps(predicted),
                     "character_multiplicity_error": float(max(abs(x - round(x)) for x in mult)),
                     "matches": same_spectrum(measured, predicted, 1e-8),
                     "six_smallest_discrete": [p[1] for p in predicted[:6]], "six_smallest_smooth": [int(x) for x in mi[:6]],
                     "six_smallest_equal": [p[1] for p in predicted[:6]] == [int(x) for x in mi[:6]]})
        srow.append({"class": c["class"], "kind": c["kind"], "mirror_class": c["mirror_class"], "label": c["label"], "group_order": order,
                     "left_factor_order": c["left_factor_order"], "right_factor_order": c["right_factor_order"],
                     "multiplicities_k_0_to_120": [int(x) for x in mi[:121]], "rounding_error": rounding,
                     "by_averaging_k_0_to_12": direct, "averaging_matches": direct == [int(x) for x in mi[:13]], "projection_error": proj_err,
                     "invariant_error": float(max(abs(x - round(x)) for x in inv)),
                     "one_sided": one_sided, "molien_matches_k_0_to_80": (all(int(mi[k]) == (k + 1) * mol[k] for k in range(81)) if mol else None),
                     "first_k": first, "first_multiplicity": int(mi[first]), "first_eigenvalue": first * (first + 2),
                     "heat_ratio_t_0_0005": heat(0.0005), "heat_ratio_t_0_005": heat(0.005), "heat_ratio_t_0_05": heat(0.05),
                     "eigenvalues_up_to_k_1000": int(mi.sum()), "weyl_ratio_k_1000": float(mi.sum() * order / sphere_counts.sum())})
        mrow += [{"class": c["class"], "k": k, "eigenvalue": k * (k + 2), "multiplicity": int(mi[k])} for k in range(121)]
    write(qrow, OUT / "quotient_graph_spectra.parquet")
    write(srow, OUT / "space_form_spectra.parquet")
    write(mrow, OUT / "space_form_multiplicities.parquet")
    print(f"  quotient graphs match characters: {sum(q['matches'] for q in qrow)} of 42; six smallest equal: {sum(q['six_smallest_equal'] for q in qrow)}; "
          f"averaging matches: {sum(s['averaging_matches'] for s in srow)}; distinct spectra: {len({tuple(s['multiplicities_k_0_to_120']) for s in srow})} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Morse theory: (a) height functions on simple polytopes, (b) geodesics on spheres
    prow = []
    for h in load("data/combinatorics/shape_h_vectors.parquet"):
        if not (h["simple"] and h["shape"] in with_coords):
            continue
        X = coordinates(h["shape"], h["dim"])
        E = edges_of(X)
        deg = np.bincount(E.ravel(), minlength=len(X))
        hv = [int(x) for x in h["h_vector"]]
        counts, gaps = [], []
        for _ in range(5):
            heights = X @ rng.normal(size=h["dim"])
            counts.append(descending_counts(len(X), E, heights))
            gaps.append(float(np.diff(np.sort(heights)).min()))
        prow.append({"shape": h["shape"], "dim": h["dim"], "vertices": len(X), "edges": len(E), "every_vertex_has_dim_edges": bool((deg == h["dim"]).all()),
                     "h_vector": hv, "counts_first_direction": counts[0], "all_five_directions_equal_h": all(cn == hv for cn in counts),
                     "smallest_height_gap": min(gaps)})
    write(prow, OUT / "morse_polytopes.parquet")
    print(f"  Morse counts: {sum(p['all_five_directions_equal_h'] for p in prow)} of {len(prow)} shapes give the h-vector [{time.time() - t0:.0f}s]", flush=True)
    erow = []
    for n in (2, 3, 4):
        for lp in (0.3, 1.7, 2.3, 3.7, 4.3, 0.8, 1.2, 2.8):
            ev, grad = geodesic_hessian(n, lp * math.pi, segments=60)
            erow.append({"sphere_dim": n, "length_over_pi": lp, "segments": 60, "negative_directions": int((ev < -1e-4).sum()),
                         "zero_directions": int((np.abs(ev) <= 1e-4).sum()), "predicted": (n - 1) * math.floor(lp),
                         "gradient": grad, "smallest_absolute_eigenvalue": float(np.abs(ev).min()), "directions": len(ev)})
    write(erow, OUT / "geodesics.parquet")
    print(f"  geodesics: {[(r['sphere_dim'], r['length_over_pi'], r['negative_directions']) for r in erow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Lefschetz numbers of the symmetries of simplicial regular polytopes
    stop3 = {g["group"]: g for g in load("data/harmonic/finite_groups.parquet")}
    targets = []
    for s in shapes:
        if not s["regular"] or s["shape"] not in with_coords or not s["schlafli"]:
            continue
        n, sch = s["dim"], list(s["schlafli"])
        if n == 2 and (sch[0] in (3, 4) or 5 <= sch[0] <= 12):
            targets.append((s, {3: "A2", 4: "B2"}.get(sch[0], f"I2({sch[0]})")))
        elif n >= 3 and sch == [3] * (n - 1):
            targets.append((s, f"A{n}"))
        elif n >= 3 and sch == [3] * (n - 2) + [4]:
            targets.append((s, f"B{n}"))
        elif s["name"] == "icosahedron":
            targets.append((s, "H3"))
        elif s["name"] == "600-cell":
            targets.append((s, "H4"))
    lrow, lsum = [], []
    for s, gname in targets:
        n = s["dim"]
        X = coordinates(s["shape"], n)
        X = X - X.mean(axis=0)
        refl = reflections_of(X)
        perms = [r[0] for r in refl]
        expected_order = s["largest_constructing_group_order"]
        G = enumerate_group(perms, 20000) if expected_order <= 20000 else None
        exhaustive = G is not None
        if G is None:
            G = random_elements(perms, 5000, rng, 3 * n)
        faces = [np.arange(len(X))[:, None], edges_of(X)] if n == 2 else simplicial_faces(X)
        if n == 2:
            faces[1] = np.sort(faces[1], axis=1)
        L = lefschetz_numbers(faces, G)
        det, fixed = matrices_of(X, G)
        formula = 1 + (-1) ** (n - 1) * det
        euler_fixed = np.where(fixed % 2 == 1, 2, 0)                  # a fixed sphere of even dimension has 2, of odd dimension 0; no fixed point: 0
        combos = {}
        for a, b, c, d, f in zip(det.tolist(), fixed.tolist(), L.tolist(), formula.tolist(), euler_fixed.tolist()):
            combos[(a, b, c, d, f)] = combos.get((a, b, c, d, f), 0) + 1
        for (a, b, c, d, f), cnt in sorted(combos.items()):
            lrow.append({"shape": s["shape"], "name": s["name"], "determinant": a, "fixed_space_dimension": b, "lefschetz_number_from_faces": c,
                         "one_plus_or_minus_determinant": d, "euler_characteristic_of_fixed_sphere": f, "elements": cnt})
        fixed_counts = np.bincount(fixed, minlength=n + 1).tolist()
        s3 = stop3.get(gname)
        lsum.append({"shape": s["shape"], "name": s["name"], "dim": n, "group": gname, "reflections": len(refl), "group_order_stop1": expected_order,
                     "exhaustive": exhaustive, "elements_examined": len(G), "faces": [len(f) for f in faces],
                     "all_three_agree": bool(((L == formula) & (L == euler_fixed)).all()),
                     "elements_with_lefschetz_0": int((L == 0).sum()), "elements_with_lefschetz_2": int((L == 2).sum()),
                     "without_fixed_point": int((fixed == 0).sum()), "without_fixed_point_and_rotation": int(((fixed == 0) & (det == 1)).sum()),
                     "fixed_space_counts": fixed_counts, "stop3_fixed_space_counts": list(s3["fixed_space_counts"]) if s3 else None,
                     "counts_match_stop3": (fixed_counts == list(s3["fixed_space_counts"]) if (s3 and exhaustive) else None)})
        print(f"    {s['name']}: {gname}, {len(refl)} reflections, {len(G)} elements{'' if exhaustive else ' (sample)'}, agree {lsum[-1]['all_three_agree']} [{time.time() - t0:.0f}s]", flush=True)
    write(lrow, OUT / "lefschetz.parquet")
    write(lsum, OUT / "lefschetz_summary.parquet")

    # ---- 6. critical points of perturbed simple singularities
    sing18 = {g["singularity"]: g for g in load("data/analytic/singularities.parquet")}
    fam = [(f"A{k}", f"x^2 + y^{k + 1}", {(2, 0): 1, (0, k + 1): 1}) for k in range(1, 9)]
    fam += [(f"D{k}", f"x^2 y + y^{k - 1}", {(2, 1): 1, (0, k - 1): 1}) for k in range(4, 9)]
    fam += [("E6", "x^3 + y^4", {(3, 0): 1, (0, 4): 1}), ("E7", "x^3 + x y^3", {(3, 0): 1, (1, 3): 1}), ("E8", "x^3 + y^5", {(3, 0): 1, (0, 5): 1}),
            ("x^2 y - y^3", "x^2 y - y^3", {(2, 1): 1, (0, 3): -1})]
    crow, csum = [], []
    for name, eq, f in fam:
        mu = sing18[name]["nodes_of_diagram"] if name in sing18 else 4
        counts, nondeg, reals, sums, resid, gap = set(), True, [], [], 0.0, math.inf
        for i in range(20):
            c1 = Fraction(int(rng.integers(1, 21)) * int(rng.choice([-1, 1])), int(rng.integers(1, 8)))
            c2 = Fraction(int(rng.integers(1, 21)) * int(rng.choice([-1, 1])), int(rng.integers(1, 8)))
            n_pts, ok, pts, hess, r = critical_points(f, c1, c2)
            counts.add(n_pts)
            nondeg &= ok
            resid = max(resid, r)
            n_real, sign_sum = 0, 0
            for (x, y), hd in zip(pts, hess):
                im = abs(x.imag) + abs(y.imag)
                real = im < 1e-7
                if not real:
                    gap = min(gap, im)
                n_real += int(real)
                sign_sum += int(np.sign(hd.real)) if real else 0
                crow.append({"singularity": name, "perturbation": i, "c1": str(c1), "c2": str(c2), "x_re": float(x.real), "x_im": float(x.imag),
                             "y_re": float(y.real), "y_im": float(y.imag), "hessian_re": float(hd.real), "hessian_im": float(hd.imag), "real": bool(real)})
            reals.append(n_real)
            sums.append(sign_sum)
        csum.append({"singularity": name, "equation": eq, "nodes_of_diagram_stop18": mu, "perturbations": 20, "complex_critical_points": sorted(counts),
                     "all_non_degenerate": nondeg, "real_critical_points_seen": sorted(set(reals)), "hessian_sign_sums_seen": sorted(set(sums)),
                     "largest_residual": resid, "smallest_imaginary_part_of_a_complex_point": (gap if gap < math.inf else None)})
    write(crow, OUT / "critical_points.parquet")
    write(csum, OUT / "morsifications.parquet")
    print(f"  morsifications: {[(c['singularity'], c['complex_critical_points'], c['real_critical_points_seen'], c['hessian_sign_sums_seen']) for c in csum]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 7. angle defects
    arow = []
    for s in shapes:
        if s["dim"] != 3:
            continue
        P = coordinates(s["shape"], 3)
        d = angle_defects(P)
        dual = dual_polyhedron(P)
        dd = angle_defects(dual)
        arow.append({"shape": s["shape"], "name": s["name"], "vertices": len(P), "smallest_defect": float(d.min()), "largest_defect": float(d.max()),
                     "four_pi_over_vertices": 4 * math.pi / len(P), "total_defect": float(d.sum()), "faces_stop1": s["f_vector"][2],
                     "dual_vertices": len(dual), "dual_total_defect": float(dd.sum()), "dual_smallest_defect": float(dd.min()),
                     "dual_largest_defect": float(dd.max()), "dual_different_defects": len(grouped(dd, 1e-9))})
    write(arow, OUT / "angle_defects.parquet")
    print(f"  angle defects: {[(a['name'], round(a['total_defect'] / math.pi, 9), round(a['dual_total_defect'] / math.pi, 9)) for a in arow]} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
