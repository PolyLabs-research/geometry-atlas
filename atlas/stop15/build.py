"""Stop 15 build: group algebras and their blocks, the icosians and Hurwitz's quaternions as lattices,
Clifford algebras as matrix algebras, Hecke algebras and Kazhdan-Lusztig polynomials, quaternion algebras over Q.

  uv run python -m atlas.stop15.build

Reads data/coxeter, data/lie, data/harmonic, data/numbers. Writes data/noncommutative/*.parquet.
"""
import json
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.algebraic import character_table
from atlas.finite import generator_perms
from atlas.ktheory import real_module, relations_hold
from atlas.lie import iso
from atlas.noncommutative import (CoxeterGroup, central_idempotents, conic_solution, conjugate, contains_pattern, exact_det, exact_quaternion,
                                  form_reduced_trace, form_reduced_trace_rational, form_trace_norm, form_twisted, gram, hermite_basis, indicators, lattice_coordinates,
                                  left_matrix, qmul_exact, ramified_places, simple_roots)
from atlas.numtheory import moebius, short_vectors
from atlas.rings import nullspace_mod, rank_mod
from atlas.topology import binary_icosahedral, multiplication_table, subgroup_classes

OUT = Path("data/noncommutative")
P_BIG = 1000000007
HECKE_GROUPS = ["A1", "A2", "B2", "I2(5)", "I2(6)", "A3", "B3", "H3", "A4", "D4"]
KL_GROUPS = ["S3", "S4", "S5", "B2", "I2(5)", "I2(6)", "B3", "H3"]


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def block_label(d, ind):
    if ind == 1:
        return "R" if d == 1 else f"M{d}(R)"
    if ind == 0:
        return "C" if d == 1 else f"M{d}(C)"
    return "H" if d == 2 else f"M{d // 2}(H)"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()

    # ---- 1. group algebras
    Q = binary_icosahedral()
    T = multiplication_table(Q)
    e = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    classes, _ = subgroup_classes(T, e)
    grow, brow = [], []
    for H, _ in classes:
        els = sorted(H)
        n = len(els)
        pos = {g: i for i, g in enumerate(els)}
        TL = np.array([[pos[int(T[x, y])] for y in els] for x in els], dtype=np.int64)
        one = pos[e]
        inv = [int(np.where(TL[a] == one)[0][0]) for a in range(n)]
        cls, sizes, reps, X, err = character_table(TL, one)
        idem = central_idempotents(TL, cls, X, inv)
        mats = [left_matrix(TL, x) for x in idem]
        k = len(idem)
        orth = max(float(np.abs(mats[a] @ mats[b] - (mats[a] if a == b else 0)).max()) for a in range(k) for b in range(k))
        total = float(np.abs(sum(mats) - np.eye(n)).max())
        dims = [int(round(X[a, cls[one]].real)) for a in range(k)]
        ranks = [int(np.linalg.matrix_rank(m, tol=1e-8)) for m in mats]
        ind, ind_err = indicators(TL, cls, X)
        square_one = sum(1 for g in range(n) if TL[g, g] == one)
        # pair up complex-conjugate characters: over the reals each pair is one block M_d(C)
        real_blocks = []
        used = set()
        for a in range(k):
            if a in used:
                continue
            if ind[a] == 0:
                b = next(c for c in range(k) if c not in used and c != a and np.allclose(X[c], X[a].conj(), atol=1e-8))
                used |= {a, b}
            else:
                used.add(a)
            real_blocks.append(block_label(dims[a], ind[a]))
        quat_ok = None
        if n == 8:                                                   # the quaternionic block of the group of order 8, by hand
            a2 = next(a for a in range(k) if dims[a] == 2)
            E = mats[a2]
            order4 = [g for g in range(n) if TL[TL[g, g], TL[g, g]] == one and TL[g, g] != one]
            i_ = order4[0]
            j_ = next(g for g in order4 if g not in (i_, inv[i_]))
            k_ = int(TL[i_, j_])
            Pm = lambda g: left_matrix(TL, np.eye(n)[g])
            Ei, Ej, Ek = E @ Pm(i_), E @ Pm(j_), E @ Pm(k_)
            quat_ok = bool(np.allclose(Ei @ Ei, -E) and np.allclose(Ej @ Ej, -E) and np.allclose(Ek @ Ek, -E) and np.allclose(Ei @ Ej, Ek)
                           and np.allclose(Ej @ Ei, -Ek) and np.linalg.matrix_rank(np.array([m.ravel() for m in (E, Ei, Ej, Ek)]), tol=1e-8) == 4 and ranks[a2] == 4)
        grow.append({"group_order": n, "classes": k, "degrees": sorted(dims), "idempotents_orthogonal_error": orth, "idempotents_sum_error": total,
                     "block_dimensions_are_squares": ranks == [d * d for d in dims], "real": ind.count(1), "complex": ind.count(0), "quaternionic": ind.count(-1),
                     "quaternionic_degrees": sorted(d for d, i in zip(dims, ind) if i == -1), "indicator_rounding_error": float(ind_err),
                     "indicators_times_degrees": sum(i * d for i, d in zip(ind, dims)), "elements_with_square_one": square_one,
                     "real_group_algebra": " + ".join(sorted(real_blocks, key=lambda s: (len(s), s))), "sum_of_squared_degrees_is_order": sum(d * d for d in dims) == n,
                     "quaternion_relations_in_block": quat_ok})
        brow += [{"group_order": n, "degree": d, "indicator": i, "block_dimension": r, "block_over_the_reals": block_label(d, i)} for d, i, r in zip(dims, ind, ranks)]
    write(grow, OUT / "group_algebras.parquet")
    write(brow, OUT / "group_algebra_blocks.parquet")
    refl = [{"group": g["group"], "order": g["order"], "degrees": g["degrees"], "all_indicators_plus_one": g["indicators_all_plus_one"],
             "sum_of_squares": g["sum_squared_degrees"], "real_group_algebra_blocks": len(g["degrees"]), "largest_block": f"M{max(g['degrees'])}(R)"}
            for g in load("data/harmonic/finite_groups.parquet")]
    write(refl, OUT / "reflection_group_algebras.parquet")
    print(f"  group algebras: {[(g['group_order'], g['real_group_algebra']) for g in grow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. the icosians and Hurwitz's quaternions
    exact = [exact_quaternion(q) for q in Q]
    algebras = {a["algebra"]: a for a in load("data/lie/algebras.parquet")}
    shells = {(r["lattice"], r["norm_num"] // r["norm_den"]): r["points"] for r in load("data/numbers/lattice_shells.parquet") if r["norm_num"] % r["norm_den"] == 0}
    orow, e8rows = [], []
    sigma = (2, -2, 0, 0, 0, 0, 0, 0)                               # (1 - sqrt 5)/2, times 4
    phi, phi_inv = (2, 2, 0, 0, 0, 0, 0, 0), (-2, 2, 0, 0, 0, 0, 0, 0)
    for name, units in (("icosians", exact), ("Hurwitz quaternions", [u for u in exact if not any(u[1::2])])):
        basis = hermite_basis(units)
        rank = len(basis)
        closed = all(lattice_coordinates(basis, qmul_exact(u, v)) is not None for u in basis for v in basis)
        G_norm = gram(basis, form_trace_norm)                         # (c G c) / 8 = Tr N for the icosians; / 16 = N for rational ones
        if name == "icosians":
            counts = short_vectors(G_norm, 8, 2)
            norm_one = counts.get(16, 0)
            G_lat = [[x // 8 for x in row] for row in gram(basis, form_twisted)]
            assert all(x % 8 == 0 for row in gram(basis, form_twisted) for x in row)
            shortest = [u for u in units] + [qmul_exact(sigma, u) for u in units]
            form = lambda u, v: form_twisted(u, v) // 8
            ref, lat_name = json.loads(algebras["E8"]["cartan"]), "E8"
        else:
            counts = short_vectors(G_norm, 16, 1)
            norm_one = counts.get(16, 0)
            G_lat = [[x // 8 for x in row] for row in G_norm]        # 2 Re(u conj v) = form / 8
            shortest = list(units)
            form = lambda u, v: form_trace_norm(u, v) // 8
            ref, lat_name = json.loads(algebras["D4"]["cartan"]), "D4"
        lat_counts = short_vectors(G_lat, 1, 4)
        simple, cartan = simple_roots(shortest, form)
        tr_det = exact_det(gram(basis, form_reduced_trace if name == "icosians" else form_reduced_trace_rational))
        orow.append({"ring": name, "units_used": len(units), "rank": rank, "closed_under_multiplication": closed, "elements_of_norm_one": norm_one,
                     "contains_golden_ratio_and_inverse": lattice_coordinates(basis, phi) is not None and lattice_coordinates(basis, phi_inv) is not None,
                     "trace_form": "Tr of reduced trace of xy, down to Q" if name == "icosians" else "reduced trace of xy", "trace_form_determinant": str(tr_det), "lattice_gram": json.dumps(G_lat), "lattice_even": all(G_lat[i][i] % 2 == 0 for i in range(rank)),
                     "lattice_determinant": str(exact_det(G_lat)), "shortest_vectors": lat_counts.get(2, 0), "next_shell": lat_counts.get(4, 0),
                     "shortest_are_the_units_and_multiples": lat_counts.get(2, 0) == len(set(shortest)) and all(form(u, u) == 2 for u in shortest),
                     "simple_roots": len(simple), "lattice_type": lat_name, "cartan_equals_stop2": iso(cartan, ref) is not None,
                     "stop2_roots": algebras[lat_name]["roots"], "stop7_shortest": shells.get((lat_name, 2)), "stop7_next_shell": shells.get((lat_name, 4)),
                     "basis": json.dumps(basis)})
        if name == "icosians":
            unit_set = set(units)
            e8rows = [{"vector_times_4": list(v), "is_one_of_the_120": v in unit_set, "twisted_norm": form(v, v)} for v in sorted(set(shortest))]
    write(orow, OUT / "quaternion_orders.parquet")
    write(e8rows, OUT / "e8_from_icosians.parquet")
    print(f"  quaternion rings: {[(o['ring'], o['rank'], o['elements_of_norm_one'], o['trace_form_determinant'], o['lattice_determinant'], o['shortest_vectors'], o['next_shell']) for o in orow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Clifford algebras
    crow = []
    for eps in (-1, 1):
        for n in range(0, 11):
            mats, d = real_module(n, eps)
            ok = relations_hold(mats, eps)
            mono = [np.eye(d, dtype=np.int64)]
            for I in range(1, 2 ** n):
                b = (I & -I).bit_length() - 1
                mono.append(mats[b] @ mono[I ^ (1 << b)])
            tr2 = sum(int(np.trace(m)) ** 2 for m in mono)
            commutant = tr2 // 2 ** n
            span = rank_mod(np.array([m.ravel() for m in mono]), P_BIG)
            direct = None
            if d <= 8 and n >= 1:
                eye = np.eye(d, dtype=np.int64)
                eqs = np.vstack([np.kron(eye, g) - np.kron(g.T, eye) for g in mats])
                direct = len(nullspace_mod(eqs, P_BIG))
            division = {1: "R", 2: "C", 4: "H"}[commutant]
            size = d // commutant
            crow.append({"generators": n, "square": eps, "module_dimension": d, "relations_hold": ok, "commuting_algebra_dimension": commutant,
                         "trace_sum_exact": tr2 % 2 ** n == 0, "commuting_dimension_by_nullspace": direct, "span_dimension": span, "two_to_n": 2 ** n,
                         "span_is_module_squared_over_commutant": span == d * d // commutant, "image": (division if size == 1 else f"M{size}({division})"),
                         "whole_algebra": (division if size == 1 else f"M{size}({division})") + (" twice" if span * 2 == 2 ** n else "")})
    write(crow, OUT / "clifford_algebras.parquet")
    print(f"  Clifford: {[(c['generators'], c['whole_algebra']) for c in crow if c['square'] == -1]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Hecke algebras and Kazhdan-Lusztig polynomials
    groups = {g["group"]: g for g in load("data/coxeter/groups.parquet")}

    def coxeter(name):
        if name.startswith("S"):
            n = int(name[1:])
            gens = [tuple(i + 1 if j == i else i if j == i + 1 else j for j in range(n)) for i in range(n - 1)]
            m = [[1 if a == b else 3 if abs(a - b) == 1 else 2 for b in range(n - 1)] for a in range(n - 1)]
            return CoxeterGroup(gens), m
        M = json.loads(groups[name]["matrix"])
        return CoxeterGroup(generator_perms(M)[0]), M

    hrow = []
    for name in HECKE_GROUPS:
        W, M = coxeter(name)
        assert W.order == groups[name]["order"]
        ok = {}
        for q in (1, 2, 3, 5, 7):
            Tm = W.hecke_matrices(q)
            eye = np.eye(W.order, dtype=np.int64)
            quad = all(np.array_equal((A - q * eye) @ (A + eye), 0 * eye) for A in Tm)
            braid = True
            for a in range(W.n_gens):
                for b in range(a + 1, W.n_gens):
                    left, right = eye, eye
                    for step in range(M[a][b]):
                        left = (Tm[a] if step % 2 == 0 else Tm[b]) @ left
                        right = (Tm[b] if step % 2 == 0 else Tm[a]) @ right
                    braid &= np.array_equal(left, right)
            ok[q] = (quad, braid)
            if q == 1:
                perm = all(A.sum() == W.order and all(A[W.left[s][w], w] == 1 for w in range(W.order)) for s, A in enumerate(Tm))
        hrow.append({"group": name, "order": W.order, "generators": W.n_gens, "quadratic_relation_holds": all(ok[q][0] for q in (2, 3, 5, 7)),
                     "braid_relations_hold": all(ok[q][1] for q in (2, 3, 5, 7)), "at_q_1_group_permutations": perm,
                     "poincare_polynomial": [W.length.count(l) for l in range(max(W.length) + 1)]})
    write(hrow, OUT / "hecke_algebras.parquet")
    print(f"  Hecke: {[(h['group'], h['quadratic_relation_holds'], h['braid_relations_hold']) for h in hrow]} [{time.time() - t0:.0f}s]", flush=True)
    krow, nontrivial = [], []
    for name in KL_GROUPS:
        W, _ = coxeter(name)
        P, le = W.kazhdan_lusztig()
        not_one = {k: v for k, v in P.items() if v != [1]}
        row = {"group": name, "order": W.order, "pairs_in_bruhat_order": len(P), "pairs_with_polynomial_not_1": len(not_one),
               "distinct_polynomials": json.dumps(sorted({tuple(v) for v in P.values()})), "largest_degree": max(len(v) - 1 for v in P.values()),
               "largest_value_at_1": max(sum(v) for v in P.values()), "all_coefficients_non_negative": all(c >= 0 for v in P.values() for c in v),
               "constant_terms_all_1": all(v[0] == 1 for v in P.values()),
               "degree_bound_holds": all(2 * (len(v) - 1) <= max(W.length[w] - W.length[x] - 1, 0) for (x, w), v in P.items()),
               "elements_with_P_e_w_equal_1": sum(1 for w in range(W.order) if P[(0, w)] == [1]), "avoiders_of_3412_and_4231": None, "same_elements": None}
        if name.startswith("S"):
            one_line = lambda w: tuple(x + 1 for x in W.elements[w])
            avoid = {w for w in range(W.order) if not contains_pattern(one_line(w), (3, 4, 1, 2)) and not contains_pattern(one_line(w), (4, 2, 3, 1))}
            row["avoiders_of_3412_and_4231"] = len(avoid)
            row["same_elements"] = avoid == {w for w in range(W.order) if P[(0, w)] == [1]}
            if name == "S4":
                nontrivial = [{"x": "".join(map(str, one_line(x))), "w": "".join(map(str, one_line(w))), "polynomial": v} for (x, w), v in sorted(not_one.items())]
        krow.append(row)
    write(krow, OUT / "kazhdan_lusztig.parquet")
    write(nontrivial, OUT / "kazhdan_lusztig_s4.parquet")
    print(f"  KL: {[(k['group'], k['pairs_in_bruhat_order'], k['pairs_with_polynomial_not_1'], k['largest_value_at_1']) for k in krow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. quaternion algebras over the rationals
    vals = [a for a in range(-13, 14) if a not in (0, 1) and moebius(abs(a)) != 0]
    qrow = []
    for i, a in enumerate(vals):
        for b in vals[i:]:
            ram = ramified_places(a, b)
            sol = conic_solution(a, b, 60)
            qrow.append({"a": a, "b": b, "ramified_places": ["infinity" if p == 0 else str(p) for p in ram], "number_ramified": len(ram),
                         "splits": not ram, "conic_solution": list(sol) if sol else None, "solution_found": sol is not None})
    write(qrow, OUT / "quaternion_algebras.parquet")
    print(f"  quaternion algebras: {len(qrow)} pairs, {sum(r['splits'] for r in qrow)} split [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1, default=str))


if __name__ == "__main__":
    main()
