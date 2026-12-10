"""Stop 16 build: the 31 simple Lie algebras of stop 2 as multiplication tables, the octonions, integral octonions,
Jordan algebras of Hermitian matrices and the exceptional Lie algebras they carry.

  uv run python -m atlas.stop16.build

Reads data/lie, data/harmonic, data/combinatorics. Writes data/nonassociative/*.parquet.
"""
import itertools
import json
import random
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.algebraic import extend_isomorphism
from atlas.lie import iso, roots as roots_of_cartan
from atlas.nonassoc import (Hermitian3, LatticeLieAlgebra, analyse, cartan_from_roots, classical_basis, derivations, division_algebras, hamming_codes,
                            lattice_closed, mult, roots_of, units_of)
from atlas.noncommutative import simple_roots

OUT = Path("data/nonassociative")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def classical_of(name):
    fam, k = name[0], int(name[1:])
    return {"A": ("sl", k + 1, 2 * (k + 1)), "B": ("so", 2 * k + 1, 2 * k - 1), "D": ("so", 2 * k, 2 * k - 2), "C": ("sp", k, 2 * k + 2)}[fam]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    algebras = {a["algebra"]: a for a in load("data/lie/algebras.parquet")}
    irrep_dims = {}
    for r in load("data/harmonic/lie_irreps.parquet"):
        irrep_dims.setdefault(r["algebra"], set()).add(str(r["dimension"]))
    by_shape = lambda dim, rank: sorted(a["algebra"] for a in algebras.values() if a["dimension"] == dim and a["rank"] == rank)
    with_module = lambda names, d: [n for n in names if str(d) in irrep_dims.get(n, set())]
    table_rows = []

    # ---- 1. the classical algebras
    crow = []
    for name, a in algebras.items():
        if name[0] not in "ABCD":
            continue
        kind, n, want = classical_of(name)
        mats, nd = classical_basis(kind, n)
        m = len(mats)
        roots = roots_of(mats, nd)
        G = [[int(np.trace(x @ y)) for y in mats[:nd]] for x in mats[:nd]]
        simple, A = cartan_from_roots(roots, G)
        B = np.array([x.ravel() for x in mats], dtype=float)
        pinv = np.linalg.pinv(B)
        stack = np.array(mats)
        C = np.einsum("iab,jbc->ijac", stack, stack)
        C = C - C.transpose(1, 0, 2, 3)
        S = np.rint(C.reshape(m, m, -1).astype(float) @ pinv).astype(np.int64)      # exact whole-number coordinates, checked next
        exact = bool((np.einsum("ija,ab->ijb", S, np.array([x.ravel() for x in mats])) == C.reshape(m, m, -1)).all())
        K = np.einsum("iba,jab->ij", S, S)
        Tr = np.einsum("iab,jba->ij", stack, stack)
        ratio = sorted({int(k) // int(t) for k, t in zip(K.ravel(), Tr.ravel()) if t})
        multiple = bool((K == ratio[0] * Tr).all()) if len(ratio) == 1 else False
        jac = bool((np.einsum("ija,kab->ijkb", S, S) + np.einsum("jka,iab->ijkb", S, S) + np.einsum("kia,jab->ijkb", S, S) == 0).all()) if m <= 60 else None
        crow.append({"algebra": name, "matrices": {"sl": f"{n} by {n}, trace 0", "so": f"{n} by {n}, orthogonal form", "sp": f"{2 * n} by {2 * n}, symplectic form"}[kind],
                     "dimension": m, "stop2_dimension": a["dimension"], "diagonal_part": nd, "stop2_rank": a["rank"], "roots": len(set(roots)), "stop2_roots": a["roots"],
                     "cartan_equals_stop2": iso(A, json.loads(a["cartan"])) is not None, "brackets_exact_in_basis": exact,
                     "jacobi_checked_on_all_triples": jac, "killing_over_trace": ratio[0] if len(ratio) == 1 else None, "killing_is_that_multiple": multiple,
                     "predicted_multiple": want, "stop2_dual_coxeter_number": a["dual_coxeter_number"],
                     "killing_nondegenerate": int(np.linalg.matrix_rank(K.astype(float))) == m,
                     "nonzero_structure_constants": int(np.count_nonzero(S))})
        for i, j, k in np.argwhere(S):
            if i < j:
                table_rows.append({"algebra": name, "i": int(i), "j": int(j), "k": int(k), "coefficient": int(S[i, j, k])})
    write(crow, OUT / "classical_lie_algebras.parquet")
    print(f"  classical: {len(crow)} algebras; all Cartan matrices = stop 2: {all(c['cartan_equals_stop2'] for c in crow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. E6, E7, E8 from the lattice
    erow = []
    rng = random.Random(16)
    for name in ("E6", "E7", "E8"):
        a = algebras[name]
        A = json.loads(a["cartan"])
        L = LatticeLieAlgebra(A, roots_of_cartan(A))
        n, dim = L.n, L.dim
        anti = all(L.bracket_basis(x, y) == {k: -v for k, v in L.bracket_basis(y, x).items()} for x in range(dim) for y in range(x, dim))
        triples = 0
        jac = True
        t1 = time.time()
        for x in range(dim):
            for y in range(x + 1, dim):
                bxy = L.bracket_basis(x, y)
                for z in range(y + 1, dim):
                    triples += 1
                    if not L.jacobi(x, y, z):
                        jac = False
            if time.time() - t1 > 240:                               # time guard: fall back to sampling
                break
        complete = triples == dim * (dim - 1) * (dim - 2) // 6
        sampled = 0
        if not complete:
            for _ in range(300000):
                x, y, z = rng.sample(range(dim), 3)
                sampled += 1
                jac &= L.jacobi(x, y, z)
        KC = [[L.killing(i, j) for j in range(n)] for i in range(n)]
        factor = KC[0][0] // A[0][0]
        pairs = [L.killing(L.index[r], L.index[tuple(-x for x in r)]) for r in L.roots]
        others = 0
        for _ in range(2000):
            r1, r2 = rng.sample(L.roots, 2)
            if tuple(-x for x in r1) != r2:
                others += L.killing(L.index[r1], L.index[r2]) != 0
        erow.append({"algebra": name, "dimension": dim, "stop2_dimension": a["dimension"], "bracket_antisymmetric": anti, "jacobi_triples_checked": triples + sampled,
                     "all_unordered_triples": complete, "jacobi_holds": jac, "killing_on_diagonal_part": json.dumps(KC), "killing_factor": factor,
                     "killing_is_factor_times_cartan": KC == [[factor * x for x in row] for row in A], "twice_stop2_dual_coxeter_number": 2 * a["dual_coxeter_number"],
                     "killing_root_with_opposite": sorted(set(pairs)), "nonzero_for_every_root": all(pairs), "other_pairs_sampled": 2000, "other_pairs_nonzero": others})
        for x in range(dim):
            for y in range(x + 1, dim):
                for k, v in L.bracket_basis(x, y).items():
                    table_rows.append({"algebra": name, "i": x, "j": y, "k": k, "coefficient": v})
        print(f"  {name}: dim {dim}, Jacobi on {triples + sampled:,} triples: {jac}, Killing factor {factor} [{time.time() - t0:.0f}s]", flush=True)
    write(erow, OUT / "lattice_lie_algebras.parquet")
    write(table_rows, OUT / "structure_constants.parquet")

    # ---- 3. the octonions
    alg = division_algebras()
    O = alg["octonions"]
    unit = np.eye(8, dtype=np.int64)
    nrng = np.random.default_rng(16)
    samples = [nrng.integers(-5, 6, size=(2, 8)) for _ in range(300)]
    norm_ok = all(int((mult(O, u, v) ** 2).sum()) == int((u ** 2).sum()) * int((v ** 2).sum()) for u, v in samples)
    alt_ok = all((mult(O, u, mult(O, u, v)) == mult(O, mult(O, u, u), v)).all() and (mult(O, mult(O, v, u), u) == mult(O, v, mult(O, u, u))).all() for u, v in samples)
    lines = sorted({tuple(sorted((i, j, int(np.nonzero(O[i, j])[0][0])))) for i in range(1, 8) for j in range(1, 8) if i != j})
    pair_once = all(sum(1 for l in lines if i in l and j in l) == 1 for i in range(1, 8) for j in range(i + 1, 8))
    assoc_fail = [(i, j, k) for i in range(1, 8) for j in range(1, 8) for k in range(1, 8) if len({i, j, k}) == 3
                  and (mult(O, mult(O, unit[i], unit[j]), unit[k]) != mult(O, unit[i], mult(O, unit[j], unit[k]))).any()]
    off_line = [(i, j, k) for i in range(1, 8) for j in range(1, 8) for k in range(1, 8) if len({i, j, k}) == 3 and tuple(sorted((i, j, k))) not in lines]
    fano = [r for r in load("data/combinatorics/incidences.parquet") if r["geometry"] == "PG(2,2)"]

    def incidence_graph(pairs):
        pts = sorted({p for _, p in pairs})
        blocks = sorted({b for b, _ in pairs})
        idx = {("p", p): i for i, p in enumerate(pts)}
        idx.update({("b", b): len(pts) + i for i, b in enumerate(blocks)})
        adj = [[False] * len(idx) for _ in idx]
        for b, p in pairs:
            adj[idx["p", p]][idx["b", b]] = adj[idx["b", b]][idx["p", p]] = True
        return adj

    same_plane = extend_isomorphism(incidence_graph([(b, p) for b, l in enumerate(lines) for p in l]), incidence_graph([(r["block"], r["point"]) for r in fano]), {}) is not None
    D, kept, dropped = derivations(O.astype(float))
    info = analyse(D)
    g2 = by_shape(info["dimension"], info["rank"])
    write([{"dimension": 8, "norm_multiplicative": norm_ok, "alternative": alt_ok, "samples": len(samples), "lines": json.dumps(lines), "every_pair_on_one_line": pair_once,
            "same_as_stop5_fano_plane": same_plane, "nonassociative_ordered_triples": len(assoc_fail), "those_are_the_triples_off_a_line": sorted(assoc_fail) == sorted(off_line),
            "derivations": info["dimension"], "smallest_kept_singular_ratio": kept, "largest_dropped_singular_ratio": dropped, "closure_error": info["closure_error"],
            "rank": info["rank"], "killing_negative": info["killing_negative"], "killing_positive": info["killing_positive"], "killing_zero": info["killing_zero"],
            "stop2_algebras_of_that_dimension_and_rank": g2}], OUT / "octonions.parquet")
    write([{"i": i, "j": j, "k": int(np.nonzero(O[i, j])[0][0]), "sign": int(O[i, j][np.nonzero(O[i, j])[0][0]])} for i in range(8) for j in range(8)], OUT / "octonion_table.parquet")
    print(f"  octonions: {len(lines)} lines, {len(assoc_fail)} non-associative triples, derivations {info['dimension']} of rank {info['rank']}: {g2} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. integral octonions
    e8 = json.loads(algebras["E8"]["cartan"])
    codes = hamming_codes(lines)
    irow = []
    for c, code in enumerate(codes):
        closed = lattice_closed(O, code)
        units = units_of(code)
        cartan_ok = None
        if closed:
            _, cm = simple_roots(units, lambda u, v: sum(x * y for x, y in zip(u, v)) // 2)
            cartan_ok = iso(cm, e8) is not None
        irow.append({"lattice": c + 1, "kirmse": c == 0, "words_of_weight_4": json.dumps(sorted(sorted(w) for w in code if len(w) == 4)), "closed_under_multiplication": closed,
                     "elements_of_norm_one": len(set(units)), "root_system_is_e8": cartan_ok})
    write(irow, OUT / "integral_octonions.parquet")
    print(f"  integral octonions: {sum(r['closed_under_multiplication'] for r in irow)} of {len(irow)} lattices closed [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Jordan algebras and the Lie algebras on them
    jrow = []
    for name, c in alg.items():
        J = Hermitian3(c)
        n = J.n
        one = np.array([1, 1, 1] + [0] * (n - 3), dtype=np.int64)
        tests = [nrng.integers(-3, 4, size=(2, n)) for _ in range(100)]
        jordan = all((J.product(J.product(x, y), J.product(x, x)) == J.product(x, J.product(y, J.product(x, x)))).all() for x, y in tests)
        nonassoc = sum(1 for x, y in tests if (J.product(J.product(x, y), x + y) != J.product(x, J.product(y, x + y))).any())
        D, kept, dropped = derivations(J.table.astype(float), pairs=[(i, j) for i in range(n) for j in range(i, n)])
        d_info = analyse(D)
        s_info = analyse(list(D) + [J.left(v).astype(float) for v in J.trace_free_basis()])
        d_names, s_names = by_shape(d_info["dimension"], d_info["rank"]), by_shape(s_info["dimension"], s_info["rank"])
        jrow.append({"over": name, "dimension": n, "commutative": bool((J.table == J.table.transpose(1, 0, 2)).all()), "identity_element": bool(all((J.product(one, x) == 2 * x).all() for x, _ in tests)),
                     "jordan_identity_on_samples": jordan, "samples_where_associativity_fails": nonassoc,
                     "derivations": d_info["dimension"], "derivations_rank": d_info["rank"], "derivations_killing_negative": d_info["killing_negative"],
                     "derivations_closure_error": d_info["closure_error"], "derivations_commuting_matrices": d_info["commuting_matrices"],
                     "derivations_stop2_candidates": d_names, "derivations_candidates_with_module": with_module(d_names, n - 1),
                     "with_multiplications": s_info["dimension"], "with_multiplications_rank": s_info["rank"],
                     "with_multiplications_killing": [s_info["killing_positive"], s_info["killing_negative"], s_info["killing_zero"]],
                     "with_multiplications_closure_error": s_info["closure_error"], "with_multiplications_commuting_matrices": s_info["commuting_matrices"],
                     "with_multiplications_stop2_candidates": s_names, "with_multiplications_candidates_with_module": with_module(s_names, n),
                     "smallest_kept_singular_ratio": kept, "largest_dropped_singular_ratio": dropped})
    write(jrow, OUT / "jordan_algebras.parquet")
    print(f"  Jordan: {[(j['dimension'], j['derivations'], j['derivations_rank'], j['with_multiplications'], j['with_multiplications_rank']) for j in jrow]} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
