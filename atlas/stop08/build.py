"""Stop 8 build: whole-number matrices, spectra and Clifford algebras, on matrices from earlier stops.

  uv run python -m atlas.stop08.build

Reads data/coxeter, data/lie, data/harmonic, data/combinatorics. Writes data/linear/*.parquet.
"""
import itertools
import json
import math
import random
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas import coxeter
from atlas.lie import det, norms

OUT = Path("data/linear")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def smith(M):
    """Diagonal of the Smith normal form of a whole-number matrix (each entry divides the next)."""
    A = [list(map(int, r)) for r in M]
    m, n = len(A), len(A[0])
    diag = []
    for t in range(min(m, n)):
        while True:
            piv = min(((abs(A[i][j]), i, j) for i in range(t, m) for j in range(t, n) if A[i][j]), default=None)
            if piv is None:
                return diag
            _, i, j = piv
            A[t], A[i] = A[i], A[t]
            for row in A:
                row[t], row[j] = row[j], row[t]
            clean = True
            for i in range(t + 1, m):
                q = A[i][t] // A[t][t]
                if q:
                    A[i] = [x - q * y for x, y in zip(A[i], A[t])]
                clean &= A[i][t] == 0
            for j in range(t + 1, n):
                q = A[t][j] // A[t][t]
                if q:
                    for row in A:
                        row[j] -= q * row[t]
                clean &= A[t][j] == 0
            if not clean:
                continue
            bad = next((i for i in range(t + 1, m) for j in range(t + 1, n) if A[i][j] % A[t][t]), None)
            if bad is None:
                break
            A[t] = [x + y for x, y in zip(A[t], A[bad])]
        diag.append(abs(A[t][t]))
    return diag


def rank_mod_p(M, p):
    A = np.array(M, dtype=np.int64) % p
    rank, rows, cols = 0, A.shape[0], A.shape[1]
    for c in range(cols):
        piv = next((r for r in range(rank, rows) if A[r, c]), None)
        if piv is None:
            continue
        A[[rank, piv]] = A[[piv, rank]]
        A[rank] = (A[rank] * pow(int(A[rank, c]), -1, p)) % p
        for r in range(rows):
            if r != rank and A[r, c]:
                A[r] = (A[r] - A[r, c] * A[rank]) % p
        rank += 1
    return rank


# ---- Clifford algebras: monomials e_I for subsets I of {1..n}, as bit masks; every e_i squares to eps
def square_sign(mask, eps):
    m = bin(mask).count("1")
    return (-1) ** (m * (m - 1) // 2) * eps ** m


def commute(a, b):
    return (bin(a).count("1") * bin(b).count("1") - bin(a & b).count("1")) % 2 == 0


def greedy_family(n, eps, order):
    """A maximal family of independent, pairwise commuting monomials that square to +1; returns its size."""
    chosen, span = [], {0}
    for g in order:
        if g and g not in span and square_sign(g, eps) == 1 and all(commute(g, h) for h in chosen):
            chosen.append(g)
            span |= {s ^ g for s in span}
    return len(chosen)


def exhaustive_max(n, eps):
    """Largest such family, by trying every family (small n only)."""
    good = [g for g in range(1, 2 ** n) if square_sign(g, eps) == 1]
    best = 0
    def rec(start, chosen, span):
        nonlocal best
        best = max(best, len(chosen))
        for idx in range(start, len(good)):
            g = good[idx]
            if g not in span and all(commute(g, h) for h in chosen):
                rec(idx + 1, chosen + [g], span | {s ^ g for s in span})
    rec(0, [], {0})
    return best


def radon_hurwitz(N):
    c = 0
    while N % 2 == 0:
        N //= 2
        c += 1
    return 8 * (c // 4) + 2 ** (c % 4)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    algs = pq.read_table("data/lie/algebras.parquet").to_pylist()
    s1 = pq.read_table("data/coxeter/groups.parquet").to_pylist()
    s1fin = {g["group"]: g for g in s1 if g["kind"] == "finite"}
    # ---- Smith normal forms and Cartan spectra
    srow, erow = [], []
    for a in algs:
        name, n = a["algebra"], a["rank"]
        A = json.loads(a["cartan"])
        d = norms(A)
        G = [[A[i][j] * d[j] // 2 for j in range(n)] for i in range(n)]
        for what, M in (("Cartan matrix", A), ("Gram matrix of the root lattice", G)):
            sn = smith(M)
            srow.append({"algebra": name, "matrix": what, "smith_diagonal": sn, "invariant_factors": [x for x in sn if x > 1],
                         "determinant": det(M), "product_of_diagonal": math.prod(sn), "stop2_centre": a["centre"]})
        g1 = s1fin[a["coxeter_group"]]
        h = g1["coxeter_number"]
        ev = sorted(np.linalg.eigvals(np.array(A, dtype=float)).real.tolist())
        want = sorted(2 - 2 * math.cos(math.pi * m / h) for m in g1["exponents"])
        erow.append({"algebra": name, "eigenvalues": ev, "from_exponents": want, "max_difference": float(max(abs(x - y) for x, y in zip(ev, want))),
                     "largest_imaginary_part": float(np.abs(np.linalg.eigvals(np.array(A, dtype=float)).imag).max())})
    write(srow, OUT / "smith_normal_forms.parquet")
    write(erow, OUT / "cartan_spectra.parquet")
    # ---- incidence matrices of the planes
    inc = pq.read_table("data/combinatorics/incidences.parquet").to_pylist()
    geo = {g["geometry"]: g for g in pq.read_table("data/combinatorics/geometries.parquet").to_pylist()}
    prow = []
    for q in (2, 3, 4, 5, 7, 8, 9):
        name = f"PG(2,{q})"
        v = geo[name]["v"]
        N = np.zeros((v, v), dtype=np.int64)
        for r in inc:
            if r["geometry"] == name:
                N[r["point"], r["block"]] = 1
        p = next(x for x in range(2, q + 1) if q % x == 0)
        e = round(math.log(q, p))
        prow.append({"plane": name, "q": q, "p": p, "points": v, "rank_over_rationals": int(np.linalg.matrix_rank(N.astype(float))),
                     "det_N_Nt": str(det((N @ N.T).tolist())), "det_formula": str((q + 1) ** 2 * q ** (v - 1)),
                     "rank_mod_p": rank_mod_p(N, p), "hamada_formula": math.comb(p + 1, 2) ** e + 1})
    write(prow, OUT / "plane_matrices.parquet")
    # ---- character tables as matrices
    groups = pq.read_table("data/harmonic/finite_groups.parquet").to_pylist()
    chars = pq.read_table("data/harmonic/finite_characters.parquet").to_pylist()
    classes = pq.read_table("data/harmonic/finite_classes.parquet").to_pylist()
    crow = []
    for g in groups:
        if g["values"] != "whole numbers":
            continue
        r = g["classes"]
        X = [[0] * r for _ in range(r)]
        for c in chars:
            if c["group"] == g["group"]:
                X[c["irrep"]][c["class"]] = c["a"]
        sizes = {c["class"]: c["size"] for c in classes if c["group"] == g["group"]}
        dx = det(X)
        crow.append({"group": g["group"], "classes": r, "det_squared": str(dx * dx),
                     "product_of_centraliser_orders": str(math.prod(g["order"] // sizes[k] for k in range(r)))})
    write(crow, OUT / "character_determinants.parquet")
    # ---- signatures of stop 1's Gram matrices
    grow = []
    for g in s1:
        M = np.array(json.loads(g["matrix"]))
        ev = np.linalg.eigvalsh(coxeter.gram(M))
        simply = bool(((M == 1) | (M == 2) | (M == 3)).all())
        grow.append({"group": g["group"], "kind": g["kind"], "rank": g["rank"], "positive": int((ev > 1e-9).sum()),
                     "zero": int((np.abs(ev) <= 1e-9).sum()), "negative": int((ev < -1e-9).sum()), "all_labels_3": simply,
                     "adjacency_largest_eigenvalue": float(np.linalg.eigvalsh((M == 3).astype(float)).max()) if simply else None})
    write(grow, OUT / "signatures.parquet")
    # ---- Clifford algebras
    rng = random.Random(8)
    krow = []
    for eps, label in ((-1, "negative"), (1, "positive")):
        for n in range(0, 11):
            masks = list(range(1, 2 ** n))
            sizes = {greedy_family(n, eps, masks)}
            for _ in range(60):
                rng.shuffle(masks)
                sizes.add(greedy_family(n, eps, masks))
            k = max(sizes)
            krow.append({"squares": label, "n": n, "family_size": k, "sizes_seen_in_61_greedy_runs": sorted(sizes),
                         "exhaustive_family_size": exhaustive_max(n, eps) if n <= 6 else None,
                         "smallest_real_module": 2 ** (n - k), "algebra_dimension": 2 ** n, "complex_spinor_dimension": 2 ** (n // 2)})
    write(krow, OUT / "clifford.parquet")
    dneg = {k["n"]: k["smallest_real_module"] for k in krow if k["squares"] == "negative"}
    write([{"N": N, "sphere_dimension": N - 1, "largest_k_with_module_dividing_N": max(k for k in dneg if N % dneg[k] == 0),
            "radon_hurwitz_minus_1": radon_hurwitz(N) - 1} for N in range(1, 33)], OUT / "vector_fields_on_spheres.parquet")
    reps = {(r["algebra"], r["node"]): r["dimension"] for r in pq.read_table("data/lie/fundamental_reps.parquet").to_pylist()}
    jrow = []
    for n in range(5, 18):
        m = n // 2
        if n % 2:
            alg, dims = f"B{m}", [reps[(f"B{m}", m)]]
        elif n == 6:
            alg, dims = "A3", [reps[("A3", 1)], reps[("A3", 3)]]
        else:
            alg, dims = f"D{m}", [reps[(f"D{m}", m - 1)], reps[(f"D{m}", m)]]
        jrow.append({"n": n, "algebra": alg, "stop2_spin_dimensions": dims, "sum": sum(dims), "complex_spinor_dimension": 2 ** (n // 2)})
    write(jrow, OUT / "spin_join.parquet")
    log = {"smith": len(srow), "planes": len(prow), "character_tables": len(crow), "signatures": len(grow), "clifford": len(krow)}
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log))


if __name__ == "__main__":
    main()
