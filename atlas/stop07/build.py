"""Stop 7 build: lattices, finite fields, partitions, primes.

  uv run python -m atlas.stop07.build

Reads data/lie, data/special, data/harmonic, data/combinatorics, and Michael's table of primes below 10^10.
Writes data/numbers/*.parquet.
"""
import glob
import json
import math
import os
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.combinat import Collineations, Field, design_check
from atlas.lie import det, norms
from atlas.numtheory import (adjugate, count_with_parts, difference_counts, euler_phi, gap_partitions, hardy_ramanujan,
                             irreducible_counts, is_fundamental, is_prime, necklace, partition_numbers, reduced_forms,
                             short_vectors, singer_difference_set)

OUT = Path("data/numbers")
PRIMES = os.environ.get("PRIMES_DATA", "data/external/primes")  # table of primes below 10^10, not in the repository (README, Running)
NORM_BOUND, DUAL_BOUND = 12, 4


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def lattices(log):
    t0 = time.time()
    algs = pq.read_table("data/lie/algebras.parquet").to_pylist()
    vol = {s["n"]: s["volume_of_unit_ball_in_dimension_n"] for s in pq.read_table("data/special/sphere_constants.parquet").to_pylist()}
    rows, shells = [], []
    for a in algs:
        name, n = a["algebra"], a["rank"]
        A = json.loads(a["cartan"])
        d = norms(A)
        G = [[A[i][j] * d[j] // 2 for j in range(n)] for i in range(n)]
        assert all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
        adj, dt = adjugate(G)
        for kind, M, scale, bound, determinant in (("root lattice", G, 1, NORM_BOUND, Fraction(dt)), ("dual", adj, dt, DUAL_BOUND, Fraction(1, dt))):
            c = short_vectors(M, scale, bound)
            mn = min(k for k in c if k > 0)
            minimal = Fraction(mn, scale)
            density = vol[n] * (math.sqrt(minimal) / 2) ** n / math.sqrt(determinant)
            rows.append({"lattice": name if kind == "root lattice" else name + "*", "from_algebra": name, "kind": kind, "dim": n,
                         "det_num": determinant.numerator, "det_den": determinant.denominator,
                         "min_norm_num": minimal.numerator, "min_norm_den": minimal.denominator, "kissing": c[mn],
                         "density": density, "centre_density": (math.sqrt(minimal) / 2) ** n / math.sqrt(determinant),
                         "norm_bound": bound, "points_within_bound": sum(c.values()),
                         "stop2_roots": a["roots"], "stop2_short_roots": a["short_roots"], "stop2_det_cartan": a["det_cartan"]})
            for k in sorted(c):
                nf = Fraction(k, scale)
                shells.append({"lattice": rows[-1]["lattice"], "norm_num": nf.numerator, "norm_den": nf.denominator, "points": c[k]})
        print(f"  {name}: root lattice and dual done [{time.time() - t0:.0f}s]", flush=True)
    write(rows, OUT / "lattices.parquet")
    write(shells, OUT / "lattice_shells.parquet")
    crow = []
    for D in range(3, 1001):
        if is_fundamental(D):
            forms = reduced_forms(D)
            crow.append({"minus_discriminant": D, "class_number": len(forms), "reduced_forms": json.dumps(forms)})
    write(crow, OUT / "class_numbers.parquet")
    log["lattices"] = {"rows": len(rows), "shell_rows": len(shells), "discriminants": len(crow), "seconds": round(time.time() - t0, 1)}


def fields(log, small_primes):
    t0 = time.time()
    grow = []
    for q in (2, 3, 4, 5, 7, 8, 9):
        F = Field(q)
        gens = 0
        for a in range(1, q):
            k, x = 1, a
            while x != 1:
                x = int(F.mul[x, a])
                k += 1
            gens += k == q - 1
        grow.append({"q": q, "kind": "stop 5 field", "generators": gens, "euler_phi_of_q_minus_1": euler_phi(q - 1)})
    for p in small_primes:
        def order(a):
            k, x = 1, a
            while x != 1:
                x = x * a % p
                k += 1
            return k
        gens = sum(1 for a in range(1, p) if order(a) == p - 1)
        grow.append({"q": int(p), "kind": "integers mod p", "generators": gens, "euler_phi_of_q_minus_1": euler_phi(int(p) - 1)})
    write(grow, OUT / "field_generators.parquet")
    irow = []
    for q, dmax in ((2, 10), (3, 6), (4, 5), (5, 4), (7, 3), (8, 3), (9, 3)):
        for d, c in enumerate(irreducible_counts(Field(q), dmax), start=1):
            irow.append({"q": q, "degree": d, "counted": c, "necklace_formula": necklace(q, d)})
    write(irow, OUT / "irreducible_polynomials.parquet")
    odd = [int(p) for p in small_primes if p > 2]
    leg = lambda a, p: 0 if a % p == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
    rrow = []
    for p in odd:
        squares = {x * x % p for x in range(1, p)}
        euler_ok = all((leg(a, p) == 1) == (a in squares) for a in range(1, p))
        rrow.append({"p": p, "q": 0, "kind": "supplements", "ok": euler_ok and leg(-1, p) == (1 if p % 4 == 1 else -1)
                     and leg(2, p) == (1 if p % 8 in (1, 7) else -1)})
        for q in odd:
            if q > p:
                rrow.append({"p": p, "q": q, "kind": "reciprocity", "ok": leg(p, q) * leg(q, p) == (-1) ** ((p - 1) * (q - 1) // 4)})
    write(rrow, OUT / "reciprocity.parquet")
    prow = []
    for p in odd:
        if p % 4 == 3:
            D = sorted({x * x % p for x in range(1, p)})
            cnt = set(difference_counts(D, p))
            prow.append({"p": p, "size": len(D), "difference_counts": sorted(cnt), "expected": (p - 3) // 4, "ok": cnt == {(p - 3) // 4}})
    write(prow, OUT / "paley_difference_sets.parquet")
    s5 = {g["geometry"]: g["symmetries"] for g in pq.read_table("data/combinatorics/geometries.parquet").to_pylist()}
    srow = []
    for q in (2, 3, 4, 5, 7, 8, 9):
        D, v = singer_difference_set(q)
        blocks = [tuple(sorted((x + t) % v for x in D)) for t in range(v)]
        par = design_check(v, blocks)
        sym, _ = Collineations(v, blocks).order()
        srow.append({"q": q, "modulus": v, "difference_set": D, "size": len(D), "every_difference_once": set(difference_counts(D, v)) == {1},
                     "shifts_form_projective_plane": par["is_2_design"] and par["lambda"] == 1 and par["blocks_meet_in"] == [1],
                     "symmetries": sym, "stop5_symmetries": s5[f"PG(2,{q})"]})
        print(f"  Singer q={q}: {D} mod {v}", flush=True)
    write(srow, OUT / "singer_difference_sets.parquet")
    log["fields"] = {"generator_rows": len(grow), "reciprocity_rows": len(rrow), "seconds": round(time.time() - t0, 1)}


def partitions(log):
    t0 = time.time()
    p = partition_numbers(1000)
    write([{"n": n, "partitions": str(p[n]), "hardy_ramanujan_ratio": (p[n] / hardy_ramanujan(n)) if n else None,
            "ramanujan_progression": (5 if n % 5 == 4 else 0) or (7 if n % 7 == 5 else 0) or (11 if n % 11 == 6 else 0),
            "divisible_as_ramanujan_says": all(p[n] % m == 0 for m, r in ((5, 4), (7, 5), (11, 6)) if n % m == r)}
           for n in range(1001)], OUT / "partitions.parquet")
    N = 100
    odd, dist = count_with_parts(N, lambda k: k % 2 == 1), count_with_parts(N, lambda k: True, distinct=True)
    rr1a, rr1b = gap_partitions(N, 1), count_with_parts(N, lambda k: k % 5 in (1, 4))
    rr2a, rr2b = gap_partitions(N, 2), count_with_parts(N, lambda k: k % 5 in (2, 3))
    write([{"n": n, "odd_parts": odd[n], "distinct_parts": dist[n], "gaps_of_2": rr1a[n], "parts_1_4_mod_5": rr1b[n],
            "gaps_of_2_no_ones": rr2a[n], "parts_2_3_mod_5": rr2b[n]} for n in range(N + 1)], OUT / "partition_identities.parquet")
    classes = {g["group"]: g["classes"] for g in pq.read_table("data/harmonic/finite_groups.parquet").to_pylist()}
    gb = {(g["n"], g["k"]): g["coefficients"] for g in pq.read_table("data/special/gaussian_binomials.parquet").to_pylist()}
    write([{"n": n, "partitions": p[n], "stop3_classes_of_symmetric_group": classes.get(f"A{n - 1}"),
            "stop6_gaussian_coefficient": gb[(2 * n, n)][n] if 2 * n <= 12 else None} for n in range(1, 10)], OUT / "partition_joins.parquet")
    log["partitions"] = {"seconds": round(time.time() - t0, 1)}


def primes(log):
    t0 = time.time()
    files = sorted(glob.glob(PRIMES + "/primes-*.parquet"))
    assert len(files) == 10, f"need the 10 files primes-*.parquet in {PRIMES}: set PRIMES_DATA (README, Running)"
    first = pq.read_table(files[0], columns=["p"]).column("p").to_numpy()
    small = first[: np.searchsorted(first, 1_000_000)]
    LIMIT = 1_000_000
    r = np.arange(0, 1001, dtype=np.int64)
    s = np.arange(-1200, 1201, dtype=np.int64)
    def values(fn, xs, ys):
        v = fn(xs[:, None], ys[None, :]).ravel()
        mark = np.zeros(LIMIT, dtype=bool)
        mark[v[(v > 0) & (v < LIMIT)]] = True
        return mark
    forms = {"x^2+y^2": (values(lambda x, y: x * x + y * y, r, r), lambda p: p == 2 or p % 4 == 1),
             "x^2+2y^2": (values(lambda x, y: x * x + 2 * y * y, r, r), lambda p: p == 2 or p % 8 in (1, 3)),
             "x^2+3y^2": (values(lambda x, y: x * x + 3 * y * y, r, r), lambda p: p == 3 or p % 3 == 1),
             "x^2+xy+y^2": (values(lambda x, y: x * x + x * y + y * y, s, r), lambda p: p == 3 or p % 3 == 1),
             "x^2+5y^2": (values(lambda x, y: x * x + 5 * y * y, r, r), lambda p: p == 5 or p % 20 in (1, 9)),
             "2x^2+2xy+3y^2": (values(lambda x, y: 2 * x * x + 2 * x * y + 3 * y * y, s, r), lambda p: p == 2 or p % 20 in (3, 7))}
    frow = []
    for name, (mark, rule) in forms.items():
        got = mark[small]
        want = np.array([rule(int(p)) for p in small])
        frow.append({"form": name, "primes_tested": int(len(small)), "represented": int(got.sum()), "predicted": int(want.sum()),
                     "disagreements": int((got != want).sum())})
    write(frow, OUT / "prime_forms.parquet")
    # ---- the race between residue classes, at each power of ten
    marks = [10 ** k for k in range(1, 11)]
    cum = np.zeros(120, dtype=np.int64)
    rrow = []
    def snapshot(x, counts):
        m4 = [int(sum(counts[c] for c in range(120) if c % 4 == a)) for a in (1, 3)]
        m3 = [int(sum(counts[c] for c in range(120) if c % 3 == a)) for a in (1, 2)]
        rrow.append({"x": x, "primes_below_x": int(counts.sum()), "class_1_mod_4": m4[0], "class_3_mod_4": m4[1],
                     "class_1_mod_3": m3[0], "class_2_mod_3": m3[1],
                     "mod_5": [int(sum(counts[c] for c in range(120) if c % 5 == a)) for a in range(5)],
                     "mod_8": [int(sum(counts[c] for c in range(120) if c % 8 == a)) for a in range(8)]})
    for i, f in enumerate(files):
        p = first if i == 0 else pq.read_table(f, columns=["p"]).column("p").to_numpy()
        if i == 0:
            for x in marks[:8]:
                snapshot(x, np.bincount(p[: np.searchsorted(p, x)] % 120, minlength=120))
        cum += np.bincount(p % 120, minlength=120)
        if i == 0:
            snapshot(10 ** 9, cum.copy())
        print(f"  primes file {i} read [{time.time() - t0:.0f}s]", flush=True)
    snapshot(10 ** 10, cum.copy())
    write(rrow, OUT / "prime_races.parquet")
    log["primes"] = {"primes_below_1e6": int(len(small)), "total": int(cum.sum()), "seconds": round(time.time() - t0, 1)}
    return [int(x) for x in first[: np.searchsorted(first, 200)]]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    log, t0 = {}, time.time()
    small_primes = primes(log)
    lattices(log)
    fields(log, small_primes)
    partitions(log)
    log["total_seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log))


if __name__ == "__main__":
    main()
