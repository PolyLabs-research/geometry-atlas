"""Stop 17 build: Galois groups from factor degrees modulo primes, period polynomials and cyclotomic polynomials,
subfields of finite fields, constructible polygons, solvability.

  uv run python -m atlas.stop17.build

Reads data/expected/stop-17.json (the list of polynomials), data/combinatorics, data/numbers, data/coxeter, data/topology.
Writes data/fields/*.parquet.
"""
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.fieldtheory import (closure, cosine_identity_holds, cosine_polynomial, cycle_type, cyclotomic, derived_series, discriminant, factor_degrees, is_square, monic_mod,
                               named_group, period_polynomial, squarefree_mod, subset_sums)
from atlas.numtheory import GF, divisors, euler_phi, is_prime, necklace

OUT = Path("data/fields")
FIELDS = [(2, 2), (2, 3), (2, 4), (2, 6), (2, 8), (3, 2), (3, 3), (3, 4), (3, 6), (5, 2), (5, 3), (5, 4), (7, 2), (7, 3)]


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def label(t):
    return "+".join(map(str, t))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    exp = json.loads(Path("data/expected/stop-17.json").read_text())
    primes = [q for q in range(2, exp["prime_bound"]) if is_prime(q)]
    fano = [r for r in load("data/combinatorics/incidences.parquet") if r["geometry"] == "PG(2,2)"]
    fano_lines = [[r["point"] for r in fano if r["block"] == b] for b in sorted({r["block"] for r in fano})]

    # ---- 1. Galois groups from factor degrees, and 5. solvability
    grow, trow = [], []
    for item in exp["polynomials"]:
        name, f, gname = item["polynomial"], item["coefficients_lowest_first"], item["group"]
        if f is None:
            p_, e_ = (11, 5) if "11" in name else (29, 7)
            f = period_polynomial(p_, e_)[0]
        gens = named_group(gname, fano_lines)
        G = closure(gens)
        shares = Counter(cycle_type(g) for g in G)
        used = [q for q in primes if squarefree_mod(monic_mod(f, q), q)]
        seen = Counter(factor_degrees(f, q) for q in used)
        n_used = len(used)
        disc = discriminant(f)
        dev = max(abs(seen.get(t, 0) / n_used - shares.get(t, 0) / len(G)) for t in set(seen) | set(shares))
        sums = None
        for t in seen:
            s = subset_sums(t)
            sums = s if sums is None else sums & s
        series = derived_series(gens)
        grow.append({"polynomial": name, "coefficients_lowest_first": f, "degree": len(f) - 1, "group": gname, "group_order": len(G),
                     "discriminant": str(disc), "discriminant_is_square": is_square(disc), "group_has_only_even_permutations": all(
                         sum(c - 1 for c in t) % 2 == 0 for t in shares),
                     "primes_used": n_used, "types_seen": len(seen), "types_in_group": len(shares),
                     "every_type_seen_is_in_group": set(seen) <= set(shares),
                     "types_of_share_1_percent_all_seen": all(t in seen for t, c in shares.items() if c / len(G) >= 0.01),
                     "largest_deviation": dev, "irreducible_by_factor_degrees": sums == {0, len(f) - 1},
                     "derived_series": series, "solvable": series[-1] == 1,
                     "elements_by_order": json.dumps({str(k): v for k, v in sorted(Counter(math.lcm(*t) for t in (cycle_type(g) for g in G)).items())})})
        for t in sorted(set(seen) | set(shares)):
            trow.append({"polynomial": name, "factor_degrees": label(t), "primes": seen.get(t, 0), "frequency": seen.get(t, 0) / n_used,
                         "elements_of_group": shares.get(t, 0), "share_in_group": shares.get(t, 0) / len(G)})
    write(grow, OUT / "galois_groups.parquet")
    write(trow, OUT / "factor_types.parquet")
    quat = load("data/topology/binary_icosahedral.parquet")
    by_order = Counter(q["order"] for q in quat)
    log["a5_join"] = {"stop10_orders": dict(sorted(by_order.items())),
                      "after_identifying_q_and_minus_q": {"1": (by_order[1] + by_order[2]) // 2, "2": by_order[4] // 2, "3": (by_order[3] + by_order[6]) // 2, "5": (by_order[5] + by_order[10]) // 2}}
    print(f"  Galois groups: {[(g['group'], round(g['largest_deviation'], 3)) for g in grow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. period polynomials and cyclotomic polynomials
    prow = []
    small = [q for q in primes if q < 2000]
    for p in [q for q in primes if 5 <= q <= 43]:
        for e in divisors(p - 1):
            if e < 2:
                continue
            f, H = period_polynomial(p, e)
            fails, tested = [], 0
            for l in small:
                if l == p or not squarefree_mod(monic_mod(f, l), l):
                    continue
                tested += 1
                d = next(k for k in range(1, p) if pow(l, k, p) in H)
                if factor_degrees(f, l) != tuple([d] * (e // d)):
                    fails.append(l)
            prow.append({"p": p, "degree": e, "subgroup_order": (p - 1) // e, "coefficients_lowest_first": [str(c) for c in f], "largest_coefficient": str(max(abs(c) for c in f)),
                         "primes_tested": tested, "primes_skipped": len(small) - 1 - tested, "factor_degrees_as_predicted": not fails, "failures": fails[:5]})
    write(prow, OUT / "period_polynomials.parquet")
    crow = []
    for n in range(1, 121):
        f = cyclotomic(n)
        bad = None
        if n <= 60:
            bad = 0
            for l in [q for q in primes if q < 200 and n % q]:
                d = next(k for k in range(1, n + 1) if pow(l, k, n) == 1 % n)
                bad += factor_degrees(f, l) != tuple([d] * ((len(f) - 1) // d))
        crow.append({"n": n, "degree": len(f) - 1, "euler_phi": euler_phi(n), "smallest_coefficient": min(f), "largest_coefficient": max(f),
                     "coefficients_lowest_first": f, "primes_where_factor_degrees_differ": bad})
    write(crow, OUT / "cyclotomic_polynomials.parquet")
    print(f"  period polynomials: {len(prow)}, all as predicted: {all(r['factor_degrees_as_predicted'] for r in prow)}; cyclotomic to 120 [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. subfields of finite fields
    frow, srow = [], []
    for p, n in FIELDS:
        K = GF(p, n)
        q = K.q
        frob = np.array([K.power(x, p) for x in range(q)], dtype=np.int64)
        powers = [np.arange(q)]
        for _ in range(2 * n):
            powers.append(frob[powers[-1]])
        order = next(d for d in range(1, 2 * n + 1) if (powers[d] == powers[0]).all())
        degree = np.array([next(d for d in range(1, n + 1) if powers[d][x] == x) for x in range(q)])
        for d in range(1, n + 1):
            fixed = np.nonzero(powers[d] == powers[0])[0]
            closed = bool(np.isin(K.add[np.ix_(fixed, fixed)], fixed).all() and np.isin(K.mul[np.ix_(fixed, fixed)], fixed).all())
            srow.append({"p": p, "n": n, "d": d, "fixed_by_d_th_power_of_frobenius": len(fixed), "expected": p ** math.gcd(d, n), "closed_under_plus_and_times": closed,
                         "elements_of_degree_d": int((degree == d).sum()), "d_times_irreducibles_of_degree_d": d * necklace(p, d) if n % d == 0 else 0})
        frow.append({"p": p, "n": n, "elements": q, "frobenius_order": order, "subfields": len({int((powers[d] == powers[0]).sum()) for d in range(1, n + 1)}),
                     "divisors_of_n": len(divisors(n)), "subfield_sizes": sorted({int((powers[d] == powers[0]).sum()) for d in range(1, n + 1)})})
    write(frow, OUT / "finite_fields.parquet")
    write(srow, OUT / "finite_field_subfields.parquet")
    irr = {(r["q"], r["degree"]): r for r in load("data/numbers/irreducible_polynomials.parquet")} if Path("data/numbers/irreducible_polynomials.parquet").exists() else {}
    log["stop7_irreducible_table_columns"] = list(next(iter(irr.values())).keys()) if irr else None
    print(f"  finite fields: {[(f['elements'], f['subfields']) for f in frow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. polygons
    groups = load("data/coxeter/groups.parquet")
    polygon_group = {}
    for g in groups:
        if g["kind"] == "finite" and g["rank"] == 2:
            M = json.loads(g["matrix"])
            polygon_group[M[0][1]] = g
    shape_names = {s["name"] for s in load("data/coxeter/shapes.parquet") if s["name"]}
    small_primes = [q for q in primes if q < 500]
    nrow = []
    for n in range(3, 101):
        f = cosine_polynomial(n)
        deg = len(f) - 1
        value = sum(c * (2 * math.cos(2 * math.pi / n)) ** k for k, c in enumerate(f))
        sums = None
        for l in small_primes:
            if squarefree_mod(monic_mod(f, l), l):
                s = subset_sums(factor_degrees(f, l))
                sums = s if sums is None else sums & s
        g = polygon_group.get(n)
        nrow.append({"n": n, "euler_phi": euler_phi(n), "degree": deg, "coefficients_lowest_first": f, "identity_with_cyclotomic_exact": cosine_identity_holds(n), "float_residual_at_2cos": abs(value),
                     "constructible": deg & (deg - 1) == 0, "irreducible_by_factor_degrees": sums == {0, deg},
                     "stop1_polygon": f"regular {n}-gon" in shape_names or {3: "triangle", 4: "square"}.get(n, "") in shape_names,
                     "stop1_group": g["group"] if g else None, "stop1_crystallographic": g["crystallographic"] if g else None})
    write(nrow, OUT / "polygons.parquet")
    r17 = math.sqrt(17)
    formula = -1 + r17 + math.sqrt(34 - 2 * r17) + 2 * math.sqrt(17 + 3 * r17 - math.sqrt(34 - 2 * r17) - 2 * math.sqrt(34 + 2 * r17))
    log["seventeen"] = {"formula": formula, "sixteen_cos": 16 * math.cos(2 * math.pi / 17), "difference": abs(formula - 16 * math.cos(2 * math.pi / 17))}
    print(f"  polygons: constructible {[r['n'] for r in nrow if r['constructible']]}; 17-gon difference {log['seventeen']['difference']:.1e} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
