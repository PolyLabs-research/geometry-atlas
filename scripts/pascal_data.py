"""A prime looks at the cube: exact binomials, the powers of primes dividing them, and the cube's rotation of order p.

Checks P1-P9 of docs/pascal/predictions.md. Whole-number arithmetic throughout (Python integers); the orbit check
enumerates every corner of the n-cube. Writes data/pascal/. Single process, about a minute.
Run: uv run python scripts/pascal_data.py
"""

from __future__ import annotations

import json
import time
from math import comb
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/pascal"
N = 600
PRIMES = [2, 3, 5, 7, 11, 13]
ORBIT_PRIMES = [2, 3, 5, 7]
ORBIT_MAX_N = 20


def digits(n: int, p: int) -> list[int]:
    out = []
    while n:
        out.append(n % p)
        n //= p
    return out or [0]


def carries(a: int, b: int, p: int) -> int:
    c = count = 0
    while a or b or c:
        s = a % p + b % p + c
        c = 1 if s >= p else 0
        count += c
        a //= p
        b //= p
    return count


def lucas(n: int, k: int, p: int) -> int:
    out = 1
    while n or k:
        out = out * comb(n % p, k % p) % p
        n //= p
        k //= p
    return out


def judge(name: str, statement: str, cases: int, bad: list, extra: dict | None = None) -> dict:
    return {"check": name, "statement": statement, "cases_checked": cases, "held": cases > 0 and not bad,
            "failures": bad[:20], "failure_count": len(bad), **(extra or {})}


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    # Pascal's rule, whole numbers
    rows = [[1]]
    for n in range(1, N + 1):
        prev = rows[-1]
        rows.append([1] + [prev[i - 1] + prev[i] for i in range(1, n)] + [1])
    assert rows[10][5] == 252 and rows[N][300] == comb(N, 300)
    entries = sum(len(r) for r in rows)

    # powers of each prime, by repeated division
    val = {}
    for p in PRIMES:
        v = []
        for r in rows:
            vr = []
            for c in r:
                e = 0
                while c % p == 0:
                    c //= p
                    e += 1
                vr.append(e)
            v.append(vr)
        val[p] = v
    print(f"binomials and powers: {entries} entries x {len(PRIMES)} primes [{time.time() - t0:.0f}s]")

    checks = []
    b1, b2, b3, b4, b5, b7, b9 = [], [], [], [], [], [], []
    c1 = c3 = c4 = c5 = c7 = 0
    row_table = {k: [] for k in ("p", "n", "not_divisible", "product_of_digits_plus_1", "largest_power")}
    extremes = {}
    for p in PRIMES:
        v = val[p]
        cum = 0
        pw = [p ** m for m in range(0, 12) if p ** m <= N + 1]
        full_rows, empty_rows = [], []
        for n in range(N + 1):
            r, vr = rows[n], v[n]
            for k in range(n + 1):
                c1 += 1
                if r[k] % p != lucas(n, k, p):
                    b1.append([p, n, k])
                if vr[k] != carries(k, n - k, p):
                    b2.append([p, n, k, vr[k], carries(k, n - k, p)])
            nd = sum(1 for e in vr if e == 0)
            prod = 1
            for d in digits(n, p):
                prod *= d + 1
            c3 += 1
            if nd != prod:
                b3.append([p, n, nd, prod])
            for k, x in (("p", p), ("n", n), ("not_divisible", nd), ("product_of_digits_plus_1", prod), ("largest_power", max(vr))):
                row_table[k].append(x)
            if n >= 1:
                c4 += 1
                inner_all = all(e > 0 for e in vr[1:-1])
                is_power = n in pw
                none_div = nd == n + 1
                m1 = n + 1
                while m1 % p == 0:
                    m1 //= p
                shape_ok = 1 <= m1 <= p            # n + 1 = a p^m with 1 <= a <= p
                if inner_all != is_power or none_div != shape_ok:
                    b4.append([p, n, inner_all, is_power, none_div, shape_ok])
                if inner_all and n > 1:
                    full_rows.append(n)
                if none_div:
                    empty_rows.append(n)
            cum += nd
            if (n + 1) in pw and n + 1 > 1:
                m = pw.index(n + 1)
                c5 += 1
                if cum != (p * (p + 1) // 2) ** m:
                    b5.append([p, n + 1, cum, (p * (p + 1) // 2) ** m])
        extremes[p] = {"rows_with_every_inner_entry_divisible": full_rows, "rows_with_no_entry_divisible": empty_rows}
        # P7
        c7 += 1
        if any(e > 0 for n in range(p) for e in v[n]) or any(e != 1 for e in v[p][1:-1]):
            b7.append(p)
        # P9
        e_max = max(max(vr) for vr in v)
        first = next(n for n in range(N + 1) if max(v[n]) == e_max)
        want = 0
        while p ** (want + 1) <= N:
            want += 1
        if e_max != want or first != p ** want:
            b9.append([p, e_max, first, want])
        extremes[p].update({"largest_power": e_max, "first_row_with_it": first})
    checks.append(judge("P1", "Lucas: C(n,k) mod p = product of C(n_i,k_i) mod p", c1, b1))
    checks.append(judge("P2", "Kummer: power of p in C(n,k) = carries adding k and n-k in base p", c1, b2))
    checks.append(judge("P3", "entries of row n not divisible by p = product of (digit + 1)", c3, b3))
    checks.append(judge("P4", "every inner entry divisible iff n is a power of p; none divisible iff n = a p^m - 1", c4, b4))
    checks.append(judge("P5", "rows below p^m hold (p(p+1)/2)^m entries not divisible by p", c5, b5))
    print(f"P1-P5, P7, P9 done [{time.time() - t0:.0f}s]")

    # P6: the cube's own rotation of order p, every corner
    b6, c6, corners_total = [], 0, 0
    orb = {k: [] for k in ("p", "n", "k", "layer_size", "fixed_corners", "fixed_expected", "orbits_of_p")}
    for p in ORBIT_PRIMES:
        for n in range(p, ORBIT_MAX_N + 1):
            q, r = divmod(n, p)
            x = np.arange(1 << n, dtype=np.uint32)
            mask = np.uint32((1 << p) - 1)

            def rot(a):
                out = a & ~np.uint32((1 << (p * q)) - 1)       # the r loose coordinates stay
                for b in range(q):
                    blk = (a >> np.uint32(b * p)) & mask
                    blk = ((blk << np.uint32(1)) | (blk >> np.uint32(p - 1))) & mask
                    out = out | (blk << np.uint32(b * p))
                return out

            pc = np.bitwise_count(x)
            y = rot(x)
            keeps_layer = bool(np.all(np.bitwise_count(y) == pc))
            fixed = y == x
            z, moved_back_early = y, False
            for j in range(2, p + 1):
                z = rot(z)
                if j < p and np.any((z == x) & ~fixed):
                    moved_back_early = True
            returns = bool(np.all(z == x))
            layer = np.bincount(pc, minlength=n + 1)
            fx = np.bincount(pc[fixed], minlength=n + 1)
            corners_total += len(x)
            for k in range(n + 1):
                exp = comb(q, k // p) * comb(r, k % p)
                c6 += 1
                ok = (keeps_layer and returns and not moved_back_early and int(layer[k]) == comb(n, k)
                      and int(fx[k]) == exp and (comb(n, k) - exp) % p == 0)
                if not ok:
                    b6.append([p, n, k, int(fx[k]), exp])
                for kk, vv in (("p", p), ("n", n), ("k", k), ("layer_size", int(layer[k])), ("fixed_corners", int(fx[k])),
                               ("fixed_expected", exp), ("orbits_of_p", (int(layer[k]) - int(fx[k])) // p)):
                    orb[kk].append(vv)
    checks.append(judge("P6", "block rotation of order p: layers kept, orbits of exactly p or fixed, fixed count = C(q,k div p) C(r,k mod p)",
                        c6, b6, {"corners_enumerated": corners_total}))
    checks.append(judge("P7", "no entry of rows below p divisible by p; inner entries of row p divisible exactly once", c7, b7))
    print(f"P6 done: {corners_total} corners [{time.time() - t0:.0f}s]")

    # P10 (amendment 1): the tower of rotations, every corner
    b10, c10 = [], 0
    tower = {k: [] for k in ("p", "n", "k", "layer_size", "never_moved", "product_of_digit_binomials", "levels")}
    for p in ORBIT_PRIMES:
        for n in range(p, ORBIT_MAX_N + 1):
            x = np.arange(1 << n, dtype=np.uint32)
            pc = np.bitwise_count(x)
            still = np.ones(len(x), bool)
            ok_all, levels, size = True, 0, p
            while size <= n:
                levels += 1
                chunks, shift = n // size, size // p
                cmask = np.uint32((1 << size) - 1)

                def rot(a, size=size, chunks=chunks, shift=shift, cmask=cmask):
                    out = a & ~np.uint32((1 << (size * chunks)) - 1)
                    for c in range(chunks):
                        blk = (a >> np.uint32(c * size)) & cmask
                        blk = ((blk << np.uint32(shift)) | (blk >> np.uint32(size - shift))) & cmask
                        out = out | (blk << np.uint32(c * size))
                    return out

                y = rot(x)
                moved = still & (y != x)
                # (a) stays among the corners earlier levels left in place, and in its layer
                ok_all &= bool(np.all(still[y[still]])) and bool(np.all(np.bitwise_count(y[still]) == pc[still]))
                # (b) orbit of exactly p
                z = y
                for j in range(2, p + 1):
                    z = rot(z)
                    if j < p and np.any((z == x) & moved):
                        ok_all = False
                ok_all &= bool(np.all(z[still] == x[still]))
                still = still & (y == x)
                size *= p
            left = np.bincount(pc[still], minlength=n + 1)
            for k in range(n + 1):
                prod, nn, kk = 1, n, k
                while nn or kk:
                    prod *= comb(nn % p, kk % p)
                    nn //= p
                    kk //= p
                c10 += 1
                good = ok_all and int(left[k]) == prod and (comb(n, k) % p == 0) == (int(left[k]) == 0)
                if not good:
                    b10.append([p, n, k, int(left[k]), prod])
                for key, v in (("p", p), ("n", n), ("k", k), ("layer_size", comb(n, k)), ("never_moved", int(left[k])),
                               ("product_of_digit_binomials", prod), ("levels", levels)):
                    tower[key].append(v)
    checks.append(judge("P10", "tower of rotations: each level moves corners in orbits of exactly p; never-moved corners in layer k = "
                        "product of C(n_i,k_i); p divides C(n,k) iff none is left (amendment 1)", c10, b10))
    pq.write_table(pa.table(tower), OUT / "cube_tower.parquet", compression="zstd")
    print(f"P10 done [{time.time() - t0:.0f}s]")

    # P8: central entries with no squared prime factor
    sieve = [q for q in range(2, N + 1) if all(q % d for d in range(2, int(q ** 0.5) + 1))]
    squarefree = []
    witnesses = {}
    for n in range(1, N // 2 + 1):
        c = rows[2 * n][n]
        w = next((q for q in sieve if q <= 2 * n and c % (q * q) == 0), None)
        if w is None:
            squarefree.append(n)
        else:
            witnesses[n] = w
    checks.append(judge("P8", "C(2n,n) square-free only for n = 1, 2, 4 (1 <= n <= 300)", N // 2,
                        [] if squarefree == [1, 2, 4] else [squarefree], {"square_free_n": squarefree,
                        "smallest_squared_prime_counts": {str(q): sum(1 for v in witnesses.values() if v == q) for q in sorted(set(witnesses.values()))}}))
    checks.append(judge("P9", "largest power of p in rows 0..600 is floor(log_p 600), first in row p^e", len(PRIMES), b9))
    checks.sort(key=lambda c: int(c["check"][1:]))

    # stored tables
    tri = {"n": [], "k": []} | {f"power_of_{p}": [] for p in PRIMES}
    for n in range(N + 1):
        for k in range(n + 1):
            tri["n"].append(n)
            tri["k"].append(k)
            for p in PRIMES:
                tri[f"power_of_{p}"].append(val[p][n][k])
    pq.write_table(pa.table({k: pa.array(v, pa.int16()) for k, v in tri.items()}), OUT / "powers.parquet", compression="zstd")
    pq.write_table(pa.table(row_table), OUT / "row_counts.parquet", compression="zstd")
    pq.write_table(pa.table(orb), OUT / "cube_orbits.parquet", compression="zstd")
    # numbers the page recomputes in the browser and compares
    presets = {}
    for p in PRIMES:
        for rows_shown in (64, 128, 256, 512):
            v = val[p][:rows_shown]
            presets[f"{p}:{rows_shown}"] = {"not_divisible": sum(1 for vr in v for e in vr if e == 0), "sum_of_powers": sum(sum(vr) for vr in v)}
    summary = {"rows": N, "primes": PRIMES, "entries": entries, "extremes": {str(p): e for p, e in extremes.items()},
               "presets": presets, "corners_enumerated": corners_total, "orbit_primes": ORBIT_PRIMES, "orbit_max_n": ORBIT_MAX_N,
               "square_free_central": squarefree}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    (OUT / "checks.json").write_text(json.dumps(checks, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], "cases", c["failures"][:3] if c["failures"] else "")
    print(f"total [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
