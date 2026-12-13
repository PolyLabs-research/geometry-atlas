"""A prime looks at the permutohedron: checks M1-M7 of docs/pascal/orderings-predictions.md.

Mahonian numbers M(n, i) exactly for n <= 40 (product of q-integers, Python integers); every ordering for n <= 9;
stop 50's layers and automorphism counts; cyclotomic polynomials. Writes data/pascal/orderings_*. Single process.
Run: uv run python scripts/orderings_data.py
"""

from __future__ import annotations

import itertools
import json
import time
from collections import Counter
from math import comb, factorial, gcd
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/pascal"
NMAX = 40
ENUM = 9


def primes_upto(m: int) -> list[int]:
    return [q for q in range(2, m + 1) if all(q % d for d in range(2, int(q ** 0.5) + 1))]


def pmul(a: list[int], b: list[int], mod: int | None = None) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return [v % mod for v in out] if mod else out


def pdiv(a: list[int], b: list[int]) -> list[int]:
    """Exact division by a monic polynomial (coefficients lowest degree first)."""
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        c = a[i + len(b) - 1]
        q[i] = c
        for j, y in enumerate(b):
            a[i + j] -= c * y
    assert all(v == 0 for v in a[:len(b) - 1]), "not exact"
    return q


def phi(m: int) -> int:
    return sum(1 for t in range(1, m + 1) if gcd(t, m) == 1)


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    fails = {f"M{i}": [] for i in range(1, 8)}
    cases = Counter()
    # Mahonian rows: the box 1 x 2 x ... x n, layers by coordinate sum
    M = {0: [1]}
    for n in range(1, NMAX + 1):
        M[n] = pmul(M[n - 1], [1] * n)
        assert len(M[n]) == comb(n, 2) + 1 and sum(M[n]) == factorial(n)
    P = {n: [comb(n, k) for k in range(n + 1)] for n in range(NMAX + 1)}

    # M1 and M3: every ordering for n <= 9
    stop50 = {r["objects"]: r["layers"] for r in pq.read_table(ROOT / "data/compsci/permutohedron_layers.parquet").to_pylist()}
    parity_rows = {k: [] for k in ("n", "i", "layer_size", "fixed_by_w0_conjugation")}
    for n in range(1, ENUM + 1):
        perms = np.array(list(itertools.permutations(range(n))), dtype=np.int8) if n > 1 else np.zeros((1, 1), np.int8)
        inv = np.zeros(len(perms), np.int64)
        for a in range(n):
            for b in range(a + 1, n):
                inv += perms[:, a] > perms[:, b]
        cnt = np.bincount(inv, minlength=comb(n, 2) + 1).tolist()
        cases["M1"] += 1
        if cnt != M[n]:
            fails["M1"].append(["enumeration", n])
        if n in stop50:
            cases["M1"] += 1
            if stop50[n] != M[n]:
                fails["M1"].append(["stop 50", n, stop50[n]])
        # w0 w w0: position i -> n-1-i and value v -> n-1-v
        conj = (n - 1 - perms[:, ::-1]).astype(np.int8)
        inv_c = np.zeros(len(perms), np.int64)
        for a in range(n):
            for b in range(a + 1, n):
                inv_c += conj[:, a] > conj[:, b]
        cases["M2"] += 1
        if not np.array_equal(inv, inv_c):
            fails["M2"].append(["w0 w w0 changes inversions", n])
        fixed = np.all(conj == perms, axis=1)
        fx = np.bincount(inv[fixed], minlength=comb(n, 2) + 1).tolist()
        for i in range(comb(n, 2) + 1):
            cases["M3"] += 1
            if (M[n][i] - fx[i]) % 2:
                fails["M3"].append([n, i, M[n][i], fx[i]])
            for key, v in (("n", n), ("i", i), ("layer_size", M[n][i]), ("fixed_by_w0_conjugation", fx[i])):
                parity_rows[key].append(v)
    print(f"M1, M3 [{time.time() - t0:.0f}s]")

    # M2: stop 50's automorphism counts
    aut = {r["shape"]: (r["corners"], r["automorphisms"]) for f in ("automorphisms", "automorphisms_4d_sweep")
           for r in pq.read_table(ROOT / f"data/compsci/{f}.parquet").to_pylist() if r["shape"] in ("3d-0009", "4d-0019")}
    for sid, (corners, autos) in aut.items():
        cases["M2"] += 1
        if autos != 2 * corners:
            fails["M2"].append([sid, corners, autos])

    # M4: first row with a layer divisible by p, permutohedron against cube
    ps = primes_upto(97)
    first_perm = {p: next((n for n in range(1, NMAX + 1) if any(v % p == 0 for v in M[n])), None) for p in ps}
    first_cube = {p: next((n for n in range(1, NMAX + 1) if any(v % p == 0 for v in P[n])), None) for p in ps}
    want = {2: 3, 3: 4, 5: 4, 7: 6, 11: 5, 13: 7}
    for p, n in want.items():
        cases["M4"] += 1
        if first_perm[p] != n:
            fails["M4"].append([p, first_perm[p], n])
    cases["M4"] += 1
    if not (M[7][5] == 169 and M[7][5] % 169 == 0):
        fails["M4"].append(["M(7,5)", M[7][5]])

    # M5: rows whose inner entries are all multiples of p
    full = [(p, n) for p in ps for n in range(3, NMAX + 1) if all(v % p == 0 for v in M[n][1:-1])]
    cases["M5"] += len(ps) * (NMAX - 2)
    if full != [(2, 3)]:
        fails["M5"].append(full)

    # M6: cyclotomic factorisation, over the whole numbers and mod p
    Phi = {1: [-1, 1]}
    for d in range(2, NMAX + 1):
        num = [-1] + [0] * (d - 1) + [1]
        for e in range(1, d):
            if d % e == 0:
                num = pdiv(num, Phi[e])
        Phi[d] = num
    for n in range(1, NMAX + 1):
        prod = [1]
        for d in range(2, n + 1):
            for _ in range(n // d):
                prod = pmul(prod, Phi[d])
        cases["M6"] += 1
        if prod != M[n]:
            fails["M6"].append(["integers", n])
    for p in [2, 3, 5, 7, 11, 13]:
        for n in range(1, NMAX + 1):
            prod = [1]
            for m in range(1, n + 1):
                if m % p == 0:
                    continue
                E, a = 0, 0
                while m * p ** a <= n:
                    if m * p ** a >= 2:
                        E += phi(p ** a) * (n // (m * p ** a))
                    a += 1
                for _ in range(E):
                    prod = pmul(prod, Phi[m], p)
            cases["M6"] += 1
            if [v % p for v in prod] != [v % p for v in M[n]]:
                fails["M6"].append(["mod p", p, n])
    print(f"M6 [{time.time() - t0:.0f}s]")

    # M7: shares for larger primes, rows 10 to 40
    entries = [v for n in range(10, NMAX + 1) for v in M[n]]
    cube_entries = [v for n in range(10, NMAX + 1) for v in P[n]]
    shares = {}
    for p in ps:
        s_perm = sum(1 for v in entries if v % p == 0) / len(entries)
        s_cube = sum(1 for v in cube_entries if v % p == 0) / len(cube_entries)
        shares[p] = {"permutohedron": s_perm, "cube": s_cube, "one_over_p": 1 / p}
        if 17 <= p <= 97:
            cases["M7"] += 1
            if not (1 / (1.5 * p) <= s_perm <= 1.5 / p) or (p > NMAX and s_cube != 0):
                fails["M7"].append([p, round(s_perm * p, 3), s_cube])

    # Amendment 1: Euler's product behind the excess
    for key in ("A1", "A2", "A3"):
        fails[key] = []
    def euler(n: int, mod: int) -> list[int]:
        out = [1]
        for j in range(1, n + 1):
            f = [1] + [0] * (j - 1) + [-1]
            out = pmul(out, f, mod)
        return out
    pent = {}
    for k in range(-30, 31):
        pent[k * (3 * k - 1) // 2] = (-1) ** (k % 2)
    for p in ps:
        if p <= NMAX:
            cases["A1"] += 1
            if [v % p for v in euler(p - 1, p)] != [v % p for v in M[p]]:
                fails["A1"].append(p)
            for i in range(p):
                cases["A3"] += 1
                want = pent.get(i, 0) % p
                if M[p][i] % p != want:
                    fails["A3"].append([p, i, M[p][i] % p, want])
        for n in range(1, min(p, NMAX + 1)):
            poly = euler(n, p)
            for _ in range(p - n):
                poly = pmul(poly, [1, -1], p)
            for i in range(min(p, len(M[n]))):
                cases["A2"] += 1
                if M[n][i] % p != (poly[i] if i < len(poly) else 0) % p:
                    fails["A2"].append([p, n, i])
    print(f"A1-A3 [{time.time() - t0:.0f}s]")

    # stored tables
    rows = {"n": [], "i": [], "size": []}
    for n in range(NMAX + 1):
        for i, v in enumerate(M[n]):
            rows["n"].append(n)
            rows["i"].append(i)
            rows["size"].append(str(v))
    pq.write_table(pa.table(rows), OUT / "orderings_rows.parquet", compression="zstd")
    pq.write_table(pa.table(parity_rows), OUT / "orderings_parity.parquet", compression="zstd")
    escape = {p: [sum(1 for v in M[n] if v % p) for n in range(NMAX + 1)] for p in [2, 3, 5, 7]}
    statements = {
        "M1": "Mahonian numbers = inversions of every ordering (n <= 9) = stop 50's layers (n = 3-6) = the box count",
        "M2": "2 symmetries fix a corner (stop 50: 48/24, 240/120); w -> w0 w w0 keeps the inversion count",
        "M3": "M(n,i) has the parity of the orderings with i inversions fixed by w -> w0 w w0 (n <= 9)",
        "M4": "first rows divisible by 2, 3, 5, 7, 11, 13: n = 3, 4, 4, 6, 5, 7; 13^2 divides M(7,5) = 169",
        "M5": "only n = 3 (p = 2) has every inner entry divisible by p (n = 3-40, primes to 97)",
        "M6": "[n]_q! = prod Phi_d^floor(n/d); mod p = prod over p-free m of Phi_m^E_m (n <= 40, six primes)",
        "M7": "rows 10-40: share divisible by p within 1/(1.5p) .. 1.5/p for 17 <= p <= 97 (less sure); cube 0 for p > 40",
        "A1": "amendment 1: row p mod p = prod_{j<p} (1 - q^j) mod p (p <= 37)",
        "A2": "amendment 1: for n < p and i < p, M(n,i) = coefficient of (1-q)^(p-n) prod_{j<=n} (1-q^j) mod p (p <= 97)",
        "A3": "amendment 1: p divides M(p,i), i < p, exactly when i is not pentagonal; else M(p,i) = (-1)^k mod p",
    }
    checks = [{"check": k, "statement": v, "cases_checked": cases[k], "held": cases[k] > 0 and not fails[k],
               "failures": fails[k][:12], "failure_count": len(fails[k])} for k, v in statements.items()]
    read = {"first_row_permutohedron": first_perm, "first_row_cube": first_cube, "shares_rows_10_40": shares,
            "entries_not_divisible_per_row": escape, "M_7_5": M[7][5]}
    (OUT / "orderings_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": read}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:4])
    print("first rows (perm, cube):", {p: (first_perm[p], first_cube[p]) for p in ps[:15]})
    print("shares x p (perm) for 17..97:", {p: round(shares[p]["permutohedron"] * p, 2) for p in ps if 17 <= p <= 97})
    print(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
