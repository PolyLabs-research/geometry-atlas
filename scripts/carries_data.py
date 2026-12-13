"""How many times a prime divides: orbits of the cube's Sylow p-subgroup (chunks turning independently).

Checks G1-G4 of docs/pascal/carries-predictions.md. Every corner of every n-cube, n <= 20, primes 2, 3, 5, 7;
exact whole numbers for rows 0-600. Writes data/pascal/carries_*.parquet and carries_checks.json. Single process.
Run: uv run python scripts/carries_data.py
"""

from __future__ import annotations

import json
import time
from math import comb, factorial
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/pascal"
PRIMES = [2, 3, 5, 7]
NMAX = 20
ROWS = 600
ROW_PRIMES = [2, 3, 5, 7, 11, 13]


def carries(a: int, b: int, p: int) -> int:
    c = count = 0
    while a or b or c:
        s = a % p + b % p + c
        c = 1 if s >= p else 0
        count += c
        a //= p
        b //= p
    return count


def digits(n: int, p: int) -> list[int]:
    out = []
    while n:
        out.append(n % p)
        n //= p
    return out


def is_power(v: int, p: int) -> bool:
    while v % p == 0:
        v //= p
    return v == 1


def legendre(n: int, p: int) -> int:
    e, q = 0, p
    while q <= n:
        e += n // q
        q *= p
    return e


def chunk_turns(n: int, p: int, together: bool) -> list[list[int]]:
    """Permutations of coordinate positions. Level i: chunks of p^i over the first p^i floor(n/p^i) positions,
    each turned by p^(i-1). Independent: one generator per chunk. Together: one per level, all chunks at once."""
    gens, size = [], p
    while size <= n:
        chunks, shift = n // size, size // p
        perms = []
        for c in range(chunks):
            s = list(range(n))
            for j in range(size):
                s[c * size + j] = c * size + (j + shift) % size
            perms.append(s)
        if together:
            # compose all chunk turns of this level (they act on disjoint positions)
            s = list(range(n))
            for perm in perms:
                for i in range(n):
                    if perm[i] != i:
                        s[i] = perm[i]
            gens.append(s)
        else:
            gens.extend(perms)
        size *= p
    return gens


def apply(perm: list[int], x: np.ndarray) -> np.ndarray:
    """Image of every corner (bit string) when coordinate i moves to position perm[i]."""
    y = np.zeros_like(x)
    for i, j in enumerate(perm):
        y |= ((x >> np.uint32(i)) & np.uint32(1)) << np.uint32(j)
    return y


def orbits(n: int, gens: list[list[int]]) -> np.ndarray:
    x = np.arange(1 << n, dtype=np.uint32)
    imgs = [apply(g, x) for g in gens]
    lab = x.copy()
    while True:
        new = lab.copy()
        for img in imgs:
            np.minimum(new, lab[img], out=new)
        new = new[new]
        new = new[new]
        if np.array_equal(new, lab):
            return lab
        lab = new


def group_order(n: int, gens: list[list[int]]) -> int:
    if not gens:
        return 1
    G = np.array(gens, dtype=np.uint8)
    ident = np.arange(n, dtype=np.uint8)
    seen = {ident.tobytes()}
    frontier = ident[None, :]
    while len(frontier):
        nxt = G[:, frontier].reshape(-1, n)          # g composed with each element: g[e]
        fresh = []
        for row in np.unique(nxt, axis=0):
            b = row.tobytes()
            if b not in seen:
                seen.add(b)
                fresh.append(row)
        frontier = np.array(fresh, dtype=np.uint8).reshape(-1, n)
    return len(seen)


def main() -> None:
    t0 = time.time()
    rows_out = {k: [] for k in ("p", "n", "k", "layer_size", "carries", "smallest_orbit", "smallest_count",
                                "sizes", "smallest_orbit_turning_together", "generators", "group_order")}
    g1, g2, g3 = [], [], []
    c1 = c2 = 0
    for p in PRIMES:
        for n in range(1, NMAX + 1):
            gens = chunk_turns(n, p, together=False)
            order = group_order(n, gens)
            want = p ** legendre(n, p)
            c1 += 1
            if len(gens) != legendre(n, p) or order != want:
                g1.append([p, n, len(gens), legendre(n, p), order, want])
            lab = orbits(n, gens)
            lab_t = orbits(n, chunk_turns(n, p, together=True))
            x = np.arange(1 << n, dtype=np.uint32)
            pc = np.bitwise_count(x).astype(np.int64)
            reps = np.flatnonzero(lab == x)
            size = np.bincount(lab, minlength=1 << n)[reps]
            reps_t = np.flatnonzero(lab_t == x)
            size_t = np.bincount(lab_t, minlength=1 << n)[reps_t]
            for k in range(n + 1):
                s = size[pc[reps] == k]
                st = size_t[pc[reps_t] == k]
                c = carries(k, n - k, p)
                smallest = int(s.min())
                cnt = int((s == smallest).sum())
                powers = all(is_power(int(v), p) for v in np.unique(s))
                c2 += 1
                if smallest != p ** c or int(s.sum()) != comb(n, k) or not powers:
                    g2.append([p, n, k, smallest, p ** c])
                q = comb(n, k) // p ** c
                if cnt % p == 0 or q % p != cnt % p:
                    g3.append([p, n, k, cnt, q % p])
                hist = {}
                for v in s.tolist():
                    e = 0
                    while v % p == 0:
                        v //= p
                        e += 1
                    hist[e] = hist.get(e, 0) + 1
                for key, v in (("p", p), ("n", n), ("k", k), ("layer_size", comb(n, k)), ("carries", c), ("smallest_orbit", smallest),
                               ("smallest_count", cnt), ("sizes", json.dumps(sorted(hist.items()))),
                               ("smallest_orbit_turning_together", int(st.min())), ("generators", len(gens)), ("group_order", order)):
                    rows_out[key].append(v)
        print(f"p = {p} done [{time.time() - t0:.0f}s]")
    pq.write_table(pa.table(rows_out), OUT / "carries_layers.parquet", compression="zstd")

    # G4: Anton / Stickelberger / Hensel, rows 0-600
    g4, c4 = [], 0
    for p in ROW_PRIMES:
        for n in range(ROWS + 1):
            for k in range(n + 1):
                c = carries(k, n - k, p)
                lhs = comb(n, k) // p ** c % p
                dn, dk, dr = digits(n, p), digits(k, p), digits(n - k, p)
                rhs = (-1) ** c
                for i in range(len(dn)):
                    a, b, r = dn[i], dk[i] if i < len(dk) else 0, dr[i] if i < len(dr) else 0
                    rhs = rhs * factorial(a) * pow(factorial(b) * factorial(r), -1, p)
                c4 += 1
                if lhs != rhs % p:
                    g4.append([p, n, k, lhs, rhs % p])
    print(f"G4 done [{time.time() - t0:.0f}s]")

    together_wrong = sum(1 for a, b in zip(rows_out["smallest_orbit_turning_together"], rows_out["smallest_orbit"]) if a != b)
    checks = [
        {"check": "G1", "statement": "v_p(n!) generators; group of exactly p^v_p(n!) elements (a Sylow p-subgroup)",
         "cases_checked": c1, "held": c1 > 0 and not g1, "failures": g1[:20]},
        {"check": "G2", "statement": "smallest orbit in layer k has exactly p^(carries) corners; all orbit sizes powers of p",
         "cases_checked": c2, "held": c2 > 0 and not g2, "failures": g2[:20], "failure_count": len(g2),
         "corners": sum(1 << n for n in range(1, NMAX + 1)) * len(PRIMES)},
        {"check": "G3", "statement": "number of smallest orbits not divisible by p; equals C(n,k)/p^c mod p",
         "cases_checked": c2, "held": c2 > 0 and not g3, "failures": g3[:20], "failure_count": len(g3)},
        {"check": "G4", "statement": "C(n,k)/p^c = (-1)^c prod n_i!/(k_i! r_i!) mod p",
         "cases_checked": c4, "held": c4 > 0 and not g4, "failures": g4[:20], "failure_count": len(g4)},
    ]
    (OUT / "carries_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": {
        "layers": c2, "layers_where_turning_together_gives_a_different_smallest_orbit": together_wrong}}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:4])
    print("turning together differs in", together_wrong, "of", c2, f"layers [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
