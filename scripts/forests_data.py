"""Carries are levels: the cube as each prime sees it. Checks F1-F9 of docs/pascal/forests-predictions.md.

Every corner of every n-cube for n <= 20 and p in {2, 3, 5, 7}: shuffled nodes from canonical forms of the subtrees,
orbits from joining each corner to its images (round 2's method), stabilizers from the full list of group elements,
and a generating function computed exactly (Python integers, Kronecker packing). Writes data/pascal/forests_*.
Single process. Run: uv run python scripts/forests_data.py
"""

from __future__ import annotations

import json
import sys
import time
from collections import Counter
from math import comb
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from carries_data import apply, carries, chunk_turns, digits, legendre, orbits  # noqa: E402

OUT = ROOT / "data/pascal"
PRIMES = [2, 3, 5, 7]
NMAX = 20


def forest(n: int, p: int) -> list[tuple[int, int]]:
    """Trees (start coordinate, height), tallest first, laid out as round 2's chunks."""
    ds, out, start = digits(n, p), [], 0
    for h in reversed(range(len(ds))):
        for _ in range(ds[h]):
            out.append((start, h))
            start += p ** h
    assert start == n
    return out


def padded(m: int, p: int, length: int) -> list[int]:
    d = digits(m, p)
    return (d + [0] * length)[:length]


def carry_heights(k: int, r: int, p: int) -> list[int]:
    out, c, j = [], 0, 0
    while k or r or c:
        s = k % p + r % p + c
        c = 1 if s >= p else 0
        if c:
            out.append(j + 1)
        k //= p
        r //= p
        j += 1
    return out


def vp(w: int, p: int) -> int:
    e = 0
    while w % p == 0:
        w //= p
        e += 1
    return e


def cheapest_corner(n: int, p: int, k: int) -> int:
    """One cheapest corner, built from the digits: choose tree weights of least total cost, then fill each partial
    tree as a chain (whole branches, one partial branch, the rest empty)."""
    trees = forest(n, p)
    cost = lambda h, w: 0 if w in (0, p ** h) else h - vp(w, p)
    INF = 10 ** 9
    best = [[INF] * (k + 1) for _ in range(len(trees) + 1)]
    best[len(trees)][0] = 0
    for i in reversed(range(len(trees))):
        h = trees[i][1]
        for w in range(k + 1):
            for x in range(min(w, p ** h) + 1):
                v = cost(h, x) + best[i + 1][w - x]
                if v < best[i][w]:
                    best[i][w] = v
    bits, w = 0, k
    for i, (start, h) in enumerate(trees):
        x = next(x for x in range(min(w, p ** h) + 1) if cost(h, x) + best[i + 1][w - x] == best[i][w])
        w -= x

        def fill(s: int, hh: int, ww: int) -> int:
            if ww == 0:
                return 0
            if ww == p ** hh:
                return ((1 << ww) - 1) << s
            sub = p ** (hh - 1)
            q, r = divmod(ww, sub)
            b = (((1 << (q * sub)) - 1) << s) if q else 0
            return b | (fill(s + q * sub, hh - 1, r) if r else 0)

        bits |= fill(start, h, x)
    return bits


def elements(n: int, gens: list[list[int]]) -> np.ndarray:
    ident = np.arange(n, dtype=np.uint8)
    if not gens:
        return ident[None, :]
    G = np.array(gens, dtype=np.uint8)
    seen = {ident.tobytes()}
    out, frontier = [ident], ident[None, :]
    while len(frontier):
        nxt = np.unique(G[:, frontier].reshape(-1, n), axis=0)
        fresh = []
        for row in nxt:
            b = row.tobytes()
            if b not in seen:
                seen.add(b)
                fresh.append(row)
        out.extend(fresh)
        frontier = np.array(fresh, dtype=np.uint8).reshape(-1, n)
    return np.array(out, dtype=np.uint8)


class GF:
    """Polynomials in x with coefficients polynomials in y (degree <= D), each packed into one integer, K bits a slot."""

    def __init__(self, p: int, D: int, K: int):
        self.p, self.D, self.K = p, D, K
        self.MASK = (1 << (K * (D + 1))) - 1
        self.SLOT = (1 << K) - 1
        self.T = [[1, 1]]

    def mul(self, A, B, X):
        C = [0] * min(len(A) + len(B) - 1, X + 1)
        for i, a in enumerate(A):
            if a:
                for j in range(min(len(B), X + 1 - i)):
                    if B[j]:
                        C[i + j] += a * B[j]
        return [c & self.MASK for c in C]

    def subst(self, A):
        p, K = self.p, self.K
        out = [0] * (p * (len(A) - 1) + 1)
        for i, a in enumerate(A):
            b = 0
            for s in range(self.D + 1):
                c = (a >> (K * s)) & self.SLOT
                if c and p * s <= self.D:
                    b |= c << (K * p * s)
            out[p * i] = b
        return out

    def tree(self, h):
        while len(self.T) <= h:
            prev, p = self.T[-1], self.p
            S = self.subst(prev)
            P = prev
            for _ in range(p - 1):
                P = self.mul(P, prev, len(prev) * p)
            new = []
            for i in range(len(P)):
                s = S[i] if i < len(S) else 0
                d = P[i] - s
                assert d % p == 0 and d >= 0
                new.append(s + (((d // p) << self.K) & self.MASK))
            self.T.append(new)
        return self.T[h]

    def forest(self, n):
        G = [1]
        for _, h in forest(n, self.p):
            G = self.mul(G, self.tree(h), n)
        return G

    def coef(self, c, a):
        return (c >> (self.K * a)) & self.SLOT


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    fails = {f"F{i}": [] for i in range(1, 10)}
    cases = Counter()

    # F1: internal nodes = v_p(n!); the group's orbits on coordinates = the trees
    for p in [2, 3, 5, 7, 11, 13]:
        for n in range(601):
            ds = digits(n, p)
            nodes = sum(d * (p ** i - 1) // (p - 1) for i, d in enumerate(ds))
            cases["F1"] += 1
            if not (nodes == legendre(n, p) == (n - sum(ds)) // (p - 1)):
                fails["F1"].append([p, n, nodes, legendre(n, p)])
    for p in PRIMES:
        for n in range(1, NMAX + 1):
            parent = list(range(n))

            def find(i):
                while parent[i] != i:
                    parent[i] = parent[parent[i]]
                    i = parent[i]
                return i

            for g in chunk_turns(n, p, together=False):
                for i, j in enumerate(g):
                    parent[find(i)] = find(j)
            sizes = Counter(Counter(find(i) for i in range(n)).values())
            want = Counter({p ** i: d for i, d in enumerate(digits(n, p)) if d})
            cases["F1"] += 1
            if sizes != want:
                fails["F1"].append([p, n, dict(sizes), dict(want)])
    print(f"F1 [{time.time() - t0:.0f}s]")

    layer_rows = {k: [] for k in ("p", "n", "k", "layer_size", "carries", "carry_heights", "smallest_orbit", "cheapest_corners",
                                  "cheapest_orbits", "corners_shuffled_at_every_carry_level", "orbits_by_size", "formula_by_size",
                                  "cheapest_example", "stabilizer_order")}
    smallest_all = {}                       # (p, n, k) -> smallest orbit, for F9
    f4_example = None
    for p in PRIMES:
        gf = GF(p, D=legendre(NMAX, p), K=64)
        for n in range(1, NMAX + 1):
            N = 1 << n
            x = np.arange(N, dtype=np.uint32)
            bits = ((x[:, None] >> np.arange(n, dtype=np.uint32)) & 1).astype(np.int8)
            trees = forest(n, p)
            H = max(h for _, h in trees)
            asym = np.zeros((N, H + 1), np.int16)
            mixed = np.zeros((N, H + 1), np.int16)
            max1 = np.zeros((N, H + 1), np.int16)
            max0 = np.zeros((N, H + 1), np.int16)
            roots = []
            for start, h in trees:
                codes = bits[:, start:start + p ** h].astype(np.int64)
                w = bits[:, start:start + p ** h].astype(np.int32)
                one, zero, size = [w == 1], [w == 0], 1
                for L in range(1, h + 1):
                    ch = codes.reshape(N, -1, p)
                    same = np.all(ch == ch[:, :, :1], axis=2)
                    asym[:, L] += (~same).sum(axis=1)
                    B = int(codes.max()) + 1
                    keys = None
                    for r in range(p):
                        rolled = np.roll(ch, -r, axis=2)
                        kr = np.zeros(ch.shape[:2], np.int64)
                        for j in range(p):
                            kr = kr * B + rolled[:, :, j]
                        keys = kr if keys is None else np.minimum(keys, kr)
                    _, inv = np.unique(keys, return_inverse=True)
                    codes = inv.reshape(keys.shape).astype(np.int64)
                    w = w.reshape(N, -1, p).sum(axis=2)
                    size *= p
                    mixed[:, L] += ((w > 0) & (w < size)).sum(axis=1)
                    one.append(w == size)
                    zero.append(w == 0)
                for L in range(h + 1):
                    if L < h:
                        m1 = one[L] & ~np.repeat(one[L + 1], p, axis=1)
                        m0 = zero[L] & ~np.repeat(zero[L + 1], p, axis=1)
                    else:
                        m1, m0 = one[L], zero[L]
                    max1[:, L] += m1.sum(axis=1)
                    max0[:, L] += m0.sum(axis=1)
                roots.append(codes[:, 0])
            gens = chunk_turns(n, p, together=False)
            lab = orbits(n, gens)
            orbit_size = np.bincount(lab, minlength=N)[lab].astype(np.int64)
            shuffled = asym.sum(axis=1).astype(np.int64)
            # F2
            cases["F2"] += 1
            n_orbits = int((lab == x).sum())
            n_marks = len(np.unique(np.stack(roots, axis=1), axis=0))
            if not np.array_equal(orbit_size, p ** shuffled) or n_orbits != n_marks:
                bad = np.flatnonzero(orbit_size != p ** shuffled)
                fails["F2"].append([p, n, int(len(bad)), n_orbits, n_marks])
            pc = np.bitwise_count(x)
            E = elements(n, gens) if len(gens) else np.arange(n, dtype=np.uint8)[None, :]
            if p ** legendre(n, p) != len(E):
                fails["F6"].append([p, n, "group order", len(E)])
            T = gf.forest(n)
            for k in range(n + 1):
                layer = pc == k
                r = n - k
                c = carries(k, r, p)
                hts = carry_heights(k, r, p)
                assert len(hts) == c
                smallest = int(orbit_size[layer].min())
                smallest_all[(p, n, k)] = smallest
                cheap = layer & (orbit_size == p ** c)
                ind = np.zeros(H + 1, np.int16)
                for hh in hts:
                    ind[hh] += 1
                # F3
                cases["F3"] += 1
                if smallest != p ** c or not np.all(asym[cheap] == ind):
                    fails["F3"].append([p, n, k])
                # F4 (read for all layers; the registered example checked below)
                every = layer.copy()
                for hh in hts:
                    every &= asym[:, hh] >= 1
                # F5
                dk, dr = padded(k, p, H + 1), padded(r, p, H + 1)
                cond = layer & np.all(max1 == np.array(dk, np.int16), axis=1) & np.all(max0 == np.array(dr, np.int16), axis=1)
                cases["F5"] += 1
                if not np.array_equal(cond, cheap) or not np.all(asym[cheap] == mixed[cheap]):
                    fails["F5"].append([p, n, k, int(cond.sum()), int(cheap.sum())])
                # F6: one cheapest corner from the digits, its stabilizer from the full group
                s = cheapest_corner(n, p, k)
                ones = [i for i in range(n) if (s >> i) & 1]
                mask = np.array([(s >> i) & 1 for i in range(n)], bool)
                fixed = mask[E[:, ones]].all(axis=1) if ones else np.ones(len(E), bool)
                stab = E[fixed]
                parent = list(range(n))

                def find(i):
                    while parent[i] != i:
                        parent[i] = parent[parent[i]]
                        i = parent[i]
                    return i

                for i in range(n):
                    for j in np.unique(stab[:, i]).tolist():
                        parent[find(i)] = find(j)
                comp = Counter(find(i) for i in range(n))
                on1 = Counter(v for root, v in comp.items() if mask[root])
                on0 = Counter(v for root, v in comp.items() if not mask[root])
                cases["F6"] += 1
                if (orbit_size[s] != p ** c or len(stab) != p ** (legendre(k, p) + legendre(r, p))
                        or on1 != Counter({p ** i: d for i, d in enumerate(digits(k, p)) if d})
                        or on0 != Counter({p ** i: d for i, d in enumerate(digits(r, p)) if d})):
                    fails["F6"].append([p, n, k, int(orbit_size[s]), len(stab)])
                # F7: formula against the enumerated orbits
                reps = np.flatnonzero((lab == x) & layer)
                enum = Counter(int(round(np.log(v) / np.log(p))) for v in np.bincount(lab, minlength=N)[reps].tolist())
                form = {a: gf.coef(T[k], a) for a in range(gf.D + 1) if gf.coef(T[k], a)}
                cases["F7"] += 1
                if dict(enum) != form:
                    fails["F7"].append([p, n, k, dict(enum), form])
                for key, v in (("p", p), ("n", n), ("k", k), ("layer_size", comb(n, k)), ("carries", c), ("carry_heights", json.dumps(hts)),
                               ("smallest_orbit", smallest), ("cheapest_corners", int(cheap.sum())),
                               ("cheapest_orbits", int(len(np.unique(lab[cheap])))), ("corners_shuffled_at_every_carry_level", int(every.sum())),
                               ("orbits_by_size", json.dumps(sorted(enum.items()))), ("formula_by_size", json.dumps(sorted(form.items()))),
                               ("cheapest_example", s), ("stabilizer_order", len(stab))):
                    layer_rows[key].append(v)
            if p == 2 and n == 4:
                xs = 0b0101
                f4_example = {"corner": "1010 (ones at the first and third coordinates)", "orbit": int(orbit_size[xs]),
                              "shuffled_by_height": asym[xs].tolist(), "smallest_in_layer": smallest_all[(2, 4, 2)]}
            print(f"  p={p} n={n} [{time.time() - t0:.0f}s]")
        # T_h(x, p) = (1 + x)^(p^h)
        for h in range(len(gf.T)):
            Th = gf.tree(h)
            for wdeg, cc in enumerate(Th):
                val = sum(gf.coef(cc, a) * p ** a for a in range(gf.D + 1))
                cases["F7"] += 1
                if val != comb(p ** h, wdeg):
                    fails["F7"].append([p, "T", h, wdeg, val])
    cases["F4"] = 1
    if not (f4_example and f4_example["orbit"] == 4 and f4_example["smallest_in_layer"] == 2
            and f4_example["shuffled_by_height"][2] == 0 and f4_example["shuffled_by_height"][1] == 2):
        fails["F4"].append(f4_example)
    print(f"F2-F7 [{time.time() - t0:.0f}s]")

    # F8: the formula beyond enumeration
    for p in [2, 3, 5, 7, 11, 13]:
        gf = GF(p, D=8, K=128)
        for n in range(1, 65):
            T = gf.forest(n)
            for k in range(n + 1):
                c = carries(k, n - k, p)
                low = next((a for a in range(gf.D + 1) if gf.coef(T[k], a)), None)
                cases["F8"] += 1
                if low != c or gf.coef(T[k], c) % p != comb(n, k) // p ** c % p or gf.coef(T[k], c) % p == 0:
                    fails["F8"].append([p, n, k, low, c])
    print(f"F8 [{time.time() - t0:.0f}s]")

    # F9: every prime at once
    for p in [11, 13, 17, 19]:
        for n in range(1, NMAX + 1):
            gens = chunk_turns(n, p, together=False)
            lab = orbits(n, gens)
            x = np.arange(1 << n, dtype=np.uint32)
            size = np.bincount(lab, minlength=1 << n)[lab]
            pc = np.bitwise_count(x)
            for k in range(n + 1):
                smallest_all[(p, n, k)] = int(size[pc == k].min())
    for n in range(1, NMAX + 1):
        for k in range(n + 1):
            prod = 1
            for p in [2, 3, 5, 7, 11, 13, 17, 19]:
                if p <= n:
                    prod *= smallest_all[(p, n, k)]
            cases["F9"] += 1
            if prod != comb(n, k):
                fails["F9"].append([n, k, prod, comb(n, k)])
    print(f"F9 [{time.time() - t0:.0f}s]")

    pq.write_table(pa.table(layer_rows), OUT / "forests_layers.parquet", compression="zstd")
    statements = {
        "F1": "internal nodes = v_p(n!); the group's orbits on coordinates are the trees (n_i of size p^i)",
        "F2": "orbit size = p^(shuffled nodes) for every corner; orbits = markings up to the turns",
        "F3": "cheapest corners: shuffled exactly once at height j+1 per carry out of position j, nowhere else",
        "F4": "the stronger reading is false: 4-cube, k = 2, corner 1010 is alike at the carry level and shuffled twice below",
        "F5": "cheapest iff ones = whole subtrees with k's digits and zeros = whole subtrees with (n-k)'s digits; shuffled = mixed nodes",
        "F6": "stabilizer of a cheapest corner: p^(v_p(k!)+v_p((n-k)!)) elements; orbits on ones = k's digits, on zeros = (n-k)'s",
        "F7": "generating function gives the exact orbit counts by size in every layer; T_h(x,p) = (1+x)^(p^h)",
        "F8": "formula, n <= 64, six primes: lowest power of y = carries, coefficient = C(n,k)/p^c mod p, nonzero",
        "F9": "product over primes p <= n of the smallest orbit on layer k = C(n,k)",
    }
    checks = [{"check": k, "statement": statements[k], "cases_checked": cases[k], "held": cases[k] > 0 and not fails[k],
               "failures": fails[k][:10], "failure_count": len(fails[k])} for k in statements]
    rows = pq.read_table(OUT / "forests_layers.parquet").to_pylist()
    with_carry = [r for r in rows if r["carries"] > 0]
    read = {"f4_example": f4_example,
            "layers_with_a_carry": len(with_carry),
            "layers_where_some_corner_is_not_shuffled_at_a_carry_level": sum(1 for r in with_carry if r["corners_shuffled_at_every_carry_level"] < r["layer_size"]),
            "corners_in_layers_with_a_carry": sum(r["layer_size"] for r in with_carry),
            "of_them_shuffled_at_every_carry_level": sum(r["corners_shuffled_at_every_carry_level"] for r in with_carry),
            "cheapest_corners_total": sum(r["cheapest_corners"] for r in rows),
            "corners_total": sum(r["layer_size"] for r in rows)}
    (OUT / "forests_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": read}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:3])
    print(json.dumps(read, indent=1))
    print(f"total [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
