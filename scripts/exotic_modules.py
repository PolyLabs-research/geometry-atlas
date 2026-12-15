"""Type B exotic Springer, part 3: are the corners' rings Shoji's modules? Checks M0-M3 of docs/symmetry/exotic-proof-3-predictions.md.

  m0: type A control: the derivative closure of the S_n-span of the Specht polynomial Delta_nu (product over the columns of
      nu of Vandermondes) has, degree by degree, the dimensions sum_lam f^lam K~_{lam nu}(q), for every nu |- n, n = 2..6.
  m1: every irreducible character of W(B_n), n = 3..10, has lowest fake-degree coefficient 1 (data/symmetry/exotic_at1.json).
  m2: Shoji's module R^xi = C[x]/Ann(V^xi), V^xi = W-span of f_xi, against the corners' ring R_X for all 116 type-B ring sets
      with n <= 6. The derivative closure D(V^xi) is computed in the reduced form (+)_S x^S D_S (x^S g(x^2): d/dx_i sends it to
      x^{S+i} 2 dg/dy_i if i is not in S, to x^{S-i} (1 + 2 y_i d/dy_i) g if it is), with S_k x S_{n-k} symmetry, exactly mod
      two primes. dim D_{[k], e} is compared with T2's piece dim (R_{Y_[k]})_e (exotic_proof_2.json for z > 0; the Garsia-Procesi
      dimensions sum_lam f^lam K~_{lam nu} for z = 0, where Y_[k] = Y).
  m3: identity (I): the exotic row xi(nu, z) at q = 1 equals the coefficients of h_z(X) h_nu[X + Y], every character, every
      block structure (nu nonempty, z >= 0), n = 3..10.
Writes data/symmetry/exotic_modules.json (one section per check).
Run: OMP_NUM_THREADS=2 uv run python scripts/exotic_modules.py m0|m1|m2|m3
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_compare import blocks  # noqa: E402
from exotic_proof_2 import PRIMES, rref_modp  # noqa: E402
from ladder3_data import character, cocharge_kf, partitions  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
RESULT = OUT / "exotic_modules.json"


def save(section: str, payload: dict) -> None:
    d = json.loads(RESULT.read_text()) if RESULT.exists() else {}
    d[section] = payload
    RESULT.write_text(json.dumps(d, indent=1, default=str))


def conj(p):
    return tuple(sum(1 for x in p if x > i) for i in range(p[0])) if p else ()


def n_of(p) -> int:
    return sum(i * x for i, x in enumerate(p))


def rule_t(nu, z):
    lam = tuple(sorted([x for x in [z] + [min(s, z) for s in nu] if x > 0], reverse=True))
    mu = tuple(sorted([s - z for s in nu if s > z], reverse=True))
    return lam, mu


# ---------------------------------------------------------------- polynomials (homogeneous, dense over monomials)
def _compositions(n, e):
    """weak compositions of e into n parts, in lexicographic order (the order of itertools.product, filtered)."""
    if e < 0:
        return
    if n == 0:
        if e == 0:
            yield ()
        return
    if n == 1:
        yield (e,)
        return
    for first in range(e + 1):
        for rest in _compositions(n - 1, e - first):
            yield (first,) + rest


@lru_cache(maxsize=None)
def monos(n, e):
    """exponent tuples of degree e in n variables and their index (cached: callers must not modify them)."""
    ms = list(_compositions(n, e))
    return ms, {m: i for i, m in enumerate(ms)}


@lru_cache(maxsize=None)
def deriv_map(n, e, c):
    """d/dy_c from degree e to e - 1: source indices, target indices, multipliers."""
    ms, _ = monos(n, e)
    _, idx = monos(n, e - 1)
    src, dst, mul = [], [], []
    for i, m in enumerate(ms):
        if m[c]:
            mm = list(m)
            mm[c] -= 1
            src.append(i)
            dst.append(idx[tuple(mm)])
            mul.append(m[c])
    return np.array(src, dtype=np.int64), np.array(dst, dtype=np.int64), np.array(mul, dtype=np.int64)


@lru_cache(maxsize=None)
def theta_diag(n, e, c):
    ms, _ = monos(n, e)
    return np.array([1 + 2 * m[c] for m in ms], dtype=np.int64)


@lru_cache(maxsize=None)
def swap_perm(n, e, c1, c2):
    ms, idx = monos(n, e)
    out = np.empty(len(ms), dtype=np.int64)
    for i, m in enumerate(ms):
        mm = list(m)
        mm[c1], mm[c2] = mm[c2], mm[c1]
        out[i] = idx[tuple(mm)]
    return out


def apply_deriv(M, n, e, c, p):
    src, dst, mul = deriv_map(n, e, c)
    out = np.zeros((M.shape[0], len(monos(n, e - 1)[0])), dtype=np.int64)
    if len(src):
        out[:, dst] = (M[:, src] * mul) % p
    return out


def apply_swap(M, n, e, c1, c2):
    perm = swap_perm(n, e, c1, c2)
    out = np.empty_like(M)
    out[:, perm] = M
    return out


def specht(columns, n, p):
    """prod over columns of prod_{i<j} (y_i - y_j), as a dict {exponent tuple: coefficient mod p}."""
    poly = {tuple([0] * n): 1}
    for col in columns:
        for i, j in itertools.combinations(col, 2):
            new = {}
            for m, c in poly.items():
                for v, s in ((i, 1), (j, -1)):
                    mm = list(m)
                    mm[v] += 1
                    key = tuple(mm)
                    new[key] = (new.get(key, 0) + s * c) % p
            poly = {m: c for m, c in new.items() if c}
    return poly


def to_vec(poly, n, e, p):
    _, idx = monos(n, e)
    v = np.zeros(len(idx), dtype=np.int64)
    for m, c in poly.items():
        v[idx[m]] = c % p
    return v


def columns_of(part, coords):
    """Fill the coordinates column by column into the diagram of part; return the columns (lists of coordinates)."""
    cols, it = [], iter(coords)
    for length in conj(part):
        cols.append([next(it) for _ in range(length)])
    return cols


def matmul_modp(A, B, p, chunk=1024):
    """A @ B mod p for entries in [0, p), p < 2^26: the inner sum is taken in chunks of at most 1,024 terms, so no partial sum
    reaches 2^63 (a single int64 product of more than 2,047 terms could overflow)."""
    k = A.shape[1]
    if k <= chunk:
        return (A @ B) % p
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    for s in range(0, k, chunk):
        out = (out + (A[:, s:s + chunk] @ B[s:s + chunk]) % p) % p
    return out


class Space:
    """Subspace of F_p^N in reduced row echelon form; add() returns the newly added rows (a complement)."""

    def __init__(self, N, p):
        self.p, self.N = p, N
        self.E = np.zeros((0, N), dtype=np.int64)
        self.piv: list[int] = []

    def add(self, M):
        p = self.p
        M = M % p
        if M.shape[0] == 0:
            return M
        if self.piv:
            M = (M - matmul_modp(M[:, self.piv], self.E, p)) % p
        M = M[np.any(M != 0, axis=1)]
        if M.shape[0] == 0:
            return M
        new, newpiv = rref_modp(M, p)
        if new.shape[0] == 0:
            return new
        if self.E.shape[0]:
            self.E = (self.E - matmul_modp(self.E[:, newpiv], new, p)) % p
        self.E = np.vstack([self.E, new])
        self.piv += newpiv
        return new

    @property
    def dim(self):
        return self.E.shape[0]


def close_under(space: Space, frontier, gens, n, e):
    while frontier.shape[0]:
        nxt = []
        for c1, c2 in gens:
            new = space.add(apply_swap(frontier, n, e, c1, c2))
            if new.shape[0]:
                nxt.append(new)
        frontier = np.vstack(nxt) if nxt else np.zeros((0, space.N), dtype=np.int64)


# ---------------------------------------------------------------- M0
def type_a_dims(nu):
    n = sum(nu)
    acc = {}
    for lam in partitions(n):
        f = character(lam, (1,) * n)
        for d, c in enumerate(cocharge_kf(lam, nu)):
            if c:
                acc[d] = acc.get(d, 0) + f * c
    return [acc.get(d, 0) for d in range(max(acc) + 1)]


def m0() -> None:
    t0 = time.time()
    res = []
    for n in range(2, 7):
        gens = [(c, c + 1) for c in range(n - 1)]
        for nu in partitions(n):
            dims_p = []
            for p in PRIMES:
                e0 = n_of(nu)
                h = to_vec(specht(columns_of(nu, list(range(n))), n, p), n, e0, p)
                dims = {}
                sp = Space(len(monos(n, e0)[0]), p)
                close_under(sp, sp.add(h[None, :]), gens, n, e0)
                dims[e0] = sp.dim
                cur = sp
                for e in range(e0, 0, -1):
                    nxt = Space(len(monos(n, e - 1)[0]), p)
                    close_under(nxt, nxt.add(apply_deriv(cur.E, n, e, 0, p)), gens, n, e - 1)
                    dims[e - 1] = nxt.dim
                    cur = nxt
                dims_p.append([dims[e] for e in range(e0 + 1)])
            assert dims_p[0] == dims_p[1]
            target = type_a_dims(nu)
            res.append({"nu": nu, "dims": dims_p[0], "target": target, "agree": dims_p[0] == target})
    held = all(r["agree"] for r in res)
    print(f"M0 {'HELD' if held else 'FAILED'}: {sum(r['agree'] for r in res)}/{len(res)} partitions [{time.time() - t0:.0f}s]",
          flush=True)
    save("M0", {"held": held, "partitions": len(res), "rows": res, "seconds": round(time.time() - t0)})


# ---------------------------------------------------------------- M1, M3
def m1() -> None:
    d = json.loads((OUT / "exotic_at1.json").read_text())
    res = {g: all(x == 1 for x in d[g]["fake_lowest"]) for g in sorted(d, key=lambda s: int(s[1:]))}
    held = all(res.values()) and len(res) == 8
    print("M1", "HELD" if held else "FAILED", res, flush=True)
    save("M1", {"held": held, "groups": res})


@lru_cache(maxsize=None)
def kostka(lam, mu):
    """Kostka number for a partition lam and a weight mu (any order; zeros dropped)."""
    mu = tuple(sorted([x for x in mu if x], reverse=True))
    if sum(lam) != sum(mu):
        return 0
    if not lam:
        return 1
    return sum(cocharge_kf(lam, mu))


def m3() -> None:
    t0 = time.time()
    d = json.loads((OUT / "exotic_at1.json").read_text())
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    consistency = {}
    res, bad = [], []
    for g in sorted(d, key=lambda s: int(s[1:])):
        n = int(g[1:])
        params = [(tuple(p[0]), tuple(p[1])) for p in d[g]["params"]]
        at1 = d[g]["at1"]
        if g in ex:                                                       # the new run against the exact n <= 8 rows
            names = ex[g]["charnames"]
            order = [names.index("".join(map(str, a)) + "." + "".join(map(str, b))) for a, b in params]
            consistency[g] = all(at1[i][j] == sum(ex[g]["graded"][order[i]][order[j]])
                                 for i in range(len(params)) for j in range(len(params)))
        for z in range(n):
            for nu in partitions(n - z):
                xi = rule_t(nu, z)
                i = params.index(xi)
                ok = True
                for j, (alpha, beta) in enumerate(params):
                    k = sum(beta)
                    want = 0
                    for ks in itertools.product(*[range(v + 1) for v in nu]):
                        if sum(ks) != k:
                            continue
                        want += kostka(alpha, (z,) + tuple(v - w for v, w in zip(nu, ks))) * kostka(beta, ks)
                    if at1[i][j] != want:
                        ok = False
                        if len(bad) < 10:
                            bad.append({"group": g, "nu": nu, "z": z, "xi": xi, "char": (alpha, beta), "row": at1[i][j],
                                        "want": want})
                res.append({"group": g, "nu": nu, "z": z, "xi": xi, "agree": ok})
        print(f"M3 {g}: {sum(1 for r in res if r['group'] == g)} block structures, "
              f"{sum(1 for r in res if r['group'] == g and not r['agree'])} disagree [{time.time() - t0:.0f}s]", flush=True)
    held = len(res) == 408 and all(r["agree"] for r in res)
    print(f"M3 {'HELD' if held else 'FAILED'}: {sum(r['agree'] for r in res)}/{len(res)}; at-1 rows equal the exact rows "
          f"for n <= 8: {consistency}", flush=True)
    save("M3", {"held": held, "block_structures": len(res), "agree": sum(r["agree"] for r in res), "failures": bad,
                "at1_equals_exact_n_le_8": consistency, "rows": res, "seconds": round(time.time() - t0)})


# ---------------------------------------------------------------- M2
def closure_dims(xi, n, p):
    """dim D_{[k], e} of the derivative closure of V^xi, in the reduced form."""
    lam, mu = xi
    k0 = sum(mu)
    e0 = n_of(lam) + n_of(mu)
    b = 2 * n_of(lam) + 2 * n_of(mu) + sum(mu)
    h = {tuple([0] * n): 1}
    for cols in (columns_of(mu, list(range(k0))), columns_of(lam, list(range(k0, n)))):
        part = specht(cols, n, p)
        new = {}
        for m1_, c1 in h.items():
            for m2_, c2 in part.items():
                key = tuple(a + c for a, c in zip(m1_, m2_))
                new[key] = (new.get(key, 0) + c1 * c2) % p
        h = {m: c for m, c in new.items() if c}
    nodes: dict[tuple[int, int], Space] = {}
    fresh: dict[tuple[int, int], list] = {}

    def node(k, e):
        if (k, e) not in nodes:
            nodes[(k, e)] = Space(len(monos(n, e)[0]), p)
            fresh[(k, e)] = []
        return nodes[(k, e)]

    node(k0, e0)
    fresh[(k0, e0)].append(to_vec(h, n, e0, p)[None, :])
    for d in range(b, -1, -1):
        for k in range(n + 1):
            if (d - k) % 2 or d < k or (k, (d - k) // 2) not in nodes:
                continue
            e = (d - k) // 2
            sp = nodes[(k, e)]
            gens = [(c, c + 1) for c in range(k - 1)] + [(c, c + 1) for c in range(k, n - 1)]
            front = sp.add(np.vstack(fresh[(k, e)])) if fresh[(k, e)] else np.zeros((0, sp.N), dtype=np.int64)
            close_under(sp, front, gens, n, e)
            fresh[(k, e)] = []
            if sp.dim == 0:
                continue
            if k < n and e >= 1:                                          # d/dx_{k+1}: coordinate k joins S
                img = apply_deriv(sp.E, n, e, k, p)
                node(k + 1, e - 1)
                fresh[(k + 1, e - 1)].append(img)
            if k >= 1:                                                    # d/dx_k: coordinate k - 1 leaves S
                img = (sp.E * theta_diag(n, e, k - 1)) % p
                node(k - 1, e)
                fresh[(k - 1, e)].append(img)
    return {key: sp.dim for key, sp in nodes.items() if sp.dim}


def m2() -> None:
    t0 = time.time()
    d3 = {r["construction"]: r for r in json.loads((OUT / "exotic_proof_2.json").read_text())["D3"]["results"]}
    cache, res = {}, []
    for n in range(3, 7):
        for ring in itertools.product("01", repeat=n):
            if "1" not in ring:
                continue
            cons = f"B{n}:" + "".join(ring)
            sizes, zero = blocks(cons)
            nu = tuple(sorted(sizes, reverse=True))
            xi = rule_t(nu, zero)
            if (xi, n) not in cache:
                dp = [closure_dims(xi, n, p) for p in PRIMES]
                assert dp[0] == dp[1], "the two primes disagree"
                cache[(xi, n)] = dp[0]
            got = cache[(xi, n)]
            target = {}
            if zero:
                for k, rec in d3[cons]["diag"]["k"].items():
                    for e, v in enumerate(rec["layer_dims"]):
                        target[(int(k), e)] = v
            else:
                for k in range(n + 1):
                    for e, v in enumerate(type_a_dims(nu)):
                        if v:
                            target[(k, e)] = v
            keys = set(got) | {key for key, v in target.items() if v}
            exceed = [key for key in keys if got.get(key, 0) > target.get(key, 0)]
            agree = all(got.get(key, 0) == target.get(key, 0) for key in keys)
            total = sum(v * __import__("math").comb(n, k) for (k, _), v in got.items())
            res.append({"construction": cons, "nu": nu, "z": zero, "xi": xi, "agree": agree, "exceeds": exceed,
                        "dim_R_xi": total})
            print(f"{cons}: nu={nu} z={zero} xi={xi} dim R^xi = {total}: {'equal' if agree else 'DIFFERENT'}"
                  f"{' EXCEEDS ' + str(exceed[:3]) if exceed else ''} [{time.time() - t0:.0f}s]", flush=True)
    held = len(res) == 116 and all(r["agree"] for r in res)
    print(f"M2 {'HELD' if held else 'FAILED'}: {sum(r['agree'] for r in res)}/{len(res)} ring sets; "
          f"exceeding R_X anywhere: {sum(bool(r['exceeds']) for r in res)} [{time.time() - t0:.0f}s]", flush=True)
    save("M2", {"held": held, "ring_sets": len(res), "agree": sum(r["agree"] for r in res), "primes": PRIMES, "rows": res,
                "seconds": round(time.time() - t0)})


# ---------------------------------------------------------------- part 4 (docs/symmetry/exotic-proof-4-predictions.md)
def ck() -> None:
    """CK1: one nonzero block, Frob R_X = sum_k q^k H~_{sort(m-k, z)}[X; q^2] h_k(Y), against the exotic rows xi((m), z), n <= 8.
    CK2: the extreme pieces of every shape against the exotic rows xi(nu, z), n <= 8: (alpha; empty) has K~_{alpha, nu u (z)}(q^2);
    |beta| = n - z has q^{n-z} delta_{alpha,(z)} K~_{beta nu}(q^2); |beta| > n - z vanishes."""
    from exotic_compare import trim
    from exotic_proof import kf2
    t0 = time.time()
    ex = json.loads((OUT / "exotic_springer.json").read_text())

    def name(a, b):
        return "".join(map(str, a)) + "." + "".join(map(str, b))

    def parse(nm):
        a, b = nm.split(".")
        return tuple(int(c) for c in a), tuple(int(c) for c in b)

    k1, k2, bad = [], [], []
    for n in range(3, 9):
        g = ex[f"B{n}"]
        names = g["charnames"]
        for z in range(1, n):
            for nu in partitions(n - z):
                xi = rule_t(nu, z)
                row = g["graded"][names.index(name(*xi))]
                one_block = len(nu) == 1
                ok1, ok2 = True, True
                for j, nm in enumerate(names):
                    alpha, beta = parse(nm)
                    k = sum(beta)
                    got = trim(row[j])
                    if one_block:
                        m = nu[0]
                        theta = tuple(sorted([x for x in (m - k, z) if x > 0], reverse=True))
                        pred = trim([0] * k + list(kf2(alpha, theta))) if (k <= m and beta in ((), (k,)) and
                                                                            (k == 0 or beta == (k,))) else []
                        if got != pred:
                            ok1 = False
                            bad.append(("CK1", n, nu, z, nm, got, pred)) if len(bad) < 10 else None
                    if k == 0:
                        pred = trim(list(kf2(alpha, tuple(sorted(nu + (z,), reverse=True)))))
                    elif k == n - z:
                        pred = trim([0] * k + list(kf2(beta, nu))) if alpha == (z,) else []
                    elif k > n - z:
                        pred = []
                    else:
                        continue
                    if got != pred:
                        ok2 = False
                        bad.append(("CK2", n, nu, z, nm, got, pred)) if len(bad) < 10 else None
                if one_block:
                    k1.append({"n": n, "m": nu[0], "z": z, "xi": xi, "agree": ok1})
                k2.append({"n": n, "nu": nu, "z": z, "xi": xi, "agree": ok2})
    h1 = len(k1) == 27 and all(r["agree"] for r in k1)
    h2 = len(k2) == 111 and all(r["agree"] for r in k2)
    print(f"CK1 {'HELD' if h1 else 'FAILED'}: {sum(r['agree'] for r in k1)}/{len(k1)}; "
          f"CK2 {'HELD' if h2 else 'FAILED'}: {sum(r['agree'] for r in k2)}/{len(k2)} [{time.time() - t0:.0f}s]", flush=True)
    save("CK", {"CK1": {"held": h1, "shapes": len(k1), "rows": k1}, "CK2": {"held": h2, "block_structures": len(k2), "rows": k2},
                "failures": bad})


if __name__ == "__main__":
    {"m0": m0, "m1": m1, "m2": m2, "m3": m3, "ck": ck}[sys.argv[1]]()
