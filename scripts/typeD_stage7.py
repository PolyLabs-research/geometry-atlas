"""Type D, stage 7 (docs/symmetry/typeD-7-predictions.md): checks for the proof of the order law.

C1: every cover of Xi(nu) raises lambda' by one on exactly one block of equal parts of nu (nu |- n <= 16), with the column
    lengths of T1.
C2: the local identity Alt(d_{x_i}...d_{x_j} F) = c G for 1 <= i <= j <= 6, |c| = (i-1)!(j-i+1)! prod_{t=i-1}^{j-1}(2t+1).
C3: the same step on the real root products, every cover of Xi(nu), nu |- n <= 6.
C4: read: the nu of stage 6's domain whose Xi(nu) is a chain.
Exact integer arithmetic on sparse polynomials. The antisymmetrization over the j! permutations is taken over the shuffles of the
z-block and the moved block, times (i-1)!(j-i+1)!: the derivative is already alternating within each block.
Writes data/symmetry/typeD7.json.
Run: uv run python scripts/typeD_stage7.py
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_modules import conj  # noqa: E402
from ladder3_data import partitions  # noqa: E402
from typeD_stage2 import name  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


# ---------------------------------------------------------------- sparse polynomials {exponent tuple: int}
def p_mul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    return {e: c for e, c in out.items() if c}


def p_deriv(a, v):
    out = {}
    for e, c in a.items():
        if e[v]:
            f = list(e)
            f[v] -= 1
            f = tuple(f)
            out[f] = out.get(f, 0) + c * e[v]
    return {e: c for e, c in out.items() if c}


def p_permute(a, mapping):
    """variable v goes to mapping[v] (mapping: dict on a subset, identity elsewhere)."""
    out = {}
    for e, c in a.items():
        f = list(e)
        for v, w in mapping.items():
            f[w] = e[v]
        f = tuple(f)
        out[f] = out.get(f, 0) + c
    return out


def p_add(a, b, s=1):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0) + s * c
    return {e: c for e, c in out.items() if c}


def var_poly(v, N, power=1):
    e = [0] * N
    e[v] = power
    return {tuple(e): 1}


def delta_D(coords, N):
    out = {tuple([0] * N): 1}
    for a, b in itertools.combinations(coords, 2):
        out = p_mul(out, p_add(var_poly(a, N, 2), var_poly(b, N, 2), -1))
    return out


def delta_B(coords, N):
    out = delta_D(coords, N)
    for a in coords:
        out = p_mul(out, var_poly(a, N))
    return out


def perm_sign(seq):
    s = 1
    seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def alt_shuffles(P, zs, xs):
    """sum over all permutations sigma of the positions zs + xs of sgn(sigma) sigma(P), for P alternating within zs and within
    xs: (|zs|)! (|xs|)! times the sum over the shuffles."""
    slots = list(zs) + list(xs)
    total = {}
    for T in itertools.combinations(range(len(slots)), len(zs)):
        rest = [k for k in range(len(slots)) if k not in T]
        order = list(T) + rest                       # zs go to slots[T], xs to slots[rest], each in order
        mapping = {slots[k]: slots[order[k]] for k in range(len(slots))}
        total = p_add(total, p_permute(P, mapping), perm_sign(order))
    f = math.factorial(len(zs)) * math.factorial(len(xs))
    return {e: f * c for e, c in total.items()}


def ratio(A, B):
    """c with A = c B exactly (Fraction-free integer check), or None."""
    if not B:
        return None
    e0 = next(iter(B))
    if e0 not in A or A[e0] % B[e0]:
        return None
    c = A[e0] // B[e0]
    if set(A) != set(B) or any(A[e] != c * B[e] for e in B):
        return None
    return c


def c_expected(i, j):
    return math.factorial(i - 1) * math.factorial(j - i + 1) * math.prod(2 * t + 1 for t in range(i - 1, j))


# ---------------------------------------------------------------- C1: covers
def aligned(nu, x):
    return tuple(x[0]) + (0,) * (len(nu) - len(x[0]))


def blocks_of(nu):
    out, start = [], 0
    for r in range(1, len(nu) + 1):
        if r == len(nu) or nu[r] != nu[start]:
            out.append((start, r - 1))
            start = r
    return out


def covers(nu):
    X = [aligned(nu, x) for x in candidates(nu)]
    le = lambda a, b: all(p <= q for p, q in zip(a, b))  # noqa: E731
    out = []
    for a in X:
        up = [b for b in X if b != a and le(a, b)]
        for b in up:
            if not any(c != b and le(c, b) for c in up):
                out.append((a, b))
    return out


def c1():
    t0 = time.time()
    bad, count = [], 0
    for n in range(1, 17):
        for nu in partitions(n):
            for a, b in covers(nu):
                count += 1
                d = [q - p for p, q in zip(a, b)]
                rows = [r for r in range(len(nu)) if d[r]]
                ok = set(d) <= {0, 1} and any(rows == list(range(s, e + 1)) for s, e in blocks_of(nu))
                if ok:
                    i, j = rows[0] + 1, rows[-1] + 1                     # 1-based rows of the block
                    mu = [nu[r] - a[r] for r in range(len(nu))]
                    lam = list(a)
                    col_mu = mu[i - 1]                                   # the mu' column losing boxes
                    len_mu = sum(1 for v in mu if v >= col_mu)
                    col_lam = lam[i - 1] + 1                             # the lambda' column gaining boxes
                    len_lam = sum(1 for v in lam if v >= col_lam)
                    ok = len_mu == j and len_lam == i - 1
                if not ok:
                    bad.append([list(nu), list(a), list(b)])
    return {"covers": count, "bad": bad[:10], "held": not bad, "seconds": round(time.time() - t0)}


# ---------------------------------------------------------------- C2: the local identity
def c2():
    t0 = time.time()
    res = []
    for j in range(1, 7):
        for i in range(1, j + 1):
            N = j + i - 1
            xs = list(range(j))                     # x_1..x_j
            zs = list(range(j, N))                  # z_1..z_{i-1}
            F = p_mul(delta_B(xs, N), delta_D(zs, N))
            P = F
            for v in xs[i - 1:]:
                P = p_deriv(P, v)
            A = alt_shuffles(P, zs, xs[i - 1:])
            G = p_mul(delta_B(xs[:i - 1], N), delta_D(zs + xs[i - 1:], N))
            c = ratio(A, G)
            res.append({"i": i, "j": j, "c": c, "expected_abs": c_expected(i, j),
                        "held": c is not None and abs(c) == c_expected(i, j)})
            print(f"C2 i={i} j={j}: c = {c} (expected |c| {c_expected(i, j)}) [{time.time() - t0:.0f}s]", flush=True)
    return {"pairs": res, "held": len(res) == 21 and all(r["held"] for r in res), "seconds": round(time.time() - t0)}


# ---------------------------------------------------------------- C3: the step on the real root products
def columns(part, coords):
    cols, it = [], iter(coords)
    for length in conj(part):
        cols.append([next(it) for _ in range(length)])
    return cols


def root_product(mu_cols, lam_cols, N):
    out = {tuple([0] * N): 1}
    for C in mu_cols:
        out = p_mul(out, delta_B(C, N))
    for C in lam_cols:
        out = p_mul(out, delta_D(C, N))
    return out


def c3():
    t0 = time.time()
    res, bad = 0, []
    for n in range(1, 7):
        for nu in partitions(n):
            for a, b in covers(nu):
                lam = tuple(v for v in a if v)
                mu = tuple(v for v in (nu[r] - a[r] for r in range(len(nu))) if v)
                k = sum(mu)
                mu_cols = columns(mu, list(range(k)))
                lam_cols = columns(lam, list(range(k, n)))
                rows = [r for r in range(len(nu)) if b[r] != a[r]]
                i, j = rows[0] + 1, rows[-1] + 1
                cm = mu[i - 1] - 1 if mu else None                  # index of the mu' column (column number mu'_i)
                C = mu_cols[cm]
                assert len(C) == j
                moved = C[i - 1:]
                cl = a[i - 1]                                      # index of the lambda' column number lambda'_i + 1
                zs = lam_cols[cl] if cl < len(lam_cols) else []
                assert len(zs) == i - 1
                f = root_product(mu_cols, lam_cols, n)
                P = f
                for v in moved:
                    P = p_deriv(P, v)
                A = alt_shuffles(P, zs, moved)
                new_mu = [c if t != cm else C[:i - 1] for t, c in enumerate(mu_cols)]
                new_mu = [c for c in new_mu if c]
                new_lam = [c for t, c in enumerate(lam_cols) if t != cl] + [zs + moved]
                g = root_product(new_mu, new_lam, n)
                # the derived columns are those of eta
                lam_b = tuple(v for v in b if v)
                mu_b = tuple(v for v in (nu[r] - b[r] for r in range(len(nu))) if v)
                shape_ok = (sorted(len(c) for c in new_mu) == sorted(conj(mu_b)) and
                            sorted(len(c) for c in new_lam) == sorted(conj(lam_b)))
                c = ratio(A, g)
                res += 1
                if not (shape_ok and c is not None and abs(c) == c_expected(i, j)):
                    bad.append([list(nu), name(lam, mu), name(lam_b, mu_b), c, shape_ok])
    return {"covers": res, "bad": bad[:10], "held": not bad, "seconds": round(time.time() - t0)}


def c4():
    """read: the nu of stage 6's domain whose Xi(nu) is a chain."""
    out = []
    for n in range(2, 12):
        for nu in partitions(n):
            if math.factorial(n) // math.prod(math.factorial(v) for v in nu) > 840:
                continue
            X = [aligned(nu, x) for x in candidates(nu)]
            le = lambda a, b: all(p <= q for p, q in zip(a, b))  # noqa: E731
            if all(le(a, b) or le(b, a) for a, b in itertools.combinations(X, 2)):
                out.append(list(nu))
    return {"chains": out, "count": len(out)}


def main() -> None:
    t0 = time.time()
    r = {"C1": c1()}
    print("C1", {k: v for k, v in r["C1"].items() if k != "bad"}, flush=True)
    r["C2"] = c2()
    print("C2 held", r["C2"]["held"], flush=True)
    r["C3"] = c3()
    print("C3", {k: v for k, v in r["C3"].items() if k != "bad"}, r["C3"]["bad"][:3], flush=True)
    r["C4"] = c4()
    print("C4 chains:", r["C4"]["count"], r["C4"]["chains"], flush=True)
    r["seconds"] = round(time.time() - t0)
    (OUT / "typeD7.json").write_text(json.dumps(r, indent=1, default=str))


if __name__ == "__main__":
    main()
