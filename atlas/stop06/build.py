"""Stop 6 build: q-counts, the Gegenbauer polynomials of stop 4 in exact fractions, and sphere constants.

  uv run python -m atlas.stop06.build

Reads data/combinatorics, data/harmonic, data/summability. Writes data/special/*.parquet.
Polynomials are lists of coefficients, lowest power first.
"""
import itertools
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.combinat import Field
from atlas.stop04.build import measure

OUT = Path("data/special")
NMAX, KMAX, SPHERES = 12, 12, [1, 2, 3, 4, 5, 6]
SUBSPACE_N = {2: 5, 3: 4, 4: 4, 5: 3, 7: 3}


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows)
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


@lru_cache(maxsize=None)
def gaussian(n, k):
    """Gaussian binomial coefficient as a polynomial in q: g(n,k) = g(n-1,k-1) + q^k g(n-1,k)."""
    if k < 0 or k > n:
        return (0,)
    if k == 0 or k == n:
        return (1,)
    return tuple(trim(padd(list(gaussian(n - 1, k - 1)), [0] * k + list(gaussian(n - 1, k)))))


def qfactorial(n):
    out = [1]
    for i in range(1, n + 1):
        out = pmul(out, [1] * i)
    return out


def ev(poly, x):
    return sum(c * x ** i for i, c in enumerate(poly))


def count_subspaces(q, n):
    """Number of subspaces of each dimension of the n-dimensional space over GF(q), by building every one."""
    F = Field(q)
    vecs = list(itertools.product(range(q), repeat=n))
    idx = {v: i for i, v in enumerate(vecs)}
    add = [[idx[tuple(int(F.add[a, b]) for a, b in zip(u, v))] for v in vecs] for u in vecs]
    mul = [[idx[tuple(int(F.mul[c, a]) for a in v)] for v in vecs] for c in range(q)]
    level, counts = {frozenset([idx[(0,) * n]])}, [1]
    for _ in range(n):
        nxt = set()
        for S in level:
            done = set(S)
            for v in range(len(vecs)):
                if v in done:
                    continue
                T = frozenset(add[s][mul[c][v]] for s in S for c in range(q))
                done |= T
                nxt.add(T)
        level = nxt
        counts.append(len(level))
    return counts


def gl_brute(q, n):
    """Number of invertible n-by-n matrices over GF(q): those whose rows are independent, counted row by row."""
    F = Field(q)
    vecs = list(itertools.product(range(q), repeat=n))
    def span(rows):
        S = {(0,) * n}
        for r in rows:
            S = {tuple(int(F.add[a, F.mul[c, b]]) for a, b in zip(s, r)) for s in S for c in range(q)}
        return S
    def rec(rows):
        if len(rows) == n:
            return 1
        S = span(rows)
        return sum(rec(rows + [v]) for v in vecs if v not in S)
    return rec([])


# ---- exact polynomials in x with fraction coefficients
def gegenbauer(n, kmax):
    """G_0..G_kmax for the n-sphere (index (n-1)/2), scaled so G_k(1) = 1; the recurrence of stop 4."""
    lam = Fraction(n - 1, 2)
    out = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    for k in range(2, kmax + 1):
        a, b = 2 * (k + lam - 1) / (k + 2 * lam - 1), (k - 1) / (k + 2 * lam - 1)
        out.append(trim(padd([Fraction(0)] + [a * c for c in out[-1]], [-b * c for c in out[-2]])))
    return out[:kmax + 1]


def hypergeometric(n, k):
    """2F1(-k, k+n-1; n/2; (1-x)/2) as a polynomial in x."""
    total, term, base = [Fraction(0)], Fraction(1), [Fraction(1)]
    half = [Fraction(1, 2), Fraction(-1, 2)]                      # (1 - x)/2
    for j in range(k + 1):
        total = padd(total, [term * c for c in base])
        if j == k:
            break
        term = term * Fraction(-k + j) * Fraction(k + n - 1 + j) / (Fraction(n, 2) + j) / (j + 1)
        base = pmul(base, half)
    return trim(total)


def deriv(p):
    return [i * c for i, c in enumerate(p)][1:] or [Fraction(0)]


def moment(n, m):
    """Average of x^m over the n-sphere (x = one coordinate): 0 for odd m, (1/2)_j / ((n+1)/2)_j for m = 2j."""
    if m % 2:
        return Fraction(0)
    out = Fraction(1)
    for i in range(m // 2):
        out *= (Fraction(1, 2) + i) / (Fraction(n + 1, 2) + i)
    return out


def integrate(n, p):
    return sum(c * moment(n, i) for i, c in enumerate(p))


def binom(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # ---- Gaussian binomials and box partitions
    grows = []
    for n in range(0, NMAX + 1):
        for k in range(0, n + 1):
            g = list(gaussian(n, k))
            box = [0] * (k * (n - k) + 1)
            for lam in itertools.combinations_with_replacement(range(n - k + 1), k):
                box[sum(lam)] += 1
            top = g.index(max(g))
            grows.append({"n": n, "k": k, "coefficients": g, "box_partition_counts": box, "symmetric": g == g[::-1],
                          "unimodal": all(g[i] <= g[i + 1] for i in range(top)) and all(g[i] >= g[i + 1] for i in range(top, len(g) - 1)),
                          "value_at_1": sum(g), "binomial": binom(n, k)})
    write(grows, OUT / "gaussian_binomials.parquet")
    # ---- subspaces by brute force
    srows = []
    for q, nmax in SUBSPACE_N.items():
        for n in range(2, nmax + 1):
            for k, c in enumerate(count_subspaces(q, n)):
                srows.append({"q": q, "n": n, "k": k, "counted": c, "gaussian_at_q": ev(gaussian(n, k), q)})
    write(srows, OUT / "subspace_counts.parquet")
    # ---- identities
    irows = []
    for n in range(1, 11):
        lhs = [[1]]                                              # polynomial in x whose coefficients are polynomials in q
        for i in range(n):
            new = [[0] for _ in range(len(lhs) + 1)]
            for kx, cq in enumerate(lhs):
                new[kx] = padd(new[kx], cq)
                new[kx + 1] = padd(new[kx + 1], [0] * i + cq)
            lhs = new
        ok = all(trim(lhs[k]) == trim([0] * (k * (k - 1) // 2) + list(gaussian(n, k))) for k in range(n + 1))
        irows.append({"identity": "q-binomial theorem", "m": n, "n": 0, "k": 0, "ok": ok})
    for m in range(0, 7):
        for n in range(0, 7):
            for k in range(0, m + n + 1):
                rhs = [0]
                for j in range(0, k + 1):
                    if k - j <= m and j <= n:
                        rhs = padd(rhs, [0] * (j * (m - k + j)) + pmul(list(gaussian(m, k - j)), list(gaussian(n, j))))
                irows.append({"identity": "q-Vandermonde", "m": m, "n": n, "k": k, "ok": trim(rhs) == list(gaussian(m + n, k))})
    write(irows, OUT / "q_identities.parquet")
    # ---- cyclic sieving
    crows = []
    for n in range(1, NMAX + 1):
        for d in [d for d in range(1, n + 1) if n % d == 0]:
            w, step = np.exp(2j * np.pi / d), n // d
            for k in range(0, n + 1):
                val = ev(gaussian(n, k), w)
                fixed = sum(1 for S in itertools.combinations(range(n), k) if {(x + step) % n for x in S} == set(S))
                crows.append({"n": n, "k": k, "d": d, "value_real": float(val.real), "value_imag": float(val.imag), "fixed_subsets": fixed})
    write(crows, OUT / "cyclic_sieving.parquet")
    # ---- matrix groups, permutations by length, geometry sizes
    mrows = []
    for q in (2, 3, 4, 5, 7, 8, 9):
        for n in (1, 2, 3, 4):
            formula = q ** (n * (n - 1) // 2) * (q - 1) ** n * ev(qfactorial(n), q)
            product = math.prod(q ** n - q ** i for i in range(n))
            brute = gl_brute(q, n) if q ** (n * n) <= 20_000 else None
            mrows.append({"q": q, "n": n, "order_from_q_factorial": formula, "order_by_product": product, "order_by_counting": brute})
    write(mrows, OUT / "matrix_groups.parquet")
    gl = {(m["q"], m["n"]): m["order_from_q_factorial"] for m in mrows}
    jrows = []
    for g in pq.read_table("data/combinatorics/geometries.parquet").to_pylist():
        q = g["q"]
        e = Field(q).e
        if g["kind"] == "projective plane":
            want, pts, lines = e * gl[(q, 3)] // (q - 1), ev(gaussian(3, 1), q), ev(gaussian(3, 2), q)
        elif g["kind"] == "affine plane":
            want, pts, lines = e * q * q * gl[(q, 2)], q * q, q * q + q
        else:
            want, pts, lines = e * gl[(q, 4)] // (q - 1), ev(gaussian(4, 1), q), ev(gaussian(4, 2), q)
        jrows.append({"geometry": g["geometry"], "symmetries_stop5": g["symmetries"], "symmetries_from_q_factorial": want,
                      "points_stop5": g["v"], "points_gaussian": pts, "lines_stop5": g["b"], "lines_gaussian": lines})
    write(jrows, OUT / "geometry_join.parquet")
    lens = {c["group"]: c["length_counts"] for c in pq.read_table("data/combinatorics/coxeter_statistics.parquet").to_pylist()}
    lrows = [{"n": n, "q_factorial": qfactorial(n), "stop5_length_counts": lens.get(f"A{n - 1}")} for n in range(2, 10)]
    write(lrows, OUT / "q_factorials.parquet")
    # ---- Gegenbauer polynomials, exactly
    used = {(u["sphere_dim"], u["degree"]): u["harmonics"] for u in pq.read_table("data/summability/harmonic_dimensions_used.parquet").to_pylist()}
    s3 = {(s["sphere_dim"], s["degree"]): s["harmonic_by_rank"] for s in pq.read_table("data/harmonic/sphere_harmonics.parquet").to_pylist()}
    prow = []
    theta = np.linspace(0.05, 3.09, 60)
    for n in SPHERES:
        G = gegenbauer(n, KMAX)
        for k, p in enumerate(G):
            d1, d2 = deriv(p), deriv(deriv(p))
            ode = trim(padd(padd(pmul([Fraction(1), Fraction(0), Fraction(-1)], d2), [-n * c for c in pmul([Fraction(0), Fraction(1)], d1)]),
                            [k * (k + n - 1) * c for c in p]))
            norm = integrate(n, pmul(p, p))
            harmonics = binom(n + k, n) - binom(n + k - 2, n)
            vals = np.array([float(sum(c * math.cos(t) ** i for i, c in enumerate(p))) for t in theta])
            special = None
            if n == 1:
                special = bool(np.abs(vals - np.cos(k * theta)).max() < 1e-9)
            elif n == 3:
                special = bool(np.abs(vals - np.sin((k + 1) * theta) / ((k + 1) * np.sin(theta))).max() < 1e-9)
            elif n == 2:
                r = [Fraction(1)]
                for _ in range(k):
                    r = pmul(r, [Fraction(-1), Fraction(0), Fraction(1)])
                for _ in range(k):
                    r = deriv(r)
                special = trim([c / (2 ** k * math.factorial(k)) for c in r]) == p
            prow.append({"sphere_dim": n, "degree": k, "coefficients": [str(c) for c in p],
                         "hypergeometric_ok": hypergeometric(n, k) == p, "equation_ok": ode == [Fraction(0)],
                         "eigenvalue": k * (k + n - 1), "norm_num": norm.numerator, "norm_den": norm.denominator,
                         "harmonics": harmonics, "harmonics_stop4": used.get((n, k)), "harmonics_stop3": s3.get((n, k)),
                         "norm_is_one_over_harmonics": norm == Fraction(1, harmonics),
                         "orthogonal_to_lower": all(integrate(n, pmul(p, G[j])) == 0 for j in range(k)),
                         "classical_form_ok": special})
    write(prow, OUT / "gegenbauer.parquet")
    # ---- sphere constants
    crow = []
    for n in range(0, 21):
        area = 2 * math.pi ** ((n + 1) / 2) / math.gamma((n + 1) / 2)
        ratio = area / (2 * math.pi ** (n / 2) / math.gamma(n / 2)) if n >= 1 else None
        crow.append({"n": n, "area_of_unit_n_sphere": area, "volume_of_unit_ball_in_dimension_n": math.pi ** (n / 2) / math.gamma(n / 2 + 1),
                     "area_ratio_to_previous": ratio,
                     "one_over_stop4_constant": (1.0 / float(measure(n, np.array([math.pi / 2]))[0])) if n >= 1 else None})
    write(crow, OUT / "sphere_constants.parquet")
    log = {"gaussian": len(grows), "subspace_rows": len(srows), "identity_rows": len(irows), "sieving_rows": len(crows), "gegenbauer": len(prow)}
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log))


if __name__ == "__main__":
    main()
