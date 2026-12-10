"""Number theory tools for stop 7: short vectors of lattices, binary quadratic forms, general finite
fields, Singer and Paley difference sets, partitions. Whole-number arithmetic except where noted.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction
from functools import lru_cache

import numpy as np


# ---------------------------------------------------------------- small arithmetic
def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


def prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def euler_phi(n):
    for p in prime_factors(n):
        n = n // p * (p - 1)
    return n


def moebius(n):
    out = 1
    for p in prime_factors(n):
        if n % (p * p) == 0:
            return 0
        out = -out
    return out


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


# ---------------------------------------------------------------- lattices
def short_vectors(G, scale, bound):
    """Count lattice vectors by squared length, for the lattice with Gram matrix G / scale (G whole numbers).
    Returns {numerator of squared length: count} for squared lengths <= bound (the zero vector included).
    The search bounds are floating point with a margin; every length recorded is computed exactly."""
    n = len(G)
    Gi = [[int(x) for x in row] for row in G]
    R = np.linalg.cholesky(np.array(Gi, dtype=float) / scale).T
    d2 = (np.diag(R) ** 2).tolist()
    q = (R / np.diag(R)[:, None]).tolist()
    counts, x, top = {}, [0] * n, bound * scale

    def rec(i, rem):
        c = -sum(q[i][j] * x[j] for j in range(i + 1, n))
        r = math.sqrt(max(rem, 0.0) / d2[i]) + 1e-9
        for xi in range(math.ceil(c - r), math.floor(c + r) + 1):
            x[i] = xi
            rem2 = rem - d2[i] * (xi - c) ** 2
            if rem2 < -1e-9:
                continue
            if i == 0:
                nrm = sum(x[a] * Gi[a][b] * x[b] for a in range(n) for b in range(n))
                if nrm <= top:
                    counts[nrm] = counts.get(nrm, 0) + 1
            else:
                rec(i - 1, rem2)
        x[i] = 0

    rec(n - 1, bound + 1e-9)
    return counts


def adjugate(G):
    """(adj, det) with G^-1 = adj / det, exactly."""
    from atlas.lie import det, inverse
    d = det(G)
    inv = inverse(G)
    return [[int(x * d) for x in row] for row in inv], d


# ---------------------------------------------------------------- binary quadratic forms
def reduced_forms(D):
    """Reduced primitive positive definite forms a x^2 + b xy + c y^2 with b^2 - 4ac = -D."""
    out = []
    a = 1
    while 3 * a * a <= D:
        for b in range(-a + 1, a + 1):
            if (b * b + D) % (4 * a) == 0:
                c = (b * b + D) // (4 * a)
                if c >= a and not (a == c and b < 0) and math.gcd(a, math.gcd(abs(b), c)) == 1:
                    out.append((a, b, c))
        a += 1
    return out


def is_fundamental(D):
    """Is -D a fundamental discriminant?"""
    if D % 4 == 3:
        return moebius(D) != 0
    if D % 4 == 0:
        m = D // 4
        return m % 4 in (1, 2) and moebius(m) != 0
    return False


# ---------------------------------------------------------------- finite fields of any prime-power order
class GF:
    """GF(p^e): elements 0..q-1 as base-p digit vectors (lowest first); the modulus is found by trial division."""

    def __init__(self, p, e):
        self.p, self.e, self.q = p, e, p ** e
        q = self.q
        self.modulus = self._irreducible() if e > 1 else None
        digits = np.array([[(x // p ** i) % p for i in range(e)] for x in range(q)], dtype=np.int64)
        weights = np.array([p ** i for i in range(e)], dtype=np.int64)
        self.add = ((digits[:, None, :] + digits[None, :, :]) % p) @ weights
        # multiplication by x^i as a matrix on digit vectors
        mats = []
        for i in range(e):
            cols = []
            for j in range(e):
                v = [0] * (2 * e)
                v[i + j] = 1
                cols.append(self._reduce(v))
            mats.append(np.array(cols, dtype=np.int64).T)             # (e, e): column j = x^i * x^j
        self.mul = np.zeros((q, q), dtype=np.int64)
        for b in range(q):
            acc = np.zeros((q, e), dtype=np.int64)
            for i in range(e):
                if digits[b, i]:
                    acc += digits[b, i] * (digits @ mats[i].T)
            self.mul[:, b] = (acc % p) @ weights

    def _reduce(self, v):
        p, e = self.p, self.e
        v = list(v)
        for k in range(len(v) - 1, e - 1, -1):
            c = v[k] % p
            if c:
                v[k] = 0
                for i, m in enumerate(self.modulus):
                    v[k - e + i] = (v[k - e + i] - c * m) % p
        return [x % p for x in v[:e]]

    def _irreducible(self):
        p, e = self.p, self.e

        def divides(g, f):                                           # monic g divides f, over GF(p)
            f = list(f)
            dg = len(g) - 1
            for k in range(len(f) - 1, dg - 1, -1):
                c = f[k] % p
                if c:
                    for i in range(dg + 1):
                        f[k - dg + i] = (f[k - dg + i] - c * g[i]) % p
            return not any(x % p for x in f[:dg])

        small = [list(c) + [1] for d in range(1, e // 2 + 1) for c in itertools.product(range(p), repeat=d)]
        for coeffs in itertools.product(range(p), repeat=e):
            f = list(coeffs) + [1]
            if coeffs[0] and not any(divides(g, f) for g in small):
                return list(coeffs)
        raise RuntimeError("no irreducible polynomial found")

    def power(self, a, k):
        out = 1
        while k:
            if k & 1:
                out = int(self.mul[out, a])
            a = int(self.mul[a, a])
            k >>= 1
        return out

    def primitive_element(self):
        n = self.q - 1
        for g in range(2, self.q):
            if all(self.power(g, n // r) != 1 for r in prime_factors(n)):
                return g
        return 1


def singer_difference_set(q):
    """From GF(q^3): the exponents i (mod q^2+q+1) with g^i in the plane spanned by 1 and g over GF(q)."""
    p, e = prime_factors(q)[0], round(math.log(q, prime_factors(q)[0]))
    K = GF(p, 3 * e)
    g = K.primitive_element()
    v = q * q + q + 1
    sub = [x for x in range(K.q) if K.power(x, q) == x]               # the subfield with q elements
    assert len(sub) == q
    log, x = {}, 1
    for i in range(K.q - 1):
        log[x] = i
        x = int(K.mul[x, g])
    plane = {int(K.add[a, K.mul[b, g]]) for a in sub for b in sub} - {0}
    return sorted({log[x] % v for x in plane}), v


def difference_counts(D, v):
    """How often each non-zero residue mod v is a difference of two elements of D."""
    c = [0] * v
    for a in D:
        for b in D:
            if a != b:
                c[(a - b) % v] += 1
    return c[1:]


# ---------------------------------------------------------------- polynomials over a field given by tables
def irreducible_counts(F, dmax):
    """Number of monic irreducible polynomials of each degree 1..dmax over the field F (add and mul tables),
    by removing every product of two monic polynomials of lower degree."""
    q = F.q

    def pmul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    out[i + j] = int(F.add[out[i + j], F.mul[x, y]])
        return tuple(out)

    monic = lambda d: [tuple(c) + (1,) for c in itertools.product(range(q), repeat=d)]
    irr, counts = {}, []
    for d in range(1, dmax + 1):
        red = set()
        for i in range(1, d // 2 + 1):
            for a in irr[i]:
                for b in monic(d - i):
                    red.add(pmul(a, b))
        counts.append(q ** d - len(red))
        if d <= dmax // 2:
            irr[d] = [f for f in monic(d) if f not in red]
    return counts


def necklace(q, d):
    return sum(moebius(d // e) * q ** e for e in divisors(d)) // d


# ---------------------------------------------------------------- partitions
def partition_numbers(N):
    """p(0..N) by Euler's pentagonal number recurrence."""
    p = [1] + [0] * N
    for n in range(1, N + 1):
        total, k = 0, 1
        while True:
            g1, g2 = k * (3 * k - 1) // 2, k * (3 * k + 1) // 2
            if g1 > n:
                break
            sign = 1 if k % 2 else -1
            total += sign * p[n - g1]
            if g2 <= n:
                total += sign * p[n - g2]
            k += 1
        p[n] = total
    return p


def count_with_parts(N, allowed, distinct=False):
    """Number of partitions of 0..N into parts satisfying `allowed(part)`; each part at most once if distinct."""
    ways = [1] + [0] * N
    for part in range(1, N + 1):
        if not allowed(part):
            continue
        if distinct:
            for n in range(N, part - 1, -1):
                ways[n] += ways[n - part]
        else:
            for n in range(part, N + 1):
                ways[n] += ways[n - part]
    return ways


def gap_partitions(N, smallest):
    """Number of partitions of 0..N into parts >= smallest whose parts differ by at least 2."""
    @lru_cache(maxsize=None)
    def f(n, m):
        if n == 0:
            return 1
        return sum(f(n - j, j + 2) for j in range(m, n + 1))
    return [f(n, smallest) for n in range(N + 1)]


def hardy_ramanujan(n):
    return math.exp(math.pi * math.sqrt(2 * n / 3)) / (4 * n * math.sqrt(3))
