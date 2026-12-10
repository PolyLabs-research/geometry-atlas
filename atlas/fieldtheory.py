"""Tools for stop 17: polynomials modulo primes and their factor degrees, exact whole-number polynomials
(discriminants, cyclotomic polynomials, Gauss's periods), small permutation groups.
"""
from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction

from atlas.numtheory import divisors, is_prime, prime_factors


# ---------------------------------------------------------------- polynomials modulo a prime (lists, lowest degree first)
def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def mul_mod(a, b, f, p):
    """a b modulo the monic polynomial f and the prime p."""
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    return rem_mod(out, f, p)


def rem_mod(a, f, p):
    a = [x % p for x in a]
    n = len(f) - 1
    for k in range(len(a) - 1, n - 1, -1):
        c = a[k]
        if c:
            for i in range(n + 1):
                a[k - n + i] = (a[k - n + i] - c * f[i]) % p
    return trim(a[:n])


def monic_mod(f, p):
    f = trim([x % p for x in f])
    if not f:
        return f
    inv = pow(f[-1], -1, p)
    return [x * inv % p for x in f]


def gcd_mod(a, b, p):
    """The monic greatest common divisor modulo p."""
    a, b = monic_mod(a, p), monic_mod(b, p)
    while b:
        if len(b) == 1:
            return [1]
        a, b = b, monic_mod(rem_mod(a, b, p), p)
    return a


def div_exact_mod(a, g, p):
    """a / g for monic g dividing a, modulo p."""
    a = [x % p for x in a]
    n = len(g) - 1
    q = [0] * (len(a) - n)
    for k in range(len(a) - 1, n - 1, -1):
        c = a[k]
        q[k - n] = c
        if c:
            for i in range(n + 1):
                a[k - n + i] = (a[k - n + i] - c * g[i]) % p
    return q


def pow_mod(h, e, f, p):
    out, base = [1], h
    while e:
        if e & 1:
            out = mul_mod(out, base, f, p)
        base = mul_mod(base, base, f, p)
        e >>= 1
    return out


def squarefree_mod(f, p):
    df = trim([(k * c) % p for k, c in enumerate(f)][1:])
    return bool(df) and len(gcd_mod(f, df, p)) == 1


def factor_degrees(f, p):
    """Degrees of the irreducible factors of f modulo p (f monic with whole-number coefficients, square-free
    modulo p), in decreasing order."""
    f = monic_mod(f, p)
    degrees, i = [], 0
    x = [0, 1]
    h = rem_mod(x, f, p) if len(f) > 2 else [(-f[0]) % p]
    while len(f) - 1 >= 2 * (i + 1):
        i += 1
        h = pow_mod(h, p, f, p)
        diff = trim([(a - b) % p for a, b in itertools.zip_longest(h, x, fillvalue=0)])
        g = gcd_mod(f, diff, p) if diff else f
        if len(g) > 1:
            degrees += [i] * ((len(g) - 1) // i)
            f = div_exact_mod(f, g, p)
            if len(f) == 1:
                break
            h = rem_mod(h, f, p)
    if len(f) > 1:
        degrees.append(len(f) - 1)
    return tuple(sorted(degrees, reverse=True))


def subset_sums(degrees):
    s = {0}
    for d in degrees:
        s |= {x + d for x in s}
    return s


# ---------------------------------------------------------------- exact polynomials
def exact_det(M):
    A = [[Fraction(x) for x in row] for row in M]
    n, det = len(A), Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c]), None)
        if p is None:
            return Fraction(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            det = -det
        det *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c]:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return det


def discriminant(f):
    """The discriminant of a monic polynomial with whole-number coefficients (lowest first): a Sylvester determinant."""
    n = len(f) - 1
    df = [k * c for k, c in enumerate(f)][1:]
    hi, dhi = f[::-1], df[::-1]
    rows = [[0] * i + hi + [0] * (n - 2 - i) for i in range(n - 1)] + [[0] * i + dhi + [0] * (n - 1 - i) for i in range(n)]
    res = exact_det(rows)
    assert res.denominator == 1
    return (-1) ** (n * (n - 1) // 2) * int(res)


def is_square(n):
    return n >= 0 and math.isqrt(n) ** 2 == n


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def poly_div(a, b):
    """a / b for whole-number polynomials with b monic dividing a."""
    a = list(a)
    n = len(b) - 1
    q = [0] * (len(a) - n)
    for k in range(len(a) - 1, n - 1, -1):
        c = a[k]
        q[k - n] = c
        for i in range(n + 1):
            a[k - n + i] -= c * b[i]
    assert not any(a)
    return q


def cyclotomic(n, cache={}):
    if n not in cache:
        f = [-1] + [0] * (n - 1) + [1]
        for d in divisors(n):
            if d < n:
                f = poly_div(f, cyclotomic(d))
        cache[n] = f
    return cache[n]


def cosine_polynomial(n):
    """The polynomial whose roots are 2 cos(2 pi k / n), k prime to n (n >= 3), from the cyclotomic polynomial."""
    phi = cyclotomic(n)
    m = (len(phi) - 1) // 2
    assert phi == phi[::-1]
    dickson = [[2], [0, 1]]
    for k in range(2, m + 1):
        t = [0] + dickson[-1]
        dickson.append([a - b for a, b in itertools.zip_longest(t, dickson[-2], fillvalue=0)])
    out = [0] * (m + 1)
    out[0] = phi[m]
    for k in range(1, m + 1):
        for i, c in enumerate(dickson[k]):
            out[i] += phi[m + k] * c
    return out


def cosine_identity_holds(n):
    """Exactly: x^m Psi(x + 1/x) = (n-th cyclotomic polynomial), for Psi = cosine_polynomial(n) of degree m."""
    psi, phi = cosine_polynomial(n), cyclotomic(n)
    m = len(psi) - 1
    total, power = [0] * (2 * m + 1), [1]                            # power = (x^2 + 1)^k
    for k, c in enumerate(psi):
        for i, v in enumerate([0] * (m - k) + power):
            total[i] += c * v
        power = poly_mul(power, [1, 0, 1])
    return total == phi


def primitive_root(p):
    return next(g for g in range(2, p) if all(pow(g, (p - 1) // r, p) != 1 for r in prime_factors(p - 1))) if p > 2 else 1


def period_polynomial(p, e):
    """The polynomial of degree e whose roots are Gauss's periods (sums of p-th roots of unity over the cosets of the
    subgroup of index e in the units modulo p), as the characteristic polynomial of multiplication by one period.
    Returns (coefficients lowest first, the subgroup as a set)."""
    g = primitive_root(p)
    f = (p - 1) // e
    coset = {}
    for k in range(p - 1):
        coset[pow(g, k, p)] = k % e
    H = {x for x, k in coset.items() if k == 0}
    M = [[0] * e for _ in range(e)]
    for c, j in coset.items():
        s = (1 + c) % p
        if s == 0:
            for k in range(e):
                M[k][j] -= f
        else:
            M[coset[s]][j] += 1
    # Faddeev-LeVerrier with whole numbers: characteristic polynomial of M
    n = e
    coeffs = [1]
    N = [[int(i == j) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        MN = [[sum(M[i][t] * N[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        tr = sum(MN[i][i] for i in range(n))
        assert tr % k == 0
        c = -tr // k
        coeffs.append(c)
        N = [[MN[i][j] + (c if i == j else 0) for j in range(n)] for i in range(n)]
    return coeffs[::-1], H


# ---------------------------------------------------------------- permutation groups
def closure(gens):
    n = len(gens[0])
    ident = tuple(range(n))
    seen, frontier = {ident}, [ident]
    while frontier:
        nxt = []
        for w in frontier:
            for s in gens:
                x = tuple(w[i] for i in s)
                if x not in seen:
                    seen.add(x)
                    nxt.append(x)
        frontier = nxt
    return seen


def cycle_type(perm):
    seen, out = set(), []
    for i in range(len(perm)):
        if i not in seen:
            j, c = i, 0
            while j not in seen:
                seen.add(j)
                j = perm[j]
                c += 1
            out.append(c)
    return tuple(sorted(out, reverse=True))


def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    out = [0] * len(a)
    for i, x in enumerate(a):
        out[x] = i
    return tuple(out)


def derived_series(gens):
    """Orders of the group, its commutator subgroup, and so on, until the order stops falling."""
    orders = []
    while True:
        G = closure(gens)
        orders.append(len(G))
        comms = {compose(compose(a, b), compose(inverse(a), inverse(b))) for a in gens for b in gens}
        ident = tuple(range(len(gens[0])))
        comms.discard(ident)
        new = set(comms)                                             # close the commutators under conjugation by the generators
        frontier = list(comms)
        while frontier:
            nxt = []
            for c in frontier:
                for g in gens:
                    x = compose(compose(g, c), inverse(g))
                    if x not in new:
                        new.add(x)
                        nxt.append(x)
            frontier = nxt
        if not new:
            orders.append(1)
            return orders
        D = closure(sorted(new))
        if len(D) == len(G):
            return orders + [len(D)]
        gens = sorted(new)


def named_group(name, fano_lines=None):
    """Generators (as permutations of 0..n-1) for the groups used in stop 17."""
    sym = lambda n: [tuple([1, 0] + list(range(2, n))), tuple(list(range(1, n)) + [0])]
    def alt(n):                                                      # the 3-cycles (0 1 k)
        out = []
        for k in range(2, n):
            perm = list(range(n))
            perm[0], perm[1], perm[k] = 1, k, 0
            out.append(tuple(perm))
        return out

    affine = lambda m, mults: [tuple((x + 1) % m for x in range(m))] + [tuple((a * x) % m for x in range(m)) for a in mults]
    table = {"S3": sym(3), "S4": sym(4), "S5": sym(5), "S6": sym(6), "S7": sym(7), "A4": alt(4), "A5": alt(5),
             "C3": affine(3, []), "C4": affine(4, []), "C5": affine(5, []), "C6": affine(6, []), "C7": affine(7, []),
             "D4": affine(4, [3]), "D5": affine(5, [4]), "D6": affine(6, [5]), "F20": affine(5, [2]), "F42": affine(7, [3]),
             "V4": [(1, 0, 3, 2), (2, 3, 0, 1)]}
    if name == "PSL(2,7)":
        lines = {frozenset(l) for l in fano_lines}
        return [p for p in itertools.permutations(range(7)) if {frozenset(p[i] for i in l) for l in lines} == lines]
    return table[name]
