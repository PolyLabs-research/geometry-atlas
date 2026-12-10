"""Tools for stop 9: Witt groups over small finite fields, K2 of finite fields by Steinberg symbols,
explicit Clifford modules and their restriction maps, and the composition of binary quadratic forms.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

from atlas.combinat import Field
from atlas.numtheory import prime_factors


# ---------------------------------------------------------------- Witt groups
def witt_group(q):
    """The Witt group of quadratic forms over GF(q), q odd, from brute-force facts about diagonal forms."""
    F = Field(q)
    add, mul, neg = F.add, F.mul, F.neg
    squares = {int(mul[x, x]) for x in range(1, q)}
    eps = next(x for x in range(1, q) if x not in squares)
    Q = lambda a, x: _sum(add, (mul[ai, mul[xi, xi]] for ai, xi in zip(a, x)))
    B = lambda a, x, y: _sum(add, (mul[ai, mul[xi, yi]] for ai, xi, yi in zip(a, x, y)))

    def isotropic(a):                                # isotropic vectors, one per line (first non-zero coordinate 1)
        out = []
        for x in itertools.product(range(q), repeat=len(a)):
            if any(x) and next(c for c in x if c) == 1 and Q(a, x) == 0:
                out.append(x)
        return out

    def hyperbolic(a):                               # a totally isotropic subspace of half the dimension exists
        n = len(a)
        if n == 0:
            return True
        iso = isotropic(a)
        if n == 2:
            return bool(iso)
        if n == 4:
            return any(B(a, v, w) == 0 for i, v in enumerate(iso) for w in iso[i + 1:])
        raise ValueError("only dimensions 0, 2, 4 are decided here")

    minus = lambda a: tuple(int(neg[c]) for c in a)
    reps = {"0": (), "<1>": (1,), "<e>": (eps,), "<1,-e>": (1, int(neg[eps]))}
    anisotropic = all(not isotropic(a) for a in reps.values() if a)
    three = all(bool(isotropic(a)) for a in itertools.product((1, eps), repeat=3))

    def equivalent_binary(a, c):                     # an invertible T with T^t diag(a) T = diag(c)
        for t11, t12, t21, t22 in itertools.product(range(q), repeat=4):
            if add[mul[t11, t22], neg[mul[t12, t21]]] == 0:
                continue
            if (Q(a, (t11, t21)) == c[0] and Q(a, (t12, t22)) == c[1] and B(a, (t11, t21), (t12, t22)) == 0):
                return True
        return False

    binary = [a for a in itertools.product((1, eps), repeat=2) if not isotropic(a)]
    binary_all_equivalent = all(equivalent_binary(a, reps["<1,-e>"]) for a in binary)

    def classify(a):
        hits = [name for name, psi in reps.items() if (len(a) + len(psi)) % 2 == 0 and len(a) + len(psi) <= 4
                and hyperbolic(tuple(a) + minus(psi))]
        return hits

    names = list(reps)
    table, well_defined = {}, True
    for x in names:
        for y in names:
            hits = classify(reps[x] + reps[y])
            well_defined &= len(hits) == 1
            table[(x, y)] = hits[0] if hits else None
    def order(x):
        k, cur = 1, x
        while cur != "0":
            cur = table[(cur, x)]
            k += 1
        return k
    orders = {x: order(x) for x in names}
    return {"q": q, "non_square": eps, "minus_one_is_square": int(neg[1]) in squares, "representatives_anisotropic": anisotropic,
            "three_variable_forms_all_have_zero": three, "binary_anisotropic_forms": len(binary),
            "binary_anisotropic_all_equivalent": binary_all_equivalent, "sum_well_defined": well_defined,
            "table": {f"{x} + {y}": table[(x, y)] for x in names for y in names}, "orders": orders,
            "structure": "Z4" if 4 in orders.values() else "Z2xZ2"}


def _sum(add, terms):
    s = 0
    for t in terms:
        s = int(add[s, t])
    return s


# ---------------------------------------------------------------- K2 by Steinberg symbols
def k2_order(q):
    """Order of K2(GF(q)): the units are cyclic with generator g, so the symbols {g^i, g^j} = i*j times {g, g};
    the relations {a, 1 - a} = 0 leave a cyclic group of order gcd(q - 1, all i*j with g^i + g^j = 1)."""
    if all(q % d for d in range(2, math.isqrt(q) + 1)):
        mul = lambda a, b: a * b % q
        one_minus = lambda a: (1 - a) % q
    else:
        F = Field(q)
        mul = lambda a, b: int(F.mul[a, b])
        one_minus = lambda a: int(F.add[1, F.neg[a]])
    def order(a):
        k, x = 1, a
        while x != 1:
            x = mul(x, a)
            k += 1
        return k
    if q == 2:
        return 1, 1
    g = next(a for a in range(2, q) if order(a) == q - 1)
    log, x = {}, 1
    for i in range(q - 1):
        log[x] = i
        x = mul(x, g)
    G = q - 1
    for a in range(2, q):                               # every a other than 0 and 1; then 1 - a is also neither
        G = math.gcd(G, log[a] * log[one_minus(a)])
    return G, g


# ---------------------------------------------------------------- real Clifford modules as matrices
def sign_mul(I, J, eps):
    """e_I e_J = sign * e_(I xor J), for generators with e_i^2 = eps that anticommute."""
    cnt, j = 0, J
    while j:
        b = (j & -j).bit_length() - 1
        cnt += bin(I >> (b + 1)).count("1")
        j &= j - 1
    return (-1) ** cnt * eps ** bin(I & J).count("1")


def real_module(n, eps=-1):
    """Matrices of the n generators on a smallest left ideal of the real Clifford algebra.

    A largest family of commuting monomials that square to +1 gives an idempotent f; the ideal is spanned by
    e_R f for R running over the monomials modulo the family, and each generator permutes these up to sign."""
    family, span = [], {0}
    for g in range(1, 2 ** n):
        m = bin(g).count("1")
        if g not in span and (-1) ** (m * (m - 1) // 2) * eps ** m == 1 and \
                all((bin(g).count("1") * bin(h).count("1") - bin(g & h).count("1")) % 2 == 0 for h in family):
            family.append(g)
            span |= {s ^ g for s in span}
    sub = {0: 1}                                        # mask -> sign s with (product of generators) = s * e_mask
    for g in family:
        sub.update({m ^ g: s * sign_mul(m, g, eps) for m, s in list(sub.items())})
    rep = lambda M: min(M ^ m for m in sub)
    basis = sorted({rep(M) for M in range(2 ** n)})
    idx = {R: i for i, R in enumerate(basis)}
    d = len(basis)
    mats = []
    for j in range(n):
        E = np.zeros((d, d), dtype=np.int64)
        J = 1 << j
        for R in basis:
            tau = sign_mul(J, R, eps)
            M = J ^ R
            R2 = rep(M)
            m = M ^ R2
            E[idx[R2], idx[R]] = tau * sign_mul(R2, m, eps) * sub[m]
        mats.append(E)
    return mats, d


def relations_hold(mats, eps):
    d = len(mats[0]) if mats else 1
    I = np.eye(d, dtype=np.int64)
    return all(np.array_equal(a @ a, eps * I) for a in mats) and \
        all(np.array_equal(a @ b, -(b @ a)) for i, a in enumerate(mats) for b in mats[i + 1:])


def volume(mats, m):
    d = len(mats[0]) if mats else 1
    w = np.eye(d, dtype=mats[0].dtype if mats else np.int64)
    for a in mats[:m]:
        w = w @ a
    return w


def cokernel_name(R, smith):
    """Name of Z^rows / image(R) from the Smith normal form."""
    rows = len(R)
    diag = smith(R)
    parts = [f"Z{x}" for x in diag if x > 1] + ["Z"] * (rows - len(diag))
    return " + ".join(parts) if parts else "0"


def complex_gammas(n):
    """Complex matrices g_1..g_n with g_i g_j + g_j g_i = 2 delta_ij, of size 2^floor(n/2) (one of the two
    choices when n is odd), and the chirality matrix of the first 2*floor(n/2) of them."""
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    m = n // 2
    def kron(parts):
        out = np.eye(1, dtype=complex)
        for p in parts:
            out = np.kron(out, p)
        return out
    gs = []
    for j in range(m):
        gs.append(kron([s3] * j + [s1] + [np.eye(2)] * (m - j - 1)))
        gs.append(kron([s3] * j + [s2] + [np.eye(2)] * (m - j - 1)))
    chir = kron([s3] * m)
    if n % 2:
        gs.append(chir)
    return gs, chir


# ---------------------------------------------------------------- composition of binary quadratic forms
def xgcd(a, b):
    """(g, u, v) with u*a + v*b = g = gcd(a, b)."""
    u0, v0, u1, v1 = 1, 0, 0, 1
    while b:
        q = a // b
        a, b = b, a - q * b
        u0, u1 = u1, u0 - q * u1
        v0, v1 = v1, v0 - q * v1
    return (a, u0, v0) if a >= 0 else (-a, -u0, -v0)


def reduce_form(a, b, c):
    while True:
        if not (-a < b <= a):
            b2 = (b + a) % (2 * a) - a
            if b2 == -a:
                b2 = a
            c = c - (b - b2) // (2 * a) * (b + b2) // 2
            b = b2
        if a > c:
            a, b, c = c, -b, a
            continue
        if a == c and b < 0:
            b = -b
        return a, b, c


def compose(f1, f2, D):
    """Composition of two primitive positive definite forms of discriminant -D (Cohen, Algorithm 5.4.7), reduced."""
    if f1[0] > f2[0]:
        f1, f2 = f2, f1
    a1, b1, c1 = f1
    a2, b2, c2 = f2
    s = (b1 + b2) // 2
    n = b2 - s
    if a2 % a1 == 0:
        y1, d = 0, a1
    else:
        d, u, v = xgcd(a2, a1)
        y1 = u
    if s % d == 0:
        y2, x2, d1 = -1, 0, d
    else:
        d1, u, v = xgcd(s, d)
        x2, y2 = u, -v
    v1, v2 = a1 // d1, a2 // d1
    r = (y1 * y2 * n - x2 * c2) % v1
    b3 = b2 + 2 * v2 * r
    a3 = v1 * v2
    num = b3 * b3 + D
    assert num % (4 * a3) == 0, "composition left the discriminant"
    return reduce_form(a3, b3, num // (4 * a3))


def class_group(D, forms):
    """Group table of the reduced forms of discriminant -D under composition, its axioms, and its structure."""
    forms = [tuple(f) for f in forms]
    idx = {f: i for i, f in enumerate(forms)}
    h = len(forms)
    closed, T = True, np.zeros((h, h), dtype=np.int64)
    for i, f in enumerate(forms):
        for j, g in enumerate(forms):
            k = idx.get(compose(f, g, D))
            if k is None:
                closed = False
                k = 0
            T[i, j] = k
    e = next(i for i, f in enumerate(forms) if f[0] == 1)
    identity = bool((T[e] == np.arange(h)).all() and (T[:, e] == np.arange(h)).all())
    commutative = bool((T == T.T).all())
    ar = np.arange(h)
    associative = bool((T[T[:, :, None], ar[None, None, :]] == T[ar[:, None, None], T[None, :, :]]).all())   # (i j) k = i (j k)
    inverses = all(idx.get((a, -b, c) if (b != a and a != c and b != 0) else (a, b, c)) is not None and
                   T[i, idx[(a, -b, c) if (b != a and a != c and b != 0) else (a, b, c)]] == e for i, (a, b, c) in enumerate(forms))
    def power(i, k):
        out = e
        for _ in range(k):
            out = int(T[out, i])
        return out
    factors = {}
    for p in prime_factors(h):
        prev, exps, j = 1, [], 1
        while True:
            nj = sum(1 for i in range(h) if power(i, p ** j) == e)
            r = round(math.log(nj / prev, p))
            if r == 0:
                break
            exps.append(r)                              # number of cyclic factors of order at least p^j
            prev, j = nj, j + 1
        parts = [sum(1 for r in exps if r > i) for i in range(exps[0])] if exps else []
        factors[p] = sorted(parts, reverse=True)        # exponents e_1 >= e_2 >= ...
    width = max((len(v) for v in factors.values()), default=0)
    inv = sorted(math.prod(p ** v[i] for p, v in factors.items() if i < len(v)) for i in range(width))
    return {"closed": closed, "identity": identity, "commutative": commutative, "associative": associative, "inverses": bool(inverses),
            "invariant_factors": inv}
