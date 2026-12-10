"""Tools for stop 15: group algebras and their blocks, lattices of quaternions with coordinates in Q(sqrt 5),
Clifford algebras from matrices, Hecke algebras and Kazhdan-Lusztig polynomials, Hilbert symbols.
"""
from __future__ import annotations

import itertools
import math
from collections import deque
from fractions import Fraction

import numpy as np

from atlas.numtheory import is_prime, prime_factors
from atlas.rings import _COORDS


# ---------------------------------------------------------------- group algebras
def left_matrix(T, x):
    """The matrix of left multiplication by the group-algebra element x (a vector over the group elements)."""
    n = len(T)
    L = np.zeros((n, n), dtype=complex)
    for k in range(n):
        L[T[:, k], k] = x
    return L


def central_idempotents(T, cls, X, inv):
    """e_chi = chi(1)/|G| * sum chi(g^-1) g, one row per irreducible character."""
    n = len(T)
    out = []
    for chi in X:
        d = chi[cls[_identity(T)]].real
        out.append(np.array([d / n * chi[cls[inv[g]]] for g in range(n)]))
    return out


def _identity(T):
    return next(e for e in range(len(T)) if (T[e] == np.arange(len(T))).all())


def indicators(T, cls, X):
    """Frobenius-Schur indicators: the mean of chi(g^2); +1 real, 0 complex, -1 quaternionic."""
    n = len(T)
    sq = [cls[int(T[g, g])] for g in range(n)]
    vals = [sum(chi[c] for c in sq) / n for chi in X]
    return [int(round(v.real)) for v in vals], max(abs(v - round(v.real)) for v in vals)


# ---------------------------------------------------------------- quaternions with coordinates (m + n sqrt 5) / 4
def exact_quaternion(q):
    """A quaternion from the 600-cell as 8 whole numbers (m0, n0, .., m3, n3): 4q = (m_i + n_i sqrt 5)."""
    out = []
    for x in q:
        out += list(next(v for k, v in _COORDS.items() if abs(k - float(x)) < 1e-9))
    return tuple(out)


def _mul5(a, b):
    return (a[0] * b[0] + 5 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def qmul_exact(u, v):
    """Product of two quaternions in the (m, n)/4 form; the result in the same form (an error if it leaves it)."""
    a = [(u[2 * i], u[2 * i + 1]) for i in range(4)]
    b = [(v[2 * i], v[2 * i + 1]) for i in range(4)]
    add = lambda *xs: (sum(x[0] for x in xs), sum(x[1] for x in xs))
    neg = lambda x: (-x[0], -x[1])
    m = _mul5
    c = [add(m(a[0], b[0]), neg(m(a[1], b[1])), neg(m(a[2], b[2])), neg(m(a[3], b[3]))),
         add(m(a[0], b[1]), m(a[1], b[0]), m(a[2], b[3]), neg(m(a[3], b[2]))),
         add(m(a[0], b[2]), neg(m(a[1], b[3])), m(a[2], b[0]), m(a[3], b[1])),
         add(m(a[0], b[3]), m(a[1], b[2]), neg(m(a[2], b[1])), m(a[3], b[0]))]
    flat = [x for pair in c for x in pair]
    assert all(x % 4 == 0 for x in flat), "product leaves the quarter-integers"
    return tuple(x // 4 for x in flat)


def conjugate(u):
    return u[:2] + tuple(-x for x in u[2:])


def hermite_basis(vectors):
    """A basis (rows, echelon form) of the whole-number span of the given whole-number vectors."""
    rows = [list(v) for v in vectors if any(v)]
    width, basis = len(rows[0]), []
    for col in range(width):
        nz = [r for r in rows if r[col]]
        if not nz:
            continue
        while len(nz) > 1:                                           # Euclid down the column
            nz.sort(key=lambda r: abs(r[col]))
            p = nz[0]
            for r in nz[1:]:
                k = r[col] // p[col]
                for i in range(width):
                    r[i] -= k * p[i]
            nz = [r for r in nz if r[col]]
        p = nz[0]
        if p[col] < 0:
            p[:] = [-x for x in p]
        basis.append(list(p))
        rows = [r for r in rows if r is not p and any(r)]
    return basis


def lattice_coordinates(basis, v):
    """Whole-number coordinates of v in the echelon basis, or None if v is not in the lattice."""
    v, out = list(v), []
    for b in basis:
        col = next(i for i, x in enumerate(b) if x)
        if v[col] % b[col]:
            return None
        k = v[col] // b[col]
        out.append(k)
        v = [x - k * y for x, y in zip(v, b)]
    return out if not any(v) else None


def gram(basis, form):
    return [[form(u, v) for v in basis] for u in basis]


def form_trace_norm(u, v):
    """16 * Tr of Re(u conj(v)) summed coordinatewise: whole numbers; (u, u) = 8 * Tr(N(u))."""
    return sum(u[2 * i] * v[2 * i] + 5 * u[2 * i + 1] * v[2 * i + 1] for i in range(4))


def form_twisted(u, v):
    """8 * E(2 Re(u conj(v))) with E(a + b sqrt 5) = a + b."""
    return sum(u[2 * i] * v[2 * i] + 5 * u[2 * i + 1] * v[2 * i + 1] + u[2 * i] * v[2 * i + 1] + u[2 * i + 1] * v[2 * i] for i in range(4))


def form_reduced_trace(u, v):
    """Tr_{K/Q} of the reduced trace of the product u v (no conjugation), as a fraction."""
    p = qmul_exact_unchecked(u, v)
    return Fraction(2 * 2 * p[0], 16)                               # trd = 2 Re; Tr(a + b sqrt 5) = 2a; scale 16


def form_reduced_trace_rational(u, v):
    """The reduced trace of the product u v for quaternions with rational coordinates (no field trace)."""
    p = qmul_exact_unchecked(u, v)
    assert p[1] == 0
    return Fraction(2 * p[0], 16)


def qmul_exact_unchecked(u, v):
    """16 * (u v) coordinates: the product of the two quadrupled quaternions, not rescaled."""
    a = [(u[2 * i], u[2 * i + 1]) for i in range(4)]
    b = [(v[2 * i], v[2 * i + 1]) for i in range(4)]
    m = _mul5
    re = [m(a[0], b[0]), m(a[1], b[1]), m(a[2], b[2]), m(a[3], b[3])]
    return (re[0][0] - re[1][0] - re[2][0] - re[3][0], re[0][1] - re[1][1] - re[2][1] - re[3][1])


def exact_det(M):
    """Determinant of a square matrix of fractions or whole numbers."""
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
            f = A[r][c] / A[c][c]
            if f:
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return det


def simple_roots(vectors, form):
    """From a root system given as vectors: the positive roots for a generic direction that are not sums of two
    positive roots, and their matrix of inner products."""
    weights = [1, 3, 10, 31, 97, 311, 1009, 3001][:len(vectors[0])]
    height = lambda v: sum(w * x for w, x in zip(weights, v))
    assert all(height(v) for v in vectors)
    pos = [v for v in vectors if height(v) > 0]
    pset = set(pos)
    simple = [v for v in pos if not any(tuple(x - y for x, y in zip(v, u)) in pset for u in pos)]
    return simple, [[form(u, v) for v in simple] for u in simple]


# ---------------------------------------------------------------- Coxeter groups as permutations, Hecke algebras, KL polynomials
class CoxeterGroup:
    """A finite Coxeter group from its generators as permutations of some set (faithful).
    elements[i] = permutation tuple; length[i]; right[s][i] = index of (element i)(generator s); left[s][i] likewise."""

    def __init__(self, gens):
        gens = [tuple(int(x) for x in g) for g in gens]
        self.n_gens = len(gens)
        ident = tuple(range(len(gens[0])))
        self.elements, self.index, self.length = [ident], {ident: 0}, [0]
        queue = deque([ident])
        while queue:
            w = queue.popleft()
            for s in gens:
                x = tuple(w[i] for i in s)                           # w then... (w s)(i) = w[s[i]]
                if x not in self.index:
                    self.index[x] = len(self.elements)
                    self.elements.append(x)
                    self.length.append(self.length[self.index[w]] + 1)
                    queue.append(x)
        self.order = len(self.elements)
        self.right = [[self.index[tuple(w[i] for i in s)] for w in self.elements] for s in gens]
        self.left = [[self.index[tuple(s[i] for i in w)] for w in self.elements] for s in gens]
        self.gens = gens

    def hecke_matrices(self, q):
        """Left multiplication by T_s on the basis T_w: T_s T_w = T_sw if sw is longer, else q T_sw + (q - 1) T_w."""
        mats = []
        for s in range(self.n_gens):
            M = np.zeros((self.order, self.order), dtype=np.int64)
            for w in range(self.order):
                sw = self.left[s][w]
                if self.length[sw] > self.length[w]:
                    M[sw, w] = 1
                else:
                    M[sw, w] = q
                    M[w, w] = q - 1
            mats.append(M)
        return mats

    def bruhat(self):
        """le[x][w]: x <= w in the Bruhat order."""
        n = self.order
        le = [[False] * n for _ in range(n)]
        for w in sorted(range(n), key=lambda i: self.length[i]):
            if self.length[w] == 0:
                le[w][w] = True
                continue
            s = next(t for t in range(self.n_gens) if self.length[self.right[t][w]] < self.length[w])
            v = self.right[s][w]
            for x in range(n):
                xs = self.right[s][x]
                le[x][w] = le[xs][v] if self.length[xs] < self.length[x] else le[x][v]
        return le

    def kazhdan_lusztig(self):
        """P[(x, w)] as lists of coefficients, for all x <= w."""
        n, L = self.order, self.length
        le = self.bruhat()
        P = {}
        add = lambda a, b, shift=0, c=1: [(a[i] if i < len(a) else 0) + c * (b[i - shift] if 0 <= i - shift < len(b) else 0)
                                           for i in range(max(len(a), len(b) + shift))]
        trim = lambda a: a[:max((i for i, c in enumerate(a) if c), default=-1) + 1]
        for w in sorted(range(n), key=lambda i: L[i]):
            if L[w] == 0:
                P[(w, w)] = [1]
                continue
            s = next(t for t in range(self.n_gens) if L[self.right[t][w]] < L[w])
            v = self.right[s][w]
            below = [x for x in range(n) if le[x][w]]
            mu_terms = []                                            # (z, mu(z, v)) with z < v, zs < z, mu != 0
            for z in range(n):
                if z != v and le[z][v] and L[self.right[s][z]] < L[z] and (L[v] - L[z]) % 2 == 1:
                    pz = P[(z, v)]
                    k = (L[v] - L[z] - 1) // 2
                    if k < len(pz) and pz[k]:
                        mu_terms.append((z, pz[k]))
            for x in below:                                          # first the x with xs < x
                xs = self.right[s][x]
                if L[xs] > L[x]:
                    continue
                poly = list(P.get((xs, v), []))
                poly = add(poly, P.get((x, v), []), shift=1)
                for z, m in mu_terms:
                    if le[x][z]:
                        poly = add(poly, P[(x, z)], shift=(L[w] - L[z]) // 2, c=-m)
                P[(x, w)] = trim(poly)
            for x in below:
                xs = self.right[s][x]
                if L[xs] > L[x]:
                    P[(x, w)] = P[(xs, w)]
        return P, le


def contains_pattern(w, pattern):
    """Does the permutation w (a tuple) contain the pattern (a tuple, e.g. (3, 4, 1, 2))?"""
    k = len(pattern)
    order = sorted(range(k), key=lambda i: pattern[i])
    for pos in itertools.combinations(range(len(w)), k):
        vals = [w[p] for p in pos]
        if sorted(range(k), key=lambda i: vals[i]) == order:
            return True
    return False


# ---------------------------------------------------------------- quaternion algebras over the rationals
def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def hilbert_symbol(a, b, p):
    """(a, b)_p for a prime p, or p = 0 for the real numbers."""
    if p == 0:
        return -1 if a < 0 and b < 0 else 1
    al = be = 0
    while a % p == 0:
        a, al = a // p, al + 1
    while b % p == 0:
        b, be = b // p, be + 1
    if p == 2:
        eps = lambda u: ((u - 1) // 2) % 2
        om = lambda u: ((u * u - 1) // 8) % 2
        return (-1) ** ((eps(a) * eps(b) + al * om(b) + be * om(a)) % 2)
    e = (al * be * ((p - 1) // 2)) % 2
    return (-1) ** e * legendre(a, p) ** be * legendre(b, p) ** al


def ramified_places(a, b):
    """The places where the quaternion algebra (a, b) over the rationals does not split (0 stands for infinity)."""
    primes = sorted(set([2] + prime_factors(abs(a)) + prime_factors(abs(b))))
    return [p for p in [0] + primes if hilbert_symbol(a, b, p) == -1]


def conic_solution(a, b, bound):
    """A whole-number solution (x, y, z), not all zero, of a x^2 + b y^2 = z^2 with entries up to `bound`, or None."""
    for x in range(bound + 1):
        for y in range(bound + 1):
            if x == 0 and y == 0:
                continue
            v = a * x * x + b * y * y
            if v >= 0:
                z = math.isqrt(v)
                if z * z == v:
                    return (x, y, z)
    return None
