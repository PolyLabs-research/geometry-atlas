"""Tools for stop 14: linear algebra modulo a prime, invariant polynomials of groups of quaternions,
face rings, functions on orbits, Groebner bases, Hochster's formula.
"""
from __future__ import annotations

import itertools
import math
from collections import defaultdict
from fractions import Fraction

import numpy as np

from atlas.numtheory import is_prime
from atlas.topology import rank_mod2

SQRT5 = 5 ** 0.5


# ---------------------------------------------------------------- linear algebra modulo a prime (p below 2^30)
def rref_mod(M, p):
    """Reduced row echelon form modulo p. Returns (the non-zero rows, their pivot columns)."""
    A = np.array(M, dtype=np.int64) % p
    if A.size == 0:
        return A.reshape(0, A.shape[1] if A.ndim == 2 else 0), []
    rows, cols = A.shape
    pivots, r = [], 0
    for c in range(cols):
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        k = r + int(nz[0])
        if k != r:
            A[[r, k]] = A[[k, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        others = np.nonzero(A[:, c])[0]
        others = others[others != r]
        if others.size:
            A[others] = (A[others] - np.outer(A[others, c], A[r])) % p
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return A[:r], pivots


def rank_mod(M, p):
    M = np.array(M, dtype=np.int64)
    return 0 if M.size == 0 else len(rref_mod(M, p)[1])


def nullspace_mod(M, p):
    """A basis (rows) of the vectors v with M v = 0 modulo p."""
    M = np.array(M, dtype=np.int64) % p
    n = M.shape[1]
    R, piv = rref_mod(M, p)
    free = [c for c in range(n) if c not in piv]
    out = np.zeros((len(free), n), dtype=np.int64)
    for a, f in enumerate(free):
        out[a, f] = 1
        for r, c in enumerate(piv):
            out[a, c] = (-R[r, f]) % p
    return out


def sqrt_mod(a, p):
    """A square root of a modulo the odd prime p (Tonelli and Shanks); None if there is none."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    q, s = p - 1, 0
    while q % 2 == 0:
        q, s = q // 2, s + 1
    z = next(z for z in range(2, p) if pow(z, (p - 1) // 2, p) == p - 1)
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2, i = t2 * t2 % p, i + 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def primes_with_roots(start, count):
    """Primes p = 1 mod 20 above `start` (so that 5 and -1 are squares modulo p)."""
    out, n = [], start - start % 20 + 1
    while len(out) < count:
        n += 20
        if is_prime(n):
            out.append(n)
    return out


# ---------------------------------------------------------------- quaternions as 2 by 2 matrices modulo p
_COORDS = {0.0: (0, 0), 1.0: (4, 0), -1.0: (-4, 0), 0.5: (2, 0), -0.5: (-2, 0), (1 + SQRT5) / 4: (1, 1), -(1 + SQRT5) / 4: (-1, -1),
           (SQRT5 - 1) / 4: (-1, 1), -(SQRT5 - 1) / 4: (1, -1)}


def quaternion_matrix(q, p, s5, iota):
    """The quaternion a + bi + cj + dk as [[a + b iota, c + d iota], [-c + d iota, a - b iota]] modulo p, exactly:
    each coordinate is recognised as (m + n sqrt 5) / 4."""
    inv4 = pow(4, -1, p)
    vals = []
    for x in q:
        m, n = next(v for k, v in _COORDS.items() if abs(k - float(x)) < 1e-9)
        vals.append((m + n * s5) * inv4 % p)
    a, b, c, d = vals
    return [[(a + b * iota) % p, (c + d * iota) % p], [(-c + d * iota) % p, (a - b * iota) % p]]


def substitution_matrix(M, d, p):
    """The matrix (columns = images) of P(x, y) -> P(alpha x + beta y, gamma x + delta y) on forms of degree d;
    a form is its list of coefficients of x^(d-k) y^k, k = 0 .. d."""
    (al, be), (ga, de) = M
    pa, pc = [np.array([1], dtype=np.int64)], [np.array([1], dtype=np.int64)]
    for _ in range(d):
        pa.append(np.convolve(pa[-1], np.array([al, be], dtype=np.int64)) % p)
        pc.append(np.convolve(pc[-1], np.array([ga, de], dtype=np.int64)) % p)
    out = np.zeros((d + 1, d + 1), dtype=np.int64)
    for k in range(d + 1):
        out[:, k] = np.convolve(pa[d - k], pc[k]) % p
    return out


def invariant_forms(mats, d, p):
    """A basis (rows) of the forms of degree d fixed by all the given matrices."""
    eye = np.eye(d + 1, dtype=np.int64)
    return nullspace_mod(np.vstack([(substitution_matrix(M, d, p) - eye) % p for M in mats]), p)


def invariant_ring(mats, top, p):
    """Generators and relations of the ring of invariants, degree by degree up to `top`.
    Returns (generator degrees, per-degree rows: invariants, products of generators, their rank, new generators, relations)."""
    gens, rows = [], []                                              # gens: (degree, coefficient array)
    for n in range(1, top + 1):
        inv = invariant_forms(mats, n, p)
        prods, exps = [], []
        for e in _exponents([g[0] for g in gens], n):
            f = np.array([1], dtype=np.int64)
            for (deg, g), k in zip(gens, e):
                for _ in range(k):
                    f = np.convolve(f, g) % p
            prods.append(f)
            exps.append(e)
        r = rank_mod(np.array(prods), p) if prods else 0
        inside = rank_mod(np.vstack([inv] + prods), p) == len(inv) if prods and len(inv) else (not prods or r == 0)
        new = 0
        if len(inv) > r:                                             # choose invariants outside the span of the products
            have = np.array(prods, dtype=np.int64).reshape(len(prods), n + 1)
            for v in inv:
                if rank_mod(np.vstack([have, v[None, :]]), p) > len(rref_mod(have, p)[1]):
                    have = np.vstack([have, v[None, :]])
                    gens.append((n, v.copy()))
                    new += 1
        rows.append({"degree": n, "invariants": len(inv), "products_of_generators": len(prods), "rank_of_products": r,
                     "products_are_invariant": bool(inside), "new_generators": new, "relations": len(prods) - r})
    return [g[0] for g in gens], rows


def _exponents(degrees, n):
    """Exponent vectors e with sum e_i degrees_i = n."""
    if not degrees:
        return [()] if n == 0 else []
    out = []
    for k in range(n // degrees[0] + 1):
        out += [(k,) + rest for rest in _exponents(degrees[1:], n - k * degrees[0])]
    return out


def count_products(degrees, n):
    return len(_exponents(list(degrees), n)) if n >= 0 else 0


# ---------------------------------------------------------------- face rings
class FaceRing:
    """The face ring of a simplicial complex: monomials in the vertices whose support is a face.
    faces: all non-empty faces as tuples of vertex numbers; coords[v] = the coordinates of vertex v."""

    def __init__(self, faces, coords):
        self.faces = [tuple(sorted(f)) for f in faces]
        self.face_set = set(self.faces)
        self.coords = np.array(coords, dtype=float)
        self.n, self.d = len(self.coords), self.coords.shape[1]
        self.basis, self.index = {0: [()]}, {0: {(): 0}}

    def monomials(self, j):
        if j not in self.basis:
            out = []
            for f in self.faces:
                if len(f) <= j:
                    for extra in itertools.combinations_with_replacement(f, j - len(f)):
                        out.append(tuple(sorted(f + extra)))
            out.sort()
            self.basis[j], self.index[j] = out, {m: i for i, m in enumerate(out)}
        return self.basis[j]

    def times_linear(self, j, weights):
        """The matrix of multiplication by sum weights[v] x_v from degree j to degree j + 1."""
        src, dst = self.monomials(j), self.monomials(j + 1)
        idx = self.index[j + 1]
        M = np.zeros((len(dst), len(src)))
        for c, m in enumerate(src):
            for v in range(self.n):
                if weights[v]:
                    t = tuple(sorted(m + (v,)))
                    r = idx.get(t)
                    if r is not None:
                        M[r, c] += weights[v]
        return M

    def parameter_image(self, j):
        """Columns spanning (coordinate functions) times (degree j - 1), inside degree j."""
        if j == 0:
            return np.zeros((1, 0))
        return np.hstack([self.times_linear(j - 1, self.coords[:, i]) for i in range(self.d)])


def float_rank(M):
    """(rank, smallest kept singular value / largest, largest dropped singular value / largest)."""
    if M.size == 0:
        return 0, None, None
    s = np.linalg.svd(M, compute_uv=False)
    tol = s[0] * max(M.shape) * 1e-12
    r = int((s > tol).sum())
    return r, float(s[r - 1] / s[0]) if r else None, float(s[r] / s[0]) if r < len(s) else 0.0


# ---------------------------------------------------------------- functions on a finite set of points
def hilbert_function_of_points(points, p, stop_at):
    """For integer points: the number of independent polynomial functions of degree <= n on them, n = 0, 1, ...,
    computed modulo p (p below 2^20 so that float matrix products are exact). Stops when the count reaches `stop_at`."""
    P = np.array(points, dtype=np.int64) % p
    m, nv = P.shape
    basis = np.zeros((0, m))                                         # reduced echelon rows (as floats holding whole numbers)
    pivots = []
    level = [(np.ones(m, dtype=np.int64), 0)]
    out = []
    while True:
        V = np.array([v for v, _ in level], dtype=np.float64)        # one row per monomial of this degree
        if pivots:
            V = np.mod(V - np.mod(V[:, pivots] @ basis, p), p)
        R, piv = rref_mod(V.astype(np.int64), p)
        if piv:
            Rf = R.astype(np.float64)
            if pivots:
                basis = np.mod(basis - np.mod(basis[:, piv] @ Rf, p), p)
            basis = np.vstack([basis, Rf])
            pivots += piv
        out.append(len(pivots))
        if len(pivots) >= stop_at or len(out) > 200:
            return out
        level = [((v * P[:, i]) % p, i) for v, last in level for i in range(last, nv)]


# ---------------------------------------------------------------- Groebner bases
class Polynomials:
    """Polynomials in n variables as {exponent tuple: coefficient}; coefficients modulo p, or fractions if p is None.
    Order: 'lex' (first variable largest) or 'grevlex'."""

    def __init__(self, n, order="lex", p=None):
        self.n, self.p = n, p
        self.key = (lambda e: e) if order == "lex" else (lambda e: (sum(e), tuple(-x for x in reversed(e))))

    def coeff(self, c):
        return c % self.p if self.p else Fraction(c)

    def make(self, terms):
        out = {}
        for e, c in terms.items():
            c = self.coeff(c)
            if c:
                out[tuple(e)] = c
        return out

    def inv(self, c):
        return pow(c, -1, self.p) if self.p else 1 / c

    def lead(self, f):
        return max(f, key=self.key)

    def monic(self, f):
        c = self.inv(f[self.lead(f)])
        return {e: self.coeff(v * c) for e, v in f.items()}

    def sub_multiple(self, f, g, c, shift):
        """f - c x^shift g (changes f)."""
        for e, v in g.items():
            t = tuple(a + b for a, b in zip(e, shift))
            w = self.coeff(f.get(t, 0) - c * v)
            if w:
                f[t] = w
            else:
                f.pop(t, None)

    def normal_form(self, f, G, leads):
        f, rem = dict(f), {}
        while f:
            e = self.lead(f)
            for g, lg in zip(G, leads):
                if all(a >= b for a, b in zip(e, lg)):
                    self.sub_multiple(f, g, self.coeff(f[e] * self.inv(g[lg])), tuple(a - b for a, b in zip(e, lg)))
                    break
            else:
                rem[e] = f.pop(e)
        return rem

    def groebner(self, F, limit=20000):
        """The reduced Groebner basis of the ideal generated by F (Buchberger's algorithm), sorted by leading term."""
        G = [self.monic(f) for f in F if f]
        leads = [self.lead(g) for g in G]
        pairs = [(i, j) for i in range(len(G)) for j in range(i)]
        steps = 0
        while pairs:
            pairs.sort(key=lambda ij: -sum(max(a, b) for a, b in zip(leads[ij[0]], leads[ij[1]])))
            i, j = pairs.pop()
            li, lj = leads[i], leads[j]
            lcm = tuple(max(a, b) for a, b in zip(li, lj))
            if all(a == 0 or b == 0 for a, b in zip(li, lj)):         # coprime leading terms: reduces to zero
                continue
            s = {}
            self.sub_multiple(s, G[i], self.coeff(-1), tuple(a - b for a, b in zip(lcm, li)))
            self.sub_multiple(s, G[j], self.coeff(1), tuple(a - b for a, b in zip(lcm, lj)))
            r = self.normal_form(s, G, leads)
            steps += 1
            if steps > limit:
                raise RuntimeError("Buchberger: too many steps")
            if r:
                r = self.monic(r)
                G.append(r)
                leads.append(self.lead(r))
                pairs += [(len(G) - 1, k) for k in range(len(G) - 1)]
        keep = [i for i in range(len(G)) if not any(k != i and all(a >= b for a, b in zip(leads[i], leads[k])) and (leads[k] != leads[i] or k < i)
                                                    for k in range(len(G)))]
        G, leads = [G[i] for i in keep], [leads[i] for i in keep]
        out = []
        for i, g in enumerate(G):
            others = [h for k, h in enumerate(G) if k != i]
            out.append(self.monic(self.normal_form(g, others, [leads[k] for k in range(len(G)) if k != i])))
        return sorted(out, key=lambda g: self.key(self.lead(g)))

    def standard_monomials(self, leads, box):
        """Exponent vectors (each below `box`) not divisible by any leading term."""
        return [e for e in itertools.product(*[range(b) for b in box]) if not any(all(a >= b for a, b in zip(e, l)) for l in leads)]


def elementary_symmetric(n, k):
    return {tuple(1 if i in c else 0 for i in range(n)): 1 for c in itertools.combinations(range(n), k)}


def power_sum(n, k):
    return {tuple(k if i == j else 0 for i in range(n)): 1 for j in range(n)}


# ---------------------------------------------------------------- Hochster's formula
def hochster_betti(faces, n):
    """Betti numbers of the face ring over the field with 2 elements: beta[i][j] = sum over vertex sets S of size j of
    the dimension of reduced homology of the part of the complex on S, in dimension j - i - 1.
    faces: all non-empty faces as tuples of vertex numbers 0 .. n-1."""
    masks = sorted({sum(1 << v for v in f) for f in faces})
    by_size = defaultdict(list)
    for m in masks:
        by_size[bin(m).count("1")].append(m)
    top = max(by_size)
    beta = defaultdict(int)
    for S in range(1 << n):
        size = bin(S).count("1")
        if S == 0:
            beta[(0, 0)] += 1
            continue
        levels = [[m for m in by_size[k] if m & ~S == 0] for k in range(1, top + 1)]
        counts = [1] + [len(l) for l in levels]                     # the empty face first
        ranks = [0, 1 if levels[0] else 0]                           # boundary from vertices to the empty face
        for k in range(1, top):
            if not levels[k]:
                ranks.append(0)
                continue
            pos = {m: i for i, m in enumerate(levels[k - 1])}
            rows = []
            for m in levels[k]:
                bits, x = 0, m
                while x:
                    low = x & -x
                    bits |= 1 << pos[m ^ low]
                    x ^= low
                rows.append(bits)
            ranks.append(rank_mod2(rows))
        ranks.append(0)
        for k in range(len(counts)):                                 # counts[k] = faces with k vertices: dimension k - 1
            b = counts[k] - ranks[k] - ranks[k + 1]
            if b:
                beta[(size - k, size)] += b                          # dimension k - 1 = j - i - 1 with j = size
    return dict(beta)
