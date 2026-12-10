"""Finite fields, finite geometries as block designs, their symmetry groups, Steiner triple systems,
the Bruck-Ryser test, and h- and g-vectors of polytopes. Whole-number arithmetic throughout.
"""
from __future__ import annotations

import itertools
from math import isqrt

import numpy as np


# ---------------------------------------------------------------- finite fields
def prime_power(q):
    """(p, e) with q = p^e, p prime, or None."""
    for p in range(2, q + 1):
        if q % p == 0:
            if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
                return None
            e, x = 0, q
            while x % p == 0:
                x //= p
                e += 1
            return (p, e) if x == 1 else None
    return None


class Field:
    """GF(q) with elements 0..q-1 read as polynomials over GF(p) (base-p digits, lowest first)."""

    def __init__(self, q):
        pe = prime_power(q)
        if pe is None:
            raise ValueError("not a prime power")
        self.q, (self.p, self.e) = q, pe
        p, e = self.p, self.e
        dig = lambda x: [(x // p ** i) % p for i in range(e)]
        und = lambda d: sum(c * p ** i for i, c in enumerate(d))
        self.modulus = None
        if e > 1:
            assert e <= 3, "irreducibility is tested by roots, valid for degree 2 and 3 only"
            for coeffs in itertools.product(range(p), repeat=e):          # x^e + c[e-1] x^(e-1) + ... + c[0]
                if all((pow(r, e, p) + sum(c * pow(r, i, p) for i, c in enumerate(coeffs))) % p for r in range(p)):
                    self.modulus = list(coeffs)
                    break
        self.add = np.zeros((q, q), dtype=np.int64)
        self.mul = np.zeros((q, q), dtype=np.int64)
        for a in range(q):
            da = dig(a)
            for b in range(q):
                db = dig(b)
                self.add[a, b] = und([(x + y) % p for x, y in zip(da, db)])
                prod = [0] * (2 * e - 1)
                for i, x in enumerate(da):
                    for j, y in enumerate(db):
                        prod[i + j] = (prod[i + j] + x * y) % p
                for k in range(2 * e - 2, e - 1, -1):                      # x^k = -x^(k-e) * (lower part of modulus)
                    c = prod[k]
                    if c:
                        prod[k] = 0
                        for i, m in enumerate(self.modulus):
                            prod[k - e + i] = (prod[k - e + i] - c * m) % p
                self.mul[a, b] = und(prod[:e])
        self.neg = np.array([next(b for b in range(q) if self.add[a, b] == 0) for a in range(q)])
        self.inv = np.array([0] + [next(b for b in range(q) if self.mul[a, b] == 1) for a in range(1, q)])

    def dot(self, u, v):
        s = 0
        for a, b in zip(u, v):
            s = self.add[s, self.mul[a, b]]
        return int(s)

    def normalise(self, v):
        lead = next(x for x in v if x)
        s = self.inv[lead]
        return tuple(int(self.mul[s, x]) for x in v)


# ---------------------------------------------------------------- geometries as (number of points, blocks)
def projective_points(F, dim):
    return [v for v in itertools.product(range(F.q), repeat=dim + 1) if any(v) and next(x for x in v if x) == 1]


def projective_plane(F):
    pts = projective_points(F, 2)
    return len(pts), [tuple(i for i, p in enumerate(pts) if F.dot(l, p) == 0) for l in pts]


def affine_plane(F):
    q = F.q
    idx = lambda x, y: x * q + y
    blocks = [tuple(sorted(idx(x, int(F.add[F.mul[m, x], c])) for x in range(q))) for m in range(q) for c in range(q)]
    blocks += [tuple(idx(c, y) for y in range(q)) for c in range(q)]
    return q * q, blocks


def projective_space_lines(F, dim=3):
    pts = projective_points(F, dim)
    index = {p: i for i, p in enumerate(pts)}
    lines = set()
    for i, j in itertools.combinations(range(len(pts)), 2):
        on = {j}
        for mu in range(F.q):
            on.add(index[F.normalise(tuple(int(F.add[a, F.mul[mu, b]]) for a, b in zip(pts[i], pts[j])))])
        lines.add(tuple(sorted(on)))
    return len(pts), sorted(lines)


def design_check(v, blocks):
    """Parameters of the incidence structure and whether it is a 2-design (every pair of points on the same number of blocks)."""
    A = np.zeros((v, len(blocks)), dtype=np.int64)
    for j, b in enumerate(blocks):
        A[list(b), j] = 1
    pp = A @ A.T
    off = pp[~np.eye(v, dtype=bool)]
    bb = A.T @ A
    offb = bb[~np.eye(len(blocks), dtype=bool)]
    sizes, reps = set(A.sum(axis=0).tolist()), set(np.diag(pp).tolist())
    return {"v": v, "b": len(blocks), "k": sizes.pop() if len(sizes) == 1 else None, "r": reps.pop() if len(reps) == 1 else None,
            "lambda": int(off[0]) if (off == off[0]).all() else None,
            "is_2_design": bool((off == off[0]).all() and len(set(A.sum(axis=0).tolist())) == 1),
            "blocks_meet_in": sorted(set(offb.tolist()))}


class Collineations:
    """Symmetries of a linear space (any two points on exactly one block): point permutations sending blocks to
    blocks. An optional colour per point must be preserved (used for points at infinity)."""

    def __init__(self, v, blocks, colour=None):
        self.v, self.blocks = v, [tuple(b) for b in blocks]
        self.colour = list(colour) if colour is not None else [0] * v
        self.line_of = np.full((v, v), -1, dtype=np.int64)
        for j, b in enumerate(self.blocks):
            for x in b:
                for y in b:
                    if x != y:
                        assert self.line_of[x, y] in (-1, j), "two points on two blocks: not a linear space"
                        self.line_of[x, y] = j
        assert (self.line_of + np.eye(v, dtype=np.int64) >= 0).all(), "two points on no block"
        self.on = [set(b) for b in self.blocks]
        self.calls = 0

    def _order(self, first):
        """The given points first. Then, each time: a point on two known lines if there is one (its image is
        forced), else a point on no known line (to reach general position), else a point on one known line."""
        v = self.v
        order, placed, known = list(first), set(first), set()
        count = [0] * v                                   # number of known lines through each point
        def learn(l):
            if l not in known:
                known.add(l)
                for x in self.blocks[l]:
                    count[x] += 1
        for a_, b_ in itertools.combinations(order, 2):
            learn(int(self.line_of[a_, b_]))
        while len(order) < v:
            rest = [x for x in range(v) if x not in placed]
            nxt = next((x for x in rest if count[x] >= 2), None)
            if nxt is None:
                nxt = next((x for x in rest if count[x] == 0), None)
            if nxt is None:
                nxt = rest[0]
            for y in order:
                learn(int(self.line_of[nxt, y]))
            order.append(nxt)
            placed.add(nxt)
        return order

    def count(self, fixed, limit):
        """Number of symmetries extending the partial map `fixed` (dict), counted up to `limit`."""
        self.calls += 1
        v, line_of, blocks, colour, on = self.v, self.line_of, self.blocks, self.colour, self.on
        order = self._order(list(fixed))
        f, used, assigned, lmap, linv = [-1] * v, [False] * v, [], {}, {}
        found = 0

        def place(x, c):
            if used[c] or colour[c] != colour[x]:
                return None
            added = []
            for y in assigned:
                l, l2 = int(line_of[x, y]), int(line_of[c, f[y]])
                if l in lmap:
                    if lmap[l] != l2:
                        break
                elif l2 in linv or len(blocks[l]) != len(blocks[l2]):
                    break
                else:
                    lmap[l], linv[l2] = l2, l
                    added.append(l)
            else:
                f[x], used[c] = c, True
                assigned.append(x)
                return added
            for l in added:
                del linv[lmap[l]], lmap[l]
            return None

        def unplace(x, c, added):
            assigned.pop()
            f[x], used[c] = -1, False
            for l in added:
                del linv[lmap[l]], lmap[l]

        def candidates(x):
            imgs = []
            for y in assigned:
                l = int(line_of[x, y])
                if l in lmap and lmap[l] not in imgs:
                    imgs.append(lmap[l])
                    if len(imgs) == 2:
                        return list(on[imgs[0]] & on[imgs[1]])
            return blocks[imgs[0]] if imgs else range(v)

        def rec(i):
            nonlocal found
            if i == v:
                found += 1
                return found >= limit
            x = order[i]
            for c in ([fixed[x]] if x in fixed else candidates(x)):
                added = place(x, c)
                if added is None:
                    continue
                if rec(i + 1):
                    return True
                unplace(x, c, added)
            return False

        rec(0)
        return found

    def order(self):
        """|Aut| by orbit-stabiliser: fix points one at a time until only the identity is left."""
        base, size = {}, 1
        for b in range(self.v):
            if self.count(dict(base), 2) == 1:
                break
            orbit = sum(1 for c in range(self.v) if (c == b or c not in base) and self.count({**base, b: c}, 1) == 1)
            size *= orbit
            base[b] = b
        return size, len(base)


def projective_completion(v, blocks):
    """Add one point per class of parallel blocks and one block holding the new points. For an affine plane this
    gives a projective plane; the affine symmetries are its symmetries that keep the new points among themselves."""
    classes = []
    for b in blocks:
        sb = set(b)
        for cl in classes:
            if all(sb == set(blocks[j]) or not (sb & set(blocks[j])) for j in cl):
                cl.append(blocks.index(b))
                break
        else:
            classes.append([blocks.index(b)])
    cls_of = {j: i for i, cl in enumerate(classes) for j in cl}
    new_blocks = [tuple(b) + (v + cls_of[j],) for j, b in enumerate(blocks)] + [tuple(v + i for i in range(len(classes)))]
    return v + len(classes), new_blocks, [0] * v + [1] * len(classes)


def steiner_triple_systems(v):
    """Number of Steiner triple systems on v labelled points (every pair in exactly one triple), by exhaustive search,
    and one of them."""
    covered = np.zeros((v, v), dtype=bool)
    count, first, cur = 0, None, []

    def rec():
        nonlocal count, first
        pair = next(((i, j) for i in range(v) for j in range(i + 1, v) if not covered[i, j]), None)
        if pair is None:
            count += 1
            if first is None:
                first = list(cur)
            return
        i, j = pair
        for k in range(j + 1, v):
            if not covered[i, k] and not covered[j, k]:
                for a, b in ((i, j), (i, k), (j, k)):
                    covered[a, b] = covered[b, a] = True
                cur.append((i, j, k))
                rec()
                cur.pop()
                for a, b in ((i, j), (i, k), (j, k)):
                    covered[a, b] = covered[b, a] = False

    rec()
    return count, first


def bruck_ryser_excludes(n):
    """Bruck-Ryser: if n is 1 or 2 mod 4 and not a sum of two squares, no projective plane of order n exists."""
    if n % 4 not in (1, 2):
        return False
    return not any(isqrt(n - a * a) ** 2 == n - a * a for a in range(isqrt(n) + 1))


# ---------------------------------------------------------------- face-count vectors
def binom(n, k):
    if k < 0 or k > n:
        return 0
    out = 1
    for i in range(k):
        out = out * (n - i) // (i + 1)
    return out


def h_simple(f):
    """h-vector of a simple d-polytope from f = (f_0, ..., f_(d-1)): sum_i f_i (t-1)^i = sum_k h_k t^k, with f_d = 1."""
    ff = list(f) + [1]
    d = len(f)
    return [sum((-1) ** (i - k) * binom(i, k) * ff[i] for i in range(k, d + 1)) for k in range(d + 1)]


def h_simplicial(f):
    """h-vector of a simplicial polytope: that of its (simple) dual, whose face counts are f reversed."""
    return h_simple(list(f)[::-1])


def macaulay_bound(a, i):
    """The i-th pseudopower a^<i>: write a = C(n_i, i) + C(n_(i-1), i-1) + ..., return C(n_i + 1, i + 1) + ..."""
    out, k = 0, i
    while a > 0 and k >= 1:
        n = k
        while binom(n + 1, k) <= a:
            n += 1
        out += binom(n + 1, k + 1)
        a -= binom(n, k)
        k -= 1
    return out


def g_conditions(h):
    """g-vector and the two conditions of the g-theorem: non-negative, and an M-sequence."""
    d = len(h) - 1
    g = [h[0]] + [h[i] - h[i - 1] for i in range(1, d // 2 + 1)]
    nonneg = all(x >= 0 for x in g)
    mseq = g[0] == 1 and all(g[i + 1] <= macaulay_bound(g[i], i) for i in range(1, len(g) - 1))
    return g, nonneg, mseq
