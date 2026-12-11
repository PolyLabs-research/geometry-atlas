"""Tools for stop 32 (general topology): finite spaces as preorders, Kuratowski's closure and complement, posets of
faces as spaces, Cantor's set and Hilbert's curve, gluings of polygons, Hausdorff's distance, and a small engine that
draws consequences from stated properties.

A topology on the points 0 .. n-1 is kept as its preorder: i <= j when every open set holding i holds j. Open sets
are the up-sets, closed sets the down-sets. UP[t, i] is the bit set of the points above i (i included)."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np

from atlas.topology import rank_mod2


# ---------------------------------------------------------------- all topologies on a few points
def transpose(UP):
    """DOWN[t, j] = the points below j."""
    N, n = UP.shape
    DOWN = np.zeros_like(UP)
    for i in range(n):
        for j in range(n):
            DOWN[:, j] |= ((UP[:, i] >> j) & 1) << i
    return DOWN


def tables(UP):
    """(union, meet): union[t, S] = the union of UP[t, i] over i in S; meet[t, S] = their intersection (everything for
    the empty S)."""
    N, n = UP.shape
    full = (1 << n) - 1
    C = np.zeros((N, 1 << n), dtype=np.uint8)
    M = np.full((N, 1 << n), full, dtype=np.uint8)
    for S in range(1, 1 << n):
        low = (S & -S).bit_length() - 1
        C[:, S] = C[:, S & (S - 1)] | UP[:, low]
        M[:, S] = M[:, S & (S - 1)] & UP[:, low]
    return C, M


def extension_chunks(UP, chunk=2000):
    """Every preorder on n + 1 points whose restriction to the first n points is a row of UP, in pieces. The new point
    gets a down-set D below it and an up-set U above it, with every point of D below every point of U."""
    N, n = UP.shape
    S = np.arange(1 << n, dtype=np.uint8)
    for a in range(0, N, chunk):
        base = UP[a:a + chunk]
        CU, MEET = tables(base)
        CD, _ = tables(transpose(base))
        ok = (CD == S)[:, :, None] & (CU == S)[:, None, :] & ((S[None, None, :] & ~MEET[:, :, None]) == 0)
        t, D, U = np.nonzero(ok)
        new = np.empty((len(t), n + 1), dtype=np.uint8)
        new[:, :n] = base[t] | (((D[:, None] >> np.arange(n)[None, :]) & 1) << n).astype(np.uint8)
        new[:, n] = U | (1 << n)
        yield new


def all_preorders(n):
    UP = np.array([[1]], dtype=np.uint8)
    for _ in range(n - 1):
        UP = np.concatenate(list(extension_chunks(UP)))
    return UP


def relation(UP):
    """R[t, i, j] = True when i <= j."""
    n = UP.shape[1]
    return ((UP[:, :, None] >> np.arange(n)[None, None, :]) & 1).astype(bool)


def properties(UP):
    """T0, connected, every open set closed, points closed (T1), number of open sets: one array each."""
    N, n = UP.shape
    R = relation(UP)
    RT = R.transpose(0, 2, 1)
    eye = np.eye(n, dtype=bool)[None]
    t0 = ~(R & RT & ~eye).any(axis=(1, 2))
    symmetric = (R == RT).all(axis=(1, 2))
    t1 = (R == eye).all(axis=(1, 2))
    G = (R | RT).astype(np.int16)
    for _ in range(3):
        G = ((G @ G) > 0).astype(np.int16)
    connected = G.all(axis=(1, 2))
    CU, _ = tables(UP)
    open_sets = (CU == np.arange(1 << n, dtype=np.uint8)[None, :]).sum(axis=1)
    return t0, connected, symmetric, t1, open_sets


def canonical_codes(UP):
    """For each topology the smallest code of its relation over all relabellings: equal codes = homeomorphic."""
    N, n = UP.shape
    B = relation(UP).reshape(N, n * n).astype(np.int64)
    best = None
    for p in itertools.permutations(range(n)):
        w = np.array([1 << (p[i] * n + p[j]) for i in range(n) for j in range(n)], dtype=np.int64)
        code = B @ w
        best = code if best is None else np.minimum(best, code)
    return best


def topologies_as_families(n):
    """Every family of subsets of n points that holds the empty set and the whole and is closed under union and
    intersection, found by trying all families."""
    full = (1 << n) - 1
    inner = [s for s in range(1, full)]
    out = []
    for bits in range(1 << len(inner)):
        fam = [0, full] + [inner[i] for i in range(len(inner)) if bits >> i & 1]
        fs = set(fam)
        if all((a | b) in fs and (a & b) in fs for a in fam for b in fam):
            out.append(frozenset(fs))
    return out


def open_sets_of(up_row):
    n = len(up_row)
    out = []
    for S in range(1 << n):
        c = 0
        for i in range(n):
            if S >> i & 1:
                c |= int(up_row[i])
        if c == S:
            out.append(S)
    return frozenset(out)


# ---------------------------------------------------------------- Kuratowski
def kuratowski_numbers(UP):
    """For each topology and each subset A not holding the last point (A and its complement give the same sets): the
    number of different sets obtained by closures and complements, and whether closing a seventh time returns the
    third set of the chain (k c k c k c k = k c k), for A and for its complement."""
    N, n = UP.shape
    full = (1 << n) - 1
    K, _ = tables(transpose(UP))                     # the closure of S is the union of the down-sets of its points
    A = np.arange(1 << (n - 1), dtype=np.intp)
    sets, identity = [], np.ones((N, len(A)), dtype=bool)
    for start in (A, full ^ A):
        cur = np.broadcast_to(start, (N, len(A)))
        chain = [cur]
        for step in range(7):
            cur = np.take_along_axis(K, cur.astype(np.intp), 1) if step % 2 == 0 else full ^ cur
            chain.append(cur)
        identity &= chain[7] == chain[3]
        sets += chain[:7]
    stack = np.sort(np.stack([s.astype(np.uint8) for s in sets], axis=2), axis=2)
    return 1 + (np.diff(stack, axis=2) != 0).sum(axis=2), identity


def closure_chain(closure, start, full):
    """The sets start, k, ck, kck, ... as far as they are new (for one space given by a closure function)."""
    seen, cur, step = [start], start, 0
    while True:
        cur = closure(cur) if step % 2 == 0 else full ^ cur
        if cur in seen:
            return seen
        seen.append(cur)
        step += 1


# ---------------------------------------------------------------- finite spaces from posets (bit sets as whole numbers)
def bits(m):
    while m:
        low = m & -m
        yield low.bit_length() - 1
        m ^= low


def poset_of_faces(faces_by_dim, with_body=False):
    """(dims, below, above): one element per face, ordered by inclusion (strict). With the body added as a top."""
    masks, dims = [], []
    for d, fs in enumerate(faces_by_dim):
        for f in fs:
            masks.append(sum(1 << v for v in f))
            dims.append(d)
    if with_body:
        masks.append(-1)
        dims.append(len(faces_by_dim))
    n = len(masks)
    below, above = [0] * n, [0] * n
    order = sorted(range(n), key=lambda i: dims[i])
    for a in order:
        for b in order:
            if dims[a] < dims[b] and (masks[b] == -1 or masks[a] & masks[b] == masks[a]):
                below[b] |= 1 << a
                above[a] |= 1 << b
    return dims, below, above


def beat_points(below, above, alive):
    """Points that Stong's rule removes: those under which the points have a largest one, or over which a smallest."""
    out = []
    for x in bits(alive):
        B, A = below[x] & alive, above[x] & alive
        if B and any((below[m] & alive) | (1 << m) == B for m in bits(B)):
            out.append(x)
        elif A and any((above[m] & alive) | (1 << m) == A for m in bits(A)):
            out.append(x)
    return out


def core(below, above):
    alive = (1 << len(below)) - 1
    while True:
        b = beat_points(below, above, alive)
        if not b:
            return alive
        alive &= ~(1 << b[0])


def count_up_sets(below, above, limit=2_000_000):
    """The number of up-sets (open sets) of a poset, by splitting on one element: sets without it hold nothing below
    it; sets with it hold everything above it. None if the work passes the limit."""
    memo, calls = {}, [0]
    n = len(below)

    def pieces(S):
        out = []
        while S:
            comp, front = 0, S & -S
            while front:
                comp |= front
                nxt = 0
                for x in bits(front):
                    nxt |= (below[x] | above[x]) & S
                front = nxt & ~comp
            out.append(comp)
            S &= ~comp
        return out

    def count(S):
        if S == 0:
            return 1
        if S in memo:
            return memo[S]
        calls[0] += 1
        if calls[0] > limit:
            raise OverflowError
        x = max(bits(S), key=lambda y: bin((below[y] | above[y]) & S).count("1"))
        if not (below[x] | above[x]) & S:
            total = 2 ** bin(S).count("1")
        else:
            total = 0
            for rest in (S & ~(below[x] | 1 << x), S & ~(above[x] | 1 << x)):
                prod = 1
                for comp in pieces(rest):
                    prod *= count(comp)
                total += prod
        memo[S] = total
        return total

    try:
        prod = 1
        for comp in pieces((1 << n) - 1):
            prod *= count(comp)
        return prod
    except OverflowError:
        return None


def chain_betti(above, top=None):
    """Mod-2 Betti numbers of the complex of chains x0 < x1 < ... of a poset (above[x] = bit set of the larger points),
    in dimensions 0 .. top (all dimensions when top is None; chains one longer than top are used for the last rank)."""
    n = len(above)
    levels = [[(x,) for x in range(n)]]
    while levels[-1] and (top is None or len(levels) <= top + 1):
        nxt = [c + (y,) for c in levels[-1] for y in bits(above[c[-1]])]
        if not nxt:
            break
        levels.append(nxt)
    ranks = [0]
    for k in range(1, len(levels)):
        index = {c: i for i, c in enumerate(levels[k - 1])}
        rows = []
        for c in levels[k]:
            r = 0
            for i in range(len(c)):
                r |= 1 << index[c[:i] + c[i + 1:]]
            rows.append(r)
        ranks.append(rank_mod2(rows))
    ranks.append(0)
    size = len(levels) if top is None else min(len(levels), top + 1)
    return [len(levels[k]) - ranks[k] - (ranks[k + 1] if k + 1 < len(ranks) else 0) for k in range(size)]


# ---------------------------------------------------------------- Cantor's set and Hilbert's curve
def cantor_numerators(n_bits):
    """3^n_bits times the Cantor point with ternary digits 2 b0, 2 b1, ... for the whole numbers 0 .. 2^n_bits - 1
    with binary digits b0 (units) b1 ..."""
    x = np.arange(1 << n_bits, dtype=np.int64)
    out = np.zeros_like(x)
    for j in range(n_bits):
        out += 2 * ((x >> j) & 1) * 3 ** (n_bits - 1 - j)
    return out


def hilbert_cells(k):
    """The cells (x, y) of the 2^k by 2^k grid in the order Hilbert's curve of order k visits them, from (0, 0) to
    (2^k - 1, 0); the first quarter is the curve of order k - 1 reflected in the diagonal."""
    n = 1 << k
    d = np.arange(n * n, dtype=np.int64)
    x, y, t, s = np.zeros_like(d), np.zeros_like(d), d.copy(), 1
    while s < n:
        rx, ry = 1 & (t // 2), 1 & (t ^ (t // 2))
        flip, swap = (ry == 0) & (rx == 1), ry == 0
        x, y = np.where(flip, s - 1 - x, x), np.where(flip, s - 1 - y, y)
        x, y = np.where(swap, y, x), np.where(swap, x, y)
        x, y = x + s * rx, y + s * ry
        t, s = t // 4, s * 2
    return np.stack([x, y], axis=1)


_H = [((0, Fraction(1, 2), 0), (Fraction(1, 2), 0, 0)),                               # x' = y/2, y' = x/2
      ((Fraction(1, 2), 0, 0), (0, Fraction(1, 2), Fraction(1, 2))),                  # x/2, y/2 + 1/2
      ((Fraction(1, 2), 0, Fraction(1, 2)), (0, Fraction(1, 2), Fraction(1, 2))),     # x/2 + 1/2, y/2 + 1/2
      ((0, Fraction(-1, 2), 1), (Fraction(-1, 2), 0, Fraction(1, 2)))]                # 1 - y/2, 1/2 - x/2


def _apply(q, p):
    (a, b, e), (c, d, f) = _H[q]
    return (a * p[0] + b * p[1] + e, c * p[0] + d * p[1] + f)


def hilbert_point(t):
    """The exact point H(t) of Hilbert's curve for a fraction t of [0, 1]: the base-4 digits of t repeat in the end,
    and the point is the fixed point of the maps of the repeating part, carried back through the first digits."""
    t = Fraction(t)
    seen, digits = {}, []
    while t not in seen:
        seen[t] = len(digits)
        q = min(3, int(4 * t))
        digits.append(q)
        t = 4 * t - q
    start = seen[t]
    # compose the repeating maps into one map p -> M p + v
    M, v = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1))), (Fraction(0), Fraction(0))
    for q in reversed(digits[start:]):
        (a, b, e), (c, d, f) = _H[q]
        M, v = ((a * M[0][0] + b * M[1][0], a * M[0][1] + b * M[1][1]), (c * M[0][0] + d * M[1][0], c * M[0][1] + d * M[1][1])), \
               (a * v[0] + b * v[1] + e, c * v[0] + d * v[1] + f)
    a, b, c, d = 1 - M[0][0], -M[0][1], -M[1][0], 1 - M[1][1]
    det = a * d - b * c
    p = ((d * v[0] - b * v[1]) / det, (a * v[1] - c * v[0]) / det)
    for q in reversed(digits[:start]):
        p = _apply(q, p)
    return p


# ---------------------------------------------------------------- gluing the edges of a polygon
def matchings(items):
    """Every way of splitting the list into pairs."""
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        for rest in matchings(items[1:i] + items[i + 1:]):
            yield [(a, items[i])] + rest


def glue(m, pairs, same):
    """Glue edge i (from corner i to corner i + 1 mod m) to edge j for each pair; same[k] True glues them in the same
    direction round the polygon, False in opposite directions. Returns the class of each corner."""
    parent = list(range(m))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (i, j), s in zip(pairs, same):
        for a, b in (((i, j), ((i + 1) % m, (j + 1) % m)) if s else ((i, (j + 1) % m), ((i + 1) % m, j))):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
    return [find(x) for x in range(m)]


def surface_kind(euler, orientable):
    """Named as in stop 12's table."""
    return f"orientable, genus {(2 - euler) // 2}" if orientable else f"non-orientable, {2 - euler} crosscap(s)"


# ---------------------------------------------------------------- Hausdorff's distance
def point_to_polygon(p, V):
    """Distance from the point p to the convex polygon with corners V in order (0 inside)."""
    n = len(V)
    inside, best = True, math.inf
    for i in range(n):
        a, b = V[i], V[(i + 1) % n]
        e = b - a
        if e[0] * (p[1] - a[1]) - e[1] * (p[0] - a[0]) < 0:
            inside = False
        s = min(1.0, max(0.0, float((p - a) @ e) / float(e @ e)))
        best = min(best, float(np.linalg.norm(p - (a + s * e))))
    return 0.0 if inside else best


def in_order(V):
    """Corners of a convex polygon sorted counter-clockwise."""
    c = V.mean(axis=0)
    return V[np.argsort(np.arctan2(V[:, 1] - c[1], V[:, 0] - c[0]))]


# ---------------------------------------------------------------- consequences of stated properties
def evaluate(f, known):
    """True, False or None (not known) for a formula: ('atom', property, value), ('and', [..]) or ('or', [..])."""
    if f[0] == "atom":
        v = known.get(f[1])
        return None if v is None else v == f[2]
    vals = [evaluate(g, known) for g in f[1]]
    if f[0] == "and":
        return False if False in vals else (None if None in vals else True)
    return True if True in vals else (None if None in vals else False)


def force(f, want, known, why, changed):
    """Make the formula true (want) or false where that fixes single properties."""
    if f[0] == "atom":
        v = f[2] if want else not f[2]
        if f[1] not in known:
            known[f[1]] = v
            changed.append((f[1], why))
        return
    conj = (f[0] == "and") == want
    if conj:                                   # every part must take the wanted value
        for g in f[1]:
            force(g, want, known, why, changed)
    else:                                      # one part must; fixed only when all others are known to fail
        vals = [evaluate(g, known) for g in f[1]]
        open_parts = [g for g, v in zip(f[1], vals) if v is None]
        if want not in vals and len(open_parts) == 1:
            force(open_parts[0], want, known, why, changed)


def consequences(stated, theorems):
    """All properties that follow from the stated ones by the theorems (if, then, id), used forwards and backwards.
    Returns (known, source) with source[p] = 'stated' or the id of the theorem that gave it."""
    known = dict(stated)
    source = {p: "stated" for p in stated}
    while True:
        changed = []
        for cond, then, tid in theorems:
            if evaluate(cond, known) is True and evaluate(then, known) is not True:
                force(then, True, known, tid, changed)
            if evaluate(then, known) is False and evaluate(cond, known) is not False:
                force(cond, False, known, tid, changed)
        if not changed:
            return known, source
        for p, why in changed:
            source.setdefault(p, why)
