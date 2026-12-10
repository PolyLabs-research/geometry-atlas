"""Tools for stop 13: point counts of curves and surfaces over finite fields, characters and McKay graphs of
finite groups of quaternions, Molien series, lines on a cubic surface, blow-up lattices, reflexive polygons,
and small graph searches.
"""
from __future__ import annotations

import itertools
import math
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np

from atlas.numtheory import reduced_forms


# ---------------------------------------------------------------- elliptic curves over a prime field
def elliptic_table(p):
    """For y^2 = x^3 + ax + b over the field with p elements (p >= 5 prime):
    N[a, b] = number of points with the one at infinity; smooth[a, b]; cls[a, b] = a number shared exactly by
    the curves isomorphic over the field ((a, b) -> (a u^4, b u^6))."""
    x = np.arange(p, dtype=np.int64)
    chi = np.full(p, -1, dtype=np.int64)
    chi[(x * x) % p] = 1
    chi[0] = 0
    x3 = (x * x % p) * x % p
    N = np.empty((p, p), dtype=np.int64)
    for a in range(p):
        vals = ((x3 + a * x) % p)[None, :] + x[:, None]              # rows: b, columns: x
        N[a] = p + 1 + chi[vals % p].sum(axis=1)
    A, B = np.meshgrid(x, x, indexing="ij")
    smooth = (4 * A * A % p * A + 27 * B * B) % p != 0
    key = np.full((p, p), p * p, dtype=np.int64)
    for u in range(1, p):
        u2 = u * u % p
        u4, u6 = u2 * u2 % p, u2 * u2 % p * u2 % p
        key = np.minimum(key, (A * u4 % p) * p + (B * u6 % p))
    return N, smooth, key


def kronecker_class_number(D):
    """The number of classes of positive definite binary quadratic forms of discriminant -D, primitive or not."""
    total, f = 0, 1
    while f * f <= D:
        if D % (f * f) == 0 and (D // (f * f)) % 4 in (0, 3):
            total += len(reduced_forms(D // (f * f)))
        f += 1
    return total


# ---------------------------------------------------------------- curves over any finite field given by tables
class Arithmetic:
    """Vector arithmetic in a finite field from atlas.numtheory.GF tables (elements are 0 .. q-1; 0 and 1 are themselves)."""

    def __init__(self, K):
        self.K, self.q, self.p = K, K.q, K.p
        self.add, self.mul = K.add, K.mul
        self.el = np.arange(K.q, dtype=np.int64)
        self.neg = np.array([int(np.where(K.add[a] == 0)[0][0]) for a in range(K.q)], dtype=np.int64)
        self.inv = np.array([0] + [int(np.where(K.mul[a] == 1)[0][0]) for a in range(1, K.q)], dtype=np.int64)
        self.is_square = np.zeros(K.q, dtype=bool)
        self.is_square[K.mul[self.el, self.el]] = True
        self.cube = K.mul[K.mul[self.el, self.el], self.el]

    def power(self, x, k):
        out = np.ones_like(x)
        for _ in range(k):
            out = self.mul[out, x]
        return out

    def from_int(self, n):
        """The image of a whole number in the field (n times 1)."""
        return n % self.p

    def chi_sum(self, values):
        """Sum over the given field elements of (1 + quadratic character): the number of y with y^2 = value.
        In characteristic 2 every element has exactly one square root."""
        if self.p == 2:
            return int(values.size)
        return int((values == 0).sum() + 2 * (self.is_square[values] & (values != 0)).sum())


def count_y2_equals(F, coefficients):
    """Affine points of y^2 = sum coefficients[k] x^k (coefficients are field elements, lowest first)."""
    x = F.el
    val = np.zeros(F.q, dtype=np.int64)
    for k, c in enumerate(coefficients):
        if c:
            val = F.add[val, F.mul[c, F.power(x, k)]]
    return F.chi_sum(val)


def projective_plane_points(F):
    q = F.q
    pts = [(1, a, b) for a in range(q) for b in range(q)] + [(0, 1, a) for a in range(q)] + [(0, 0, 1)]
    return np.array(pts, dtype=np.int64)


def klein_quartic_points(F):
    """Points of x^3 y + y^3 z + z^3 x = 0 in the projective plane over the field."""
    P = projective_plane_points(F)
    x, y, z = P[:, 0], P[:, 1], P[:, 2]
    t = lambda u, v: F.mul[F.cube[u], v]
    return int((F.add[F.add[t(x, y), t(y, z)], t(z, x)] == 0).sum())


def squarefree_mod_p(coeffs, p):
    """Is the polynomial (coefficients lowest first, mod p) free of repeated factors? (gcd with its derivative is 1)"""
    trim = lambda f: f[:max((i for i, c in enumerate(f) if c % p), default=-1) + 1]
    f = trim([c % p for c in coeffs])
    g = trim([(k * c) % p for k, c in enumerate(f)][1:])
    while g:
        while len(f) >= len(g):
            c = f[-1] * pow(g[-1], -1, p) % p
            shift = len(f) - len(g)
            f = trim([(a - c * (g[i - shift] if i >= shift else 0)) % p for i, a in enumerate(f)])
        f, g = g, f
    return len(f) == 1


# ---------------------------------------------------------------- characters of a finite group from its table
def character_table(T, e):
    """Irreducible characters by the class-algebra method, in floating point.
    Returns (class of each element, class sizes, class representatives, characters as rows over classes)."""
    n = len(T)
    inv = [int(np.where(T[i] == e)[0][0]) for i in range(n)]
    cls = [-1] * n
    reps = []
    for g in range(n):
        if cls[g] < 0:
            for h in range(n):
                cls[int(T[T[h, g], inv[h]])] = len(reps)
            reps.append(g)
    k = len(reps)
    sizes = np.array([cls.count(i) for i in range(k)])
    members = [[g for g in range(n) if cls[g] == i] for i in range(k)]
    a = np.zeros((k, k, k))
    for i in range(k):
        for kk in range(k):
            for x in members[i]:
                a[i, cls[int(T[inv[x], reps[kk]])], kk] += 1          # x in class i, x^-1 g_k in class j
    rng = np.random.default_rng(13)
    M = sum(rng.normal() * a[i] for i in range(k))
    _, vecs = np.linalg.eig(M)
    one = cls[e]
    chars = []
    for c in range(k):
        w = vecs[:, c] / vecs[one, c]
        d = round(math.sqrt(n / float(np.sum(np.abs(w) ** 2 / sizes))))
        chars.append(d * w / sizes)
    chars.sort(key=lambda ch: (round(ch[one].real), [round(float(v.real), 6) for v in ch], [round(float(v.imag), 6) for v in ch]))
    X = np.array(chars)
    gram = (X * sizes) @ X.conj().T / n
    error = float(np.abs(gram - np.eye(k)).max())
    return cls, sizes, reps, X, error


def mckay_matrix(X, sizes, chi_v, n):
    """m[a][b] = how often representation b occurs in (representation a) tensor V; and the largest rounding error."""
    m = (X * (sizes * chi_v)) @ X.conj().T / n
    r = np.rint(m.real).astype(int)
    return r.tolist(), float(np.abs(m - r).max())


def molien_coefficients(real_parts, top):
    """Coefficients 0 .. top of (1/|G|) sum over g of 1 / det(1 - t g), for unit quaternions g acting on the plane:
    1 / (1 - 2 Re(g) t + t^2) = sum U_k(Re g) t^k (Chebyshev). Returns (rounded values, largest rounding error)."""
    x = np.array(real_parts, dtype=float)
    prev, cur = np.ones_like(x), 2 * x
    vals = [prev.mean(), cur.mean()]
    for _ in range(2, top + 1):
        prev, cur = cur, 2 * x * cur - prev
        vals.append(cur.mean())
    r = [int(round(v)) for v in vals[:top + 1]]
    return r, max(abs(v - k) for v, k in zip(vals, r))


def series_of_degrees(degrees, top):
    """Coefficients of (1 - t^(a+b+c-2)) / ((1-t^a)(1-t^b)(1-t^c))."""
    c = [0] * (top + 1)
    c[0] = 1
    r = sum(degrees) - 2
    if r <= top:
        c[r] -= 1
    for d in degrees:
        for k in range(d, top + 1):
            c[k] += c[k - d]
    return c


# ---------------------------------------------------------------- lines on the cubic surface x^3 + y^3 + z^3 + w^3 = 0
def fermat_cubic(F):
    """(number of points, lines as frozensets of point numbers) of the Fermat cubic surface over the field."""
    q, el = F.q, F.el
    grids = np.meshgrid(el, el, el, indexing="ij")
    a, b, c = (g.ravel() for g in grids)
    zero, one = np.zeros_like(a), np.ones_like(a)
    fam = [(one, a, b, c), (zero[:q * q], one[:q * q], *np.meshgrid(el, el, indexing="ij")), (zero[:q], zero[:q], one[:q], el), ([0], [0], [0], [1])]
    fam = [tuple(np.asarray(v).ravel() for v in f) for f in fam]
    value = lambda P: F.add[F.add[F.cube[P[0]], F.cube[P[1]]], F.add[F.cube[P[2]], F.cube[P[3]]]]
    n_points = sum(int((value(P) == 0).sum()) for P in fam)

    def normalise(P):
        P = [np.array(v) for v in P]
        scale = np.zeros_like(P[0])
        for v in P:                                                  # the inverse of the first non-zero coordinate
            scale = np.where(scale == 0, F.inv[v], scale)
        P = [F.mul[scale, v] for v in P]
        return ((P[0] * q + P[1]) * q + P[2]) * q + P[3]

    lines = []
    shapes = [((1, 0, None, None), (0, 1, None, None)), ((1, None, 0, None), (0, 0, 1, None)), ((1, None, None, 0), (0, 0, 0, 1)),
              ((0, 1, 0, None), (0, 0, 1, None)), ((0, 1, None, 0), (0, 0, 0, 1)), ((0, 0, 1, 0), (0, 0, 0, 1))]
    total_lines = 0
    for r1, r2 in shapes:
        free = sum(v is None for v in r1 + r2)
        params = [g.ravel() for g in np.meshgrid(*([el] * free), indexing="ij")] if free else []
        m = q ** free
        it = iter(params)
        rows = [[np.full(m, v, dtype=np.int64) if v is not None else next(it) for v in r] for r in (r1, r2)]
        total_lines += m
        on = np.ones(m, dtype=bool)
        pts = [rows[1]] + [[F.add[rows[0][k], F.mul[s, rows[1][k]]] for k in range(4)] for s in range(q)]
        for P in pts:
            on &= value(P) == 0
        idx = np.nonzero(on)[0]
        if idx.size:
            ids = np.stack([normalise([v[idx] for v in P]) for P in pts], axis=1)
            lines.extend(frozenset(row) for row in ids.tolist())
    assert total_lines == (q * q + 1) * (q * q + q + 1)
    return n_points, lines, total_lines


# ---------------------------------------------------------------- small graphs
def graph_from_meeting(sets):
    n = len(sets)
    return [[i != j and bool(sets[i] & sets[j]) for j in range(n)] for i in range(n)]


def extend_isomorphism(adj1, adj2, partial):
    """A full isomorphism between two graphs (adjacency matrices) that extends the partial map {vertex: image}, or None."""
    n = len(adj1)
    if n != len(adj2):
        return None
    order, seen = list(partial), set(partial)
    queue = list(partial) or [0]
    if not partial:
        order, seen = [0], {0}
    while len(order) < n:
        while queue:
            v = queue.pop(0)
            for w in range(n):
                if adj1[v][w] and w not in seen:
                    seen.add(w)
                    order.append(w)
                    queue.append(w)
        if len(order) < n:                                           # another connected piece
            w = next(x for x in range(n) if x not in seen)
            seen.add(w)
            order.append(w)
            queue = [w]
    image, used = [None] * n, [False] * n

    def place(k):
        if k == n:
            return True
        v = order[k]
        targets = [partial[v]] if v in partial else range(n)
        for t in targets:
            if used[t]:
                continue
            if all(adj1[v][order[j]] == adj2[t][image[order[j]]] for j in range(k)):
                image[v], used[t] = t, True
                if place(k + 1):
                    return True
                used[t] = False
        image[v] = None
        return False

    return image[:] if place(0) else None


def automorphism_count(adj):
    """The number of symmetries of a graph: the product of the orbit sizes of each vertex under the symmetries
    that fix all earlier vertices."""
    n = len(adj)
    total, fixed = 1, {}
    for b in range(n):
        orbit = sum(1 for t in range(n) if t not in fixed.values() and extend_isomorphism(adj, adj, {**fixed, b: t}) is not None)
        total *= orbit
        fixed[b] = b
    return total


def cliques(adj, size):
    """Number of sets of `size` vertices that are pairwise adjacent."""
    n = len(adj)

    def grow(chosen, candidates):
        if len(chosen) == size:
            return 1
        return sum(grow(chosen + [v], [w for w in candidates if w > v and adj[v][w]]) for v in candidates)

    return grow([], list(range(n)))


# ---------------------------------------------------------------- the plane blown up at n points, as a lattice
def blow_up_classes(n, square, with_k):
    """Classes (a; b_1..b_n) = a (line) - sum b_i (exceptional curve i) with self-intersection a^2 - sum b_i^2 = square
    and intersection with the canonical class -3a + sum b_i = with_k."""
    out = set()
    for a in range(-8, 9):
        need_sum, need_sq = with_k + 3 * a, a * a - square
        if need_sq < 0 or need_sum * need_sum > n * need_sq:
            continue

        def fill(prefix, s, sq):
            left = n - len(prefix)
            if left == 0:
                if s == need_sum and sq == need_sq:
                    out.update((a,) + perm for perm in set(itertools.permutations(prefix)))
                return
            top = prefix[-1] if prefix else math.isqrt(need_sq)
            for b in range(top, -math.isqrt(need_sq - sq) - 1, -1):
                if sq + b * b <= need_sq:
                    fill(prefix + [b], s + b, sq + b * b)

        fill([], 0, 0)
    return sorted(out)


def intersect(u, v):
    return u[0] * v[0] - sum(x * y for x, y in zip(u[1:], v[1:]))


def blow_up_simple_roots(n):
    """e_i - e_(i+1) for i < n, and line - e_1 - e_2 - e_3 (for n >= 3)."""
    roots = []
    for i in range(n - 1):
        b = [0] * n
        b[i], b[i + 1] = -1, 1
        roots.append((0,) + tuple(b))
    if n >= 3:
        roots.append((1, 1, 1, 1) + (0,) * (n - 3))
    return roots


# ---------------------------------------------------------------- reflexive polygons
def reflexive_polygons(max_points=12, lowest=-12):
    """Lattice polygons with the origin as only interior lattice point, up to lattice equivalence.
    The boundary lattice points v_1, v_2, ... in order satisfy v_(i+1) = a_i v_i - v_(i-1) with a_i <= 2 (convex);
    the polygon is the cyclic sequence (a_i) up to rotation and reversal. v_1 = (1, 0), v_2 = (0, 1).
    Returns {canonical sequence: list of boundary points}."""
    found = {}

    def canonical(seq):
        k = len(seq)
        rots = [tuple(seq[(i + j) % k] for j in range(k)) for i in range(k)]
        rev = seq[::-1]
        rots += [tuple(rev[(i + j) % k] for j in range(k)) for i in range(k)]
        return min(rots)

    def go(points, seq, turned):
        # points = v_1 .. v_m; seq = a_2 .. a_(m-1); turned = angle swept from v_1 to v_m
        if abs(turned - 2 * math.pi) < 1e-9:                         # back in the direction of v_1
            if points[-1] == (1, 0) and points[-2][1] == -1 and lowest <= points[-2][0] <= 2:
                full = tuple(seq + [points[-2][0]])                  # a_1 is fixed by v_k + v_2 = a_1 v_1
                found.setdefault(canonical(full), list(points[:-1]))
            return
        if len(points) > max_points:
            return
        for a in range(2, lowest - 1, -1):
            nxt = (a * points[-1][0] - points[-2][0], a * points[-1][1] - points[-2][1])
            step = math.atan2(points[-1][0] * nxt[1] - points[-1][1] * nxt[0], points[-1][0] * nxt[0] + points[-1][1] * nxt[1])
            if turned + step > 2 * math.pi + 1e-9:                   # smaller a turns further still
                break
            go(points + [nxt], seq + [a], turned + step)

    go([(1, 0), (0, 1)], [], math.pi / 2)
    return found


def polygon_data(points, seq):
    """Vertices, dual polygon and counts for a reflexive polygon given by its boundary points in order."""
    k = len(points)
    assert all(points[i][0] * points[(i + 1) % k][1] - points[i][1] * points[(i + 1) % k][0] == 1 for i in range(k))
    vertices = [points[i] for i in range(k) if not (points[i - 1][0] + points[(i + 1) % k][0] == 2 * points[i][0]
                                                    and points[i - 1][1] + points[(i + 1) % k][1] == 2 * points[i][1])]
    dual = []
    for i in range(len(vertices)):
        (x1, y1), (x2, y2) = vertices[i], vertices[(i + 1) % len(vertices)]
        det = x1 * y2 - x2 * y1                                      # solve u.v1 = u.v2 = -1
        u = (Fraction(-(y2 - y1), det), Fraction(x2 - x1, det))
        assert u[0].denominator == 1 and u[1].denominator == 1
        dual.append((int(u[0]), int(u[1])))
    dual_boundary = sum(math.gcd(abs(dual[i][0] - dual[i - 1][0]), abs(dual[i][1] - dual[i - 1][1])) for i in range(len(dual)))
    area2 = abs(sum(points[i][0] * points[(i + 1) % k][1] - points[i][1] * points[(i + 1) % k][0] for i in range(k)))
    return {"boundary_points": k, "vertices": vertices, "dual_vertices": dual, "dual_boundary_points": dual_boundary,
            "twice_area": area2, "smooth": len(vertices) == k}
