"""Coxeter diagrams, reflection groups and Wythoff polytopes.

A diagram is an integer matrix M: M[i][i] = 1, M[i][j] = 2 for no edge, else the edge label.
Its Gram matrix is G[i][j] = -cos(pi / M[i][j]): the unit normals of the mirrors.

Points are held in "mirror coordinates": y[j] = <x, normal j> = signed distance to mirror j.
Reflection i sends y[j] -> y[j] + 2cos(pi/M[i][j]) * y[i] for j != i, and y[i] -> -y[i].
With labels in {2,3} plus one of 4, 5, 6 this is exact arithmetic on pairs of integers
(a, b) meaning a + b*theta, theta = sqrt(2), golden ratio, or sqrt(3).
"""
from __future__ import annotations

import hashlib
import itertools
from math import cos, pi, sqrt

import numpy as np

TOL = 1e-9
THETA = {"int": 0.0, "sqrt2": sqrt(2.0), "phi": (1 + sqrt(5.0)) / 2, "sqrt3": sqrt(3.0)}


# ---------------------------------------------------------------- diagrams
def from_edges(n, edges):
    M = np.full((n, n), 2, dtype=np.int64)
    np.fill_diagonal(M, 1)
    for i, j, m in edges:
        M[i, j] = M[j, i] = m
    return M


def path(labels):
    return from_edges(len(labels) + 1, [(i, i + 1, m) for i, m in enumerate(labels)])


def star(arms):
    """Node 0 is the centre; arms are path lengths hanging off it."""
    edges, k = [], 1
    for a in arms:
        prev = 0
        for _ in range(a):
            edges.append((prev, k, 3))
            prev = k
            k += 1
    return from_edges(k, edges)


def finite_refs(rank):
    """Named finite diagrams of a given rank, in the node order fixed in the predictions."""
    n, out = rank, {}
    out[f"A{n}"] = path([3] * (n - 1))
    if n >= 2:
        out[f"B{n}"] = path([4] + [3] * (n - 2))
    if n >= 4:
        out[f"D{n}"] = from_edges(n, [(i, i + 1, 3) for i in range(n - 2)] + [(n - 3, n - 1, 3)])
    if n in (6, 7, 8):
        out[f"E{n}"] = from_edges(n, [(i, i + 1, 3) for i in range(n - 2)] + [(2, n - 1, 3)])
    if n == 4:
        out["F4"] = path([3, 4, 3])
        out["H4"] = path([5, 3, 3])
    if n == 3:
        out["H3"] = path([5, 3])
    return out


def polygon_ref(p):
    return path([p])


def polygon_name(p):
    return {3: "A2", 4: "B2"}.get(p, f"I2({p})")


def affine_refs(rank):
    """Named flat-space (affine) diagrams with `rank` nodes: the group ~X_(rank-1)."""
    n, out = rank - 1, {}
    if n >= 2:
        out[f"~A{n}"] = from_edges(n + 1, [(i, (i + 1) % (n + 1), 3) for i in range(n + 1)])
        out[f"~C{n}"] = path([4] + [3] * (n - 2) + [4])
    if n >= 3:
        out[f"~B{n}"] = from_edges(n + 1, [(0, 1, 4)] + [(i, i + 1, 3) for i in range(1, n - 1)] + [(n - 2, n, 3)])
    if n >= 4:
        out[f"~D{n}"] = from_edges(n + 1, [(i, i + 1, 3) for i in range(n - 2)] + [(1, n - 1, 3), (n - 3, n, 3)])
    if n == 2:
        out["~G2"] = path([6, 3])
    if n == 4:
        out["~F4"] = path([3, 3, 4, 3])
    if n == 6:
        out["~E6"] = star([2, 2, 2])
    if n == 7:
        out["~E7"] = star([3, 3, 1])
    if n == 8:
        out["~E8"] = star([5, 2, 1])
    return out


def iso(M1, M2):
    """A relabelling of M1's nodes onto M2's that preserves every label, or None."""
    n = len(M1)
    if n != len(M2):
        return None
    s1 = [tuple(sorted(map(int, M1[i]))) for i in range(n)]
    s2 = [tuple(sorted(map(int, M2[i]))) for i in range(n)]
    if sorted(s1) != sorted(s2):
        return None
    perm, used = [-1] * n, [False] * n

    def bt(i):
        if i == n:
            return True
        for j in range(n):
            if not used[j] and s1[i] == s2[j] and all(M1[i][k] == M2[j][perm[k]] for k in range(i)):
                perm[i], used[j] = j, True
                if bt(i + 1):
                    return True
                used[j] = False
        return False

    return perm if bt(0) else None


def gram(M):
    M = np.asarray(M)
    G = -np.cos(np.pi / M)
    G[M == 2] = 0.0
    np.fill_diagonal(G, 1.0)
    return G


def components(M):
    n, seen, out = len(M), set(), []
    for s in range(n):
        if s in seen:
            continue
        comp, stack = [], [s]
        seen.add(s)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in range(n):
                if v not in seen and v != u and M[u][v] > 2:
                    seen.add(v)
                    stack.append(v)
        out.append(sorted(comp))
    return out


# ---------------------------------------------------------------- classification
def extend(D, lmax=7, chunk=200_000):
    """Attach one new node to the finite connected diagram D in every possible way
    (labels 2..lmax to each old node, not all 2) and sort the results.

    D is positive definite, so the new Gram matrix C has det C = det D * s with
    s = 1 - c^T D^-1 c.  s > 0: finite.  s = 0: flat (affine).  s < 0: one negative
    direction; it is compact hyperbolic (Lanner) if removing any one old node leaves
    a positive definite matrix, tested the same way.
    """
    n = len(D)
    G0 = gram(D)
    Ginv = np.linalg.inv(G0)
    subs = []
    for j in range(n):
        idx = [k for k in range(n) if k != j]
        subs.append((idx, np.linalg.inv(G0[np.ix_(idx, idx)]) if idx else None))
    labels = np.arange(2, lmax + 1)
    cosv = -np.cos(np.pi / labels)
    cosv[0] = 0.0
    hits = {"finite": [], "affine": [], "lanner": []}
    tested = 0
    it = itertools.product(range(len(labels)), repeat=n)
    while True:
        block = list(itertools.islice(it, chunk))
        if not block:
            break
        idx = np.array(block, dtype=np.int64)
        idx = idx[idx.any(axis=1)]
        if not len(idx):
            continue
        tested += len(idx)
        c = cosv[idx]
        s = 1.0 - np.einsum("ij,jk,ik->i", c, Ginv, c)
        kind = np.where(s > TOL, 0, np.where(s >= -TOL, 1, 2))
        neg = np.where(kind == 2)[0]
        if len(neg) and n >= 2:
            ok = np.ones(len(neg), dtype=bool)
            for sub_idx, inv in subs:
                cj = c[neg][:, sub_idx]
                ok &= (1.0 - np.einsum("ij,jk,ik->i", cj, inv, cj)) > TOL
            lan = neg[ok]
        else:
            lan = np.array([], dtype=np.int64)
        for name, rows in (("finite", np.where(kind == 0)[0]), ("affine", np.where(kind == 1)[0]), ("lanner", lan)):
            for r in rows:
                M = np.full((n + 1, n + 1), 2, dtype=np.int64)
                M[:n, :n] = D
                M[n, n] = 1
                M[n, :n] = M[:n, n] = labels[idx[r]]
                hits[name].append(M)
    return hits, tested


def classify(max_rank=9, lmax=7, log=print):
    """All connected diagrams of rank <= max_rank, labels <= lmax, that are finite, flat or
    compact hyperbolic, up to relabelling. Every such diagram is a one-node extension of a
    connected finite one (remove a node that does not disconnect it)."""
    out = {"finite": {1: [from_edges(1, [])]}, "affine": {1: []}, "lanner": {1: []}, "tested": {1: 0}, "raw_hits": {1: {}}}
    for r in range(2, max_rank + 1):
        cls = {"finite": [], "affine": [], "lanner": []}
        raw = {"finite": 0, "affine": 0, "lanner": 0}
        tested = 0
        for D in out["finite"][r - 1]:
            hits, t = extend(D, lmax=lmax)
            tested += t
            for kind in cls:
                raw[kind] += len(hits[kind])
                for M in hits[kind]:
                    if not any(iso(M, X) is not None for X in cls[kind]):
                        cls[kind].append(M)
        for kind in cls:
            out[kind][r] = cls[kind]
        out["tested"][r] = tested
        out["raw_hits"][r] = raw
        log(f"rank {r}: tested {tested:,} diagrams -> finite {len(cls['finite'])}, flat {len(cls['affine'])}, compact hyperbolic {len(cls['lanner'])}")
    return out


def eigen_kind(M):
    """Independent re-check of a diagram's kind from the eigenvalues of its Gram matrix."""
    ev = np.linalg.eigvalsh(gram(M))
    neg, zero = int((ev < -TOL).sum()), int((np.abs(ev) <= TOL).sum())
    if neg == 0 and zero == 0:
        return "finite"
    if neg == 0 and zero == 1:
        return "affine"
    if neg == 1 and zero == 0:
        return "lorentzian"
    return "other"


# ---------------------------------------------------------------- exact orbits
def ring_of(M):
    labs = set(int(x) for x in np.asarray(M)[np.triu_indices(len(M), 1)]) - {2, 3}
    if not labs:
        return "int"
    if labs == {4}:
        return "sqrt2"
    if labs == {5}:
        return "phi"
    if labs == {6}:
        return "sqrt3"
    return None


def _mul_theta(a, ring):
    x, y = a[..., 0], a[..., 1]
    if ring == "sqrt2":
        return np.stack([2 * y, x], -1)
    if ring == "sqrt3":
        return np.stack([3 * y, x], -1)
    if ring == "phi":
        return np.stack([y, x + y], -1)
    raise ValueError(ring)


def orbit(M, start, cap=None):
    """Exact orbit of a point under the reflection group of M.

    start: integer array (n, 2), mirror coordinates as a + b*theta.
    Returns an integer array (size, n, 2), or None if the orbit passes `cap`.
    """
    M = np.asarray(M)
    ring, n = ring_of(M), len(M)
    if ring is None:
        raise ValueError("no exact ring for these labels")
    first = np.asarray(start, dtype=np.int64).reshape(1, n, 2)
    seen = {first.tobytes()}
    chunks, frontier = [first], first
    nb = [[(j, int(M[i, j])) for j in range(n) if j != i and M[i, j] > 2] for i in range(n)]
    while len(frontier):
        fresh = []
        for i in range(n):
            Y = frontier.copy()
            yi = frontier[:, i, :]
            for j, m in nb[i]:
                Y[:, j, :] += yi if m == 3 else _mul_theta(yi, ring)
            Y[:, i, :] = -yi
            for row in Y:
                k = row.tobytes()
                if k not in seen:
                    seen.add(k)
                    fresh.append(row)
        if cap is not None and len(seen) > cap:
            return None
        frontier = np.array(fresh, dtype=np.int64).reshape(len(fresh), n, 2)
        if len(fresh):
            chunks.append(frontier)
    return np.concatenate(chunks)


def orbit_float(M, y0, cap=100_000):
    """Float orbit for label sets with no exact ring here (polygons with p >= 7 only)."""
    M = np.asarray(M)
    n, G = len(M), gram(M)
    first = np.asarray(y0, dtype=float)
    key = lambda v: tuple(np.rint(v * 1e6).astype(np.int64))
    seen, pts, frontier = {key(first)}, [first], [first]
    while frontier:
        nxt = []
        for y in frontier:
            for i in range(n):
                z = y - 2 * y[i] * G[i]
                k = key(z)
                if k not in seen:
                    seen.add(k)
                    pts.append(z)
                    nxt.append(z)
        if len(seen) > cap:
            return None
        frontier = nxt
    return np.array(pts)


def start_point(n, ringed):
    y = np.zeros((n, 2), dtype=np.int64)
    for i in ringed:
        y[i, 0] = 1
    return y


def to_float(M, Y):
    """Exact mirror coordinates (size, n, 2) -> Cartesian coordinates (size, n)."""
    th = THETA[ring_of(M)]
    y = Y[..., 0] + th * Y[..., 1]
    N = np.linalg.cholesky(gram(M))  # rows are the unit normals
    return np.linalg.solve(N, y.T).T


def orbit_size(M, ringed, cap=None):
    M = np.asarray(M)
    if ring_of(M) is None:
        y = np.zeros(len(M))
        y[list(ringed)] = 1.0
        o = orbit_float(M, y)
    else:
        o = orbit(M, start_point(len(M), ringed), cap=cap)
    return None if o is None else len(o)


# ---------------------------------------------------------------- group data
_ORDER = {}


def order(M):
    """Group order, route 1: |W| = (orbit of a point lying on every mirror but one) x |W of the rest|,
    applied node by node. Uses the theorem that the stabiliser of such a point is generated by
    the mirrors through it."""
    M = np.asarray(M, dtype=np.int64)
    n = len(M)
    if n == 0:
        return 1
    key = (n, M.tobytes())
    if key in _ORDER:
        return _ORDER[key]
    comps = components(M)
    if len(comps) > 1:
        val = 1
        for c in comps:
            val *= order(M[np.ix_(c, c)])
    elif n == 1:
        val = 2
    else:
        deg = [(M[i] > 2).sum() for i in range(n)]
        leaves = [i for i in range(n) if deg[i] == 1] or list(range(n))
        size = leaf = None
        for cap in (3_000, 400_000, None):
            for i in leaves:
                size = orbit_size(M, [i], cap=cap)
                if size is not None:
                    leaf = i
                    break
            if size is not None:
                break
        rest = [k for k in range(n) if k != leaf]
        val = size * order(M[np.ix_(rest, rest)])
    _ORDER[key] = val
    return val


def coxeter_data(M):
    """Coxeter number h, exponents and degrees from the eigenvalues of a Coxeter element.
    Route 2 to the order: the product of the degrees."""
    M = np.asarray(M)
    n = len(M)
    N = np.linalg.cholesky(gram(M))
    C = np.eye(n)
    for i in range(n):
        C = C @ (np.eye(n) - 2 * np.outer(N[i], N[i]))
    P, h = np.eye(n), None
    for k in range(1, 400):
        P = P @ C
        if np.abs(P - np.eye(n)).max() < 1e-8:
            h = k
            break
    if h is None:
        raise RuntimeError("Coxeter element has no small order")
    ang = np.mod(np.angle(np.linalg.eigvals(C)) / (2 * pi), 1.0) * h
    exps = sorted(int(round(a)) for a in ang)
    if max(abs(a - round(a)) for a in ang) > 1e-6 or min(exps) < 1:
        raise RuntimeError("exponents are not whole numbers")
    degrees = [e + 1 for e in exps]
    prod = 1
    for d in degrees:
        prod *= d
    return {"h": h, "exponents": exps, "degrees": degrees, "order_from_degrees": prod}


def count_reflections(M):
    """Number of mirrors = half the number of roots, the roots being the orbit of the simple ones."""
    M = np.asarray(M)
    n, ring = len(M), ring_of(M)
    if ring is None:  # a polygon group I2(p): p mirrors, counted from the float orbit
        G = gram(M)
        pts = set()
        for k in range(n):
            o = orbit_float(M, 2 * G[k])
            pts |= {tuple(np.rint(v * 1e6).astype(np.int64)) for v in o}
        return len(pts) // 2
    roots = set()
    for k in range(n):
        y = np.zeros((n, 2), dtype=np.int64)
        for j in range(n):
            if j == k:
                y[j, 0] = 2
            elif M[k, j] == 3:
                y[j, 0] = -1
            elif M[k, j] > 3:
                y[j, 1] = -1
        for row in orbit(M, y):
            roots.add(row.tobytes())
    return len(roots) // 2


# ---------------------------------------------------------------- Wythoff polytopes
class Group:
    """A finite reflection group with the bookkeeping needed for Wythoff's construction.
    Subsets of nodes are bit masks: bit i = node i."""

    def __init__(self, name, M):
        self.name, self.M, self.n = name, np.asarray(M, dtype=np.int64), len(M)
        self.full = (1 << self.n) - 1
        self.adj = [sum(1 << j for j in range(self.n) if j != i and self.M[i, j] > 2) for i in range(self.n)]
        self.G = gram(self.M)
        self._ord, self._comp, self._node = {}, {}, {}

    def nodes(self, mask):
        return [i for i in range(self.n) if mask >> i & 1]

    def order(self, mask):
        if mask not in self._ord:
            idx = self.nodes(mask)
            self._ord[mask] = order(self.M[np.ix_(idx, idx)])
        return self._ord[mask]

    def comps(self, mask):
        if mask not in self._comp:
            out, left = [], mask
            while left:
                seed = left & -left
                comp, grow = 0, seed
                while grow:
                    comp |= grow
                    nxt = 0
                    for i in self.nodes(grow):
                        nxt |= self.adj[i]
                    grow = nxt & mask & ~comp
                out.append(comp)
                left &= ~comp
            self._comp[mask] = out
        return self._comp[mask]

    def nbr(self, mask):
        out = 0
        for i in self.nodes(mask):
            out |= self.adj[i]
        return out

    def valid(self, K, R):
        """K spans a face of the polytope ringed at R iff every connected piece of K holds a ring."""
        return all(c & R for c in self.comps(K))

    def face_count(self, inside, K, R):
        """Number of faces of type K in the polytope (inside, R & inside):
        |W_inside| / (|W_K| * |W_K'|), K' = unringed nodes of `inside` outside K and not joined to K."""
        Kp = inside & ~R & ~K & ~self.nbr(K)
        num, den = self.order(inside), self.order(K) * self.order(Kp)
        if num % den:
            raise RuntimeError("coset count is not a whole number")
        return num // den

    def fvector(self, R):
        f = [0] * (self.n + 1)
        for K in range(self.full + 1):
            if self.valid(K, R):
                f[bin(K).count("1")] += self.face_count(self.full, K, R)
        return f  # f[k] = number of k-faces; f[n] = 1

    def face_types(self, R):
        """Per face type: (dimension, K mask, count)."""
        return [(bin(K).count("1"), K, self.face_count(self.full, K, R))
                for K in range(self.full + 1) if self.valid(K, R)]

    def circum2(self, K, RK):
        """Squared circumradius of the polytope (K, RK) when its edges have length 2."""
        idx = self.nodes(K)
        if not idx:
            return 0.0
        r = np.array([1.0 if RK >> i & 1 else 0.0 for i in idx])
        return float(r @ np.linalg.solve(self.G[np.ix_(idx, idx)], r))

    def node(self, K, RK):
        """Geometric invariants of the polytope (K, RK): dimension, vertices, circumradius, facets."""
        key = (K, RK)
        if key not in self._node:
            dim = bin(K).count("1")
            facets = []
            for v in self.nodes(K):
                K2 = K & ~(1 << v)
                if self.valid(K2, RK):
                    facets.append((K2, RK & K2, self.face_count(K, K2, RK)))
            self._node[key] = {"dim": dim, "V": self.order(K) // self.order(K & ~RK),
                               "r2": self.circum2(K, RK), "facets": facets}
            for K2, R2, _ in facets:
                self.node(K2, R2)
        return self._node[key]


def cluster_values(values, gap=1e-6):
    """Map nearly equal floats to one integer id. Returns (function, smallest gap between clusters)."""
    v = np.array(sorted(values))
    if not len(v):
        return (lambda x: 0), None
    breaks = np.where(np.diff(v) > gap)[0]
    starts = np.concatenate([[v[0]], v[breaks + 1]])
    gaps = np.diff(v)[breaks]
    min_gap = float(gaps.min()) if len(gaps) else None

    def cid(x):
        return int(np.searchsorted(starts, x + gap / 2, side="right") - 1)

    return cid, min_gap


def fingerprint(group, K, RK, cid, memo):
    """A congruence invariant of the polytope (K, RK): dimension, vertex count, circumradius
    (edge 2) and, recursively, how many facets of each fingerprint it has."""
    key = (group.name, K, RK)
    if key not in memo:
        nd = group.node(K, RK)
        agg = {}
        for K2, R2, cnt in nd["facets"]:
            fp = fingerprint(group, K2, R2, cid, memo)
            agg[fp] = agg.get(fp, 0) + cnt
        body = repr((nd["dim"], nd["V"], cid(nd["r2"]), sorted(agg.items())))
        memo[key] = hashlib.sha1(body.encode()).hexdigest()[:16]
    return memo[key]


def ring_string(n, R):
    return "".join("1" if R >> i & 1 else "0" for i in range(n))


def schlafli(M, R):
    """Schlafli symbol if the diagram is a path ringed at one end only, else None."""
    M = np.asarray(M)
    n = len(M)
    if bin(R).count("1") != 1:
        return None
    deg = [(M[i] > 2).sum() for i in range(n)]
    if n == 1:
        return []
    if sorted(deg) != [1, 1] + [2] * (n - 2):
        return None
    start = R.bit_length() - 1
    if deg[start] != 1:
        return None
    sym, prev, cur = [], -1, start
    for _ in range(n - 1):
        nxt = [j for j in range(n) if j != cur and j != prev and M[cur, j] > 2][0]
        sym.append(int(M[cur, nxt]))
        prev, cur = cur, nxt
    return sym


def coords(M, R_nodes):
    """Cartesian vertex coordinates (edge length 2) of the Wythoff polytope ringed at R_nodes."""
    M = np.asarray(M)
    if ring_of(M) is None:
        y0 = np.zeros(len(M))
        y0[list(R_nodes)] = 1.0
        y = orbit_float(M, y0)
        return np.linalg.solve(np.linalg.cholesky(gram(M)), y.T).T
    return to_float(M, orbit(M, start_point(len(M), R_nodes)))
