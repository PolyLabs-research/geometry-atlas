"""Finite reflection groups as permutation groups: elements, conjugacy classes, character tables.

Elements are permutations of the root set (exact, from stop 1's orbit code); for polygon groups
whose labels have no exact number ring here, permutations of the polygon's vertices.
Composition convention: (g*h)[x] = g[h[x]].

Characters: the class sums K_j satisfy K_j K_i = sum_k c[j,i,k] K_k. Each irreducible character chi
gives numbers w_k = |C_k| chi(k) / chi(1) with  sum_k c[j,i,k] w_k = w_j w_i.  So the vectors w are
the common eigenvectors of the matrices (c[j,i,k])_{i,k}. They are found in floating point and
then certified in exact arithmetic (whole numbers, or a + b*phi).
"""
from __future__ import annotations

from math import lcm

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from atlas.coxeter import _mul_theta, gram, orbit, ring_of

PHI = (1 + 5 ** 0.5) / 2


# ---------------------------------------------------------------- generators
def generator_perms(M):
    """Each generator as a permutation; returns (list of uint8 arrays, degree, what is permuted)."""
    M = np.asarray(M)
    n, ring = len(M), ring_of(M)
    if ring is None:
        assert n == 2
        p = int(M[0, 1])
        idx = np.arange(p)
        return [((-idx) % p).astype(np.uint8), ((1 - idx) % p).astype(np.uint8)], p, "polygon vertices"
    index, rows = {}, []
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
            key = row.tobytes()
            if key not in index:
                index[key] = len(rows)
                rows.append(row)
    R = np.array(rows)
    perms = []
    for i in range(n):
        Y = R.copy()
        yi = R[:, i, :]
        for j in range(n):
            if j != i and M[i, j] > 2:
                Y[:, j, :] += yi if M[i, j] == 3 else _mul_theta(yi, ring)
        Y[:, i, :] = -yi
        perms.append(np.array([index[r.tobytes()] for r in Y], dtype=np.uint8))
    assert len(rows) < 256
    return perms, len(rows), "roots"


def reflection_matrices(M):
    N = np.linalg.cholesky(gram(M))
    n = len(N)
    return [np.eye(n) - 2 * np.outer(N[i], N[i]) for i in range(n)]


# ---------------------------------------------------------------- the group
class PermGroup:
    def __init__(self, perms, degree, expected_order, seed=7):
        self.perms, self.R = perms, degree
        rng = np.random.default_rng(seed)
        self.w = rng.integers(1, 2 ** 62, size=degree, dtype=np.uint64) * np.uint64(2) + np.uint64(1)
        self._enumerate()
        if len(self.G) != expected_order:
            raise RuntimeError(f"enumerated {len(self.G)} elements, expected {expected_order}")
        self.order = len(self.G)
        self.sort = np.argsort(self.H)
        self.Hs = self.H[self.sort]
        if len(np.unique(self.Hs)) != self.order:
            raise RuntimeError("hash collision")
        self.Ginv = np.argsort(self.G, axis=1).astype(np.uint8)

    def hsh(self, rows, weights=None):
        w = self.w if weights is None else weights
        out = []
        for a in range(0, len(rows), 100_000):
            out.append(rows[a:a + 100_000].astype(np.uint64) @ w)
        return np.concatenate(out) if out else np.zeros((0,) + w.shape[1:], dtype=np.uint64)

    def lookup(self, hashes):
        pos = np.searchsorted(self.Hs, hashes)
        pos = np.minimum(pos, self.order - 1)
        if not (self.Hs[pos] == hashes).all():
            raise RuntimeError("element not found")
        return self.sort[pos]

    def _enumerate(self):
        ident = np.arange(self.R, dtype=np.uint8)[None, :]
        chunks, hs, parent, gen = [ident], [self.hsh(ident)], [np.array([-1])], [np.array([-1])]
        depths, layer = [np.array([0])], 0
        seen = hs[0].copy()
        frontier, base, total = ident, 0, 1
        while len(frontier):
            cand = np.concatenate([frontier[:, s] for s in self.perms])
            cpar = np.concatenate([np.arange(base, base + len(frontier))] * len(self.perms))
            cgen = np.repeat(np.arange(len(self.perms)), len(frontier))
            hh = self.hsh(cand)
            uh, first = np.unique(hh, return_index=True)
            pos = np.minimum(np.searchsorted(seen, uh), len(seen) - 1)
            sel = np.sort(first[seen[pos] != uh])
            base = total
            frontier = cand[sel]
            layer += 1
            if len(sel):
                depths.append(np.full(len(sel), layer))
                chunks.append(frontier)
                hs.append(hh[sel])
                parent.append(cpar[sel])
                gen.append(cgen[sel])
                seen = np.sort(np.concatenate([seen, hh[sel]]))
                total += len(sel)
        self.G = np.concatenate(chunks)
        self.H = np.concatenate(hs)
        self.parent = np.concatenate(parent)
        self.gen = np.concatenate(gen)
        self.depth = np.concatenate(depths)          # length of each element in the generators

    def descents(self):
        """Number of generators s with length(w*s) < length(w), for every element w."""
        out = np.zeros(self.order, dtype=np.int64)
        for s in self.perms:
            out += self.depth[self.lookup(self.hsh(self.G[:, s]))] < self.depth
        return out

    def word(self, i):
        out = []
        while self.parent[i] >= 0:
            out.append(int(self.gen[i]))
            i = int(self.parent[i])
        return out[::-1]

    def index_of(self, perm):
        return int(self.lookup(self.hsh(np.asarray(perm, dtype=np.uint8)[None, :]))[0])

    # ---- conjugacy classes
    def classes(self):
        m = self.order
        rows, cols = [], []
        for s in self.perms:
            j = self.lookup(self.hsh(s[self.G[:, s]]))
            rows.append(np.arange(m))
            cols.append(j)
        g = coo_matrix((np.ones(m * len(self.perms), dtype=np.int8), (np.concatenate(rows), np.concatenate(cols))), shape=(m, m))
        r, lab = connected_components(g, directed=False)
        first = np.full(r, m, dtype=np.int64)
        np.minimum.at(first, lab, np.arange(m))
        size = np.bincount(lab, minlength=r)
        ords = np.array([perm_order(self.G[i]) for i in first])
        rank = np.lexsort((first, size, ords))          # identity first, then by element order, size, first index
        new = np.empty(r, dtype=np.int64)
        new[rank] = np.arange(r)
        self.cls = new[lab]
        self.reps = first[rank]
        self.sizes = size[rank]
        self.orders = ords[rank]
        self.r = r
        self.inv_class = self.cls[self.lookup(self.hsh(self.Ginv[self.reps]))]
        sq = np.take_along_axis(self.G[self.reps], self.G[self.reps], axis=1)
        self.sq_class = self.cls[self.lookup(self.hsh(sq))]
        return r

    def structure_constants(self):
        """a[j,i,k] = number of (x, y, z) in C_j x C_i x C_k with x*y = z."""
        r = self.r
        zinv = self.Ginv[self.reps]                      # (r, R)
        Wk = self.w[zinv].T.copy()                       # (R, r): hash of x^-1 * z_k = xinv . w[z_k^-1]
        a = np.zeros((r, r, r), dtype=np.int64)
        for j in range(r):
            members = np.where(self.cls == j)[0]
            hm = self.hsh(self.Ginv[members], Wk)        # (|C_j|, r)
            lab = self.cls[self.lookup(hm.ravel())].reshape(hm.shape)
            for k in range(r):
                a[j, :, k] = np.bincount(lab[:, k], minlength=r) * self.sizes[k]
        return a


def perm_order(p):
    seen, out = np.zeros(len(p), dtype=bool), 1
    for s in range(len(p)):
        if not seen[s]:
            k, x = 0, s
            while not seen[x]:
                seen[x] = True
                x = p[x]
                k += 1
            out = lcm(out, k)
    return out


# ---------------------------------------------------------------- characters
def characters_float(a, sizes, order, seed=11):
    """Character table (rows = characters, columns = classes) in floating point, from the class algebra."""
    r = len(sizes)
    if not np.array_equal(a, a.transpose(0, 2, 1)):
        raise RuntimeError("structure constants are not symmetric: some class is not its own inverse")
    rng = np.random.default_rng(seed)
    t = rng.random(r)
    root = np.sqrt(sizes.astype(float))
    S = np.einsum("j,jik->ik", t, a.astype(float)) / np.outer(root, root)
    vals, U = np.linalg.eigh(S)
    gap = np.diff(np.sort(vals)).min() / max(1.0, np.abs(vals).max())
    V = U * root[:, None]                                # column c: w_k up to scale
    V = V / V[0, :]                                      # identity class is index 0, w_0 = 1
    deg = np.sqrt(order / (V ** 2 / sizes[:, None]).sum(axis=0))
    X = (deg[None, :] * V / sizes[:, None]).T            # X[chi, k]
    idx = np.lexsort((np.arange(r), -X[:, 1] if r > 1 else np.zeros(r), np.round(deg)))
    return X[idx], float(gap)


def recognise(x, tol=1e-6):
    """A float as a whole number or a + b*phi. Returns (a, b) or None."""
    if abs(x - round(x)) < tol:
        return int(round(x)), 0
    for b in sorted(range(-60, 61), key=abs):
        if b:
            aa = x - b * PHI
            if abs(aa - round(aa)) < tol:
                return int(round(aa)), b
    return None


def zphi_mul(x, y):
    """(a + b phi)(c + d phi) on arrays of pairs [..., 2]; phi^2 = phi + 1."""
    a, b, c, d = x[..., 0], x[..., 1], y[..., 0], y[..., 1]
    return np.stack([a * c + b * d, a * d + b * c + b * d], axis=-1)


def certify_exact(E, a, sizes, order):
    """E[chi, k, 2] = exact values a + b*phi. Checks, in exact arithmetic, for every character:
    norm 1, mutual orthogonality, and the class-algebra equations
        chi(1) * sum_k a[j,i,k] chi(k) = |C_j| |C_i| chi(j) chi(i)   for all j, i."""
    E = E.astype(object)
    sz = np.array([int(s) for s in sizes], dtype=object)
    r = len(sizes)
    ok_norm = ok_orth = ok_alg = True
    for p in range(r):
        for q in range(p, r):
            prod = zphi_mul(E[p], E[q])
            tot = (prod[:, 0] * sz).sum(), (prod[:, 1] * sz).sum()
            want = (order, 0) if p == q else (0, 0)
            if tot != want:
                if p == q:
                    ok_norm = False
                else:
                    ok_orth = False
    A = a.astype(object)
    for p in range(r):
        chi, d = E[p], E[p][0]
        lhs0 = np.einsum("jik,k->ji", A, chi[:, 0])
        lhs1 = np.einsum("jik,k->ji", A, chi[:, 1])
        lhs = zphi_mul(np.stack([lhs0, lhs1], -1), np.broadcast_to(d, (r, r, 2)))
        outer = zphi_mul(chi[:, None, :], chi[None, :, :])
        rhs = outer * (sz[:, None] * sz[None, :])[..., None]
        if not (lhs == rhs).all():
            ok_alg = False
    return ok_norm, ok_orth, ok_alg


def certify_float(X, a, sizes, order):
    """The same three checks in floating point; returns the largest relative error."""
    r = len(sizes)
    gramm = (X * sizes[None, :]) @ X.T / order
    e1 = np.abs(gramm - np.eye(r)).max()
    e2 = 0.0
    for p in range(r):
        chi = X[p]
        lhs = chi[0] * np.einsum("jik,k->ji", a.astype(float), chi)
        rhs = np.outer(sizes * chi, sizes * chi)
        e2 = max(e2, np.abs(lhs - rhs).max() / max(1.0, np.abs(rhs).max()))
    return float(max(e1, e2))


# ---------------------------------------------------------------- degrees by a second route
def partitions(n, largest=None):
    largest = n if largest is None else largest
    if n == 0:
        yield ()
        return
    for k in range(min(n, largest), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def hook_dimension(lam):
    """Number of standard Young tableaux of shape lam (hook length formula)."""
    n = sum(lam)
    if n == 0:
        return 1
    conj = [sum(1 for x in lam if x > j) for j in range(lam[0])]
    num, den = 1, 1
    for k in range(2, n + 1):
        num *= k
    for i, row in enumerate(lam):
        for j in range(row):
            den *= (row - j - 1) + (conj[j] - i - 1) + 1
    return num // den


def binom(n, k):
    out = 1
    for i in range(k):
        out = out * (n - i) // (i + 1)
    return out


def degrees_by_rule(name):
    """Degrees of the irreducible characters from the classical combinatorial rules, or None."""
    if name.startswith("I2("):
        p = int(name[3:-1])
        return sorted([1, 1] + [2] * ((p - 1) // 2) if p % 2 else [1, 1, 1, 1] + [2] * ((p - 2) // 2))
    fam, n = name[0], int(name[1:])
    if fam == "A":
        return sorted(hook_dimension(lam) for lam in partitions(n + 1))
    if fam in "BD":
        pairs = [(a, b) for k in range(n + 1) for a in partitions(k) for b in partitions(n - k)]
        if fam == "B":
            return sorted(binom(n, sum(a)) * hook_dimension(a) * hook_dimension(b) for a, b in pairs)
        out = []
        for a, b in pairs:
            d = binom(n, sum(a)) * hook_dimension(a) * hook_dimension(b)
            if a == b:
                out += [d // 2, d // 2]
            elif a < b:
                out.append(d)
        return sorted(out)
    return None
