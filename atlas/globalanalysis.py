"""Tools for stop 20: Laplace operators on cell complexes, spectra of vertex graphs and of spherical space forms,
Morse counts on polytopes and on spaces of paths, Lefschetz numbers, critical points of perturbed singularities,
angle defects.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.spatial import ConvexHull

from atlas.rings import Polynomials
from atlas.topology import qmul


# ---------------------------------------------------------------- Laplace operators on a chain complex
def dense(rows, n_cols):
    """A boundary matrix given as rows {column: value} as a dense array."""
    M = np.zeros((len(rows), n_cols))
    for i, r in enumerate(rows):
        for j, v in r.items():
            M[i, j] = v
    return M


def laplace_spectra(cells, D):
    """Eigenvalues of the Laplace operator on k-chains, k = 0 .. top. D[k - 1] maps k-chains to (k-1)-chains."""
    out = []
    for k in range(len(cells)):
        L = np.zeros((cells[k], cells[k]))
        if k >= 1:
            L += D[k - 1].T @ D[k - 1]
        if k < len(cells) - 1:
            L += D[k] @ D[k].T
        out.append(np.linalg.eigvalsh(L))
    return out


def supertrace(spectra, t):
    return float(sum((-1) ** k * np.exp(-t * np.clip(ev, 0, None)).sum() for k, ev in enumerate(spectra)))


def grouped(values, tol=1e-8):
    """Sorted values as [[value, multiplicity]], joining values closer than tol."""
    out = []
    for v in sorted(float(x) for x in values):
        if out and abs(v - out[-1][0]) < tol:
            out[-1][1] += 1
        else:
            out.append([v, 1])
    return out


def same_spectrum(a, b, tol=1e-8):
    """Two lists [[value, multiplicity]] agree (zero multiplicities dropped)."""
    a = sorted([list(x) for x in a if x[1]])
    b = sorted([list(x) for x in b if x[1]])
    return len(a) == len(b) and all(abs(x[0] - y[0]) < tol and x[1] == y[1] for x, y in zip(a, b))


# ---------------------------------------------------------------- vertex graphs of polytopes with equal edges
def edges_of(X, rel=1e-6):
    """Pairs of points at the smallest distance."""
    X = np.asarray(X, dtype=float)
    n = len(X)
    sq = (X * X).sum(axis=1)
    best, pairs = math.inf, []
    for a in range(0, n, 1024):
        d2 = sq[a:a + 1024, None] + sq[None, :] - 2 * X[a:a + 1024] @ X.T
        d2[np.arange(len(d2)), np.arange(a, a + len(d2))] = np.inf
        best = min(best, float(d2.min()))
    for a in range(0, n, 1024):
        d2 = sq[a:a + 1024, None] + sq[None, :] - 2 * X[a:a + 1024] @ X.T
        i, j = np.where(d2 < best * (1 + rel) + 1e-12)
        keep = (i + a) < j
        pairs.append(np.stack([i[keep] + a, j[keep]], axis=1))
    return np.concatenate(pairs)


def graph_laplacian(n, edges):
    L = np.zeros((n, n))
    for i, j in edges:
        L[i, j] -= 1
        L[j, i] -= 1
        L[i, i] += 1
        L[j, j] += 1
    return L


def descending_counts(n, edges, heights):
    """How many vertices have exactly j lower neighbours, j = 0 .. largest degree."""
    lower = np.zeros(n, dtype=int)
    i, j = edges[:, 0], edges[:, 1]
    np.add.at(lower, i, heights[j] < heights[i])
    np.add.at(lower, j, heights[i] < heights[j])
    return np.bincount(lower).tolist()


# ---------------------------------------------------------------- spectra of quotients of the 3-sphere
def chebyshev_products(re_a, re_b, top):
    """m_k = mean over the group of U_k(Re a) U_k(Re b), k = 0 .. top (as floats)."""
    xa, xb = np.asarray(re_a, dtype=float), np.asarray(re_b, dtype=float)
    ua0, ua1 = np.ones_like(xa), 2 * xa
    ub0, ub1 = np.ones_like(xb), 2 * xb
    out = [float((ua0 * ub0).mean())]
    for _ in range(top):
        out.append(float((ua1 * ub1).mean()))
        ua0, ua1 = ua1, 2 * xa * ua1 - ua0
        ub0, ub1 = ub1, 2 * xb * ub1 - ub0
    return np.array(out)


def rotation_matrix(a, b):
    """The 4 x 4 matrix of x -> a x b^-1 on quaternions (a, b unit quaternions)."""
    binv = (b[0], -b[1], -b[2], -b[3])
    cols = [qmul(qmul(a, e), binv) for e in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    return np.array(cols, dtype=float).T


class QuaternaryForms:
    """Forms of degree 0 .. top in four variables, and the action of 4 x 4 matrices on them by substitution."""

    def __init__(self, top):
        self.top = top
        self.mons = [[e for e in itertools.product(range(k + 1), repeat=4) if sum(e) == k] for k in range(top + 1)]
        self.index = [{e: i for i, e in enumerate(m)} for m in self.mons]
        self.first, self.parent, self.times = [None], [None], [None]
        for k in range(1, top + 1):
            first = [next(i for i in range(4) if e[i]) for e in self.mons[k]]
            parent = [self.index[k - 1][tuple(x - (i == f) for i, x in enumerate(e))] for e, f in zip(self.mons[k], first)]
            times = [[self.index[k][tuple(x + (i == j) for i, x in enumerate(e))] for e in self.mons[k - 1]] for j in range(4)]
            self.first.append(np.array(first))
            self.parent.append(np.array(parent))
            self.times.append([np.array(t) for t in times])

    def substitution(self, R):
        """S[k][:, m] = coefficients of the monomial m of degree k after x_i -> sum_j R[i, j] x_j."""
        S = [np.ones((1, 1))]
        for k in range(1, self.top + 1):
            prev = S[-1][:, self.parent[k]]
            new = np.zeros((len(self.mons[k]), len(self.mons[k])))
            for j in range(4):
                new[self.times[k][j], :] += prev * R[self.first[k], j][None, :]
            S.append(new)
        return S

    def invariants(self, matrices):
        """For a finite group of matrices: the dimension of invariant forms of each degree, by averaging, with the
        largest error of the averaged operator from being a projection."""
        acc = None
        for R in matrices:
            S = self.substitution(R)
            acc = S if acc is None else [a + s for a, s in zip(acc, S)]
        dims, err = [], 0.0
        for P in acc:
            P = P / len(matrices)
            dims.append(float(np.trace(P)))
            err = max(err, float(np.abs(P @ P - P).max()))
        return dims, err


# ---------------------------------------------------------------- geodesics on spheres as critical points of the energy
def geodesic_hessian(n, length, segments=60, h=1e-4):
    """The second variation of the energy (segments/2) sum |x_(i+1) - x_i|^2 at the great-circle path of the given
    length on the unit n-sphere, in coordinates of the tangent spaces, by central differences of the energy.
    Returns (eigenvalues, size of the gradient)."""
    N = segments
    p, w = np.zeros(n + 1), np.zeros(n + 1)
    p[0], w[1] = 1.0, 1.0
    ang = np.arange(N + 1) * length / N
    path = np.cos(ang)[:, None] * p + np.sin(ang)[:, None] * w
    bases = []
    for i in range(1, N):
        tangent = -np.sin(ang[i]) * p + np.cos(ang[i]) * w
        B = [tangent] + [np.eye(n + 1)[j] for j in range(2, n + 1)]
        bases.append(np.array(B))
    bases = np.array(bases)                                           # (N - 1, n, n + 1)
    dim = (N - 1) * n

    def energy(u):
        y = path.copy()
        y[1:N] += np.einsum("ia,iab->ib", u.reshape(N - 1, n), bases)
        y /= np.linalg.norm(y, axis=1)[:, None]
        return N / 2 * float(((y[1:] - y[:-1]) ** 2).sum())

    zero = np.zeros(dim)
    e0 = energy(zero)
    grad = np.zeros(dim)
    for a in range(dim):
        u = zero.copy()
        u[a] = h
        ep = energy(u)
        u[a] = -h
        grad[a] = (ep - energy(u)) / (2 * h)
    H = np.zeros((dim, dim))
    for a in range(dim):
        ia = a // n
        for b in range(a, min(dim, (ia + 2) * n)):                    # the energy couples only neighbouring points
            u = zero.copy()
            if a == b:
                u[a] = h
                ep = energy(u)
                u[a] = -h
                H[a, a] = (ep - 2 * e0 + energy(u)) / h ** 2
            else:
                u[a], u[b] = h, h
                epp = energy(u)
                u[b] = -h
                epm = energy(u)
                u[a] = -h
                emm = energy(u)
                u[b] = h
                emp = energy(u)
                H[a, b] = H[b, a] = (epp - epm - emp + emm) / (4 * h ** 2)
    return np.linalg.eigvalsh(H), float(np.abs(grad).max())


# ---------------------------------------------------------------- symmetries of a polytope from its vertices
def reflections_of(X):
    """Every reflection that maps the point set to itself, as a list of (permutation, matrix): the mirror of a
    reflection that moves point u to point v is the perpendicular bisector of the two."""
    X = np.asarray(X, dtype=float)
    key = lambda v: tuple(int(round(float(c) * 1e6)) for c in v)
    idx = {key(v): i for i, v in enumerate(X)}
    seen, out = set(), []
    for u in range(len(X)):
        for v in range(u + 1, len(X)):
            nrm = X[u] - X[v]
            if abs(X[u] @ X[u] - X[v] @ X[v]) > 1e-9:
                continue
            nrm = nrm / np.linalg.norm(nrm)
            sgn = next(s for s in np.sign(np.round(nrm, 9)) if s)
            k = key(nrm * sgn)
            if k in seen:
                continue
            seen.add(k)
            M = np.eye(X.shape[1]) - 2 * np.outer(nrm, nrm)
            perm = [idx.get(key(M @ x)) for x in X]
            if all(j is not None for j in perm):
                out.append((np.array(perm), M))
    return out


def enumerate_group(perms, limit):
    """All products of the given permutations, as an array (one row per element); None if there are more than limit."""
    n = len(perms[0])
    ident = tuple(range(n))
    seen, frontier = {ident}, [np.arange(n)]
    while frontier:
        nxt = []
        for w in frontier:
            for s in perms:
                x = w[s]
                t = tuple(x.tolist())
                if t not in seen:
                    seen.add(t)
                    nxt.append(x)
                    if len(seen) > limit:
                        return None
        frontier = nxt
    return np.array(sorted(seen))


def random_elements(perms, count, rng, word):
    n = len(perms[0])
    out = []
    for _ in range(count):
        x = np.arange(n)
        for _ in range(int(rng.integers(1, word + 1))):
            x = x[perms[int(rng.integers(len(perms)))]]
        out.append(x)
    return np.array(out)


def simplicial_faces(X):
    """Faces of a simplicial polytope by dimension, as arrays of sorted vertex numbers."""
    top = sorted({tuple(sorted(map(int, s))) for s in ConvexHull(X).simplices})
    d = len(top[0])
    out = [set() for _ in range(d)]
    for s in top:
        for k in range(1, d + 1):
            out[k - 1].update(itertools.combinations(s, k))
    return [np.array(sorted(x)) for x in out]


def lefschetz_numbers(faces, G):
    """For each permutation (row of G): the alternating sum over the faces it maps to themselves of the sign of the
    permutation it causes on the face's vertices."""
    total = np.zeros(len(G), dtype=np.int64)
    for k, F in enumerate(faces):
        for a in range(0, len(G), 2000):
            img = G[a:a + 2000][:, F]                                 # (elements, faces, k + 1)
            fixed = (np.sort(img, axis=2) == F[None]).all(axis=2)
            inv = np.zeros(img.shape[:2], dtype=np.int64)
            for i in range(k + 1):
                for j in range(i + 1, k + 1):
                    inv += img[:, :, i] > img[:, :, j]
            total[a:a + 2000] += (-1) ** k * (fixed * (1 - 2 * (inv % 2))).sum(axis=1)
    return total


def matrices_of(X, G):
    """The orthogonal matrix of each vertex permutation: (determinant, dimension of the fixed space)."""
    X = np.asarray(X, dtype=float)
    pinv = np.linalg.pinv(X)
    dets, fixed = [], []
    for a in range(0, len(G), 2000):
        M = np.einsum("dv,gvc->gcd", pinv, X[G[a:a + 2000]])          # M x_v = x_(g v)
        dets += np.rint(np.linalg.det(M)).astype(int).tolist()
        ev = np.linalg.eigvals(M)
        fixed += (np.abs(ev - 1) < 1e-6).sum(axis=1).tolist()
    return np.array(dets), np.array(fixed)


# ---------------------------------------------------------------- critical points of a perturbed function of two variables
def partial(f, var):
    out = {}
    for e, c in f.items():
        if e[var]:
            t = list(e)
            t[var] -= 1
            out[tuple(t)] = out.get(tuple(t), 0) + c * e[var]
    return out


def poly_mul(f, g):
    out = {}
    for e1, c1 in f.items():
        for e2, c2 in g.items():
            t = (e1[0] + e2[0], e1[1] + e2[1])
            out[t] = out.get(t, 0) + c1 * c2
    return {e: c for e, c in out.items() if c}


def poly_sub(f, g):
    out = dict(f)
    for e, c in g.items():
        out[e] = out.get(e, 0) - c
    return {e: c for e, c in out.items() if c}


def evaluate(f, x, y):
    return sum(complex(c) * x ** e[0] * y ** e[1] for e, c in f.items())


def critical_points(f, c1, c2):
    """Critical points of f - c1 x - c2 y (f with whole-number coefficients, c1 and c2 fractions).
    Returns (number counted with multiplicity, exactly; all non-degenerate, exactly; the points as complex pairs;
    the Hessian determinant at each; the largest residual of the equations)."""
    R = Polynomials(2, "grevlex")
    fx, fy = partial(f, 0), partial(f, 1)
    g1 = R.make(poly_sub(fx, {(0, 0): Fraction(c1)}))
    g2 = R.make(poly_sub(fy, {(0, 0): Fraction(c2)}))
    hess = poly_sub(poly_mul(partial(fx, 0), partial(fy, 1)), poly_mul(partial(fx, 1), partial(fy, 0)))
    G = R.groebner([g1, g2])
    leads = [R.lead(g) for g in G]
    box = [1 + max(l[i] for l in leads) for i in range(2)]
    assert any(l[1] == 0 for l in leads) and any(l[0] == 0 for l in leads), "infinitely many critical points"
    B = R.standard_monomials(leads, box)
    with_hessian = R.groebner([g1, g2, R.make(hess)]) if hess else None
    nondegenerate = with_hessian is not None and len(with_hessian) == 1 and set(with_hessian[0]) == {(0, 0)}
    idx = {b: i for i, b in enumerate(B)}
    mats = []
    for var in range(2):
        M = np.zeros((len(B), len(B)))
        for b in B:
            shifted = tuple(x + (i == var) for i, x in enumerate(b))
            for e, c in R.normal_form({shifted: Fraction(1)}, G, leads).items():
                M[idx[e], idx[b]] = float(c)
        mats.append(M)
    one = idx[(0, 0)]
    _, W = np.linalg.eig((mats[0] + 0.3713 * mats[1]).T)
    pts = []
    for k in range(len(B)):
        w = W[:, k]
        pts.append(((w @ mats[0])[one] / w[one], (w @ mats[1])[one] / w[one]))
    resid = max([max(abs(evaluate(fx, x, y) - float(c1)), abs(evaluate(fy, x, y) - float(c2))) for x, y in pts], default=0.0)
    return len(B), nondegenerate, pts, [evaluate(hess, x, y) for x, y in pts], float(resid)


# ---------------------------------------------------------------- angle defects of a convex polyhedron
def angle_defects(P):
    """2 pi minus the sum of the face angles at each vertex of the convex hull of the points P in 3-space."""
    P = np.asarray(P, dtype=float)
    total = np.zeros(len(P))
    for tri in ConvexHull(P).simplices:
        for k in range(3):
            a, b, c = P[tri[k]], P[tri[(k + 1) % 3]], P[tri[(k + 2) % 3]]
            u, v = b - a, c - a
            total[tri[k]] += math.acos(max(-1.0, min(1.0, float(u @ v / (np.linalg.norm(u) * np.linalg.norm(v))))))
    return 2 * math.pi - total


def dual_polyhedron(P):
    """The polar dual about the centre: one point n / h for each face plane n . x = h."""
    P = np.asarray(P, dtype=float)
    P = P - P.mean(axis=0)
    eq = ConvexHull(P).equations
    _, first = np.unique(np.round(eq, 7), axis=0, return_index=True)   # one (unrounded) plane per face
    return np.array([-row[:3] / row[3] for row in eq[np.sort(first)]])
