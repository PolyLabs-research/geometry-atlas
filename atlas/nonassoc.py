"""Tools for stop 16: classical Lie algebras as matrices, Lie algebras from root lattices with signs,
octonions and their derivations, integral octonions, Jordan algebras of Hermitian 3 by 3 matrices.
"""
from __future__ import annotations

import itertools
import random

import numpy as np


# ---------------------------------------------------------------- classical Lie algebras as matrices
def classical_basis(kind, n):
    """A basis of sl_n ('sl'), so_n ('so') or sp_2n ('sp') in a split form: (matrices, number of diagonal ones).
    The diagonal matrices come first. For so and sp the form is anti-diagonal, so that diagonal matrices
    diag(t_1, .., -t_1) lie in the algebra."""
    if kind == "sl":
        mats = []
        for i in range(n - 1):
            M = np.zeros((n, n), dtype=np.int64)
            M[i, i], M[i + 1, i + 1] = 1, -1
            mats.append(M)
        for i in range(n):
            for j in range(n):
                if i != j:
                    M = np.zeros((n, n), dtype=np.int64)
                    M[i, j] = 1
                    mats.append(M)
        return mats, n - 1
    N = n if kind == "so" else 2 * n
    m = [1] * N if kind == "so" else [1] * n + [-1] * n               # the form pairs i with N - 1 - i
    prime = lambda i: N - 1 - i
    diag, rest, seen = [], [], set()
    for i in range(N):
        for j in range(N):
            if (i, j) in seen:
                continue
            seen.add((i, j))
            seen.add((prime(j), prime(i)))
            M = np.zeros((N, N), dtype=np.int64)
            M[i, j] += 1
            M[prime(j), prime(i)] -= m[i] * m[j]                     # E_ij - (m_i / m_j) E_j'i'
            if not M.any():
                continue
            if abs(M).max() == 2:
                M //= 2
            (diag if i == j else rest).append(M)
    return diag + rest, len(diag)


def roots_of(mats, n_diag):
    """The eigenvalues of the diagonal matrices on each other basis matrix: one whole-number vector per root,
    in coordinates given by the diagonal entries."""
    N = mats[0].shape[0]
    out = []
    for X in mats[n_diag:]:
        i, j = map(int, np.argwhere(X)[0])
        e = np.zeros(N, dtype=np.int64)
        e[i] += 1
        e[j] -= 1
        for a, b in np.argwhere(X):                                  # every entry must carry the same weight
            f = np.zeros(N, dtype=np.int64)
            f[a] += 1
            f[b] -= 1
            assert all(int(np.diag(H) @ e) == int(np.diag(H) @ f) for H in mats[:n_diag])
        out.append(tuple(int(np.diag(H) @ e) for H in mats[:n_diag]))
    return out


def cartan_from_roots(roots, gram):
    """Simple roots for a generic direction and the matrix 2 (a_i, a_j) / (a_j, a_j), where the inner product of two
    roots (given by their values on a basis of the diagonal part) is a G^-1 b for the Gram matrix G of that basis."""
    from fractions import Fraction
    from atlas.lie import inverse
    Ginv = inverse([[Fraction(int(x)) for x in row] for row in gram])
    n = len(gram)
    form = lambda a, b: sum(a[i] * Ginv[i][j] * b[j] for i in range(n) for j in range(n))
    weights = [1, 3, 10, 31, 97, 311, 1009, 3001, 9001, 27011][:n]
    height = lambda v: sum(w * x for w, x in zip(weights, v))
    assert all(height(v) for v in roots)
    pos = [v for v in roots if height(v) > 0]
    pset = set(pos)
    simple = [v for v in pos if not any(tuple(x - y for x, y in zip(v, u)) in pset for u in pos)]
    A = [[2 * form(a, b) / form(b, b) for b in simple] for a in simple]
    assert all(x.denominator == 1 for row in A for x in row)
    return simple, [[int(x) for x in row] for row in A]


def analyse(mats, seed=0):
    """A Lie algebra spanned by square matrices (floating point): dimension of the span, how well it is closed under
    XY - YX, the eigenvalue signs of the Killing form, the rank (dimension of the centraliser of a random element),
    and the dimension of the algebra of matrices commuting with all of it."""
    N = mats[0].shape[0]
    V = np.array([np.asarray(m, dtype=float).ravel() for m in mats])
    _, s, Vt = np.linalg.svd(V, full_matrices=False)
    r = int((s > s[0] * 1e-9).sum())
    Bflat = Vt[:r]
    B = Bflat.reshape(r, N, N)
    C = np.einsum("iab,jbc->ijac", B, B)
    C = C - C.transpose(1, 0, 2, 3)
    flat = C.reshape(r, r, N * N)
    S = flat @ Bflat.T                                               # S[i, j, a]: coordinate a of [b_i, b_j]
    closed = float(np.abs(flat - S @ Bflat).max())
    K = np.einsum("iba,jab->ij", S, S)
    eig = np.linalg.eigvalsh((K + K.T) / 2)
    scale = max(abs(eig).max(), 1e-12)
    rng = np.random.default_rng(seed)
    adx = np.einsum("i,ija->aj", rng.normal(size=r), S)
    sv = np.linalg.svd(adx, compute_uv=False)
    rank = int((sv < sv[0] * 1e-8).sum())
    commutant = None
    if N <= 27:                                                      # matrices commuting with 8 random elements of the algebra
        combos = [np.einsum("i,iab->ab", rng.normal(size=r), B) for _ in range(8)]
        eqs = np.vstack([np.kron(np.eye(N), b) - np.kron(b.T, np.eye(N)) for b in combos])
        sv2 = np.linalg.svd(eqs, compute_uv=False)
        commutant = int((sv2 < sv2[0] * 1e-9).sum()) + max(0, N * N - len(sv2))
    return {"dimension": r, "closure_error": closed, "killing_positive": int((eig > scale * 1e-8).sum()), "killing_negative": int((eig < -scale * 1e-8).sum()),
            "killing_zero": int((abs(eig) <= scale * 1e-8).sum()), "rank": rank, "commuting_matrices": commutant,
            "killing": K, "basis": B, "structure": S}


# ---------------------------------------------------------------- simply-laced Lie algebras from the root lattice
class LatticeLieAlgebra:
    """Basis h_1..h_n, e_alpha. [h_i, e_a] = (a_i, a) e_a; [e_a, e_b] = eps(a, b) e_(a+b) if a + b is a root,
    eps(a, -a) h_a if b = -a, else 0; eps is bilinear with eps(a_i, a_i) = -1 and eps(a_i, a_j) = -1 for i < j joined."""

    def __init__(self, A, roots):
        self.A, self.n = A, len(A)
        self.roots = [tuple(r) for r in roots]
        self.index = {r: self.n + k for k, r in enumerate(self.roots)}
        self.dim = self.n + len(self.roots)

    def ip(self, a, b):
        return sum(a[i] * self.A[i][j] * b[j] for i in range(self.n) for j in range(self.n) if a[i] and b[j])

    def eps(self, a, b):
        e = sum(a[i] * b[i] for i in range(self.n))
        e += sum(a[i] * b[j] for i in range(self.n) for j in range(i + 1, self.n) if self.A[i][j] == -1)
        return -1 if e % 2 else 1

    def bracket_basis(self, x, y):
        """[basis x, basis y] as {basis index: coefficient}."""
        n = self.n
        if x < n and y < n:
            return {}
        if x < n:
            a = self.roots[y - n]
            c = sum(self.A[x][j] * a[j] for j in range(n))
            return {y: c} if c else {}
        if y < n:
            return {k: -v for k, v in self.bracket_basis(y, x).items()}
        a, b = self.roots[x - n], self.roots[y - n]
        s = tuple(p + q for p, q in zip(a, b))
        if not any(s):
            e = self.eps(a, b)
            return {i: e * a[i] for i in range(n) if a[i]}
        k = self.index.get(s)
        return {k: self.eps(a, b)} if k is not None else {}

    def bracket(self, u, v):
        out = {}
        for x, cx in u.items():
            for y, cy in v.items():
                for k, c in self.bracket_basis(x, y).items():
                    t = out.get(k, 0) + cx * cy * c
                    if t:
                        out[k] = t
                    else:
                        out.pop(k, None)
        return out

    def jacobi(self, x, y, z):
        total = {}
        for a, b, c in ((x, y, z), (y, z, x), (z, x, y)):
            for k, v in self.bracket({a: 1}, self.bracket({b: 1}, {c: 1})).items():
                t = total.get(k, 0) + v
                if t:
                    total[k] = t
                else:
                    total.pop(k, None)
        return not total

    def killing(self, x, y):
        """trace of ad(x) ad(y) for basis elements x, y."""
        return sum(self.bracket({x: 1}, self.bracket({y: 1}, {z: 1})).get(z, 0) for z in range(self.dim))


# ---------------------------------------------------------------- composition algebras by doubling
def double(c):
    """Cayley-Dickson: from the multiplication table c[i][j] = vector of an algebra with conjugation (basis element 0
    is 1, the others change sign), the table of pairs with (a, b)(c, d) = (ac - conj(d) b, d a + b conj(c))."""
    n = len(c)
    conj = np.array([1] + [-1] * (n - 1))
    out = np.zeros((2 * n, 2 * n, 2 * n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            out[i, j, :n] += c[i, j]                                 # (a, 0)(c, 0) = (ac, 0)
            out[i, n + j, n:] += c[j, i]                             # (a, 0)(0, d) = (0, d a)
            out[n + i, j, n:] += c[i, j] * conj[j]                   # (0, b)(c, 0) = (0, b conj(c))
            out[n + i, n + j, :n] -= c[j, i] * conj[j]               # (0, b)(0, d) = (-conj(d) b, 0)
    return out


def division_algebras():
    """Multiplication tables of the reals, complex numbers, quaternions and octonions."""
    r = np.ones((1, 1, 1), dtype=np.int64)
    c = double(r)
    h = double(c)
    return {"reals": r, "complex numbers": c, "quaternions": h, "octonions": double(h)}


def mult(c, u, v):
    return np.einsum("i,j,ijk->k", np.asarray(u), np.asarray(v), c)


def derivations(c, pairs=None):
    """The linear maps D with D(xy) = D(x) y + x D(y), as an orthonormal basis of n by n matrices (floating point),
    with the singular values that separate them from the rest."""
    n = len(c)
    pairs = pairs or [(i, j) for i in range(n) for j in range(n)]
    M = np.zeros((len(pairs) * n, n * n))
    for row, (i, j) in enumerate(pairs):
        base = row * n
        for k in range(n):
            M[base + k, k * n:(k + 1) * n] += c[i, j]                # sum_l c[i,j,l] D[k,l]
        for a in range(n):
            M[base:base + n, a * n + i] -= c[a, j]                   # - sum_a D[a,i] (e_a e_j)
            M[base:base + n, a * n + j] -= c[i, a]                   # - sum_a D[a,j] (e_i e_a)
    assert M.shape[0] >= M.shape[1]
    _, s, Vt = np.linalg.svd(M, full_matrices=False)
    null = s < s[0] * 1e-9
    kept = float(s[~null].min() / s[0])
    dropped = float(s[null].max() / s[0]) if null.any() else 0.0
    return [v.reshape(n, n) for v in Vt[null]], kept, dropped


# ---------------------------------------------------------------- Hermitian 3 by 3 matrices
class Hermitian3:
    """3 by 3 Hermitian matrices over an algebra with table c: coordinates are 3 diagonal entries, then the entries
    (0,1), (0,2), (1,2) as vectors. The product is x * y = xy + yx (twice the Jordan product)."""

    def __init__(self, c):
        self.c, self.d = c, len(c)
        d = self.d
        self.n = 3 + 3 * d
        self.conj = np.array([1] + [-1] * (d - 1))
        self.slots = [(0, 1), (0, 2), (1, 2)]
        basis = []
        for k in range(self.n):
            v = np.zeros(self.n, dtype=np.int64)
            v[k] = 1
            basis.append(self.matrix(v))
        table = np.zeros((self.n, self.n, self.n), dtype=np.int64)
        for a in range(self.n):
            for b in range(self.n):
                table[a, b] = self.coords(self.matmul(basis[a], basis[b]) + self.matmul(basis[b], basis[a]))
        self.table = table

    def matrix(self, v):
        d = self.d
        M = np.zeros((3, 3, d), dtype=np.int64)
        for i in range(3):
            M[i, i, 0] = v[i]
        for s, (i, j) in enumerate(self.slots):
            x = np.asarray(v[3 + s * d:3 + (s + 1) * d])
            M[i, j] = x
            M[j, i] = x * self.conj
        return M

    def matmul(self, X, Y):
        return np.einsum("ija,jkb,abc->ikc", X, Y, self.c)

    def coords(self, M):
        d = self.d
        assert all(not M[i, i, 1:].any() for i in range(3)) and all((M[j, i] == M[i, j] * self.conj).all() for i, j in self.slots)
        return np.concatenate([[M[i, i, 0] for i in range(3)]] + [M[i, j] for i, j in self.slots])

    def product(self, u, v):
        return np.einsum("i,j,ijk->k", u, v, self.table)

    def left(self, v):
        """The matrix of y -> v * y."""
        return np.einsum("i,ijk->kj", np.asarray(v), self.table)

    def trace_free_basis(self):
        out = []
        for a, b in ((0, 1), (1, 2)):
            v = np.zeros(self.n, dtype=np.int64)
            v[a], v[b] = 1, -1
            out.append(v)
        for k in range(3, self.n):
            v = np.zeros(self.n, dtype=np.int64)
            v[k] = 1
            out.append(v)
        return out


# ---------------------------------------------------------------- integral octonions
def hamming_codes(lines):
    """The 30 placements of the extended Hamming code on coordinates 0..7. The first is Kirmse's: its words of
    weight 4 are the 7 lines together with coordinate 0, and their complements."""
    full = frozenset(range(8))
    base = {frozenset(), full}
    for line in lines:
        w = frozenset(line) | {0}
        base |= {w, full - w}
    base = frozenset(base)
    assert len(base) == 16 and all((a ^ b) in base for a in base for b in base)
    codes = [base]
    seen = {base}
    for perm in itertools.permutations(range(8)):
        code = frozenset(frozenset(perm[i] for i in w) for w in base)
        if code not in seen:
            seen.add(code)
            codes.append(code)
    return codes


def lattice_closed(c, code):
    """Is the lattice Z^8 + (1/2)(code words) closed under the multiplication c? Vectors are kept doubled."""
    gens = [2 * np.eye(8, dtype=np.int64)[i] for i in range(8)]
    gens += [np.array([1 if i in w else 0 for i in range(8)], dtype=np.int64) for w in code if len(w) == 4]
    for u in gens:
        for v in gens:
            p = mult(c, u, v)                                        # four times the product
            if (p % 2).any():
                return False
            q = p // 2                                               # twice the product
            if frozenset(int(i) for i in np.nonzero(q % 2)[0]) not in code:
                return False
    return True


def units_of(code):
    """The 240 vectors of norm 1, doubled: +-2 e_i and (+-1 on a word of weight 4)."""
    out = []
    for i in range(8):
        for s in (2, -2):
            v = [0] * 8
            v[i] = s
            out.append(tuple(v))
    for w in code:
        if len(w) == 4:
            idx = sorted(w)
            for signs in itertools.product((1, -1), repeat=4):
                v = [0] * 8
                for i, s in zip(idx, signs):
                    v[i] = s
                out.append(tuple(v))
    return out
