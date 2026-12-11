"""Tools for stop 24: spectral projections as polynomials of a matrix, the Volterra operator in the Legendre basis,
Toeplitz matrices, numerical ranges, Jacobi matrices, the transfer operator of the Gauss map, power series with
exact coefficients.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.special import zeta as hurwitz


# ---------------------------------------------------------------- spectral projections as polynomials
def projection_by_polynomial(L, eigenvalues, j):
    """prod over i != j of (L - e_i)/(e_j - e_i), the factors taken in an order that keeps the partial products small.
    Returns (the matrix, the largest size of a partial product on the spectrum)."""
    n = len(L)
    e = np.asarray(eigenvalues, dtype=float)
    rest = [i for i in range(len(e)) if i != j]
    vals = np.ones(len(e))                                            # the partial polynomial on the spectrum
    P = np.eye(n)
    worst = 1.0
    while rest:
        i = min(rest, key=lambda i: float(np.abs(vals * (e - e[i]) / (e[j] - e[i])).max()))
        P = P @ (L - e[i] * np.eye(n)) / (e[j] - e[i])
        vals = vals * (e - e[i]) / (e[j] - e[i])
        worst = max(worst, float(np.abs(vals).max()))
        rest.remove(i)
    return P, worst


# ---------------------------------------------------------------- integration on [0, 1] in the Legendre basis
def volterra(N):
    """The matrix of f -> integral of f from 0 to x in the orthonormal Legendre basis of [0, 1] (N functions)."""
    V = np.zeros((N, N))
    V[0, 0] = 0.5
    for n in range(N - 1):
        c = 1 / (2 * math.sqrt((2 * n + 1) * (2 * n + 3)))
        V[n + 1, n] = c
        V[n, n + 1] = -c
    return V


def green_dirichlet(N):
    """The inverse of minus the second derivative with zero boundary values: -V^2 + (x)(1 - y)^T."""
    V = volterra(N)
    x, one_minus = np.zeros(N), np.zeros(N)
    x[0], x[1] = 0.5, 1 / (2 * math.sqrt(3))
    one_minus[0], one_minus[1] = 0.5, -1 / (2 * math.sqrt(3))
    return -V @ V + np.outer(x, one_minus)


def green_traces(nodes=40):
    """Traces of the first three powers of the Green's operator as integrals of its kernel min(x, y)(1 - max(x, y))."""
    g, w = np.polynomial.legendre.leggauss(nodes)
    g, w = (g + 1) / 2, w / 2
    t1 = float((w * g * (1 - g)).sum())
    X, S = np.meshgrid(g, g, indexing="ij")
    WX, WS = np.meshgrid(w, w, indexing="ij")
    Y = X * S
    t2 = float(2 * (WX * WS * X * (Y * (1 - X)) ** 2).sum())
    X, S, T = np.meshgrid(g, g, g, indexing="ij")
    W3 = w[:, None, None] * w[None, :, None] * w[None, None, :]
    Y = X * S
    Z = Y * T
    t3 = float(6 * (W3 * X * Y * (Y * (1 - X)) * (Z * (1 - Y)) * (Z * (1 - X))).sum())
    return t1, t2, t3


# ---------------------------------------------------------------- Toeplitz matrices
def toeplitz(coefficients, n):
    """T[j, k] = a_(j - k) for a symbol sum of a_m z^m given as {m: a_m}."""
    T = np.zeros((n, n), dtype=complex if any(isinstance(v, complex) for v in coefficients.values()) else float)
    for m, a in coefficients.items():
        if m >= 0:
            T[np.arange(m, n), np.arange(0, n - m)] = a
        else:
            T[np.arange(0, n + m), np.arange(-m, n)] = a
    return T


def series_mul(a, b, top):
    out = [Fraction(0)] * (top + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i + j > top:
                    break
                out[i + j] += x * y
    return out


def bessel_series(k, top):
    """I_k(2c) as a power series in c up to degree top: sum of c^(2m + |k|)/(m! (m + |k|)!)."""
    k = abs(k)
    out = [Fraction(0)] * (top + 1)
    m = 0
    while 2 * m + k <= top:
        out[2 * m + k] = Fraction(1, math.factorial(m) * math.factorial(m + k))
        m += 1
    return out


def toeplitz_determinant_series(n, top):
    """The determinant of the n x n matrix with entries I_(j-k)(2c), as a power series in c with exact coefficients."""
    entries = {d: bessel_series(d, top) for d in range(-(n - 1), n)}
    total = [Fraction(0)] * (top + 1)
    for perm in itertools.permutations(range(n)):
        sign = 1
        for i in range(n):
            for j in range(i + 1, n):
                if perm[i] > perm[j]:
                    sign = -sign
        term = [Fraction(1)] + [Fraction(0)] * top
        for j in range(n):
            term = series_mul(term, entries[j - perm[j]], top)
        total = [t + sign * x for t, x in zip(total, term)]
    return total


# ---------------------------------------------------------------- numerical range
def support(A, thetas):
    """h(t) = the largest eigenvalue of the Hermitian part of exp(-it) A, and a boundary point x* A x for each t."""
    hs, pts = [], []
    for t in thetas:
        B = np.exp(-1j * t) * A
        w, v = np.linalg.eigh((B + B.conj().T) / 2)
        x = v[:, -1]
        hs.append(float(w[-1]))
        pts.append(complex(x.conj() @ A @ x))
    return np.array(hs), np.array(pts)


def numerical_radius(A, grid=720):
    from scipy.optimize import minimize_scalar
    ts = np.linspace(0, 2 * math.pi, grid, endpoint=False)
    h = support(A, ts)[0]
    k = int(np.argmax(h))
    f = lambda t: -support(A, [t])[0][0]
    res = minimize_scalar(f, bounds=(ts[k] - 2 * math.pi / grid, ts[k] + 2 * math.pi / grid), method="bounded", options={"xatol": 1e-13})
    return max(float(h[k]), -res.fun)


# ---------------------------------------------------------------- Jacobi matrices
def gegenbauer_offdiagonal(sphere_dim, n):
    """a_1 .. a_(n-1) of the Jacobi matrix of the weight (1 - x^2)^(lam - 1/2), lam = (sphere_dim - 1)/2."""
    lam = (sphere_dim - 1) / 2
    if lam == 0:
        return np.array([1 / math.sqrt(2)] + [0.5] * (n - 2))[:n - 1]
    k = np.arange(1, n)
    return 0.5 * np.sqrt(k * (k + 2 * lam - 1) / ((k + lam - 1) * (k + lam)))


# ---------------------------------------------------------------- the transfer operator of the Gauss map
def gauss_transfer(m=40, N=10000):
    """The matrix of f -> sum over n of f(1/(x + n))/(x + n)^2 on values at m + 1 Chebyshev points of [0, 1].
    Terms up to n = N are summed; beyond, f is replaced by its Taylor polynomial of degree 2 at 0."""
    j = np.arange(m + 1)
    x = (1 - np.cos(math.pi * j / m)) / 2                             # x[0] = 0, x[m] = 1
    wts = (-1.0) ** j
    wts[0] *= 0.5
    wts[m] *= 0.5

    def interp(y):
        """Matrix taking values at the nodes to values at the points y (barycentric form)."""
        d = y[:, None] - x[None, :]
        hit = np.abs(d) < 1e-15
        d[hit] = 1.0
        B = wts[None, :] / d
        B = B / B.sum(axis=1)[:, None]
        rows = hit.any(axis=1)
        B[rows] = hit[rows].astype(float)
        return B

    c = np.ones(m + 1)
    c[0] = c[m] = 2
    c = c * (-1.0) ** j
    xc = np.cos(math.pi * j / m)
    dX = xc[:, None] - xc[None, :]
    D = np.outer(c, 1 / c) / (dX + np.eye(m + 1))
    D = D - np.diag(D.sum(axis=1))
    D = -2 * D                                                        # d/dx for x = (1 - cos)/2
    D2 = D @ D
    M = np.zeros((m + 1, m + 1))
    for i in range(m + 1):
        n = np.arange(1, N + 1)
        y = 1 / (x[i] + n)
        M[i] = (interp(y) * (y * y)[:, None]).sum(axis=0)
        q = x[i] + N + 1
        e0 = np.zeros(m + 1)
        e0[0] = 1.0
        M[i] += e0 * hurwitz(2, q) + D[0] * hurwitz(3, q) + 0.5 * D2[0] * hurwitz(4, q)
    return x, M


def fixed_point_trace(N=1000000):
    """sum over n of x_n^2/(1 + x_n^2), x_n = (sqrt(n^2 + 4) - n)/2 = 2/(sqrt(n^2 + 4) + n)."""
    n = np.arange(1, N + 1, dtype=float)
    xn = 2 / (np.sqrt(n * n + 4) + n)
    head = float((xn * xn / (1 + xn * xn)).sum())
    q = N + 1.0
    return head + float(hurwitz(2, q) - 3 * hurwitz(4, q) + 10 * hurwitz(6, q))


# ---------------------------------------------------------------- exact minimal polynomials, and projections to many digits
def krylov_minimal_polynomial(L, r):
    """The monic polynomial q of least degree with q(L) r = 0, exactly: L a matrix of whole numbers, r a vector of
    whole numbers. Returns the coefficients, lowest first (whole numbers for a symmetric L, as Fractions)."""
    n = len(L)
    rows = [[(j, int(L[i, j])) for j in range(n) if L[i, j]] for i in range(n)]
    v = [int(x) for x in r]
    basis = []                                                        # (pivot, reduced vector, combination of the Krylov vectors)
    m = 0
    while True:
        w = [Fraction(x) for x in v]
        comb = [Fraction(0)] * m + [Fraction(1)]
        for piv, b, cb in basis:
            if w[piv]:
                f = w[piv] / b[piv]
                w = [x - f * y for x, y in zip(w, b)]
                comb = [x - f * (cb[i] if i < len(cb) else 0) for i, x in enumerate(comb)]
        piv = next((i for i, x in enumerate(w) if x), None)
        if piv is None:
            lead = comb[-1]
            return [c / lead for c in comb]
        basis.append((piv, w, comb))
        v = [sum(c * v[j] for j, c in row) for row in rows]
        m += 1


def polynomial_of_matrix_mod(L, coefficients, p):
    """q(L) modulo the prime p (below 2^20, so that products of residues stay exact in floating point)."""
    n = len(L)
    Lm = np.mod(np.asarray(L, dtype=np.int64), p).astype(np.float64)
    out = np.zeros((n, n))
    for c in reversed(coefficients):
        out = np.mod(out @ Lm, p)
        out[np.arange(n), np.arange(n)] = np.mod(out[np.arange(n), np.arange(n)] + (int(c) % p), p)
    return out


def refine_roots(coefficients, starts, digits=70):
    """Roots of the polynomial (whole-number coefficients, lowest first) to many digits, by Newton's method from the
    given starting values, as Decimals."""
    from decimal import Decimal, getcontext
    getcontext().prec = digits + 10
    cs = [Decimal(int(c)) for c in coefficients]
    out = []
    for s in starts:
        x = Decimal(repr(float(s)))
        for _ in range(12):
            val, der = Decimal(0), Decimal(0)
            for c in reversed(cs):
                der = der * x + val
                val = val * x + c
            x = x - val / der
        out.append(x)
    return out


def projection_column(neighbours, degree, roots, j, start):
    """prod over i != j of (L - e_i)/(e_j - e_i) applied to the vector `start` (Decimals), for the Laplace matrix of a
    regular graph given by neighbour lists."""
    v = list(start)
    for i, e in enumerate(roots):
        if i == j:
            continue
        scale = roots[j] - e
        v = [((degree - e) * v[x] - sum(v[y] for y in neighbours[x])) / scale for x in range(len(v))]
    return v


# ---------------------------------------------------------------- the Gauss map's operator in powers of (x - 1)
def zeta_minus_one(top, digits=80):
    """zeta(s) - 1 for s = 2 .. top as Decimals (Euler and Maclaurin's summation from n = 30)."""
    from decimal import Decimal, getcontext
    getcontext().prec = digits
    R, N = 30, 30
    B = [Fraction(1)]
    for m in range(1, 2 * R + 1):
        B.append(-sum(Fraction(math.comb(m + 1, k)) * B[k] for k in range(m)) / (m + 1))
    out = {}
    for s in range(2, top + 1):
        total = sum(Decimal(n) ** (-s) for n in range(2, N))
        total += Decimal(N) ** (1 - s) / (s - 1) + Decimal(N) ** (-s) / 2
        rising = Decimal(s)                                           # s (s+1) ... (s + 2r - 2)
        for r in range(1, R + 1):
            b = B[2 * r]
            total += Decimal(b.numerator) / Decimal(b.denominator) / Decimal(math.factorial(2 * r)) * rising * Decimal(N) ** (-s - 2 * r + 1)
            rising *= Decimal(s + 2 * r - 1) * Decimal(s + 2 * r)
        out[s] = total
    return out


def gauss_taylor(K=60):
    """The matrix of the Gauss map's transfer operator on the powers (x - 1)^k, k < K, as Decimals:
    M[j][k] = (-1)^(j+k) sum over i <= k of (-1)^i C(k, i) C(i + j + 1, j) (zeta(i + j + 2) - 1)."""
    from decimal import Decimal
    z = zeta_minus_one(2 * K + 2)
    M = [[Decimal(0)] * K for _ in range(K)]
    for j in range(K):
        for k in range(K):
            total = Decimal(0)
            for i in range(k + 1):
                total += (-1) ** i * math.comb(k, i) * math.comb(i + j + 1, j) * z[i + j + 2]
            M[j][k] = (-1) ** (j + k) * total
    return M
