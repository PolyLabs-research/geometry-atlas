"""Tools for stop 21: curvature of left-invariant metrics on Lie groups from structure constants (Koszul's formula),
symmetric spaces from involutions, parallel transport round triangles, the Hopf map, curves in space.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import expm

from atlas.nonassoc import Hermitian3, LatticeLieAlgebra, derivations, division_algebras
from atlas.topology import qmul


# ---------------------------------------------------------------- Lie algebras as structure constants
def structure_constants(mats):
    """c[i, j, k] with [M_i, M_j] = sum_k c[i, j, k] M_k for matrices independent over the reals.
    Returns (c, largest error of closure)."""
    M = np.asarray(mats, dtype=complex)
    d = len(M)
    V = np.concatenate([M.real.reshape(d, -1), M.imag.reshape(d, -1)], axis=1)
    comm = np.einsum("iab,jbc->ijac", M, M)
    comm = comm - comm.transpose(1, 0, 2, 3)
    W = np.concatenate([comm.real.reshape(d * d, -1), comm.imag.reshape(d * d, -1)], axis=1)
    coef = np.linalg.solve(V @ V.T, V @ W.T).T                        # (d*d, d)
    err = float(np.abs(coef @ V - W).max())
    return coef.reshape(d, d, d), err


def killing_form(c):
    return np.einsum("iab,jba->ij", c, c)


def change_basis(c, P):
    """Structure constants in the basis f_i = sum_a P[a, i] e_a."""
    Pinv = np.linalg.inv(P)
    c = np.tensordot(P.T, c, axes=(1, 0))                             # first index
    c = np.tensordot(P.T, c, axes=(1, 1)).transpose(1, 0, 2)          # second index
    return np.tensordot(c, Pinv.T, axes=(2, 0))                       # third index


class CompactAlgebra:
    """A compact Lie algebra in a basis orthonormal for minus the Killing form: structure constants c, and the
    basis as matrices if it was given by matrices."""

    def __init__(self, mats=None, c=None):
        if mats is not None:
            c, self.closure_error = structure_constants(mats)
        else:
            self.closure_error = 0.0
        Q = -killing_form(c)
        self.killing_error = float(np.abs(Q - Q.T).max())
        self.smallest_killing_eigenvalue = float(np.linalg.eigvalsh((Q + Q.T) / 2).min())
        L = np.linalg.cholesky((Q + Q.T) / 2)
        P = np.linalg.inv(L).T
        self.c = change_basis(c, P)
        self.mats = None if mats is None else np.tensordot(P.T, np.asarray(mats, dtype=complex), axes=(1, 0))
        self.dim = len(self.c)

    def rebase(self, P):
        """Change to another orthonormal basis (columns of the orthogonal matrix P)."""
        self.c = change_basis(self.c, P)
        if self.mats is not None:
            self.mats = np.tensordot(P.T, self.mats, axes=(1, 0))

    def bracket(self, X, Y):
        return np.einsum("i,j,ijk->k", X, Y, self.c)

    def matrix(self, X):
        return np.tensordot(X, self.mats, axes=(0, 0))

    def map_on_basis(self, images):
        """The matrix (columns = images) of a linear map given by the images of the basis matrices."""
        d = self.dim
        V = np.concatenate([self.mats.real.reshape(d, -1), self.mats.imag.reshape(d, -1)], axis=1)
        W = np.asarray(images, dtype=complex)
        W = np.concatenate([W.real.reshape(d, -1), W.imag.reshape(d, -1)], axis=1)
        coef = np.linalg.solve(V @ V.T, V @ W.T)                      # column j = coordinates of image j
        return coef, float(np.abs(coef.T @ V - W).max())


def su(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n), dtype=complex)
            A[i, j], A[j, i] = 1, -1
            out.append(A)
            A = np.zeros((n, n), dtype=complex)
            A[i, j] = A[j, i] = 1j
            out.append(A)
    for j in range(n - 1):
        A = np.zeros((n, n), dtype=complex)
        A[j, j], A[j + 1, j + 1] = 1j, -1j
        out.append(A)
    return out


def so(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n))
            A[i, j], A[j, i] = 1, -1
            out.append(A)
    return out


def sp(n):
    """Matrices [[A, B], [-conj B, conj A]] with A anti-Hermitian and B symmetric."""
    out = []

    def block(A, B):
        return np.block([[A, B], [-B.conj(), A.conj()]])

    Z = np.zeros((n, n), dtype=complex)
    for i in range(n):
        for j in range(i, n):
            for unit in (1, 1j):
                if i < j or unit == 1j:
                    A = Z.copy()
                    A[i, j] = unit
                    A[j, i] = -np.conj(unit)
                    if i == j:
                        A[i, i] = 1j
                    out.append(block(A, Z))
                B = Z.copy()
                B[i, j] = B[j, i] = unit
                out.append(block(Z, B))
    return out


def g2():
    """The derivations of the octonions (8 by 8 real matrices)."""
    D, _, _ = derivations(division_algebras()["octonions"].astype(float))
    return D


def jordan27():
    return Hermitian3(division_algebras()["octonions"])


def f4(J=None):
    """The derivations of the 27-dimensional Jordan algebra (27 by 27 real matrices)."""
    J = J or jordan27()
    n = J.n
    D, _, _ = derivations(J.table.astype(float), pairs=[(i, j) for i in range(n) for j in range(i, n)])
    return D


def e6_from_jordan(J=None, D=None):
    """Derivations, and i times the multiplications by trace-free elements, on the complexified Jordan algebra."""
    J = J or jordan27()
    D = D if D is not None else f4(J)
    return [np.asarray(x, dtype=complex) for x in D] + [1j * J.left(v).astype(complex) for v in J.trace_free_basis()]


def lattice_compact(cartan, roots, positive):
    """Structure constants of the compact form of a simply laced algebra from stop 16's lattice construction:
    basis i h_j, then x_a = e_a + e_(-a) and y_a = i (e_a - e_(-a)) for the positive roots a."""
    L = LatticeLieAlgebra(cartan, roots)
    n = L.n
    pos = [r for r, p in zip(L.roots, positive) if p]
    elements, where = [], {}
    for j in range(n):
        elements.append({j: 1j})
    for k, a in enumerate(pos):
        ia, ib = L.index[a], L.index[tuple(-x for x in a)]
        where[ia], where[ib] = (n + 2 * k, 1), (n + 2 * k, -1)
        elements.append({ia: 1, ib: 1})
        elements.append({ia: 1j, ib: -1j})
    d = len(elements)
    c = np.zeros((d, d, d))
    worst = 0.0
    for i in range(d):
        for j in range(i + 1, d):
            out = np.zeros(d, dtype=complex)
            for idx, z in L.bracket(elements[i], elements[j]).items():
                if idx < n:
                    out[idx] += z / 1j
                else:
                    slot, sign = where[idx]
                    out[slot] += z / 2                                # x part: (z_a + z_-a) / 2
                    out[slot + 1] += sign * z / 2j                    # y part: (z_a - z_-a) / (2i)
            worst = max(worst, float(np.abs(out.imag).max()))
            c[i, j], c[j, i] = out.real, -out.real
    return c, worst


# ---------------------------------------------------------------- curvature of a left-invariant metric
def levi_civita(c, g=None):
    """Gamma[i, j, k]: nabla_(e_i) e_j = sum_k Gamma[i, j, k] e_k, by Koszul's formula for left-invariant fields.
    g is the metric in the basis (the identity if not given)."""
    d = len(c)
    g = np.eye(d) if g is None else g
    low = np.tensordot(c, g, axes=(2, 0))                             # low[i, j, l] = g([e_i, e_j], e_l)
    twice = low - low.transpose(2, 0, 1) + low.transpose(1, 2, 0)     # 2 g(nabla_i e_j, e_l)
    return 0.5 * np.tensordot(twice, np.linalg.inv(g), axes=(2, 0))


def ricci_tensor(c, Gamma):
    """Ric[j, k] = trace of X -> R(X, e_j) e_k, with R(X, Y) Z = nabla_X nabla_Y Z - nabla_Y nabla_X Z - nabla_[X, Y] Z."""
    contraction = np.einsum("imi->m", Gamma)
    first = np.tensordot(Gamma, contraction, axes=(2, 0))
    second = np.tensordot(Gamma, Gamma, axes=([0, 2], [2, 1])).T      # sum_(i, m) Gamma[i, k, m] Gamma[j, m, i]
    third = np.tensordot(c, Gamma, axes=([0, 2], [2, 0]))             # sum_(i, m) c[i, j, m] Gamma[m, k, i]
    return first - second - third


def sectional(c, Gamma, X, Y, g=None):
    """The sectional curvature of the plane of X and Y."""
    g = np.eye(len(c)) if g is None else g
    AX, AY = np.tensordot(X, Gamma, axes=(0, 0)), np.tensordot(Y, Gamma, axes=(0, 0))
    AB = np.tensordot(np.einsum("i,j,ijk->k", X, Y, c), Gamma, axes=(0, 0))
    R = (Y @ AY) @ AX - (Y @ AX) @ AY - Y @ AB                        # R(X, Y) Y
    area = (X @ g @ X) * (Y @ g @ Y) - (X @ g @ Y) ** 2
    return float(R @ g @ X / area)


def root_planes(c, rng):
    """For a generic element H: its commutant (a maximal torus), and for each pair of roots the plane spanned by the
    real and imaginary parts of the root vector. Returns (torus basis, list of (X, Y))."""
    d = len(c)
    H = rng.normal(size=d)
    H /= np.linalg.norm(H)
    A = np.tensordot(H, c, axes=(0, 0)).T                             # ad(H)
    lam, vec = np.linalg.eigh(1j * A)
    torus = [k for k in range(d) if abs(lam[k]) < 1e-9]
    T = np.linalg.qr(np.concatenate([vec[:, torus].real, vec[:, torus].imag], axis=1))[0]
    s = np.linalg.svd(np.concatenate([vec[:, torus].real, vec[:, torus].imag], axis=1), compute_uv=False)
    T = T[:, :int((s > 1e-9).sum())]
    planes = [(vec[:, k].real * math.sqrt(2), vec[:, k].imag * math.sqrt(2)) for k in range(d) if lam[k] > 1e-9]
    return T, planes


# ---------------------------------------------------------------- symmetric pairs
def split_by_involution(alg, theta):
    """Rebase the algebra so that the +1 part of the involution (matrix theta in the current basis) comes first.
    Returns (dimension of k, dimension of p, error of theta from being an orthogonal involution)."""
    err = max(float(np.abs(theta @ theta - np.eye(alg.dim)).max()), float(np.abs(theta - theta.T).max()))
    lam, vec = np.linalg.eigh((theta + theta.T) / 2)
    order = np.argsort(-lam)
    alg.rebase(vec[:, order])
    return int((lam > 0).sum()), int((lam < 0).sum()), err


def commutant_dimension(c, X, rows, cols):
    """The dimension of {Y in span(cols): [X, Y] = 0}; rows = range of all basis indices."""
    A = np.tensordot(X, c, axes=(0, 0))[cols][:, rows]                # Y -> [X, Y]
    s = np.linalg.svd(A, compute_uv=False)
    return int(len(cols) - (s > 1e-9).sum())


# ---------------------------------------------------------------- surfaces
def gauss_curvature_integral(point_and_derivatives, u, wu, v, wv):
    """Integral of K dA and of |K| dA for a parametrised surface: the function returns r_u, r_v, r_uu, r_uv, r_vv on a
    grid; (u, wu) and (v, wv) are quadrature nodes and weights."""
    U, V = np.meshgrid(u, v, indexing="ij")
    ru, rv, ruu, ruv, rvv = point_and_derivatives(U, V)
    E, F, G = (ru * ru).sum(-1), (ru * rv).sum(-1), (rv * rv).sum(-1)
    n = np.cross(ru, rv)
    area = np.linalg.norm(n, axis=-1)
    n = n / area[..., None]
    L, M, N = (ruu * n).sum(-1), (ruv * n).sum(-1), (rvv * n).sum(-1)
    K = (L * N - M * M) / (E * G - F * F)
    W = wu[:, None] * wv[None, :]
    return float((K * area * W).sum()), float((np.abs(K) * area * W).sum()), float((area * W).sum())


def ellipsoid(a, b, c):
    def f(T, P):
        st, ct, sp_, cp = np.sin(T), np.cos(T), np.sin(P), np.cos(P)
        ru = np.stack([a * ct * cp, b * ct * sp_, -c * st], -1)
        rv = np.stack([-a * st * sp_, b * st * cp, 0 * T], -1)
        ruu = np.stack([-a * st * cp, -b * st * sp_, -c * ct], -1)
        ruv = np.stack([-a * ct * sp_, b * ct * cp, 0 * T], -1)
        rvv = np.stack([-a * st * cp, -b * st * sp_, 0 * T], -1)
        return ru, rv, ruu, ruv, rvv
    return f


def torus(R, r):
    def f(U, V):
        su_, cu, sv, cv = np.sin(U), np.cos(U), np.sin(V), np.cos(V)
        w = R + r * cv
        ru = np.stack([-w * su_, w * cu, 0 * U], -1)
        rv = np.stack([-r * sv * cu, -r * sv * su_, r * cv], -1)
        ruu = np.stack([-w * cu, -w * su_, 0 * U], -1)
        ruv = np.stack([r * sv * su_, -r * sv * cu, 0 * U], -1)
        rvv = np.stack([-r * cv * cu, -r * cv * su_, -r * sv], -1)
        return ru, rv, ruu, ruv, rvv
    return f


# ---------------------------------------------------------------- parallel transport round triangles
def form(kind):
    """The quadratic form of the model: the unit sphere in 3-space ('sphere') or the hyperboloid ('hyperbolic')."""
    return np.eye(3) if kind == "sphere" else np.diag([-1.0, 1.0, 1.0])


def transport(kind, P, Q):
    """The linear map of 3-space that carries P to Q along the geodesic and transports tangent vectors in parallel."""
    eta = form(kind)
    s = 1.0 if kind == "sphere" else -1.0                             # <P, P>
    pq = float(P @ eta @ Q) * s                                       # cos d or cosh d
    if kind == "sphere":
        d = math.acos(max(-1.0, min(1.0, pq)))
        cd, sd = math.cos(d), math.sin(d)
    else:
        d = math.acosh(max(1.0, pq))
        cd, sd = math.cosh(d), math.sinh(d)
    u = (Q - cd * P) / sd                                             # unit tangent at P towards Q
    Pd, ud = s * (eta @ P), eta @ u                                   # x -> coefficient along P, along u
    if kind == "sphere":
        return np.eye(3) + np.outer((cd - 1) * P + sd * u, Pd) + np.outer(-sd * P + (cd - 1) * u, ud)
    return np.eye(3) + np.outer((cd - 1) * P + sd * u, Pd) + np.outer(sd * P + (cd - 1) * u, ud)


def triangle_turn(kind, A, B, C):
    """(turn of a tangent vector carried round A -> B -> C -> A, angle sum minus pi, orientation sign)."""
    eta = form(kind)
    H = transport(kind, C, A) @ transport(kind, B, C) @ transport(kind, A, B)
    s = 1.0 if kind == "sphere" else -1.0

    def tangent(P, Q):
        t = Q - s * float(P @ eta @ Q) * P
        return t / math.sqrt(float(t @ eta @ t))

    def angle(P, Q, R):
        return math.acos(max(-1.0, min(1.0, float(tangent(P, Q) @ eta @ tangent(P, R)))))

    w = tangent(A, B)
    Hw = H @ w
    turn = math.atan2(float(np.linalg.det(np.array([A, w, Hw]))), float(w @ eta @ Hw))
    excess = angle(A, B, C) + angle(B, C, A) + angle(C, A, B) - math.pi
    return turn, excess, float(np.sign(np.linalg.det(np.array([A, B, C])))), float(np.abs(H @ A - A).max())


def triangle_from_angles(kind, a, b, c):
    """Vertices of a triangle with angles a, b, c (at A, B, C), counter-clockwise, in the model."""
    f = math.acos if kind == "sphere" else math.acosh
    side = lambda x, y, z: f((math.cos(x) + math.cos(y) * math.cos(z)) / (math.sin(y) * math.sin(z)))   # opposite the angle x
    lb, lc = side(b, c, a), side(c, a, b)                             # lengths of CA and AB
    if kind == "sphere":
        point = lambda dist, phi: np.array([math.cos(dist), math.sin(dist) * math.cos(phi), math.sin(dist) * math.sin(phi)])
    else:
        point = lambda dist, phi: np.array([math.cosh(dist), math.sinh(dist) * math.cos(phi), math.sinh(dist) * math.sin(phi)])
    return point(0.0, 0.0), point(lc, 0.0), point(lb, a)


# ---------------------------------------------------------------- the Hopf map
def hopf(q, u):
    """q u q^-1 for a unit quaternion q and an imaginary unit u = (0, u1, u2, u3)."""
    return np.array(qmul(qmul(q, u), (q[0], -q[1], -q[2], -q[3])))[1:]


def hopf_derivative(q, v, u):
    """The derivative of the Hopf map at q in the direction v."""
    conj = lambda x: (x[0], -x[1], -x[2], -x[3])
    return (np.array(qmul(qmul(v, u), conj(q))) + np.array(qmul(qmul(q, u), conj(v))))[1:]


def gauss_linking(c1, d1, c2, d2):
    """(1 / 4 pi) sum over samples of det(d1, d2, c1 - c2) / |c1 - c2|^3: curves as samples with derivatives times the
    parameter step."""
    total = 0.0
    for a in range(0, len(c1), 500):
        diff = c1[a:a + 500, None, :] - c2[None, :, :]
        cross = np.cross(d1[a:a + 500, None, :], d2[None, :, :])
        dist = np.linalg.norm(diff, axis=2)
        with np.errstate(divide="ignore", invalid="ignore"):
            term = (cross * diff).sum(axis=2) / dist ** 3
        term[~np.isfinite(term)] = 0.0                                # the diagonal, for the writhe
        total += float(term.sum())
    return total / (4 * math.pi)


# ---------------------------------------------------------------- curves on a torus
def torus_curve(p, q, n, R=2.0, r=1.0, push=0.0):
    """Samples of ((R + r cos qt) cos pt, (R + r cos qt) sin pt, r sin qt), its first two derivatives, the torus's unit
    normal along it and its derivative; `push` moves the curve along that normal."""
    t = np.arange(n) * 2 * math.pi / n
    cp, sp_, cq, sq = np.cos(p * t), np.sin(p * t), np.cos(q * t), np.sin(q * t)
    w = R + (r + push) * cq
    dw, ddw = -(r + push) * q * sq, -(r + push) * q * q * cq
    x = np.stack([w * cp, w * sp_, (r + push) * sq], 1)
    dx = np.stack([dw * cp - w * p * sp_, dw * sp_ + w * p * cp, (r + push) * q * cq], 1)
    ddx = np.stack([ddw * cp - 2 * dw * p * sp_ - w * p * p * cp, ddw * sp_ + 2 * dw * p * cp - w * p * p * sp_, -(r + push) * q * q * sq], 1)
    nrm = np.stack([cq * cp, cq * sp_, sq], 1)
    dnrm = np.stack([-q * sq * cp - p * cq * sp_, -q * sq * sp_ + p * cq * cp, q * cq], 1)
    return t, x, dx, ddx, nrm, dnrm


def curve_numbers(p, q, n=3000, push=0.25):
    """Total curvature, writhe, twist of the torus's normal framing, and the linking number with the pushed-off copy."""
    h = 2 * math.pi / n
    _, x, dx, ddx, nrm, dnrm = torus_curve(p, q, n)
    speed = np.linalg.norm(dx, axis=1)
    kappa = np.linalg.norm(np.cross(dx, ddx), axis=1) / speed ** 3
    total_curvature = float((kappa * speed).sum() * h)
    T = dx / speed[:, None]
    twist = float((np.cross(T, nrm) * dnrm).sum() * h / (2 * math.pi))
    writhe = gauss_linking(x, dx * h, x, dx * h)
    _, y, dy, _, _, _ = torus_curve(p, q, n, push=push)
    linking = gauss_linking(x, dx * h, y, dy * h)
    return total_curvature, writhe, twist, linking


# ---------------------------------------------------------------- closed geodesics of rank-one spaces
def return_time(M, act, o, top=8):
    """The smallest t > 0 with exp(t M) . o = o, among the multiples of pi / (nonzero eigenvalue sizes of M)."""
    mu = []
    for x in sorted(float(abs(x)) for x in np.linalg.eigvals(M).imag if abs(x) > 1e-9):
        if not mu or x - mu[-1] > 1e-7:
            mu.append(x)
    cands = sorted(j * math.pi / m for m in mu for j in range(1, top + 1))
    for t in cands:
        if float(np.abs(act(expm(t * M), o) - o).max()) < 1e-8:
            return t
    return None
