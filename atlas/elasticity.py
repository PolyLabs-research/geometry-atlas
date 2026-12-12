"""Tools for stop 48 (mechanics of deformable solids): bar-and-joint frames and spring networks on the edges of
polytopes, Cauchy-Born elastic constants of spring lattices, Euler buckling by Hermite beam elements, Euler's
elastica by shooting, and plane-stress finite elements for a plate with a round hole."""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, svd
from scipy.optimize import brentq
from scipy.sparse.linalg import spsolve


# ---------------------------------------------------------------- frames and spring networks
def edges_by_distance(X, rel=1e-6):
    """Pairs of points at the shortest distance (to a relative tolerance); returns (pairs, that distance)."""
    D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1))
    iu = np.triu_indices(len(X), 1)
    d = D[iu]
    m = d.min()
    keep = d < m * (1 + rel)
    return np.stack([iu[0][keep], iu[1][keep]], axis=1), float(m)


def rigidity_matrix(X, E):
    """A row per bar: the unit direction (i - j) at i, its negative at j."""
    n, d = X.shape
    R = np.zeros((len(E), n * d))
    u = X[E[:, 0]] - X[E[:, 1]]
    u /= np.linalg.norm(u, axis=1)[:, None]
    for k in range(d):
        R[np.arange(len(E)), E[:, 0] * d + k] = u[:, k]
        R[np.arange(len(E)), E[:, 1] * d + k] = -u[:, k]
    return R


def rank_report(R, zero=1e-9, gap=1e-5):
    s = svd(R, compute_uv=False, lapack_driver="gesdd")
    smax = s[0]
    r = s / smax
    rank = int((r > zero).sum())
    return {"rank": rank, "smallest_kept": float(r[rank - 1]), "largest_dropped": float(r[rank]) if rank < len(r) else 0.0,
            "in_gap": int(((r > zero) & (r < gap)).sum())}


def group_values(vals, tol=1e-6):
    vals = np.sort(vals)
    out, start = [], 0
    for i in range(1, len(vals) + 1):
        if i == len(vals) or vals[i] - vals[i - 1] > tol:
            g = vals[start:i]
            out.append((float(g.mean()), int(len(g)), float(g.max() - g.min())))
            start = i
    return out


# ---------------------------------------------------------------- lattice elasticity
def stiffness_tensor(shell, cell_volume):
    """C_ijkl = (1/2V) sum over neighbours v of v_i v_j v_k v_l / |v|^2 (unit springs, central forces)."""
    w = 1.0 / (shell ** 2).sum(1)
    return np.einsum("n,ni,nj,nk,nl->ijkl", w, shell, shell, shell, shell) / (2 * cell_volume)


def isotropic_part(C):
    d = C.shape[0]
    I = np.eye(d)
    S = np.einsum("ij,kl->ijkl", I, I) + np.einsum("ik,jl->ijkl", I, I) + np.einsum("il,jk->ijkl", I, I)
    mu = np.einsum("iijj->", C) / (d * (d + 2))
    return mu, mu * S


def anisotropy(C):
    mu, iso = isotropic_part(C)
    return mu, float(np.linalg.norm(C - iso) / np.linalg.norm(C))


def unique_axes(cands, tol=1e-9):
    axes = []
    for c in cands:
        c = c / np.linalg.norm(c)
        if not any(abs(abs(c @ a) - 1) < tol for a in axes):
            axes.append(c)
    return np.array(axes)


def cube_axes(shell, kind):
    """The cube's axes read off a neighbour shell: the octahedron's corners, the cube's edges, or the sums of
    perpendicular corners of the cuboctahedron (centres of its square faces)."""
    n = len(shell)
    if kind == "octahedron":
        c = list(shell)
    elif kind == "cube":
        pairs, _ = edges_by_distance(shell)
        c = [shell[i] - shell[j] for i, j in pairs]
    else:
        G = shell @ shell.T
        c = [shell[i] + shell[j] for i in range(n) for j in range(i + 1, n) if abs(G[i, j]) < 1e-9 * G[i, i]]
    Q = unique_axes(c)
    assert Q.shape == (3, 3) and np.allclose(Q @ Q.T, np.eye(3), atol=1e-9), Q
    return Q


def rotate(C, Q):
    return np.einsum("ai,bj,ck,dl,ijkl->abcd", Q, Q, Q, Q, C)


# ---------------------------------------------------------------- Euler buckling (Hermite cubic beam elements)
def buckling_loads(n, ends, count=3):
    """EI = 1, length 1, n elements; ends in {'pinned', 'clamped', 'free'} at x = 0 and x = 1. Solves K q = P G q."""
    h = 1.0 / n
    k = np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h], [-12, -6 * h, 12, -6 * h], [6 * h, 2 * h * h, -6 * h, 4 * h * h]]) / h ** 3
    g = np.array([[36, 3 * h, -36, 3 * h], [3 * h, 4 * h * h, -3 * h, -h * h], [-36, -3 * h, 36, -3 * h], [3 * h, -h * h, -3 * h, 4 * h * h]]) / (30 * h)
    N = 2 * (n + 1)
    K, G = np.zeros((N, N)), np.zeros((N, N))
    for e in range(n):
        idx = slice(2 * e, 2 * e + 4)
        K[idx, idx] += k
        G[idx, idx] += g
    fixed = []
    for node, kind in ((0, ends[0]), (n, ends[1])):
        if kind in ("pinned", "clamped"):
            fixed.append(2 * node)
        if kind == "clamped":
            fixed.append(2 * node + 1)
    free = [i for i in range(N) if i not in fixed]
    vals = eigh(K[np.ix_(free, free)], G[np.ix_(free, free)], eigvals_only=True)
    return np.sort(vals)[:count]


# ---------------------------------------------------------------- the elastica
def elastica_shot(alpha, lam, s_end=0.5):
    """theta'' = -lam sin(theta), theta(0) = alpha, theta'(0) = 0; x' = cos theta. Returns (theta, x) at s_end."""
    f = lambda s, y: [y[1], -lam * math.sin(y[0]), math.cos(y[0])]
    sol = solve_ivp(f, (0, s_end), [alpha, 0.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-14)
    return sol.y[0, -1], sol.y[2, -1]


def elastica(alpha):
    """The load lam (EI = 1, length 1) at which a pinned strut's ends turn by alpha (first mode: theta = 0 at the middle),
    and the chord over length. Found by shooting from lam = pi^2 upward."""
    lo = math.pi ** 2
    assert elastica_shot(alpha, lo)[0] >= 0
    hi = lo
    while elastica_shot(alpha, hi)[0] > 0:
        lo, hi = hi, hi * 1.2
    lam = brentq(lambda l: elastica_shot(alpha, l)[0], lo, hi, xtol=1e-14, rtol=1e-15)
    _, x_half = elastica_shot(alpha, lam)
    return lam, 2 * x_half


# ---------------------------------------------------------------- Kirsch's hole (plane stress, linear triangles)
def kirsch_plate(rings=240, sectors=120, outer=40.0, nu=0.3):
    """Quarter ring 1 <= r <= outer, polar grid (radii geometric), traction of the uniform stress sigma_xx = 1 on the rim,
    u_y = 0 on the x axis, u_x = 0 on the y axis. Returns the node grid, triangles, cell of each triangle and element stresses."""
    r = outer ** (np.arange(rings + 1) / rings)
    t = 0.5 * math.pi * np.arange(sectors + 1) / sectors
    Rg, Tg = np.meshgrid(r, t, indexing="ij")
    P = np.stack([(Rg * np.cos(Tg)).ravel(), (Rg * np.sin(Tg)).ravel()], axis=1)
    node = lambda i, j: i * (sectors + 1) + j
    tris, cell = [], []
    for i in range(rings):
        for j in range(sectors):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            tris += [(a, b, c), (a, c, d)]
            cell += [(i, j), (i, j)]
    T = np.array(tris)
    x, y = P[T, 0], P[T, 1]
    b = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], 1)
    c = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], 1)
    A = 0.5 * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0])
    assert (A > 0).all()
    B = np.zeros((len(T), 3, 6))
    B[:, 0, 0::2] = b
    B[:, 1, 1::2] = c
    B[:, 2, 0::2] = c
    B[:, 2, 1::2] = b
    B /= (2 * A)[:, None, None]
    D = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]]) / (1 - nu * nu)
    Ke = np.einsum("e,eai,ab,ebj->eij", A, B, D, B)
    dof = np.stack([2 * T, 2 * T + 1], axis=2).reshape(len(T), 6)
    n = 2 * len(P)
    K = sp.csr_matrix((Ke.ravel(), (np.repeat(dof, 6, axis=1).ravel(), np.tile(dof, (1, 6)).ravel())), shape=(n, n))
    f = np.zeros(n)
    for j in range(sectors):
        p, q = node(rings, j), node(rings, j + 1)
        e = P[q] - P[p]
        L = np.linalg.norm(e)
        nrm = np.array([e[1], -e[0]]) / L
        nrm = nrm if nrm @ (P[p] + P[q]) > 0 else -nrm
        f[2 * p] += 0.5 * L * nrm[0]
        f[2 * q] += 0.5 * L * nrm[0]
    fixed = [2 * node(i, 0) + 1 for i in range(rings + 1)] + [2 * node(i, sectors) for i in range(rings + 1)]
    free = np.setdiff1d(np.arange(n), fixed)
    u = np.zeros(n)
    u[free] = spsolve(K[free][:, free].tocsc(), f[free])
    stress = np.einsum("ab,ebj,ej->ea", D, B, u[dof])
    centroid = P[T].mean(axis=1)
    return {"P": P, "T": T, "cell": np.array(cell), "stress": stress, "centroid": centroid, "radii": r, "angles": t, "u": u}


def hoop(stress, xy):
    th = np.arctan2(xy[:, 1], xy[:, 0])
    s, c = np.sin(th), np.cos(th)
    return stress[:, 0] * s * s + stress[:, 1] * c * c - 2 * stress[:, 2] * s * c


def hole_hoop(res, sector, cells=3):
    """Hoop stress of the cells of one sector nearest the hole (two triangles averaged; radius = mean centroid radius),
    and the quadratic through the innermost three extrapolated to r = 1."""
    h = hoop(res["stress"], res["centroid"])
    rad = np.linalg.norm(res["centroid"], axis=1)
    rs, vs = [], []
    for i in range(cells):
        sel = (res["cell"][:, 0] == i) & (res["cell"][:, 1] == sector)
        rs.append(float(rad[sel].mean()))
        vs.append(float(h[sel].mean()))
    coef = np.polyfit(rs, vs, cells - 1)
    return float(np.polyval(coef, 1.0)), rs, vs


def hole_hoop_from_displacement(res, E=1.0):
    """Amendment 1: on the hole (r = 1, radial stress 0) sigma_tt = E (u_r + d u_t/d theta) / r, from the nodal displacements
    of the first ring; d u_t/d theta by central differences, with u_t odd about both axes."""
    t = res["angles"]
    n = len(t)
    u = res["u"].reshape(-1, 2)[:n]                     # ring 0 = the hole, nodes j = 0 .. sectors
    ur = u[:, 0] * np.cos(t) + u[:, 1] * np.sin(t)
    ut = -u[:, 0] * np.sin(t) + u[:, 1] * np.cos(t)
    ext_t = np.concatenate([[-t[1]], t, [math.pi - t[-2]]])
    ext_u = np.concatenate([[-ut[1]], ut, [-ut[-2]]])
    dut = (ext_u[2:] - ext_u[:-2]) / (ext_t[2:] - ext_t[:-2])
    return E * (ur + dut) / res["radii"][0]


def ring_exact_hoop(theta, r=1.0, outer=40.0):
    """Exact hoop stress in the ring 1 <= r <= outer with the uniform stress sigma_xx = 1's traction on the rim and a free hole:
    Lame's part plus the cos 2 theta part from phi = (A r^2 + B r^4 + C r^-2 + D) cos 2 theta."""
    A0 = 0.5 * outer ** 2 / (outer ** 2 - 1)
    lame = A0 + A0 / r ** 2
    M = np.array([[-2, 0, -6, -4], [2, 6, -6, -2], [-2, 0, -6 * outer ** -4, -4 * outer ** -2], [2, 6 * outer ** 2, -6 * outer ** -4, -2 * outer ** -2]], dtype=float)
    A, B, C, D = np.linalg.solve(M, [0, 0, 0.5, -0.5])
    return lame + (2 * A + 12 * B * r ** 2 + 6 * C * r ** -4) * np.cos(2 * np.asarray(theta))
