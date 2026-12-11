"""Tools for stop 34 (partial differential equations): linear finite elements on triangulated shapes in the plane or in
space, exact notes of four drums and of the tetrahedron's surface, a radial wave solver, Godunov's scheme for Burgers."""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, spsolve


# ---------------------------------------------------------------- meshes and matrices
def subdivide(triangles, k):
    """Cut each triangle (three points, any dimension) into k^2 equal ones; points shared by neighbours are merged.
    Returns (points, triangles as rows of three point numbers)."""
    ii, jj = np.meshgrid(np.arange(k + 1), np.arange(k + 1), indexing="ij")
    keep = ii + jj <= k
    I, J = ii[keep], jj[keep]
    local = -np.ones((k + 1, k + 1), dtype=np.int64)
    local[I, J] = np.arange(len(I))
    up = [(i, j) for i in range(k) for j in range(k - i)]
    down = [(i, j) for i in range(k - 1) for j in range(k - 1 - i)]
    ui, uj = np.array([p[0] for p in up]), np.array([p[1] for p in up])
    cells = [np.stack([local[ui, uj], local[ui + 1, uj], local[ui, uj + 1]], axis=1)]
    if down:
        di, dj = np.array([p[0] for p in down]), np.array([p[1] for p in down])
        cells.append(np.stack([local[di + 1, dj], local[di + 1, dj + 1], local[di, dj + 1]], axis=1))
    cells = np.concatenate(cells)
    pts, tris = [], []
    for n, (A, B, C) in enumerate(triangles):
        A, B, C = (np.asarray(v, dtype=float) for v in (A, B, C))
        pts.append(A[None, :] + (I / k)[:, None] * (B - A)[None, :] + (J / k)[:, None] * (C - A)[None, :])
        tris.append(cells + n * len(I))
    P, T = np.concatenate(pts), np.concatenate(tris)
    _, first, inverse = np.unique(np.round(P, 9), axis=0, return_index=True, return_inverse=True)
    return P[first], inverse.reshape(-1)[T]


def assemble(P, T):
    """Stiffness and mass matrices of linear elements (sparse), and the area."""
    p0, p1, p2 = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    e = [p2 - p1, p0 - p2, p1 - p0]                                   # the side opposite each corner
    area = 0.5 * np.sqrt(np.maximum((e[1] ** 2).sum(1) * (e[2] ** 2).sum(1) - ((e[1] * e[2]).sum(1)) ** 2, 0))
    rows, cols, kv, mv = [], [], [], []
    for a in range(3):
        for b in range(3):
            rows.append(T[:, a])
            cols.append(T[:, b])
            kv.append((e[a] * e[b]).sum(1) / (4 * area))
            mv.append(area / (6 if a == b else 12))
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    n = len(P)
    K = sp.csr_matrix((np.concatenate(kv), (rows, cols)), shape=(n, n))
    M = sp.csr_matrix((np.concatenate(mv), (rows, cols)), shape=(n, n))
    return K, M, float(area.sum())


def boundary_points(T, n):
    """Points on a side that belongs to one triangle only."""
    E = np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [0, 2]]]), axis=1)
    uniq, counts = np.unique(E, axis=0, return_counts=True)
    out = np.zeros(n, dtype=bool)
    out[uniq[counts == 1].ravel()] = True
    return out


def lowest_notes(K, M, held, count, shift=0.0):
    """The smallest eigenvalues of K u = lambda M u with u = 0 on the held points."""
    free = np.where(~held)[0]
    Kf, Mf = K[free][:, free].tocsc(), M[free][:, free].tocsc()
    vals = eigsh(Kf, k=count, M=Mf, sigma=shift, which="LM", return_eigenvectors=False)
    return np.sort(vals)


def poisson(K, M, held, load=2.0):
    """u with -Laplacian u = load, u = 0 on the held points; returns (u, integral of u)."""
    free = np.where(~held)[0]
    u = np.zeros(K.shape[0])
    u[free] = spsolve(K[free][:, free].tocsc(), load * (M @ np.ones(K.shape[0]))[free])
    return u, float(np.ones(K.shape[0]) @ (M @ u))


def richardson(values):
    """From results on meshes of step h, h/2, h/4 with error like h^2: the extrapolated value and the change from the
    extrapolation one level coarser (a measure of what is left)."""
    v1, v2, v3 = (np.asarray(v, dtype=float) for v in values)
    fine, coarse = (4 * v3 - v2) / 3, (4 * v2 - v1) / 3
    return fine, np.abs(fine - coarse)


def polygon_slice(n, R):
    """The triangle between the centre, a corner and the middle of a side of the regular n-gon of circumradius R."""
    a = math.pi / n
    return [(0.0, 0.0), (R, 0.0), (R * math.cos(a) * math.cos(a), R * math.cos(a) * math.sin(a))]


def on_outer_side(P, n, R):
    a = math.pi / n
    return np.abs(P @ np.array([math.cos(a), math.sin(a)]) - R * math.cos(a)) < 1e-9


def surface_triangles(X, faces):
    """Triangles covering the faces of a solid: a triangular face as it is, any other as a fan from its centre."""
    out = []
    centre = X.mean(axis=0)
    for f in faces:
        V = X[list(f)]
        c = V.mean(axis=0)
        nrm = (c - centre) / np.linalg.norm(c - centre)
        u = (V[0] - c) / np.linalg.norm(V[0] - c)
        w = np.cross(nrm, u)
        order = np.argsort(np.arctan2((V - c) @ w, (V - c) @ u))
        V = V[order]
        if len(V) == 3:
            out.append((V[0], V[1], V[2]))
        else:
            out += [(c, V[i], V[(i + 1) % len(V)]) for i in range(len(V))]
    return out


# ---------------------------------------------------------------- exact notes
def drum_notes(kind, top):
    """All eigenvalues up to `top`, with multiplicity, of four drums (see docs/stop-34-predictions.md, P1)."""
    out = []
    square = kind in ("square", "right isosceles triangle")
    c = math.pi ** 2 if square else 16 * math.pi ** 2 / 9
    M = int(math.sqrt(top / c)) + 2
    all_pairs = kind in ("square", "equilateral triangle")
    for m in range(1, M + 1):
        for n in range(1, M + 1):
            if all_pairs or m > n:
                out.append(c * (m * m + n * n + (0 if square else m * n)))
    return np.sort(np.array([x for x in out if x <= top]))


def tetrahedron_notes(top):
    """Notes of the surface of the regular tetrahedron of edge 1: (4 pi^2/3)(m^2 + mn + n^2) over the hexagonal lattice,
    opposite points counted once; 0 included."""
    c = 4 * math.pi ** 2 / 3
    M = int(math.sqrt(top / c)) + 3
    pts = [c * (m * m + m * n + n * n) for m in range(-2 * M, 2 * M + 1) for n in range(-2 * M, 2 * M + 1) if (m, n) != (0, 0)]
    vals = np.sort(np.array([x for x in pts if x <= top]))
    return np.concatenate([[0.0], vals[::2]])


# ---------------------------------------------------------------- waves and shocks
def radial_wave(d, g, times, r_max=6.0, dr=1e-3):
    """u_tt = u_rr + (d - 1)/r u_r with u = 0, u_t = g(r) at t = 0, by leapfrog (time step dr/2); the values at r = 0 at
    the given times."""
    r = np.arange(0.0, r_max + dr / 2, dr)
    dt = dr / 2

    def lap(u):
        out = np.zeros_like(u)
        out[1:-1] = (u[2:] - 2 * u[1:-1] + u[:-2]) / dr ** 2 + (d - 1) / r[1:-1] * (u[2:] - u[:-2]) / (2 * dr)
        out[0] = 2 * d * (u[1] - u[0]) / dr ** 2
        return out

    G = g(r)
    prev, cur = np.zeros_like(r), dt * G + dt ** 3 / 6 * lap(G)
    wanted = {int(round(t / dt)): t for t in times}
    out, step = {}, 1
    while len(out) < len(wanted):
        if step in wanted:
            out[wanted[step]] = float(cur[0])
        prev, cur = cur, 2 * cur - prev + dt ** 2 * lap(cur)
        step += 1
    return out


def burgers_godunov(cells, times):
    """u_t + u u_x = 0 from sin(pi x) on [-1, 1), periodic, by Godunov's scheme; at each time: (largest value, integral
    of u^2)."""
    dx = 2.0 / cells
    edges = -1 + dx * np.arange(cells + 1)
    u = (np.cos(math.pi * edges[:-1]) - np.cos(math.pi * edges[1:])) / (math.pi * dx)
    t, out = 0.0, {}
    for target in sorted(times):
        while t < target - 1e-14:
            dt = min(0.5 * dx / max(float(np.abs(u).max()), 1e-12), target - t)
            ul, ur = u, np.roll(u, -1)                                 # across the right side of each cell
            F = np.maximum(np.maximum(ul, 0) ** 2, np.minimum(ur, 0) ** 2) / 2
            u = u - dt / dx * (F - np.roll(F, 1))
            t += dt
        out[target] = (float(u.max()), float((u ** 2).sum() * dx))
    return out
