"""Tools for stop 35 (potential theory): resistor networks with exact fractions, walks on spheres in a regular polygon,
the gravitational potential of a solid by quadrature, charges on a sphere."""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
from scipy.sparse.linalg import spsolve


# ---------------------------------------------------------------- networks
def solve_exact(A, b):
    """x with A x = b, fractions throughout."""
    n = len(A)
    M = [[Fraction(v) for v in row] + [Fraction(b[i])] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        M[c] = [v / M[c][c] for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [v - f * w for v, w in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def potentials(A, source, sink):
    """Potentials with unit current in at `source` and out at `sink` (sink at 0): the potential at the source is the
    resistance between them."""
    n = len(A)
    keep = [i for i in range(n) if i != sink]
    L = [[(sum(int(x) for x in A[i]) if i == j else -int(A[i][j])) for j in keep] for i in keep]
    v = solve_exact(L, [1 if i == source else 0 for i in keep])
    out = [Fraction(0)] * n
    for i, x in zip(keep, v):
        out[i] = x
    return out


def hitting_steps(A, start, target):
    """Mean number of steps of the walk to a random neighbour from `start` until it first stands on `target`."""
    n = len(A)
    keep = [i for i in range(n) if i != target]
    deg = [sum(int(x) for x in A[i]) for i in range(n)]
    L = [[(deg[i] if i == j else -int(A[i][j])) for j in keep] for i in keep]
    h = solve_exact(L, [deg[i] for i in keep])
    return h[keep.index(start)]


def layers(A, start):
    """Number of edges from `start` to every corner."""
    n = len(A)
    dist, front, d = {start: 0}, [start], 0
    while front:
        d += 1
        nxt = []
        for i in front:
            for j in range(n):
                if A[i][j] and j not in dist:
                    dist[j] = d
                    nxt.append(j)
        front = nxt
    return [dist[i] for i in range(n)]


# ---------------------------------------------------------------- Brownian motion in a regular polygon
def walks_on_spheres(n, side, walks, rng, eps=1e-7):
    """Brownian paths from the centre of the regular n-gon until within eps of the boundary. Each step jumps to a uniform
    point of the largest circle round the walker inside the polygon; a circle of radius r takes time r^2/2 on average
    (for the motion with mean squared displacement 2t). Returns (times, exit side, distance along the side from its
    middle)."""
    apothem = side / (2 * math.tan(math.pi / n))
    ang = 2 * math.pi * np.arange(n) / n
    N = np.stack([np.cos(ang), np.sin(ang)], axis=1)                    # outward normals of the sides
    T = np.stack([-np.sin(ang), np.cos(ang)], axis=1)
    X = np.zeros((walks, 2))
    time = np.zeros(walks)
    live = np.arange(walks)
    while len(live):
        d = apothem - X[live] @ N.T
        r = d.min(axis=1)
        go = r > eps
        live = live[go]
        r = r[go]
        th = rng.uniform(0, 2 * math.pi, len(live))
        X[live] += r[:, None] * np.stack([np.cos(th), np.sin(th)], axis=1)
        time[live] += r ** 2 / 2
    side_hit = (apothem - X @ N.T).argmin(axis=1)
    along = np.einsum("ij,ij->i", X, T[side_hit])
    return time, side_hit, along


def harmonic_extension(K, held, values):
    """The finite-element harmonic function with the given values on the held points."""
    free = np.where(~held)[0]
    u = np.where(held, values, 0.0)
    u[free] = spsolve(K[free][:, free].tocsc(), -(K @ u)[free])
    return u


# ---------------------------------------------------------------- gravity of a solid
def solid_quadrature(X, faces, order):
    """Points and weights for integrals over the convex solid with corners X (centre at the origin): each face is cut
    into a fan of triangles from its centre, each triangle joined to the origin, Gauss's rule in three collapsed
    coordinates."""
    g, w = np.polynomial.legendre.leggauss(order)
    g, w = (g + 1) / 2, w / 2
    U, V, W = np.meshgrid(g, g, g, indexing="ij")
    wu, wv, ww = np.meshgrid(w, w, w, indexing="ij")
    pts, wts, tris = [], [], []
    for f in faces:
        P = X[list(f)]
        c = P.mean(axis=0)
        for i in range(len(P)):
            a, b, cc = (c, P[i], P[(i + 1) % len(P)]) if len(P) > 3 else (P[0], P[1], P[2])
            tris.append((a, b, cc))
            p = a[None, None, None, :] + V[..., None] * (b - a) + (V * W)[..., None] * (cc - b)
            det = abs(float(np.linalg.det(np.stack([a, b, cc]))))
            pts.append((U[..., None] * p).reshape(-1, 3))
            wts.append((wu * wv * ww * U ** 2 * V * det).ravel())
            if len(P) == 3:
                break
    return np.concatenate(pts), np.concatenate(wts), np.array(tris)


def potential_at(points, Y, w, chunk=200):
    """The integral of 1/|x - y| over the solid for each x."""
    out = np.empty(len(points))
    for a in range(0, len(points), chunk):
        D = np.linalg.norm(points[a:a + chunk, None, :] - Y[None, :, :], axis=2)
        out[a:a + chunk] = (w[None, :] / D).sum(axis=1)
    return out


# ---------------------------------------------------------------- charges on a sphere
def coulomb(P):
    """Energy, the forces' parts along the sphere, and the second-order change of the energy for movements on the
    sphere (a 3N by 3N matrix whose directions off the sphere are zero)."""
    N = len(P)
    D = P[:, None, :] - P[None, :, :]
    R = np.linalg.norm(D, axis=2)
    np.fill_diagonal(R, np.inf)
    energy = float((1 / R).sum() / 2)
    grad = -(D / R[..., None] ** 3).sum(axis=1)
    tangential = grad - (grad * P).sum(axis=1, keepdims=True) * P
    B = 3 * D[..., :, None] * D[..., None, :] / R[..., None, None] ** 5 - np.eye(3)[None, None] / R[..., None, None] ** 3
    H = np.zeros((3 * N, 3 * N))
    for i in range(N):
        for j in range(N):
            if i != j:
                H[3 * i:3 * i + 3, 3 * j:3 * j + 3] = -B[i, j]
                H[3 * i:3 * i + 3, 3 * i:3 * i + 3] += B[i, j]
    Pr = np.zeros((3 * N, 3 * N))
    for i in range(N):
        Pi = np.eye(3) - np.outer(P[i], P[i])
        Pr[3 * i:3 * i + 3, 3 * i:3 * i + 3] = Pi
    Hs = Pr @ H @ Pr
    for i in range(N):
        Hs[3 * i:3 * i + 3, 3 * i:3 * i + 3] -= float(grad[i] @ P[i]) * (np.eye(3) - np.outer(P[i], P[i]))
    return energy, tangential, (Hs + Hs.T) / 2


def antiprism(z):
    """Two squares on the unit sphere at heights z and -z, the lower turned by 45 degrees."""
    r = math.sqrt(1 - z * z)
    return np.array([[r * math.cos(k * math.pi / 2), r * math.sin(k * math.pi / 2), z] for k in range(4)] +
                    [[r * math.cos(k * math.pi / 2 + math.pi / 4), r * math.sin(k * math.pi / 2 + math.pi / 4), -z] for k in range(4)])
