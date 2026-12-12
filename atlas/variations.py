"""Tools for stop 40 (calculus of variations and optimal control): the discrete brachistochrone, surfaces of revolution
of least area, the largest polygon of given perimeter, Steiner trees by Smith's iteration over all full topologies,
shortest paths on polyhedral surfaces, time-optimal control by linear programs."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import linprog, minimize


# ---------------------------------------------------------------- the brachistochrone
def slide_time(x, y):
    """Time to slide from rest along straight pieces through the points (x_i, y_i), y_0 = 0, gravity 1 downwards, and its
    gradient with respect to the inner y's."""
    v = np.sqrt(np.maximum(-2 * y, 0.0))
    dx, dy = np.diff(x), np.diff(y)
    L = np.hypot(dx, dy)
    S = v[:-1] + v[1:]
    T = float((2 * L / S).sum())
    dv = np.where(v > 0, -1 / np.where(v > 0, v, 1), 0.0)              # dv/dy
    g = np.zeros_like(y)
    dL_dnext, dL_dprev = dy / L, -dy / L
    g[1:] += 2 * (dL_dnext * S - L * dv[1:]) / S ** 2
    g[:-1] += 2 * (dL_dprev * S - L * dv[:-1]) / S ** 2
    return T, g


def discrete_brachistochrone(N, end=(math.pi, -2.0), power=3.0):
    x = end[0] * (np.arange(N + 1) / N) ** power                       # crowded at the start, where the curve falls vertically
    y0 = end[1] * x / end[0]

    def f(inner):
        y = np.concatenate([[0.0], inner, [end[1]]])
        T, g = slide_time(x, y)
        return T, g[1:-1]

    res = minimize(f, y0[1:-1], jac=True, method="L-BFGS-B", bounds=[(None, -1e-14)] * (N - 1), options={"maxiter": 20000, "ftol": 1e-16, "gtol": 1e-12})
    return float(res.fun), x, np.concatenate([[0.0], res.x, [end[1]]])


# ---------------------------------------------------------------- surfaces of revolution
def revolution_area(x, r):
    dx, dr = np.diff(x), np.diff(r)
    L = np.hypot(dx, dr)
    A = float(np.pi * ((r[:-1] + r[1:]) * L).sum())
    g = np.zeros_like(r)
    g[:-1] += np.pi * (L - (r[:-1] + r[1:]) * dr / L)
    g[1:] += np.pi * (L + (r[:-1] + r[1:]) * dr / L)
    return A, g


def least_revolution(h, N=400, bow=0.1):
    x = np.linspace(-h, h, N + 1)
    r0 = 1 - bow * (1 - (x / h) ** 2)

    def f(inner):
        r = np.concatenate([[1.0], inner, [1.0]])
        A, g = revolution_area(x, r)
        return A, g[1:-1]

    res = minimize(f, r0[1:-1], jac=True, method="L-BFGS-B", bounds=[(0.0, None)] * (N - 1), options={"maxiter": 50000, "ftol": 1e-16, "gtol": 1e-11})
    r = np.concatenate([[1.0], res.x, [1.0]])
    return float(res.fun), float(r.min())


# ---------------------------------------------------------------- the largest polygon of given perimeter
def polygon_ratio(z):
    """-area/perimeter^2 of the polygon with corners z = (x_0, y_0, x_1, ...) and its gradient."""
    p = z.reshape(-1, 2)
    nx, pv = np.roll(p, -1, axis=0), np.roll(p, 1, axis=0)
    A = 0.5 * float((p[:, 0] * nx[:, 1] - nx[:, 0] * p[:, 1]).sum())
    e = nx - p
    Lk = np.linalg.norm(e, axis=1)
    P = float(Lk.sum())
    dA = 0.5 * np.stack([nx[:, 1] - pv[:, 1], pv[:, 0] - nx[:, 0]], axis=1)
    back = (p - pv) / np.roll(Lk, 1)[:, None]
    dP = back - e / Lk[:, None]
    g = -(dA * P ** 2 - A * 2 * P * dP) / P ** 4
    return -A / P ** 2, g.ravel()


# ---------------------------------------------------------------- Steiner trees
def full_topologies(n):
    """All full Steiner topologies on terminals 0 .. n-1 with Steiner points n .. 2n-3, as edge arrays (T, 2n-3, 2)."""
    trees = [[(0, n), (1, n), (2, n)]]
    for k in range(3, n):
        s = n + k - 2
        nxt = []
        for t in trees:
            for i, (a, b) in enumerate(t):
                nxt.append(t[:i] + t[i + 1:] + [(a, s), (s, b), (k, s)])
        trees = nxt
    return np.array(trees, dtype=np.int64)


def smith_iteration(P_terminals, topologies, iterations, rng, floor=1e-13):
    """Optimise the Steiner points of every topology at once by Smith's reweighted least squares. Returns the lengths
    and the positions of all points (T, 2n-2, d)."""
    n, d = P_terminals.shape
    T, E, _ = topologies.shape
    S = n - 2
    X = np.empty((T, 2 * n - 2, d))
    X[:, :n] = P_terminals[None]
    X[:, n:] = P_terminals.mean(axis=0)[None, None] + 1e-3 * rng.normal(size=(T, S, d))
    a, b = topologies[..., 0], topologies[..., 1]
    tix = np.repeat(np.arange(T), E)
    for _ in range(iterations):
        lens = np.linalg.norm(X[tix, a.ravel()] - X[tix, b.ravel()], axis=1).reshape(T, E)
        w = 1.0 / np.maximum(lens, floor)
        Lss = np.zeros((T, S, S))
        rhs = np.zeros((T, S, d))
        for e in range(E):
            ae, be, we = a[:, e], b[:, e], w[:, e]
            for p, q in ((ae, be), (be, ae)):
                steiner = p >= n
                idx = np.where(steiner)[0]
                ps = p[idx] - n
                Lss[idx, ps, ps] += we[idx]
                qs = q[idx]
                both = qs >= n
                ii = idx[both]
                Lss[ii, ps[both], qs[both] - n] -= we[ii]
                jj = idx[~both]
                rhs[jj, ps[~both]] += we[jj, None] * X[jj, qs[~both]]
        X[:, n:] = np.linalg.solve(Lss, rhs)
    lens = np.linalg.norm(X[tix, a.ravel()] - X[tix, b.ravel()], axis=1).reshape(T, E)
    return lens.sum(axis=1), X


def mst_length(P):
    n = len(P)
    D = np.linalg.norm(P[:, None] - P[None], axis=2)
    inside, best, total = np.zeros(n, bool), D[0].copy(), 0.0
    inside[0] = True
    for _ in range(n - 1):
        j = int(np.where(inside, np.inf, best).argmin())
        total += best[j]
        inside[j] = True
        best = np.minimum(best, D[j])
    return float(total)


def steiner_angles(X, edges, n, tol=1e-6):
    """Angles (degrees) between the edges at each Steiner point whose three edges are all longer than tol."""
    out = []
    for s in range(n, 2 * n - 2):
        vecs = [X[b] - X[a] if a == s else X[a] - X[b] for a, b in edges if s in (a, b)]
        if all(np.linalg.norm(v) > tol for v in vecs):
            u = [v / np.linalg.norm(v) for v in vecs]
            out += [math.degrees(math.acos(max(-1.0, min(1.0, float(u[i] @ u[j]))))) for i in range(3) for j in range(i + 1, 3)]
    return out


# ---------------------------------------------------------------- shortest paths on a polyhedral surface
def surface_distances(V, faces, per_edge, queries):
    """Shortest paths over the surface of a convex polyhedron (corners V, faces as corner lists) from queries[0] to the
    other query points, on a graph whose nodes are the corners, per_edge points inside each edge, and the query points;
    nodes on the boundary of one face are joined straight across it. Dijkstra over dense rows."""
    nodes = [tuple(v) for v in V]
    face_nodes = [set(f) for f in faces]
    edge_index = {}
    for fi, f in enumerate(faces):
        for i in range(len(f)):
            a, b = f[i], f[(i + 1) % len(f)]
            key = (min(a, b), max(a, b))
            if key not in edge_index:
                ids = []
                for j in range(1, per_edge + 1):
                    t = j / (per_edge + 1)
                    nodes.append(tuple(V[key[0]] + t * (V[key[1]] - V[key[0]])))
                    ids.append(len(nodes) - 1)
                edge_index[key] = ids
            face_nodes[fi] |= set(edge_index[key])
    q_ids = []
    for q in queries:
        nodes.append(tuple(q))
        q_ids.append(len(nodes) - 1)
        for fi, f in enumerate(faces):
            P = V[list(f)]
            nrm = np.cross(P[1] - P[0], P[2] - P[0])
            nrm /= np.linalg.norm(nrm)
            if abs(float((np.asarray(q) - P[0]) @ nrm)) < 1e-9:
                face_nodes[fi].add(q_ids[-1])
    X = np.array(nodes)
    member = [[] for _ in range(len(X))]
    face_arrays = [np.array(sorted(s)) for s in face_nodes]
    for fi, arr in enumerate(face_arrays):
        for u in arr:
            member[u].append(fi)
    dist = np.full(len(X), np.inf)
    done = np.zeros(len(X), bool)
    dist[q_ids[0]] = 0.0
    for _ in range(len(X)):
        u = int(np.where(done, np.inf, dist).argmin())
        if not np.isfinite(dist[u]):
            break
        done[u] = True
        for fi in member[u]:
            arr = face_arrays[fi]
            nd = dist[u] + np.linalg.norm(X[arr] - X[u], axis=1)
            better = nd < dist[arr]
            dist[arr[better]] = nd[better]
    return [float(dist[i]) for i in q_ids[1:]]


# ---------------------------------------------------------------- control
def lp_reachable(x0, v0, T, N):
    """Whether |u| <= 1, piecewise constant over N steps, can bring (x0, v0) to (0, 0) at time T; and a basic solution."""
    dt = T / N
    k = np.arange(N)
    cx = dt * dt / 2 + (N - 1 - k) * dt * dt
    A = np.stack([cx, np.full(N, dt)])
    b = np.array([-x0 - v0 * T, -v0])
    res = linprog(np.zeros(N), A_eq=A, b_eq=b, bounds=[(-1, 1)] * N, method="highs-ds")
    return res.status == 0, (res.x if res.status == 0 else None)


def least_time_lp(x0, v0, N, hi=20.0):
    lo = 0.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if lp_reachable(x0, v0, mid, N)[0]:
            hi = mid
        else:
            lo = mid
    return hi, lp_reachable(x0, v0, hi, N)[1]
