"""Tools for stop 25: Nystrom's method, Abel's operator and transform, descent times along curves, the double layer
on an ellipse, Funk and Hecke's formula, Symm's equation on polygons, the single layer on the surface of a solid
(constant panels, reduced by the solid's symmetries), equations on a half-line, Chandrasekhar's H-function.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad
from scipy.spatial import ConvexHull, cKDTree
from scipy.special import erf, expn, roots_jacobi

from atlas.globalanalysis import reflections_of
from atlas.topology import faces_by_dimension


# ---------------------------------------------------------------- quadrature and Nystrom's method
def gauss(n, a=0.0, b=1.0):
    x, w = np.polynomial.legendre.leggauss(n)
    return (b - a) / 2 * x + (a + b) / 2, (b - a) / 2 * w


def nystrom(kernel, rhs, x, w, c):
    """Values at the points x of the solution of u - c K u = rhs, the integral replaced by the rule (x, w)."""
    A = np.eye(len(x)) - c * kernel(x[:, None], x[None, :]) * w[None, :]
    return np.linalg.solve(A, rhs(x))


def green_kernel(x, y):
    return np.minimum(x, y) * (1 - np.maximum(x, y))


def legendre_values(N, x):
    """The orthonormal Legendre functions of [0, 1], degrees 0 .. N-1, at the points x: array (len(x), N)."""
    x = np.atleast_1d(np.asarray(x, dtype=float))
    P = np.zeros((len(x), N))
    t = 2 * x - 1
    P[:, 0] = 1
    if N > 1:
        P[:, 1] = t
    for n in range(1, N - 1):
        P[:, n + 1] = ((2 * n + 1) * t * P[:, n] - n * P[:, n - 1]) / (n + 1)
    return P * np.sqrt(2 * np.arange(N) + 1)[None, :]


# ---------------------------------------------------------------- Abel
def abel(f, x, n=60):
    """Integral from 0 to x of f(t) / sqrt(x - t) dt, with t = x sin^2(phi)."""
    phi, w = gauss(n, 0.0, math.pi / 2)
    return float(2 * math.sqrt(x) * (w * f(x * np.sin(phi) ** 2) * np.sin(phi)).sum())


def abel_transform(f, y, n=60):
    """2 * integral from y to 1 of f(r) r dr / sqrt(r^2 - y^2), with r^2 = y^2 + (1 - y^2) sin^2(phi)."""
    phi, w = gauss(n, 0.0, math.pi / 2)
    r = np.sqrt(y * y + (1 - y * y) * np.sin(phi) ** 2)
    return float(2 * math.sqrt(1 - y * y) * (w * f(r, (1 - y * y) * np.cos(phi) ** 2) * np.cos(phi)).sum())


def abel_inverse(dF_over_y, r, n=60):
    """-(1/pi) * integral from r to 1 of F'(y) dy / sqrt(y^2 - r^2), given F'(y)/y as a function of (y, 1 - y^2)."""
    phi, w = gauss(n, 0.0, math.pi / 2)
    y = np.sqrt(r * r + (1 - r * r) * np.sin(phi) ** 2)
    return float(-math.sqrt(1 - r * r) / math.pi * (w * dF_over_y(y, (1 - r * r) * np.cos(phi) ** 2) * np.cos(phi)).sum())


def descent_time(curve, t0, n=80, g=1.0):
    """Time for a bead to slide without friction from rest at parameter t0 to parameter 0 along curve(t) -> (x, y,
    dx/dt, dy/dt): the integral of ds / v with v^2 = 2 g (y(t0) - y), with t = t0 (1 - u^2)."""
    u, w = gauss(n, 0.0, 1.0)
    t = t0 * (1 - u * u)
    _, y, dx, dy = curve(t)
    h = curve(np.array([t0]))[1][0]
    return float((w * np.hypot(dx, dy) * 2 * abs(t0) * u / np.sqrt(2 * g * (h - y))).sum())


# ---------------------------------------------------------------- the double layer on an ellipse
def ellipse_double_layer(a, b, n):
    """Points t_j = 2 pi j / n on (a cos t, b sin t); the matrix of the double-layer operator with the trapezoid rule
    (kernel (1/(2 pi)) (x - y).n(y) / |x - y|^2, n the outer normal), and the boundary points and normals*speed."""
    t = 2 * math.pi * np.arange(n) / n
    X = np.stack([a * np.cos(t), b * np.sin(t)], axis=1)
    Nrm = np.stack([b * np.cos(t), a * np.sin(t)], axis=1)            # outer normal times the speed |x'(t)|
    D = X[:, None, :] - X[None, :, :]
    r2 = (D ** 2).sum(axis=2)
    np.fill_diagonal(r2, 1.0)
    K = (D * Nrm[None, :, :]).sum(axis=2) / r2 / (2 * math.pi)
    np.fill_diagonal(K, -a * b / (4 * math.pi * (a * a * np.sin(t) ** 2 + b * b * np.cos(t) ** 2)))
    return t, X, Nrm, K * (2 * math.pi / n)


def double_layer_potential(X, Nrm, density, points):
    """The double-layer potential of the density at points inside the curve."""
    n = len(X)
    D = np.asarray(points, dtype=float)[:, None, :] - X[None, :, :]
    k = (D * Nrm[None, :, :]).sum(axis=2) / (D ** 2).sum(axis=2) / (2 * math.pi)
    return (k * density[None, :]).sum(axis=1) * (2 * math.pi / n)


# ---------------------------------------------------------------- Funk and Hecke on spheres
def polynomial(coefficients, t):
    return sum(float(c) * t ** k for k, c in enumerate(coefficients))


def sphere_single_layer_factor(d, coefficients, area_d_minus_1, area_d, n=40):
    """The factor by which the single layer of the unit d-sphere (kernel 1/((d-1) area_d r^(d-1))) multiplies the
    harmonics whose zonal polynomial (value 1 at 1) has the given coefficients: Funk and Hecke's integral, by a
    Gauss-Jacobi rule that takes the kernel's singularity into its weight."""
    t, w = roots_jacobi(n, -0.5, (d - 2) / 2)
    const = area_d_minus_1 / ((d - 1) * area_d) * 2 ** (-(d - 1) / 2)
    return float(const * (w * polynomial(coefficients, t)).sum())


def circle_log_factor(coefficients):
    """The same on the circle with the kernel -(1/(2 pi)) log |x - y|, |x - y| = 2 sin(theta/2)."""
    P = lambda th: polynomial(coefficients, math.cos(th))
    smooth = lambda th: -math.log(2 * math.sin(th / 2) / th) * P(th) if th > 0 else 0.0
    part1 = quad(smooth, 0, math.pi, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    part2 = quad(lambda th: -P(th), 0, math.pi, weight="alg-loga", wvar=(0, 0), epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    return (part1 + part2) / math.pi


# ---------------------------------------------------------------- the logarithmic kernel on straight panels
def log_integral(P, A, B):
    """Integral of log |P - y| over the segment from A to B, for points P (..., 2) and segments A, B (..., 2)."""
    L = np.linalg.norm(B - A, axis=-1)
    tau = (B - A) / L[..., None]
    rel = P - A
    s0 = (rel * tau).sum(axis=-1)
    d = np.abs(rel[..., 0] * tau[..., 1] - rel[..., 1] * tau[..., 0])

    def prim(u):
        q = u * u + d * d
        return 0.5 * u * np.log(np.where(q > 0, q, 1.0)) - u + d * np.arctan2(u, d)

    return prim(L - s0) - prim(-s0)


def symm_polygon(corner, midpoint, images, M, grading=3.0, chunk=16):
    """Symm's equation on a curve made of the images (2 x 2 matrices) of the straight piece from `corner` to
    `midpoint`, with M constant panels graded towards the corner. Returns the panel midpoints' distances from the
    corner, the lengths, the reduced matrix A[i, j] = sum over the images of the integral of log |c_i - y| over
    panel j, the total length of each panel's orbit, and the integrals of log |y| over each orbit."""
    corner, midpoint = np.asarray(corner, dtype=float), np.asarray(midpoint, dtype=float)
    frac = (np.arange(M + 1) / M) ** grading
    nodes = corner[None, :] + frac[:, None] * (midpoint - corner)[None, :]
    A0, B0 = nodes[:-1], nodes[1:]
    centres = (A0 + B0) / 2
    lengths = np.linalg.norm(B0 - A0, axis=1)
    G = np.asarray(images, dtype=float)                                # (g, 2, 2)
    As = np.einsum("gab,jb->gja", G, A0)
    Bs = np.einsum("gab,jb->gja", G, B0)
    A = np.zeros((M, M))
    for a in range(0, M, chunk):
        P = centres[a:a + chunk][:, None, None, :]
        A[a:a + chunk] = log_integral(P, As[None], Bs[None]).sum(axis=1)
    origin = log_integral(np.zeros((1, 1, 1, 2)), As[None], Bs[None]).sum(axis=1)[0]
    dist = np.linalg.norm(centres - corner[None, :], axis=1)
    return {"distance": dist, "length": lengths, "centres": centres, "matrix": A, "orbit_length": len(G) * lengths, "log_at_origin": origin}


def symm_solve(S, boundary_values=None):
    """With boundary_values None: the equilibrium density (total charge 1) and the capacity. Otherwise the density
    and constant c with (V sigma)(x) + c = boundary_values and total charge 0, and the value of V sigma + c at 0."""
    M = len(S["length"])
    big = np.zeros((M + 1, M + 1))
    big[:M, :M] = S["matrix"]
    big[:M, M] = 1.0
    big[M, :M] = S["orbit_length"]
    rhs = np.zeros(M + 1)
    if boundary_values is None:
        rhs[M] = 1.0
    else:
        rhs[:M] = boundary_values
    sol = np.linalg.solve(big, rhs)
    sigma, c = sol[:M], sol[M]
    if boundary_values is None:
        return sigma, math.exp(-c)
    return sigma, float(S["log_at_origin"] @ sigma + c)


# ---------------------------------------------------------------- the Newtonian kernel on flat panels
def triangle_potential(P, T):
    """Integral of dS / |P - y| over each triangle: points P (m, 3), triangles T (n, 3, 3); result (m, n).
    (Wilton, Rao, Glisson and others, 1984: a sum over the edges.)"""
    v0 = T[:, 0]
    nrm = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    nrm = nrm / np.linalg.norm(nrm, axis=1)[:, None]
    h = ((P[:, None, :] - v0[None, :, :]) * nrm[None, :, :]).sum(axis=2)          # (m, n)
    absh = np.abs(h)
    out = np.zeros_like(h)
    for i in range(3):
        a, b = T[:, i], T[:, (i + 1) % 3]
        edge = b - a
        L = np.linalg.norm(edge, axis=1)
        t = edge / L[:, None]
        u = np.cross(t, nrm)                                                      # outward, in the plane
        da = a[None, :, :] - P[:, None, :]
        db = b[None, :, :] - P[:, None, :]
        P0 = (da * u[None, :, :]).sum(axis=2)
        lm = (da * t[None, :, :]).sum(axis=2)
        lp = (db * t[None, :, :]).sum(axis=2)
        Rm = np.linalg.norm(da, axis=2)
        Rp = np.linalg.norm(db, axis=2)
        R02 = P0 * P0 + h * h
        # log((Rp + lp)/(Rm + lm)), written without cancellation when both l are negative
        neg = (lp + lm) < 0
        num = np.where(neg, Rm - lm, Rp + lp)
        den = np.where(neg, Rp - lp, Rm + lm)
        ok = (num > 0) & (den > 0)
        f = np.where(ok, np.log(np.where(ok, num, 1.0) / np.where(ok, den, 1.0)), 0.0)
        dp = R02 + absh * Rp
        dm = R02 + absh * Rm
        ang = np.arctan2(P0 * lp, np.where(dp > 0, dp, 1.0)) - np.arctan2(P0 * lm, np.where(dm > 0, dm, 1.0))
        out += P0 * f - absh * ang
    return out


def subdivide(tri, m):
    """The m^2 congruent small triangles of a triangle (3, 3), same orientation."""
    v0, v1, v2 = tri
    e1, e2 = (v1 - v0) / m, (v2 - v0) / m
    out = []
    for i in range(m):
        for j in range(m - i):
            p = v0 + i * e1 + j * e2
            out.append([p, p + e1, p + e2])
            if j < m - i - 1:
                out.append([p + e1, p + e1 + e2, p + e2])
    return np.array(out)


def solid_faces(X):
    """Faces of the convex hull of X as lists of vertex numbers in cyclic order, seen from outside anticlockwise."""
    X = np.asarray(X, dtype=float)
    centre = X.mean(axis=0)
    out = []
    for f in faces_by_dimension(X)[2]:
        pts = X[list(f)]
        c = pts.mean(axis=0)
        nrm = np.cross(pts[1] - pts[0], pts[2] - pts[0])
        nrm = nrm / np.linalg.norm(nrm)
        if nrm @ (c - centre) < 0:
            nrm = -nrm
        e1 = (pts[0] - c) / np.linalg.norm(pts[0] - c)
        e2 = np.cross(nrm, e1)
        ang = np.arctan2((pts - c) @ e2, (pts - c) @ e1)
        out.append([f[k] for k in np.argsort(ang)])
    return out


def solid_panels(X, m):
    """Triangular panels on the surface: a triangular face is cut into m^2 triangles; any other face into a fan of
    triangles from its centre, each cut into m^2."""
    X = np.asarray(X, dtype=float)
    parts = []
    for f in solid_faces(X):
        pts = X[f]
        if len(f) == 3:
            parts.append(subdivide(pts, m))
        else:
            c = pts.mean(axis=0)
            for k in range(len(f)):
                parts.append(subdivide(np.array([c, pts[k], pts[(k + 1) % len(f)]]), m))
    return np.concatenate(parts)


def symmetry_matrices(X):
    """Every orthogonal matrix that maps the point set to itself, generated from its reflections."""
    gens = [M for _, M in reflections_of(X)]
    key = lambda M: tuple(np.round(M, 6).ravel().tolist())
    seen = {key(np.eye(X.shape[1])): np.eye(X.shape[1])}
    frontier = [np.eye(X.shape[1])]
    while frontier:
        nxt = []
        for W in frontier:
            for g in gens:
                M = g @ W
                k = key(M + 0.0)
                if k not in seen:
                    seen[k] = M
                    nxt.append(M)
        frontier = nxt
    return np.array(list(seen.values()))


def solid_capacity(X, m, chunk=24):
    """Capacity (unit ball = 1) of the convex hull of X from the single-layer equation with constant density on the
    panels of solid_panels(X, m), collocated at the centroids; panels in one orbit of the symmetry group share
    their density. Also the density on the panel nearest a face centre over the mean density."""
    X = np.asarray(X, dtype=float)
    X = X - X.mean(axis=0)
    T = solid_panels(X, m)
    cen = T.mean(axis=1)
    area = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1)
    G = symmetry_matrices(X)
    tree = cKDTree(cen)
    orbit = np.arange(len(T))
    for g in G:
        dist, idx = tree.query(cen @ g.T)
        assert float(dist.max()) < 1e-7, "the panels are not symmetric"
        orbit = np.minimum(orbit, idx)
    for _ in range(4):                                                 # make the labels the least member of each orbit
        orbit = orbit[orbit]
    reps, inv = np.unique(orbit, return_inverse=True)
    order = np.argsort(inv, kind="stable")
    starts = np.searchsorted(inv[order], np.arange(len(reps)))
    A = np.zeros((len(reps), len(reps)))
    Ts = T[order]
    for a in range(0, len(reps), chunk):
        pot = triangle_potential(cen[reps[a:a + chunk]], Ts)
        A[a:a + chunk] = np.add.reduceat(pot, starts, axis=1)
    sigma = np.linalg.solve(A / (4 * math.pi), np.ones(len(reps)))
    orbit_area = np.add.reduceat(area[order], starts)
    charge = float(sigma @ orbit_area)
    faces = solid_faces(X)
    fc = X[faces[0]].mean(axis=0)
    nearest = int(np.argmin(np.linalg.norm(cen - fc[None, :], axis=1)))
    return {"panels": len(T), "orbits": len(reps), "group_order": len(G), "capacity": charge / (4 * math.pi),
            "face_centre_density_over_mean": float(sigma[inv[nearest]] / (charge / area.sum())),
            "largest_density_over_mean": float(sigma.max() / (charge / area.sum()))}


def solid_measures(X):
    """Volume, surface area, integral of the mean curvature, inradius and circumradius of the convex hull of X."""
    X = np.asarray(X, dtype=float)
    X = X - X.mean(axis=0)
    hull = ConvexHull(X)
    faces = solid_faces(X)
    normals = []
    for f in faces:
        n = np.cross(X[f[1]] - X[f[0]], X[f[2]] - X[f[0]])
        normals.append(n / np.linalg.norm(n))
    edge_faces = {}
    for k, f in enumerate(faces):
        for i in range(len(f)):
            edge_faces.setdefault(frozenset((f[i], f[(i + 1) % len(f)])), []).append(k)
    M = 0.0
    for e, (f1, f2) in edge_faces.items():
        a, b = tuple(e)
        M += 0.5 * np.linalg.norm(X[a] - X[b]) * math.acos(max(-1.0, min(1.0, float(normals[f1] @ normals[f2]))))
    inradius = min(abs(float(normals[k] @ X[f[0]])) for k, f in enumerate(faces))
    return {"volume": float(hull.volume), "area": float(hull.area), "mean_curvature": float(M), "inradius": inradius,
            "circumradius": float(np.linalg.norm(X, axis=1).max()), "edges": len(edge_faces), "faces": len(faces)}


# ---------------------------------------------------------------- equations on a half-line
def kernel_primitive(name):
    """The integral from minus infinity to z of an even kernel of total mass 1."""
    if name == "exponential":
        return lambda z: np.where(z < 0, 0.5 * np.exp(np.minimum(z, 0.0)), 1 - 0.5 * np.exp(-np.maximum(z, 0.0)))
    if name == "exponential integral":
        return lambda z: np.where(z < 0, 0.5 * expn(2, np.abs(z)), 1 - 0.5 * expn(2, np.abs(z)))
    if name == "gaussian":
        return lambda z: 0.5 * (1 + erf(z / math.sqrt(2)))
    raise ValueError(name)


def half_line(name, w, first=1e-3, growth=1.01, reach=80.0):
    """u - w * integral over y > 0 of k(x - y) u(y) dy = 1 with constant values on cells that grow geometrically
    from the wall; beyond `reach` the solution is taken as its limit 1/(1 - w). Returns a function evaluating the
    solution anywhere by putting the cell values back into the equation."""
    K = kernel_primitive(name)
    edges = [0.0]
    h = first
    while edges[-1] < reach:
        edges.append(edges[-1] + h)
        h *= growth
    edges = np.array(edges)
    mid = (edges[:-1] + edges[1:]) / 2
    far = 1 / (1 - w)

    def row(x):
        x = np.atleast_1d(np.asarray(x, dtype=float))[:, None]
        return K(x - edges[None, :-1]) - K(x - edges[None, 1:]), K(x[:, 0] - edges[-1])   # the second: the mass beyond the last edge

    R, tail = row(mid)
    u = np.linalg.solve(np.eye(len(mid)) - w * R, 1 + w * far * tail)

    def value(x):
        r, t = row(x)
        return 1 + w * (r @ u) + w * far * t

    return value, len(mid)


# ---------------------------------------------------------------- Chandrasekhar's H-function
def graded_rule(levels=45, per=8):
    """Gauss-Legendre points on [0, 1] in panels halving towards 0."""
    xs, ws = [], []
    bounds = [0.0] + [2.0 ** (-k) for k in range(levels, -1, -1)]
    for a, b in zip(bounds[:-1], bounds[1:]):
        x, w = gauss(per, a, b)
        xs.append(x)
        ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


def h_function(w, steps=80):
    """H at the points of the graded rule, from 1/H(m) = sqrt(1 - w) + (w/2) integral of n H(n)/(m + n) dn, by
    Newton's method. Returns the points, weights, values and the size of the last step."""
    m, q = graded_rule()
    kap = math.sqrt(max(0.0, 1 - w))
    B = (w / 2) * q[None, :] * m[None, :] / (m[:, None] + m[None, :])
    H = 1 + math.sqrt(3) * m if w == 1 else np.ones_like(m)
    last = None
    for _ in range(steps):
        inner = kap + B @ H
        F = H * inner - 1
        J = np.diag(inner) + H[:, None] * B
        step = np.linalg.lstsq(J, F, rcond=None)[0] if w == 1 else np.linalg.solve(J, F)
        H = H - step
        last = float(np.abs(step).max())
        if last < 1e-15:
            break
    return m, q, H, last


def h_value(w, m, q, H, z):
    """H at any z from the same equation."""
    return 1 / (math.sqrt(max(0.0, 1 - w)) + (w / 2) * float((q * m * H / (z + m)).sum()))


def h_by_factorisation(w, mu):
    """exp(-(mu/pi) * integral over x > 0 of log(1 - w arctan(x)/x) / (1 + mu^2 x^2) dx)."""
    def one_minus(x):
        if x < 1e-2:                                                   # the series, so that w = 1 leaves x^2/3 and not 1 - 1
            return (1 - w) + w * (x * x / 3 - x ** 4 / 5 + x ** 6 / 7 - x ** 8 / 9)
        return 1 - w * math.atan(x) / x

    f = lambda x: math.log(one_minus(x)) / (1 + mu * mu * x * x)
    total = 0.0
    cuts = [0.0, 1e-3, 1e-1, 1.0, 10.0, 1e2, 1e3]
    for a, b in zip(cuts[:-1], cuts[1:]):
        total += quad(f, a, b, epsabs=1e-14, epsrel=1e-13, limit=400)[0]
    total += quad(f, cuts[-1], math.inf, epsabs=1e-14, epsrel=1e-13, limit=400)[0]
    return math.exp(-mu / math.pi * total)
