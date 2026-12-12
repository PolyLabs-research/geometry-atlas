"""Tools for stop 37 (fluid mechanics): starting flow in a pipe by finite elements in time, added mass of a polygon by
boundary elements, point vortices on a sphere, water waves and a ship's wake, boundary layers by shooting, the vortex
street."""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.sparse.linalg import splu


# ---------------------------------------------------------------- pipes
def starting_flow(K, M, held, lam, steps_per_unit=100):
    """w_t = Laplacian w + 1 from rest, w = 0 on the held points (Crank-Nicolson, time step 1/(steps_per_unit lam)).
    Returns the steady flow rate over the mesh and the flow rates at t = 6/lam and 10/lam."""
    free = np.where(~held)[0]
    Kf, Mf = K[free][:, free].tocsc(), M[free][:, free].tocsc()
    load = (M @ np.ones(K.shape[0]))[free]
    steady = splu(Kf).solve(load)
    dt = 1.0 / (steps_per_unit * lam)
    lu = splu((Mf + dt / 2 * Kf).tocsc())
    rhs_matrix = Mf - dt / 2 * Kf
    w = np.zeros(len(free))
    out = {}
    for step in range(1, 10 * steps_per_unit + 1):
        w = lu.solve(rhs_matrix @ w + dt * load)
        if step in (6 * steps_per_unit, 10 * steps_per_unit):
            out[step // steps_per_unit] = float(load @ w)
    return float(load @ steady), out[6], out[10]


# ---------------------------------------------------------------- added mass by boundary elements
def polygon_panels(V, m, power=3.0):
    """Straight panels on the sides of a polygon (corners V counter-clockwise), finer towards the corners: each half
    side is cut at (j/m)^power of its length from the corner. Returns the panels' ends (N, 2, 2)."""
    out = []
    t = (np.arange(m + 1) / m) ** power / 2                             # from a corner to the middle of the side
    cuts = np.concatenate([t, 1 - t[::-1][1:]])
    for i in range(len(V)):
        a, b = V[i], V[(i + 1) % len(V)]
        P = a[None, :] + cuts[:, None] * (b - a)[None, :]
        out.append(np.stack([P[:-1], P[1:]], axis=1))
    return np.concatenate(out)


def added_mass(V, m):
    """The added-mass matrix (density 1) of the polygon moving in ideal fluid at rest far away, from the boundary
    equation phi/2 - integral of phi dG/dn = -integral of G dphi/dn with G = -log r/(2 pi), the normal pointing into
    the fluid, dphi/dn = e.n; constant values on the panels, taken at their middles."""
    P = polygon_panels(V, m)
    a, b = P[:, 0], P[:, 1]
    mid = (a + b) / 2
    e = b - a
    L = np.linalg.norm(e, axis=1)
    t = e / L[:, None]
    nrm = np.stack([t[:, 1], -t[:, 0]], axis=1)                         # outward for a counter-clockwise polygon
    da, db = a[None, :, :] - mid[:, None, :], b[None, :, :] - mid[:, None, :]
    ang = np.arctan2(da[..., 0] * db[..., 1] - da[..., 1] * db[..., 0], (da * db).sum(-1))
    np.fill_diagonal(ang, 0.0)
    H = -ang / (2 * math.pi)
    s1, s2 = (da * t[None, :, :]).sum(-1), (db * t[None, :, :]).sum(-1)
    d = (da * nrm[None, :, :]).sum(-1)

    def prim(s):
        r2 = s * s + d * d
        with np.errstate(divide="ignore", invalid="ignore"):
            out = 0.5 * s * np.log(np.where(r2 > 0, r2, 1.0)) - s + np.where(np.abs(d) > 1e-14, d * np.arctan(s / np.where(np.abs(d) > 1e-14, d, 1.0)), 0.0)
        return out

    G = -(prim(s2) - prim(s1)) / (2 * math.pi)
    A = 0.5 * np.eye(len(P)) - H
    Mm = np.zeros((2, 2))
    for k in range(2):
        q = nrm[:, k]
        phi = np.linalg.solve(A, -G @ q)
        for l in range(2):
            Mm[k, l] = -float((phi * nrm[:, l] * L).sum())
    return Mm, float(np.abs(H.sum(axis=1) + 0.5).max()), len(P)


# ---------------------------------------------------------------- vortices on a sphere
def vortex_velocity(X):
    """dx_i/dt = (1/4 pi) sum over j of x_j cross x_i/(1 - x_i.x_j), unit strengths."""
    C = X @ X.T
    np.fill_diagonal(C, -1.0)
    W = 1.0 / (1.0 - C)
    np.fill_diagonal(W, 0.0)
    return np.cross(W @ X, X) / (4 * math.pi)


def vortex_rates(X):
    """Eigenvalues of the motion of small displacements on the sphere about a configuration at rest."""
    N = len(X)
    B = []
    for x in X:
        u = np.cross(x, [1.0, 0, 0]) if abs(x[0]) < 0.9 else np.cross(x, [0, 1.0, 0])
        u /= np.linalg.norm(u)
        B.append(np.stack([u, np.cross(x, u)], axis=1))                 # 3 by 2
    cross = lambda a: np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    J = np.zeros((2 * N, 2 * N))
    for i in range(N):
        Dii = np.zeros((3, 3))
        for j in range(N):
            if i == j:
                continue
            c = 1.0 - X[i] @ X[j]
            w = np.cross(X[j], X[i])
            Dii += cross(X[j]) / c + np.outer(w, X[j]) / c ** 2
            Dij = -cross(X[i]) / c + np.outer(w, X[i]) / c ** 2
            J[2 * i:2 * i + 2, 2 * j:2 * j + 2] = B[i].T @ Dij @ B[j] / (4 * math.pi)
        J[2 * i:2 * i + 2, 2 * i:2 * i + 2] = B[i].T @ Dii @ B[i] / (4 * math.pi)
    return np.linalg.eigvals(J)


def follow_vortices(X, t_end, dt=0.01):
    """Runge-Kutta steps of order 4, the points put back on the sphere after each; the largest distance of a vortex
    from where it started, over the run."""
    X0, far = X.copy(), 0.0
    for _ in range(int(round(t_end / dt))):
        k1 = vortex_velocity(X)
        k2 = vortex_velocity(X + dt / 2 * k1)
        k3 = vortex_velocity(X + dt / 2 * k2)
        k4 = vortex_velocity(X + dt * k3)
        X = X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        far = max(far, float(np.linalg.norm(X - X0, axis=1).max()))
    return far


def log_energy_directions(X):
    """Number of directions on the sphere in which -sum of log distances falls (second-order), and of zero ones."""
    N = len(X)
    D = X[:, None, :] - X[None, :, :]
    R2 = (D ** 2).sum(-1)
    np.fill_diagonal(R2, np.inf)
    grad = -(D / R2[..., None]).sum(axis=1)
    Bm = 2 * D[..., :, None] * D[..., None, :] / R2[..., None, None] ** 2 - np.eye(3)[None, None] / R2[..., None, None]
    H = np.zeros((3 * N, 3 * N))
    for i in range(N):
        for j in range(N):
            if i != j:
                H[3 * i:3 * i + 3, 3 * j:3 * j + 3] = -Bm[i, j]
                H[3 * i:3 * i + 3, 3 * i:3 * i + 3] += Bm[i, j]
    Pr = np.zeros((3 * N, 3 * N))
    for i in range(N):
        Pr[3 * i:3 * i + 3, 3 * i:3 * i + 3] = np.eye(3) - np.outer(X[i], X[i])
    Hs = Pr @ H @ Pr
    for i in range(N):
        Hs[3 * i:3 * i + 3, 3 * i:3 * i + 3] -= float(grad[i] @ X[i]) * (np.eye(3) - np.outer(X[i], X[i]))
    ev = np.linalg.eigvalsh((Hs + Hs.T) / 2)
    return int((ev < -1e-8).sum()), int((np.abs(ev) < 1e-8).sum()) - N


# ---------------------------------------------------------------- water waves
def wake_angle(froude):
    """Largest angle (degrees) from a ship's track reached by the energy of its steady waves, on water of depth 1 with
    g = 1 (froude = speed; None for deep water, speed 1). A wave whose crests make the angle theta has phase speed
    U cos theta; its energy moves at the group speed."""
    deep = froude is None
    U = 1.0 if deep else froude
    c = (lambda k: math.sqrt(1 / k)) if deep else (lambda k: math.sqrt(math.tanh(k) / k))
    cg = (lambda k: 0.5 * math.sqrt(1 / k)) if deep else (lambda k: 0.5 * c(k) * (1 + 2 * k / math.sinh(2 * k)) if k < 300 else 0.5 * c(k))

    def angle(theta):
        target = U * math.cos(theta)
        k = brentq(lambda kk: c(kk) - target, 1e-12, 1e9, xtol=1e-15, rtol=1e-14)
        g = cg(k)
        return math.atan2(g * math.sin(theta), U - g * math.cos(theta))

    lo = 1e-6 if (deep or U <= 1) else math.acos(1 / U) + 1e-9
    grid = np.linspace(lo, math.pi / 2 - 1e-3, 4001)
    vals = [angle(t) for t in grid]
    j = int(np.argmax(vals))
    if 0 < j < len(grid) - 1:
        res = minimize_scalar(lambda t: -angle(t), bounds=(grid[j - 1], grid[j + 1]), method="bounded", options={"xatol": 1e-13})
        return math.degrees(-res.fun), math.degrees(res.x)
    return math.degrees(vals[j]), math.degrees(grid[j])


# ---------------------------------------------------------------- boundary layers
def falkner_skan(beta, wall_shear, eta_max=12.0, half=False):
    """f''' + c f f'' + beta (1 - f'^2) = 0 (c = 1/2 for Blasius's form, else 1) from f = f' = 0, f'' = wall_shear;
    a fourth unknown carries the integral of f'(1 - f')."""
    c = 0.5 if half else 1.0
    rhs = lambda eta, y: [y[1], y[2], -c * y[0] * y[2] - beta * (1 - y[1] ** 2), y[1] * (1 - y[1])]
    blow = lambda eta, y: 5.0 - abs(y[1])
    blow.terminal = True
    return solve_ivp(rhs, (0, eta_max), [0, 0, wall_shear, 0], method="DOP853", rtol=1e-12, atol=1e-14, events=blow, dense_output=True)


def shoot_wall_shear(beta, lo, hi, eta_max=12.0, half=False):
    def miss(s):
        sol = falkner_skan(beta, s, eta_max, half)
        return (sol.y[1, -1] - 1) if sol.t[-1] >= eta_max - 1e-9 else (5.0 if sol.y[1, -1] > 0 else -5.0)
    return brentq(miss, lo, hi, xtol=1e-14)


# ---------------------------------------------------------------- the vortex street
def street(h, pairs=8):
    """Two rows of point vortices (+1 above, -1 below, spacing 1, shifted by 1/2, h apart), `pairs` of each in a
    period. Returns (velocities u + i v of the vortices, the largest real part among the rates of small disturbances)."""
    L = float(pairs)
    z = np.concatenate([np.arange(pairs) + 0.5j * h, np.arange(pairs) + 0.5 - 0.5j * h])
    gam = np.concatenate([np.ones(pairs), -np.ones(pairs)])
    dz = z[:, None] - z[None, :]
    np.fill_diagonal(dz, 1.0)
    cot = 1 / np.tan(math.pi * dz / L)
    csc2 = 1 / np.sin(math.pi * dz / L) ** 2
    np.fill_diagonal(cot, 0.0)
    np.fill_diagonal(csc2, 0.0)
    coef = gam[None, :] / (2j * L)
    vel = np.conj((coef * cot).sum(axis=1))
    fp = -(math.pi / L) * csc2                                         # derivative of cot(pi z/L)
    A = -(coef * fp)
    A[np.diag_indices(len(z))] = (coef * fp).sum(axis=1)
    J = np.block([[A.real, -A.imag], [-A.imag, -A.real]])
    return vel, float(np.linalg.eigvals(J).real.max())


def over_or_under(beta, wall_shear, eta_max=20.0):
    """+1 if f' passes 1 before f'' falls to 0 (too much wall shear or too little adverse pressure), -1 if f'' falls
    to 0 first with f' below 1, 0 if neither happens before eta_max. For the form with c = 1."""
    rhs = lambda eta, y: [y[1], y[2], -y[0] * y[2] - beta * (1 - y[1] ** 2)]
    over = lambda eta, y: y[1] - 1.0
    under = lambda eta, y: y[2] if eta > 1e-6 else 1.0
    over.terminal = under.terminal = True
    under.direction = -1
    sol = solve_ivp(rhs, (0, eta_max), [0, 0, wall_shear], method="DOP853", rtol=1e-12, atol=1e-14, events=[over, under])
    return 1 if len(sol.t_events[0]) else (-1 if len(sol.t_events[1]) else 0)


def bisect_separatrix(f, lo, hi, steps=60):
    """The value between lo and hi at which f changes from -1 to +1 (f(lo) = -1, f(hi) = +1)."""
    assert f(lo) == -1 and f(hi) == 1, (f(lo), f(hi))
    for _ in range(steps):
        mid = (lo + hi) / 2
        if f(mid) == 1:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2
