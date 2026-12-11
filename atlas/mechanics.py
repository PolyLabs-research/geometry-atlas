"""Tools for stop 28: Kepler orbits and Poisson brackets, orbits under power laws, moments of inertia of polyhedra,
Euler's equations, frameworks of masses and springs, the restricted three-body problem, N bodies, simple
integrators, a slowly changing oscillator, Foucault's pendulum.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from atlas.integraleq import solid_faces
from atlas.relativity import Jet, jsqrt


# ---------------------------------------------------------------- Kepler
def kepler_orbit(e, samples=20000):
    """One period of the orbit with semi-axis 1 and eccentricity e, started at the nearest point: uniform samples in time."""
    y0 = [1 - e, 0.0, 0.0, 0.0, math.sqrt((1 + e) / (1 - e)), 0.0]

    def rhs(t, y):
        r3 = (y[0] ** 2 + y[1] ** 2 + y[2] ** 2) ** 1.5
        return [y[3], y[4], y[5], -y[0] / r3, -y[1] / r3, -y[2] / r3]

    sol = solve_ivp(rhs, [0, 2 * math.pi], y0, method="DOP853", rtol=1e-13, atol=1e-15, t_eval=np.linspace(0, 2 * math.pi, samples + 1))
    return sol.y.T


def kepler_invariants(Y):
    r, p = Y[:, :3], Y[:, 3:]
    rn = np.linalg.norm(r, axis=1)
    L = np.cross(r, p)
    A = np.cross(p, L) - r / rn[:, None]
    return 0.5 * (p ** 2).sum(axis=1) - 1 / rn, L, A, rn


def cross_jets(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def kepler_jets(point):
    """H, L and A as functions of (x, y, z, px, py, pz) with their gradients."""
    v = [Jet.variable(point[i], i, 6) for i in range(6)]
    r, p = v[:3], v[3:]
    rn = jsqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2])
    L = cross_jets(r, p)
    pL = cross_jets(p, L)
    A = [pL[i] - r[i] / rn for i in range(3)]
    H = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) * 0.5 - 1 / rn
    return H, L, A


def bracket(f, g):
    return float(f.g[:3] @ g.g[3:] - f.g[3:] @ g.g[:3])


def apsidal_angle(n, speed):
    """Force -r^n; started at r = 1 with the given tangential speed (1 is the circular speed): the angle swept until the
    radial velocity next vanishes."""
    l = speed

    def rhs(t, y):
        r = y[0]
        return [y[1], l * l / r ** 3 - r ** n, l / r ** 2]

    ev = lambda t, y: y[1]
    ev.terminal = True
    start = solve_ivp(rhs, [0, 1e-3], [1.0, 0.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)      # leave the starting apsis
    sol = solve_ivp(rhs, [1e-3, 200.0], start.y[:, -1], method="DOP853", rtol=1e-13, atol=1e-15, events=ev)
    r, rd, th = sol.y_events[0][0]
    return float(th - rd / (l * l / r ** 3 - r ** n) * l / r ** 2)     # one Newton step to the exact turning point


# ---------------------------------------------------------------- rigid bodies
def polyhedron_inertia(X):
    """Moments of inertia tensors (unit mass) of the convex hull of X: full, and of its surface alone."""
    X = np.asarray(X, dtype=float)
    X = X - X.mean(axis=0)
    Sv, Ss, vol, area = np.zeros((3, 3)), np.zeros((3, 3)), 0.0, 0.0
    for f in solid_faces(X):
        for k in range(1, len(f) - 1):
            a, b, c = X[f[0]], X[f[k]], X[f[k + 1]]
            V = float(np.dot(a, np.cross(b, c))) / 6
            s = a + b + c
            Sv += V / 20 * (np.outer(a, a) + np.outer(b, b) + np.outer(c, c) + np.outer(s, s))
            vol += V
            Ar = 0.5 * float(np.linalg.norm(np.cross(b - a, c - a)))
            Ss += Ar / 12 * (np.outer(a, a) + np.outer(b, b) + np.outer(c, c) + np.outer(s, s))
            area += Ar
    tensor = lambda S, m: (np.trace(S) * np.eye(3) - S) / m
    return tensor(Sv, vol), tensor(Ss, area), vol, area


def euler_body(I, w0, t_end, events=None, t_eval=None):
    I1, I2, I3 = I
    rhs = lambda t, w: [(I2 - I3) * w[1] * w[2] / I1, (I3 - I1) * w[2] * w[0] / I2, (I1 - I2) * w[0] * w[1] / I3]
    return solve_ivp(rhs, [0, t_end], w0, method="DOP853", rtol=1e-13, atol=1e-18, events=events, t_eval=t_eval)


# ---------------------------------------------------------------- frameworks
def stiffness(X, edges):
    """Stiffness matrix of unit springs along the edges, for displacements of the points in their own space."""
    n, d = X.shape
    K = np.zeros((n * d, n * d))
    for i, j in edges:
        u = X[j] - X[i]
        u = u / np.linalg.norm(u)
        B = np.outer(u, u)
        si, sj = slice(i * d, i * d + d), slice(j * d, j * d + d)
        K[si, si] += B
        K[sj, sj] += B
        K[si, sj] -= B
        K[sj, si] -= B
    return K


# ---------------------------------------------------------------- three bodies
def omega_jet(x, y, m):
    X, Y = Jet.variable(x, 0, 2), Jet.variable(y, 1, 2)
    r1 = jsqrt((X + m) * (X + m) + Y * Y)
    r2 = jsqrt((X - (1 - m)) * (X - (1 - m)) + Y * Y)
    return (X * X + Y * Y) * 0.5 + (1 - m) / r1 + m / r2


def axis_points(m):
    f = lambda x: omega_jet(x, 0.0, m).g[0]
    return [brentq(f, -m + 1e-3, 1 - m - 1e-3, xtol=1e-14), brentq(f, 1 - m + 1e-3, 2.0, xtol=1e-14), brentq(f, -2.0, -m - 1e-3, xtol=1e-14)]


def triangular_eigenvalues(m):
    h = omega_jet(0.5 - m, math.sqrt(3) / 2, m).h
    return np.linalg.eigvals(np.array([[0, 0, 1, 0], [0, 0, 0, 1], [h[0, 0], h[0, 1], 0, 2], [h[0, 1], h[1, 1], -2, 0]], dtype=float))


def n_body(X0, V0, t_end, t_eval=None):
    """Unit masses in the plane under gravity (G = 1)."""
    n = len(X0)

    def rhs(t, y):
        X = y[:2 * n].reshape(n, 2)
        D = X[None, :, :] - X[:, None, :]
        r3 = (D ** 2).sum(axis=2) ** 1.5 + np.eye(n)
        return np.concatenate([y[2 * n:], (D / r3[:, :, None]).sum(axis=1).ravel()])

    sol = solve_ivp(rhs, [0, t_end], np.concatenate([np.ravel(X0), np.ravel(V0)]), method="DOP853", rtol=1e-13, atol=1e-15, t_eval=t_eval)
    Y = sol.y.T
    return Y[:, :2 * n].reshape(-1, n, 2), Y[:, 2 * n:].reshape(-1, n, 2)


def n_body_energy(X, V):
    n = len(X)
    pot = -sum(1 / np.linalg.norm(X[i] - X[j]) for i in range(n) for j in range(i + 1, n))
    return 0.5 * float((V ** 2).sum()) + pot, float((X[:, 0] * V[:, 1] - X[:, 1] * V[:, 0]).sum())


# ---------------------------------------------------------------- integrators on Kepler's orbit (plain numbers, in the plane)
def kepler_energy(x, y, vx, vy):
    return 0.5 * (vx * vx + vy * vy) - 1 / math.sqrt(x * x + y * y)


def leapfrog(e, steps_per_period, periods):
    """Kick-drift-kick; returns per period the largest energy error, and the largest error of the angular momentum."""
    h = 2 * math.pi / steps_per_period
    x, y, vx, vy = 1 - e, 0.0, 0.0, math.sqrt((1 + e) / (1 - e))
    E0, L0 = kepler_energy(x, y, vx, vy), x * vy - y * vx
    worst, worstL = [], 0.0
    r3 = (x * x + y * y) ** 1.5
    ax, ay = -x / r3, -y / r3
    for _ in range(periods):
        w = 0.0
        for _ in range(steps_per_period):
            vx += 0.5 * h * ax
            vy += 0.5 * h * ay
            x += h * vx
            y += h * vy
            r3 = (x * x + y * y) ** 1.5
            ax, ay = -x / r3, -y / r3
            vx += 0.5 * h * ax
            vy += 0.5 * h * ay
            w = max(w, abs(kepler_energy(x, y, vx, vy) - E0))
        worst.append(w)
        worstL = max(worstL, abs(x * vy - y * vx - L0))
    return worst, worstL


def runge_kutta(e, steps_per_period, periods):
    """Classical fourth-order method; returns the energy error at the end of each period."""
    h = 2 * math.pi / steps_per_period
    s = [1 - e, 0.0, 0.0, math.sqrt((1 + e) / (1 - e))]
    E0 = kepler_energy(*s)

    def f(s):
        r3 = (s[0] * s[0] + s[1] * s[1]) ** 1.5
        return [s[2], s[3], -s[0] / r3, -s[1] / r3]

    out = []
    for _ in range(periods):
        for _ in range(steps_per_period):
            k1 = f(s)
            k2 = f([s[i] + 0.5 * h * k1[i] for i in range(4)])
            k3 = f([s[i] + 0.5 * h * k2[i] for i in range(4)])
            k4 = f([s[i] + h * k3[i] for i in range(4)])
            s = [s[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(4)]
        out.append(kepler_energy(*s) - E0)
    return out


# ---------------------------------------------------------------- slow changes
def changing_oscillator(T):
    """x'' = -w(t)^2 x with w = 1.5 + 0.5 tanh(t/T) from t = -10 T to 10 T, started at x = 1 at rest: (energy, frequency) at both ends."""
    w = lambda t: 1.5 + 0.5 * math.tanh(t / T)
    sol = solve_ivp(lambda t, y: [y[1], -w(t) ** 2 * y[0]], [-10 * T, 10 * T], [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
    energy = lambda t, y: 0.5 * y[1] ** 2 + 0.5 * w(t) ** 2 * y[0] ** 2
    return energy(-10 * T, sol.y[:, 0]), w(-10 * T), energy(10 * T, sol.y[:, -1]), w(10 * T)


def foucault_turn(latitude_degrees, swings_per_day=40.0):
    """The angle by which the plane of swing turns in one day (2 pi in these units), in the frame of the turning Earth."""
    wz = math.sin(math.radians(latitude_degrees))
    w0 = swings_per_day
    window = 2 * math.pi / math.sqrt(w0 * w0 + wz * wz)
    per = 400
    n_win = int(math.ceil(2 * math.pi / window)) + 1
    t = np.arange(n_win * per + 1) * (window / per)
    rhs = lambda t, y: [y[2], y[3], -w0 * w0 * y[0] + 2 * wz * y[3], -w0 * w0 * y[1] - 2 * wz * y[2]]
    sol = solve_ivp(rhs, [0, t[-1]], [1.0, 0.0, 0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14, t_eval=t)
    x, y = sol.y[0], sol.y[1]
    centres, angles = [], []
    for k in range(n_win):
        xs, ys = x[k * per:(k + 1) * per], y[k * per:(k + 1) * per]
        angles.append(0.5 * math.atan2(2 * float((xs * ys).sum()), float((xs * xs).sum() - (ys * ys).sum())))
        centres.append((k + 0.5) * window)
    a = np.unwrap(2 * np.array(angles)) / 2                           # the plane's direction is defined up to half a turn
    return float(np.interp(2 * math.pi + 0.5 * window, centres, a) - a[0])
