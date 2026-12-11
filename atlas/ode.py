"""Tools for stop 26: Sturm-Liouville problems by Chebyshev collocation, monodromy of the hypergeometric equation and
the group it generates up to scalars, Mathieu's trace, Picard's iteration on polynomials, blow-up abscissas,
van der Pol's cycle, Frenet's equations.
"""
from __future__ import annotations

import cmath
import math
from fractions import Fraction

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from atlas.quantum import chebyshev


# ---------------------------------------------------------------- Sturm-Liouville
def dirichlet_levels(q, N=96, count=20):
    """Lowest eigenvalues and eigenvectors of -u'' + q u on [0, 1] with u = 0 at both ends (Chebyshev collocation)."""
    x, D = chebyshev(N)
    t = (x + 1) / 2
    D2 = 4 * (D @ D)
    lam, vec = np.linalg.eig(-D2[1:N, 1:N] + np.diag(q(t[1:N])))
    order = np.argsort(lam.real)[:count]
    return t[1:N], lam[order].real, vec[:, order].real, float(np.abs(lam[order].imag).max())


def sign_changes(values):
    v = values[np.abs(values) > 1e-9 * np.abs(values).max()]
    s = np.sign(v)
    return int((s[1:] != s[:-1]).sum())


def gegenbauer_operator(d, N=16):
    """Eigenvalues of -(1 - x^2) u'' + d x u' on polynomials of degree at most N."""
    x, D = chebyshev(N)
    lam = np.linalg.eigvals(-np.diag(1 - x * x) @ D @ D + d * np.diag(x) @ D)
    return np.sort(lam.real), float(np.abs(lam.imag).max())


# ---------------------------------------------------------------- monodromy of the hypergeometric equation
def hypergeometric_monodromy(a, b, c, centre, z0=0.5, rtol=1e-12):
    """The matrix M with: the solutions with (w, w') = (1, 0) and (0, 1) at z0, continued once anticlockwise round the
    circle through z0 centred at `centre`, come back as the columns of M."""
    start = z0 - centre

    def rhs(t, y):
        e = start * cmath.exp(1j * t)
        z = centre + e
        w, dw = y[:2], y[2:]
        ddw = (a * b * w - (c - (a + b + 1) * z) * dw) / (z * (1 - z))
        return 1j * e * np.concatenate([dw, ddw])

    y0 = np.array([1, 0, 0, 1], dtype=complex)                        # w of the two solutions, then w'
    sol = solve_ivp(rhs, [0, 2 * math.pi], y0, method="DOP853", rtol=rtol, atol=1e-14)
    return sol.y[:, -1].reshape(2, 2)


def projective_key(M):
    K = np.kron(M, np.linalg.inv(M).T)                                # the action X -> M X M^-1: blind to scalar factors
    return np.concatenate([K.real.ravel(), K.imag.ravel()])


def projective_group_order(gens, limit=2000, tol=1e-6):
    """The number of products of the generators, counted up to scalar factors; None if more than limit."""
    keys = np.zeros((limit + 2, 32))
    keys[0] = projective_key(np.eye(2, dtype=complex))
    count = 1
    frontier = [np.eye(2, dtype=complex)]
    while frontier:
        nxt = []
        for W in frontier:
            for g in gens:
                M = g @ W
                M = M / cmath.sqrt(np.linalg.det(M))
                k = projective_key(M)
                if float(np.abs(keys[:count] - k[None, :]).max(axis=1).min()) > tol:
                    keys[count] = k
                    count += 1
                    nxt.append(M)
                    if count > limit:
                        return None
        frontier = nxt
    return count


def eigenvalue_distance(M, expected):
    """Distance between the eigenvalues of a 2 x 2 matrix and two expected numbers, as sets."""
    ev = np.linalg.eigvals(M)
    e = np.array(expected)
    return float(min(max(abs(ev[0] - e[0]), abs(ev[1] - e[1])), max(abs(ev[0] - e[1]), abs(ev[1] - e[0]))))


# ---------------------------------------------------------------- Mathieu
def mathieu_trace(a, q, rtol=1e-12):
    """Trace of the solution matrix of u'' + (a - 2 q cos 2t) u = 0 over one period pi."""
    def rhs(t, y):
        k = a - 2 * q * math.cos(2 * t)
        return [y[1], -k * y[0], y[3], -k * y[2]]
    sol = solve_ivp(rhs, [0, math.pi], [1.0, 0.0, 0.0, 1.0], method="DOP853", rtol=rtol, atol=1e-14)
    return float(sol.y[0, -1] + sol.y[3, -1])


def band_edge(q, target, lo, hi):
    return float(brentq(lambda a: mathieu_trace(a, q) - target, lo, hi, xtol=1e-12))


# ---------------------------------------------------------------- Picard's iteration on polynomials with rational coefficients
def pmul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else Fraction(0)) + (q[i] if i < len(q) else Fraction(0)) for i in range(n)]


def picard(f, y0, steps):
    """Iterates y_(n+1)(x) = y0 + integral from 0 to x of f(y_n); f maps a polynomial to a polynomial."""
    y = [Fraction(y0)]
    out = []
    for _ in range(steps):
        g = f(y)
        y = [Fraction(y0)] + [c / (k + 1) for k, c in enumerate(g)]
        while len(y) > 1 and y[-1] == 0:
            y.pop()
        out.append(list(y))
    return out


# ---------------------------------------------------------------- blow-up
def blow_up(f, g, y0, x1):
    """Where the solution of y' = f(x, y), y(0) = y0 becomes infinite: integrate in x up to x1, then take v = 1/y as
    the independent variable down to 0, dx/dv = 1/g(x, v) with g(x, v) = -v^2 f(x, 1/v) written without the division."""
    y1 = y0
    if x1 > 0:
        y1 = float(solve_ivp(lambda x, y: [f(x, y[0])], [0, x1], [y0], method="DOP853", rtol=1e-13, atol=1e-15).y[0, -1])
    sol = solve_ivp(lambda v, x: [1 / g(x[0], v)], [1 / y1, 0.0], [x1], method="DOP853", rtol=1e-13, atol=1e-15)
    return float(sol.y[0, -1])


def first_zero(k, x1=1.5):
    """First zero of the solution of u'' + x^k u = 0, u(0) = 1, u'(0) = 0: integrate in x to x1, then with u as the
    independent variable down to 0."""
    s = solve_ivp(lambda x, y: [y[1], -x ** k * y[0]], [0, x1], [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
    u1, p1 = s.y[:, -1]
    assert u1 > 0 and p1 < 0
    s2 = solve_ivp(lambda u, y: [1 / y[1], -y[0] ** k * u / y[1]], [float(u1), 0.0], [x1, float(p1)], method="DOP853", rtol=1e-13, atol=1e-15)
    return float(s2.y[0, -1])


# ---------------------------------------------------------------- van der Pol
def van_der_pol(m, t_end, method, rtol, atol):
    """From (2, 0): the last two periods (between upward crossings of x = 0), the last maximum of x, the number of steps."""
    f = lambda t, y: [y[1], m * (1 - y[0] ** 2) * y[1] - y[0]]
    up = lambda t, y: y[0]
    up.direction = 1
    top = lambda t, y: y[1]
    top.direction = -1
    extra = {"jac": lambda t, y: [[0.0, 1.0], [-2 * m * y[0] * y[1] - 1, m * (1 - y[0] ** 2)]]} if method == "Radau" else {}
    sol = solve_ivp(f, [0, t_end], [2.0, 0.0], method=method, rtol=rtol, atol=atol, events=[up, top], **extra)
    tz = sol.t_events[0]
    return {"period": float(tz[-1] - tz[-2]) if len(tz) > 1 else None, "previous_period": float(tz[-2] - tz[-3]) if len(tz) > 2 else None,
            "amplitude": float(abs(sol.y_events[1][-1][0])),
            "steps": len(sol.t) - 1, "crossings": len(tz)}


# ---------------------------------------------------------------- curves from curvature and torsion
def frenet(kappa, tau, s0, s1, points):
    """Position and frame (T, N, B) at `points` values of arc length, starting at the origin with the standard frame."""
    def rhs(s, y):
        T, N, B = y[3:6], y[6:9], y[9:12]
        k, t = kappa(s), tau(s)
        return np.concatenate([T, k * N, -k * T + t * B, -t * N])
    y0 = np.array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1], dtype=float)
    sol = solve_ivp(rhs, [s0, s1], y0, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=points)
    return sol.y.T


def circle_fit(u, v):
    """Least-squares circle through plane points: centre and radius."""
    A = np.column_stack([2 * u, 2 * v, np.ones_like(u)])
    cu, cv, k = np.linalg.lstsq(A, u * u + v * v, rcond=None)[0]
    return float(cu), float(cv), float(math.sqrt(k + cu * cu + cv * cv))
