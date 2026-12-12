"""Tools for stop 39 (astronomy and astrophysics): Kepler's equation, the Lane-Emden equation, the Roche potential and
its lobes, black-body maxima, the equation of time."""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jv


# ---------------------------------------------------------------- Kepler's equation
def kepler_newton(M, e, steps=60):
    """E with E - e sin E = M, by Newton's method from Danby's start M + 0.85 e sign(sin M); also the number of steps
    the slowest point needed."""
    M = np.asarray(M, dtype=float)
    E = M + 0.85 * e * np.sign(np.sin(M))
    used = 0
    for k in range(steps):
        dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E = E - dE
        used = k + 1
        if np.abs(dE).max() < 1e-13:                                   # the next step changes E by less than rounding
            break
    return E, used


def kepler_bessel(M, e, terms):
    """E = M + sum over n = 1 .. terms of (2/n) J_n(n e) sin(n M)."""
    n = np.arange(1, terms + 1)
    return M + (2 / n * jv(n, n * e))[None, :] @ np.sin(np.outer(n, np.atleast_1d(M)))


def kapteyn_q(e):
    s = math.sqrt(1 - e * e)
    return e * math.exp(s) / (1 + s)


def singular_branch(Ms, E0):
    """Follow in M the complex solution of E - tan E = M (where 1 - e cos E = 0 with e = 1/cos E) from the start E0 at
    Ms[0]; returns |e| = |1/cos E| along the way."""
    E, out = complex(E0), []
    for M in Ms:
        for _ in range(100):
            t = np.tan(E)
            step = (E - t - M) / (-t * t)
            E = E - step
            if abs(step) < 1e-15:
                break
        out.append(abs(1 / np.cos(E)))
    return np.array(out)


# ---------------------------------------------------------------- stars as polytropes
def lane_emden(n, xi_end=None, rtol=1e-13):
    """theta'' + (2/xi) theta' + theta^n = 0 from a series start at xi = 1e-4. Integrates to the first zero (or to xi_end
    if given) and carries the integral of (-xi^2 theta') xi theta^n. Returns (xi, theta, theta', integral) at the end."""
    x0 = 1e-4
    th0 = 1 - x0 ** 2 / 6 + n * x0 ** 4 / 120
    dth0 = -x0 / 3 + n * x0 ** 3 / 30
    pw = lambda th: max(th, 0.0) ** n if n != 0 else 1.0

    def rhs(x, y):
        th, dth, _ = y
        return [dth, -pw(th) - 2 * dth / x, (-x * x * dth) * x * pw(th)]

    zero = lambda x, y: y[0]
    zero.terminal, zero.direction = True, -1
    sol = solve_ivp(rhs, (x0, xi_end if xi_end else 1e3), [th0, dth0, 0.0], method="DOP853", rtol=rtol, atol=1e-15,
                    events=None if xi_end else zero)
    if xi_end is None:
        x, y = sol.t_events[0][0], sol.y_events[0][0]
    else:
        x, y = sol.t[-1], sol.y[:, -1]
    return float(x), float(y[0]), float(y[1]), float(y[2])


# ---------------------------------------------------------------- the Roche potential
def roche(mu):
    """Potential in the turning frame (G = 1, total mass 1, separation 1, angular speed 1): body 1 of mass 1 - mu at
    (-mu, 0, 0), body 2 of mass mu at (1 - mu, 0, 0)."""
    def phi(P):
        P = np.atleast_2d(P)
        r1 = np.linalg.norm(P - np.array([-mu, 0, 0]), axis=1)
        r2 = np.linalg.norm(P - np.array([1 - mu, 0, 0]), axis=1)
        return -(1 - mu) / r1 - mu / r2 - 0.5 * (P[:, 0] ** 2 + P[:, 1] ** 2)
    return phi


def axis_force(x, mu):
    return -(1 - mu) * (x + mu) / abs(x + mu) ** 3 - mu * (x - 1 + mu) / abs(x - 1 + mu) ** 3 + x


def collinear_points(mu):
    """x of L1 (between), L2 (beyond body 2), L3 (beyond body 1)."""
    f = lambda x: axis_force(x, mu)
    tiny = 1e-12
    L1 = brentq(f, -mu + tiny, 1 - mu - tiny, xtol=1e-16, rtol=1e-15, maxiter=500)
    L2 = brentq(f, 1 - mu + tiny, 2.0, xtol=1e-16, rtol=1e-15, maxiter=500)
    L3 = brentq(f, -2.0, -mu - tiny, xtol=1e-16, rtol=1e-15, maxiter=500)
    return L1, L2, L3


def lobe_radius(mu, n_theta=400, n_phi=96):
    """Radius of the sphere with the volume of body 2's Roche lobe (bounded by the equipotential through L1), by rays from
    body 2: Gauss-Legendre in the cosine of the angle from the line towards L1 (points crowded near the cusp by a
    change of variable), uniform in the turn about that line."""
    phi = roche(mu)
    L1 = collinear_points(mu)[0]
    level = float(phi(np.array([L1, 0, 0]))[0])
    c2 = np.array([1 - mu, 0, 0])
    d1 = 1 - mu - L1                                                    # distance from body 2 to L1
    g, w = np.polynomial.legendre.leggauss(n_theta)
    s = (g + 1) / 2                                                     # s in (0, 1); theta = pi s^2 crowds points at the cusp
    theta, wt = math.pi * s ** 2, w / 2 * 2 * math.pi * s
    ps = 2 * math.pi * (np.arange(n_phi) + 0.5) / n_phi
    vol = 0.0
    for th, wth in zip(theta, wt):
        for p in ps:
            u = np.array([-math.cos(th), math.sin(th) * math.cos(p), math.sin(th) * math.sin(p)])     # -x points at L1
            f = lambda r: float(phi(c2 + r * u)[0]) - level
            r_hi, r_lo = d1 * 0.999, 1e-6
            while f(r_hi) < 0:
                r_lo, r_hi = r_hi, r_hi * 1.05
            r = brentq(f, r_lo, r_hi, xtol=1e-14)
            vol += wth * math.sin(th) * (2 * math.pi / n_phi) * r ** 3 / 3
    return (3 * vol / (4 * math.pi)) ** (1 / 3)


# ---------------------------------------------------------------- light and time
def planck_peak(power):
    """x at which x^power/(e^x - 1) is largest: the root of power (1 - e^-x) = x."""
    return brentq(lambda x: power * (1 - math.exp(-x)) - x, 1.0, power + 1.0, xtol=1e-15)


def equation_of_time(days, e=0.0167086, tilt_deg=23.4393, perihelion_longitude_deg=282.9373, perihelion_day=2.5, year=365.2422):
    """Apparent less mean solar time, in minutes, on the given days (0 = 1 January, 0 h)."""
    M = 2 * math.pi * (np.asarray(days, dtype=float) - perihelion_day) / year
    E, _ = kepler_newton(np.mod(M, 2 * math.pi), e)
    nu = 2 * np.arctan2(math.sqrt(1 + e) * np.sin(E / 2), math.sqrt(1 - e) * np.cos(E / 2))
    w, eps = math.radians(perihelion_longitude_deg), math.radians(tilt_deg)
    lam, L = nu + w, M + w
    alpha = np.arctan2(math.cos(eps) * np.sin(lam), np.cos(lam))
    diff = np.mod(L - alpha + math.pi, 2 * math.pi) - math.pi
    return diff * 1440 / (2 * math.pi)
