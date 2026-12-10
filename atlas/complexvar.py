"""Tools for stop 19: Schwarz-Christoffel maps onto regular polygons, zeros of polynomials, the Riemann zeta
function by Euler-Maclaurin summation, monodromy of algebraic functions.
"""
from __future__ import annotations

import cmath
import math
from fractions import Fraction

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, linear_sum_assignment, linprog
from scipy.special import gamma, loggamma


# ---------------------------------------------------------------- Schwarz-Christoffel onto a regular polygon
def polygon_map(n, r, theta):
    """f(r e^(i theta)) for f(z) = integral from 0 to z of (1 - w^n)^(-2/n) dw, by integrating along the ray."""
    e = cmath.exp(1j * n * theta)
    g = lambda t: (1 - t ** n * e) ** (-2.0 / n)
    re, _ = quad(lambda t: g(t).real, 0, r, limit=400, epsabs=1e-13, epsrel=1e-13)
    im, _ = quad(lambda t: g(t).imag, 0, r, limit=400, epsabs=1e-13, epsrel=1e-13)
    return cmath.exp(1j * theta) * complex(re, im)


def polygon_radius_by_quadrature(n):
    """f(1): the integrand has the singularity (1 - t)^(-2/n) at the end, handled as a weight."""
    smooth = lambda t: (sum(t ** k for k in range(n))) ** (-2.0 / n)   # (1 - t^n)/(1 - t) = 1 + t + .. + t^(n-1)
    val, _ = quad(smooth, 0, 1, weight="alg", wvar=(0, -2.0 / n), epsabs=1e-13, epsrel=1e-13)
    return val


def polygon_radius_formula(n):
    return float(gamma(1 / n) * gamma(1 - 2 / n) / (n * gamma(1 - 1 / n)))


# ---------------------------------------------------------------- zeros of polynomials
def winding_number(coeffs_lowest_first, radius=1.0, samples=8192):
    """How often p(radius e^(i t)) winds round 0; None if the curve comes within 1e-9 of 0."""
    z = radius * np.exp(2j * np.pi * np.arange(samples + 1) / samples)
    v = np.polyval(coeffs_lowest_first[::-1], z)
    if np.abs(v).min() < 1e-9 * max(1.0, np.abs(v).max()):
        return None
    return int(round(float(np.unwrap(np.angle(v))[-1] - np.angle(v[0])) / (2 * math.pi)))


def in_convex_hull(point, points, tol=1e-9):
    """Is the complex number `point` a convex combination of `points` (within tol)?"""
    P = np.array([[p.real for p in points], [p.imag for p in points], [1.0] * len(points)])
    target = np.array([point.real, point.imag, 1.0])
    k = len(points)
    # minimise the slack s >= 0 with |P w - target| <= s, w >= 0
    c = np.zeros(k + 1)
    c[-1] = 1
    A = np.vstack([np.hstack([P, -np.ones((3, 1))]), np.hstack([-P, -np.ones((3, 1))])])
    b = np.concatenate([target, -target])
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(0, None)] * (k + 1), method="highs")
    return bool(res.success and res.x[-1] < tol), float(res.x[-1]) if res.success else None


def mahler_measure(coeffs_lowest_first):
    roots = np.roots(coeffs_lowest_first[::-1])
    return float(abs(coeffs_lowest_first[-1]) * np.prod(np.maximum(1.0, np.abs(roots))))


# ---------------------------------------------------------------- the Riemann zeta function
_BERNOULLI = [Fraction(1, 6), Fraction(-1, 30), Fraction(1, 42), Fraction(-1, 30), Fraction(5, 66), Fraction(-691, 2730), Fraction(7, 6),
              Fraction(-3617, 510), Fraction(43867, 798), Fraction(-174611, 330), Fraction(854513, 138), Fraction(-236364091, 2730),
              Fraction(8553103, 6), Fraction(-23749461029, 870), Fraction(8615841276005, 14322)]        # B_2, B_4, .., B_30


def zeta(s, N=None):
    """zeta(s) for complex s (scalar or array), by Euler-Maclaurin summation with N terms and 15 corrections."""
    s = np.asarray(s, dtype=complex)
    scalar = s.ndim == 0
    s = np.atleast_1d(s)
    if N is None:
        N = int(np.abs(s.imag).max()) + 40
    n = np.arange(1, N)
    logn = np.log(n)
    out = np.empty(len(s), dtype=complex)
    for a in range(0, len(s), 512):                                  # in blocks, to bound memory
        sb = s[a:a + 512]
        total = np.exp(-np.outer(sb, logn)).sum(axis=1)
        Ns = np.exp(-sb * math.log(N))                               # N^(-s)
        total += Ns * N / (sb - 1) + Ns / 2
        term = sb * Ns / N                                           # s N^(-s-1)
        fact = 2.0
        for k, B in enumerate(_BERNOULLI, start=1):
            total += float(B) / fact * term
            term = term * (sb + 2 * k - 1) * (sb + 2 * k) / N ** 2
            fact *= (2 * k + 1) * (2 * k + 2)
        out[a:a + 512] = total
    return out[0] if scalar else out


def theta(t):
    """The Riemann-Siegel theta function."""
    t = np.asarray(t, dtype=float)
    return np.imag(loggamma(0.25 + 0.5j * t)) - t / 2 * math.log(math.pi)


def Z(t, N=None):
    """e^(i theta(t)) zeta(1/2 + it): real on the critical line. Returns (real part, largest imaginary part)."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    v = np.exp(1j * theta(t)) * zeta(0.5 + 1j * t, N=N)
    return v.real, float(np.abs(v.imag).max())


def zeros_on_line(T, step=0.02):
    """Heights of the sign changes of Z up to T, refined by bisection."""
    N = int(T) + 40
    grid = np.arange(step, T + step / 2, step)
    vals, imag = Z(grid, N=N)
    idx = np.nonzero(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
    f = lambda t: float(Z(t, N=N)[0][0])
    return [brentq(f, grid[i], grid[i + 1], xtol=1e-11) for i in idx], imag


def zeros_by_argument(T, samples=4000):
    """The number of zeros with 0 < imaginary part < T: theta(T)/pi + 1 + S(T), with S(T) the change of the argument
    of zeta along the segment from 2 + iT to 1/2 + iT (plus its principal value at 2 + iT), over pi."""
    sigma = np.linspace(2.0, 0.5, samples)
    v = zeta(sigma + 1j * T, N=int(T) + 40)
    arg = np.unwrap(np.angle(v))                                     # starts at the principal value, since |zeta(2 + iT) - 1| < 1
    return float(theta(T)) / math.pi + 1 + float(arg[-1]) / math.pi


def log_derivative(f, s0, radius=0.05, samples=32):
    """f'(s0) / f(s0) by Cauchy's formula on a small circle."""
    w = np.exp(2j * np.pi * np.arange(samples) / samples)
    vals = f(s0 + radius * w)
    deriv = (vals / w).mean() / radius
    return deriv / f(np.array([s0]))[0]


# ---------------------------------------------------------------- monodromy of algebraic functions
def exact_branch_polynomial(F, n):
    """The discriminant in y of F(x, y) = sum F[(i, j)] x^i y^j (degree n in y, constant leading coefficient), as a
    polynomial in x with its repeated factors removed: fractions, lowest first. Found by interpolation."""
    from atlas.fieldtheory import exact_det
    dx = max(i for i, _ in F)
    bound = dx * (2 * n - 1) + 1

    def disc_at(x0):
        f = [Fraction(0)] * (n + 1)
        for (i, j), c in F.items():
            f[j] += Fraction(c) * Fraction(x0) ** i
        df = [k * c for k, c in enumerate(f)][1:]
        hi, dhi = f[::-1], df[::-1]
        rows = [[0] * i + hi + [0] * (n - 2 - i) for i in range(n - 1)] + [[0] * i + dhi + [0] * (n - 1 - i) for i in range(n)]
        return exact_det(rows)

    xs = list(range(-(bound // 2), bound - bound // 2 + 1))
    ys = [disc_at(x) for x in xs]
    poly = [Fraction(0)]
    basis = [Fraction(1)]                                            # Newton interpolation
    table = list(ys)
    coeffs = []
    for k in range(len(xs)):
        coeffs.append(table[k])
        for m in range(len(xs) - 1, k, -1):
            table[m] = (table[m] - table[m - 1]) / (xs[m] - xs[m - k - 1])
    poly = [Fraction(0)]
    for k in range(len(xs) - 1, -1, -1):                             # Horner on the Newton form
        poly = _pmul(poly, [-Fraction(xs[k]), Fraction(1)])
        poly[0] += coeffs[k]
    poly = _trim(poly)
    g = _pgcd(poly, _pder(poly))
    return _trim(_pdiv(poly, g))


def _trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def _pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _pder(p):
    return _trim([k * c for k, c in enumerate(p)][1:])


def _prem(a, b):
    a = list(a)
    while len(a) >= len(b) and a:
        c = a[-1] / b[-1]
        for i in range(len(b)):
            a[len(a) - len(b) + i] -= c * b[i]
        a = _trim(a)
    return a


def _pgcd(a, b):
    a, b = _trim(a), _trim(b)
    while b:
        a, b = b, _prem(a, b)
    return [c / a[-1] for c in a]


def _pdiv(a, b):
    a, q = list(a), []
    while len(a) >= len(b):
        c = a[-1] / b[-1]
        q.append(c)
        for i in range(len(b)):
            a[len(a) - len(b) + i] -= c * b[i]
        a.pop()
    return q[::-1]


def sheets(F, n, x):
    """The n roots y of F(x, y) = 0."""
    coeffs = np.zeros(n + 1, dtype=complex)
    for (i, j), c in F.items():
        coeffs[n - j] += c * x ** i
    return np.roots(coeffs)


def follow(F, n, path, start):
    """Carry the roots `start` (at path[0]) along the list of points `path`; returns the roots at the end, in the same order."""
    cur, x = np.array(start), path[0]
    for target in path[1:]:
        frac = 0.0
        step = 1.0
        while frac < 1.0:
            step = min(step, 1.0 - frac)
            xn = x + (target - x) * (frac + step)
            new = sheets(F, n, xn)
            cost = np.abs(cur[:, None] - new[None, :])
            rows, cols = linear_sum_assignment(cost)
            moved = cost[rows, cols].max()
            sep = min(abs(new[a] - new[b]) for a in range(n) for b in range(a)) if n > 1 else 1.0
            if moved < 0.2 * sep or step < 1e-9:
                cur = new[cols]
                frac += step
                step *= 1.5
            else:
                step /= 2
        x = target
    return cur


def permutation_of(start, end):
    """The permutation p with end[i] = start[p[i]] (the sheet that i has turned into)."""
    cost = np.abs(end[:, None] - start[None, :])
    rows, cols = linear_sum_assignment(cost)
    assert cost[rows, cols].max() < 1e-6 * max(1.0, np.abs(start).max()), "the roots did not return to the starting set"
    return tuple(int(c) for c in cols)


def monodromy(F, n, branch_points):
    """Permutations of the sheets for a loop round each finite branch point and for a large circle, based at one point."""
    B = list(branch_points)
    big = 2 * max([abs(b) for b in B] + [1.0]) + 1
    best = None
    for k in range(24):                                              # a base point whose rays to the branch points keep clear of the others
        x0 = big * cmath.exp(1j * (0.37 + 2 * math.pi * k / 24))
        clear = math.inf
        for b in B:
            for c in B:
                if c is b:
                    continue
                t = ((c - x0) * (b - x0).conjugate()).real / abs(b - x0) ** 2
                t = min(max(t, 0.0), 1.0)
                clear = min(clear, abs(x0 + t * (b - x0) - c))
        if best is None or clear > best[0]:
            best = (clear, x0)
    clear, x0 = best
    start = sheets(F, n, x0)
    perms = []
    for b in B:
        others = [abs(b - c) for c in B if c is not b]
        r = 0.4 * min(others + [clear, abs(b - x0)])
        u = (x0 - b) / abs(x0 - b)
        circle = [b + r * u * cmath.exp(2j * math.pi * k / 48) for k in range(49)]
        end = follow(F, n, [x0] + circle + [x0], start)
        perms.append(permutation_of(start, end))
    circle = [x0 * cmath.exp(2j * math.pi * k / 96) for k in range(97)]
    end = follow(F, n, circle, start)
    return perms, permutation_of(start, end), x0
