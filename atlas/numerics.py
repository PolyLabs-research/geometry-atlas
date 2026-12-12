"""Tools for stop 52 (numerical analysis): quadrature and sphere averages, conjugate gradients, Newton and secant in
high precision, Newton basins, barycentric interpolation and Lebesgue constants, Kepler integrators, Hilbert matrices."""
from __future__ import annotations

import itertools
import math
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np


def double_factorial(k):
    return math.prod(range(k, 0, -2)) if k > 0 else 1


def sphere_average(alpha, d):
    """Average of prod x_i^alpha_i over the unit sphere in R^d."""
    if any(a % 2 for a in alpha):
        return 0.0
    m = sum(alpha)
    num = math.prod(double_factorial(a - 1) for a in alpha)
    den = math.prod(d + 2 * i for i in range(m // 2))
    return num / den


def monomial_errors(X, degree):
    """Largest |vertex average - sphere average| over monomials of each degree 0..degree."""
    n, d = X.shape
    out = {}
    for m in range(degree + 1):
        worst = 0.0
        for combo in itertools.combinations_with_replacement(range(d), m):
            alpha = [0] * d
            for c in combo:
                alpha[c] += 1
            val = float(np.prod(X ** np.array(alpha), axis=1).mean())
            worst = max(worst, abs(val - sphere_average(alpha, d)))
        out[m] = worst
    return out


def conjugate_gradient(A, b, steps):
    """Plain CG from 0; returns the true relative residual |b - A x_k| / |b| for k = 0..steps."""
    x = np.zeros_like(b)
    r = b.copy()
    p = r.copy()
    rr = r @ r
    res = [1.0]
    nb = np.linalg.norm(b)
    for _ in range(steps):
        Ap = A @ p
        a = rr / (p @ Ap)
        x = x + a * p
        r = r - a * Ap
        rr2 = r @ r
        p = r + (rr2 / rr) * p
        rr = rr2
        res.append(float(np.linalg.norm(b - A @ x) / nb))
    return res


def orders(errors):
    """ln(e[k+1]/e[k]) / ln(e[k]/e[k-1]) for Decimal errors."""
    out = []
    for k in range(1, len(errors) - 1):
        a, b, c = errors[k - 1], errors[k], errors[k + 1]
        if a > 0 and b > 0 and c > 0:
            out.append((k, float((c / b).ln() / (b / a).ln()), float(c.log10())))
    return out


def newton_secant(prec=650):
    getcontext().prec = prec
    f = lambda x: x ** 3 - 2 * x - 5
    df = lambda x: 3 * x ** 2 - 2
    x = Decimal(2)
    for _ in range(200):
        x_new = x - f(x) / df(x)
        if abs(x_new - x) < Decimal(10) ** (-(prec - 10)):
            x = x_new
            break
        x = x_new
    root = x
    xs = [Decimal(2)]
    while abs(xs[-1] - root) > Decimal(10) ** (-(prec - 40)) and len(xs) < 100:
        xs.append(xs[-1] - f(xs[-1]) / df(xs[-1]))
    newton = [abs(v - root) for v in xs]
    s = [Decimal(2), Decimal(3)]
    while abs(s[-1] - root) > Decimal(10) ** (-(prec - 40)) and len(s) < 200:
        a, b = s[-2], s[-1]
        s.append(b - f(b) * (b - a) / (f(b) - f(a)))
    secant = [abs(v - root) for v in s]
    return root, newton, secant


def newton_basins(grid=801, radius=2.0, iters=100):
    t = np.linspace(-2, 2, grid)
    X, Y = np.meshgrid(t, t)
    Z = (X + 1j * Y).ravel()
    keep = (np.abs(Z) <= radius) & (np.abs(Z) > 0)
    Z = Z[keep]
    for _ in range(iters):
        Z = Z - (Z ** 3 - 1) / (3 * Z ** 2)
    roots = np.exp(2j * np.pi * np.arange(3) / 3)
    d = np.abs(Z[:, None] - roots[None, :])
    which = np.where(d.min(1) < 1e-6, d.argmin(1), -1)
    return len(Z), [float(np.mean(which == k)) for k in range(3)], float(np.mean(which == -1))


def chebyshev_nodes(n):
    j = np.arange(n + 1)
    return np.cos((2 * j + 1) * np.pi / (2 * n + 2)), (-1.0) ** j * np.sin((2 * j + 1) * np.pi / (2 * n + 2))


def equispaced_nodes(n):
    j = np.arange(n + 1)
    return -1 + 2 * j / n, np.array([(-1.0) ** k * math.comb(n, k) for k in range(n + 1)])


def barycentric(xn, w, fn, x):
    D = x[:, None] - xn[None, :]
    exact = np.isclose(D, 0, atol=1e-15)
    D[exact] = 1.0
    C = w[None, :] / D
    out = (C @ fn) / C.sum(1)
    hit = exact.any(1)
    out[hit] = fn[exact[hit].argmax(1)]
    return out


def lebesgue(xn, w, x):
    D = x[:, None] - xn[None, :]
    C = w[None, :] / D
    return np.abs(C).sum(1) / np.abs(C.sum(1))


def kepler(e, steps_per_period, periods, method):
    """r'' = -r/|r|^3 from perihelion (a = 1). Returns (position after each period, largest |E + 1/2| in each period)."""
    x, y, vx, vy = 1 - e, 0.0, 0.0, math.sqrt((1 + e) / (1 - e))
    h = 2 * math.pi / steps_per_period

    def acc(x, y):
        r3 = (x * x + y * y) ** 1.5
        return -x / r3, -y / r3

    ends, emax = [], []
    for _ in range(periods):
        worst = 0.0
        for _ in range(steps_per_period):
            if method == "rk4":
                ax1, ay1 = acc(x, y)
                x2, y2, vx2, vy2 = x + h / 2 * vx, y + h / 2 * vy, vx + h / 2 * ax1, vy + h / 2 * ay1
                ax2, ay2 = acc(x2, y2)
                x3, y3, vx3, vy3 = x + h / 2 * vx2, y + h / 2 * vy2, vx + h / 2 * ax2, vy + h / 2 * ay2
                ax3, ay3 = acc(x3, y3)
                x4, y4, vx4, vy4 = x + h * vx3, y + h * vy3, vx + h * ax3, vy + h * ay3
                ax4, ay4 = acc(x4, y4)
                x, y = x + h / 6 * (vx + 2 * vx2 + 2 * vx3 + vx4), y + h / 6 * (vy + 2 * vy2 + 2 * vy3 + vy4)
                vx, vy = vx + h / 6 * (ax1 + 2 * ax2 + 2 * ax3 + ax4), vy + h / 6 * (ay1 + 2 * ay2 + 2 * ay3 + ay4)
            else:
                ax, ay = acc(x, y)
                vx, vy = vx + h / 2 * ax, vy + h / 2 * ay
                x, y = x + h * vx, y + h * vy
                ax, ay = acc(x, y)
                vx, vy = vx + h / 2 * ax, vy + h / 2 * ay
            worst = max(worst, abs((vx * vx + vy * vy) / 2 - 1 / math.hypot(x, y) + 0.5))
        ends.append((x, y))
        emax.append(worst)
    return ends, emax


def hilbert_inverse(n):
    """Exact integer inverse of the n x n Hilbert matrix (1-indexed formula)."""
    C = math.comb
    return [[(-1) ** (i + j) * (i + j - 1) * C(n + i - 1, n - j) * C(n + j - 1, n - i) * C(i + j - 2, i - 1) ** 2 for j in range(1, n + 1)] for i in range(1, n + 1)]


def hilbert_kappa1(n):
    norm = sum(Fraction(1, i) for i in range(1, n + 1))
    inv = hilbert_inverse(n)
    inv_norm = max(sum(abs(inv[i][j]) for i in range(n)) for j in range(n))
    return norm * inv_norm
