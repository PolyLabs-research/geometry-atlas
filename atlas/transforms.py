"""Tools for stop 55 (integral transforms): chord lengths (Radon) of convex polygons, filtered back-projection, Abel
transforms, fixed-Talbot Laplace inversion, zeta from theta, Hilbert transforms, shadows of solids."""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad
from scipy.special import gamma as G


def ordered(V):
    V = V - V.mean(axis=0)
    return V[np.argsort(np.arctan2(V[:, 1], V[:, 0]))]


def chords(V, theta, s):
    """Length of the polygon's intersection with the line x.u = s, u = (cos theta, sin theta); s may be an array."""
    u = np.array([math.cos(theta), math.sin(theta)])
    w = np.array([-u[1], u[0]])
    p, q = V @ u, V @ w
    p2, q2 = np.roll(p, -1), np.roll(q, -1)
    s = np.atleast_1d(s)[:, None]
    lo, hi = np.minimum(p, p2), np.maximum(p, p2)
    steep = (hi - lo) > 1e-12                                            # first run: (hi > lo) with a 1e-15 margin let near-flat edges blow up
    crosses = (s >= lo - 1e-15) & (s <= hi + 1e-15) & steep
    with np.errstate(divide="ignore", invalid="ignore"):
        tq = q + np.clip((s - p) / np.where(steep, p2 - p, 1.0), 0.0, 1.0) * (q2 - q)
    flat = (~steep) & (np.abs(s - p) <= 1e-12)
    big = np.where(crosses, tq, -np.inf)
    small = np.where(crosses, tq, np.inf)
    big = np.maximum(big, np.where(flat, np.maximum(q, q2), -np.inf)).max(1)
    small = np.minimum(small, np.where(flat, np.minimum(q, q2), np.inf)).min(1)
    return np.where(np.isfinite(big) & np.isfinite(small), np.maximum(big - small, 0.0), 0.0)


def radon_integral_and_width(V, theta):
    u = np.array([math.cos(theta), math.sin(theta)])
    br = np.unique(np.round(V @ u, 14))
    c = chords(V, theta, br)
    return float(((c[1:] + c[:-1]) / 2 * np.diff(br)).sum()), float(br[-1] - br[0])


def fbp(V, angles=360, offsets=1001, smax=1.25, grid=201, half=1.1):
    th = np.arange(angles) * np.pi / angles
    s = np.linspace(-smax, smax, offsets)
    d = s[1] - s[0]
    sino = np.array([chords(V, t, s) for t in th])
    n = np.arange(-(offsets - 1), offsets)
    h = np.zeros(len(n))
    h[n == 0] = 1 / (4 * d * d)
    odd = n % 2 != 0
    h[odd] = -1 / (np.pi ** 2 * n[odd] ** 2 * d * d)
    q = np.array([np.convolve(row, h, mode="same")[: offsets] if False else np.convolve(row, h)[offsets - 1: 2 * offsets - 1] for row in sino]) * d
    x = np.linspace(-half, half, grid)
    X, Y = np.meshgrid(x, x)
    f = np.zeros_like(X)
    for t, row in zip(th, q):
        f += np.interp(X * math.cos(t) + Y * math.sin(t), s, row, left=0.0, right=0.0)
    return X, Y, f * np.pi / angles


def inside_and_distance(V, X, Y):
    P = np.stack([X.ravel(), Y.ravel()], 1)
    a, b = V, np.roll(V, -1, axis=0)
    e = b - a
    nrm = np.stack([e[:, 1], -e[:, 0]], 1) / np.linalg.norm(e, axis=1)[:, None]
    inside = (((P[:, None, :] - a[None]) * nrm[None]).sum(2) <= 0).all(1)
    t = np.clip(((P[:, None, :] - a[None]) * e[None]).sum(2) / (e ** 2).sum(1)[None], 0, 1)
    closest = a[None] + t[..., None] * e[None]
    dist = np.linalg.norm(P[:, None, :] - closest, axis=2).min(1)
    return inside.reshape(X.shape), dist.reshape(X.shape)


def abel_forward(f, s, R=np.inf):
    """2 int_0^sqrt(R^2 - s^2) f(sqrt(s^2 + u^2)) du."""
    top = math.sqrt(R * R - s * s) if np.isfinite(R) else np.inf
    return 2 * quad(lambda u: f(math.sqrt(s * s + u * u)), 0, top, epsabs=1e-14, epsrel=1e-13, limit=200)[0]


def abel_inverse_disk(r):
    """-(1/pi) int_r^1 A'(s)/sqrt(s^2 - r^2) ds for A = 2 sqrt(1 - s^2), with the endpoint singularities as weights."""
    g = lambda s: (2 / math.pi) * s / math.sqrt((1 + s) * (s + r)) if s + r > 0 else 0.0
    return quad(g, r, 1, weight="alg", wvar=(-0.5, -0.5), epsabs=1e-14, epsrel=1e-13)[0]


def talbot(F, t, M=20):
    r = 2 * M / (5 * t)
    total = 0.5 * F(r) * math.exp(r * t)
    for k in range(1, M):
        th = k * math.pi / M
        cot = 1 / math.tan(th)
        S = r * th * (cot + 1j)
        sig = th + (th * cot - 1) * cot
        total += (np.exp(t * S) * F(S) * (1 + 1j * sig)).real
    return r / M * total


def mellin_gamma(s):
    a = quad(lambda x: math.exp(-x), 0, 1, weight="alg", wvar=(s - 1, 0), epsabs=1e-15, epsrel=1e-14)[0]
    b = quad(lambda x: x ** (s - 1) * math.exp(-x), 1, np.inf, epsabs=1e-15, epsrel=1e-14)[0]
    return a + b


def zeta_from_theta(s):
    psi = lambda t: sum(math.exp(-math.pi * n * n * t) for n in range(1, 12))
    I = quad(lambda t: psi(t) * (t ** (s / 2 - 1) + t ** (-(1 + s) / 2)), 1, np.inf, epsabs=1e-15, epsrel=1e-14, limit=200)[0]
    return (1 / (s * (s - 1)) + I) * math.pi ** (s / 2) / G(s / 2)


def principal_value(f, c, L=200.0):
    """PV int_-inf^inf f(y)/(y - c) dy."""
    mid = quad(f, -L, L, weight="cauchy", wvar=c, epsabs=1e-14, epsrel=1e-13, limit=400)[0]
    tails = quad(lambda y: f(y) / (y - c), L, np.inf, epsabs=1e-15, limit=200)[0] + quad(lambda y: f(y) / (y - c), -np.inf, -L, epsabs=1e-15, limit=200)[0]
    return mid + tails


def shadow_areas(X, U):
    from scipy.spatial import ConvexHull
    hull = ConvexHull(X)
    tri = X[hull.simplices]
    nvec = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]) / 2          # area-weighted normals
    out, formula = [], []
    for u in U:
        e1 = np.cross(u, [1.0, 0.0, 0.0] if abs(u[0]) < 0.9 else [0.0, 1.0, 0.0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        P = np.stack([X @ e1, X @ e2], 1)
        out.append(ConvexHull(P).volume)
        formula.append(0.5 * np.abs(nvec @ u).sum())
    return np.array(out), np.array(formula), float(np.linalg.norm(nvec, axis=1).sum())
