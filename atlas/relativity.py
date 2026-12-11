"""Tools for stop 23: second-order automatic differentiation, curvature of a metric given as a function of the
coordinates, geodesics, the spinor map of the Lorentz group, Regge's deficit angles on four-dimensional polytopes.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial import ConvexHull

from atlas.topology import faces_by_dimension


# ---------------------------------------------------------------- numbers that carry first and second derivatives
class Jet:
    """A value with its gradient and Hessian in d variables."""
    __slots__ = ("v", "g", "h")

    def __init__(self, v, g, h):
        self.v, self.g, self.h = v, g, h

    @staticmethod
    def variable(x, i, d):
        g = np.zeros(d)
        g[i] = 1.0
        return Jet(float(x), g, np.zeros((d, d)))

    def _lift(self, o):
        return o if isinstance(o, Jet) else Jet(float(o), np.zeros_like(self.g), np.zeros_like(self.h))

    def __add__(self, o):
        o = self._lift(o)
        return Jet(self.v + o.v, self.g + o.g, self.h + o.h)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.g, -self.h)

    def __sub__(self, o):
        return self + (-self._lift(o))

    def __rsub__(self, o):
        return self._lift(o) - self

    def __mul__(self, o):
        o = self._lift(o)
        cross = np.outer(self.g, o.g)
        return Jet(self.v * o.v, self.v * o.g + o.v * self.g, self.v * o.h + o.v * self.h + cross + cross.T)

    __rmul__ = __mul__

    def apply(self, f, f1, f2):
        """A function of one variable with its first and second derivative at the value."""
        return Jet(f, f1 * self.g, f1 * self.h + f2 * np.outer(self.g, self.g))

    def __truediv__(self, o):
        o = self._lift(o)
        return self * o.apply(1 / o.v, -1 / o.v ** 2, 2 / o.v ** 3)

    def __rtruediv__(self, o):
        return self._lift(o) / self

    def __pow__(self, n):
        return self.apply(self.v ** n, n * self.v ** (n - 1), n * (n - 1) * self.v ** (n - 2))


def jsin(x):
    return x.apply(math.sin(x.v), math.cos(x.v), -math.sin(x.v)) if isinstance(x, Jet) else math.sin(x)


def jcos(x):
    return x.apply(math.cos(x.v), -math.sin(x.v), -math.cos(x.v)) if isinstance(x, Jet) else math.cos(x)


def jexp(x):
    return x.apply(math.exp(x.v), math.exp(x.v), math.exp(x.v)) if isinstance(x, Jet) else math.exp(x)


def jsqrt(x):
    if not isinstance(x, Jet):
        return math.sqrt(x)
    s = math.sqrt(x.v)
    return x.apply(s, 0.5 / s, -0.25 / s ** 3)


# ---------------------------------------------------------------- curvature from a metric
def metric_jets(metric, point):
    """g[a, b], its first derivatives dg[a, b, c] and second derivatives ddg[a, b, c, e] at a point."""
    d = len(point)
    xs = [Jet.variable(p, i, d) for i, p in enumerate(point)]
    G = metric(xs)
    g, dg, ddg = np.zeros((d, d)), np.zeros((d, d, d)), np.zeros((d, d, d, d))
    for a in range(d):
        for b in range(d):
            e = G[a][b]
            if isinstance(e, Jet):
                g[a, b], dg[a, b], ddg[a, b] = e.v, e.g, e.h
            else:
                g[a, b] = e
    return g, dg, ddg


def christoffel(g, dg):
    ginv = np.linalg.inv(g)
    low = 0.5 * (dg + dg.transpose(0, 2, 1) - dg.transpose(2, 0, 1))  # low[d, b, c] = Gamma_dbc
    return np.einsum("ad,dbc->abc", ginv, low), ginv, low


def curvature(metric, point):
    """Riemann R^a_bcd, Ricci, scalar, mixed Einstein tensor and the full square of the Riemann tensor."""
    g, dg, ddg = metric_jets(metric, point)
    Gam, ginv, low = christoffel(g, dg)
    dginv = -np.einsum("ap,pqe,qd->ade", ginv, dg, ginv)              # derivative e of ginv[a, d]
    dlow = 0.5 * (ddg + ddg.transpose(0, 2, 1, 3) - ddg.transpose(2, 0, 1, 3))    # derivative e of low[d, b, c]
    dGam = np.einsum("ade,dbc->abce", dginv, low) + np.einsum("ad,dbce->abce", ginv, dlow)
    Riem = dGam.transpose(0, 1, 3, 2) - dGam + np.einsum("ace,edb->abcd", Gam, Gam) - np.einsum("ade,ecb->abcd", Gam, Gam)
    # Riem[a, b, c, d] = d_c Gamma^a_db - d_d Gamma^a_cb + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb
    Ric = np.einsum("abad->bd", Riem)
    R = float(np.einsum("bd,bd->", ginv, Ric))
    Ein = ginv @ (Ric - 0.5 * R * g)
    Rlow = np.einsum("ae,ebcd->abcd", g, Riem)
    Rup = np.einsum("abcd,bp,cq,dr->apqr", Riem, ginv, ginv, ginv)
    return {"g": g, "ginv": ginv, "riemann": Riem, "riemann_low": Rlow, "ricci": Ric, "scalar": R, "einstein_mixed": Ein, "kretschmann": float(np.einsum("abcd,abcd->", Rlow, Rup))}


def geodesic(metric, x0, u0, span, events=None, rtol=1e-12, atol=1e-14):
    """Integrate x'' = -Gamma x' x' from position x0 with velocity u0 over the parameter interval [0, span]."""
    d = len(x0)

    def rhs(_, y):
        g, dg, _dd = metric_jets(metric, y[:d])
        Gam = christoffel(g, dg)[0]
        return np.concatenate([y[d:], -np.einsum("abc,b,c->a", Gam, y[d:], y[d:])])

    return solve_ivp(rhs, [0, span], np.concatenate([x0, u0]), method="DOP853", rtol=rtol, atol=atol, events=events, dense_output=False)


# ---------------------------------------------------------------- metrics (coordinates as a list; entries floats or Jets)
def diag(*entries):
    n = len(entries)
    return [[entries[i] if i == j else 0.0 for j in range(n)] for i in range(n)]


def static(f):
    """-f dt^2 + dr^2 / f + r^2 (dtheta^2 + sin^2 dphi^2) for a function f(r)."""
    def metric(x):
        t, r, th, ph = x
        fr = f(r)
        return diag(-fr, 1 / fr, r * r, r * r * jsin(th) ** 2)
    return metric


def painleve(x):
    T, r, th, ph = x
    s = jsqrt(2 / r)
    g = diag(-(1 - 2 / r), 1.0, r * r, r * r * jsin(th) ** 2)
    g[0][1] = g[1][0] = s
    return g


def kerr_parts(r, th, a):
    """(g_tt, g_tphi, g_thth, g_phph, Sigma, Delta) of the Kerr metric with mass 1."""
    c2, s2 = jcos(th) ** 2, jsin(th) ** 2
    Sig = r * r + a * a * c2
    Del = r * r - 2 * r + a * a
    return -(1 - 2 * r / Sig), -2 * a * r * s2 / Sig, Sig, (r * r + a * a + 2 * a * a * r * s2 / Sig) * s2, Sig, Del


def kerr(a):
    def metric(x):
        t, r, th, ph = x
        gtt, gtp, gthth, gpp, Sig, Del = kerr_parts(r, th, a)
        g = diag(gtt, Sig / Del, gthth, gpp)
        g[0][3] = g[3][0] = gtp
        return g
    return metric


def flrw(scale, k):
    def metric(x):
        t, r, th, ph = x
        a2 = scale(t) ** 2
        return diag(-1.0, a2 / (1 - k * r * r), a2 * r * r, a2 * r * r * jsin(th) ** 2)
    return metric


def plane_wave(profile):
    """profile(u, x, y) du^2 - 2 du dv + dx^2 + dy^2 in coordinates (u, v, x, y)."""
    def metric(x):
        u, v, xx, yy = x
        g = diag(profile(u, xx, yy), 0.0, 1.0, 1.0)
        g[0][1] = g[1][0] = -1.0
        return g
    return metric


# ---------------------------------------------------------------- the Lorentz group
SIGMA = [np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]], dtype=complex), np.array([[1, 0], [0, -1]], dtype=complex)]
ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def lorentz(A):
    """The Lorentz transformation of x -> A x A*: entries (1/2) trace(sigma_mu A sigma_nu A*)."""
    Ah = A.conj().T
    return np.array([[0.5 * np.trace(SIGMA[m] @ A @ SIGMA[n] @ Ah).real for n in range(4)] for m in range(4)])


def random_sl2c(rng, size=1.0):
    A = np.eye(2) + size * (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
    return A / np.sqrt(np.linalg.det(A))


def null_vector(psi):
    return np.array([float((psi.conj() @ s @ psi).real) for s in SIGMA])


# ---------------------------------------------------------------- Regge's deficit angles on the boundary of a 4-polytope
def regge(X):
    """For points X in 4-space (corners of a convex polytope): the deficit angle 2 pi - (sum of the dihedral angles of
    the cells round the edge) at every edge, the edge lengths, and the total 3-volume of the boundary."""
    X = np.asarray(X, dtype=float)
    V0, edges, polys, cells = faces_by_dimension(X)
    edge_set = {frozenset(e) for e in edges}
    poly_sets = [frozenset(p) for p in polys]
    polys_at = {}
    for pi, p in enumerate(polys):
        k = len(p)
        for i in range(k):
            for j in range(i + 1, k):
                e = frozenset((p[i], p[j]))
                if e in edge_set:
                    polys_at.setdefault(e, []).append(pi)
    total = {frozenset(e): 0.0 for e in edges}
    cells_at = {frozenset(e): 0 for e in edges}
    volume = 0.0
    for c in cells:
        cs = frozenset(c)
        pts = X[list(c)]
        centred = pts - pts.mean(axis=0)
        _, _, Vt = np.linalg.svd(centred, full_matrices=False)
        volume += ConvexHull(centred @ Vt[:3].T).volume
        for i in range(len(c)):
            for j in range(i + 1, len(c)):
                e = frozenset((c[i], c[j]))
                if e not in edge_set:
                    continue
                two = [pi for pi in polys_at[e] if poly_sets[pi] <= cs]
                assert len(two) == 2
                a, b = X[c[i]], X[c[j]]
                d = (b - a) / np.linalg.norm(b - a)
                ws = []
                for pi in two:
                    w = X[list(polys[pi])].mean(axis=0) - a
                    w = w - (w @ d) * d
                    ws.append(w / np.linalg.norm(w))
                total[e] += math.acos(max(-1.0, min(1.0, float(ws[0] @ ws[1]))))
                cells_at[e] += 1
    lengths = np.array([np.linalg.norm(X[e[0]] - X[e[1]]) for e in edges])
    deficits = np.array([2 * math.pi - total[frozenset(e)] for e in edges])
    return {"edges": len(edges), "polygons": len(polys), "cells": len(cells), "lengths": lengths, "deficits": deficits,
            "cells_round_an_edge": sorted(set(cells_at.values())), "volume": volume}
