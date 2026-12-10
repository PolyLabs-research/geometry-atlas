"""Tools for stop 18: Milnor and Tjurina numbers by Groebner bases, Bergman kernels of Reinhardt domains,
the j-function in high-precision decimal arithmetic, Hilbert functions of Jacobian rings, domains of convergence.
"""
from __future__ import annotations

import heapq
import itertools
import math
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np
from scipy.special import gammaln

from atlas.rings import Polynomials


# ---------------------------------------------------------------- Groebner bases with a priority queue
class FastPolynomials(Polynomials):
    """The same reduced Groebner basis as atlas.rings.Polynomials.groebner, with the pairs kept in a heap."""

    def groebner(self, F, limit=200000):
        G = [self.monic(f) for f in F if f]
        leads = [self.lead(g) for g in G]
        heap = []

        def push(i, j):
            lcm = tuple(max(a, b) for a, b in zip(leads[i], leads[j]))
            heapq.heappush(heap, (sum(lcm), lcm, i, j))

        for i in range(len(G)):
            for j in range(i):
                push(i, j)
        steps = 0
        while heap:
            _, lcm, i, j = heapq.heappop(heap)
            li, lj = leads[i], leads[j]
            if all(a == 0 or b == 0 for a, b in zip(li, lj)):
                continue
            if len(G[i]) == 1 and len(G[j]) == 1:                    # two monomials: nothing to do
                continue
            s = {}
            self.sub_multiple(s, G[i], self.coeff(-1), tuple(a - b for a, b in zip(lcm, li)))
            self.sub_multiple(s, G[j], self.coeff(1), tuple(a - b for a, b in zip(lcm, lj)))
            r = self.normal_form(s, G, leads)
            steps += 1
            if steps > limit:
                raise RuntimeError("Buchberger: too many steps")
            if r:
                G.append(self.monic(r))
                leads.append(self.lead(G[-1]))
                for k in range(len(G) - 1):
                    push(len(G) - 1, k)
        keep = [i for i in range(len(G)) if not any(k != i and all(a >= b for a, b in zip(leads[i], leads[k])) and (leads[k] != leads[i] or k < i)
                                                    for k in range(len(G)))]
        G, leads = [G[i] for i in keep], [leads[i] for i in keep]
        out = []
        for i, g in enumerate(G):
            out.append(self.monic(self.normal_form(g, [h for k, h in enumerate(G) if k != i], [leads[k] for k in range(len(G)) if k != i])))
        return sorted(out, key=lambda g: self.key(self.lead(g)))


def derivative(f, var):
    out = {}
    for e, c in f.items():
        if e[var]:
            t = list(e)
            t[var] -= 1
            out[tuple(t)] = c * e[var]
    return out


def standard_monomials_bounded(leads, nvars, top):
    """Monomials of degree at most `top` not divisible by any leading term; None if some variable has no pure power
    among the leading terms (then there are infinitely many)."""
    for v in range(nvars):
        if not any(all(x == 0 for i, x in enumerate(l) if i != v) for l in leads):
            return None
    out = []
    for e in itertools.product(range(top + 1), repeat=nvars):
        if sum(e) <= top and not any(all(a >= b for a, b in zip(e, l)) for l in leads):
            out.append(e)
    return out


def local_dimension(terms, nvars, with_function, order_cap=None, p=None):
    """The dimension of polynomials modulo the partial derivatives of f (and f itself if with_function), counted at
    the origin only: if order_cap is given, all monomials of that degree are added to the ideal."""
    R = FastPolynomials(nvars, "grevlex", p=p)
    f = R.make(terms)
    gens = [R.make(derivative(f, v)) for v in range(nvars)] + ([f] if with_function else [])
    if order_cap is not None:
        for e in itertools.product(range(order_cap + 1), repeat=nvars):
            if sum(e) == order_cap:
                gens.append(R.make({e: 1}))
    G = R.groebner(gens)
    leads = [R.lead(g) for g in G]
    top = order_cap if order_cap is not None else max(max(l) for l in leads) * nvars
    return standard_monomials_bounded(leads, nvars, top)


def weights_of(terms):
    """Rational weights of the two variables making every monomial of f of weight 1; None if there are none."""
    mons = sorted(terms)
    for (a1, b1), (a2, b2) in itertools.combinations(mons, 2):
        det = a1 * b2 - a2 * b1
        if det:
            wx, wy = Fraction(b2 - b1, det), Fraction(a1 - a2, det)
            return (wx, wy) if all(a * wx + b * wy == 1 for a, b in mons) else None
    return None


# ---------------------------------------------------------------- Bergman kernels of complete Reinhardt domains in C^2
def log_norms(domain, top):
    """log of the squared norm of z^a w^b, a, b = 0 .. top, for 'ball' (|z|^2 + |w|^2 < 1), 'bidisc', or
    ('egg', p): |z|^2 + |w|^(2p) < 1."""
    a = np.arange(top + 1)[:, None].astype(float)
    b = np.arange(top + 1)[None, :].astype(float)
    two_log_pi = 2 * math.log(math.pi)
    if domain == "ball":
        return two_log_pi + gammaln(a + 1) + gammaln(b + 1) - gammaln(a + b + 3)
    if domain == "bidisc":
        return two_log_pi - np.log(a + 1) - np.log(b + 1)
    p = domain[1]
    return two_log_pi - np.log(a + 1) - math.log(p) + gammaln((b + 1) / p) + gammaln(a + 2) - gammaln((b + 1) / p + a + 2)


def norm_by_quadrature(domain, a, b):
    """The squared norm of z^a w^b by numerical integration: pi^2 times the integral of x^a y^b over the region of
    (x, y) = (|z|^2, |w|^2)."""
    from scipy.integrate import dblquad
    if domain == "ball":
        top = lambda x: 1 - x
    elif domain == "bidisc":
        top = lambda x: 1.0
    else:
        top = lambda x: (1 - x) ** (1 / domain[1])
    val, _ = dblquad(lambda y, x: x ** a * y ** b, 0, 1, lambda x: 0.0, top, epsabs=1e-13, epsrel=1e-13)
    return math.pi ** 2 * val


def kernel_and_invariant(domain, x, y, top=600):
    """At a point with |z|^2 = x, |w|^2 = y: the Bergman kernel on the diagonal K, and J = det(d dbar log K) / K.
    K = F(x, y) = sum of x^a y^b / norm; all sums are done in logarithms."""
    ln = log_norms(domain, top)
    idx = np.arange(top + 1, dtype=float)

    def logvec(v, d):
        """log of a (a-1) .. (a-d+1) v^(a-d) for a = 0 .. top (minus infinity where it vanishes)."""
        out = np.full(top + 1, -np.inf)
        ok = idx >= d
        fall = np.zeros(top + 1)
        for k in range(d):
            fall[ok] += np.log(idx[ok] - k)
        if v > 0:
            out[ok] = fall[ok] + (idx[ok] - d) * math.log(v)
        else:
            out[d] = fall[d]
        return out

    def total(da, db):
        t = logvec(x, da)[:, None] + logvec(y, db)[None, :] - ln
        return float(np.exp(t).sum())

    F, Fx, Fy, Fxx, Fxy, Fyy = total(0, 0), total(1, 0), total(0, 1), total(2, 0), total(1, 1), total(0, 2)
    Lx, Ly = Fx / F, Fy / F
    Lxx, Lyy, Lxy = Fxx / F - Lx ** 2, Fyy / F - Ly ** 2, Fxy / F - Lx * Ly
    det = (Lx + x * Lxx) * (Ly + y * Lyy) - x * y * Lxy ** 2
    return F, det / F


# ---------------------------------------------------------------- the j-function in decimal arithmetic
def decimal_pi():
    """pi to the current precision (Machin's formula)."""
    def arctan_inv(n):
        x = Decimal(1) / n
        total, term, k, n2 = x, x, 1, n * n
        eps = Decimal(10) ** (-getcontext().prec - 5)
        while abs(term) > eps:
            term = -term / n2
            k += 2
            total += term / k
        return total
    return 4 * (4 * arctan_inv(5) - arctan_inv(239))


def cos_sin(theta):
    eps = Decimal(10) ** (-getcontext().prec - 5)
    c = s = Decimal(0)
    term, k = Decimal(1), 0
    while abs(term) > eps or k < 4:
        if k % 4 == 0:
            c += term
        elif k % 4 == 1:
            s += term
        elif k % 4 == 2:
            c -= term
        else:
            s -= term
        k += 1
        term = term * theta / k
    return c, s


def cmul(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def cdiv(u, v):
    d = v[0] * v[0] + v[1] * v[1]
    return ((u[0] * v[0] + u[1] * v[1]) / d, (u[1] * v[0] - u[0] * v[1]) / d)


def j_invariant(a, b, D, pi, terms=140):
    """j at tau = (-b + sqrt(-D)) / (2a), as a pair (real, imaginary) of Decimals."""
    r = (-pi * Decimal(D).sqrt() / a).exp()
    c, s = cos_sin(pi * Decimal(b) / a)
    q = (r * c, -r * s)                                              # e^(2 pi i tau)
    sigma = lambda n, k: sum(d ** k for d in range(1, n + 1) if n % d == 0)
    e4, e6, qn = (Decimal(1), Decimal(0)), (Decimal(1), Decimal(0)), (Decimal(1), Decimal(0))
    for n in range(1, terms + 1):
        qn = cmul(qn, q)
        e4 = (e4[0] + 240 * sigma(n, 3) * qn[0], e4[1] + 240 * sigma(n, 3) * qn[1])
        e6 = (e6[0] - 504 * sigma(n, 5) * qn[0], e6[1] - 504 * sigma(n, 5) * qn[1])
    e43 = cmul(e4, cmul(e4, e4))
    e62 = cmul(e6, e6)
    num = (1728 * e43[0], 1728 * e43[1])
    return cdiv(num, (e43[0] - e62[0], e43[1] - e62[1]))


def poly_from_roots(roots):
    """Coefficients (highest first) of the product of (X - r), for complex Decimal pairs."""
    coeffs = [(Decimal(1), Decimal(0))]
    for r in roots:
        new = coeffs + [(Decimal(0), Decimal(0))]
        for i, c in enumerate(coeffs):
            m = cmul(c, r)
            new[i + 1] = (new[i + 1][0] - m[0], new[i + 1][1] - m[1])
        coeffs = new
    return coeffs


# ---------------------------------------------------------------- Hilbert functions of Jacobian rings
def hilbert_function(leads, nvars, top):
    """Number of monomials of each degree 0 .. top not divisible by any leading term."""
    out = [0] * (top + 1)
    for e in itertools.product(range(top + 1), repeat=nvars):
        d = sum(e)
        if d <= top and not any(all(a >= b for a, b in zip(e, l)) for l in leads):
            out[d] += 1
    return out


def jacobian_hilbert_function(terms, nvars, top, p=32003):
    R = FastPolynomials(nvars, "grevlex", p=p)
    f = R.make(terms)
    G = R.groebner([R.make(derivative(f, v)) for v in range(nvars)])
    return hilbert_function([R.lead(g) for g in G], nvars, top)


def fermat_hilbert_function(d, nvars, top):
    """Coefficients of ((1 - t^(d-1)) / (1 - t))^nvars."""
    out = [1] + [0] * top
    for _ in range(nvars):
        new = [0] * (top + 1)
        for i, c in enumerate(out):
            for k in range(d - 1):
                if i + k <= top:
                    new[i + k] += c
        out = new
    return out


# ---------------------------------------------------------------- domains of convergence
def boundary_estimate(log_coeff, r1, N):
    """The largest r2 with |a_jk| r1^j r2^k <= 1 for all j + k = N: an estimate of the boundary radius at |z| = r1.
    log_coeff(j, k) = log |a_jk| or None where the coefficient is 0."""
    best = math.inf                                                  # the logarithm of the radius
    for k in range(1, N + 1):
        j = N - k
        lc = log_coeff(j, k)
        if lc is None:
            continue
        best = min(best, -(lc + j * math.log(r1)) / k)
    return math.exp(best) if best < 700 else math.inf
