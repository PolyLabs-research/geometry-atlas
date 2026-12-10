"""Weights of representations of a simple Lie algebra: inner products, Casimir values, duals,
Freudenthal's multiplicity recursion, and which weights live on which quotient group.

Weights are whole-number vectors in the basis of fundamental weights. The inner product is scaled so
that long roots have squared length 2:  (omega_i, omega_k) = (A^-1)[k][i] * d[i] / d_long.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np

from atlas import coxeter
from atlas.lie import Centre, inverse, to_weight, transpose


def coxeter_matrix(A):
    lab = {0: 2, 1: 3, 2: 4, 3: 6}
    n = len(A)
    M = np.full((n, n), 2, dtype=np.int64)
    np.fill_diagonal(M, 1)
    for i in range(n):
        for j in range(i + 1, n):
            M[i, j] = M[j, i] = lab[A[i][j] * A[j][i]]
    return M


class WeightSystem:
    def __init__(self, rs):
        self.rs, self.A, self.n = rs, rs.A, rs.n
        n = self.n
        self.inv = inverse(self.A)
        dl = max(rs.d)
        self.Gw = [[self.inv[k][i] * Fraction(rs.d[i], dl) for k in range(n)] for i in range(n)]
        assert all(self.Gw[i][k] == self.Gw[k][i] for i in range(n) for k in range(n))
        self.posw = [tuple(to_weight(self.A, a)) for a in rs.pos]
        self.rho = (1,) * n
        self.M = coxeter_matrix(self.A)
        self.weyl_order = coxeter.order(self.M)
        self._w0 = self._longest_word()

    def ip(self, x, y):
        return sum(x[i] * y[k] * self.Gw[i][k] for i in range(self.n) for k in range(self.n) if x[i] and y[k])

    def casimir(self, lam):
        return self.ip(lam, lam) + 2 * self.ip(lam, self.rho)

    def reflect(self, v, i):
        c = v[i]
        return tuple(v[j] - c * self.A[i][j] for j in range(self.n))

    def dominant(self, v):
        v = tuple(v)
        while True:
            i = next((j for j in range(self.n) if v[j] < 0), None)
            if i is None:
                return v
            v = self.reflect(v, i)

    def _longest_word(self):
        v, word = self.rho, []
        while True:
            i = next((j for j in range(self.n) if v[j] > 0), None)
            if i is None:
                return word
            v = self.reflect(v, i)
            word.append(i)

    def dual(self, lam):
        v = tuple(lam)
        for i in self._w0:
            v = self.reflect(v, i)
        return tuple(-x for x in v)

    def orbit_size(self, mu):
        zero = [i for i in range(self.n) if mu[i] == 0]
        return self.weyl_order // coxeter.order(self.M[np.ix_(zero, zero)])

    def weights(self, Lam):
        """Freudenthal: {dominant weight: multiplicity} for the representation with highest weight Lam."""
        Lam = tuple(Lam)
        dom, stack = {Lam}, [Lam]
        while stack:
            mu = stack.pop()
            for a in self.posw:
                nu = tuple(x - y for x, y in zip(mu, a))
                if min(nu) >= 0 and nu not in dom:
                    dom.add(nu)
                    stack.append(nu)

        def depth(mu):
            diff = [Lam[i] - mu[i] for i in range(self.n)]
            return sum(diff[i] * self.inv[i][k] for i in range(self.n) for k in range(self.n))

        plus = lambda v: tuple(x + 1 for x in v)
        cL = self.ip(plus(Lam), plus(Lam))
        mult = {Lam: 1}
        for mu in sorted(dom - {Lam}, key=depth):
            s = Fraction(0)
            for a in self.posw:
                nu = mu
                while True:
                    nu = tuple(x + y for x, y in zip(nu, a))
                    m = mult.get(self.dominant(nu))
                    if m is None:
                        break
                    s += m * self.ip(nu, a)
            val = 2 * s / (cL - self.ip(plus(mu), plus(mu)))
            if val.denominator != 1 or val < 0:
                raise RuntimeError("Freudenthal gave a non-whole multiplicity")
            if val:
                mult[mu] = int(val)
            else:
                mult[mu] = 0
        return {mu: m for mu, m in mult.items() if m}


class GroupSide:
    """The centre of the simply connected group (coweights modulo coroots), its subgroups up to diagram
    symmetry, and the pairing with weights: weight lam and centre element x pair to
    sum_ij lam_i (A^-1)[i][j] x_j modulo 1."""

    def __init__(self, A):
        self.A, self.n = A, len(A)
        self.Z = Centre(transpose(A))
        self.P = Centre(A)
        self.inv = inverse(A)

    def trivial_on(self, lam, H):
        for key in H:
            x = self.Z.rep[key]
            val = sum(lam[i] * self.inv[i][j] * x[j] for i in range(self.n) for j in range(self.n))
            if Fraction(val).denominator != 1:
                return False
        return True

    def subgroup_orbits(self):
        """[(representative subgroup, all subgroups in its orbit under diagram symmetries)], by size."""
        left, out = set(self.Z.subgroups()), []
        while left:
            H = min(left, key=lambda h: (len(h), sorted(h)))
            orb = {frozenset(self.Z.act(p, k) for k in H) for p in self.Z.auts}
            left -= orb
            out.append((H, sorted(orb, key=sorted)))
        return sorted(out, key=lambda t: len(t[0]))

    def class_order(self, lam):
        key, k, cur = self.P.key(list(lam)), 1, self.P.key(list(lam))
        while cur != self.P.zero:
            cur = self.P.add(cur, key)
            k += 1
        return k


def group_label(name, d, orbit, centre_order):
    """Same labels as stop 2's compact_groups table."""
    fam, n = name[0], int(name[1:])
    if fam == "A":
        return f"SU({n + 1})" if d == 1 else (f"PSU({n + 1})" if d == n + 1 else f"SU({n + 1})/Z{d}")
    if fam == "B":
        return f"Spin({2 * n + 1})" if d == 1 else f"SO({2 * n + 1})"
    if fam == "C":
        return f"Sp({n})" if d == 1 else f"PSp({n})"
    if fam == "D":
        return {1: f"Spin({2 * n})", 4: f"PSO({2 * n})"}.get(d) or (f"SemiSpin({2 * n})" if orbit == 2 else f"SO({2 * n})")
    return name if d == 1 else f"{name}/Z{d} (adjoint)"
