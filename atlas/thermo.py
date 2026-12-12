"""Tools for stop 47 (classical thermodynamics, heat transfer): ideal-gas cycles integrated along their strokes, cycles
in the temperature-entropy plane, heat spreading by Crank-Nicolson, an enthalpy method for a melting front, view
factors between the faces of a convex solid by ray tracing, and van der Waals's gas."""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, fsolve
from scipy.sparse.linalg import splu


# ---------------------------------------------------------------- ideal-gas cycles (pV = T, c_v = 1/(gamma - 1))
def adiabatic(Va, Ta, Vb, gamma):
    """Stroke with no heat: T V^(gamma - 1) fixed; V runs straight from Va to Vb."""
    return (lambda s: Va + s * (Vb - Va), lambda s: Ta * (Va / (Va + s * (Vb - Va))) ** (gamma - 1),
            lambda s: Vb - Va, lambda s: -(gamma - 1) * Ta * Va ** (gamma - 1) * (Va + s * (Vb - Va)) ** (-gamma) * (Vb - Va))


def isochoric(V, Ta, Tb):
    return (lambda s: V, lambda s: Ta + s * (Tb - Ta), lambda s: 0.0, lambda s: Tb - Ta)


def isobaric(p, Va, Vb):
    return (lambda s: Va + s * (Vb - Va), lambda s: p * (Va + s * (Vb - Va)), lambda s: Vb - Va, lambda s: p * (Vb - Va))


def isothermal(T, Va, Vb):
    return (lambda s: Va + s * (Vb - Va), lambda s: T, lambda s: Vb - Va, lambda s: 0.0)


def run_cycle(strokes, gamma):
    """Integrate each stroke: work = int p dV, heat = int (c_v dT + p dV), heat in = int of its positive part,
    and Clausius's int dQ/T. Returns per-stroke rows and the totals."""
    cv = 1.0 / (gamma - 1)
    kw = dict(epsabs=1e-14, epsrel=1e-13, limit=200)
    rows, W, Qin, Qout, clausius = [], 0.0, 0.0, 0.0, 0.0
    for name, (V, T, dV, dT) in strokes:
        dq = lambda s: cv * dT(s) + T(s) / V(s) * dV(s)
        w = quad(lambda s: T(s) / V(s) * dV(s), 0, 1, **kw)[0]
        qp = quad(lambda s: max(dq(s), 0.0), 0, 1, **kw)[0]
        qm = quad(lambda s: min(dq(s), 0.0), 0, 1, **kw)[0]
        c = quad(lambda s: dq(s) / T(s), 0, 1, **kw)[0]
        rows.append({"stroke": name, "V_start": float(V(0)), "T_start": float(T(0)), "V_end": float(V(1)), "T_end": float(T(1)),
                     "work": w, "heat_in": qp, "heat_out": -qm, "heat_over_T": c})
        W, Qin, Qout, clausius = W + w, Qin + qp, Qout - qm, clausius + c
    return rows, {"work": W, "heat_in": Qin, "heat_out": Qout, "efficiency": W / Qin, "clausius": clausius, "first_law_gap": W - (Qin - Qout)}


def ts_cycle(S, T):
    """A closed polygon in the (S, T) plane: work = sum of T dS (trapezium on each side), heat in = the part with dS > 0."""
    S2, T2 = np.roll(S, -1), np.roll(T, -1)
    q = 0.5 * (T + T2) * (S2 - S)
    W, Qin = q.sum(), q[q > 0].sum()
    return W, Qin


# ---------------------------------------------------------------- heat spreading by Crank-Nicolson
def crank_nicolson(K, M, u0, dt, steps, record):
    """u' = -M^-1 K u stepped by Crank-Nicolson; returns {step: u} at the recorded step numbers."""
    lu = splu((M + 0.5 * dt * K).tocsc())
    B = (M - 0.5 * dt * K).tocsr()
    u, out = u0.copy(), {}
    if 0 in record:
        out[0] = u.copy()
    for n in range(1, steps + 1):
        u = lu.solve(B @ u)
        if n in record:
            out[n] = u.copy()
    return out


def spread(M, u, area):
    """The mean of u over the surface and the root-mean-square of u minus it (with the mass matrix)."""
    one = np.ones(len(u))
    mean = float(one @ (M @ u)) / area
    d = u - mean
    return mean, math.sqrt(float(d @ (M @ d)) / area)


# ---------------------------------------------------------------- the Stefan problem
def neumann_lambda(stefan):
    """lambda with lambda exp(lambda^2) erf(lambda) = St / sqrt(pi)."""
    return brentq(lambda l: l * math.exp(l * l) * math.erf(l) - stefan / math.sqrt(math.pi), 1e-9, 5.0, xtol=1e-15, rtol=1e-15)


def stefan_enthalpy(h, length, dt, record_steps, stefan=1.0):
    """One-phase melting on [0, length], cells of size h centred at (i + 1/2) h, explicit in time. Enthalpy per cell
    H = T + phi / St (phi = melted share); solid at T = 0 has H = 0; T = max(H - 1/St, 0). The face x = 0 is held at
    T = 1 (flux 2 (1 - T_0)/h through the half cell). Returns {step: front}, front = h * (sum of melted shares)."""
    L = 1.0 / stefan
    n = int(round(length / h))
    H = np.zeros(n)
    r = dt / (h * h)
    out = {}
    last = max(record_steps)
    for step in range(1, last + 1):
        T = np.maximum(H - L, 0.0)
        flux = np.empty(n + 1)
        flux[0] = 2.0 * (1.0 - T[0])
        flux[1:-1] = T[:-1] - T[1:]
        flux[-1] = 0.0
        H += r * (flux[:-1] - flux[1:])
        if step in record_steps:
            out[step] = float(h * np.clip(H / L, 0.0, 1.0).sum())
    assert H[-1] == 0.0
    return out


# ---------------------------------------------------------------- view factors
def hottel_parallel(X, Y):
    """View factor between two equal, directly opposite rectangles X by Y at distance 1 (Hottel's formula)."""
    a = math.log(math.sqrt((1 + X * X) * (1 + Y * Y) / (1 + X * X + Y * Y)))
    b = X * math.sqrt(1 + Y * Y) * math.atan(X / math.sqrt(1 + Y * Y)) + Y * math.sqrt(1 + X * X) * math.atan(Y / math.sqrt(1 + X * X))
    return 2 / (math.pi * X * Y) * (a + b - X * math.atan(X) - Y * math.atan(Y))


def ordered_faces(X, faces):
    """Each face as its corners in order around it, its outward unit normal and the plane's offset (n . x = c)."""
    centre = X.mean(axis=0)
    out = []
    for f in faces:
        V = X[list(f)]
        c = V.mean(axis=0)
        nrm = (c - centre) / np.linalg.norm(c - centre)
        u = (V[0] - c) / np.linalg.norm(V[0] - c)
        w = np.cross(nrm, u)
        V = V[np.argsort(np.arctan2((V - c) @ w, (V - c) @ u))]
        out.append((V, nrm, float(nrm @ c)))
    return out


def view_factors(F, rays, rng, chunk=200_000):
    """For each face i: rays from uniform points of i, cosine-weighted about the inward normal, counted by the face
    they leave the solid through. Returns the counts matrix (rows = sending face)."""
    N = np.array([f[1] for f in F])
    C = np.array([f[2] for f in F])
    counts = np.zeros((len(F), len(F)), dtype=np.int64)
    for i, (V, n, _) in enumerate(F):
        tri = [(V[0], V[j], V[j + 1]) for j in range(1, len(V) - 1)]
        areas = np.array([0.5 * np.linalg.norm(np.cross(b - a, c - a)) for a, b, c in tri])
        u = (V[1] - V[0]) / np.linalg.norm(V[1] - V[0])
        w = np.cross(n, u)
        done = 0
        while done < rays:
            m = min(chunk, rays - done)
            pick = rng.choice(len(tri), size=m, p=areas / areas.sum())
            r1, r2 = rng.random(m), rng.random(m)
            flip = r1 + r2 > 1
            r1[flip], r2[flip] = 1 - r1[flip], 1 - r2[flip]
            A = np.array([t[0] for t in tri])[pick]
            B = np.array([t[1] for t in tri])[pick]
            Cc = np.array([t[2] for t in tri])[pick]
            P = A + r1[:, None] * (B - A) + r2[:, None] * (Cc - A)
            q1, q2 = rng.random(m), rng.random(m)
            rad, phi = np.sqrt(q1), 2 * math.pi * q2
            D = (rad * np.cos(phi))[:, None] * u + (rad * np.sin(phi))[:, None] * w - np.sqrt(1 - q1)[:, None] * n
            dn = D @ N.T
            with np.errstate(divide="ignore", invalid="ignore"):
                t = (C[None, :] - P @ N.T) / dn
            t[dn <= 0] = np.inf
            hit = np.argmin(t, axis=1)
            counts[i] += np.bincount(hit, minlength=len(F))
            done += m
    return counts


# ---------------------------------------------------------------- van der Waals (reduced: p = 8T/(3V - 1) - 3/V^2)
def vdw_p(V, T):
    return 8 * T / (3 * V - 1) - 3 / V ** 2


def vdw_critical(a, b, R, guess=(4.0, 0.25)):
    """Solve dp/dV = d2p/dV2 = 0 for p = RT/(V - b) - a/V^2, starting from V = guess[0] b, T = guess[1] a/(R b)."""
    def eqs(z):
        V, T = z[0] * b, z[1] * a / (R * b)
        d1 = -R * T / (V - b) ** 2 + 2 * a / V ** 3
        d2 = 2 * R * T / (V - b) ** 3 - 6 * a / V ** 4
        x = z[0]
        # residuals made free of units and multiplied by x^3 (x-1)^2 and x^4 (x-1)^3, so that they do not fade to 0 as V grows
        return [d1 * b ** 3 / a * x ** 3 * (x - 1) ** 2, d2 * b ** 4 / a * x ** 4 * (x - 1) ** 3]
    z = fsolve(eqs, guess, xtol=1e-15)
    V, T = z[0] * b, z[1] * a / (R * b)
    return R * T / (V - b) - a / V ** 2, V, T


def vdw_outer_roots(p, T):
    r = np.roots([3 * p, -(p + 8 * T), 9, -3])
    r = np.sort(r[np.abs(r.imag) < 1e-9].real)
    r = r[r > 1 / 3]
    return r[0], r[-1]


def vdw_spinodal(T):
    r = np.roots([4 * T, -9, 6, -1])
    r = np.sort(r[np.abs(r.imag) < 1e-9].real)
    r = r[r > 1 / 3]
    return vdw_p(r[0], T), vdw_p(r[-1], T)          # the dip (smaller volume, lowest pressure), the bump (highest pressure)


def vdw_maxwell(T):
    """Saturation pressure and the two volumes at reduced temperature T < 1, by equal areas."""
    lo, hi = vdw_spinodal(T)
    def gap(p):
        Vl, Vg = vdw_outer_roots(p, T)
        return (8 * T / 3) * math.log((3 * Vg - 1) / (3 * Vl - 1)) + 3 / Vg - 3 / Vl - p * (Vg - Vl)
    eps = 1e-12 * (hi - lo)
    p = brentq(gap, max(lo, 0.0) + eps, hi - eps, xtol=1e-15, rtol=1e-15)
    Vl, Vg = vdw_outer_roots(p, T)
    return p, Vl, Vg
