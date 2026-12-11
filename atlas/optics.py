"""Tools for stop 36 (optics): kaleidoscopes, the far field of a polygonal opening, Fresnel's amplitudes from the boundary
conditions, films by characteristic matrices, Jones and Mueller matrices, the geometric phase, rays in a drop."""
from __future__ import annotations

import math

import numpy as np


# ---------------------------------------------------------------- mirrors
def images(point, normals, limit=10000, digits=9):
    """All images of a point in mirrors through the origin with the given unit normals (reflect until nothing new)."""
    key = lambda p: tuple(np.round(p, digits) + 0.0)
    seen = {key(point): np.asarray(point, dtype=float)}
    front = [np.asarray(point, dtype=float)]
    while front and len(seen) < limit:
        nxt = []
        for p in front:
            for a in normals:
                q = p - 2 * (p @ a) * a
                if key(q) not in seen:
                    seen[key(q)] = q
                    nxt.append(q)
        front = nxt
    return np.array(list(seen.values()))


def coxeter_mirrors(p, q):
    """Unit normals of three mirrors with angles pi/p, pi/q and pi/2 between them."""
    a1 = np.array([1.0, 0.0, 0.0])
    a2 = np.array([-math.cos(math.pi / p), math.sin(math.pi / p), 0.0])
    y = -math.cos(math.pi / q) / math.sin(math.pi / p)
    a3 = np.array([0.0, y, math.sqrt(1 - y * y)])
    return np.array([a1, a2, a3])


def sorted_distances(X):
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    return np.sort(D[np.triu_indices(len(X), 1)])


# ---------------------------------------------------------------- diffraction by a polygon
def far_field(V, K):
    """F(k) = integral over the convex polygon (corners V counter-clockwise) of exp(-i k.x), for each row k of K, as a
    sum over the sides."""
    K = np.atleast_2d(K)
    out = np.zeros(len(K), dtype=complex)
    n = len(V)
    for i in range(n):
        a, b = V[i], V[(i + 1) % n]
        e = b - a
        L = float(np.linalg.norm(e))
        t = e / L
        nrm = np.array([t[1], -t[0]])                                   # outward for a counter-clockwise polygon
        m = (a + b) / 2
        out += (K @ nrm) * L * np.exp(-1j * (K @ m)) * np.sinc((K @ t) * L / (2 * math.pi))
    return 1j * out / (K ** 2).sum(axis=1)


def far_field_direct(V, K, order=40):
    """The same by Gauss's rule on the triangles from the centre."""
    g, w = np.polynomial.legendre.leggauss(order)
    g, w = (g + 1) / 2, w / 2
    U, W = np.meshgrid(g, g, indexing="ij")
    wu, ww = np.meshgrid(w, w, indexing="ij")
    c = V.mean(axis=0)
    out = np.zeros(len(K), dtype=complex)
    for i in range(len(V)):
        a, b = V[i] - c, V[(i + 1) % len(V)] - c
        P = c + U[..., None] * (a + W[..., None] * (b - a))             # collapsed coordinates, weight u
        wt = wu * ww * U * abs(a[0] * b[1] - a[1] * b[0])
        out += (wt.ravel()[None, :] * np.exp(-1j * (K @ P.reshape(-1, 2).T))).sum(axis=1)
    return out


# ---------------------------------------------------------------- a flat surface and films
def fresnel_by_boundary_conditions(n1, n2, theta):
    """Amplitudes (r_s, t_s, r_p, t_p) of reflection and transmission from medium n1 to n2 at incidence theta, from
    the continuity of the tangential electric and magnetic fields (two linear equations for each polarisation).
    cos of the refracted angle is complex beyond the critical angle."""
    ci = math.cos(theta)
    st = n1 * math.sin(theta) / n2
    ct = np.sqrt(complex(1 - st * st))
    # s: E tangential: 1 + r = t; H tangential: n1 ci (1 - r) = n2 ct t
    rs, ts = np.linalg.solve(np.array([[-1, 1], [n1 * ci, n2 * ct]], dtype=complex), np.array([1, n1 * ci], dtype=complex))
    # p: E tangential: ci (1 - r) = ct t; H tangential: n1 (1 + r) = n2 t
    rp, tp = np.linalg.solve(np.array([[ci, ct], [-n1, n2]], dtype=complex), np.array([ci, n1], dtype=complex))
    return rs, ts, rp, tp, ct


def film_reflectance(n0, layers, ns, wavelength=1.0):
    """Reflected power at normal incidence from films (index, thickness) on a substrate, by characteristic matrices."""
    M = np.eye(2, dtype=complex)
    for n, d in layers:
        ph = 2 * math.pi * n * d / wavelength
        M = M @ np.array([[math.cos(ph), 1j * math.sin(ph) / n], [1j * n * math.sin(ph), math.cos(ph)]])
    B, C = M @ np.array([1, ns], dtype=complex)
    r = (n0 * B - C) / (n0 * B + C)
    return float(abs(r) ** 2)


# ---------------------------------------------------------------- polarisation
def wave_plate(delta, angle):
    """Jones matrix of a retarder: phases -delta/2 and +delta/2 along and across its axis."""
    c, s = math.cos(angle), math.sin(angle)
    R = np.array([[c, -s], [s, c]])
    return R @ np.diag([np.exp(-1j * delta / 2), np.exp(1j * delta / 2)]) @ R.T


def polariser(angle):
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c * c, c * s], [c * s, s * s]], dtype=complex)


PAULI = [np.eye(2), np.array([[1, 0], [0, -1]]), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])]


def mueller(Jm):
    """The 4 by 4 matrix acting on Stokes's vectors (S0, S1, S2, S3): M_ab = trace(sigma_a J sigma_b J*)/2."""
    return np.array([[np.trace(PAULI[a] @ Jm @ PAULI[b] @ Jm.conj().T).real / 2 for b in range(4)] for a in range(4)])


def state_of(s):
    """A Jones vector whose Stokes direction is the unit vector s = (S1, S2, S3)."""
    theta, phi = math.acos(max(-1.0, min(1.0, s[0]))), math.atan2(s[2], s[1])
    return np.array([math.cos(theta / 2), np.exp(1j * phi) * math.sin(theta / 2)])


def loop_phase(states):
    """The argument of <a|b><b|c>...<z|a>."""
    prod = 1.0 + 0j
    for i in range(len(states)):
        prod *= np.vdot(states[i], states[(i + 1) % len(states)])
    return float(np.angle(prod))


# ---------------------------------------------------------------- rays
def drop_angles(n, heights, reflections):
    """For rays entering a round drop at the given heights (0 to 1): the angle in degrees between the incoming ray and
    the returning one after the given number of reflections inside, traced with vectors (Snell's law at entry and
    exit, mirror law inside)."""
    out = []
    for b in heights:
        p = np.array([-math.sqrt(1 - b * b), b])
        d = np.array([1.0, 0.0])
        nrm = p                                                       # outward normal at the entry point
        cos_i = -d @ nrm
        d = d / n + (cos_i / n - math.sqrt(1 - (1 - cos_i ** 2) / n ** 2)) * nrm
        for _ in range(reflections + 1):
            p = p + (-2 * (p @ d)) * d                                # the next point of the circle along the ray
            last = p
            d_in = d
            d = d - 2 * (d @ p) * p                                   # reflected (used unless this is the exit)
        cos_i = d_in @ last
        d_out = n * d_in + (math.sqrt(1 - n * n * (1 - cos_i ** 2)) - n * cos_i) * last
        out.append(math.degrees(math.acos(max(-1.0, min(1.0, -d_out[0])))))
    return np.array(out)
