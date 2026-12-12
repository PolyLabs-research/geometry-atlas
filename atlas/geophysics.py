"""Tools for stop 38 (geophysics): the potential on the surface of a uniform ellipsoid by integrating squared chords,
Maclaurin's formula, geodesic grids, map projections, rays through a planet with a core, equilibrium tides."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq


# ---------------------------------------------------------------- rotating fluid bodies
def maclaurin(e):
    """Omega^2/(pi G rho) of Maclaurin's spheroid of eccentricity e."""
    return 2 * math.sqrt(1 - e * e) / e ** 3 * (3 - 2 * e * e) * math.asin(e) - 6 * (1 - e * e) / e ** 2


def surface_potential(axes, x, n_mu=240, n_phi=480):
    """Integral of 1/distance over the uniform ellipsoid with the given semi-axes, at the point x of its surface:
    half the integral over inward directions of the squared chord from x through the body. Directions are taken
    round the inward normal, so the integrand is smooth."""
    S2 = 1.0 / np.asarray(axes, dtype=float) ** 2
    x = np.asarray(x, dtype=float)
    grad = S2 * x
    n = -grad / np.linalg.norm(grad)
    e1 = np.cross(n, [1.0, 0, 0]) if abs(n[0]) < 0.9 else np.cross(n, [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    mu, w = np.polynomial.legendre.leggauss(n_mu)
    mu, w = (mu + 1) / 2, w / 2
    phi = 2 * math.pi * (np.arange(n_phi) + 0.5) / n_phi
    s = np.sqrt(1 - mu ** 2)
    om = mu[:, None, None] * n[None, None, :] + s[:, None, None] * (np.cos(phi)[None, :, None] * e1[None, None, :] + np.sin(phi)[None, :, None] * e2[None, None, :])
    chord = -2 * (om @ grad) / (om ** 2 @ S2)
    return float(0.5 * (w[:, None] * chord ** 2).sum() * 2 * math.pi / n_phi)


# ---------------------------------------------------------------- grids and maps
def spherical_areas(P, T):
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    num = np.abs(np.einsum("ij,ij->i", a, np.cross(b, c)))
    den = 1 + (a * b).sum(1) + (b * c).sum(1) + (c * a).sum(1)
    return 2 * np.arctan2(num, den)


MAPS = {
    "Mercator": lambda lon, lat: (lon, math.log(math.tan(math.pi / 4 + lat / 2))),
    "Lambert cylindrical": lambda lon, lat: (lon, math.sin(lat)),
    "stereographic from the south pole": lambda lon, lat: (2 * math.tan(math.pi / 4 - lat / 2) * math.cos(lon), 2 * math.tan(math.pi / 4 - lat / 2) * math.sin(lon)),
    "plate carree": lambda lon, lat: (lon, lat),
}


def principal_scales(f, lon, lat, h=1e-6):
    """The largest and smallest stretch of the map f at a point, from central differences along east and north."""
    east = (np.array(f(lon + h, lat)) - np.array(f(lon - h, lat))) / (2 * h * math.cos(lat))
    north = (np.array(f(lon, lat + h)) - np.array(f(lon, lat - h))) / (2 * h)
    sv = np.linalg.svd(np.stack([east, north], axis=1), compute_uv=False)
    return float(sv[0]), float(sv[1])


# ---------------------------------------------------------------- rays in a planet with a core
def refract(d, normal, ratio):
    """Snell's law with vectors: d the unit ray, normal the unit normal against the ray, ratio = speed after over
    speed before. None if there is no refracted ray."""
    cos_i = -float(d @ normal)
    k = 1 - ratio ** 2 * (1 - cos_i ** 2)
    if k < 0:
        return None
    return ratio * d + (ratio * cos_i - math.sqrt(k)) * normal


def trace(takeoff, q, speed_ratio):
    """A ray leaving the surface point (1, 0) of the unit circle at the angle `takeoff` from the inward radius, in a
    planet whose core has radius q and speed `speed_ratio` times the mantle's. Returns (angle round the centre at
    which it comes back to the surface, whether it went through the core)."""
    p = np.array([1.0, 0.0])
    d = np.array([-math.cos(takeoff), math.sin(takeoff)])

    def hit(p, d, r):                                                   # nearest forward crossing of the circle of radius r, or None
        b, c = float(p @ d), float(p @ p) - r * r
        disc = b * b - c
        if disc <= 0:
            return None
        for t in (-b - math.sqrt(disc), -b + math.sqrt(disc)):
            if t > 1e-12:
                return p + t * d
        return None

    through = False
    x = hit(p, d, q)
    if x is not None:
        through = True
        d2 = refract(d, x / q, speed_ratio)                             # outward normal of the core is against the ray
        y = hit(x, d2, q)
        d = refract(d2, -y / q, 1 / speed_ratio)
        p = y
    out = hit(p, d, 1.0)
    return math.atan2(out[1], out[0]) % (2 * math.pi), through


# ---------------------------------------------------------------- tides
def tide_height(psi, mass_ratio, radius, distance):
    """Height of the equilibrium tide at the angle psi from the line to a body of the given mass (in planet masses)
    at the given distance, from the body's exact potential less its value and slope at the planet's centre."""
    s = math.sqrt(distance ** 2 + radius ** 2 - 2 * distance * radius * math.cos(psi))
    return mass_ratio * radius ** 2 * (1 / s - 1 / distance - radius * math.cos(psi) / distance ** 2)
