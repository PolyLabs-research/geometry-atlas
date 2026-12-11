"""Stop 23 build: relativity and gravitation. The Lorentz group and the sky, Schwarzschild geodesics, curvature of
exact solutions from their metrics, Regge's deficit angles on four-dimensional shapes, Kerr black holes.
Writes data/relativity/."""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import quad
from scipy.linalg import expm, polar
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ellipk

from atlas.quantum import bloch
from atlas.relativity import (ETA, SIGMA, christoffel, curvature, flrw, geodesic, jexp, kerr, kerr_parts, lorentz, metric_jets, null_vector, painleve,
                              plane_wave, random_sl2c, regge, static)

OUT = Path("data/relativity")
PI = math.pi


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    rng = np.random.default_rng(23)
    load = lambda p: pq.read_table(p).to_pylist()
    shapes = load("data/coxeter/shapes.parquet")
    by_name = {s["name"]: s for s in shapes if s["name"]}
    sx, sy, sz = SIGMA[1], SIGMA[2], SIGMA[3]

    # ---- 1. the Lorentz group
    lrow = []
    e_form = e_det = e_hom = e_sign = 0.0
    least_time, closest = math.inf, math.inf
    for _ in range(200):
        A, B = random_sl2c(rng), random_sl2c(rng)
        LA, LB = lorentz(A), lorentz(B)
        e_form = max(e_form, float(np.abs(LA.T @ ETA @ LA - ETA).max()) / float(np.abs(LA).max()) ** 2)
        e_det = max(e_det, abs(np.linalg.det(LA) - 1))
        e_hom = max(e_hom, float(np.abs(LA @ LB - lorentz(A @ B)).max()) / float(np.abs(LA).max() * np.abs(LB).max()))
        e_sign = max(e_sign, float(np.abs(lorentz(-A) - LA).max()))
        least_time, closest = min(least_time, LA[0, 0]), min(closest, float(np.abs(LA - LB).max()))
    lrow.append({"check": "L(A) preserves the Minkowski form, has determinant 1, L(A) L(B) = L(AB), L(-A) = L(A)", "cases": 200,
                 "largest_error": float(max(e_form, e_det, e_hom, e_sign)), "note": f"smallest time-time entry {least_time:.4f}; closest two different random L differ by {closest:.3f}"})
    boost = lambda axis, eta: expm(eta * axis / 2)
    err = 0.0
    for u, v in ((0.1, 0.2), (0.5, 0.5), (0.9, 0.8), (-0.3, 0.7), (0.99, 0.99)):
        L = lorentz(boost(sz, math.atanh(u)) @ boost(sz, math.atanh(v)))
        err = max(err, abs(L[3, 0] / L[0, 0] - (u + v) / (1 + u * v)))
    lrow.append({"check": "boosts along one line: velocities combine as (u + v)/(1 + uv)", "cases": 5, "largest_error": err, "note": ""})
    wrow, err = [], 0.0
    for u, v in ((0.1, 0.1), (0.3, 0.2), (0.5, 0.5), (0.6, 0.8), (0.9, 0.9), (0.99, 0.5), (0.2, 0.95), (0.7, 0.1), (0.99, 0.99), (0.4, 0.6)):
        U, _ = polar(boost(sx, math.atanh(u)) @ boost(sy, math.atanh(v)))
        U = U / np.sqrt(np.linalg.det(U))
        ang = 2 * math.acos(min(1.0, abs(float(np.trace(U).real)) / 2))
        g1, g2 = 1 / math.sqrt(1 - u * u), 1 / math.sqrt(1 - v * v)
        pred = math.acos((g1 + g2) / (1 + g1 * g2))
        err = max(err, abs(ang - pred))
        wrow.append({"u": u, "v": v, "rotation_angle": ang, "predicted": pred, "half_u_v": u * v / 2})
    write(wrow, OUT / "wigner_rotations.parquet")
    U, _ = polar(boost(sx, math.atanh(0.01)) @ boost(sy, math.atanh(0.01)))
    small = 2 * math.acos(min(1.0, abs(float(np.trace(U / np.sqrt(np.linalg.det(U))).real)) / 2))
    lrow.append({"check": "boosts at right angles: a boost and a rotation by e, cos e = (g1 + g2)/(1 + g1 g2)", "cases": 10, "largest_error": err,
                 "note": f"at u = v = 0.01 the angle is {small:.6e}, against uv/2 = 5e-05"})
    err = 0.0
    for _ in range(20):
        th, b = rng.uniform(0, PI), rng.uniform(-0.95, 0.95)
        k = lorentz(boost(sz, math.atanh(b))) @ np.array([1.0, math.sin(th), 0.0, math.cos(th)])
        err = max(err, abs(k[3] / k[0] - (math.cos(th) + b) / (1 + b * math.cos(th))))
    lrow.append({"check": "aberration: cos t' = (cos t + b)/(1 + b cos t) for the boost exp(eta sigma_z / 2)", "cases": 20, "largest_error": err, "note": ""})
    err = 0.0
    for _ in range(20):
        c = rng.normal(size=3)
        c /= np.linalg.norm(c)
        w1 = np.cross(c, rng.normal(size=3))
        w1 /= np.linalg.norm(w1)
        w2 = np.cross(c, w1)
        alpha = rng.uniform(0.2, 1.3)
        s = np.linspace(0, 2 * PI, 60, endpoint=False)
        circle = math.cos(alpha) * c + math.sin(alpha) * (np.cos(s)[:, None] * w1 + np.sin(s)[:, None] * w2)
        img = (lorentz(random_sl2c(rng)) @ np.concatenate([np.ones((60, 1)), circle], axis=1).T).T
        img = img[:, 1:] / img[:, :1]
        err = max(err, float(np.linalg.svd(img - img.mean(axis=0), compute_uv=False)[2]), float(np.abs(np.linalg.norm(img, axis=1) - 1).max()))
    lrow.append({"check": "circles on the sky go to circles (images lie in a plane and on the unit sphere)", "cases": 20, "largest_error": err, "note": ""})
    ico = coordinates(by_name["icosahedron"]["shape"], 3)
    ico = ico / np.linalg.norm(ico, axis=1)[:, None]
    ico = ico @ np.linalg.qr(rng.normal(size=(3, 3)))[0].T                # a generic position, away from the pole of the projection
    stereo = lambda n: (n[:, 0] + 1j * n[:, 1]) / (1 - n[:, 2])
    quads = list(itertools.combinations(range(12), 4))
    cross = lambda z: np.array([(z[a] - z[c]) * (z[b] - z[d]) / ((z[a] - z[d]) * (z[b] - z[c])) for a, b, c, d in quads])
    cr0 = cross(stereo(ico))
    dist = lambda P: np.sort(np.linalg.norm(P[:, None] - P[None], axis=2)[np.triu_indices(12, 1)])
    err, moved = 0.0, math.inf
    for _ in range(20):
        img = (lorentz(random_sl2c(rng)) @ np.concatenate([np.ones((12, 1)), ico], axis=1).T).T
        img = img[:, 1:] / img[:, :1]
        err = max(err, float(np.abs(cross(stereo(img)) - cr0).max() / np.abs(cr0).max()))
        moved = min(moved, float(np.abs(dist(img) - dist(ico)).max()))
    lrow.append({"check": "the 495 cross-ratios of the icosahedron's corners on the sky are kept", "cases": 20, "largest_error": err,
                 "note": f"while the mutual distances change by at least {moved:.3f}"})
    e_null = e_map = e_bloch = 0.0
    for _ in range(200):
        psi = rng.normal(size=2) + 1j * rng.normal(size=2)
        A = random_sl2c(rng)
        k = null_vector(psi)
        e_null = max(e_null, abs(k @ ETA @ k) / k[0] ** 2)
        e_map = max(e_map, float(np.abs(lorentz(A) @ k - null_vector(A @ psi)).max()) / float(np.abs(lorentz(A)).max() * k[0]))
        e_bloch = max(e_bloch, float(np.abs(k[1:] / k[0] - bloch(psi / np.linalg.norm(psi))).max()))
    lrow.append({"check": "psi* sigma psi is null, future-pointing, its direction is stop 22's Bloch vector, and L(A) carries it to that of A psi", "cases": 200,
                 "largest_error": float(max(e_null, e_map, e_bloch)), "note": ""})
    Zero = np.zeros((2, 2))
    alpha_m = [np.block([[Zero, s], [s, Zero]]) for s in SIGMA[1:]]
    beta = np.diag([1, 1, -1, -1]).astype(complex)
    gam = [beta] + [beta @ a for a in alpha_m]
    e_cl = max(float(np.abs(gam[m] @ gam[n] + gam[n] @ gam[m] - 2 * ETA[m, n] * np.eye(4)).max()) for m in range(4) for n in range(4))
    S = [[0.25j * (gam[m] @ gam[n] - gam[n] @ gam[m]) for n in range(4)] for m in range(4)]
    eps = lambda i, j, k: (i - j) * (j - k) * (k - i) / 2
    J = [0.5 * sum(eps(i, j, k) * S[j + 1][k + 1] for j in range(3) for k in range(3)) for i in range(3)]
    K = [S[0][i + 1] for i in range(3)]
    com = lambda a, b: a @ b - b @ a
    e_alg = 0.0
    for i in range(3):
        for j in range(3):
            e_alg = max(e_alg, float(np.abs(com(J[i], J[j]) - 1j * sum(eps(i, j, k) * J[k] for k in range(3))).max()),
                        float(np.abs(com(J[i], K[j]) - 1j * sum(eps(i, j, k) * K[k] for k in range(3))).max()),
                        float(np.abs(com(K[i], K[j]) + 1j * sum(eps(i, j, k) * J[k] for k in range(3))).max()))
    Ap = [(J[i] + 1j * K[i]) / 2 for i in range(3)]
    Am = [(J[i] - 1j * K[i]) / 2 for i in range(3)]
    e_split = max(float(np.abs(com(a, b)).max()) for a in Ap for b in Am)
    cas = [sorted(np.round(np.linalg.eigvals(sum(a @ a for a in X)).real, 10).tolist()) for X in (Ap, Am)]
    lrow.append({"check": "Dirac matrices: Clifford relations; J and K satisfy the Lorentz algebra; (J + iK)/2 and (J - iK)/2 commute", "cases": 1,
                 "largest_error": float(max(e_cl, e_alg, e_split)), "note": f"squares of the two halves have eigenvalues {cas[0]} and {cas[1]}"})
    th = 0.37
    R = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    vec = R[:2, :2]
    plus, crossp = np.diag([1.0, -1.0, 0.0]), np.array([[0, 1.0, 0], [1.0, 0, 0], [0, 0, 0]])
    comp = lambda h: np.array([(h[0, 0] - h[1, 1]) / 2, h[0, 1]])
    ten = np.array([comp(R @ plus @ R.T), comp(R @ crossp @ R.T)]).T
    ang_v = abs(math.atan2(vec[1, 0], vec[0, 0]))
    ang_t = abs(math.atan2(ten[1, 0], ten[0, 0]))
    lrow.append({"check": "a rotation by an angle turns vector polarisations by that angle and tensor polarisations by twice it", "cases": 1,
                 "largest_error": float(max(abs(ang_v - th), abs(ang_t - 2 * th), abs(np.linalg.det(ten) - 1))), "note": f"angle {th}: vector {ang_v:.6f}, tensor {ang_t:.6f}"})
    write(lrow, OUT / "lorentz_checks.parquet")
    log["dirac_halves"] = cas
    log["wigner_angle_at_u_v_0_01"] = small
    log["icosahedron_distances_change_by_at_least"] = moved
    print(f"  Lorentz: {[(l['check'][:38], f'{l['largest_error']:.1e}') for l in lrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. Schwarzschild geodesics
    schw = static(lambda r: 1 - 2 / r)
    f_of = lambda r: 1 - 2 / r
    orow = []
    for rp, factor in ((20.0, 1.15), (40.0, 1.2), (80.0, 1.15), (200.0, 1.25), (600.0, 1.3)):
        uphi = factor * rp ** -1.5
        ut = math.sqrt((1 + rp * rp * uphi * uphi) / f_of(rp))
        e_n = factor ** 2 - 1
        period = 2 * PI * (rp / (1 - e_n)) ** 1.5
        sol = geodesic(schw, [0.0, rp, PI / 2, 0.0], [ut, 0.0, 0.0, uphi], 1.8 * period,
                       events=[lambda s, y: y[5]])
        ev = [(s, y) for s, y in zip(sol.t_events[0], sol.y_events[0]) if s > 0.05 * period]

        def polish(y):                                                # a last linear step onto u^r = 0
            g, dg, _ = metric_jets(schw, y[:4])
            acc = -np.einsum("abc,b,c->a", christoffel(g, dg)[0], y[4:], y[4:])
            ds = -y[5] / acc[1]
            return y[:4] + y[4:] * ds

        apo, peri = polish(ev[0][1]), polish(ev[1][1])
        rmin, rmax = peri[1], apo[1]
        p, e = 2 * rmin * rmax / (rmin + rmax), (rmax - rmin) / (rmax + rmin)
        advance = peri[3] - 2 * PI
        exact = 4 * ellipk(4 * e / (p - 6 + 2 * e)) / math.sqrt(1 - (6 - 2 * e) / p) - 2 * PI
        second = (6 * PI / p) * (1 + (18 + e * e) / (4 * p))
        orow.append({"closest_approach": rp, "speed_factor": factor, "p": p, "e": e, "start_error": abs(rmin - rp), "advance_per_orbit": advance, "elliptic_formula": exact,
                     "difference": abs(advance - exact), "second_order_formula": second, "relative_gap_to_second_order": abs(exact / second - 1), "thirty_over_p_squared": 30 / p ** 2,
                     "first_order_6_pi_over_p": 6 * PI / p})
    write(orow, OUT / "orbits.parquet")
    c = {"GM": 1476.625, "a": 5.7909e10, "e": 0.20563, "P": 87.969, "century": 36525.0}
    p_m = c["a"] * (1 - c["e"] ** 2) / c["GM"]
    adv = 4 * ellipk(4 * c["e"] / (p_m - 6 + 2 * c["e"])) / math.sqrt(1 - (6 - 2 * c["e"]) / p_m) - 2 * PI
    arcsec = 180 * 3600 / PI
    mercury = adv * c["century"] / c["P"] * arcsec

    def bending(b):
        roots = np.sort(np.roots([2.0, -1.0, 0.0, 1 / b ** 2]).real)   # 2 u^3 - u^2 + 1/b^2 = 2 (u - u2)(u - u0)(u - u1)
        u2, u0, u1 = roots
        # with u = u0 (1 - s^2): du / sqrt(2 (u - u2)(u0 - u)(u1 - u)) = sqrt(2 u0) ds / sqrt((u - u2)(u1 - u))
        val = quad(lambda s: math.sqrt(2 * u0) / math.sqrt((u1 - u0 * (1 - s * s)) * (u0 * (1 - s * s) - u2)), 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
        return 2 * val - PI

    def bending_by_ray(b):
        r0 = 2000.0 * b
        fr = f_of(r0)
        y0 = [0.0, r0, PI / 2, 0.0]
        u0 = [1 / fr, -math.sqrt(1 - fr * b * b / r0 ** 2), 0.0, b / r0 ** 2]
        out = lambda s, y: y[1] - r0
        out.terminal, out.direction = True, 1
        sol = geodesic(schw, y0, u0, 6 * r0, events=[out])
        y = sol.y_events[0][0]
        ang = lambda y: math.atan2(y[5] * math.sin(y[3]) + y[1] * y[7] * math.cos(y[3]), y[5] * math.cos(y[3]) - y[1] * y[7] * math.sin(y[3]))
        d = ang(y) - ang(np.array(y0 + u0))
        return abs((d + PI) % (2 * PI) - PI)

    brow = []
    for b in (20, 50, 100, 1000, 10000, 100000):
        d = bending(float(b))
        ray = bending_by_ray(float(b)) if b <= 100 else None
        brow.append({"impact_parameter": float(b), "deflection": d, "deflection_times_b_over_4": d * b / 4, "second_order": 1 + (15 * PI / 16) / b,
                     "gap": abs(d * b / 4 - 1 - (15 * PI / 16) / b), "twenty_over_b_squared": 20 / b ** 2, "by_integrating_the_ray": ray,
                     "relative_difference": abs(ray / d - 1) if ray is not None else None})
    write(brow, OUT / "light_bending.parquet")
    sun = bending(6.957e8 / c["GM"]) * arcsec
    write([{"quantity": "advance of Mercury's perihelion, seconds of arc per century", "value": mercury, "first_order": 6 * PI / p_m * c["century"] / c["P"] * arcsec, "constants": json.dumps(c)},
           {"quantity": "bending of light at the Sun's edge, seconds of arc", "value": sun, "first_order": 4 * c["GM"] / 6.957e8 * arcsec, "constants": json.dumps({"GM": c["GM"], "R": 6.957e8})}],
          OUT / "solar_system.parquet")

    def f_and_slope(r):
        g, dg, _ = metric_jets(schw, [0.0, r, PI / 2, 0.0])
        return -g[0, 0], -dg[0, 0, 1]

    def L2(r):
        f, fp = f_and_slope(r)
        return r ** 3 * fp / (2 * f - r * fp)

    def E2(r):
        f, _ = f_and_slope(r)
        return f * (1 + L2(r) / r ** 2)

    r_light = brentq(lambda r: f_and_slope(r)[1] / r ** 2 - 2 * f_and_slope(r)[0] / r ** 3, 2.5, 5.0, xtol=1e-14)
    isco = minimize_scalar(L2, bounds=(3.5, 12.0), method="bounded", options={"xatol": 1e-12}).x
    r_bound = brentq(lambda r: E2(r) - 1, 3.2, 5.5, xtol=1e-14)
    b_crit = r_light / math.sqrt(f_and_slope(r_light)[0])
    fate = {}
    for sign in (-1, 1):
        b = b_crit * (1 + sign * 1e-3)
        r0 = 1000.0
        fr = f_of(r0)
        fall = lambda s, y: y[1] - 2.05
        fall.terminal, fall.direction = True, -1
        away = lambda s, y: y[1] - r0
        away.terminal, away.direction = True, 1
        sol = geodesic(schw, [0.0, r0, PI / 2, 0.0], [1 / fr, -math.sqrt(1 - fr * b * b / r0 ** 2), 0.0, b / r0 ** 2], 20000.0, events=[fall, away])
        fate[sign] = "falls in" if len(sol.t_events[0]) else "escapes" if len(sol.t_events[1]) else "undecided"
    write([{"orbit": "circle of light", "radius": r_light, "energy": None, "angular_momentum": None, "impact_parameter": b_crit},
           {"orbit": "innermost stable circular orbit", "radius": isco, "energy": math.sqrt(E2(isco)), "angular_momentum": math.sqrt(L2(isco)), "impact_parameter": None},
           {"orbit": "circular orbit with energy 1", "radius": r_bound, "energy": math.sqrt(E2(r_bound)), "angular_momentum": math.sqrt(L2(r_bound)), "impact_parameter": None}],
          OUT / "special_orbits.parquet")
    log["rays_near_the_critical_impact_parameter"] = {"0.1% below": fate[-1], "0.1% above": fate[1]}
    krow = []
    for r in (8.0, 10.0, 20.0, 100.0):
        f, _ = f_and_slope(r)
        Lr, Er = math.sqrt(L2(r)), math.sqrt(E2(r))
        once = lambda s, y: y[3] - 2 * PI
        once.terminal, once.direction = True, 1
        sol = geodesic(schw, [0.0, r, PI / 2, 0.0], [Er / f, 0.0, 0.0, Lr / r ** 2], 3 * 2 * PI * r ** 1.5, events=[once])
        y, s = sol.y_events[0][0], sol.t_events[0][0]
        ds = (2 * PI - y[3]) / y[7]
        T, tau = y[0] + y[4] * ds, s + ds
        w = 2 * PI / T
        krow.append({"radius": r, "angular_velocity_squared_times_r_cubed": w * w * r ** 3, "proper_time_over_coordinate_time": tau / T, "sqrt_1_minus_3_over_r": math.sqrt(1 - 3 / r),
                     "largest_change_of_radius": float(np.abs(sol.y[1] - r).max())})
    write(krow, OUT / "circular_orbits.parquet")
    frow = []
    for r0 in (10.0, 2.0001):
        stop = lambda s, y: y[1] - 1e-4
        stop.terminal, stop.direction = True, -1
        sol = geodesic(painleve, [0.0, r0, PI / 2, 0.0], [1 / math.sqrt(1 - 2 / r0), 0.0, 0.0, 0.0], 100.0, events=[stop])
        frow.append({"from_rest_at": r0, "proper_time_to_r_0_0001": float(sol.t_events[0][0]), "pi_r_to_three_halves_over_2_sqrt_2": PI * r0 ** 1.5 / (2 * math.sqrt(2)),
                     "crossed_the_horizon": bool(sol.y[1].min() < 2.0)})
    write(frow, OUT / "free_fall.parquet")
    print(f"  orbits: {[(round(o['p'], 2), round(o['e'], 3), f'{o['difference']:.1e}') for o in orow]}; Mercury {mercury:.3f}, Sun {sun:.4f}; light circle {r_light:.6f}, "
          f"ISCO {isco:.6f}, bound {r_bound:.6f}; rays {fate}; Kepler {[round(k['angular_velocity_squared_times_r_cubed'], 10) for k in krow]}; "
          f"fall {[round(f['proper_time_to_r_0_0001'], 5) for f in frow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. curvature of exact solutions
    a_k, Q, ell, lam, H = 0.6, 0.5, 5.0, 0.01, 0.7
    wave = lambda sign: plane_wave(lambda u, x, y: (x * x + sign * y * y) * (u * u + 1))
    sphere_pt = lambda lo, hi: [rng.uniform(-1, 1), rng.uniform(lo, hi), rng.uniform(0.3, 2.8), rng.uniform(0, 6)]
    flat_pt = lambda: list(rng.uniform(-1, 1, size=4))
    cosmic_pt = lambda: [rng.uniform(0.5, 3.0), rng.uniform(0.2, 0.8), rng.uniform(0.3, 2.8), rng.uniform(0, 6)]
    cases = [("Schwarzschild", schw, lambda: sphere_pt(2.5, 20), lambda x: 48 / x[1] ** 6, 0.0),
             ("Schwarzschild (Painleve-Gullstrand)", painleve, lambda: sphere_pt(0.5, 20), lambda x: 48 / x[1] ** 6, 0.0),
             ("Kerr", kerr(a_k), lambda: sphere_pt(2.5, 20),
              lambda x: 48 * (x[1] ** 6 - 15 * a_k ** 2 * x[1] ** 4 * math.cos(x[2]) ** 2 + 15 * a_k ** 4 * x[1] ** 2 * math.cos(x[2]) ** 4 - a_k ** 6 * math.cos(x[2]) ** 6)
              / (x[1] ** 2 + a_k ** 2 * math.cos(x[2]) ** 2) ** 6, 0.0),
             ("plane wave, x^2 - y^2", wave(-1), flat_pt, lambda x: 0.0, 0.0),
             ("plane wave, x^2 + y^2", wave(1), flat_pt, None, None),
             ("empty expanding universe", flrw(lambda t: t, -1.0), cosmic_pt, lambda x: 0.0, 0.0),
             ("Reissner-Nordstrom", static(lambda r: 1 - 2 / r + Q * Q / (r * r)), lambda: sphere_pt(2.5, 20),
              lambda x: 48 / x[1] ** 6 - 96 * Q * Q / x[1] ** 7 + 56 * Q ** 4 / x[1] ** 8, None),
             ("de Sitter", static(lambda r: 1 - r * r / ell ** 2), lambda: sphere_pt(0.5, 4), lambda x: 24 / ell ** 4, 3 / ell ** 2),
             ("anti-de Sitter", static(lambda r: 1 + r * r / ell ** 2), lambda: sphere_pt(0.5, 4), lambda x: 24 / ell ** 4, -3 / ell ** 2),
             ("Schwarzschild-de Sitter", static(lambda r: 1 - 2 / r - lam * r * r / 3), lambda: sphere_pt(3, 10), None, lam)]
    crow = []
    for name, metric, point, kform, einstein in cases:
        e_ric = e_k = e_const = e_rn = 0.0
        scalar, riem, wave_ratio = 0.0, 0.0, None
        for _ in range(20):
            x = point()
            cv = curvature(metric, x)
            scale = max(1.0, float(np.abs(cv["riemann"]).max()))
            riem = max(riem, float(np.abs(cv["riemann"]).max()))
            scalar = max(scalar, abs(cv["scalar"]))
            if einstein is not None:
                e_ric = max(e_ric, float(np.abs(cv["ricci"] - einstein * cv["g"]).max()) / max(1.0, float(np.abs(cv["g"]).max())) / scale)
            if kform is not None:
                target = kform(x)
                e_k = max(e_k, abs(cv["kretschmann"] - target) / max(abs(target), 1e-30) if target else abs(cv["kretschmann"]))
            if name in ("de Sitter", "anti-de Sitter"):
                Kc = einstein / 3
                g = cv["g"]
                const = Kc * (np.einsum("ac,bd->abcd", g, g) - np.einsum("ad,bc->abcd", g, g))
                e_const = max(e_const, float(np.abs(cv["riemann_low"] - const).max() / np.abs(const).max()))
            if name == "Reissner-Nordstrom":
                e_rn = max(e_rn, float(np.abs(cv["einstein_mixed"] - np.diag([-1, -1, 1, 1]) * Q * Q / x[1] ** 4).max()) * x[1] ** 4 / (Q * Q))
            if name.startswith("plane wave, x^2 + y^2"):
                wave_ratio = cv["ricci"][0, 0] / (2 * (x[0] ** 2 + 1))   # R_uu over half the Laplacian of the profile
        crow.append({"metric": name, "points": 20, "largest_riemann_entry": riem, "largest_scalar_curvature": scalar,
                     "einstein_constant_tested": einstein, "ricci_error": e_ric if einstein is not None else None,
                     "squared_riemann_error": e_k if kform is not None else None, "constant_curvature_error": e_const if name in ("de Sitter", "anti-de Sitter") else None,
                     "einstein_tensor_error": e_rn if name == "Reissner-Nordstrom" else None, "ricci_uu_over_half_laplacian": wave_ratio})
    write(crow, OUT / "curvature.parquet")
    urow = []
    for name, scale_fn, want in (("t^(2/3)", lambda t: t ** (2 / 3), 0.0), ("t^(1/2)", lambda t: t ** 0.5, 1 / 3), ("exp(Ht)", lambda t: jexp(H * t), -1.0)):
        ratios, off = [], 0.0
        for _ in range(20):
            cv = curvature(flrw(scale_fn, 0.0), cosmic_pt())
            G = cv["einstein_mixed"]
            ratios.append(-G[1, 1] / G[0, 0])
            off = max(off, float(np.abs(G - np.diag(np.diag(G))).max()), abs(G[1, 1] - G[2, 2]), abs(G[1, 1] - G[3, 3]))
        urow.append({"scale_factor": name, "pressure_over_density": float(np.mean(ratios)), "spread": float(np.ptp(ratios)), "expected": want, "isotropy_error": off})
    write(urow, OUT / "universes.parquet")
    age = lambda om, orad, ol: quad(lambda a: 1 / (a * math.sqrt(om / a ** 3 + orad / a ** 4 + ol)), 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
    write([{"universe": "matter only", "age_times_H0": age(1, 0, 0), "expected": 2 / 3}, {"universe": "radiation only", "age_times_H0": age(0, 1, 0), "expected": 0.5},
           {"universe": "0.3 matter + 0.7 constant", "age_times_H0": age(0.3, 0, 0.7), "expected": 0.9641}], OUT / "ages.parquet")
    s4 = next(r for r in load("data/diffgeo/symmetric_spaces.parquet") if r["space"].startswith("S^4"))
    log["stop21_ricci_over_curvature_on_the_4_sphere"] = 0.5 / s4["largest_curvature"]
    print(f"  curvature: {[(c['metric'], None if c['ricci_error'] is None else f'{c['ricci_error']:.0e}', None if c['squared_riemann_error'] is None else f'{c['squared_riemann_error']:.0e}') for c in crow]}; "
          f"universes {[(u['scale_factor'], round(u['pressure_over_density'], 9)) for u in urow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Regge's deficit angles on four-dimensional shapes
    have = {t["shape"] for t in load("data/topology/polytope_surfaces.parquet") if t["dim"] == 4}
    grow = []
    for s in shapes:
        if s["dim"] != 4 or s["shape"] not in have:
            continue
        t1 = time.time()
        r = regge(coordinates(s["shape"], 4))
        action = float((r["lengths"] * r["deficits"]).sum())
        rho = (r["volume"] / (2 * PI ** 2)) ** (1 / 3)
        grow.append({"shape": s["shape"], "name": s["name"], "regular": s["regular"], "edges": r["edges"], "cells": r["cells"], "stop1_f_vector": s["f_vector"],
                     "cells_round_an_edge": r["cells_round_an_edge"], "smallest_deficit": float(r["deficits"].min()), "largest_deficit": float(r["deficits"].max()),
                     "action": action, "volume": r["volume"], "radius_of_equal_volume": rho, "action_over_round_sphere": action / (6 * PI ** 2 * rho),
                     "seconds": round(time.time() - t1, 1)})
    write(grow, OUT / "regge.parquet")
    print(f"  Regge: {len(grow)} shapes, smallest deficit {min(g['smallest_deficit'] for g in grow):.4f}; regular "
          f"{[(g['name'], round(g['action_over_round_sphere'], 4)) for g in grow if g['regular']]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Kerr black holes
    area_of = lambda M, Jm: 8 * PI * (M * M + math.sqrt(M ** 4 - Jm * Jm))
    gx, gw = np.polynomial.legendre.leggauss(200)
    hrow = []
    for a in (0.0, 0.3, 0.6, 0.9, 0.99, 1.0):
        rp = 1 + math.sqrt(1 - a * a)
        ths = (gx + 1) * PI / 2
        parts = [kerr_parts(rp, t, a) for t in ths]
        area = 2 * PI * float(sum(w * math.sqrt(p[2] * p[3]) for w, p in zip(gw * PI / 2, parts)))
        omegas = [-p[1] / p[3] for p in parts]
        kappa = math.sqrt(1 - a * a) / (2 * rp)
        row = {"a": a, "horizon_radius": rp, "area_from_the_metric": area, "eight_pi_r_plus": 8 * PI * rp, "angular_velocity_from_the_metric": float(np.mean(omegas)),
               "spread_over_latitude": float(np.ptp(omegas)), "a_over_2_r_plus": a / (2 * rp), "surface_gravity": kappa,
               "irreducible_mass": math.sqrt(area / (16 * PI)), "smarr_error": abs(kappa * area / (4 * PI) + 2 * float(np.mean(omegas)) * a - 1)}
        if a < 1:
            h = 1e-5
            dA_dM = (area_of(1 + h, a) - area_of(1 - h, a)) / (2 * h)
            dA_dJ = (area_of(1, a + h) - area_of(1, a - h)) / (2 * h)
            row["kappa_over_8_pi_from_differences"], row["angular_velocity_from_differences"] = 1 / dA_dM, -dA_dJ / dA_dM
        else:
            row["kappa_over_8_pi_from_differences"], row["angular_velocity_from_differences"] = None, None
        hrow.append(row)
    write(hrow, OUT / "kerr_holes.parquet")
    slope = (f_of(2 + 1e-6) - f_of(2 - 1e-6)) / 2e-6
    log["schwarzschild"] = {"half_slope_of_f_at_the_horizon": slope / 2, "temperature": slope / 2 / (2 * PI), "one_over_8_pi": 1 / (8 * PI),
                            "entropy_quarter_area": area_of(1, 0) / 4, "four_pi": 4 * PI}
    print(f"  Kerr: {[(h['a'], round(h['area_from_the_metric'] / (8 * PI * h['horizon_radius']), 12), round(h['angular_velocity_from_the_metric'], 6)) for h in hrow]} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
