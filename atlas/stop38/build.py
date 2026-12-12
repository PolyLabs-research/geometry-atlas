"""Stop 38 build: geophysics. Writes data/geophysics/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import brentq, minimize_scalar

from atlas.geophysics import MAPS, maclaurin, principal_scales, spherical_areas, surface_potential, tide_height, trace
from atlas.integraleq import solid_faces
from atlas.pde import subdivide
from atlas.potential import solid_quadrature

OUT = Path("data/geophysics")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def main():
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(38)
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    pi = math.pi
    unit = lambda X: (X - X.mean(axis=0)) / np.linalg.norm(X - X.mean(axis=0), axis=1, keepdims=True)

    # ---- 1. rotating fluid bodies
    mrow = []
    for e in (0.1, 0.5, 0.8127, 0.93, 0.99):
        c = math.sqrt(1 - e * e)
        axes = (1.0, 1.0, c)
        lats = [0.0, 0.3, 0.7, 1.1, pi / 2]                             # parametric latitudes
        pts = [(math.cos(t), 0.0, c * math.sin(t)) for t in lats]
        U = [surface_potential(axes, p) for p in pts]
        om2 = 2 * (U[-1] - U[0])
        total = [u + 0.5 * om2 * p[0] ** 2 for u, p in zip(U, pts)]
        mrow.append({"e": e, "short_axis": c, "potential_at_the_equator": U[0], "potential_at_the_pole": U[-1], "omega2_over_pi_G_rho_from_the_potentials": om2 / pi,
                     "maclaurins_formula": maclaurin(e), "difference": om2 / pi - maclaurin(e), "spread_of_the_total_potential_over_its_size": (max(total) - min(total)) / abs(total[0])})
    write(mrow, OUT / "maclaurin.parquet")
    res = minimize_scalar(lambda e: -maclaurin(e), bounds=(0.8, 0.99), method="bounded", options={"xatol": 1e-12})

    def jacobi(b):
        def state(c):
            Ua, Ub, Uc = surface_potential((1.0, b, c), (1.0, 0, 0)), surface_potential((1.0, b, c), (0, b, 0)), surface_potential((1.0, b, c), (0, 0, c))
            om2 = 2 * (Ub - Ua) / (1 - b * b)
            return Uc - Ua - 0.5 * om2, om2
        c = brentq(lambda cc: state(cc)[0], 0.55, 0.62, xtol=1e-12)
        return c, state(c)[1] / pi

    cj, wj = jacobi(0.999)
    cj2, wj2 = jacobi(0.99)
    OMEGA, A, GM = 7.292115e-5, 6378137.0, 3.986004418e14
    m = OMEGA ** 2 * A ** 3 / GM
    eh = brentq(lambda e: maclaurin(e) - (4 / 3) * m * math.sqrt(1 - e * e), 1e-4, 0.5, xtol=1e-14)
    log["figures"] = {"largest_rate_at_e": float(res.x), "largest_omega2_over_pi_G_rho": float(-res.fun), "triaxial_b_0.999": {"short_axis": cj, "omega2_over_pi_G_rho": wj},
                      "triaxial_b_0.99": {"short_axis": cj2, "omega2_over_pi_G_rho": wj2}, "earth_m": m, "uniform_earth_flattening": 1 - math.sqrt(1 - eh * eh),
                      "radau_darwin_flattening": 2.5 * m / (1 + 6.25 * (1 - 1.5 * 0.3307) ** 2), "observed_flattening": 1 / 298.257223563}
    print(f"  Maclaurin {[(r['e'], r['difference'], r['spread_of_the_total_potential_over_its_size']) for r in mrow]}; {log['figures']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. gravity above a buried cube
    X = coordinates(regular(3, [8, 12, 6]), 3) / 2.0
    X = X - X.mean(axis=0)
    faces = solid_faces(X)
    Y, w, _ = solid_quadrature(X, faces, 12)
    pull = lambda x: float(((w[:, None] * (Y - x[None, :])) / np.linalg.norm(Y - x[None, :], axis=1)[:, None] ** 3).sum(axis=0) @ (-x / np.linalg.norm(x)))
    face_dir = X[list(faces[0])].mean(axis=0)
    face_dir /= np.linalg.norm(face_dir)
    corner_dir = X[0] / np.linalg.norm(X[0])
    mu, wm = np.polynomial.legendre.leggauss(16)
    mean3 = 0.0
    for a, wa in zip(mu, wm):
        for k in range(32):
            ph = 2 * pi * (k + 0.5) / 32
            mean3 += wa / 2 / 32 * pull(3.0 * np.array([math.sqrt(1 - a * a) * math.cos(ph), math.sqrt(1 - a * a) * math.sin(ph), a]))
    crow = []
    for dist in (2.0, 3.0, 4.0, 6.0, 8.0):
        crow.append({"distance": dist, "point_mass": 1 / dist ** 2, "above_a_face_over_point_mass_less_1": pull(dist * face_dir) * dist ** 2 - 1,
                     "along_a_diagonal_over_point_mass_less_1": pull(dist * corner_dir) * dist ** 2 - 1})
    by = {r["distance"]: r for r in crow}
    log["cube"] = {"volume": float(w.sum()), "mean_pull_at_distance_3": mean3, "one_ninth": 1 / 9,
                   "exponent_above_a_face_3_to_6": math.log(by[6.0]["above_a_face_over_point_mass_less_1"] / by[3.0]["above_a_face_over_point_mass_less_1"]) / math.log(2),
                   "exponent_along_a_diagonal_3_to_6": math.log(by[6.0]["along_a_diagonal_over_point_mass_less_1"] / by[3.0]["along_a_diagonal_over_point_mass_less_1"]) / math.log(2)}
    write(crow, OUT / "buried_cube.parquet")
    print(f"  cube {log['cube']} {[(r['distance'], r['above_a_face_over_point_mass_less_1'], r['along_a_diagonal_over_point_mass_less_1']) for r in crow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. geodesic grids
    ico = unit(coordinates(regular(3, [12, 30, 20]), 3))
    dod = unit(coordinates(regular(3, [20, 30, 12]), 3))
    tris = [tuple(ico[i] for i in f) for f in solid_faces(ico)]
    grow = []
    for nu in list(range(1, 17)) + [32, 64]:
        P, T = subdivide(tris, nu)
        P = P / np.linalg.norm(P, axis=1, keepdims=True)
        E = np.unique(np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [0, 2]]]), axis=1), axis=0)
        deg = np.bincount(E.ravel(), minlength=len(P))
        ar = spherical_areas(P, T)
        row = {"nu": nu, "corners": int(len(P)), "edges": int(len(E)), "triangles": int(len(T)), "corners_with_five_neighbours": int((deg == 5).sum()),
               "corners_with_six_neighbours": int((deg == 6).sum()), "sum_of_areas_less_4_pi": float(ar.sum() - 4 * pi), "largest_area_over_smallest": float(ar.max() / ar.min())}
        grow.append(row)
        if nu == 1:
            centres = unit(np.array([P[t].mean(axis=0) for t in T]) + 0.0)
            key = lambda Z: sorted(tuple(np.round(z, 9) + 0.0) for z in Z)
            log["nu_1"] = {"corners_are_stop1s_icosahedron": key(P) == key(ico), "face_middles_point_at_stop1s_dodecahedron": key(centres) == key(dod),
                           "largest_cosine_between_a_face_middle_and_a_dodecahedron_corner": float((centres @ dod.T).max(axis=1).min())}
    write(grow, OUT / "geodesic_grids.parquet")
    print(f"  grids {[(r['nu'], r['corners'], r['corners_with_five_neighbours'], round(r['largest_area_over_smallest'], 5)) for r in grow][::3]} {log['nu_1']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. maps
    prow = []
    pts = np.stack([rng.uniform(-pi, pi, 1000), np.radians(rng.uniform(-80, 80, 1000))], axis=1)
    for name, f in MAPS.items():
        sc = np.array([principal_scales(f, lon, lat) for lon, lat in pts])
        lat = pts[:, 1]
        expect = {"Mercator": 1 / np.cos(lat), "stereographic from the south pole": 2 / (1 + np.sin(lat))}.get(name)
        prow.append({"map": name, "largest_ratio_of_the_two_scales_less_1": float((sc[:, 0] / sc[:, 1] - 1).max()), "largest_departure_of_area_scale_from_1": float(np.abs(sc[:, 0] * sc[:, 1] - 1).max()),
                     "largest_departure_from_the_scale_formula": None if expect is None else float(np.abs(sc[:, 0] / expect - 1).max())})
    write(prow, OUT / "maps.parquet")
    worst = 0.0
    for _ in range(1000):
        while True:
            n = rng.normal(size=3)
            n /= np.linalg.norm(n)
            u = np.cross(n, [0, 0, 1.0])
            if np.linalg.norm(u) > 0.2:
                break
        u /= np.linalg.norm(u)
        v = np.cross(n, u)
        if v[2] < 0:
            v = -v
        ang = rng.uniform(0.3, pi - 0.3, 3)                             # on the great circle, in the northern half
        Q = np.cos(ang)[:, None] * u[None, :] + np.sin(ang)[:, None] * v[None, :]
        g = Q[:, :2] / Q[:, 2:3]
        area = abs((g[1, 0] - g[0, 0]) * (g[2, 1] - g[0, 1]) - (g[1, 1] - g[0, 1]) * (g[2, 0] - g[0, 0]))
        worst = max(worst, area / max(np.linalg.norm(g[1] - g[0]), np.linalg.norm(g[2] - g[0]), np.linalg.norm(g[2] - g[1])) ** 2)
    log["gnomonic_largest_departure_from_a_line"] = float(worst)
    print(f"  maps {[(r['map'], r['largest_ratio_of_the_two_scales_less_1'], r['largest_departure_of_area_scale_from_1'], r['largest_departure_from_the_scale_formula']) for r in prow]} gnomonic {worst:.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. the core's shadow
    q, vr = 3480 / 6371, 8.0 / 13.7
    inc = np.linspace(0, pi / 2, 80003)[1:-1]                           # 80,001 rays evenly spaced in the incidence at the core, which crowds take-off angles at grazing
    core = np.array([trace(math.asin(q * math.sin(i)), q, vr)[0] for i in inc])
    fine = core[-2000:]
    mantle = np.array([trace(a, q, vr) for a in np.linspace(math.asin(q) + 1e-12, pi / 2 - 1e-9, 20000)])     # 20,000 rays that miss the core: 100,001 in all
    fold = lambda d: np.where(d <= pi, d, 2 * pi - d)
    even = np.array([trace(a, q, vr) for a in np.linspace(1e-6, pi / 2 - 1e-6, 20001)])
    even_core = fold(even[even[:, 1] == 1, 0])
    arrivals = np.concatenate([fold(core), mantle[:, 0]])
    log["rays_traced"] = int(len(arrivals))
    lo, hi = float(np.degrees(mantle[:, 0].max())), float(np.degrees(min(fold(core).min(), fold(fine).min())))
    srow = [{"quantity": "farthest arrival of rays that miss the core, degrees", "value": lo}, {"quantity": "nearest arrival of rays through the core, degrees", "value": hi},
            {"quantity": "least total angle of a ray through the core, degrees", "value": float(np.degrees(core.min()))},
            {"quantity": "arrivals inside the shadow", "value": float(((np.degrees(arrivals) > lo + 1e-9) & (np.degrees(arrivals) < hi - 1e-9)).sum())},
            {"quantity": "rays that missed the core while aimed at it, or the reverse", "value": float((mantle[:, 1] != 0).sum())},
            {"quantity": "nearest core arrival with 20,001 evenly spaced take-off angles, degrees", "value": float(np.degrees(even_core.min()))}]
    write(srow, OUT / "core_shadow.parquet")
    print(f"  shadow {[(r['quantity'][:30], r['value']) for r in srow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. tides
    trow = []
    for body, mass, dist in (("Moon", 1 / 81.30, 3.844e8), ("Sun", 332946.0, 1.496e11)):
        R = 6.371e6
        first = 1.5 * mass * (R / dist) ** 3 * R
        hs = [tide_height(p, mass, R, dist) for p in np.linspace(0, pi, 20001)]
        trow.append({"body": body, "range_from_the_first_term_m": first, "range_from_the_exact_potential_m": max(hs) - min(hs), "relative_difference": (max(hs) - min(hs)) / first - 1,
                     "high_water_under_the_body_m": hs[0], "high_water_on_the_far_side_m": hs[-1], "low_water_m": min(hs)})
    write(trow, OUT / "tides.parquet")
    print(f"  tides {[(r['body'], r['range_from_the_first_term_m'], r['relative_difference'], r['high_water_under_the_body_m'], r['high_water_on_the_far_side_m']) for r in trow]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
