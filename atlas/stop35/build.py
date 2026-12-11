"""Stop 35 build: potential theory. Writes data/potential/."""
from __future__ import annotations

import json
import math
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import minimize, minimize_scalar

from atlas.funceq import edge_graph
from atlas.gentopology import in_order
from atlas.integraleq import solid_faces, triangle_potential
from atlas.pde import assemble, on_outer_side, polygon_slice, richardson, subdivide
from atlas.potential import (antiprism, coulomb, harmonic_extension, hitting_steps, layers, potential_at, potentials, solid_quadrature,
                             walks_on_spheres)

OUT = Path("data/potential")
SOLIDS = (("tetrahedron", [4, 6, 4]), ("octahedron", [6, 12, 8]), ("cube", [8, 12, 6]), ("icosahedron", [12, 30, 20]), ("dodecahedron", [20, 30, 12]))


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
    rng = np.random.default_rng(35)
    rng2 = np.random.default_rng(3500)
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    stop20 = {r["name"]: r for r in load("data/globalanalysis/graph_spectra.parquet")}
    pi = math.pi

    # ---- 1. resistor networks
    rrow, srow = [], []
    for name, f in SOLIDS:
        sid = regular(3, f)
        A = edge_graph(coordinates(sid, 3))
        V, E = len(A), int(sum(int(x) for row in A for x in row) // 2)
        total, by_dist = Fraction(0), defaultdict(set)
        for j in range(V):
            lay = layers(A, j)
            for i in range(j):
                r = potentials(A, i, j)[i]
                total += r
                by_dist[lay[i]].add(r)
        for d, vals in sorted(by_dist.items()):
            rrow.append({"solid": name, "edges_apart": d, "resistance": str(sorted(vals)[0]), "as_decimal": float(sorted(vals)[0]), "one_value_only": len(vals) == 1})
        lay = layers(A, 0)
        far = max(range(V), key=lambda i: lay[i])
        pot = potentials(A, 0, far)
        scale = pot[0]
        by_layer = defaultdict(set)
        for i in range(V):
            by_layer[lay[i]].add(pot[i] / scale)
        spec = json.loads(stop20[name]["spectrum"])
        srow.append({"solid": name, "stop1_shape": sid, "corners": V, "edges": E, "between_neighbours": str(sorted(by_dist[1])[0]), "corners_less_1_over_edges": str(Fraction(V - 1, E)),
                     "between_farthest_corners": str(scale), "edges_between_farthest_corners": max(lay), "sum_over_all_pairs": str(total), "sum_as_decimal": float(total),
                     "corners_times_sum_of_inverse_stop20_eigenvalues": V * sum(m / lam for lam, m in spec if lam > 1e-9),
                     "mean_steps_to_the_farthest_corner": str(hitting_steps(A, 0, far)), "edges_times_resistance": str(E * scale),
                     "potentials_by_layer": json.dumps([str(sorted(by_layer[d])[0]) for d in sorted(by_layer)]), "one_potential_per_layer": all(len(v) == 1 for v in by_layer.values())})
    write(rrow, OUT / "resistances.parquet")
    write(srow, OUT / "networks.parquet")
    print(f"  networks {[(r['solid'], r['between_neighbours'], r['between_farthest_corners'], r['sum_over_all_pairs'], round(r['corners_times_sum_of_inverse_stop20_eigenvalues'], 9), r['mean_steps_to_the_farthest_corner'], r['potentials_by_layer']) for r in srow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. Brownian motion in the polygons
    stop34 = {r["n"]: r for r in load("data/pde/regular_polygons.parquet")}
    stop25 = {r["n"]: r for r in load("data/integraleq/polygon_capacity.parquet")}
    exp = json.load(open("data/expected/stop-35.json"))["V2"]["middle_half"]
    brow = []
    for n in (3, 4, 6):
        W = 1_000_000
        tm, side_hit, along = walks_on_spheres(n, 1.0, W, rng)
        freq = np.bincount(side_hit, minlength=n) / W
        mid = float((np.abs(along) < 0.25).mean())
        tm2, side2, along2 = walks_on_spheres(n, 1.0, W, rng2)           # a second, independent million with its own generator (not judged)
        mid2 = float((np.abs(along2) < 0.25).mean())
        dep2 = float(np.abs(np.bincount(side2, minlength=n) / W - 1 / n).max() / math.sqrt((1 / n) * (1 - 1 / n) / W))
        brow.append({"n": n, "walks": W, "mean_time_to_leave": float(tm.mean()), "standard_error": float(tm.std() / math.sqrt(W)), "stop34_largest_u": stop34[n]["largest_u"],
                     "side_frequencies": [float(x) for x in freq], "largest_departure_from_1_over_n_in_standard_errors": float(np.abs(freq - 1 / n).max() / math.sqrt((1 / n) * (1 - 1 / n) / W)),
                     "through_the_middle_half": mid, "its_standard_error": math.sqrt(mid * (1 - mid) / W), "from_the_conformal_map": exp[str(n)], "second_million_through_the_middle_half": mid2, "second_million_mean_time": float(tm2.mean()),
                     "second_million_largest_side_departure_in_standard_errors": dep2,
                     "largest_distance_from_the_middle": float(np.abs(along).max())})
    write(brow, OUT / "brownian_exits.parquet")
    grow = []
    for n in range(3, 13):
        R = stop34[n]["circumradius"]
        vals = []
        for k in (96, 192, 384):
            P, T = subdivide([polygon_slice(n, R)], k)
            K, M, _ = assemble(P, T)
            held = on_outer_side(P, n, R)
            u = harmonic_extension(K, held, np.where(held, np.log(np.maximum(np.linalg.norm(P, axis=1), 1e-300)), 0.0))
            vals.append(float(u[np.argmin(np.linalg.norm(P, axis=1))]))
        v, left = richardson(vals)
        c = stop25[n]["conformal_radius"]
        grow.append({"n": n, "circumradius": R, "value_at_the_centre": float(v), "what_extrapolation_changed": float(left), "stop25_conformal_radius": c,
                     "log_of_radius_times_conformal_radius": math.log(R * c), "difference": float(v) - math.log(R * c), "conformal_radius_from_here": math.exp(float(v)) / R})
    write(grow, OUT / "green_at_the_centre.parquet")
    print(f"  Brownian {[(r['n'], round(r['mean_time_to_leave'], 6), round(r['standard_error'], 6), round(r['stop34_largest_u'], 6), round(r['largest_departure_from_1_over_n_in_standard_errors'], 2), round(r['through_the_middle_half'], 5), round(r['from_the_conformal_map'], 5)) for r in brow]}; "
          f"Green largest difference {max(abs(r['difference']) for r in grow):.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. gravity
    vrow = []
    dirs = rng.normal(size=(2000, 3))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    for name, f in SOLIDS:
        sid = regular(3, f)
        X = coordinates(sid, 3) / 2.0
        X = X - X.mean(axis=0)
        faces = solid_faces(X)
        Rc = float(np.linalg.norm(X, axis=1).max())
        Y, w, tris = solid_quadrature(X, faces, 16)
        centre_16 = float((w / np.linalg.norm(Y, axis=1)).sum())        # the rule first used: too coarse for the tetrahedron
        Y, w, tris = solid_quadrature(X, faces, 48)
        vol = float(w.sum())
        centre = float((w / np.linalg.norm(Y, axis=1)).sum())
        inr = float(min(abs(np.linalg.det(np.stack(t))) / np.linalg.norm(np.cross(t[1] - t[0], t[2] - t[0])) for t in tris))
        surface = float(triangle_potential(np.zeros((1, 3)), tris)[0].sum())
        ball = 2 * pi * (3 * vol / (4 * pi)) ** (2 / 3)
        Y8, w8, _ = solid_quadrature(X, faces, 8)
        dev = {}
        for m in (6, 8, 12):
            U = potential_at(m * Rc * dirs, Y8, w8)
            dev[m] = float(np.abs(m * Rc * U / vol - 1).max())
        vrow.append({"solid": name, "stop1_shape": sid, "volume": vol, "inradius": inr, "circumradius": Rc, "potential_at_the_centre": centre, "with_the_16_point_rule_first_used": centre_16,
                     "half_inradius_times_surface_potential": inr / 2 * surface, "difference": centre - inr / 2 * surface, "ball_of_equal_volume": ball, "over_the_ball": centre / ball,
                     "largest_correction_at_6_circumradii": dev[6], "at_8": dev[8], "at_12": dev[12], "fitted_exponent": math.log(dev[6] / dev[12]) / math.log(2)})
        print(f"  {name}: U(0) = {centre:.9f} = {inr / 2 * surface:.9f}; over ball {centre / ball:.6f}; far {dev[6]:.3e} {dev[12]:.3e} exponent {vrow[-1]['fitted_exponent']:.3f} [{time.time() - t0:.0f}s]", flush=True)
    write(vrow, OUT / "gravity.parquet")

    # ---- 4. charges on a sphere
    minima = json.load(open("data/expected/stop-35.json"))["V4"]["recalled_minima"]
    crow = []
    for name, f in SOLIDS:
        sid = regular(3, f)
        P = coordinates(sid, 3)
        P = P - P.mean(axis=0)
        P = P / np.linalg.norm(P, axis=1, keepdims=True)
        energy, tang, H = coulomb(P)
        ev = np.linalg.eigvalsh(H)
        N = len(P)
        crow.append({"solid": name, "stop1_shape": sid, "charges": N, "energy": energy, "least_energy_recalled": minima[str(N)], "energy_less_the_least": energy - minima[str(N)],
                     "largest_force_along_the_sphere": float(np.linalg.norm(tang, axis=1).max()), "zero_directions_on_the_sphere": int((np.abs(ev) < 1e-8).sum()) - N,
                     "negative_directions": int((ev < -1e-8).sum()), "most_negative": float(ev.min()), "smallest_positive": float(ev[ev > 1e-8].min())})
    write(crow, OUT / "charges.parquet")
    res = minimize_scalar(lambda z: coulomb(antiprism(z))[0], bounds=(0.2, 0.9), method="bounded", options={"xatol": 1e-12})
    P = coordinates(regular(3, [20, 30, 12]), 3)
    P = P / np.linalg.norm(P, axis=1, keepdims=True)
    start = P + 0.02 * rng.normal(size=P.shape)

    def on_sphere(v):
        Q = v.reshape(-1, 3)
        return Q / np.linalg.norm(Q, axis=1, keepdims=True)

    def fun(v):
        Q = on_sphere(v)
        D = Q[:, None, :] - Q[None, :, :]
        R = np.linalg.norm(D, axis=2)
        np.fill_diagonal(R, np.inf)
        return float((1 / R).sum() / 2)

    opt = minimize(fun, start.ravel(), method="BFGS", options={"gtol": 1e-10, "maxiter": 5000})
    e_end, tang_end, H_end = coulomb(on_sphere(opt.x))
    log["charges"] = {"antiprism_energy": float(res.fun), "antiprism_height": float(res.x), "descent_from_the_shaken_dodecahedron_ends_at": e_end,
                      "force_left_there": float(np.linalg.norm(tang_end, axis=1).max()), "most_negative_second_order_change_there": float(np.linalg.eigvalsh(H_end).min())}
    print(f"  charges {[(r['solid'], round(r['energy'], 6), round(r['energy_less_the_least'], 6), r['largest_force_along_the_sphere'], r['zero_directions_on_the_sphere'], r['negative_directions'], round(r['most_negative'], 4)) for r in crow]}; {log['charges']}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
