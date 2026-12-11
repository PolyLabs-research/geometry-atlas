"""Stop 34 build: partial differential equations. Writes data/pde/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import jn_zeros, zeta

from atlas.gentopology import in_order
from atlas.pde import (assemble, boundary_points, burgers_godunov, drum_notes, lowest_notes, on_outer_side, poisson, polygon_slice,
                       radial_wave, richardson, subdivide, surface_triangles, tetrahedron_notes)
from atlas.topology import faces_by_dimension

OUT = Path("data/pde")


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
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    r3, pi = math.sqrt(3), math.pi

    # ---- 1. four drums with exact notes
    drums = {"square": ([[(0, 0), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1)]], 1.0, 4.0, 1 / 4),
             "equilateral triangle": ([[(0, 0), (1, 0), (0.5, r3 / 2)]], r3 / 4, 3.0, 1 / 3),
             "right isosceles triangle": ([[(0, 0), (1, 0), (0, 1)]], 0.5, 2 + math.sqrt(2), 3 / 8),
             "half of the equilateral triangle": ([[(0, 0), (0.5, 0), (0, r3 / 2)]], r3 / 8, 1.5 + r3 / 2, 5 / 12)}
    erow, hrow, wrow = [], [], []
    for name, (tris, A, L, c) in drums.items():
        levels = []
        for k in (40, 80, 160):
            P, T = subdivide(tris, k)
            K, M, area = assemble(P, T)
            levels.append(lowest_notes(K, M, boundary_points(T, len(P)), 6))
        fem, left = richardson(levels)
        exact = drum_notes(name, 700)[:6]
        for i in range(6):
            erow.append({"drum": name, "note": i + 1, "exact": float(exact[i]), "finite_elements_extrapolated": float(fem[i]), "on_the_finest_mesh": float(levels[2][i]),
                         "relative_error": float(abs(fem[i] - exact[i]) / exact[i]), "mesh_area": area, "area": A})
        for t in (0.005, 0.01):
            notes = drum_notes(name, 45 / t)
            trace = float(np.exp(-notes * t).sum())
            formula = A / (4 * pi * t) - L / (8 * math.sqrt(pi * t)) + c
            hrow.append({"drum": name, "t": t, "notes_summed": int(len(notes)), "heat_trace": trace, "area_term": A / (4 * pi * t),
                         "perimeter_term": -L / (8 * math.sqrt(pi * t)), "corner_term": c, "formula": formula, "difference": trace - formula})
        count = int(len(drum_notes(name, 50000.0)))
        two = A * 50000 / (4 * pi) - L * math.sqrt(50000) / (4 * pi)
        wrow.append({"drum": name, "notes_below_50000": count, "area_term_alone": A * 50000 / (4 * pi), "two_terms": two, "relative_difference": (count - two) / two})
    write(erow, OUT / "exact_drums.parquet")
    write(hrow, OUT / "heat_traces.parquet")
    write(wrow, OUT / "weyl_counts.parquet")
    print(f"  drums: largest relative error {max(r['relative_error'] for r in erow):.2e}; heat {[(r['drum'][:6], r['t'], r['difference']) for r in hrow]}; "
          f"Weyl {[(r['drum'][:6], r['notes_below_50000'], round(r['relative_difference'], 4)) for r in wrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3, 4. regular polygons: lowest note and torsion
    j01 = float(jn_zeros(0, 1)[0])
    disc = pi * j01 ** 2
    prow = []
    for n in range(3, 13):
        sid = regular(2, [n, n])
        X = in_order(coordinates(sid, 2)) / 2.0                         # stop 1's corners have edge 2
        X = X - X.mean(axis=0)
        R = float(np.linalg.norm(X, axis=1).max())
        side = float(np.linalg.norm(X[1] - X[0]))
        A = 0.5 * n * R * R * math.sin(2 * pi / n)
        lam, tor, top = [], [], []
        for k in (96, 192, 384):
            P, T = subdivide([polygon_slice(n, R)], k)
            K, M, area = assemble(P, T)
            held = on_outer_side(P, n, R)
            lam.append(lowest_notes(K, M, held, 1)[0])
            u, integral = poisson(K, M, held)
            tor.append(2 * integral * 2 * n)
            top.append(float(u[np.argmin(np.linalg.norm(P, axis=1))]))
        (l1, l_left), (P_, P_left), (umax, _) = richardson(lam), richardson(tor), richardson(top)
        prow.append({"n": n, "stop1_shape": sid, "side": side, "circumradius": R, "area": A, "lowest_note": float(l1), "what_extrapolation_changed": float(l_left),
                     "note_times_area": float(l1 * A), "over_the_disc": float(l1 * A / disc), "excess_times_n_cubed": float((l1 * A / disc - 1) * n ** 3),
                     "torsion_P": float(P_), "what_extrapolation_changed_in_P": float(P_left), "largest_u": float(umax), "P_over_area_squared": float(P_ / A ** 2),
                     "P_times_note_squared": float(P_ * l1 ** 2)})
        print(f"  {n}-gon: lambda_1 = {l1:.7f} (+-{l_left:.1e}), lambda A = {l1 * A:.6f}, excess n^3 = {(l1 * A / disc - 1) * n ** 3:.4f}, P = {P_:.7f}, P/A^2 = {P_ / A ** 2:.6f}, "
              f"P lambda^2 = {P_ * l1 ** 2:.4f} [{time.time() - t0:.0f}s]", flush=True)
    write(prow, OUT / "regular_polygons.parquet")
    log["disc"] = {"j01": j01, "note_times_area": disc, "P_over_area_squared": 1 / (2 * pi), "P_times_note_squared": pi * j01 ** 4 / 2, "four_zeta_3": 4 * float(zeta(3))}
    # the triangle's torsion function against (4/sqrt 3) d1 d2 d3, on the slice
    P, T = subdivide([polygon_slice(3, 1 / r3)], 192)
    K, M, _ = assemble(P, T)
    u, _ = poisson(K, M, on_outer_side(P, 3, 1 / r3))
    h = r3 / 2
    normals = [np.array([math.cos(a), math.sin(a)]) for a in (pi / 3, pi, -pi / 3)]
    dist = [h / 3 - P @ nrm for nrm in normals]
    log["triangle_torsion_function_largest_error"] = float(np.abs(u - 4 / r3 * dist[0] * dist[1] * dist[2]).max())

    # ---- 5. surfaces of the five solids
    srow, trow = [], []
    for name, f in (("tetrahedron", [4, 6, 4]), ("octahedron", [6, 12, 8]), ("cube", [8, 12, 6]), ("icosahedron", [12, 30, 20]), ("dodecahedron", [20, 30, 12])):
        sid = regular(3, f)
        X = coordinates(sid, 3) / 2.0
        X = X - X.mean(axis=0)
        tris = surface_triangles(X, faces_by_dimension(X)[2])
        count = 12 if name == "tetrahedron" else 9
        levels, area = [], None
        for k in (8, 16, 32):
            P, T = subdivide(tris, k)
            K, M, area = assemble(P, T)
            levels.append(lowest_notes(K, M, np.zeros(len(P), dtype=bool), count, shift=-1.0))
        vals, left = richardson(levels)
        srow.append({"solid": name, "stop1_shape": sid, "corners": f[0], "area": area, "points_of_the_finest_mesh": int(len(P)), "notes": [float(v) for v in vals],
                     "first_note_above_0": float(vals[1:4].mean()), "spread_of_the_first_three": float((vals[3] - vals[1]) / vals[1]),
                     "fourth_note_over_first": float(vals[4] / vals[1]), "what_extrapolation_changed": float(left[1:4].max()),
                     "note_times_area": float(vals[1:4].mean() * area), "over_eight_pi": float(vals[1:4].mean() * area / (8 * pi))})
        if name == "tetrahedron":
            exact = tetrahedron_notes(200.0)[:12]
            for i in range(12):
                trow.append({"note": i, "exact": float(exact[i]), "finite_elements_extrapolated": float(vals[i]),
                             "relative_error": float(abs(vals[i] - exact[i]) / exact[i]) if exact[i] else float(abs(vals[i]))})
        print(f"  {name}: area {area:.6f}, notes {[round(float(v), 4) for v in vals[:8]]}, lambda A = {srow[-1]['note_times_area']:.5f} (+-{left[1:4].max() * area:.1e}) [{time.time() - t0:.0f}s]", flush=True)
    write(srow, OUT / "solid_surfaces.parquet")
    write(trow, OUT / "tetrahedron_surface.parquet")
    zrow = []
    for t in (0.01, 0.02):
        notes = tetrahedron_notes(45 / t)
        trace = float(np.exp(-notes * t).sum())
        zrow.append({"t": t, "notes_summed": int(len(notes)), "heat_trace": trace, "area_term": r3 / (4 * pi * t), "formula": r3 / (4 * pi * t) + 0.5, "difference": trace - r3 / (4 * pi * t) - 0.5})
    groups = {}
    for v in tetrahedron_notes(130.0)[1:]:
        groups[round(float(v), 6)] = groups.get(round(float(v), 6), 0) + 1
    log["tetrahedron_groups"] = [[k, v] for k, v in sorted(groups.items())]
    write(zrow, OUT / "tetrahedron_heat_trace.parquet")

    # ---- 6. waves and a shock
    g = lambda r: np.where(r < 1, (1 - r ** 2) ** 2, 0.0)
    vrow = []
    for d in (2, 3):
        num = radial_wave(d, g, [0.5, 1.5, 3.0])
        for t in (0.5, 1.5, 3.0):
            if d == 3:
                exact = t * (1 - t * t) ** 2 if t < 1 else 0.0
            else:
                top = pi / 2 if t <= 1 else math.asin(1 / t)
                exact = quad(lambda p: float(g(np.array(t * math.sin(p)))) * t * math.sin(p), 0, top, epsabs=1e-13)[0]
            vrow.append({"dimensions": d, "t": t, "finite_differences_at_the_centre": num[t], "formula": exact, "difference": num[t] - exact})
    write(vrow, OUT / "waves.parquet")
    god = burgers_godunov(4000, [0.3, 5.0])
    xi = brentq(lambda s: s + 5 * math.sin(pi * s) - 1, 0, 0.25, xtol=1e-15)
    energy = quad(lambda s: math.sin(pi * s) ** 2 * (1 + 5 * pi * math.cos(pi * s)), -xi, xi, epsabs=1e-13)[0]
    brow = [{"quantity": "integral of u^2 at t = 0.3", "godunov": god[0.3][1], "exact": 1.0},
            {"quantity": "largest value at t = 0.3", "godunov": god[0.3][0], "exact": 1.0},
            {"quantity": "largest value at t = 5", "godunov": god[5.0][0], "exact": math.sin(pi * xi)},
            {"quantity": "integral of u^2 at t = 5", "godunov": god[5.0][1], "exact": energy}]
    write(brow, OUT / "burgers.parquet")
    log["burgers"] = {"shock_time": 1 / pi, "foot_of_the_last_surviving_characteristic_at_t_5": xi, "sawtooth_estimate_of_energy_2_over_3_t_squared": 2 / 75}
    print(f"  waves {[(r['dimensions'], r['t'], round(r['finite_differences_at_the_centre'], 6), round(r['formula'], 6)) for r in vrow]}; Burgers {[(r['quantity'], round(r['godunov'], 6), round(r['exact'], 6)) for r in brow]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
