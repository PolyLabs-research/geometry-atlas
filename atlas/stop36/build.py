"""Stop 36 build: optics and electromagnetic theory. Writes data/optics/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import brentq, minimize_scalar
from scipy.special import jn_zeros, jnp_zeros

from atlas.gentopology import in_order
from atlas.integraleq import solid_faces
from atlas.optics import (coxeter_mirrors, drop_angles, far_field, far_field_direct, film_reflectance, fresnel_by_boundary_conditions, images, loop_phase,
                          mueller, polariser, sorted_distances, state_of, wave_plate)
from atlas.pde import assemble, lowest_notes, richardson, subdivide

OUT = Path("data/optics")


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
    rng = np.random.default_rng(36)
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    by_name = {s["name"]: s for s in shapes.values() if s["name"]}
    pi = math.pi

    # ---- 1. kaleidoscopes
    krow = []
    for n in range(2, 13):
        normals = np.array([[0.0, 1.0], [math.sin(pi / n), -math.cos(pi / n)]])
        krow.append({"mirrors": 2, "angles": f"pi/{n}", "images_with_the_point_itself": int(len(images(np.array([math.cos(0.3 * pi / n), math.sin(0.3 * pi / n)]), normals))),
                     "stop1_shape": None, "stop1_name": None, "largest_difference_of_distances": None, "circumradius_for_edge_1": None, "stop1_circumradius": None})
    for (p, q), name in (((3, 3), "truncated octahedron"), ((4, 3), "truncated cuboctahedron"), ((5, 3), "truncated icosidodecahedron")):
        A = coxeter_mirrors(p, q)
        generic = images(np.linalg.solve(A, np.array([0.7, 1.1, 1.6])), A)
        v = np.linalg.solve(A, np.ones(3))                              # distance 1 from each mirror: edges of length 2
        orbit = images(v, A)
        s = by_name[name]
        X = coordinates(s["shape"], 3)
        d1, d2 = sorted_distances(orbit) / 2, sorted_distances(X) / 2
        krow.append({"mirrors": 3, "angles": f"pi/{p}, pi/{q}, pi/2", "images_with_the_point_itself": int(len(generic)), "stop1_shape": s["shape"], "stop1_name": name,
                     "largest_difference_of_distances": float(np.abs(d1 - d2).max()) if len(d1) == len(d2) else float("nan"),
                     "circumradius_for_edge_1": float(np.linalg.norm(v) / 2), "stop1_circumradius": float(s["circumradius"])})
    write(krow, OUT / "kaleidoscopes.parquet")
    d = rng.normal(size=(1000, 3))
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    back = d.copy()
    for a in np.eye(3):
        back = back - 2 * (back @ a)[:, None] * a[None, :]
    log["corner_reflector_largest_error"] = float(np.abs(back + d).max())
    print(f"  kaleidoscopes {[(r['angles'], r['images_with_the_point_itself'], r['largest_difference_of_distances'], r['circumradius_for_edge_1']) for r in krow[9:]]} corner {log['corner_reflector_largest_error']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. diffraction by the regular polygons
    polys = {}
    for n in range(3, 13):
        V = in_order(coordinates(regular(2, [n, n]), 2))
        V = V - V.mean(axis=0)
        polys[n] = V / np.linalg.norm(V, axis=1).max()
    drow = []
    for n, V in polys.items():
        area = 0.5 * n * math.sin(2 * pi / n)
        K = rng.normal(size=(50, 2))
        K = K / np.linalg.norm(K, axis=1, keepdims=True) * rng.uniform(1, 30, 50)[:, None]
        F = far_field(V, K)
        direct = far_field_direct(V, K)
        rot = lambda a: np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
        I = np.abs(F) ** 2
        turn = np.abs(np.abs(far_field(V, K @ rot(2 * pi / n).T)) ** 2 - I).max()
        flip = np.abs(np.abs(far_field(V, -K)) ** 2 - I).max()
        half = np.abs(np.abs(far_field(V, K @ rot(pi / n).T)) ** 2 - I).max()
        e = V[1] - V[0]
        normal = np.array([e[1], -e[0]]) / np.linalg.norm(e)
        corner = V[0] / np.linalg.norm(V[0])
        env, comp = {}, {}
        k1, k2 = np.linspace(50, 100, 20001), np.linspace(100, 200, 40001)
        for label, u in (("normal", normal), ("corner", corner)):
            i1, i2 = np.abs(far_field(V, k1[:, None] * u[None, :])) ** 2, np.abs(far_field(V, k2[:, None] * u[None, :])) ** 2
            env[label] = math.log(i2.max() / i1.max()) / math.log(2)
            power = 4 if (label == "corner" and n % 2 == 0) else 2      # amendment 1: the intensity times the power it is said to fall with
            comp[label] = (power, float((i1 * k1 ** power).max()), float((i2 * k2 ** power).max()))
        zero, depth = {}, {}
        for label, u in (("normal", normal), ("corner", corner)):       # the first minimum of |F| on the line (a zero if F vanishes there)
            rr = np.arange(0.5, 12, 0.002)
            mag = np.abs(far_field(V, rr[:, None] * u[None, :]))
            j = next((i for i in range(1, len(rr) - 1) if mag[i] <= mag[i - 1] and mag[i] <= mag[i + 1]), None)
            zero[label], depth[label] = None, None                      # |F| may fall without a minimum (odd n along a normal)
            if j is not None:
                res = minimize_scalar(lambda r: abs(far_field(V, (r * u)[None, :])[0]), bounds=(rr[j - 1], rr[j + 1]), method="bounded", options={"xatol": 1e-13})
                zero[label], depth[label] = float(res.x), float(res.fun)
                re = lambda r: float(far_field(V, (r * u)[None, :])[0].real)
                if n % 2 == 0 and re(rr[j - 1]) * re(rr[j + 1]) < 0:    # F is real here and changes sign: a plain zero, found exactly
                    zero[label] = float(brentq(re, rr[j - 1], rr[j + 1], xtol=1e-14))
                    depth[label] = float(abs(far_field(V, (zero[label] * u)[None, :])[0]))
        drow.append({"n": n, "area": area, "F_at_0_by_the_direct_integral": float(far_field_direct(V, np.zeros((1, 2)))[0].real),
                     "largest_difference_of_the_two_ways": float(np.abs(F - direct).max()), "change_under_a_turn_of_2pi_over_n": float(turn), "change_under_k_to_minus_k": float(flip),
                     "change_under_a_turn_of_pi_over_n": float(half), "largest_intensity_among_the_samples": float(I.max()),
                     "decay_along_a_normal": env["normal"], "decay_through_a_corner": env["corner"],
                     "power_along_a_normal": comp["normal"][0], "largest_intensity_times_power_50_to_100_normal": comp["normal"][1], "the_same_100_to_200_normal": comp["normal"][2],
                     "power_through_a_corner": comp["corner"][0], "largest_intensity_times_power_50_to_100_corner": comp["corner"][1], "the_same_100_to_200_corner": comp["corner"][2], "first_zero_along_a_normal": zero["normal"], "size_of_F_there": depth["normal"], "first_zero_through_a_corner": zero["corner"], "size_of_F_there_": depth["corner"],
                     "disc_of_equal_area_first_zero": float(jn_zeros(1, 1)[0]) / math.sqrt(area / pi)})
    write(drow, OUT / "diffraction.parquet")
    print(f"  diffraction {[(r['n'], r['largest_difference_of_the_two_ways'], round(r['change_under_a_turn_of_pi_over_n'], 4), round(r['decay_along_a_normal'], 3), round(r['decay_through_a_corner'], 3), r['first_zero_along_a_normal'], r['first_zero_through_a_corner']) for r in drow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. waveguides: the free membrane on the regular polygons
    stop34 = {r["n"]: r for r in load("data/pde/regular_polygons.parquet")}
    jp11, j01 = float(jnp_zeros(1, 1)[0]), float(jn_zeros(0, 1)[0])
    grow = []
    for n in range(3, 13):
        V = polys[n] * stop34[n]["circumradius"]                        # edge 1, as in stop 34
        tris = [((0.0, 0.0), tuple(V[i]), tuple(V[(i + 1) % n])) for i in range(n)]
        levels, area = [], None
        for k in (24, 48, 96):
            P, T = subdivide(tris, k)
            K, M, area = assemble(P, T)
            levels.append(lowest_notes(K, M, np.zeros(len(P), dtype=bool), 4, shift=-1.0))
        vals, left = richardson(levels)
        mu = float(vals[1:3].mean())
        grow.append({"n": n, "area": area, "lowest_free_note": mu, "its_partner": float(vals[2]), "spread_of_the_pair": float((vals[2] - vals[1]) / vals[1]), "third": float(vals[3]),
                     "what_extrapolation_changed": float(left[1:3].max()), "free_note_times_area": mu * area, "stop34_lowest_drum_note": stop34[n]["lowest_note"],
                     "drum_over_free": stop34[n]["lowest_note"] / mu})
        print(f"  {n}-gon: free note {mu:.6f} (pair spread {grow[-1]['spread_of_the_pair']:.1e}, +-{left[1:3].max():.1e}), times area {mu * area:.5f}, drum/free {grow[-1]['drum_over_free']:.5f} [{time.time() - t0:.0f}s]", flush=True)
    write(grow, OUT / "waveguides.parquet")
    log["disc"] = {"free_note_times_area": pi * jp11 ** 2, "drum_over_free": (j01 / jp11) ** 2, "j_prime_11": jp11}

    # ---- 4. a flat surface, films
    n = 1.5
    frow, worst_formula, worst_energy = [], 0.0, 0.0
    for deg in np.linspace(0, 89, 90):
        th = math.radians(deg)
        rs, ts, rp, tp, ct = fresnel_by_boundary_conditions(1.0, n, th)
        ci = math.cos(th)
        worst_formula = max(worst_formula, abs(rs - (ci - n * ct) / (ci + n * ct)), abs(rp - (n * ci - ct) / (n * ci + ct)), abs(ts - 2 * ci / (ci + n * ct)), abs(tp - 2 * ci / (n * ci + ct)))
        Rs, Rp = abs(rs) ** 2, abs(rp) ** 2
        Ts, Tp = (n * ct.real / ci) * abs(ts) ** 2, (n * ct.real / ci) * abs(tp) ** 2
        worst_energy = max(worst_energy, abs(Rs + Ts - 1), abs(Rp + Tp - 1))
        frow.append({"angle_degrees": float(deg), "reflected_s": float(Rs), "reflected_p": float(Rp), "transmitted_s": float(Ts), "transmitted_p": float(Tp)})
    write(frow, OUT / "fresnel.parquet")
    brewster = brentq(lambda th: fresnel_by_boundary_conditions(1.0, n, th)[2].real, 0.5, 1.2, xtol=1e-14)
    inside = np.radians(np.linspace(30, 89.99, 600001))
    st = n * np.sin(inside)
    total = st > 1
    crit = float(np.degrees(inside[np.argmax(total)]))
    phases = []
    for th in np.radians(np.linspace(42, 89.9, 47901)):
        rs, _, rp, _, _ = fresnel_by_boundary_conditions(n, 1.0, th)
        phases.append((abs(np.angle(rp * np.conj(rs))), th, abs(rs), abs(rp)))
    best = max(phases)
    log["surface"] = {"largest_departure_from_fresnels_formulas": float(worst_formula), "largest_departure_of_power_from_1": float(worst_energy), "reflected_at_normal_incidence": frow[0]["reflected_s"],
                      "brewster_degrees": math.degrees(brewster), "p_reflectance_there": float(abs(fresnel_by_boundary_conditions(1.0, n, brewster)[2]) ** 2),
                      "first_total_reflection_degrees": crit, "largest_phase_difference_degrees": math.degrees(best[0]), "at_degrees": math.degrees(best[1]),
                      "smallest_reflected_amplitude_when_total": float(min(min(p[2], p[3]) for p in phases))}
    q = lambda idx: (idx, 1 / (4 * idx))
    lrow = [{"films": "none", "reflected": film_reflectance(1.0, [], n)}, {"films": "one of index sqrt 1.5", "reflected": film_reflectance(1.0, [q(math.sqrt(n))], n)},
            {"films": "one of index 1.38", "reflected": film_reflectance(1.0, [q(1.38)], n)}]
    for N in (2, 5, 10):
        lrow.append({"films": f"{N} pairs of 2.3 and 1.38", "reflected": film_reflectance(1.0, [q(2.3), q(1.38)] * N, n)})
    write(lrow, OUT / "films.parquet")
    print(f"  surface {log['surface']}; films {[(r['films'], r['reflected']) for r in lrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. polarisation
    prow = []
    for N in (2, 10, 100):
        S = np.array([1.0, 0, 0, 0])
        for k in range(N + 1):
            S = mueller(polariser(k * pi / (2 * N))) @ S
        prow.append({"polarisers": N + 1, "step_degrees": 90 / N, "power_kept": float(S[0])})
    prow.append({"polarisers": 2, "step_degrees": 90.0, "power_kept": float((mueller(polariser(pi / 2)) @ mueller(polariser(0)) @ np.array([1.0, 0, 0, 0]))[0])})
    write(prow, OUT / "polarisers.parquet")
    worst = 0.0
    for _ in range(20):
        dl, a = rng.uniform(0.2, 3.0), rng.uniform(0, pi)
        R = mueller(wave_plate(dl, a))[1:, 1:]
        axis = np.array([math.cos(2 * a), math.sin(2 * a), 0.0])
        worst = max(worst, np.abs(R @ R.T - np.eye(3)).max(), abs(np.linalg.det(R) - 1), np.abs(R @ axis - axis).max(), abs(math.acos((np.trace(R) - 1) / 2) - dl),
                    np.abs(mueller(wave_plate(dl, a))[0] - np.array([1, 0, 0, 0])).max())
    log["wave_plates_largest_error"] = float(worst)
    srow = []
    for name, f in (("tetrahedron", [4, 6, 4]), ("cube", [8, 12, 6]), ("octahedron", [6, 12, 8]), ("dodecahedron", [20, 30, 12]), ("icosahedron", [12, 30, 20])):
        sid = regular(3, f)
        X = coordinates(sid, 3)
        X = X - X.mean(axis=0)
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        states = [state_of(x) for x in X]
        ph = [abs(loop_phase([states[i] for i in face])) for face in solid_faces(X)]
        srow.append({"solid": name, "stop1_shape": sid, "faces": len(ph), "corners_of_a_face": len(solid_faces(X)[0]), "smallest_phase": float(min(ph)), "largest_phase": float(max(ph)),
                     "two_pi_over_faces": 2 * pi / len(ph)})
    write(srow, OUT / "geometric_phase.parquet")
    print(f"  polarisers {[(r['polarisers'], r['power_kept']) for r in prow]}; plates {worst:.1e}; phases {[(r['solid'], r['smallest_phase'], r['largest_phase'], r['two_pi_over_faces']) for r in srow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. the rainbow; a resonator
    b = np.linspace(0, 1, 200001)[1:-1]
    one, two = drop_angles(4 / 3, b, 1), drop_angles(4 / 3, b, 2)
    rrow = [{"reflections_inside": 1, "extreme_angle_degrees": float(one.max()), "at_height": float(b[one.argmax()]), "kind": "largest"},
            {"reflections_inside": 2, "extreme_angle_degrees": float(two.min()), "at_height": float(b[two.argmin()]), "kind": "smallest"}]
    write(rrow, OUT / "rainbow.parquet")
    gs = np.arange(-1.5, 1.5001, 0.25)
    crow = []
    for g1 in gs:
        for g2 in gs:
            prod = g1 * g2
            if abs(prod) < 1e-12 or abs(prod - 1) < 1e-12:
                continue
            m1 = np.array([[1, 0], [-2 * (1 - g1), 1]])
            m2 = np.array([[1, 0], [-2 * (1 - g2), 1]])
            hop = np.array([[1.0, 1.0], [0, 1]])
            trip = m1 @ hop @ m2 @ hop
            far, first = 0.0, None
            for start in ([1e-3, 0.0], [0.0, 1e-3]):                    # two rays: one alone can lie exactly along a shrinking direction
                ray, reach = np.array(start), 0.0
                for _ in range(2000):
                    ray = trip @ ray
                    reach = max(reach, abs(ray[0]))
                    if reach > 1e6:
                        break
                first = reach if first is None else first
                far = max(far, reach)
            crow.append({"g1": float(g1), "g2": float(g2), "g1_g2": float(prod), "farthest_from_the_axis": float(far), "with_the_one_ray_first_used": float(first),
                         "stays_near": bool(far < 10), "predicted": bool(0 < prod < 1)})
    write(crow, OUT / "resonators.parquet")
    print(f"  rainbow {[(r['reflections_inside'], r['extreme_angle_degrees']) for r in rrow]}; resonators {len(crow)} cases, {sum(r['stays_near'] != r['predicted'] for r in crow)} against the rule, largest stable excursion {max(r['farthest_from_the_axis'] for r in crow if r['stays_near']):.3f}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
