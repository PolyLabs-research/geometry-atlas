"""Stop 37 build: fluid mechanics. Writes data/fluids/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import brentq, minimize_scalar

from atlas.fluids import (added_mass, bisect_separatrix, falkner_skan, over_or_under, follow_vortices, log_energy_directions, shoot_wall_shear, starting_flow, street, vortex_rates,
                          vortex_velocity, wake_angle)
from atlas.gentopology import in_order
from atlas.pde import assemble, on_outer_side, polygon_slice, subdivide

OUT = Path("data/fluids")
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
    rng = np.random.default_rng(37)
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    s34 = {r["n"]: r for r in load("data/pde/regular_polygons.parquet")}
    s25 = {r["n"]: r for r in load("data/integraleq/polygon_capacity.parquet")}
    pi = math.pi

    # ---- 1. pipes
    prow = []
    for n in range(3, 13):
        r = s34[n]
        Q, A = r["torsion_P"] / 4, r["area"]
        Dh = 4 * A / (n * r["side"])
        row = {"n": n, "stop34_torsion_P": r["torsion_P"], "flow_rate": Q, "area": A, "hydraulic_diameter": Dh, "friction_times_reynolds": Dh ** 2 * A / (2 * Q),
               "largest_speed": r["largest_u"] / 2, "largest_over_mean": (r["largest_u"] / 2) / (Q / A), "stop34_lowest_note": r["lowest_note"],
               "steady_flow_rate_on_the_mesh": None, "gap_at_6_over_lambda": None, "gap_at_10_over_lambda": None, "rate_of_approach": None, "rate_over_lowest_note": None}
        if n in (3, 4, 6):
            P, T = subdivide([polygon_slice(n, r["circumradius"])], 96)
            K, M, _ = assemble(P, T)
            steady, q6, q10 = starting_flow(K, M, on_outer_side(P, n, r["circumradius"]), r["lowest_note"])
            rate = math.log((steady - q6) / (steady - q10)) / (4 / r["lowest_note"])
            row.update({"steady_flow_rate_on_the_mesh": steady * 2 * n, "gap_at_6_over_lambda": (steady - q6) * 2 * n, "gap_at_10_over_lambda": (steady - q10) * 2 * n,
                        "rate_of_approach": rate, "rate_over_lowest_note": rate / r["lowest_note"]})
        prow.append(row)
    write(prow, OUT / "pipes.parquet")
    print(f"  pipes {[(r['n'], round(r['friction_times_reynolds'], 5), round(r['largest_over_mean'], 5), r['rate_over_lowest_note']) for r in prow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. added mass
    arow = []
    for n in list(range(3, 13)) + [200]:
        if n == 200:
            ang = 2 * pi * np.arange(n) / n
            V = np.stack([np.cos(ang), np.sin(ang)], axis=1)
            sid, cap = None, None
        else:
            sid = regular(2, [n, n])
            V = in_order(coordinates(sid, 2))
            V = V - V.mean(axis=0)
            V = V / np.linalg.norm(V, axis=1).max()
            cap = s25[n]["capacity"]
        area = 0.5 * n * math.sin(2 * pi / n)
        m = 2 if n == 200 else 40
        Mm, closure, panels = added_mass(V, m)
        Mh, _, _ = added_mass(V, m // 2)
        arow.append({"n": n, "stop1_shape": sid, "panels": panels, "added_mass_over_displaced_mass": float(Mm[0, 0] / area), "the_other_direction": float(Mm[1, 1] / area),
                     "cross_term": float(Mm[0, 1] / area), "with_half_the_panels": float(Mh[0, 0] / area), "stop25_capacity": cap,
                     "from_the_capacity": None if cap is None else 2 * pi * cap ** 2 / area - 1, "largest_error_of_the_angle_sums": closure})
    write(arow, OUT / "added_mass.parquet")
    print(f"  added mass {[(r['n'], round(r['added_mass_over_displaced_mass'], 6), r['from_the_capacity'] and round(r['from_the_capacity'], 6), abs(r['the_other_direction'] - r['added_mass_over_displaced_mass']), round(r['with_half_the_panels'], 6)) for r in arow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. vortices on a sphere
    vrow = []
    for name, f in SOLIDS:
        sid = regular(3, f)
        X = coordinates(sid, 3)
        X = X - X.mean(axis=0)
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        ev = vortex_rates(X)
        neg, zero = log_energy_directions(X)
        shake = rng.normal(size=X.shape)
        shake -= (shake * X).sum(axis=1, keepdims=True) * X
        Y = X + 1e-6 * shake / np.linalg.norm(shake, axis=1, keepdims=True)
        Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        vrow.append({"solid": name, "stop1_shape": sid, "vortices": len(X), "largest_speed_at_rest": float(np.linalg.norm(vortex_velocity(X), axis=1).max()),
                     "largest_real_part_of_a_rate": float(ev.real.max()), "largest_frequency": float(np.abs(ev.imag).max()), "zero_rates": int((np.abs(ev) < 1e-6).sum()),
                     "directions_of_falling_log_energy": neg, "zero_directions_of_log_energy": zero, "farthest_from_the_corners_to_t_100": follow_vortices(Y, 100.0)})
    write(vrow, OUT / "sphere_vortices.parquet")
    print(f"  vortices {[(r['solid'], r['largest_speed_at_rest'], round(r['largest_real_part_of_a_rate'], 8), round(r['largest_frequency'], 5), r['zero_rates'], r['directions_of_falling_log_energy'], r['farthest_from_the_corners_to_t_100']) for r in vrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. water waves
    omega = lambda k, h: math.sqrt(k * math.tanh(k * h))
    ratio = lambda k, h, d=1e-5: ((omega(k + d, h) - omega(k - d, h)) / (2 * d)) / (omega(k, h) / k)
    wrow = [{"quantity": "group speed over phase speed, kh = 1", "value": ratio(1.0, 1.0), "expected": 0.5 * (1 + 2 / math.sinh(2))},
            {"quantity": "group speed over phase speed, kh = 40 (deep)", "value": ratio(40.0, 1.0), "expected": 0.5},
            {"quantity": "group speed over phase speed, kh = 0.01 (shallow)", "value": ratio(0.01, 1.0), "expected": 1.0}]
    for fr in (None, 0.5, 0.8, 0.95, 1.5, 2.0):
        a, at = wake_angle(fr)
        wrow.append({"quantity": f"wake half-angle in degrees, speed {'on deep water' if fr is None else str(fr) + ' sqrt(g h)'}", "value": a,
                     "expected": math.degrees(math.asin(1 / 3)) if fr is None else (math.degrees(math.asin(1 / fr)) if fr > 1 else None)})
    g, sigma, rho = 9.81, 0.0728, 1000.0
    res = minimize_scalar(lambda k: math.sqrt(g / k + sigma * k / rho), bounds=(10, 5000), method="bounded", options={"xatol": 1e-10})
    wrow += [{"quantity": "slowest ripple, m/s", "value": float(res.fun), "expected": (4 * g * sigma / rho) ** 0.25},
             {"quantity": "its wavelength, m", "value": 2 * pi / float(res.x), "expected": 2 * pi * math.sqrt(sigma / (rho * g))}]
    write(wrow, OUT / "water_waves.parquet")
    print(f"  waves {[(r['quantity'][:28], r['value'], r['expected']) for r in wrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. boundary layers
    s = shoot_wall_shear(0.0, 0.2, 0.5, half=True)
    sol = falkner_skan(0.0, s, half=True)
    e99 = brentq(lambda e: sol.sol(e)[1] - 0.99, 1.0, 8.0, xtol=1e-12)
    brow = [{"quantity": "Blasius wall shear f''(0)", "value": s, "recalled": 0.332057}, {"quantity": "displacement thickness", "value": float(12.0 - sol.y[0, -1]), "recalled": 1.72079},
            {"quantity": "momentum thickness", "value": float(sol.y[3, -1]), "recalled": 0.664115}, {"quantity": "where f' = 0.99", "value": e99, "recalled": 4.910},
            {"quantity": "stagnation point f''(0) (b = 1)", "value": bisect_separatrix(lambda w: over_or_under(1.0, w) or -1, 1.0, 1.5), "recalled": 1.232588}]

    brow.append({"quantity": "b at which the wall shear vanishes", "value": bisect_separatrix(lambda bb: over_or_under(bb, 0.0) or -1, -0.15, -0.25), "recalled": -0.198838})
    brow.append({"quantity": "Blasius wall shear in the other form (b = 0)", "value": shoot_wall_shear(0.0, 0.3, 0.6), "recalled": 0.332057 * math.sqrt(2)})
    write(brow, OUT / "boundary_layers.parquet")
    print(f"  boundary layers {[(r['quantity'][:20], r['value'], r['recalled']) for r in brow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. the vortex street
    krow = []
    for h in (0.2, 0.25, math.asinh(1) / pi, 0.3, 0.35):
        vel, growth = street(h)
        krow.append({"h_over_a": h, "speed": float(np.abs(vel.real).mean()), "spread_of_velocities": float(np.abs(vel - vel.mean()).max()), "tanh_over_2a": math.tanh(pi * h) / 2,
                     "fastest_growth": growth})
    for h in np.linspace(0.27, 0.29, 21):
        krow.append({"h_over_a": float(h), "speed": None, "spread_of_velocities": None, "tanh_over_2a": None, "fastest_growth": street(float(h))[1]})
    write(krow, OUT / "vortex_street.parquet")
    print(f"  street {[(round(r['h_over_a'], 5), r['speed'], r['tanh_over_2a'], r['spread_of_velocities'], r['fastest_growth']) for r in krow[:5]]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
