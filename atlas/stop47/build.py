"""Stop 47 build: classical thermodynamics, heat transfer. Writes data/thermo/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.pde import assemble, lowest_notes, subdivide, surface_triangles
from atlas.thermo import (adiabatic, crank_nicolson, hottel_parallel, isobaric, isochoric, isothermal, neumann_lambda, ordered_faces, run_cycle,
                          spread, stefan_enthalpy, ts_cycle, vdw_critical, vdw_maxwell, vdw_p, vdw_spinodal, view_factors)
from atlas.topology import faces_by_dimension

OUT = Path("data/thermo")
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
    OUT.mkdir(parents=True, exist_ok=True)
    shapes = {s["shape"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist()}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    solid_xyz = {}
    for name, f in SOLIDS:
        X = coordinates(regular(3, f), 3) / 2.0
        solid_xyz[name] = (regular(3, f), X - X.mean(axis=0))

    # ---- 1. heat engines
    g = 1.4
    Vb = 3.0 * (1 / 0.3) ** (1 / (g - 1))
    cycles = {
        "Carnot 1 to 0.3": ([("hot isotherm", isothermal(1.0, 1.0, 3.0)), ("adiabatic expansion", adiabatic(3.0, 1.0, Vb, g)),
                             ("cold isotherm", isothermal(0.3, Vb, Vb / 3.0)), ("adiabatic compression", adiabatic(Vb / 3.0, 0.3, 1.0, g))], 1 - 0.3),
        "Otto r = 8": ([("adiabatic compression", adiabatic(8.0, 1.0, 1.0, g)), ("heating at fixed volume", isochoric(1.0, 8 ** 0.4, 3 * 8 ** 0.4)),
                        ("adiabatic expansion", adiabatic(1.0, 3 * 8 ** 0.4, 8.0, g)), ("cooling at fixed volume", isochoric(8.0, 3.0, 1.0))], 1 - 8 ** (1 - g)),
        "Diesel r = 18, cut-off 2": ([("adiabatic compression", adiabatic(18.0, 1.0, 1.0, g)), ("heating at fixed pressure", isobaric(18 ** 0.4, 1.0, 2.0)),
                                      ("adiabatic expansion", adiabatic(2.0, 2 * 18 ** 0.4, 18.0, g)),
                                      ("cooling at fixed volume", isochoric(18.0, 2 * 18 ** 0.4 * (2 / 18) ** 0.4, 1.0))],
                                     1 - (1 / g) * 18 ** (1 - g) * (2 ** g - 1) / (2 - 1)),
    }
    crow, srow = [], []
    for name, (strokes, formula) in cycles.items():
        rows, tot = run_cycle(strokes, g)
        srow += [{"cycle": name, **r} for r in rows]
        crow.append({"cycle": name, "efficiency": tot["efficiency"], "formula": formula, "work": tot["work"], "heat_in": tot["heat_in"],
                     "heat_out": tot["heat_out"], "heat_over_T_round_the_cycle": tot["clausius"], "first_law_gap": tot["first_law_gap"]})
        print(f"  {name}: efficiency {tot['efficiency']:.12f} (formula {formula:.12f}), Clausius {tot['clausius']:.1e}", flush=True)
    write(crow, OUT / "cycles.parquet")
    write(srow, OUT / "cycle_strokes.parquet")
    rng = np.random.default_rng(47)
    prow = []
    for i in range(10_000):
        n = int(rng.integers(3, 13))
        S, T = rng.random(n), 0.3 + 0.7 * rng.random(n)
        W, Qin = ts_cycle(S, T)
        prow.append({"polygon": i, "corners": n, "work": float(W), "heat_in": float(Qin), "efficiency": float(W / Qin),
                     "lowest_T": float(T.min()), "highest_T": float(T.max()), "carnot_of_its_own_range": float(1 - T.min() / T.max())})
    write(prow, OUT / "ts_polygons.parquet")
    W, Qin = ts_cycle(np.array([0.0, 0.0, 1.0, 1.0]), np.array([0.3, 1.0, 1.0, 0.3]))
    log["rectangle_efficiency"] = float(W / Qin)
    eff = np.array([r["efficiency"] for r in prow])
    print(f"  T-S polygons: best {eff.max():.6f}, positive work {np.mean(eff > 0):.3f}; rectangle {W / Qin:.15f} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. heat on the surfaces of the five solids
    s34 = {r["solid"]: r for r in pq.read_table("data/pde/solid_surfaces.parquet").to_pylist()}
    hrow, rrow = [], []
    for name, _ in SOLIDS:
        sid, X = solid_xyz[name]
        P, T = subdivide(surface_triangles(X, faces_by_dimension(X)[2]), 16)
        K, M, area = assemble(P, T)
        notes = lowest_notes(K, M, np.zeros(len(P), dtype=bool), 6, shift=-1.0)
        lam34 = s34[name]["first_note_above_0"]
        dt = 0.005 / lam34
        corner = int(np.argmin(np.linalg.norm(P - X[0], axis=1)))
        u0 = np.zeros(len(P))
        u0[corner] = 1.0
        rec = crank_nicolson(K, M, u0, dt, 2000, set(range(0, 2001, 100)))
        means = []
        for step in sorted(rec):
            mean, sd = spread(M, rec[step], area)
            means.append(mean)
            hrow.append({"solid": name, "step": step, "t": step * dt, "t_times_note": step * dt * lam34, "mean": mean, "spread": sd,
                         "corner_temperature": float(rec[step][corner])})
        s6, s10 = spread(M, rec[1200], area)[1], spread(M, rec[2000], area)[1]
        rate = math.log(s6 / s10) / (800 * dt)
        mesh = float(notes[1:4].mean())
        rrow.append({"solid": name, "stop1_shape": sid, "mesh_points": int(len(P)), "corner_point": corner, "time_step": dt, "stop34_note": lam34,
                     "mesh_note": mesh, "mesh_threefold_spread": float((notes[3] - notes[1]) / notes[1]), "mesh_next_note": float(notes[4]),
                     "measured_rate": rate, "relative_to_mesh_note": (rate - mesh) / mesh, "relative_to_stop34": (rate - lam34) / lam34,
                     "mean_drift": float(max(means) - min(means))})
        print(f"  {name}: {len(P)} points, mesh note {mesh:.6f}, rate {rate:.6f} ({(rate - mesh) / mesh:+.1e} to mesh, {(rate - lam34) / lam34:+.1e} to stop 34) [{time.time() - t0:.0f}s]", flush=True)
    write(hrow, OUT / "surface_heat.parquet")
    write(rrow, OUT / "surface_heat_rates.parquet")

    # ---- 3. the Stefan problem
    lam = neumann_lambda(1.0)
    log["neumann_lambda"] = lam
    h, dt = 0.002, 1e-6
    times = [round(0.05 * i, 2) for i in range(1, 21)]
    fronts = stefan_enthalpy(h, 2.0, dt, {int(round(t / dt)) for t in times})
    frow = []
    for t in times:
        s = fronts[int(round(t / dt))]
        exact = 2 * lam * math.sqrt(t)
        frow.append({"t": t, "front_enthalpy": s, "front_neumann": exact, "relative_error": (s - exact) / exact})
    write(frow, OUT / "stefan_front.parquet")
    print(f"  Stefan: lambda {lam:.9f}; fronts {[(r['t'], round(r['relative_error'], 5)) for r in frow if r['t'] in (0.25, 0.5, 1.0)]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. view factors
    log["hottel_unit_squares_at_1"] = hottel_parallel(1.0, 1.0)
    rng = np.random.default_rng(4747)
    vrow, rays = [], 1_000_000
    for name, _ in SOLIDS:
        sid, X = solid_xyz[name]
        F = ordered_faces(X, faces_by_dimension(X)[2])
        counts = view_factors(F, rays, rng)
        assert (counts.sum(axis=1) == rays).all() and (np.diag(counts) == 0).all()
        for i in range(len(F)):
            for j in range(len(F)):
                if i != j:
                    v = counts[i, j] / rays
                    vrow.append({"solid": name, "from_face": i, "to_face": j, "corners_per_face": len(F[i][0]),
                                 "angle_between_normals": float(np.degrees(np.arccos(np.clip(F[i][1] @ F[j][1], -1, 1)))),
                                 "rays": rays, "hits": int(counts[i, j]), "view_factor": float(v), "standard_error": float(math.sqrt(v * (1 - v) / rays))})
        print(f"  {name}: {len(F)} faces, view factors {sorted({round(r['view_factor'], 3) for r in vrow if r['solid'] == name})} [{time.time() - t0:.0f}s]", flush=True)
    write(vrow, OUT / "view_factors.parquet")
    crow = []
    for name, _ in SOLIDS:
        rows = [r for r in vrow if r["solid"] == name]
        for ang in sorted({round(r["angle_between_normals"], 3) for r in rows}):            # arccos near -1 is only good to ~1e-6 degrees
            sel = [r for r in rows if round(r["angle_between_normals"], 3) == ang]
            hits = sum(r["hits"] for r in sel)
            n = len(sel) * rays
            v = hits / n
            crow.append({"solid": name, "angle_between_normals": ang, "face_pairs": len(sel), "pooled_view_factor": v,
                         "pooled_standard_error": math.sqrt(v * (1 - v) / n), "faces_seen_from_one": len(sel) // len({r["from_face"] for r in rows})})
    write(crow, OUT / "view_factor_classes.parquet")

    # ---- 5. van der Waals
    vrow = []
    rng = np.random.default_rng(470)
    for k in range(11):
        a, b, R = (3.0, 1 / 3, 8 / 3) if k == 0 else (10 ** rng.uniform(-2, 1), 10 ** rng.uniform(-5, -1), 10 ** rng.uniform(-1, 1))
        p, V, T = vdw_critical(a, b, R)
        d1 = -R * T / (V - b) ** 2 + 2 * a / V ** 3
        d2 = 2 * R * T / (V - b) ** 3 - 6 * a / V ** 4
        vrow.append({"a": a, "b": b, "R": R, "p_c": p, "V_c": V, "T_c": T, "Z_c": p * V / (R * T), "V_c_over_b": V / b, "T_c_R_b_over_a": T * R * b / a,
                     "p_c_b2_over_a": p * b * b / a, "dp_dV_scaled": d1 * b ** 3 / a, "d2p_dV2_scaled": d2 * b ** 4 / a})
    write(vrow, OUT / "vdw_critical.parquet")
    mrow = []
    for T in [round(0.6 + 0.025 * i, 3) for i in range(16)] + [0.99]:
        p, Vl, Vg = vdw_maxwell(T)
        lo, hi = vdw_spinodal(T)
        mrow.append({"T": T, "p_saturation": p, "V_liquid": Vl, "V_gas": Vg, "spinodal_p_low": lo, "spinodal_p_high": hi,
                     "check_p_liquid": vdw_p(Vl, T) - p, "check_p_gas": vdw_p(Vg, T) - p})
    write(mrow, OUT / "vdw_coexistence.parquet")
    m9 = next(r for r in mrow if r["T"] == 0.9)
    print(f"  van der Waals: Z_c {[round(r['Z_c'], 15) for r in vrow[:3]]}; T = 0.9: p {m9['p_saturation']:.9f}, V {m9['V_liquid']:.6f}, {m9['V_gas']:.6f} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
