"""Stop 48 build: mechanics of deformable solids. Writes data/elasticity/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import ellipe, ellipk

from atlas.elasticity import (anisotropy, buckling_loads, cube_axes, edges_by_distance, elastica, elastica_shot, group_values, hole_hoop, hole_hoop_from_displacement,
                              hoop, kirsch_plate, rank_report, ring_exact_hoop, rigidity_matrix, rotate, stiffness_tensor)

OUT = Path("data/elasticity")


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

    # ---- 1. frames on the edges of stop 1's shapes
    frow = []
    todo = sorted((s for s in shapes.values() if s["dim"] >= 2 and s["dim"] * s["vertices"] <= 2400), key=lambda s: (s["dim"] * s["vertices"], s["shape"]))
    for s in todo:
        d, V = s["dim"], s["vertices"]
        X = coordinates(s["shape"], d)
        E, length = edges_by_distance(X)
        X = X / length
        rr = rank_report(rigidity_matrix(X, E))
        simple = 2 * s["f_vector"][1] == d * V
        frow.append({"shape": s["shape"], "name": s["name"], "dim": d, "regular": s["regular"], "vertices": V, "edges": int(len(E)),
                     "stop1_edges": s["f_vector"][1], "simple": simple, "rank": rr["rank"], "mechanisms": d * V - d * (d + 1) // 2 - rr["rank"],
                     "self_stresses": int(len(E)) - rr["rank"], "maxwell_count": d * V - d * (d + 1) // 2 - int(len(E)),
                     "smallest_kept": rr["smallest_kept"], "largest_dropped": rr["largest_dropped"], "in_gap": rr["in_gap"]})
    write(frow, OUT / "frames.parquet")
    print(f"  frames: {len(frow)} shapes; mismatched edge counts {sum(r['edges'] != r['stop1_edges'] for r in frow)}; "
          f"in-gap values {sum(r['in_gap'] for r in frow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. spring networks on the regular shapes
    brow, srow = [], []
    for s in sorted((s for s in shapes.values() if s["regular"] and s["dim"] >= 2), key=lambda s: (s["dim"], s["vertices"])):
        d, V = s["dim"], s["vertices"]
        X = coordinates(s["shape"], d)
        E, length = edges_by_distance(X)
        X = X / length
        X = X - X.mean(axis=0)
        R = rigidity_matrix(X, E)
        K = R.T @ R
        vals = eigh(K, eigvals_only=True)
        b = (X / np.linalg.norm(X, axis=1)[:, None]).ravel()
        w2 = float(b @ K @ b / (b @ b))
        deg = 2 * len(E) / V
        rad = float(np.linalg.norm(X, axis=1).mean())
        brow.append({"shape": s["shape"], "name": s["name"], "dim": d, "vertices": V, "edges": int(len(E)), "degree": deg, "circumradius": rad,
                     "stop1_circumradius": s["circumradius"], "breathing_omega2": w2, "residual": float(np.linalg.norm(K @ b - w2 * b) / np.linalg.norm(b)),
                     "from_stop1": deg / (2 * s["circumradius"] ** 2), "sum_of_omega2": float(vals.sum()), "two_E": 2 * int(len(E))})
        for val, mult, spread in group_values(vals):
            srow.append({"shape": s["shape"], "name": s["name"], "omega2": val, "multiplicity": mult, "spread": spread})
    write(brow, OUT / "breathing.parquet")
    write(srow, OUT / "spring_spectra.parquet")
    print(f"  springs: {len(brow)} shapes, largest breathing residual {max(r['residual'] for r in brow):.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. lattice elasticity
    lat = {r["lattice"]: r for r in pq.read_table("data/numbers/lattices.parquet").to_pylist()}
    designs = {r["polytope"]: r["strength"] for r in pq.read_table("data/statistics/designs.parquet").to_pylist()}
    plan = [("A2", "2d-0004", None), ("B2", "2d-0002", None), ("A3", "3d-0005", "cuboctahedron"), ("A3*", "3d-0003", "cube"), ("B3", "3d-0002", "octahedron"),
            ("D4", "4d-0007", None), ("B4", "4d-0002", None), ("A4", "4d-0006", None), ("D5", "5d-0009", None), ("B5", "5d-0002", None),
            ("E6", "6d-0011", None), ("B6", "6d-0002", None), ("E7", "7d-0011", None), ("B7", "7d-0002", None), ("E8", "8d-0011", None), ("B8", "8d-0002", None)]
    lrow = []
    for name, sid, kind in plan:
        L, s = lat[name], shapes[sid]
        X = coordinates(sid, s["dim"])
        X = X - X.mean(axis=0)
        norm = L["min_norm_num"] / L["min_norm_den"]
        X = X * math.sqrt(norm) / np.linalg.norm(X, axis=1)[:, None]
        G = X @ X.T
        integral = bool(np.abs(G - np.round(G)).max() < 1e-9) if norm == 2 else None
        Vc = math.sqrt(L["det_num"] / L["det_den"])
        C = stiffness_tensor(X, Vc)
        mu, an = anisotropy(C)
        c11 = c12 = c44 = None
        if kind:
            Cq = rotate(C, cube_axes(X, kind))
            c11, c12, c44 = float(Cq[0, 0, 0, 0]), float(Cq[0, 0, 1, 1]), float(Cq[0, 1, 0, 1])
        lrow.append({"lattice": name, "dim": s["dim"], "shell_shape": sid, "shell_name": s["name"], "shell_size": len(X), "stop7_kissing": L["kissing"],
                     "squared_length": norm, "integral_inner_products": integral, "cell_volume": Vc, "mu_fit": float(mu), "anisotropy": an,
                     "C11": c11, "C12": c12, "C44": c44, "stop43_strength": designs.get(s["name"])})
    write(lrow, OUT / "lattice_elasticity.parquet")
    print(f"  lattices: {[(r['lattice'], round(r['anisotropy'], 4), round(r['mu_fit'], 6)) for r in lrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Euler buckling
    cases = [("pinned-pinned", ("pinned", "pinned"), 0), ("pinned-pinned 2nd", ("pinned", "pinned"), 1), ("pinned-pinned 3rd", ("pinned", "pinned"), 2),
             ("clamped-clamped", ("clamped", "clamped"), 0), ("clamped-free", ("clamped", "free"), 0), ("clamped-pinned", ("clamped", "pinned"), 0)]
    erow = []
    for n in (50, 100, 200):
        for name, ends, i in cases:
            erow.append({"case": name, "elements": n, "load": float(buckling_loads(n, ends)[i])})
    write(erow, OUT / "buckling.parquet")

    # ---- 5. the elastica
    arow = []
    for a in (30, 60, 90, 120, 150, 170):
        lam, chord = elastica(math.radians(a))
        m = math.sin(math.radians(a) / 2) ** 2
        arow.append({"alpha_degrees": a, "load": lam, "load_over_euler": lam / math.pi ** 2, "chord": chord,
                     "legendre_load_over_euler": (2 * ellipk(m) / math.pi) ** 2, "legendre_chord": 2 * ellipe(m) / ellipk(m) - 1})
    write(arow, OUT / "elastica.parquet")
    touch = brentq(lambda a: elastica(a)[1], math.radians(120), math.radians(140), xtol=1e-13)
    log["ends_touch_alpha_degrees"] = math.degrees(touch)
    log["ends_touch_load_over_euler"] = elastica(touch)[0] / math.pi ** 2
    print(f"  elastica: touch at {log['ends_touch_alpha_degrees']:.9f} deg, load {log['ends_touch_load_over_euler']:.9f} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. Kirsch's hole
    res = kirsch_plate()
    krow = []
    sectors = len(res["angles"]) - 1
    for j in range(sectors):
        val, rs, vs = hole_hoop(res, j)
        th = float(np.degrees(0.5 * (res["angles"][j] + res["angles"][j + 1])))
        krow.append({"sector": j, "theta_degrees": th, "hoop_at_hole": val, "kirsch": 1 - 2 * math.cos(2 * math.radians(th)),
                     "cell_radii": json.dumps([round(x, 6) for x in rs]), "cell_values": json.dumps([round(x, 6) for x in vs])})
    write(krow, OUT / "kirsch_hole.parquet")
    far = np.linalg.norm(res["centroid"], axis=1)
    ring = (far > 9) & (far < 11)
    log["kirsch_stress_near_r10_largest_departure_from_formula"] = float(np.abs(hoop(res["stress"], res["centroid"])[ring] - (
        0.5 * (1 + far[ring] ** -2) - 0.5 * (1 + 3 * far[ring] ** -4) * np.cos(2 * np.arctan2(res["centroid"][ring, 1], res["centroid"][ring, 0])))).max())
    log["kirsch_nodes"] = int(len(res["P"]))
    # amendment 1: from the displacements on the hole; and the exact ring
    hd = hole_hoop_from_displacement(res)
    ex = ring_exact_hoop(res["angles"])
    write([{"node": j, "theta_degrees": float(np.degrees(th)), "hoop_from_displacement": float(hd[j]), "exact_ring": float(ex[j]),
            "kirsch": float(1 - 2 * math.cos(2 * th))} for j, th in enumerate(res["angles"])], OUT / "kirsch_hole_nodes.parquet")
    log["E6b_hoop_at_0"], log["E6b_hoop_at_90"] = float(hd[0]), float(hd[-1])
    log["exact_ring_hoop_at_0"], log["exact_ring_hoop_at_90"] = float(ex[0]), float(ex[-1])
    cr = np.linalg.norm(res["centroid"], axis=1)
    cells = (res["cell"][:, 0] < 3)
    log["innermost_cells_largest_departure_from_exact_ring"] = float(np.abs(hoop(res["stress"], res["centroid"])[cells]
                                                                      - ring_exact_hoop(np.arctan2(res["centroid"][cells, 1], res["centroid"][cells, 0]), cr[cells])).max())
    print(f"  E6b: {hd[-1]:.5f} at 90, {hd[0]:.5f} at 0; exact ring {ex[-1]:.5f}, {ex[0]:.5f}", flush=True)
    print(f"  Kirsch: hoop at 90 deg {krow[-1]['hoop_at_hole']:.5f}, at 0 deg {krow[0]['hoop_at_hole']:.5f} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
