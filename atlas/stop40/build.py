"""Stop 40 build: calculus of variations and optimal control. Writes data/variations/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import quad
from scipy.linalg import solve_continuous_are
from scipy.optimize import minimize

from atlas.gentopology import in_order
from atlas.integraleq import solid_faces
from atlas.variations import (discrete_brachistochrone, full_topologies, least_revolution, least_time_lp, mst_length, polygon_ratio, smith_iteration,
                              steiner_angles, surface_distances)

OUT = Path("data/variations")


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
    rng = np.random.default_rng(40)
    exp = json.load(open("data/expected/stop-40.json"))
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    pi = math.pi

    # ---- 1. brachistochrone and tautochrone
    Tb, x, y = discrete_brachistochrone(200)
    theta = np.linspace(0, pi, 2001)
    cyc_y = np.interp(x, theta - np.sin(theta), -(1 - np.cos(theta)))
    brow = [{"quantity": "least time over 200 straight pieces", "value": Tb, "expected": pi},
            {"quantity": "largest height difference from the cycloid", "value": float(np.abs(y - cyc_y).max()), "expected": None},
            {"quantity": "straight line", "value": math.sqrt(pi ** 2 + 4), "expected": exp["C1"]["straight_line_time"]}]
    for th0 in (0.5, 1.0, 2.0, 3.0):
        f = lambda u: 2 * math.sin((th0 + u * u) / 2) * 2 * u / math.sqrt(2 * (math.cos(th0) - math.cos(th0 + u * u))) if u > 0 else 2 * math.sin(th0 / 2) * 2 / math.sqrt(2 * math.sin(th0))
        tt = quad(f, 0, math.sqrt(pi - th0), epsabs=1e-13, epsrel=1e-13, limit=200)[0]
        brow.append({"quantity": f"time to the bottom from rest at parameter {th0}", "value": tt, "expected": pi})
    write(brow, OUT / "brachistochrone.parquet")
    print(f"  brachistochrone {[(r['quantity'][:30], r['value']) for r in brow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. soap films between rings
    crow = []
    for h in (0.3, 0.5, 0.6, 0.7):
        A, waist = least_revolution(h)
        crow.append({"half_gap": h, "least_area_found": A, "waist": waist, "outer_catenoid_area": exp["C2"]["outer_catenoid_area"].get(str(h)),
                     "outer_catenoid_waist": exp["C2"]["outer_catenoid_waist"].get(str(h)), "two_discs": 2 * pi})
    write(crow, OUT / "soap_films.parquet")
    print(f"  soap films {[(r['half_gap'], r['least_area_found'], r['waist']) for r in crow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Zenodorus
    s31 = {r["stop1_shape"]: r["quotient"] for r in load("data/realfun/isoperimetric.parquet")}
    zrow = []
    for n in range(3, 11):
        ang = np.sort(rng.uniform(0, 2 * pi, n))
        z0 = np.stack([np.cos(ang), np.sin(ang)], axis=1) * rng.uniform(0.6, 1.4, n)[:, None]
        res = minimize(polygon_ratio, z0.ravel(), jac=True, method="BFGS", options={"gtol": 1e-14, "maxiter": 20000})
        p = res.x.reshape(-1, 2)
        sides = np.linalg.norm(np.roll(p, -1, axis=0) - p, axis=1)
        sides = sides / sides.sum()
        zrow.append({"n": n, "area_for_perimeter_1": -float(res.fun), "expected": exp["C3"]["largest_area_perimeter_1"][str(n)], "largest_side_departure_from_1_over_n": float(np.abs(sides - 1 / n).max()),
                     "four_pi_area": -4 * pi * float(res.fun), "stop31_quotient": s31[regular(2, [n, n])]})
    write(zrow, OUT / "zenodorus.parquet")
    print(f"  Zenodorus {[(r['n'], r['area_for_perimeter_1'] - r['expected'], r['largest_side_departure_from_1_over_n']) for r in zrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Steiner trees
    srow = []
    cases = []
    for n in range(3, 9):
        P = in_order(coordinates(regular(2, [n, n]), 2))
        P = P - P.mean(axis=0)
        cases.append((f"regular {n}-gon", P / np.linalg.norm(P, axis=1).max(), n))
    C = coordinates(regular(3, [8, 12, 6]), 3) / 2.0
    cases.append(("unit cube", C - C.mean(axis=0), 8))
    for name, P, n in cases:
        topo = full_topologies(n)
        lengths, X = smith_iteration(P, topo, 400, rng)
        order = np.argsort(lengths)[:30]
        L2, X2 = smith_iteration(P, topo[order], 20000, rng)          # the 30 best, refined
        j = int(np.argmin(L2))
        mst = mst_length(P)
        ang = steiner_angles(X2[j], [tuple(e) for e in topo[order][j]], n)
        srow.append({"points": name, "terminals": n, "topologies": int(len(topo)), "mst": mst, "best_full_topology": float(L2[j]), "steiner_tree": min(mst, float(L2[j])),
                     "ratio_to_mst": min(mst, float(L2[j])) / mst, "steiner_points_not_collapsed": len(ang) // 3,
                     "largest_angle_departure_from_120": (float(max(abs(a - 120) for a in ang)) if ang else None) if float(L2[j]) < mst else None,   # only for the tree reported
                     "angle_departure_with_the_check_first_written": float(max(abs(a - 120) for a in ang)) if ang else None,
                     "steiner_points": json.dumps(np.round(X2[j][n:], 6).tolist())})
        print(f"    {name}: {len(topo)} topologies, mst {mst:.6f}, best {L2[j]:.9f}, free Steiner points {len(ang) // 3} [{time.time() - t0:.0f}s]", flush=True)
    write(srow, OUT / "steiner_trees.parquet")

    # ---- 5. shortest paths on surfaces
    grow = []
    cube = C - C.min(axis=0)
    cf = solid_faces(cube)
    d = surface_distances(cube, cf, 400, [np.zeros(3), np.ones(3), np.array([0.5, 0.5, 0.0]), np.array([0.5, 0.5, 1.0])])
    grow.append({"surface": "unit cube", "between": "opposite corners", "length": d[0], "expected": exp["C5"]["cube opposite corners"]})
    d2 = surface_distances(cube, cf, 400, [np.array([0.5, 0.5, 0.0]), np.array([0.5, 0.5, 1.0])])
    grow.append({"surface": "unit cube", "between": "centres of opposite faces", "length": d2[0], "expected": exp["C5"]["cube centres of opposite faces"]})
    tet = coordinates(regular(3, [4, 6, 4]), 3) / 2.0
    tf = solid_faces(tet)
    d3 = surface_distances(tet, tf, 400, [(tet[0] + tet[1]) / 2, (tet[2] + tet[3]) / 2])
    grow.append({"surface": "regular tetrahedron", "between": "midpoints of opposite edges", "length": d3[0], "expected": exp["C5"]["tetrahedron midpoints of opposite edges"]})
    octa = coordinates(regular(3, [6, 12, 8]), 3) / 2.0
    octa = octa - octa.mean(axis=0)
    opp = int(np.argmin(octa @ octa[0]))
    d4 = surface_distances(octa, solid_faces(octa), 400, [octa[0], octa[opp]])
    grow.append({"surface": "regular octahedron", "between": "opposite corners", "length": d4[0], "expected": exp["C5"]["octahedron opposite corners"]})
    box = np.array([[x_, y_, z_] for x_ in (0.0, 30.0) for y_ in (0.0, 12.0) for z_ in (0.0, 12.0)])
    d5 = surface_distances(box, solid_faces(box), 400, [np.array([0.0, 6.0, 11.0]), np.array([30.0, 6.0, 1.0])])
    grow.append({"surface": "room 30 by 12 by 12", "between": "spider and fly", "length": d5[0], "expected": exp["C5"]["spider and fly"]})
    write(grow, OUT / "surface_paths.parquet")
    log["spider_and_fly_finer_not_judged"] = {str(k): surface_distances(box, solid_faces(box), k, [np.array([0.0, 6.0, 11.0]), np.array([30.0, 6.0, 1.0])])[0] - 40 for k in (200, 800)}
    print(f"  paths {[(r['between'], r['length'], r['length'] - r['expected']) for r in grow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. control
    krow = []
    for (x0, v0), tmin in zip(exp["C6"]["starts"], exp["C6"]["times"]):
        T, u = least_time_lp(x0, v0, 400)
        inner = int(((np.abs(u) < 1 - 1e-7)).sum())
        signs = np.sign(u[np.abs(u) > 1e-7])
        krow.append({"x0": x0, "v0": v0, "least_time_formula": tmin, "least_time_lp": T, "relative_difference": T / tmin - 1, "steps_not_at_plus_or_minus_1": inner,
                     "changes_of_sign": int((np.diff(signs) != 0).sum())})
    write(krow, OUT / "least_time.parquet")
    A, B = np.array([[0.0, 1.0], [0.0, 0.0]]), np.array([[0.0], [1.0]])
    Pm_first = solve_continuous_are(A, B, np.eye(2), np.eye(1))       # the weight first used: x^2 + v^2 + u^2, not the prediction's problem
    Pm = solve_continuous_are(A, B, np.diag([1.0, 0.0]), np.eye(1))      # x^2 + u^2, as C6 (b) says
    K = (B.T @ Pm).ravel()
    poles = np.linalg.eigvals(A - B @ K[None, :])
    log["lqr"] = {"P": Pm.tolist(), "K": K.tolist(), "poles": [[float(p.real), float(p.imag)] for p in poles], "P_with_the_weight_first_used": Pm_first.tolist()}
    print(f"  control {[(r['x0'], r['v0'], r['least_time_lp'], r['least_time_formula'], r['steps_not_at_plus_or_minus_1'], r['changes_of_sign']) for r in krow]}; {log['lqr']}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
