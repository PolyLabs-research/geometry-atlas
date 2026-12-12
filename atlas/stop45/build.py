"""Stop 45 build: statistical mechanics, structure of matter. Writes data/matter/."""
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
from scipy.spatial import ConvexHull, Voronoi

from atlas.control import adjacency_lists
from atlas.functional import polar
from atlas.globalanalysis import enumerate_group, reflections_of
from atlas.integraleq import solid_faces
from atlas.matter import antiferro_ground, ice_full_logmax, ice_logmax, ising_transfer_logmax, perfect_matchings, subgroups
from atlas.topology import faces_by_dimension

OUT = Path("data/matter")
SOLIDS = {"tetrahedron": [4, 6, 4], "octahedron": [6, 12, 8], "cube": [8, 12, 6], "icosahedron": [12, 30, 20], "dodecahedron": [20, 30, 12]}
DUAL = {"tetrahedron": "tetrahedron", "octahedron": "cube", "cube": "octahedron", "icosahedron": "dodecahedron", "dodecahedron": "icosahedron"}


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def same_up_to_scale(P, Q):
    if len(P) != len(Q):
        return float("inf")
    dp = np.sort(np.linalg.norm(P[:, None] - P[None], axis=2).ravel())
    dq = np.sort(np.linalg.norm(Q[:, None] - Q[None], axis=2).ravel())
    return float(np.abs(dp / dp.max() - dq / dq.max()).max())


def main():
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    OUT.mkdir(parents=True, exist_ok=True)
    exp = json.load(open("data/expected/stop-45.json"))
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)

    # ---- 1. antiferromagnets on the solids
    adjs, X = {}, {}
    for name, f in SOLIDS.items():
        X[name] = coordinates(regular(3, f), 3)
        X[name] = X[name] - X[name].mean(axis=0)
        adjs[name] = adjacency_lists(X[name])
    irow = []
    for name in SOLIDS:
        adj = adjs[name]
        n = len(adj)
        edges = sorted({(min(a, b), max(a, b)) for a in range(n) for b in adj[a]})
        m, states = antiferro_ground(n, edges)
        pm_dual = perfect_matchings(adjs[DUAL[name]])
        faces = solid_faces(X[name])
        edge_faces = {e: [i for i, fc in enumerate(faces) if e[0] in fc and e[1] in fc and (abs(fc.index(e[0]) - fc.index(e[1])) in (1, len(fc) - 1))] for e in edges}
        unsat_sets = set()
        matching_ok = True
        for x in states[: min(len(states), 100000)]:
            U = [e for e in edges if ((int(x) >> e[0]) ^ (int(x) >> e[1])) & 1 == 0]
            unsat_sets.add(tuple(U))
            covered = sorted(f_ for e in U for f_ in edge_faces[e])
            odd = sorted(i for i, fc in enumerate(faces) if len(fc) % 2 == 1)
            matching_ok &= covered == odd and len(set(covered)) == len(covered)
        irow.append({"solid": name, "corners": n, "edges": len(edges), "least_unsatisfied": m, "ground_states": int(len(states)), "dual": DUAL[name],
                     "perfect_matchings_of_the_dual": pm_dual, "distinct_unsatisfied_sets": len(unsat_sets),
                     "unsatisfied_edges_cross_a_perfect_matching_of_odd_faces": bool(matching_ok)})
        print(f"    {name}: unsatisfied {m}, ground states {len(states)}, dual matchings {pm_dual}, sets {len(unsat_sets)}, matching {matching_ok} [{time.time() - t0:.0f}s]", flush=True)
    write(irow, OUT / "antiferromagnets.parquet")

    # ---- 2. square-lattice Ising
    Kc = math.log(1 + math.sqrt(2)) / 2
    ons = exp["M2"]["onsager_log_Z_per_site"]
    trow = []
    for K, label in ((0.2, "0.2"), (0.8, "0.8"), (Kc, "Kc")):
        for L in (6, 8, 10, 12, 14):
            lm = ising_transfer_logmax(K, L)
            trow.append({"K": K, "label": label, "L": L, "log_lambda_over_L": lm / L, "onsager": ons[label], "difference": lm / L - ons[label], "L2_times_difference": L * L * (lm / L - ons[label])})
        print(f"    Ising K = {label}: {[(r['L'], r['difference']) for r in trow if r['label'] == label]} [{time.time() - t0:.0f}s]", flush=True)
    write(trow, OUT / "ising_strips.parquet")
    log["kramers_wannier"] = {"Kc": Kc, "tanh_Kc_less_exp_minus_2Kc": math.tanh(Kc) - math.exp(-2 * Kc)}

    # ---- 3. Voronoi cells
    def lattice(name):
        r = range(-3, 4)
        if name == "A2":
            b = np.array([[math.sqrt(2), 0], [math.sqrt(2) / 2, math.sqrt(6) / 2]])
            return np.array([i * b[0] + j * b[1] for i in r for j in r])
        if name == "A3":
            return np.array([p for p in itertools.product(r, repeat=3) if sum(p) % 2 == 0], dtype=float)
        if name == "A3*":
            Z = np.array(list(itertools.product(r, repeat=3)), dtype=float)
            return np.concatenate([Z, Z + 0.5])
        if name == "D4":
            return np.array([p for p in itertools.product(range(-2, 3), repeat=4) if sum(p) % 2 == 0], dtype=float)
    dets = {r["lattice"]: r["det_num"] / r["det_den"] for r in load("data/numbers/lattices.parquet")}
    vrow = []
    for name in ("A2", "A3", "A3*", "D4"):
        P = lattice(name)
        o = int(np.argmin(np.linalg.norm(P, axis=1)))
        vor = Voronoi(P)
        cell = vor.vertices[vor.regions[vor.point_region[o]]]
        hull = ConvexHull(cell)
        dim = P.shape[1]
        f = [len(x) for x in faces_by_dimension(cell)]
        target = exp["M3"]["voronoi"][name]
        if "same_as" in target:
            shape = target["same_as"]
            ref = coordinates(shape, int(shape[0]))
            match = same_up_to_scale(cell, ref - ref.mean(axis=0))
        else:
            pol, _, _, _ = polar(cell)
            ref = coordinates(target["dual_of"], 3)
            match = same_up_to_scale(pol, ref - ref.mean(axis=0))
        vrow.append({"lattice": name, "dim": dim, "corners": len(cell), "f_vector": f, "volume": float(hull.volume), "sqrt_stop7_det": math.sqrt(dets[name]),
                     "compared_with": target.get("same_as") or ("polar of " + target["dual_of"]), "largest_difference_of_scaled_distances": match})
    write(vrow, OUT / "voronoi_cells.parquet")
    print(f"  Voronoi {[(r['lattice'], r['f_vector'], round(r['volume'], 9), round(r['sqrt_stop7_det'], 9), r['largest_difference_of_scaled_distances']) for r in vrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. crystal classes
    cube = X["cube"]
    refl = reflections_of(cube)
    mats = [np.round(mm, 12) for _, mm in refl]
    key = lambda g: tuple(np.round(g, 6).ravel())
    Oh = {key(np.eye(3)): np.eye(3)}
    front = [np.eye(3)]
    while front:
        nxt = []
        for a in front:
            for r in mats:
                c = a @ r
                if key(c) not in Oh:
                    Oh[key(c)] = c
                    nxt.append(c)
        front = nxt
    c6, s6 = math.cos(math.pi / 3), math.sin(math.pi / 3)
    gens6 = [np.array([[c6, -s6, 0], [s6, c6, 0], [0, 0, 1.0]]), np.diag([1, 1, -1.0]), np.diag([1, -1, 1.0])]
    D6h = {key(np.eye(3)): np.eye(3)}
    front = [np.eye(3)]
    while front:
        nxt = []
        for a in front:
            for r in gens6:
                c = a @ r
                if key(c) not in D6h:
                    D6h[key(c)] = c
                    nxt.append(c)
        front = nxt
    invariant = lambda G: tuple(sorted((int(round(np.linalg.det(g))), round(float(np.trace(g)), 6)) for g in G))
    classes = {}
    for name, grp in (("cube's group", list(Oh.values())), ("hexagonal prism's group", list(D6h.values()))):
        subs = subgroups(grp, key, lambda a, b: a @ b)
        for H in subs:
            classes.setdefault(invariant(H), (len(H), name))
        log.setdefault("subgroups", {})[name] = {"order": len(grp), "subgroups": len(subs)}
    by_order = {}
    for inv, (order, src) in classes.items():
        by_order[order] = by_order.get(order, 0) + 1
    crow = [{"order": o, "classes": c} for o, c in sorted(by_order.items())]
    write(crow, OUT / "crystal_classes.parquet")
    log["crystal_classes"] = {"total": len(classes), "orders_of_rotations_allowed": sorted({int(round(2 * math.pi / math.acos(max(-1, min(1, (np.trace(g) * round(np.linalg.det(g)) - 1) / 2))))) if abs(np.trace(g) * round(np.linalg.det(g)) - 3) > 1e-9 else 1 for g in list(Oh.values()) + list(D6h.values())})}
    print(f"  crystal classes {log['crystal_classes']} {by_order} {log['subgroups']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. heat capacities
    debye = lambda t: 3 * t ** 3 * quad(lambda u: u ** 4 * math.exp(u) / math.expm1(u) ** 2 if u > 1e-12 else 0.0, 0, 1 / t, epsabs=1e-14, epsrel=1e-12, limit=200)[0]
    einstein = lambda t: (1 / t) ** 2 * math.exp(1 / t) / math.expm1(1 / t) ** 2
    hrow = [{"quantity": "Debye at T = Theta", "value": debye(1.0)}, {"quantity": "Einstein at T = Theta", "value": einstein(1.0)},
            {"quantity": "Debye at T/Theta = 0.01 over (12 pi^4/5) 1e-6", "value": debye(0.01) / (12 * math.pi ** 4 / 5 * 1e-6)},
            {"quantity": "Debye at T/Theta = 10", "value": debye(10.0)}, {"quantity": "Einstein at T/Theta = 10", "value": einstein(10.0)}]
    write(hrow, OUT / "heat_capacities.parquet")

    # ---- 6. ice
    irow2 = []
    for L in (4, 6, 8, 10, 12):
        lm, T = ice_logmax(L)
        full = math.exp(ice_full_logmax(L) / L) if L <= 8 else None    # the whole transfer matrix, all sectors, as a check
        irow2.append({"L": L, "lambda_to_the_1_over_L": math.exp(lm / L), "same_from_the_whole_matrix": full, "lieb": exp["M6"]["lieb"],
                      "relative_excess": math.exp(lm / L) / exp["M6"]["lieb"] - 1})
        print(f"    ice L = {L}: {math.exp(lm / L):.7f} [{time.time() - t0:.0f}s]", flush=True)
    write(irow2, OUT / "ice.parquet")

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"  heat {[(r['quantity'], r['value']) for r in hrow]}; done in {log['seconds']} s")


if __name__ == "__main__":
    main()
