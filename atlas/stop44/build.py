"""Stop 44 build: probability theory. Writes data/probability/."""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.special import ndtr

from atlas.control import adjacency_lists
from atlas.probability import (ballot_ahead, bareiss_det, connected, cover_time, dice_sum, distance_layers, full_hitting, intersection_numbers,
                               quotient_hitting, watson_integral)

OUT = Path("data/probability")
SOLIDS = ("tetrahedron", "octahedron", "cube", "icosahedron", "dodecahedron")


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
    rng = np.random.default_rng(44)
    exp = json.load(open("data/expected/stop-44.json"))
    graphs = load("data/globalanalysis/graph_spectra.parquet")
    res35 = {}
    for r in load("data/potential/resistances.parquet"):
        res35.setdefault(r["solid"], {})[r["edges_apart"]] = Fraction(r["resistance"])

    # ---- 1. walks
    wrow, adjs = [], {}
    for g in graphs:
        adj = adjacency_lists(coordinates(g["shape"], g["dim"]))
        adjs[g["name"]] = adj
        n, d = len(adj), len(adj[0])
        E = n * d // 2
        cab = intersection_numbers(adj)
        h, classes = quotient_hitting(adj, 0)                           # exact; constant on the classes of an equitable partition
        ret = 1 + sum(h[w] for w in adj[0]) / d
        dl = distance_layers(adj, 0)
        check = (full_hitting(adj, 0) == h) if n <= 30 else None
        by_dist = {}
        for v in range(n):
            by_dist.setdefault(dl[v], set()).add(h[v])
        commute = None
        if g["name"] in res35:
            commute = all(len(by_dist[j]) == 1 and 2 * next(iter(by_dist[j])) == 2 * E * res35[g["name"]][j] for j in res35[g["name"]])
        wrow.append({"graph": g["name"], "corners": n, "edges": E, "layers_equitable": cab is not None, "classes_of_the_equitable_partition": classes,
                     "return_time": str(ret), "hitting_by_distance": json.dumps({str(j): sorted(str(x) for x in vals) for j, vals in sorted(by_dist.items())}),
                     "quotient_equals_full_solve": check, "commute_equals_2E_times_stop35_resistance": commute})
    write(wrow, OUT / "walks.parquet")
    crow = []
    for name in ("tetrahedron", "octahedron", "cube", "icosahedron"):
        crow.append({"solid": name, "cover_time": cover_time(adjs[name]), "at_least": float(Fraction(exp["P1"]["cover_bounds"][name]["at_least"])),
                     "at_most": float(Fraction(exp["P1"]["cover_bounds"][name]["at_most"]))})
        print(f"    cover {name}: {crow[-1]['cover_time']:.9f} [{time.time() - t0:.0f}s]", flush=True)
    write(crow, OUT / "cover_times.parquet")
    print(f"  walks {[(r['graph'], r['return_time'], r['layers_equitable'], r['classes_of_the_equitable_partition'], r['quotient_equals_full_solve']) for r in wrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. ballot and Polya
    brow = []
    for a in range(1, 21):
        for b in range(0, a):
            if a + b <= 20:
                c = ballot_ahead(a, b)
                brow.append({"a": a, "b": b, "orders_with_A_ahead": c, "chance": str(Fraction(c, math.comb(a + b, a))), "equals_a_minus_b_over_a_plus_b": Fraction(c, math.comb(a + b, a)) == Fraction(a - b, a + b)})
    write(brow, OUT / "ballot.parquet")
    u = watson_integral()
    log["polya"] = {"u_by_integral": u, "u_watson": exp["P2"]["watson_u"], "return_chance": 1 - 1 / u}

    # ---- 3. Buffon, Cauchy, Crofton
    shapes = {s["name"]: s for s in load("data/coxeter/shapes.parquet") if s["name"]}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    N = 1_000_000
    crof = []
    y = rng.uniform(0, 1, N)
    th = rng.uniform(0, math.pi, N)
    half = 0.25 * np.abs(np.sin(th))
    hit = np.floor(y + half) != np.floor(y - half)
    crof.append({"body": "needle of length 1/2", "chance_of_meeting_a_line": float(hit.mean()), "standard_error": float(hit.std() / math.sqrt(N)), "expected": 1 / math.pi})
    for n in range(3, 13):
        P = coordinates(regular(2, [n, n]), 2)
        P = P - P.mean(axis=0)
        P = 0.4 * P / np.linalg.norm(P, axis=1).max()
        y = rng.uniform(0, 1, N)
        th = rng.uniform(0, 2 * math.pi, N)
        heights = np.outer(np.sin(th), P[:, 0]) + np.outer(np.cos(th), P[:, 1])          # the corners' heights after a turn
        top, bot = y + heights.max(axis=1), y + heights.min(axis=1)
        hit = np.floor(top) != np.floor(bot)
        crof.append({"body": f"regular {n}-gon", "chance_of_meeting_a_line": float(hit.mean()), "standard_error": float(hit.std() / math.sqrt(N)), "expected": exp["P3"]["hit_probability"][str(n)]})
    write(crof, OUT / "buffon.parquet")
    mrow = []
    for name in SOLIDS:
        f = {"tetrahedron": [4, 6, 4], "octahedron": [6, 12, 8], "cube": [8, 12, 6], "icosahedron": [12, 30, 20], "dodecahedron": [20, 30, 12]}[name]
        X = coordinates(regular(3, f), 3) / 2.0
        u_ = rng.normal(size=(N, 3))
        u_ /= np.linalg.norm(u_, axis=1, keepdims=True)
        proj = u_ @ X.T
        w = proj.max(axis=1) - proj.min(axis=1)
        mrow.append({"solid": name, "mean_width": float(w.mean()), "standard_error": float(w.std() / math.sqrt(N)), "twice_stop25_mean_curvature_radius": exp["P3"]["mean_width"][name]})
    write(mrow, OUT / "mean_widths.parquet")
    print(f"  ballot ok {all(r['equals_a_minus_b_over_a_plus_b'] for r in brow)}; Polya {log['polya']}; Buffon {[(r['body'], round(r['chance_of_meeting_a_line'], 5), round(r['expected'], 5)) for r in crof[:3]]}; widths {[(r['solid'], round(r['mean_width'], 5), round(r['twice_stop25_mean_curvature_radius'], 5)) for r in mrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Berry-Esseen
    drow = []
    for name, k in (("tetrahedron", 4), ("cube", 6), ("octahedron", 8), ("dodecahedron", 12), ("icosahedron", 20)):
        faces = np.arange(1, k + 1)
        mu, sig = faces.mean(), faces.std()
        rho = float(np.mean(np.abs(faces - mu) ** 3))
        worst_ratio = 0.0
        for n in range(1, 51):
            pmf = dice_sum(k, n)
            sums = np.arange(n, n * k + 1)
            F = np.cumsum(pmf)
            Phi = ndtr((sums - n * mu) / (sig * math.sqrt(n)))
            Dn = float(max(np.abs(F - Phi).max(), np.abs(F - pmf - Phi).max()))
            bound = 0.4748 * rho / (sig ** 3 * math.sqrt(n))
            worst_ratio = max(worst_ratio, Dn / bound)
            if n == 50:
                last = Dn
        drow.append({"die": name, "faces": k, "largest_distance_over_bound_n_1_to_50": worst_ratio, "sqrt_n_distance_at_50": last * math.sqrt(50),
                     "half_jump_limit": exp["P4"]["limit_sqrt_n_distance"][name]})
    write(drow, OUT / "berry_esseen.parquet")

    # ---- 5. Polya's urn
    urow = []
    for n in range(1, 31):
        dist = {0: Fraction(1)}
        for step in range(n):
            nxt = {}
            for r, p in dist.items():
                red, total = 1 + r, 2 + step
                nxt[r + 1] = nxt.get(r + 1, 0) + p * Fraction(red, total)
                nxt[r] = nxt.get(r, 0) + p * Fraction(total - red, total)
            dist = nxt
        urow.append({"draws": n, "all_equal_to_1_over_n_plus_1": all(dist.get(r, 0) == Fraction(1, n + 1) for r in range(n + 1)) and len(dist) == n + 1})
    write(urow, OUT / "polya_urn.parquet")
    red, total = np.full(100_000, 2.0), 3.0
    for _ in range(1000):
        red += rng.random(100_000) < red / total
        total += 1
    share = red / total
    log["urn"] = {"mean_share": float(share.mean()), "standard_error": float(share.std() / math.sqrt(len(share))), "variance": float(share.var()), "beta_variance": 1 / 18}

    # ---- 6. spanning trees, reliability
    trow = []
    for g in graphs:
        if g["vertices"] > 128:
            continue
        adj = adjs[g["name"]]
        n = len(adj)
        Lred = [[(len(adj[i]) if i == j else (-1 if j in adj[i] else 0)) for j in range(1, n)] for i in range(1, n)]
        det = bareiss_det(Lred)
        trow.append({"graph": g["name"], "corners": n, "spanning_trees": str(det), "from_stop20_eigenvalues": exp["P6"]["spanning_trees"][g["name"]],
                     "relative_difference": float(det / exp["P6"]["spanning_trees"][g["name"]] - 1)})
        print(f"    trees {g['name']}: {det} [{time.time() - t0:.0f}s]", flush=True)
    write(trow, OUT / "spanning_trees.parquet")
    rrow = []
    for name in ("tetrahedron", "octahedron", "cube"):
        adj = adjs[name]
        n = len(adj)
        edges = sorted({(min(a, b), max(a, b)) for a in range(n) for b in adj[a]})
        counts = [0] * (len(edges) + 1)
        for mask in range(1 << len(edges)):
            chosen = [edges[i] for i in range(len(edges)) if mask >> i & 1]
            if len(chosen) >= n - 1 and connected(n, chosen):
                counts[len(chosen)] += 1
        at_half = Fraction(sum(counts), 2 ** len(edges))
        rrow.append({"solid": name, "edges": len(edges), "connected_edge_sets_by_size": counts, "chance_connected_at_half": str(at_half), "lowest_coefficient": counts[n - 1]})
    write(rrow, OUT / "reliability.parquet")
    prow = []
    for name in ("icosahedron", "dodecahedron"):
        adj = adjs[name]
        n = len(adj)
        edges = sorted({(min(a, b), max(a, b)) for a in range(n) for b in adj[a]})
        for p in (0.3, 0.5, 0.7):
            keep = rng.random((100_000, len(edges))) < p
            ok = sum(connected(n, [e for e, k_ in zip(edges, row) if k_]) for row in keep)
            prow.append({"solid": name, "p": p, "chance_connected": ok / 100_000, "standard_error": math.sqrt((ok / 1e5) * (1 - ok / 1e5) / 1e5)})
    write(prow, OUT / "percolation.parquet")
    print(f"  Berry-Esseen {[(r['die'], round(r['largest_distance_over_bound_n_1_to_50'], 4), round(r['sqrt_n_distance_at_50'], 5), round(r['half_jump_limit'], 5)) for r in drow]}; urn {log['urn']}; reliability {[(r['solid'], r['chance_connected_at_half'], r['lowest_coefficient']) for r in rrow]}; percolation {[(r['solid'], r['p'], r['chance_connected']) for r in prow]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
