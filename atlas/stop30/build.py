"""Stop 30 build: measure and integration. Cantor sets and the staircase, self-similar sets on the atlas's shapes,
iterated integrals, concentration of measure, Haar measure on rotations. Writes data/measure/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import quad
from scipy.special import betainc, digamma, erf

from atlas.integraleq import symmetry_matrices
from atlas.measure import (cantor_cells_meeting, cantor_function, cantor_indices, chaos_game, correlation_dimension, fat_cantor_gaps, flake_maps, gauge_of_difference_body,
                           koch_maps, level_cells, menger_maps, random_quaternions)

OUT = Path("data/measure")
PI = math.pi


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
    rng = np.random.default_rng(30)

    # ---- 1. Cantor sets and the staircase
    crow = [{"k": k, "length_left_after_k_steps": (2 / 3) ** k, "closed_cells_of_length_3_to_minus_k_meeting_the_set": cantor_cells_meeting(k),
             "their_total_length": cantor_cells_meeting(k) / 3 ** k} for k in (1, 2, 5, 10, 15)]
    write(crow, OUT / "cantor_covers.parquet")
    unit = 2 ** 60
    gaps = fat_cantor_gaps(13, unit)
    frow = []
    for m in (8, 12, 16, 20):
        H = unit // 2 ** m
        inside = sum(max(0, (-(-b // H) - 2) - (a // H + 1) + 1) for a, b in gaps if b - a > H)
        upper = 1 - inside / 2 ** m
        frow.append({"m": m, "cells_inside_the_gaps": int(inside), "total_length_of_cells_meeting_the_set": upper, "excess_over_one_half": upper - 0.5,
                     "excess_over_sqrt_of_cell_length": (upper - 0.5) * 2 ** (m / 2)})
    write(frow, OUT / "fat_cantor_covers.parquet")
    edges = np.array(sorted(gaps), dtype=object)
    without_gap = 0
    for m in (8, 12):
        H = unit // 2 ** m
        starts = np.array([int(a) for a, _ in edges], dtype=float)
        ends = np.array([int(b) for _, b in edges], dtype=float)
        lo = np.arange(2 ** m, dtype=float) * H
        j = np.searchsorted(ends, lo, side="right")                    # first gap ending after the cell's left end
        without_gap += int((j >= len(starts)).sum() + (starts[np.minimum(j, len(starts) - 1)] >= lo + H)[j < len(starts)].sum())
    log["fat_cantor"] = {"removed_through_13_steps": float(sum(b - a for a, b in gaps) / unit), "one_half_minus_2_to_minus_14": 0.5 - 2.0 ** -14,
                         "cells_of_length_2_to_minus_8_and_2_to_minus_12_containing_no_piece_of_a_gap": without_gap}
    N = 3 ** 12
    mid = (np.arange(N) + 0.5) / N
    cv = cantor_function(mid)
    srow = [{"quantity": "integral of the staircase", "value": float(cv.mean()), "expected": 0.5}, {"quantity": "integral of its square", "value": float((cv ** 2).mean()), "expected": 0.3}]
    pts = (cantor_indices(20) + 0.5) / 3 ** 20                           # mid-points of the 2^20 intervals of step 20
    mean, second = float(pts.mean()), float((pts ** 2).mean() + (3.0 ** -20) ** 2 * (1 / 8 - 1 / 4))   # second moment of the measure inside each interval added
    srow += [{"quantity": "mean of Cantor's measure", "value": mean, "expected": 0.5}, {"quantity": "second moment of Cantor's measure", "value": second, "expected": 0.375}]
    for n in (0, 1, 5, 20):
        left = cantor_indices(n) / 3 ** n
        rise = len(left) * math.hypot(3.0 ** -n, 2.0 ** -n)
        flat = float((left[1:] - left[:-1] - 3.0 ** -n).sum())
        srow.append({"quantity": f"length of the graph of the approximation of step {n}", "value": rise + flat, "expected": 1 - (2 / 3) ** n + math.sqrt(1 + (4 / 9) ** n)})
    write(srow, OUT / "staircase.parquet")
    prod = math.prod(math.cos(2 * PI / 3 ** k) for k in range(1, 60))
    left = cantor_indices(20) / 3 ** 20
    urow = []
    for n in range(0, 7):
        t = 3.0 ** n
        s = t * 3.0 ** -20
        disc = np.exp(2j * PI * t * left).mean()                         # the 2^20 left ends of step 20
        small = 1 + 2j * PI * s * mean - (2 * PI * s) ** 2 * second / 2   # the transform of the shrunken measure inside each interval, from its own moments
        urow.append({"n": n, "size_of_the_coefficient_at_3_to_the_n": float(abs(disc * small)), "product_of_cosines": abs(prod)})
    write(urow, OUT / "cantor_fourier.parquet")
    print(f"  Cantor: {[(c['k'], c['their_total_length']) for c in crow]}; fat {[(f['m'], f['total_length_of_cells_meeting_the_set'], f['excess_over_sqrt_of_cell_length']) for f in frow]} {log['fat_cantor']}; "
          f"staircase {[(s['quantity'][:22], s['value'], s['expected']) for s in srow]}; Fourier {[u['size_of_the_coefficient_at_3_to_the_n'] for u in urow]} vs {abs(prod)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. self-similar sets
    shapes = load("data/coxeter/shapes.parquet")
    phi = (1 + math.sqrt(5)) / 2
    grow, flakes = [], {}
    for n in range(3, 13):
        s1 = next(s for s in shapes if s["dim"] == 2 and s["vertices"] == n and s["regular"])
        X = coordinates(s1["shape"], 2)
        X = X - X.mean(axis=0)
        edge = min((X[k] - X[0] for k in range(1, n)), key=lambda v: float(np.linalg.norm(v)))
        g = gauge_of_difference_body(X, edge)
        r = g / (1 + g)
        want = 1 / (2 * (1 + sum(math.cos(2 * PI * k / n) for k in range(1, n // 4 + 1))))
        grow.append({"shape": f"regular {n}-gon", "stop1_shape": s1["shape"], "corners": n, "size_of_an_edge_in_the_difference_body": g, "touching_ratio": r, "expected_ratio": want,
                     "similarity_dimension": math.log(n) / math.log(1 / r)})
        flakes[f"{n}-gon"] = (X, r)
    for name, want in (("tetrahedron", 0.5), ("octahedron", 0.5), ("cube", 0.5), ("icosahedron", 1 / (1 + phi)), ("dodecahedron", 1 / (2 + phi))):
        s1 = next(s for s in shapes if s["dim"] == 3 and s["name"] == name)
        X = coordinates(s1["shape"], 3)
        X = X - X.mean(axis=0)
        edge = min((X[k] - X[0] for k in range(1, len(X))), key=lambda v: float(np.linalg.norm(v)))
        g = gauge_of_difference_body(X, edge)
        r = g / (1 + g)
        grow.append({"shape": name, "stop1_shape": s1["shape"], "corners": len(X), "size_of_an_edge_in_the_difference_body": g, "touching_ratio": r, "expected_ratio": want,
                     "similarity_dimension": math.log(len(X)) / math.log(1 / r)})
        flakes[name] = (X, r)
    write(grow, OUT / "flake_ratios.parquet")
    sets = [("Cantor set", [(np.eye(1) / 3, np.array([0.0])), (np.eye(1) / 3, np.array([2 / 3]))], math.log(2) / math.log(3)),
            ("Koch curve", koch_maps(), math.log(4) / math.log(3)),
            ("Sierpinski triangle", flake_maps(*flakes["3-gon"]), math.log(3) / math.log(2)),
            ("pentagon flake", flake_maps(*flakes["5-gon"]), None), ("hexagon flake", flake_maps(*flakes["6-gon"]), None),
            ("Sierpinski carpet", menger_maps(2), math.log(8) / math.log(3)),
            ("Sierpinski tetrahedron", flake_maps(*flakes["tetrahedron"]), 2.0), ("octahedron flake", flake_maps(*flakes["octahedron"]), None),
            ("icosahedron flake", flake_maps(*flakes["icosahedron"]), None), ("dodecahedron flake", flake_maps(*flakes["dodecahedron"]), None),
            ("Menger sponge", menger_maps(3), math.log(20) / math.log(3))]
    drow = []
    for name, maps, dim in sets:
        ratio = float(abs(np.linalg.det(maps[0][0])) ** (1 / len(maps[0][1])))
        dim = dim if dim is not None else math.log(len(maps)) / math.log(1 / ratio)
        P = chaos_game(maps, 40000, rng)
        slope, fewest = correlation_dimension(P, 0.005 if P.shape[1] < 3 else 0.01, 0.15)
        drow.append({"set": name, "maps": len(maps), "ratio": ratio, "similarity_dimension": dim, "points": len(P), "dimension_from_pairs": slope,
                     "relative_difference": slope / dim - 1, "pairs_at_the_smallest_distance": fewest})
    write(drow, OUT / "correlation_dimensions.parquet")
    nrow = []
    for name, maps, base in (("Cantor set", sets[0][1], 2), ("Sierpinski carpet", menger_maps(2), 8), ("Menger sponge", menger_maps(3), 20)):
        for k in range(1, 6):
            cells, images = level_cells(maps, k)
            nrow.append({"set": name, "k": k, "cells_of_side_3_to_minus_k": cells, "expected": base ** k, "images_of_the_unit_cube": images})
    write(nrow, OUT / "cell_counts.parquet")
    print(f"  flakes: {[(g['shape'], round(g['touching_ratio'], 7), round(g['expected_ratio'], 7)) for g in grow]}; dimensions "
          f"{[(d['set'], round(d['dimension_from_pairs'], 4), round(d['similarity_dimension'], 4), f'{d['relative_difference']:+.3f}') for d in drow]}; cells "
          f"{[(n_['set'][:6], n_['k'], n_['cells_of_side_3_to_minus_k']) for n_ in nrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. integrals
    f = lambda x, y: (x * x - y * y) / (x * x + y * y) ** 2
    inner_y = lambda x: quad(lambda y: f(x, y), 0, 1, points=[min(x, 1.0)], epsabs=1e-12, epsrel=1e-11, limit=200)[0]
    inner_x = lambda y: quad(lambda x: f(x, y), 0, 1, points=[min(y, 1.0)], epsabs=1e-12, epsrel=1e-11, limit=200)[0]
    irow = [{"order": "first y, then x", "value": quad(inner_y, 0, 1, epsabs=1e-12, epsrel=1e-12, limit=200)[0], "expected": PI / 4},
            {"order": "first x, then y", "value": quad(inner_x, 0, 1, epsabs=1e-12, epsrel=1e-12, limit=200)[0], "expected": -PI / 4}]
    write(irow, OUT / "iterated_integrals.parquet")
    arow = []
    for e in (0.1, 0.01, 0.001):
        inner = lambda x: quad(lambda y: abs(f(x, y)), e, 1, points=[x], epsabs=1e-13, epsrel=1e-13, limit=200)[0]
        val = quad(inner, e, 1, points=[min(1.0, 3 * e), min(1.0, 30 * e)], epsabs=1e-11, epsrel=1e-11, limit=400)[0]
        arow.append({"e": e, "integral_of_the_absolute_value_over_e_1_squared": val, "expected": math.log(1 / e) - PI / 2 + 2 * math.atan(e)})
    write(arow, OUT / "absolute_integral.parquet")
    a = lambda m, n: 1 if m == n else -1 if m == n + 1 else 0
    log["double_series"] = {"sum_of_row_sums": sum(sum(a(m, n) for n in range(max(1, m - 1), m + 1)) for m in range(1, 201)),
                            "sum_of_column_sums": sum(sum(a(m, n) for m in range(n, n + 2)) for n in range(1, 201)), "terms": 200}
    sph = {r["n"]: r for r in load("data/special/sphere_constants.parquet")}
    th, w = np.polynomial.legendre.leggauss(60)
    th, w = PI / 2 * th, PI / 2 * w
    idrow = []
    for d in range(1, 11):
        gauss = sph[d - 1]["area_of_unit_n_sphere"] * math.gamma(d / 2) / 2
        slices = None if d == 1 else sph[d - 1]["volume_of_unit_ball_in_dimension_n"] * float((w * np.cos(th) ** d).sum())
        idrow.append({"d": d, "area_times_gamma_over_2": gauss, "pi_to_the_d_over_2": PI ** (d / 2), "volume_by_slices": slices, "stop6_volume": sph[d]["volume_of_unit_ball_in_dimension_n"]})
    write(idrow, OUT / "sphere_identities.parquet")
    lrow = []
    for n in (10, 100, 1000):
        val = quad(lambda x: n * x ** (n - 1) / (1 + x), 0, 1, points=[max(0.0, 1 - 50 / n), max(0.0, 1 - 5 / n)], epsabs=1e-14, epsrel=1e-14, limit=400)[0]
        lrow.append({"family": "n x^(n-1)/(1 + x) on [0, 1]", "n": n, "integral": val, "expected": n / 2 * float(digamma((n + 1) / 2) - digamma(n / 2)), "largest_value": n / 2})
    for n in (1, 10, 100):
        val = quad(lambda x: n * n * x * math.exp(-n * x), 0, math.inf, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
        lrow.append({"family": "n^2 x e^(-n x) on x > 0", "n": n, "integral": val, "expected": 1.0, "largest_value": n / math.e})
    write(lrow, OUT / "limits_of_integrals.parquet")
    print(f"  integrals: {irow}; absolute {arow}; {log['double_series']}; identities {max(abs(r['area_times_gamma_over_2'] - r['pi_to_the_d_over_2']) for r in idrow):.1e} "
          f"{max(abs(r['volume_by_slices'] - r['stop6_volume']) for r in idrow if r['volume_by_slices']):.1e}; limits {[(l['n'], l['integral'], l['expected']) for l in lrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. concentration
    prow = []
    for d in (2, 3, 10, 100, 1000):
        wgt = lambda t: math.sin(t) ** (d - 2)
        a_, b_ = max(0.0, PI / 2 - 14 / math.sqrt(d)), min(PI, PI / 2 + 14 / math.sqrt(d))
        q = lambda fn: quad(fn, a_, b_, points=[PI / 2], epsabs=0, epsrel=1e-13, limit=400)[0]
        norm = q(wgt)
        var = q(lambda t: math.cos(t) ** 2 * wgt(t)) / norm
        c = 2 / math.sqrt(d)
        if c >= 1:
            band = 1.0
        else:
            band = quad(wgt, math.acos(c), math.acos(-c), points=[PI / 2], epsabs=0, epsrel=1e-13, limit=400)[0] / norm
        n_s = 1000000
        g1 = rng.normal(size=n_s)
        x1 = g1 / np.sqrt(g1 ** 2 + rng.chisquare(d - 1, size=n_s))
        hit = np.abs(x1) <= c
        prow.append({"d": d, "variance": var, "one_over_d": 1 / d, "band_measure": band, "incomplete_beta": float(betainc(0.5, (d - 1) / 2, min(1.0, 4 / d))), "sampled_band": float(hit.mean()),
                     "standard_error": float(math.sqrt(max(hit.mean() * (1 - hit.mean()), 1e-12) / n_s)), "sampled_variance": float(x1.var())})
    write(prow, OUT / "sphere_coordinate.parquet")
    write([{"d": d, "share_of_the_ball_in_the_outer_shell_of_thickness_1_over_d": 1 - (1 - 1 / d) ** d, "one_minus_1_over_e": 1 - 1 / math.e} for d in (3, 10, 100, 1000)], OUT / "shells.parquet")
    brow = []
    for d in range(2, 11):
        exact = sph[d]["volume_of_unit_ball_in_dimension_n"] / 2 ** d
        if d <= 6:
            pts = rng.random((1000000, d)) - 0.5
            p = float(((pts ** 2).sum(axis=1) <= 0.25).mean())
            se = math.sqrt(p * (1 - p) / 1000000)
        else:
            p, se = None, None
        brow.append({"d": d, "stop6_ball_volume_over_2_to_the_d": exact, "sampled_share": p, "standard_error": se})
    write(brow, OUT / "cube_and_ball.parquet")
    pts = rng.random((200000, 100)) - 0.5
    log["cube_d_100"] = {"share_nearer_the_centre_than_sqrt_d_over_12": float(((pts ** 2).sum(axis=1) <= 100 / 12).mean()), "points": 200000,
                         "mean_distance": float(np.sqrt((pts ** 2).sum(axis=1)).mean()), "sqrt_d_over_12": math.sqrt(100 / 12), "spread_of_distance": float(np.sqrt((pts ** 2).sum(axis=1)).std())}
    print(f"  concentration: {[(p['d'], p['variance'], p['band_measure'], p['incomplete_beta'], p['sampled_band'], p['standard_error']) for p in prow]}; cube {[(b['d'], b['stop6_ball_volume_over_2_to_the_d'], b['sampled_share']) for b in brow]}; "
          f"{log['cube_d_100']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Haar measure
    Q = random_quaternions(1000000, rng)
    angle = 2 * np.arccos(np.abs(Q[:, 0]))
    se = lambda v: float(v.std() / math.sqrt(len(v)))
    quarter = (angle <= PI / 2).astype(float)
    hrow = [{"quantity": "mean angle of a random rotation", "value": float(angle.mean()), "expected": PI / 2 + 2 / PI, "standard_error": se(angle)},
            {"quantity": "probability of at most a quarter turn", "value": float(quarter.mean()), "expected": 0.5 - 1 / PI, "standard_error": se(quarter)},
            {"quantity": "mean of the trace", "value": float((1 + 2 * np.cos(angle)).mean()), "expected": 0.0, "standard_error": se(1 + 2 * np.cos(angle))},
            {"quantity": "mean of the squared trace", "value": float(((1 + 2 * np.cos(angle)) ** 2).mean()), "expected": 1.0, "standard_error": se((1 + 2 * np.cos(angle)) ** 2)}]
    write(hrow, OUT / "random_rotations.parquet")
    alpha = np.arccos(np.clip(Q[:, 0], -1, 1))
    xg, wg = np.polynomial.legendre.leggauss(64)
    xg, wg = PI / 2 * (xg + 1), PI / 2 * wg
    spins = (0, 0.5, 1, 1.5, 2)
    chi = lambda j, a_: np.sin((2 * j + 1) * a_) / np.sin(a_)
    chrow = []
    for i, j in enumerate(spins):
        for k in spins[i:]:
            exact = float((wg * 2 / PI * np.sin((2 * j + 1) * xg) * np.sin((2 * k + 1) * xg)).sum())
            prod_ = chi(j, alpha) * chi(k, alpha)
            chrow.append({"j": j, "k": k, "by_quadrature": exact, "expected": 1.0 if j == k else 0.0, "sampled": float(prod_.mean()), "standard_error": se(prod_)})
    write(chrow, OUT / "su2_characters.parquet")
    rrow = []
    for name in ("tetrahedron", "octahedron", "cube", "icosahedron", "dodecahedron"):
        s1 = next(s for s in shapes if s["dim"] == 3 and s["name"] == name)
        X = coordinates(s1["shape"], 3)
        X = X - X.mean(axis=0)
        G = symmetry_matrices(X)
        Rm = G[np.linalg.det(G) > 0]
        tr = np.einsum("gii->g", Rm)
        ang = np.degrees(np.arccos(np.clip((tr - 1) / 2, -1, 1)))
        vals, cnt = np.unique(np.round(ang).astype(int), return_counts=True)
        fixed = [(np.linalg.norm(X @ g.T - X, axis=1) < 1e-8).sum() for g in Rm]
        rrow.append({"solid": name, "stop1_shape": s1["shape"], "all_symmetries": len(G), "rotations": len(Rm), "mean_trace": float(tr.mean()), "mean_squared_trace": float((tr ** 2).mean()),
                     "mean_number_of_corners_left_in_place": float(np.mean(fixed)), "angles_in_degrees": json.dumps({str(int(v)): int(c) for v, c in zip(vals, cnt)}),
                     "share_turning_at_most_a_quarter": float((ang <= 90 + 1e-6).mean())})
    write(rrow, OUT / "solid_rotation_groups.parquet")
    print(f"  Haar: {[(h['quantity'][:20], h['value'], h['expected'], h['standard_error']) for h in hrow]}; characters quad {max(abs(c['by_quadrature'] - c['expected']) for c in chrow):.1e}, sampled worst "
          f"{max(abs(c['sampled'] - c['expected']) / c['standard_error'] for c in chrow if c['standard_error'] > 0):.2f} sigma; groups {[(r['solid'], r['rotations'], r['mean_trace'], r['mean_squared_trace'], r['mean_number_of_corners_left_in_place'], r['angles_in_degrees']) for r in rrow]} "
          f"[{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
