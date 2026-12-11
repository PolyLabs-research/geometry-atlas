"""Stop 29 build: functional analysis. Polytopes as unit balls and their polars, Khinchin's inequality and slices of
the cube, best constants on [0, 1], frames and Gram determinants, Lebesgue constants. Writes data/functional/."""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.functional import (barycentric, cube_slice, exact_det, facets_of, fejer_lebesgue, fine_grid, fourier_lebesgue, h1_kernel_diagonal, h1_kernel_diagonal_split, h1_kernel_pieces, interpolate, khinchin_means,
                              lebesgue_function, polar, power_gram, same_point_set)
from atlas.integraleq import green_kernel
from atlas.operators import volterra

OUT = Path("data/functional")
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
    rng = np.random.default_rng(29)
    names = [g["shape"] for g in load("data/globalanalysis/graph_spectra.parquet")]
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet") if s["shape"] in names}
    ball = {r["n"]: r["volume_of_unit_ball_in_dimension_n"] for r in load("data/special/sphere_constants.parquet")}

    # ---- 1. polytopes as unit balls; 4. frames and lines (the same loop)
    prow, frow, lrow = [], [], []
    for sid in names:
        s = shapes[sid]
        d, name = s["dim"], s["name"]
        ts = time.time()
        X = coordinates(sid, d)
        X = X - X.mean(axis=0)
        Q, vol, inradius, through = polar(X)
        Q2, vol_polar, _, _ = polar(Q)
        R = float(np.linalg.norm(X, axis=1).max())
        symmetric = same_point_set(X, -X) < 1e-9
        kind = "simplex" if (name in ("tetrahedron", "5-cell") or "simplex" in name) else "cube" if (name in ("cube", "tesseract") or "cube" in name) \
            else "cross-polytope" if (name in ("octahedron", "16-cell") or "orthoplex" in name) else "other"
        prow.append({"shape": sid, "name": name, "dim": d, "kind": kind, "corners": len(X), "stop1_f_vector": s["f_vector"], "corners_of_the_polar": len(Q),
                     "bipolar_error": same_point_set(Q2, X), "centrally_symmetric": bool(symmetric), "volume": vol, "volume_of_the_polar": vol_polar,
                     "volume_product": vol * vol_polar, "four_to_the_d_over_d_factorial": 4 ** d / math.factorial(d),
                     "simplex_value": (d + 1) ** (d + 1) / math.factorial(d) ** 2, "square_of_stop6_ball_volume": ball[d] ** 2, "circumradius": R, "inradius": inradius,
                     "circumradius_over_inradius": R / inradius, "facets_through_a_corner": int(through[0]), "the_same_at_every_corner": bool((through == through[0]).all()),
                     "seconds": round(time.time() - ts, 1)})
        S = X.T @ X
        G = X @ X.T
        frow.append({"shape": sid, "name": name, "dim": d, "corners": len(X), "largest_error_of_frame_operator_over_N_R2_over_d": float(np.abs(S / (len(X) * R * R / d) - np.eye(d)).max()),
                     "sum_of_squared_inner_products": float((G ** 2).sum()), "N2_R4_over_d": len(X) ** 2 * R ** 4 / d})
        U = X / np.linalg.norm(X, axis=1)[:, None]
        if symmetric:                                                 # one corner of each opposite pair
            keep = [i for i in range(len(U)) if tuple(np.round(U[i], 8)) > tuple(np.round(-U[i], 8))]
            U = U[keep]
        if len(U) <= 120:
            C = np.abs(U @ U.T)
            off = C[~np.eye(len(U), dtype=bool)]
            values = sorted({round(float(v), 9) for v in off})
            n_l = len(U)
            lrow.append({"name": name, "dim": d, "lines_or_vectors": n_l, "from": "opposite corners" if symmetric else "the corners themselves", "distinct_values_of_cos": values,
                         "largest_cos": float(off.max()), "welch_bound": math.sqrt((n_l - d) / (d * (n_l - 1))) if n_l > d else 0.0, "equiangular": len(values) == 1})
    write(prow, OUT / "polar_bodies.parquet")
    write(frow, OUT / "frames.parquet")
    write(lrow, OUT / "lines.parquet")
    d22 = load("data/quantum/designs.parquet")
    first = lambda r: (json.loads(r["frame_potentials_t_1_to_7"]) if isinstance(r["frame_potentials_t_1_to_7"], str) else r["frame_potentials_t_1_to_7"])[0]
    log["stop22_designs"] = {"rows": len(d22), "largest_error_of_first_frame_potential_times_dimension": float(max(abs(first(r) * r["dimension"] - 1) for r in d22))}
    print(f"  polars: {[(p['name'], p['corners_of_the_polar'], round(p['volume_product'], 6), round(p['circumradius_over_inradius'], 6), p['facets_through_a_corner'], p['seconds']) for p in prow]}; bipolar "
          f"{max(p['bipolar_error'] for p in prow):.1e}; frames {max(f['largest_error_of_frame_operator_over_N_R2_over_d'] for f in frow):.1e}; lines "
          f"{[(l['name'], l['lines_or_vectors'], l['distinct_values_of_cos'][:4], round(l['welch_bound'], 6)) for l in lrow if l['dim'] <= 4]}; {log['stop22_designs']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. Khinchin and slices of the cube
    A = rng.normal(size=(100000, 8))
    A = A / np.linalg.norm(A, axis=1)[:, None]
    means = khinchin_means(A)
    special = np.zeros((1, 8))
    special[0, :2] = 1 / math.sqrt(2)
    krow = [{"case": "100,000 random unit vectors in 8 dimensions: smallest mean", "value": float(means.min()), "expected": None},
            {"case": "the same: largest mean", "value": float(means.max()), "expected": None},
            {"case": "a = (1, 1, 0, ..., 0)/sqrt 2", "value": float(khinchin_means(special)[0]), "expected": 1 / math.sqrt(2)}]
    for n in (16, 400):
        krow.append({"case": f"a = (1, ..., 1)/sqrt n, n = {n}", "value": float(Fraction(n * math.comb(n, n // 2), 2 ** n)) / math.sqrt(n), "expected": math.sqrt(2 / PI) if n == 400 else None})
    write(krow, OUT / "khinchin.parquet")
    srow = []
    for d, dirs in ((3, [(1, 0, 0), (1, 1, 0), (1, 1, 1)]), (4, [(1, 0, 0, 0), (1, 1, 0, 0), (1, 1, 1, 0), (1, 1, 1, 1)]), (5, [(1, 1, 1, 1, 1)]), (6, [(1, 1, 1, 1, 1, 1)])):
        for a in dirs:
            k = sum(a)
            want = {1: 1.0, 2: math.sqrt(2), 3: 3 * math.sqrt(3) / 4, 4: 4 / 3, 5: math.sqrt(5) * 115 / 192, 6: math.sqrt(6) * 11 / 20}[k]
            srow.append({"dimension": d, "direction": str(a), "volume": cube_slice(a), "expected": want})
    write(srow, OUT / "cube_slices.parquet")
    rrow = []
    for d in (3, 4, 5, 6):
        vols = np.array([cube_slice(v) for v in rng.normal(size=(1000, d))])
        rrow.append({"dimension": d, "directions": 1000, "smallest_volume": float(vols.min()), "largest_volume": float(vols.max()), "mean_volume": float(vols.mean())})
    write(rrow, OUT / "random_slices.parquet")
    print(f"  Khinchin {[(k['case'][:28], k['value']) for k in krow]}; slices {[(s['dimension'], s['direction'], s['volume'], s['expected']) for s in srow]}; random {rrow} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. best constants on [0, 1]
    V = volterra(400)
    ev24 = next(g["eigenvalue"] for g in load("data/operators/green_eigenvalues.parquet") if g["n"] == 1)
    sv24 = next(g["singular_value"] for g in load("data/operators/volterra_singular_values.parquet") if g["k"] == 1)
    sv = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])
    crow = [{"condition": "u = 0 at both ends", "largest_ratio_of_norms": sv(V[:, 1:]), "expected": 1 / PI, "from_stop24": math.sqrt(ev24)},
            {"condition": "u = 0 at one end", "largest_ratio_of_norms": sv(V), "expected": 2 / PI, "from_stop24": sv24},
            {"condition": "u of mean zero", "largest_ratio_of_norms": sv(V[1:, :]), "expected": 1 / PI, "from_stop24": None}]
    write(crow, OUT / "string_constants.parquet")
    xs = np.linspace(0, 1, 201)[1:-1]
    k = np.arange(1, 21)
    coef = rng.normal(size=(10000, 20)) / k[None, :]
    U = coef @ np.sin(PI * np.outer(k, xs))                           # sine series: values on the grid
    norms = np.sqrt(((coef * k[None, :] * PI) ** 2).sum(axis=1) / 2)  # norm of the derivative
    ratio = np.abs(U) / norms[:, None]
    urow = []
    for x in (0.1, 0.25, 0.5, 0.75, 0.9):
        j = int(np.argmin(np.abs(xs - x)))
        tent_value, tent_norm = x * (1 - x), math.sqrt(x * (1 - x) ** 2 + (1 - x) * x ** 2)
        urow.append({"x": x, "tent_function_value_over_norm_of_derivative": tent_value / tent_norm, "sqrt_x_times_1_minus_x": math.sqrt(x * (1 - x)),
                     "sqrt_of_stop24_kernel_on_the_diagonal": math.sqrt(float(green_kernel(np.array(x), np.array(x)))), "largest_ratio_among_10000_sine_series": float(ratio[:, j].max())})
    write(urow, OUT / "sup_constants.parquet")
    log["sine_series"] = {"largest_ratio_anywhere": float(ratio.max()), "largest_excess_over_sqrt_x_1_minus_x": float((ratio - np.sqrt(xs * (1 - xs))[None, :]).max())}
    grid = np.linspace(0, 1, 201)
    K1 = h1_kernel_diagonal(grid)                                     # one polynomial basis: converges at the ends only (the kernel has a kink at x)
    K = np.array([h1_kernel_pieces(float(x))[0] for x in grid])       # polynomials on each side of x, joined continuously
    closed = lambda x: math.cosh(x) * math.cosh(1 - x) / math.sinh(1)
    hrow = [{"x": float(x), "squared_constant": float(K[j]), "expected": closed(float(x)), "with_one_polynomial_basis_first_used": float(K1[j])}
            for j, x in enumerate(grid) if j % 20 == 0]
    write(hrow, OUT / "h1_kernel.parquet")
    log["h1"] = {"largest_value_on_the_grid": float(K.max()), "where": float(grid[int(np.argmax(K))]), "best_constant": float(math.sqrt(K.max())),
                 "largest_error_on_201_points": float(max(abs(K[j] - closed(float(x))) for j, x in enumerate(grid))),
                 "with_6_functions_per_piece_instead_of_12": h1_kernel_pieces(0.5, 6)[0], "largest_condition_number": float(max(h1_kernel_pieces(float(x))[1] for x in grid)),
                 "largest_error_of_the_one_basis_method_first_used": float(max(abs(K1[j] - closed(float(x))) for j, x in enumerate(grid))),
                 "largest_error_of_the_second_method": float(max(abs(h1_kernel_diagonal_split(float(x), normal_equations=True) - closed(float(x))) for x in grid)),
                 "largest_error_of_the_second_method_with_a_least_norm_solve": float(max(abs(h1_kernel_diagonal_split(float(x)) - closed(float(x))) for x in grid))}
    print(f"  constants {crow}; sup {urow}; {log['sine_series']}; H1 {hrow} {log['h1']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Gram determinants
    drow = [{"size": n, "determinant": str(exact_det([[Fraction(1, i + j + 1) for j in range(n)] for i in range(n)]))} for n in range(1, 6)]
    write(drow, OUT / "hilbert_determinants.parquet")
    mrow = []
    for m, lam in ((5, [0, 1, 2, 3]), (1, [0, 4, 16, 64, 256]), (1, [0] + list(range(2, 13)))):
        d2 = exact_det(power_gram(lam + [m])) / exact_det(power_gram(lam))
        prod = Fraction(1, 2 * m + 1)
        for l in lam:
            prod *= Fraction(m - l, m + l + 1) ** 2
        mrow.append({"power": m, "span_of_powers": str(lam), "squared_distance_from_gram_determinants": str(d2), "squared_distance_from_the_product": str(prod), "equal": d2 == prod,
                     "distance": math.sqrt(float(d2))})
    write(mrow, OUT / "muntz_distances.parquet")

    # ---- 5. Lebesgue constants
    yrow = [{"n": n, "fourier_lebesgue_constant": fourier_lebesgue(n), "minus_4_over_pi_squared_log_2n_plus_1": fourier_lebesgue(n) - 4 / PI ** 2 * math.log(2 * n + 1),
             "fejer_constant": fejer_lebesgue(n)} for n in (1, 2, 5, 10, 100, 1000)]
    write(yrow, OUT / "fourier_lebesgue.parquet")
    runge = lambda x: 1 / (1 + 25 * x * x)
    irow = []
    for pts in (5, 11, 21):
        for kind, nodes in (("equally spaced", np.linspace(-1, 1, pts)), ("Chebyshev zeros", np.cos((2 * np.arange(pts) + 1) * PI / (2 * pts)))):
            x = fine_grid(nodes)
            lam = lebesgue_function(nodes, x)
            err = np.abs(interpolate(nodes, runge(nodes), x) - runge(x))
            irow.append({"points": pts, "nodes": kind, "lebesgue_constant": float(lam.max()), "where": float(x[int(np.argmax(lam))]), "largest_error_on_the_runge_function": float(err.max())})
    write(irow, OUT / "interpolation_lebesgue.parquet")
    print(f"  determinants {[d_['determinant'] for d_ in drow]}; Muntz {[(m_['power'], m_['equal'], m_['distance']) for m_ in mrow]}; Fourier {[(y['n'], y['fourier_lebesgue_constant'], y['minus_4_over_pi_squared_log_2n_plus_1'], y['fejer_constant']) for y in yrow]}; "
          f"interpolation {[(i_['points'], i_['nodes'][:5], i_['lebesgue_constant'], i_['largest_error_on_the_runge_function']) for i_ in irow]} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
