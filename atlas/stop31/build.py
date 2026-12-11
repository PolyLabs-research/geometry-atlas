"""Stop 31 build: real functions. Nowhere differentiable functions, variation, convex duality on the polytopes,
inequalities, the arithmetic-geometric mean, Thomae's function. Writes data/realfun/."""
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
from scipy.optimize import minimize_scalar
from scipy.spatial import ConvexHull
from scipy.special import ellipk

from atlas.functional import facets_of, polar
from atlas.integraleq import solid_measures
from atlas.measure import cantor_function, cantor_indices
from atlas.realfun import (agm_steps, box_slope, convergent, legendre, question_mark_from_quotients, smallest_denominator, staircase_exact, stern_brocot_level, stern_brocot_slope, structure_slope,
                           takagi, takagi_dyadic, variation_x_power_sin, weierstrass_grid)

OUT = Path("data/realfun")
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
    rng = np.random.default_rng(31)

    # ---- 1. nowhere differentiable functions
    trow = []
    for m in (4, 8, 12, 16):
        T = takagi_dyadic(m)
        slopes = np.diff(T) // 2 ** m
        k = np.arange(2 ** m)
        ones = np.zeros(2 ** m, dtype=np.int64)
        for b in range(m):
            ones += (k >> b) & 1
        integral = Fraction(int(T[:-1].sum() + T[1:].sum()), 2 * 4 ** m * 2 ** m)                   # trapezoid rule, exact for the partial sum
        trow.append({"m": m, "intervals": 2 ** m, "slopes_equal_the_sums_of_signs": bool(np.array_equal(slopes, m - 2 * ones) and np.array_equal(np.diff(T), slopes * 2 ** m)),
                     "mean_slope": float(slopes.mean()), "variance_of_slopes": float((slopes.astype(float) ** 2).mean()), "largest_slope": int(slopes.max()),
                     "one_half_minus_integral_of_the_partial_sum": str(Fraction(1, 2) - integral), "T_at_2_to_minus_m_times_2_to_the_m": float(T[1] / 2 ** m)})
    write(trow, OUT / "takagi_slopes.parquet")
    log["takagi"] = {"T_at_one_third": float(takagi(np.array([1 / 3]))[0]), "largest_error_of_T_at_2_to_minus_m": float(max(abs(takagi(np.array([2.0 ** -m]))[0] - m * 2.0 ** -m) for m in range(1, 21))),
                     "largest_value_on_the_grid_of_step_2_to_minus_16": float(takagi_dyadic(16).max() / 4 ** 16)}
    K = 12
    W = weierstrass_grid(K)
    hs, means = structure_slope(W, 3, K, range(2, 9))
    bs, counts = box_slope(W, 3, K, range(3, 8))
    Tg = takagi_dyadic(18) / 4.0 ** 18
    ths, tmeans = structure_slope(Tg, 2, 18, range(6, 13))
    tbs, tcounts = box_slope(Tg, 2, 18, range(6, 13))
    alpha = math.log(2) / math.log(3)
    rrow = [{"function": "Weierstrass", "quantity": "exponent of the mean change over a step", "value": hs, "expected": alpha},
            {"function": "Weierstrass", "quantity": "box-counting slope of the graph", "value": bs, "expected": 2 - alpha},
            {"function": "Takagi", "quantity": "exponent of the mean change over a step", "value": ths, "expected": None},
            {"function": "Takagi", "quantity": "box-counting slope of the graph", "value": tbs, "expected": None}]
    write(rrow, OUT / "roughness.parquet")
    log["weierstrass"] = {"grid": 3 ** K, "mean_changes": means, "box_counts": counts, "largest_value": float(W.max()), "value_at_0": float(W[0])}
    print(f"  Takagi {[(t['m'], t['slopes_equal_the_sums_of_signs'], t['variance_of_slopes'], t['one_half_minus_integral_of_the_partial_sum']) for t in trow]} {log['takagi']}; roughness {[(r['function'], r['value']) for r in rrow]} "
          f"[{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. variation
    vrow = []
    for a in (1, 2):
        V, n_roots = variation_x_power_sin(a, [1e-2, 1e-3, 1e-4, 1e-5])
        for e, v in V.items():
            vrow.append({"function": "x sin(1/x)" if a == 1 else "x^2 sin(1/x)", "e": e, "variation_on_e_1": v, "turning_points": n_roots})
    write(vrow, OUT / "variation.parquet")
    srow = []
    for n in (5, 10, 20):
        idx = cantor_indices(n)
        left, right = idx / 3.0 ** n, (idx + 1) / 3.0 ** n
        rise_float = cantor_function(right) - cantor_function(left)       # stop 30's floating-point tool: not accurate enough at steps 10 and 20
        rise = staircase_exact(idx + 1, n) - staircase_exact(idx, n)      # whole numbers of 2^-n
        total_rise = Fraction(int(rise.sum()), 2 ** n)
        srow.append({"n": n, "intervals": len(idx), "total_length": float(Fraction(len(idx), 3 ** n)), "two_thirds_to_the_n": (2 / 3) ** n, "total_rise_of_the_staircase": float(total_rise),
                     "every_interval_rises_by_2_to_minus_n": bool((rise == 1).all()),
                     "total_length_of_the_images_under_x_plus_staircase": float(Fraction(len(idx), 3 ** n) + total_rise), "total_rise_with_the_floating_point_tool_first_used": float(rise_float.sum())})
    write(srow, OUT / "staircase_variation.parquet")
    cases = [("(sqrt 5 - 1)/2", [1] * 80, Fraction(2, 3)), ("sqrt 2 - 1", [2] * 60, Fraction(2, 5)), ("1/3", [3], Fraction(1, 4)), ("1/2", [2], Fraction(1, 2)), ("(sqrt 29 - 5)/2", [5] * 40, None)]
    qrow = [{"x": name, "value": float(convergent(cf)), "question_mark": float(question_mark_from_quotients(cf)), "expected": None if want is None else float(want)} for name, cf, want in cases]
    write(qrow, OUT / "question_mark.parquet")
    p, q = stern_brocot_level(22)
    x = p / q
    lower, upper = float((x[:-1] ** 2).mean()), float((x[1:] ** 2).mean())
    mrow = [{"moment": 1, "lower_sum": float(x[:-1].mean()), "upper_sum": float(x[1:].mean()), "middle": float((x[:-1].mean() + x[1:].mean()) / 2), "expected": 0.5},
            {"moment": 2, "lower_sum": lower, "upper_sum": upper, "middle": (lower + upper) / 2, "expected": 0.290926}]
    write(mrow, OUT / "question_mark_moments.parquet")
    lrow = []
    for name, cf, depths in (("(sqrt 5 - 1)/2", [1] * 400, (10, 20, 40, 80)), ("(sqrt 29 - 5)/2", [5] * 120, (50, 100, 200, 400)), ("sqrt 2 - 1", [2] * 300, (10, 20, 40, 80))):
        xq = convergent(cf)
        for dpt in depths:
            slope, _, _ = stern_brocot_slope(xq, dpt)
            lrow.append({"x": name, "depth": dpt, "slope_of_the_question_mark_over_the_interval": slope})
    write(lrow, OUT / "question_mark_slopes.parquet")
    print(f"  variation {[(v['function'], v['e'], round(v['variation_on_e_1'], 6)) for v in vrow]}; staircase {srow}; ? {[(q_['x'], q_['question_mark']) for q_ in qrow]}; moments {mrow}; slopes "
          f"{[(l['x'][:8], l['depth'], l['slope_of_the_question_mark_over_the_interval']) for l in lrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. convex duality
    yrow = []
    for pw in (1.5, 2.0, 3.0, 4.0):
        qw = pw / (pw - 1)
        for y in (0.5, 1.0, 2.0):
            res = minimize_scalar(lambda x: -(x * y - x ** pw / pw), bounds=(0, 50), method="bounded", options={"xatol": 1e-13})
            yrow.append({"p": pw, "q": qw, "y": y, "transform": float(-res.fun), "y_to_the_q_over_q": y ** qw / qw})
    write(yrow, OUT / "young.parquet")
    xs = np.linspace(-2.5, 2.5, 2001)
    fs = (xs ** 2 - 1) ** 2
    ys = np.linspace(-45, 45, 9001)
    fstar = legendre(xs, fs, ys)
    pts = np.array([0.0, 0.5, -0.5, 1.0, 1.5])
    env = legendre(ys, fstar, pts)
    erow = [{"x": float(x), "function": float((x * x - 1) ** 2), "twice_transformed": float(v), "expected": 0.0 if abs(x) <= 1 else float((x * x - 1) ** 2)} for x, v in zip(pts, env)]
    write(erow, OUT / "convex_envelope.parquet")
    names = [g["shape"] for g in load("data/globalanalysis/graph_spectra.parquet")]
    shapes_all = load("data/coxeter/shapes.parquet")
    shapes = {s["shape"]: s for s in shapes_all if s["shape"] in names}
    grow = []
    for sid in names:
        s = shapes[sid]
        X = coordinates(sid, s["dim"])
        X = X - X.mean(axis=0)
        Q = polar(X)[0]
        a, b, _ = facets_of(Q)
        Y = rng.normal(size=(20, s["dim"]))
        support = (Y @ X.T).max(axis=1)
        gauge = (Y @ a.T / b[None, :]).max(axis=1)
        grow.append({"shape": sid, "name": s["name"], "dim": s["dim"], "corners": len(X), "facets_of_the_polar": len(b), "largest_difference_support_minus_gauge_of_polar": float(np.abs(support - gauge).max())})
    write(grow, OUT / "support_and_gauge.parquet")
    prow = []
    for n in range(3, 9):
        Vn = np.array([[math.cos(2 * PI * k / n), math.sin(2 * PI * k / n)] for k in range(n)])
        a, b, _ = facets_of(Vn)
        ang = np.concatenate([np.linspace(0, 2 * PI, 7200, endpoint=False), 2 * PI * np.arange(n) / n])
        Udir = np.column_stack([np.cos(ang), np.sin(ang)])
        gU = (Udir @ a.T / b[None, :]).max(axis=1)
        Y = rng.normal(size=(20, 2))
        sup = (np.maximum(Y @ Udir.T, 0.0) ** 2 / (2 * gU[None, :] ** 2)).max(axis=1)   # along a direction with u.y < 0 the best multiple is 0
        sup_first = ((Y @ Udir.T) ** 2 / (2 * gU[None, :] ** 2)).max(axis=1)              # the check as first written: wrong when the polygon is not symmetric
        half_h2 = 0.5 * (Y @ Vn.T).max(axis=1) ** 2
        prow.append({"n": n, "largest_difference": float(np.abs(sup - half_h2).max()), "points": 20, "largest_difference_with_the_check_first_written": float(np.abs(sup_first - half_h2).max())})
    write(prow, OUT / "legendre_polygons.parquet")
    print(f"  duality: Young {max(abs(y_['transform'] - y_['y_to_the_q_over_q']) for y_ in yrow):.1e}; envelope {[(e_['x'], round(e_['twice_transformed'], 6)) for e_ in erow]}; support {max(g_['largest_difference_support_minus_gauge_of_polar'] for g_ in grow):.1e}; "
          f"polygons {max(p_['largest_difference'] for p_ in prow):.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. inequalities
    powers = (-2, -1, 0, 1, 2, 4)
    viol = {"harmonic <= geometric <= arithmetic": 0, "power means increase": 0, "Cartwright-Field bounds": 0}
    tightest = 1.0
    for d in range(2, 11):
        Xv = np.exp(rng.normal(size=(100000 // 9 + 1, d)))
        means = [np.exp(np.log(Xv).mean(axis=1)) if pw == 0 else (Xv ** pw).mean(axis=1) ** (1 / pw) for pw in powers]
        viol["harmonic <= geometric <= arithmetic"] += int(((means[1] > means[2] * (1 + 1e-12)) | (means[2] > means[3] * (1 + 1e-12))).sum())
        viol["power means increase"] += int(sum((means[i] > means[i + 1] * (1 + 1e-12)).sum() for i in range(len(powers) - 1)))
        var = Xv.var(axis=1)
        gap = means[3] - means[2]
        viol["Cartwright-Field bounds"] += int(((gap < var / (2 * Xv.max(axis=1)) * (1 - 1e-12)) | (gap > var / (2 * Xv.min(axis=1)) * (1 + 1e-12))).sum())
        tightest = min(tightest, float((gap / (var / (2 * Xv.min(axis=1)))).max()))
    ab = np.exp(rng.normal(size=(100000, 2)))
    logmean = (ab[:, 1] - ab[:, 0]) / np.log(ab[:, 1] / ab[:, 0])
    viol["geometric <= logarithmic <= arithmetic"] = int(((np.sqrt(ab.prod(axis=1)) > logmean * (1 + 1e-12)) | (logmean > ab.mean(axis=1) * (1 + 1e-12))).sum())
    hold_worst, hold_eq = 0.0, 0.0
    for pw in (1.5, 2.0, 3.0):
        qw = pw / (pw - 1)
        xh, yh = rng.normal(size=(100000, 10)), rng.normal(size=(100000, 10))
        ratio = np.abs(xh * yh).sum(axis=1) / ((np.abs(xh) ** pw).sum(axis=1) ** (1 / pw) * (np.abs(yh) ** qw).sum(axis=1) ** (1 / qw))
        hold_worst = max(hold_worst, float(ratio.max()))
        ye = np.abs(xh[:1000]) ** (pw - 1)
        req = np.abs(xh[:1000] * ye).sum(axis=1) / ((np.abs(xh[:1000]) ** pw).sum(axis=1) ** (1 / pw) * (ye ** qw).sum(axis=1) ** (1 / qw))
        hold_eq = max(hold_eq, float(np.abs(req - 1).max()))
    perms = np.array(list(itertools.permutations(range(7))))
    rearr_ok = 0
    for _ in range(100):
        xv, yv = np.sort(rng.normal(size=7)), rng.normal(size=7)
        sums = (xv[None, :] * yv[perms]).sum(axis=1)
        ys_ = np.sort(yv)
        rearr_ok += int(abs(sums.max() - xv @ ys_) < 1e-12 and abs(sums.min() - xv @ ys_[::-1]) < 1e-12)
    irow = [{"inequality": k, "cases": 100000 if "logarithmic" in k else 100008, "exceptions": v, "note": None} for k, v in viol.items()]
    irow += [{"inequality": "Holder, p = 1.5, 2, 3", "cases": 300000, "exceptions": int(hold_worst > 1 + 1e-12), "note": f"largest ratio {hold_worst:.6f}; equality case off by {hold_eq:.1e}"},
             {"inequality": "rearrangement, 7 entries, all 5,040 orderings", "cases": 100, "exceptions": 100 - rearr_ok, "note": None}]
    write(irow, OUT / "inequalities.parquet")
    log["inequalities"] = {"largest_holder_ratio": hold_worst, "holder_equality_error": hold_eq, "largest_gap_over_upper_bound": tightest}
    qrow2 = []
    for n in range(3, 13):
        s1 = next(s for s in shapes_all if s["dim"] == 2 and s["vertices"] == n and s["regular"])
        P = coordinates(s1["shape"], 2)
        hull = ConvexHull(P)
        qrow2.append({"shape": f"regular {n}-gon", "stop1_shape": s1["shape"], "quotient": float(4 * PI * hull.volume / hull.area ** 2), "expected": (PI / n) / math.tan(PI / n)})
    solids = {}
    VS = {"tetrahedron": (1 / (6 * math.sqrt(2)), math.sqrt(3)), "cube": (1.0, 6.0), "octahedron": (math.sqrt(2) / 3, 2 * math.sqrt(3)),
          "dodecahedron": ((15 + 7 * math.sqrt(5)) / 4, 3 * math.sqrt(25 + 10 * math.sqrt(5))), "icosahedron": (5 * (3 + math.sqrt(5)) / 12, 5 * math.sqrt(3))}
    for name in ("tetrahedron", "cube", "octahedron", "dodecahedron", "icosahedron"):
        s1 = next(s for s in shapes_all if s["dim"] == 3 and s["name"] == name)
        X = coordinates(s1["shape"], 3)
        X = X - X.mean(axis=0)
        X = X / min(float(np.linalg.norm(X[0] - X[k])) for k in range(1, len(X)))
        solids[name] = X
        meas = solid_measures(X)
        qrow2.append({"shape": name, "stop1_shape": s1["shape"], "quotient": float(36 * PI * meas["volume"] ** 2 / meas["area"] ** 3), "expected": 36 * PI * VS[name][0] ** 2 / VS[name][1] ** 3})
    write(qrow2, OUT / "isoperimetric.parquet")
    vol = lambda A, B, t: float(ConvexHull((A[:, None, :] + t * B[None, :, :]).reshape(-1, 3)).volume)
    srow2 = []
    order = list(solids)
    for i, na in enumerate(order):
        for nb in order[i:]:
            A, B = solids[na], solids[nb]
            ts = [0.5, 1.0, 2.0]
            vA, vB = float(ConvexHull(A).volume), float(ConvexHull(B).volume)
            vals = [vA] + [vol(A, B, t) for t in ts]
            c = np.linalg.solve(np.vander([0.0] + ts, 4, increasing=True), np.array(vals))
            pred3 = float(np.polyval(c[::-1], 3.0))
            V1, V2 = c[1] / 3, c[2] / 3
            srow2.append({"A": na, "B": nb, "volume_A": vA, "volume_B": vB, "V_AAB": float(V1), "V_ABB": float(V2), "cubic_coefficient_over_volume_B": float(c[3] / vB),
                          "relative_error_of_the_cubic_at_t_3": float(pred3 / vol(A, B, 3.0) - 1),
                          "brunn_minkowski_gap": float(vals[2] ** (1 / 3) - vA ** (1 / 3) - vB ** (1 / 3)),
                          "minkowski_ratio_V1_cubed": float(V1 ** 3 / (vA ** 2 * vB)), "minkowski_ratio_V2_cubed": float(V2 ** 3 / (vB ** 2 * vA)),
                          "alexandrov_fenchel_ratio_1": float(V1 ** 2 / (vA * V2)), "alexandrov_fenchel_ratio_2": float(V2 ** 2 / (vB * V1))})
    write(srow2, OUT / "minkowski_sums.parquet")
    print(f"  inequalities {[(i_['inequality'][:24], i_['exceptions']) for i_ in irow]} {log['inequalities']}; isoperimetric {max(abs(q_['quotient'] - q_['expected']) for q_ in qrow2):.1e} "
          f"{[(q_['shape'], round(q_['quotient'], 6)) for q_ in qrow2 if 'gon' not in q_['shape']]}; sums {[(s_['A'][:4], s_['B'][:4], round(s_['brunn_minkowski_gap'], 5), round(s_['minkowski_ratio_V1_cubed'], 4), round(s_['alexandrov_fenchel_ratio_1'], 4), f'{s_['relative_error_of_the_cubic_at_t_3']:.0e}') for s_ in srow2]} "
          f"[{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. the arithmetic-geometric mean
    steps = agm_steps(1.0, math.sqrt(2))
    gap = lambda n: (steps[n][0] - steps[n][1]) / 2
    arow = [{"step": n, "a": a_, "b": b_, "half_gap": gap(n), "error_of_the_predicted_relation": None if n == 0 else abs(gap(n) - gap(n - 1) ** 2 / (4 * a_)),
             "error_of_gap_squared_over_2_a_plus_b": None if n == 0 else abs(gap(n) - gap(n - 1) ** 2 / (2 * (a_ + b_)))} for n, (a_, b_) in enumerate(steps[:6])]
    write(arow, OUT / "agm.parquet")
    cap = next(r["capacity"] for r in load("data/integraleq/polygon_capacity.parquet") if r["n"] == 4)
    tme = next(r["time"] for r in load("data/integraleq/descent_times.parquet") if r["curve"].startswith("circle") and r["start"] == "90 degrees")
    a_half = agm_steps(1.0, math.sqrt(0.5))[-1][0]
    log["agm"] = {"agm_1_sqrt_2": steps[-1][0], "gauss_constant": 1 / steps[-1][0], "stop25_capacity_of_the_square": cap, "relative_difference": cap * steps[-1][0] - 1,
                  "pi_over_2_agm_1_sqrt_half": PI / (2 * a_half), "K_of_one_half": float(ellipk(0.5)), "pi_over_agm": PI / a_half, "stop25_time_on_the_circle_from_90_degrees": tme}

    # ---- 6. Thomae's function
    hrow = []
    for N in (100, 1000, 10000):
        qs = np.array([smallest_denominator(k, N, k + 1, N) for k in range(N)])
        upper = float((1 / qs).sum() / N)
        hrow.append({"N": N, "upper_sum": upper, "upper_sum_times_sqrt_N": upper * math.sqrt(N), "lower_sum": 0.0, "largest_smallest_denominator": int(qs.max()), "cells_holding_a_fraction_with_denominator_at_most_10": int((qs <= 10).sum())})
    brute = [min(q_ for q_ in range(1, 200) if math.ceil(Fraction(k, 100) * q_) <= math.floor(Fraction(k + 1, 100) * q_)) for k in range(100)]
    log["thomae_check"] = {"cells_checked_by_search_at_N_100": 100, "agree": bool(brute == [smallest_denominator(k, 100, k + 1, 100) for k in range(100)])}
    write(hrow, OUT / "thomae.parquet")
    print(f"  agm {arow[1:5]} {log['agm']}; Thomae {hrow} {log['thomae_check']} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
