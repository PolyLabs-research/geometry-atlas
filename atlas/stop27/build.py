"""Stop 27 build: dynamical systems and ergodic theory. Rotations and continued fractions, the logistic map, shifts
and the cat map, billiards, the Lorenz equations. Writes data/dynamics/."""
from __future__ import annotations

import json
import math
import random
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import ConvexHull

from atlas.dynamics import (bisect_all, cat_grid_period, cat_periodic_points, clusters, continued_fraction, ellipse_billiard, gap_lengths, iterate, lorenz_jacobian,
                            lorenz_lyapunov, polygon_billiard, sign_change_roots, stadium_billiard, superstable)
from atlas.ode import padd, pmul
from atlas.operators import gauss_taylor

OUT = Path("data/dynamics")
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
    golden = (math.sqrt(5) - 1) / 2

    # ---- 1. rotations and continued fractions
    grow = []
    for name, alpha in (("(sqrt 5 - 1)/2", golden), ("sqrt 2 - 1", math.sqrt(2) - 1), ("pi - 3", PI - 3), ("e - 2", math.e - 2)):
        G = gap_lengths(alpha, 2000)
        three = [g for g in G if len(g) == 3]
        grow.append({"rotation": name, "largest_number_of_lengths": max(len(g) for g in G), "cases_with_three_lengths": len(three),
                     "cases_with_two_lengths": sum(len(g) == 2 for g in G), "cases_with_one_length": sum(len(g) == 1 for g in G),
                     "largest_error_of_largest_equals_sum": float(max(abs(g[2] - g[0] - g[1]) for g in three)) if three else 0.0})
    write(grow, OUT / "three_gaps.parquet")
    k = np.arange(1, 1100001)
    hits = k[(k * golden) % 1.0 < 0.1][:100001]
    times = np.diff(hits)
    vals, counts = np.unique(times, return_counts=True)
    fib = {1, 2}
    a, b = 1, 2
    while b < 10 ** 6:
        a, b = b, a + b
        fib.add(b)
    rrow = [{"return_time": int(v), "times_seen": int(c), "is_fibonacci": int(v) in fib, "returns": int(len(times)), "mean_return_time": float(times.mean())} for v, c in zip(vals, counts)]
    write(rrow, OUT / "return_times.parquet")
    random.seed(27)
    q = random.randrange(10 ** 19999, 10 ** 20000)
    p = random.randrange(10 ** 19999, q)
    digits = np.array([min(d, 10 ** 15) for d in continued_fraction(p, q)], dtype=float)
    crow = [{"digits_of_numerator_and_denominator": 20000, "partial_quotients": int(len(digits)), "frequency_of_1": float((digits == 1).mean()), "frequency_of_2": float((digits == 2).mean()),
             "frequency_of_3": float((digits == 3).mean()), "geometric_mean": float(math.exp(np.log(digits).mean())), "largest_quotient": float(digits.max()),
             "quotients_times_levy_constant_over_log_denominator": float(len(digits) * PI ** 2 / (12 * math.log(2)) / math.log(q))}]
    write(crow, OUT / "continued_fraction.parquet")
    M = np.array([[float(x) for x in row] for row in gauss_taylor(60)])
    c = np.zeros(60)
    c[0] = 1.0
    limit, prev, wrow = 1 / (2 * math.log(2)), None, []
    lam2 = next(g["eigenvalue"] for g in load("data/operators/gauss_map.parquet") if g["k"] == 2)
    for step in range(0, 16):
        dev = c[0] - limit
        wrow.append({"step": step, "density_at_1": float(c[0]), "distance_from_limit": float(dev), "ratio_to_previous": None if prev is None else float(dev / prev), "stop24_second_eigenvalue": lam2})
        prev = dev
        c = M @ c
    write(wrow, OUT / "gauss_map_forgetting.parquet")
    print(f"  rotations: {[(g['rotation'], g['largest_number_of_lengths'], g['cases_with_three_lengths'], g['largest_error_of_largest_equals_sum']) for g in grow]}; returns {rrow}; "
          f"fraction {crow}; forgetting {[(w['step'], w['ratio_to_previous']) for w in wrow if w['step'] in (2, 6, 10, 12, 14)]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. the logistic map
    R = [2.0, superstable(1, 3.2)]
    delta = 4.7
    for n in range(2, 12):
        R.append(superstable(n, R[-1] + (R[-1] - R[-2]) / delta))
        delta = (R[-2] - R[-3]) / (R[-1] - R[-2])
    d = [None] + [iterate(R[n], 0.5, 2 ** (n - 1)) - 0.5 for n in range(1, 12)]
    frow = [{"n": n, "R": R[n], "ratio_of_differences": (R[n] - R[n - 1]) / (R[n + 1] - R[n]) if 1 <= n <= 10 else None, "distance_d": d[n],
             "ratio_of_distances": d[n] / d[n + 1] if 1 <= n <= 10 else None, "return_error": abs(iterate(R[n], 0.5, 2 ** n) - 0.5)} for n in range(0, 12)]
    write(frow, OUT / "feigenbaum.parquet")
    prow = []
    for n in range(1, 11):
        found = []
        for Mg in (64 * 2 ** n, 8 * 4 ** n):              # the first grid is too coarse from n = 8 on: near 0 two roots lie closer than its spacing
            x = np.sin((np.arange(Mg) + 0.5) * (PI / 2) / Mg) ** 2
            lo, _ = sign_change_roots(lambda v: iterate(4.0, v, n) - v, x)
            found.append(int(len(lo)) + 1)               # + 1 for the solution x = 0
        prow.append({"n": n, "solutions_of_f_n_x_equals_x": found[1], "two_to_the_n": 2 ** n, "found_with_the_coarse_grid_first_used": found[0],
                     "grid_points": max(64 * 2 ** n, 8 * 4 ** n)})
    write(prow, OUT / "logistic_periodic_points.parquet")
    N = 1000000
    orbit = np.empty(N)
    x = 0.3
    for i in range(N):
        orbit[i] = x
        x = 4 * x * (1 - x)
    srt = np.sort(orbit)
    cdf = (2 / PI) * np.arcsin(np.sqrt(srt))
    ks = float(max(np.abs(np.arange(1, N + 1) / N - cdf).max(), np.abs(np.arange(N) / N - cdf).max()))
    inside = np.where((orbit >= 0.2) & (orbit <= 0.3))[0]
    measure = (2 / PI) * (math.asin(math.sqrt(0.3)) - math.asin(math.sqrt(0.2)))
    stop25 = next(s["density_at_the_centre"] for s in load("data/integraleq/segment_capacity.parquet") if s["panels_per_half"] == 600)
    srow = [{"quantity": "mean of log|f'|", "value": float(np.log(np.abs(4 - 8 * orbit)).mean()), "expected": math.log(2)},
            {"quantity": "largest difference from the arcsine distribution", "value": ks, "expected": 0.0},
            {"quantity": "mean time between visits to [0.2, 0.3]", "value": float(np.diff(inside).mean()), "expected": 1 / measure},
            {"quantity": "density in [0.49, 0.51] divided by 4", "value": float(((orbit >= 0.49) & (orbit <= 0.51)).mean() / 0.02 / 4), "expected": stop25},
            {"quantity": "smallest value on the orbit", "value": float(orbit.min()), "expected": 0.0}]
    write(srow, OUT / "logistic_statistics.parquet")
    T = {g["degree"]: [Fraction(c) for c in g["coefficients"]] for g in load("data/special/gegenbauer.parquet") if g["sphere_dim"] == 1}

    def compose(pm, pn):
        out = [Fraction(0)]
        for coef in reversed(pm):
            out = padd(pmul(out, pn), [coef])
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    crow2 = [{"m": m, "n": n, "composition_equals_T_mn": compose(T[m], T[n]) == T[m * n], "both_orders_agree": compose(T[m], T[n]) == compose(T[n], T[m])}
             for m in range(2, 7) for n in range(2, 7) if m * n <= 12]
    lhs = padd([Fraction(1)], [Fraction(0), Fraction(-8), Fraction(8)])                   # 1 - 2 * 4x(1 - x)
    log["logistic_is_chebyshev"] = compose(T[2], [Fraction(1), Fraction(-2)]) == lhs
    write(crow2, OUT / "chebyshev_compositions.parquet")
    grid = (np.arange(2 ** 18) + 0.5) / 2 ** 18
    trow = []
    for r in (3.8274, 3.8294):
        lo, _ = sign_change_roots(lambda v: iterate(r, v, 3) - v, grid)
        trow.append({"r": r, "solutions_of_f3_x_equals_x": int(len(lo)) + 1, "one_plus_sqrt_8": 1 + math.sqrt(8)})
    write(trow, OUT / "period_three_window.parquet")
    r = 3.83
    x = 0.5
    lyap = 0.0
    for i in range(20000):
        x = r * x * (1 - x)
        if i >= 10000:
            lyap += math.log(abs(r * (1 - 2 * x)))
    log["window"] = {"r": r, "period_3_error": abs(iterate(r, x, 3) - x), "period_1_distance": abs(iterate(r, x, 1) - x), "mean_log_derivative": lyap / 10000}
    hrow = []
    for n in range(1, 9):
        F = lambda v: iterate(r, v, n) - v
        lo, hi = sign_change_roots(F, grid)
        roots = bisect_all(F, lo, hi)
        exact = [float(z) for z in roots if all(abs(iterate(r, z, dd) - z) > 1e-7 for dd in range(1, n) if n % dd == 0)]
        hrow.append({"period": n, "points_of_exactly_this_period": len(exact), "cycles": len(exact) // n, "one_point": exact[0] if exact else None,
                     "its_return_error": abs(iterate(r, exact[0], n) - exact[0]) if exact else None})
    write(hrow, OUT / "sharkovskii.parquet")
    print(f"  logistic: R {[round(v, 10) for v in R[:6]]}; ratios {[(f['n'], round(f['ratio_of_differences'], 6), round(f['ratio_of_distances'], 6)) for f in frow if f['n'] in (2, 4, 6, 8, 10)]}; "
          f"periodic {[p['solutions_of_f_n_x_equals_x'] for p in prow]}; statistics {[(s['quantity'][:20], round(s['value'], 6), round(s['expected'], 6)) for s in srow]}; Chebyshev "
          f"{sum(c['composition_equals_T_mn'] for c in crow2)} of {len(crow2)}, {log['logistic_is_chebyshev']}; f3 {[(t['r'], t['solutions_of_f3_x_equals_x']) for t in trow]}; window {log['window']}; "
          f"cycles {[(h['period'], h['cycles']) for h in hrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. words and the cat map
    wrow2, prevc = [], None
    for n in range(1, 21):
        x = np.arange(2 ** n, dtype=np.int64)
        ok = (x & (x >> 1)) == 0
        ring = ok & (((x & 1) & (x >> (n - 1))) == 0)
        cnt = int(ok.sum())
        wrow2.append({"n": n, "words": cnt, "rings": int(ring.sum()), "ratio_to_previous": None if prevc is None else cnt / prevc})
        prevc = cnt
    write(wrow2, OUT / "golden_mean_words.parquet")
    cprow = []
    for n in range(1, 7):
        m, cnt = cat_periodic_points(n)
        cprow.append({"n": n, "determinant": m, "points_counted": cnt, "trace_of_power_minus_2": int(round(((3 + math.sqrt(5)) / 2) ** n + ((3 - math.sqrt(5)) / 2) ** n)) - 2})
    write(cprow, OUT / "cat_periodic_points.parquet")
    write([{"N": N_, "period": cat_grid_period(N_)} for N_ in list(range(2, 14)) + [100, 101]], OUT / "cat_grid_periods.parquet")
    rng = np.random.default_rng(27)
    start = rng.random((100000, 2)) * 0.01
    shift = np.array([math.sqrt(2) - 1, math.sqrt(3) - 1])
    mrow = []
    for name in ("cat map", "translation"):
        P = start.copy()
        for step in range(0, 13):
            counts = np.histogram2d(P[:, 0], P[:, 1], bins=10, range=[[0, 1], [0, 1]])[0]
            mrow.append({"map": name, "step": step, "chi_squared_per_degree_of_freedom": float(((counts - 1000) ** 2 / 1000).sum() / 99), "boxes_occupied": int((counts > 0).sum())})
            P = np.column_stack([2 * P[:, 0] + P[:, 1], P[:, 0] + P[:, 1]]) % 1.0 if name == "cat map" else (P + shift) % 1.0
    write(mrow, OUT / "mixing.parquet")
    print(f"  words {[w['words'] for w in wrow2][:8]}, rings {[w['rings'] for w in wrow2][:8]}, ratio {wrow2[-1]['ratio_to_previous']}; cat points {[(c['determinant'], c['points_counted']) for c in cprow]}; "
          f"grid periods {[(g['N'], g['period']) for g in load(OUT / 'cat_grid_periods.parquet')]}; mixing {[(m['map'][:3], m['step'], round(m['chi_squared_per_degree_of_freedom'], 2)) for m in mrow if m['step'] in (0, 3, 6, 9, 12)]} "
          f"[{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. billiards
    shapes = load("data/coxeter/shapes.parquet")
    brow = []
    for n in range(3, 13):
        V = np.array([[math.cos(2 * PI * k / n), math.sin(2 * PI * k / n)] for k in range(n)])
        mid = (V + np.roll(V, -1, axis=0)) / 2
        d0 = (mid[1] - mid[0]) / np.hypot(*(mid[1] - mid[0]))
        pts, dirs, lens = polygon_billiard(V, mid[0], d0, n, last=0)
        s1 = next(s for s in shapes if s["dim"] == 2 and s["vertices"] == n and s["regular"])
        P = coordinates(s1["shape"], 2)
        P = (P - P.mean(axis=0)) / np.linalg.norm(P[0] - P.mean(axis=0))
        _, dirs2, _ = polygon_billiard(V, np.array([0.1, 0.05]), np.array([math.cos(0.37), math.sin(0.37)]), 2000)
        ang = np.concatenate([[0.37], np.arctan2(dirs2[:, 1], dirs2[:, 0]) % (2 * PI)])
        cl = clusters(ang, 1e-6)
        ndir = len(cl) - (1 if len(cl) > 1 and cl[-1] - cl[0] > 2 * PI - 1e-6 else 0)
        brow.append({"n": n, "stop1_shape": s1["shape"], "bounces": n, "length_of_the_midpoint_path": float(lens.sum()), "n_sin_2_pi_over_n": n * math.sin(2 * PI / n),
                     "twice_stop1_area": 2 * float(ConvexHull(P).volume), "closing_error": float(max(np.abs(pts[-1] - mid[0]).max(), np.abs(dirs[-1] - d0).max())),
                     "directions_of_a_generic_path": ndir, "expected_directions": 2 * n if n % 2 else n})
    write(brow, OUT / "polygon_billiards.parquet")
    a, b = 2.0, 1.0
    pts, dirs = ellipse_billiard(a, b, np.array([0.5, 0.2]), np.array([math.cos(1.1), math.sin(1.1)]), 1000)
    J = pts[:, 0] * dirs[:, 0] / a ** 2 + pts[:, 1] * dirs[:, 1] / b ** 2
    cfoc = math.sqrt(a * a - b * b)
    fp, fd = ellipse_billiard(a, b, np.array([-cfoc, 0.0]), np.array([math.cos(2.0), math.sin(2.0)]), 6)
    cot = [math.sin(2.0) / (1 - math.cos(2.0))]
    for i, dvec in enumerate(fd):
        axis = np.array([-1.0, 0.0]) if i % 2 == 0 else np.array([1.0, 0.0])      # after an odd number of bounces the path heads for the right focus
        cosA, sinA = float(dvec @ axis), abs(float(dvec[0] * axis[1] - dvec[1] * axis[0]))
        cot.append(sinA / (1 - cosA))
    erow = [{"quantity": "x v_x/a^2 + y v_y/b^2: largest minus smallest over 1,000 bounces", "value": float(J.max() - J.min()), "expected": 0.0},
            {"quantity": "x v_x/a^2 + y v_y/b^2", "value": float(J[0]), "expected": None}]
    for i in range(1, 6):
        erow.append({"quantity": f"focal path: factor at bounce {i}", "value": cot[i] / cot[i - 1], "expected": (a - cfoc) / (a + cfoc)})
    foc_dist = [float(abs((np.array([cfoc if i % 2 == 0 else -cfoc, 0.0]) - fp[i])[0] * fd[i][1] - (np.array([cfoc if i % 2 == 0 else -cfoc, 0.0]) - fp[i])[1] * fd[i][0])) for i in range(4)]
    erow.append({"quantity": "focal path: largest distance by which it misses the next focus (4 bounces)", "value": max(foc_dist), "expected": 0.0})
    write(erow, OUT / "ellipse_billiard.parquet")
    p0, th = np.array([0.3, 0.1]), 1.0
    sep = {}
    for name in ("circle", "stadium"):
        res = []
        for eps in (0.0, 1e-9):
            d0 = np.array([math.cos(th + eps), math.sin(th + eps)])
            res.append(ellipse_billiard(1.0, 1.0, p0, d0, 60)[0] if name == "circle" else stadium_billiard(p0, d0, 60))
        sep[name] = np.linalg.norm(res[0] - res[1], axis=1)
    xrow = [{"table": name, "bounce": k, "separation": float(sep[name][k - 1])} for name in sep for k in (1, 10, 20, 30, 40, 50, 60)]
    write(xrow, OUT / "billiard_sensitivity.parquet")
    print(f"  billiards: {[(r['n'], r['closing_error'], r['length_of_the_midpoint_path'] - r['twice_stop1_area'], r['directions_of_a_generic_path']) for r in brow]}; ellipse {[(e['quantity'][:22], e['value']) for e in erow]}; "
          f"sensitivity {[(x['table'], x['bounce'], x['separation']) for x in xrow if x['bounce'] in (20, 60)]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Lorenz
    s, r, b = 10.0, 28.0, 8.0 / 3.0
    C = np.array([[math.sqrt(b * (r - 1)), math.sqrt(b * (r - 1)), r - 1]])
    ev = np.linalg.eigvals(lorenz_jacobian(C, s, r, b)[0])
    ev0 = np.sort(np.linalg.eigvals(lorenz_jacobian(np.zeros((1, 3)), s, r, b)[0]).real)[::-1]
    rh = s * (s + b + 3) / (s - b - 1)
    Ch = np.array([[math.sqrt(b * (rh - 1)), math.sqrt(b * (rh - 1)), rh - 1]])
    evh = np.linalg.eigvals(lorenz_jacobian(Ch, s, rh, b)[0])
    pair = evh[np.abs(evh.imag) > 1e-6]
    field = np.array([s * (C[0, 1] - C[0, 0]), C[0, 0] * (r - C[0, 2]) - C[0, 1], C[0, 0] * C[0, 1] - b * C[0, 2]])
    lrow = [{"quantity": "rest point x = y", "value": float(C[0, 0]), "expected": math.sqrt(72)}, {"quantity": "rest point z", "value": float(C[0, 2]), "expected": 27.0},
            {"quantity": "largest component of the field at the rest point", "value": float(np.abs(field).max()), "expected": 0.0},
            {"quantity": "real eigenvalue at the rest point", "value": float(ev[np.abs(ev.imag) < 1e-9].real[0]), "expected": -13.8546},
            {"quantity": "real part of the complex pair", "value": float(ev[np.abs(ev.imag) > 1e-9].real[0]), "expected": 0.0940},
            {"quantity": "imaginary part of the complex pair", "value": float(np.abs(ev.imag).max()), "expected": 10.1945},
            {"quantity": "origin: first eigenvalue", "value": float(ev0[0]), "expected": 11.8277}, {"quantity": "origin: second eigenvalue", "value": float(ev0[1]), "expected": -2.6667},
            {"quantity": "origin: third eigenvalue", "value": float(ev0[2]), "expected": -22.8277},
            {"quantity": "Hopf point r", "value": rh, "expected": 470 / 19}, {"quantity": "Hopf point: real part of the pair", "value": float(pair.real[0]), "expected": 0.0},
            {"quantity": "Hopf point: imaginary part of the pair", "value": float(np.abs(pair.imag).max()), "expected": math.sqrt(b * (s + rh))}]
    write(lrow, OUT / "lorenz_rest_points.parquet")
    ts = time.time()
    lam, err = lorenz_lyapunov(s, r, b, 200, 20.0, 10.0, 20.0, 0.005, np.random.default_rng(27))
    yrow = [{"exponent": i + 1, "value": float(lam[i]), "standard_error_over_the_orbits": float(err[i]), "recalled": [0.906, 0.0, -14.572][i]} for i in range(3)]
    write(yrow, OUT / "lorenz_lyapunov.parquet")
    log["lorenz"] = {"sum_of_exponents": float(lam.sum()), "minus_s_plus_1_plus_b": -(s + 1 + b), "kaplan_yorke_dimension": float(2 + lam[0] / abs(lam[2])), "orbits": 200, "length": 20.0,
                     "step": 0.005, "seconds": round(time.time() - ts, 1)}
    print(f"  Lorenz: {[(l['quantity'][:24], round(l['value'], 6)) for l in lrow]}; exponents {yrow}; {log['lorenz']} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
