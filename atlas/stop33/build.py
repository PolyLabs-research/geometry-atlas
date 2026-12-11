"""Stop 33 build: difference and functional equations. Writes data/funceq/."""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.special import gammaln

from atlas.funceq import (bernoulli, chebyshev, closed_walks, closes, corner_invariants, edge_graph, frieze_rows, monodromy, necklace,
                          pentagram, period_of, poly_compose, projective_distance, random_convex_polygon, rogers, run, schroeder_series,
                          shortest_recurrence, stirling_by_differences, triangulations)
from atlas.gentopology import in_order

OUT = Path("data/funceq")
EULER_GAMMA = Decimal("0.57721566490153286060651209008240243104215933593992")       # typed from memory; checked against numpy below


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
    rng = np.random.default_rng(33)
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    frac = lambda lo, hi, den=97: Fraction(int(rng.integers(lo * den, hi * den + 1)), den)

    # ---- 1. recurrences on the shapes
    stop32 = {r["name"]: r for r in load("data/gentopology/polytope_spaces.parquet")}
    phi = (1 + 5 ** 0.5) / 2
    lrow, luc = [], [2, 1]
    while len(luc) < 26:
        luc.append(luc[-1] + luc[-2])
    for n in range(3, 13):
        M = [[1, 0], [0, 1]]
        for _ in range(2 * n):
            M = [[M[0][0] + M[0][1], M[0][0]], [M[1][0] + M[1][1], M[1][0]]]
        a = lambda k: stop32[f"regular {k}-gon"]["open_sets"]
        lrow.append({"n": n, "stop32_open_sets": a(n), "lucas_number_2n": luc[2 * n], "phi_powers": phi ** (2 * n) + phi ** (-2 * n),
                     "trace_of_the_matrix_power": M[0][0] + M[1][1],
                     "three_times_the_one_before_less_the_one_before_that": None if n == 3 else 3 * a(n - 1) - (a(n - 2) if n > 4 else luc[4])})
    write(lrow, OUT / "lucas_open_sets.parquet")
    stop20 = {r["name"]: r for r in load("data/globalanalysis/graph_spectra.parquet")}
    wrow = []
    for name, f in (("tetrahedron", [4, 6, 4]), ("octahedron", [6, 12, 8]), ("cube", [8, 12, 6]), ("icosahedron", [12, 30, 20]), ("dodecahedron", [20, 30, 12])):
        sid = regular(3, f)
        A = edge_graph(coordinates(sid, 3))
        deg = int(A[0].sum())
        walks = closed_walks(A, 12)
        spec = json.loads(stop20[name]["spectrum"])
        formula = [sum(m * (deg - lam) ** t for lam, m in spec) / len(A) for t in range(13)]
        w = [row[0] for row in walks]
        r, coeff, holds = shortest_recurrence(w)
        wrow.append({"solid": name, "stop1_shape": sid, "corners": len(A), "edges_at_a_corner": deg, "closed_walks_t_0_to_12": w,
                     "all_corners_alike": all(len(set(row)) == 1 for row in walks), "from_stop20_spectrum": [float(x) for x in formula],
                     "largest_difference": float(max(abs(x - y) for x, y in zip(formula, w))), "shortest_recurrence": r,
                     "recurrence_holds_to_t_12": bool(holds), "recurrence_coefficients": json.dumps([str(c) for c in coeff]),
                     "stop20_distinct_eigenvalues": int(stop20[name]["distinct_eigenvalues"])})
    write(wrow, OUT / "closed_walks.parquet")
    print(f"  Lucas {[(r['n'], r['stop32_open_sets'], r['trace_of_the_matrix_power']) for r in lrow[:3]]}; walks {[(r['solid'], r['closed_walks_t_0_to_12'][:7], r['shortest_recurrence'], r['recurrence_coefficients']) for r in wrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. friezes
    frow, crow = [], []
    for n in range(4, 9):
        seqs = {}
        for tri in triangulations(n):
            a = tuple(sum(1 for t in tri if i in t) for i in range(n))
            R = frieze_rows(a)
            Mo = monodromy(a)
            diag = sorted((min(x, y), max(x, y)) for t in tri for x, y in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2])) if (y - x) % n not in (1, n - 1))
            seqs[a] = True
            frow.append({"n": n, "diagonals": json.dumps(sorted(set(diag))), "triangles_at_each_corner": list(a), "closes": closes(a),
                         "whole_numbers": all(isinstance(x, int) for r in R for x in r), "one_turn_gives_minus_every_solution": Mo == [[-1, 0], [0, -1]],
                         "largest_entry": max(x for r in R for x in r), "rows": json.dumps(R), "class_up_to_rotation_and_reflection": json.dumps(necklace(a))})
        tried = closing = None
        from_tri = None
        if n <= 7:
            found = [a for a in itertools.product(range(1, n - 1), repeat=n) if closes(a)]
            tried, closing, from_tri = (n - 2) ** n, len(found), set(found) == set(seqs)
        crow.append({"n": n, "triangulations": sum(1 for r in frow if r["n"] == n), "different_sequences": len(seqs),
                     "up_to_rotation_and_reflection": len({necklace(a) for a in seqs}), "sequences_tried": tried, "closing_sequences": closing,
                     "they_are_those_of_the_triangulations": from_tri})
        print(f"  friezes n = {n}: {crow[-1]} [{time.time() - t0:.0f}s]", flush=True)
    write(frow, OUT / "friezes.parquet")
    write(crow, OUT / "frieze_counts.parquet")
    drow = []
    for n in range(5, 13):
        sid = regular(2, [n, n])
        P = in_order(coordinates(sid, 2))
        d = [float(np.linalg.norm(P[k % n] - P[0])) for k in range(n + 1)]
        q = d[2] / d[1]
        R = frieze_rows([q] * n)
        err_rows = max(abs(R[k][0] - d[k + 1] / d[1]) for k in range(n))
        err_rec = max(abs(d[k + 1] - q * d[k] + d[k - 1]) for k in range(1, n)) / d[1]
        err_pt = max(abs(d[k] ** 2 - d[k - 1] * d[k + 1] - d[1] ** 2) for k in range(1, n)) / d[1] ** 2
        drow.append({"n": n, "stop1_shape": sid, "side": d[1], "diagonals_over_side": [x / d[1] for x in d[1:n]], "shortest_diagonal_over_side": q,
                     "two_cos_pi_over_n": 2 * math.cos(math.pi / n), "largest_error_of_the_frieze_rows": err_rows, "largest_error_of_the_recurrence": err_rec,
                     "largest_error_of_ptolemy": err_pt, "row_n_minus_2": R[n - 2][0], "row_n_minus_1": R[n - 1][0]})
    write(drow, OUT / "polygon_diagonals.parquet")
    print(f"  polygon friezes: {[(r['n'], round(r['shortest_diagonal_over_side'], 6), r['largest_error_of_the_frieze_rows'], r['largest_error_of_ptolemy']) for r in drow]}", flush=True)

    # ---- 3. recurrences that repeat
    rules = [("(1 + x_n)/x_(n-1)", 2, lambda x: (1 + x[-1]) / x[-2], (1, 9)), ("x_n/x_(n-1)", 2, lambda x: x[-1] / x[-2], (1, 9)),
             ("(1 + x_n + x_(n-1))/x_(n-2)", 3, lambda x: (1 + x[-1] + x[-2]) / x[-3], (1, 9)), ("|x_n| - x_(n-1)", 2, lambda x: abs(x[-1]) - x[-2], (-9, 9)),
             ("(1 - x_n)/x_(n-1)", 2, lambda x: (1 - x[-1]) / x[-2], (-9, 9))]
    prow = []
    for name, order, rule, (lo, hi) in rules:
        periods = Counter()
        done = 0
        while done < 100:
            start = [frac(lo, hi) for _ in range(order)]
            if name.startswith("(1 - x") and done < 50:
                start = [frac(0, 1) for _ in range(order)]
            try:
                xs = run(rule, start, 40)
            except ZeroDivisionError:
                continue
            if 0 in start:
                continue
            periods[period_of(xs, order)] += 1
            done += 1
        ex = run(rule, [Fraction(1, 2), Fraction(1, 3)] if name.startswith("(1 - x") else [Fraction(1), Fraction(2), Fraction(3)][:order], 10)
        prow.append({"rule_for_x_n_plus_1": name, "terms_used": order, "starts": done, "periods_found": json.dumps({str(k): v for k, v in periods.items()}),
                     "least_common_period": int(np.lcm.reduce([k for k in periods if k])) if all(periods) else None, "example": json.dumps([str(x) for x in ex])})
    write(prow, OUT / "periodic_recurrences.parquet")
    yrow = []
    for a in (Fraction(2), Fraction(3), Fraction(1, 2)):
        returned, constant = 0, True
        for _ in range(20):
            xs = run(lambda x: (a + x[-1]) / x[-2], [frac(1, 9), frac(1, 9)], 50)
            returned += any(xs[p:p + 2] == xs[:2] for p in range(1, 50))
            inv = {(1 + x) * (1 + y) * (a + x + y) / (x * y) for x, y in zip(xs, xs[1:])}
            constant &= len(inv) == 1
        yrow.append({"a": str(a), "starts": 20, "returned_within_50_steps": returned, "the_quantity_stays_constant": constant})
    write(yrow, OUT / "lyness.parquet")
    worst, five = 0.0, True
    for _ in range(100):
        x, y = rng.uniform(0.02, 0.98, 2)
        cyc = [x, 1 - x * y, y, (1 - y) / (1 - x * y), (1 - x) / (1 - x * y)]
        five &= all(abs(1 - cyc[i] - cyc[i - 1] * cyc[(i + 1) % 5]) < 1e-12 for i in range(5))
        worst = max(worst, abs(sum(rogers(c) for c in cyc) - math.pi ** 2 / 2))
    qrow = [{"quantity": "largest error of the sum over the 5-cycle against pi^2/2 (100 random x, y)", "value": worst, "expected": 0.0},
            {"quantity": "L(1/phi)", "value": rogers(1 / phi), "expected": math.pi ** 2 / 10},
            {"quantity": "L(1/phi^2)", "value": rogers(1 / phi ** 2), "expected": math.pi ** 2 / 15},
            {"quantity": "L(1/2)", "value": rogers(0.5), "expected": math.pi ** 2 / 12}]
    write(qrow, OUT / "rogers.parquet")
    pent = in_order(coordinates(regular(2, [5, 5]), 2))
    log["pentagon"] = {"cycle_is_the_recurrence": bool(five), "side_over_diagonal_in_stop1": float(np.linalg.norm(pent[1] - pent[0]) / np.linalg.norm(pent[2] - pent[0])),
                       "one_over_phi": 1 / phi}
    print(f"  periods {[(r['rule_for_x_n_plus_1'], r['periods_found']) for r in prow]}; Lyness {yrow}; Rogers {[(r['quantity'][:12], r['value']) for r in qrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. the pentagram map
    grow = []
    for n in range(5, 13):
        sid = regular(2, [n, n])
        P = in_order(coordinates(sid, 2))
        P = (P - P.mean(axis=0))
        P = P / np.linalg.norm(P, axis=1).max()
        Q = pentagram(P)
        rad = np.linalg.norm(Q, axis=1)
        turn = (np.arctan2(Q[:, 1], Q[:, 0]) - np.arctan2(P[:, 1], P[:, 0])) % (2 * math.pi)
        sides = np.linalg.norm(np.roll(Q, -1, axis=0) - Q, axis=1)
        grow.append({"n": n, "stop1_shape": sid, "circumradius_of_the_image": float(rad.mean()), "spread_of_radii": float(rad.max() - rad.min()),
                     "spread_of_sides": float(sides.max() - sides.min()), "turn_over_pi_over_n": float(turn.mean() / (math.pi / n)),
                     "spread_of_turns": float(turn.max() - turn.min()), "cos_2pi_over_n_over_cos_pi_over_n": math.cos(2 * math.pi / n) / math.cos(math.pi / n)})
    write(grow, OUT / "pentagram_regular.parquet")
    hrow = []
    for n, powers in ((5, (1, 2)), (6, (1, 2, 3, 4)), (7, (1, 2, 3, 4, 5, 6))):
        errs = {k: [] for k in powers}
        labels = {k: Counter() for k in powers}
        shrink = []
        for _ in range(50):
            P = random_convex_polygon(n, rng)
            Q = P
            for k in range(1, max(powers) + 1):
                prev = Q
                Q = pentagram(Q)
                if k == 1:
                    shrink.append(float(np.linalg.norm(Q - Q.mean(axis=0), axis=1).max() / np.linalg.norm(prev - prev.mean(axis=0), axis=1).max()))
                e, lab = projective_distance(P, Q)
                errs[k].append(e)
                labels[k][f"{lab[0]} {lab[1]}"] += 1
        for k in powers:
            e = np.array(errs[k])
            hrow.append({"sides": n, "times_applied": k, "polygons": 50, "equivalent_to_the_start": int((e < 1e-8).sum()), "largest_error_among_those": float(e[e < 1e-8].max()) if (e < 1e-8).any() else None,
                         "smallest_error_among_the_others": float(e[e >= 1e-8].min()) if (e >= 1e-8).any() else None,
                         "relabellings_used": json.dumps(dict(labels[k].most_common(3))), "mean_shrink_of_one_step": float(np.mean(shrink))})
    write(hrow, OUT / "pentagram_random.parquet")
    inv = []
    for n in (7, 8):
        for trial in range(3):
            P = random_convex_polygon(n, rng)
            Q = P
            for k in range(5):
                xs, ys = corner_invariants(Q)
                inv.append({"sides": n, "polygon": trial, "times_applied": k, "product_of_the_first_invariants": float(np.prod(xs)), "product_of_the_second_invariants": float(np.prod(ys))})
                Q = pentagram(Q)
    write(inv, OUT / "pentagram_invariants.parquet")
    print(f"  pentagram regular {[(r['n'], round(r['circumradius_of_the_image'], 6), round(r['turn_over_pi_over_n'], 6)) for r in grow]}; random {[(r['sides'], r['times_applied'], r['equivalent_to_the_start'], r['smallest_error_among_the_others'], r['relabellings_used']) for r in hrow]}", flush=True)
    print(f"  invariants {[(r['sides'], r['polygon'], r['times_applied'], round(r['product_of_the_first_invariants'], 8), round(r['product_of_the_second_invariants'], 8)) for r in inv[:10]]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. iteration and characterisation
    ser = schroeder_series([Fraction(0), Fraction(4), Fraction(-4)], Fraction(4), 6)
    g = lambda x: x / (2 * (1 + math.sqrt(1 - x)))
    srow = []
    for x in (0.1, 0.3, 0.5, 0.9):
        y = x
        for _ in range(40):
            y = g(y)
        srow.append({"x": x, "koenigs_limit": 4.0 ** 40 * y, "arcsin_sqrt_squared": math.asin(math.sqrt(x)) ** 2,
                     "series_to_x_6": float(sum(c * Fraction(x).limit_denominator(10) ** k for k, c in enumerate(ser))),
                     "s_of_f_over_4_s": (math.asin(math.sqrt(4 * x * (1 - x))) ** 2) / (4 * math.asin(math.sqrt(x)) ** 2)})
    write(srow, OUT / "schroeder.parquet")
    h = lambda x: math.sin(math.sqrt(2) * math.asin(math.sqrt(x))) ** 2
    grid = [k / 100 for k in range(1, 101)]
    herr = [abs(h(h(x)) - 4 * x * (1 - x)) if math.sqrt(2) * math.asin(math.sqrt(x)) <= math.pi / 2 + 1 else None for x in grid]
    log["schroeder"] = {"series": [str(c) for c in ser], "half_iterate_largest_error_to_0.80": max(herr[:80]),
                        "half_iterate_error_at_0.81_to_1.00": [round(abs(h(h(x)) - 4 * x * (1 - x)), 6) for x in grid[80:]][::4]}
    crow2 = []
    for m in range(1, 7):
        for n in range(1, 7):
            crow2.append({"m": m, "n": n, "T_m_of_T_n_equals_T_mn": poly_compose(chebyshev(m), chebyshev(n)) == chebyshev(m * n),
                          "degree": m * n, "largest_coefficient": max(abs(c) for c in chebyshev(m * n))})
    write(crow2, OUT / "chebyshev.parquet")
    x, arow, marks = 0.5, [], {10 ** k for k in range(1, 7)}
    for n in range(1, 10 ** 6 + 1):
        x = x - x * x
        if n in marks:
            arow.append({"n": n, "x_n": x, "n_x_n": n * x, "one_over_x_n_less_n_less_log_n": 1 / x - n - math.log(n)})
    write(arow, OUT / "abel.parquet")
    brow = []
    for eps in (0.1, 0.01, 0.001):
        logF = lambda x: float(gammaln(x)) + math.log(1 + eps * math.sin(2 * math.pi * x))
        eq = max(abs(logF(x + 1) - math.log(x) - logF(x)) for x in np.linspace(0.3, 12.7, 20))
        first, hh = None, 1e-3
        seconds = []
        for k in range(0, 40):
            xk = k + 0.25
            sd = (logF(xk + hh) - 2 * logF(xk) + logF(xk - hh)) / hh ** 2
            seconds.append(sd)
            if first is None and sd < 0:
                first = k
        brow.append({"e": eps, "error_of_F_x_plus_1_equals_x_F_x": eq, "F_at_1": math.exp(logF(1.0)), "first_k_with_negative_second_derivative_at_k_plus_quarter": first,
                     "second_derivative_there": seconds[first], "second_derivative_one_before": seconds[first - 1] if first else None})
    gg = np.arange(1, 501) / 10
    sd = gammaln(gg[2:]) - 2 * gammaln(gg[1:-1]) + gammaln(gg[:-2])
    log["gamma"] = {"smallest_second_difference_of_log_gamma": float(sd.min()), "points": int(len(sd))}
    write(brow, OUT / "gamma_variants.parquet")
    wild = []
    for b in range(-1000, 1001):
        a = math.ceil(-b * math.sqrt(2))
        v = a + b * math.sqrt(2)
        if 0 < v < 0.01 and abs(a) <= 1000 and b != 0:
            wild.append({"a": a, "b": b, "number": v, "f": a, "a_squared_less_2_b_squared": a * a - 2 * b * b})
    write(sorted(wild, key=lambda r: r["number"]), OUT / "cauchy_wild.parquet")
    cells = set()
    for i in range(40):
        for j in range(-60, 61):
            v = (i + j * math.sqrt(2)) / 40
            if 0 <= v < 1:
                cells.add((int(20 * v), int(20 * i / 40)))
    f = lambda t: t + 0.3 * np.sin(t)
    gx = np.linspace(-2 * math.pi, 2 * math.pi, 2001)
    defect = float(np.abs(f(gx[:, None] + gx[None, :]) - f(gx)[:, None] - f(gx)[None, :]).max())
    log["cauchy"] = {"cells_of_the_20_by_20_grid_met": len(cells), "largest_f": max(r["f"] for r in wild), "smallest_f": min(r["f"] for r in wild), "numbers_found": len(wild),
                     "hyers_largest_defect": defect, "hyers_limit_error_at_n_40": float(abs(f(2.0 ** 40 * 1.7) / 2.0 ** 40 - 1.7)),
                     "hyers_largest_distance_from_x": float(np.abs(f(gx) - gx).max())}
    print(f"  Schroeder {log['schroeder']}; {[(r['x'], r['koenigs_limit'], r['arcsin_sqrt_squared']) for r in srow]}; Abel {[(r['n'], r['n_x_n'], r['one_over_x_n_less_n_less_log_n']) for r in arow]}; "
          f"gamma {[(r['e'], r['first_k_with_negative_second_derivative_at_k_plus_quarter'], r['second_derivative_there'], r['second_derivative_one_before']) for r in brow]} {log['gamma']}; Cauchy {log['cauchy']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. difference calculus
    B = bernoulli(12)
    write([{"m": m, "bernoulli_number": str(b)} for m, b in enumerate(B)], OUT / "bernoulli.parquet")
    getcontext().prec = 45
    assert abs(float(EULER_GAMMA) - float(np.euler_gamma)) < 1e-16
    erow = []
    for n in (5, 10, 20, 50):
        Hn = sum(Fraction(1, k) for k in range(1, n + 1))
        H = Decimal(Hn.numerator) / Decimal(Hn.denominator)
        N = Decimal(n)
        rem = H - (N.ln() + EULER_GAMMA + 1 / (2 * N) - 1 / (12 * N ** 2) + 1 / (120 * N ** 4) - 1 / (252 * N ** 6))
        erow.append({"n": n, "remainder": float(rem), "remainder_times_240_n_8": float(rem * 240 * N ** 8), "one_less_240_over_132_n_2": 1 - (240 / 132) / n ** 2})
    write(erow, OUT / "euler_maclaurin.parquet")
    Bp = list(B)
    Bp[1] = Fraction(1, 2)
    frow2 = []
    for k in range(1, 11):
        ok = all(sum(Fraction(j) ** k for j in range(1, n + 1)) == sum(math.comb(k + 1, i) * Bp[i] * Fraction(n) ** (k + 1 - i) for i in range(k + 1)) / (k + 1) for n in range(1, 21))
        frow2.append({"k": k, "formula_exact_for_n_1_to_20": ok, "sum_to_20": int(sum(j ** k for j in range(1, 21)))})
    write(frow2, OUT / "power_sums.parquet")
    bells = {r["n"]: r["every_open_set_closed"] for r in load("data/gentopology/topology_counts.parquet")}
    trow = []
    for n in range(1, 9):
        S = [stirling_by_differences(n, k) for k in range(n + 1)]
        whole = all(s.denominator == 1 for s in S)
        falling = lambda xx, k: math.prod(xx - i for i in range(k))
        trow.append({"n": n, "stirling_numbers_k_0_to_n": [int(s) for s in S], "whole_numbers": whole,
                     "x_to_the_n_is_the_sum_over_falling_powers": all(xx ** n == sum(int(s) * falling(xx, k) for k, s in enumerate(S)) for xx in range(13)),
                     "sum": int(sum(S)), "stop32_topologies_with_every_open_set_closed": bells.get(n)})
    write(trow, OUT / "stirling.parquet")
    print(f"  Bernoulli {[str(b) for b in B[::2]]}; Euler-Maclaurin {[(r['n'], r['remainder_times_240_n_8'], r['one_less_240_over_132_n_2']) for r in erow]}; "
          f"Stirling sums {[(r['sum'], r['stop32_topologies_with_every_open_set_closed']) for r in trow]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
