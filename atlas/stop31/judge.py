"""Stop 31 judge: checks data/realfun against docs/stop-31-predictions.md and data/expected/stop-31.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/realfun")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-31.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # R1
    e = exp["R1"]
    T, R = load("takagi_slopes"), load("roughness")
    tk = log["takagi"]
    a = [t["m"] for t in T] == e["takagi_levels"] and all(t["slopes_equal_the_sums_of_signs"] and t["mean_slope"] == 0 and t["variance_of_slopes"] == t["m"]
                                                        and t["one_half_minus_integral_of_the_partial_sum"] == f"1/{2 ** (t['m'] + 1)}" and t["T_at_2_to_minus_m_times_2_to_the_m"] == t["m"] for t in T) \
        and abs(tk["T_at_one_third"] - e["takagi_at_one_third"]) < 1e-12 and tk["largest_error_of_T_at_2_to_minus_m"] < 1e-12
    r = {(x["function"], x["quantity"]): x["value"] for x in R}
    b = abs(r[("Weierstrass", "exponent of the mean change over a step")] - e["holder_exponent"]) < e["holder_tolerance"] \
        and abs(r[("Weierstrass", "box-counting slope of the graph")] - e["graph_dimension"]) < e["graph_tolerance"]
    c = e["takagi_graph_slope_between"][0] < r[("Takagi", "box-counting slope of the graph")] < e["takagi_graph_slope_between"][1]
    judge("R1", a and b and c, f"(a) Takagi: slopes are sums of signs, variance m, integral 1/2 in the limit, T(1/3) = {tk['T_at_one_third']:.12f}: {a}; (b) Weierstrass: exponent "
          f"{r[('Weierstrass', 'exponent of the mean change over a step')]:.4f}, graph {r[('Weierstrass', 'box-counting slope of the graph')]:.4f}: {b}; (c) Takagi's graph "
          f"{r[('Takagi', 'box-counting slope of the graph')]:.4f}: {c}", len(T) + len(R))

    # R2
    e = exp["R2"]
    V, S, Q, M, L = load("variation"), load("staircase_variation"), load("question_mark"), load("question_mark_moments"), load("question_mark_slopes")
    v = {(x["function"], x["e"]): x["variation_on_e_1"] for x in V}
    d1, d2 = v[("x sin(1/x)", 1e-4)] - v[("x sin(1/x)", 1e-3)], v[("x sin(1/x)", 1e-5)] - v[("x sin(1/x)", 1e-4)]
    tail = v[("x^2 sin(1/x)", 1e-4)] - v[("x^2 sin(1/x)", 1e-3)]
    a = abs(d1 - e["per_decade_x_sin"]) < e["per_decade_tolerance"] and abs(d2 - e["per_decade_x_sin"]) < e["per_decade_tolerance"] and abs(tail - e["tail_x2_sin"]) < e["tail_tolerance"]
    b = [s["n"] for s in S] == e["staircase_levels"] and all(abs(s["total_rise_of_the_staircase"] - 1) < 1e-9 and abs(s["total_length"] - s["two_thirds_to_the_n"]) < 1e-9
                                                              and abs(s["total_length_of_the_images_under_x_plus_staircase"] - 1 - s["two_thirds_to_the_n"]) < 1e-9 for s in S)
    q = {x["x"]: x["question_mark"] for x in Q}
    m2 = next(x for x in M if x["moment"] == 2)
    sl = {(x["x"], x["depth"]): x["slope_of_the_question_mark_over_the_interval"] for x in L}
    c = all(abs(q[k] - w) < e["question_mark_tolerance"] for k, w in e["question_mark"].items()) and abs(m2["middle"] - e["second_moment"]) < e["second_moment_tolerance"] \
        and m2["upper_sum"] - m2["lower_sum"] < 1e-6 and sl[("(sqrt 5 - 1)/2", 40)] > e["golden_quotient_at_depth_40_above"] and sl[("(sqrt 29 - 5)/2", 200)] < e["fives_quotient_at_depth_200_below"]
    judge("R2", a and b and c, f"(a) x sin(1/x): {d1:.6f} and {d2:.6f} per decade; x^2 sin(1/x): {tail:.7f}: {a}; (b) staircase: total rise {[s['total_rise_of_the_staircase'] for s in S]} exactly "
          f"(the floating-point tool first used gave {S[2]['total_rise_with_the_floating_point_tool_first_used']:.6f} at step 20): {b}; (c) ? values, second moment {m2['middle']:.9f}, slopes "
          f"{sl[('(sqrt 5 - 1)/2', 40)]:.0f} and {sl[('(sqrt 29 - 5)/2', 200)]:.5f}: {c}", len(V) + len(S) + len(Q) + len(M) + len(L))

    # R3
    e = exp["R3"]
    Y, E, G, P = load("young"), load("convex_envelope"), load("support_and_gauge"), load("legendre_polygons")
    a = len(Y) == 12 and all(abs(y["transform"] - y["y_to_the_q_over_q"]) < e["young_tolerance"] for y in Y)
    b = all(abs(x["twice_transformed"] - x["expected"]) < e["envelope_tolerance"] for x in E) and len(E) == 5
    c = len(G) == e["polytopes"] and all(g["largest_difference_support_minus_gauge_of_polar"] < e["support_tolerance"] for g in G)
    d = [p["n"] for p in P] == e["polygons"] and all(p["largest_difference"] < e["pair_tolerance"] for p in P)
    judge("R3", a and b and c and d, f"(a) Young to {max(abs(y['transform'] - y['y_to_the_q_over_q']) for y in Y):.0e}: {a}; (b) envelope {[round(x['twice_transformed'], 5) for x in E]}: {b}; (c) support = gauge of the polar for "
          f"{len(G)} polytopes to {max(g['largest_difference_support_minus_gauge_of_polar'] for g in G):.0e}: {c}; (d) polygons to {max(p['largest_difference'] for p in P):.0e} (the check as first written: "
          f"{max(p['largest_difference_with_the_check_first_written'] for p in P):.1f}): {d}", len(Y) + len(E) + len(G) + len(P))

    # R4
    e = exp["R4"]
    I, Q2, S2 = load("inequalities"), load("isoperimetric"), load("minkowski_sums")
    ineq = log["inequalities"]
    ab = len(I) == 6 and all(i["exceptions"] == 0 for i in I) and ineq["holder_equality_error"] < 1e-12 and ineq["largest_holder_ratio"] <= 1 + 1e-12
    q = {x["shape"]: x for x in Q2}
    c = all(abs(q[f"regular {n}-gon"]["quotient"] - w) < e["isoperimetric_tolerance"] for n, w in e["isoperimetric_polygons"].items()) \
        and all(abs(q[k]["quotient"] - w) < e["isoperimetric_tolerance"] for k, w in e["isoperimetric_solids"].items())
    order = [q[k]["quotient"] for k in e["order"]]
    c &= all(x < y for x, y in zip(order, order[1:])) and order[-1] < 1
    diff = [s for s in S2 if s["A"] != s["B"]]
    same = [s for s in S2 if s["A"] == s["B"]]
    d = len(diff) == e["pairs"] and len(same) == 5 and all(abs(s["relative_error_of_the_cubic_at_t_3"]) < e["cubic_tolerance"] and abs(s["cubic_coefficient_over_volume_B"] - 1) < 1e-9 for s in S2) \
        and all(s["brunn_minkowski_gap"] > 1e-6 for s in diff) and all(abs(s["brunn_minkowski_gap"]) < 1e-9 for s in same) \
        and all(min(s["minkowski_ratio_V1_cubed"], s["minkowski_ratio_V2_cubed"], s["alexandrov_fenchel_ratio_1"], s["alexandrov_fenchel_ratio_2"]) >= 1 - 1e-9 for s in S2)
    judge("R4", ab and c and d, f"(a, b) six inequalities, no exception; largest Holder ratio {ineq['largest_holder_ratio']:.4f}: {ab}; (c) isoperimetric quotients of the solids {[round(x, 6) for x in order]}: {c}; "
          f"(d) 10 pairs: cubic to {max(abs(s['relative_error_of_the_cubic_at_t_3']) for s in S2):.0e}, Brunn-Minkowski gaps {min(s['brunn_minkowski_gap'] for s in diff):.4f} to {max(s['brunn_minkowski_gap'] for s in diff):.4f}, "
          f"smallest ratio {min(min(s['minkowski_ratio_V1_cubed'], s['minkowski_ratio_V2_cubed'], s['alexandrov_fenchel_ratio_1'], s['alexandrov_fenchel_ratio_2']) for s in diff):.6f}: {d}", len(I) + len(Q2) + len(S2))

    # R5
    e = exp["R5"]
    A = load("agm")
    g = log["agm"]
    a = abs(g["agm_1_sqrt_2"] - e["agm_1_sqrt2"]) < e["tolerance"] and abs(g["gauss_constant"] - e["gauss_constant"]) < e["tolerance"] and abs(g["relative_difference"]) < e["stop25_square_capacity_relative_tolerance"]
    b = abs(g["pi_over_2_agm_1_sqrt_half"] - e["K_half"]) < e["tolerance"] and abs(g["K_of_one_half"] - e["K_half"]) < e["tolerance"] \
        and abs(g["stop25_time_on_the_circle_from_90_degrees"] - e["pi_over_agm_1_sqrt_half"]) < e["stop25_time_tolerance"]
    rel = [x["error_of_the_predicted_relation"] for x in A if x["step"] >= 1]
    c = all(v < e["tolerance"] for v in rel)
    judge("R5", a and b and c, f"(a) agm(1, sqrt 2) = {g['agm_1_sqrt_2']:.12f}; Gauss's constant against stop 25's capacity: relative difference {g['relative_difference']:.1e}: {a}; (b) K(1/2) and stop 25's "
          f"time {g['stop25_time_on_the_circle_from_90_degrees']:.10f}: {b}; (c) the relation c_(n+1) = c_n^2/(4 a_(n+1)) as predicted, 'exactly': errors {[f'{v:.0e}' for v in rel[:3]]}: {c} "
          f"(the exact relation has 2 (a + b) in place of 4 a: errors {[f'{x['error_of_gap_squared_over_2_a_plus_b']:.0e}' for x in A if x['step'] in (1, 2, 3)]})", len(A))

    # R6
    e = exp["R6"]
    H = load("thomae")
    vals = [h["upper_sum_times_sqrt_N"] for h in H]
    a = [h["N"] for h in H] == e["N"] and all(e["upper_times_sqrt_N_between"][0] < v < e["upper_times_sqrt_N_between"][1] for v in vals) and all(h["lower_sum"] == 0 for h in H) \
        and all(x["upper_sum"] > y["upper_sum"] for x, y in zip(H, H[1:])) and log["thomae_check"]["agree"]
    spread = max(vals) / min(vals) - 1
    b = spread < e["agree_within"]
    judge("R6", a and b, f"upper sums {[round(h['upper_sum'], 5) for h in H]}; times sqrt N: {[round(v, 4) for v in vals]}, between 0.7 and 2.5: {a}; agreeing within 15%: {b} (largest over smallest minus 1 = {spread:.1%})", len(H))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
