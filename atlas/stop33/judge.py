"""Stop 33 judge: every prediction of docs/stop-33-predictions.md against data/funceq/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/funceq")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-33.json"))
    log = json.load(open(OUT / "build_log.json"))

    # E1
    e = exp["E1"]
    lu = load("lucas_open_sets")
    a = len(lu) == 10 and all(r["stop32_open_sets"] == e["open_sets_of_the_n_gon_space"][str(r["n"])] == r["lucas_number_2n"] == r["trace_of_the_matrix_power"]
                              and abs(r["phi_powers"] - r["stop32_open_sets"]) < 1e-6 * r["stop32_open_sets"]
                              and (r["n"] == 3 or r["three_times_the_one_before_less_the_one_before_that"] == r["stop32_open_sets"]) for r in lu)
    w = load("closed_walks")
    b = len(w) == 5 and all(r["closed_walks_t_0_to_12"] == e["closed_walks_t_0_to_12"][r["solid"]] and r["all_corners_alike"] and r["largest_difference"] < 1e-4
                            and r["shortest_recurrence"] == e["shortest_recurrence"][r["solid"]] == r["stop20_distinct_eigenvalues"] and r["recurrence_holds_to_t_12"] for r in w)
    judge("E1", a and b, f"(a) open sets of the n-gon spaces are Lucas numbers, by powers of phi, by the matrix and by a(n+1) = 3a(n) - a(n-1): {a}; "
          f"(b) closed walks on the five solids as from stop 20's eigenvalues, shortest recurrences {[r['shortest_recurrence'] for r in w]}: {b}", len(lu) + len(w))

    # E2
    e = exp["E2"]
    fr = load("friezes")
    c = {r["n"]: r for r in load("frieze_counts")}
    a = all(r["closes"] and r["whole_numbers"] and r["one_turn_gives_minus_every_solution"] for r in fr) \
        and all(c[int(n)]["triangulations"] == v == c[int(n)]["different_sequences"] for n, v in e["friezes"].items()) \
        and all(c[int(n)]["up_to_rotation_and_reflection"] == v for n, v in e["up_to_rotation_and_reflection"].items())
    b = all(c[n]["closing_sequences"] == e["friezes"][str(n)] and c[n]["they_are_those_of_the_triangulations"] for n in e["converse_n"])
    d = load("polygon_diagonals")
    cc = len(d) == 8 and all(max(r["largest_error_of_the_frieze_rows"], r["largest_error_of_the_recurrence"], r["largest_error_of_ptolemy"]) < 1e-9
                             and abs(r["shortest_diagonal_over_side"] - r["two_cos_pi_over_n"]) < 1e-9 and abs(r["row_n_minus_2"] - 1) < 1e-9 and abs(r["row_n_minus_1"]) < 1e-9 for r in d)
    judge("E2", a and b and cc, f"(a) {len(fr)} triangulations all give closing friezes; counts {[c[n]['triangulations'] for n in range(4, 9)]}, up to symmetry "
          f"{[c[n]['up_to_rotation_and_reflection'] for n in range(4, 9)]}: {a}; (b) the converse for n = 4 to 7 ({[c[n]['sequences_tried'] for n in range(4, 8)]} sequences tried): {b}; "
          f"(c) the regular polygons' friezes, largest error {max(r['largest_error_of_the_frieze_rows'] for r in d):.0e}: {cc}", len(fr) + len(c) + len(d))

    # E3
    e = exp["E3"]
    p = {r["rule_for_x_n_plus_1"]: r for r in load("periodic_recurrences")}
    a = all(json.loads(p[k]["periods_found"]) == {str(v): 100} for k, v in e["periods"].items()) and len(p) == 5
    ly = load("lyness")
    b = len(ly) == 3 and all(r["returned_within_50_steps"] == 0 and r["the_quantity_stays_constant"] for r in ly)
    ro = load("rogers")
    cc = log["pentagon"]["cycle_is_the_recurrence"] and ro[0]["value"] < 1e-10 and all(abs(r["value"] - r["expected"]) < 1e-12 for r in ro[1:]) \
        and abs(ro[1]["expected"] - e["rogers"]["L(1/phi)"]) < 1e-15 and abs(log["pentagon"]["side_over_diagonal_in_stop1"] - log["pentagon"]["one_over_phi"]) < 1e-9
    judge("E3", a and b and cc, f"(a, c) periods {[json.loads(r['periods_found']) for r in p.values()]}: {a}; (b) Lyness with a = 2, 3, 1/2: no return, quantity constant: {b}; "
          f"(c) Rogers's dilogarithm over the cycle: largest error {ro[0]['value']:.1e}; three special values: {cc}", len(p) + len(ly) + len(ro))

    # E4
    e = exp["E4"]
    g = load("pentagram_regular")
    a = len(g) == 8 and all(abs(r["circumradius_of_the_image"] - e["regular_scale"][str(r["n"])]) < 1e-9 and r["spread_of_radii"] < 1e-9 and r["spread_of_sides"] < 1e-9
                            and abs(r["turn_over_pi_over_n"] - 1) < 1e-9 and r["spread_of_turns"] < 1e-9 for r in g)
    h = {(r["sides"], r["times_applied"]): r for r in load("pentagram_random")}
    b = h[(5, 1)]["equivalent_to_the_start"] == 50
    cc = h[(6, 2)]["equivalent_to_the_start"] == 50 and h[(6, 1)]["equivalent_to_the_start"] <= 5
    judge("E4", a and b and cc, f"(a) regular polygons: scale {[round(r['circumradius_of_the_image'], 6) for r in g]}, turn pi/n: {a}; (b) pentagons equivalent to their image: "
          f"{h[(5, 1)]['equivalent_to_the_start']} of 50: {b}; (c) hexagons after two steps: {h[(6, 2)]['equivalent_to_the_start']} of 50, after one: {h[(6, 1)]['equivalent_to_the_start']}: {cc}", len(g) + 3)

    # E5
    e = exp["E5"]
    s = load("schroeder")
    a = log["schroeder"]["series"][1:5] == e["schroeder_series"] and all(abs(r["koenigs_limit"] - r["arcsin_sqrt_squared"]) < 1e-10 for r in s) and len(s) == 4 \
        and all(abs(r["s_of_f_over_4_s"] - 1) < 1e-12 for r in s if r["x"] <= 0.5) and log["schroeder"]["half_iterate_largest_error_to_0.80"] < 1e-12
    ch = load("chebyshev")
    b = len(ch) == 36 and all(r["T_m_of_T_n_equals_T_mn"] for r in ch)
    ab = {r["n"]: r for r in load("abel")}
    const = ab[10 ** 6]["one_over_x_n_less_n_less_log_n"]
    cc = e["abel_constant_between"][0] < const < e["abel_constant_between"][1] and abs(const - ab[10 ** 5]["one_over_x_n_less_n_less_log_n"]) < 1e-3 \
        and e["abel_n_x_n_minus_1_at_million_between"][0] < abs(ab[10 ** 6]["n_x_n"] - 1) < e["abel_n_x_n_minus_1_at_million_between"][1]
    gv = load("gamma_variants")
    d = len(gv) == 3 and all(r["error_of_F_x_plus_1_equals_x_F_x"] < 1e-12 and abs(r["F_at_1"] - 1) < 1e-12
                             and r["first_k_with_negative_second_derivative_at_k_plus_quarter"] == e["bohr_mollerup_first_k"][str(r["e"])] for r in gv) \
        and log["gamma"]["smallest_second_difference_of_log_gamma"] > 0
    cw = load("cauchy_wild")
    ca = log["cauchy"]
    ee = ca["largest_f"] > e["wild_values_beyond"] and ca["smallest_f"] < -e["wild_values_beyond"] and ca["cells_of_the_20_by_20_grid_met"] == 400 \
        and abs(ca["hyers_largest_defect"] - e["hyers_ulam_bound"]) < 1e-4 and ca["hyers_limit_error_at_n_40"] < 1e-9 \
        and ca["hyers_largest_distance_from_x"] <= 0.3 + 1e-12 and all(0 < r["number"] < 0.01 for r in cw)
    judge("E5", a and b and cc and d and ee, f"(a) Schroeder: series, Koenigs's limit, the square root of the logistic map (error {log['schroeder']['half_iterate_largest_error_to_0.80']:.0e}): {a}; "
          f"(b) Chebyshev compositions, 36 pairs: {b}; (c) Abel: constant {const:.4f}, |n x_n - 1| = {abs(ab[10 ** 6]['n_x_n'] - 1):.3e}: {cc}; "
          f"(d) gamma variants first fail at k = {[r['first_k_with_negative_second_derivative_at_k_plus_quarter'] for r in gv]}: {d}; "
          f"(e) Cauchy: values {ca['smallest_f']} to {ca['largest_f']} near 0, {ca['cells_of_the_20_by_20_grid_met']} cells; Hyers {ca['hyers_largest_defect']:.6f}: {ee}",
          len(s) + len(ch) + len(ab) + len(gv) + len(cw))

    # E6
    e = exp["E6"]
    bn = [r["bernoulli_number"] for r in load("bernoulli")]
    a = bn == e["bernoulli"]
    em = {r["n"]: r for r in load("euler_maclaurin")}
    b = all(abs(em[int(n)]["remainder_times_240_n_8"] - v) < 0.005 for n, v in e["euler_maclaurin_ratio"].items())
    ps = load("power_sums")
    cc = len(ps) == 10 and all(r["formula_exact_for_n_1_to_20"] for r in ps)
    st = load("stirling")
    d = len(st) == 8 and all(r["whole_numbers"] and r["x_to_the_n_is_the_sum_over_falling_powers"] for r in st) \
        and [r["sum"] for r in st[:6]] == e["bell"] == [r["stop32_topologies_with_every_open_set_closed"] for r in st[:6]]
    judge("E6", a and b and cc and d, f"(a) Bernoulli's numbers to B_12: {a}; (b) Euler and Maclaurin's remainder {[round(em[n]['remainder_times_240_n_8'], 6) for n in (10, 20)]}: {b}; "
          f"(c) sums of powers, k = 1 to 10: {cc}; (d) Stirling's numbers, sums {[r['sum'] for r in st]}: {d}", len(bn) + len(em) + len(ps) + len(st))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
