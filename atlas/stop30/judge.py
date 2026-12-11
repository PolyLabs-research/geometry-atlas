"""Stop 30 judge: checks data/measure against docs/stop-30-predictions.md and data/expected/stop-30.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/measure")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-30.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # L1
    e = exp["L1"]
    C, F, S, U = load("cantor_covers"), load("fat_cantor_covers"), load("staircase"), load("cantor_fourier")
    c15 = next(c for c in C if c["k"] == 15)
    a = c15["their_total_length"] < e["thin_upper_sum_below_at_15"] and all(abs(c["length_left_after_k_steps"] - (2 / 3) ** c["k"]) < 1e-15 for c in C)
    up = [f["total_length_of_cells_meeting_the_set"] for f in F]
    fc = log["fat_cantor"]
    b = [f["m"] for f in F] == [8, 12, 16, 20] and all(u > e["fat_measure"] for u in up) and all(x > y for x, y in zip(up, up[1:])) and up[-1] - e["fat_measure"] < e["fat_upper_within_at_2_to_minus_20"] \
        and all(e["fat_ratio_between"][0] < f["excess_over_sqrt_of_cell_length"] < e["fat_ratio_between"][1] for f in F) \
        and fc["cells_of_length_2_to_minus_8_and_2_to_minus_12_containing_no_piece_of_a_gap"] == 0 and abs(fc["removed_through_13_steps"] - fc["one_half_minus_2_to_minus_14"]) < 1e-15
    s = {r["quantity"]: r for r in S}
    c = abs(s["integral of the staircase"]["value"] - e["integral_of_staircase"]) < e["integral_tolerance"] and abs(s["integral of its square"]["value"] - e["integral_of_its_square"]) < e["integral_tolerance"] \
        and all(abs(s[f"length of the graph of the approximation of step {n}"]["value"] - v) < 1e-9 for n, v in e["arc_lengths"].items())
    d = abs(s["mean of Cantor's measure"]["value"] - e["cantor_mean"]) < e["moment_tolerance"] and abs(s["second moment of Cantor's measure"]["value"] - e["cantor_second_moment"]) < e["moment_tolerance"] \
        and [u["n"] for u in U] == e["fourier_n"] and all(abs(u["size_of_the_coefficient_at_3_to_the_n"] - abs(e["fourier_product"])) < e["fourier_tolerance"] for u in U)
    judge("L1", a and b and c and d, f"(a) cells meeting Cantor's set at k = 15: total length {c15['their_total_length']:.5f}: {a}; (b) fat set: {[round(u, 5) for u in up]}, excess over sqrt of cell length "
          f"{[round(f['excess_over_sqrt_of_cell_length'], 4) for f in F]}: {b}; (c) staircase integrals {s['integral of the staircase']['value']:.7f}, {s['integral of its square']['value']:.7f}, lengths to 1e-9: {c}; "
          f"(d) moments and Fourier sizes {U[0]['size_of_the_coefficient_at_3_to_the_n']:.10f} for n = 0 to 6: {d}", len(C) + len(F) + len(S) + len(U))

    # L2
    e = exp["L2"]
    G, D, N = load("flake_ratios"), load("correlation_dimensions"), load("cell_counts")
    g = {r["shape"]: r for r in G}
    rt = e["ratio_tolerance"]
    a = all(abs(g[f"regular {n}-gon"]["touching_ratio"] - v) < rt and abs(g[f"regular {n}-gon"]["expected_ratio"] - v) < rt for n, v in e["polygon_ratio"].items()) \
        and all(abs(g[k]["touching_ratio"] - v) < rt for k, v in e["solid_ratio"].items()) and len(G) == 15
    b = all(abs(g[f"regular {n}-gon"]["similarity_dimension"] - v) < 1e-8 for n, v in e["polygon_dimension"].items()) and all(abs(g[k]["similarity_dimension"] - v) < 1e-8 for k, v in e["solid_dimension"].items())
    c = len(N) == 15 and all(r["cells_of_side_3_to_minus_k"] == r["expected"] == e["exact_counts"][r["set"]] ** r["k"] for r in N)
    dd = {r["set"]: r for r in D}
    d = set(dd) == set(e["correlation_sets"]) and all(abs(dd[k]["similarity_dimension"] - v) < 1e-8 and abs(dd[k]["dimension_from_pairs"] / v - 1) < e["correlation_relative_tolerance"] for k, v in e["correlation_sets"].items())
    judge("L2", a and b and c and d, f"(a) touching ratios from the gauge = the formulas for 10 polygons and 5 solids: {a}; (b) similarity dimensions: {b}; (c) cell counts 2^k, 8^k, 20^k: {c}; "
          f"(d) dimensions from pairs off by {[f'{r['relative_difference']:+.1%}' for r in D]}: {d}", len(G) + len(D) + len(N))

    # L3
    e = exp["L3"]
    I, A, ID, L = load("iterated_integrals"), load("absolute_integral"), load("sphere_identities"), load("limits_of_integrals")
    a = all(abs(r["value"] - w) < e["iterated_tolerance"] for r, w in zip(I, e["iterated"])) and all(abs(r["integral_of_the_absolute_value_over_e_1_squared"] - e["absolute_integral"][str(r["e"])]) < e["absolute_tolerance"] for r in A) and len(A) == 3
    ds = log["double_series"]
    b = [ds["sum_of_row_sums"], ds["sum_of_column_sums"]] == e["double_series"]
    t = e["identity_tolerance"]
    c = [r["d"] for r in ID] == e["gaussian_dims"] and all(abs(r["area_times_gamma_over_2"] - r["pi_to_the_d_over_2"]) < t for r in ID) \
        and all(abs(r["volume_by_slices"] - r["stop6_volume"]) < t for r in ID if r["d"] in e["slices_dims"])
    con = {r["n"]: r for r in L if r["family"].startswith("n x")}
    esc = [r for r in L if r["family"].startswith("n^2")]
    d = all(abs(con[int(n)]["integral"] - v) < 1e-9 and abs(con[int(n)]["expected"] - v) < 1e-9 for n, v in e["concentrating"].items()) and len(esc) == 3 and all(abs(r["integral"] - e["escaping_integral"]) < 1e-9 for r in esc)
    judge("L3", a and b and c and d, f"(a) iterated integrals {I[0]['value']:.10f} and {I[1]['value']:.10f}; absolute value {[round(r['integral_of_the_absolute_value_over_e_1_squared'], 7) for r in A]}: {a}; "
          f"(b) sums {ds['sum_of_row_sums']} and {ds['sum_of_column_sums']}: {b}; (c) stop 6's areas and volumes: {c}; (d) limits {[round(con[n]['integral'], 9) for n in (10, 100, 1000)]}, escaping mass "
          f"{[round(r['integral'], 10) for r in esc]}: {d}", len(I) + len(A) + len(ID) + len(L))

    # L4
    e = exp["L4"]
    P, SH, B = load("sphere_coordinate"), load("shells"), load("cube_and_ball")
    p = {r["d"]: r for r in P}
    a = [r["d"] for r in P] == e["dims"] and all(abs(r["variance"] - 1 / r["d"]) < 1e-9 for r in P) and all(abs(p[int(d)]["band_measure"] - v) < e["band_tolerance"] for d, v in e["band"].items()) \
        and all(abs(r["sampled_band"] - r["band_measure"]) <= e["sample_tolerance_sigmas"] * r["standard_error"] + 1e-12 for r in P) and e["band_limit"] < p[1000]["band_measure"] < p[100]["band_measure"]
    b = all(abs(r["share_of_the_ball_in_the_outer_shell_of_thickness_1_over_d"] - e["shell"][str(r["d"])]) < 1e-12 for r in SH) and len(SH) == 4
    cube = log["cube_d_100"]
    c = [r["d"] for r in B] == e["cube_ball_dims"] and all(abs(r["sampled_share"] - r["stop6_ball_volume_over_2_to_the_d"]) <= 5 * r["standard_error"] for r in B if r["sampled_share"] is not None) \
        and sum(r["sampled_share"] is not None for r in B) == 5 and abs(cube["share_nearer_the_centre_than_sqrt_d_over_12"] - 0.5) < e["cube_half_fraction_within_at_100"]
    judge("L4", a and b and c, f"(a) variances 1/d; bands {[round(p[d]['band_measure'], 9) for d in (10, 100, 1000)]}, sampled {[p[d]['sampled_band'] for d in (10, 100, 1000)]}: {a}; (b) shells "
          f"{[round(r['share_of_the_ball_in_the_outer_shell_of_thickness_1_over_d'], 6) for r in SH]}: {b}; (c) cube and ball: sampled within 5 standard errors for d = 2 to 6; share at d = 100: "
          f"{cube['share_nearer_the_centre_than_sqrt_d_over_12']:.4f}: {c}", len(P) + len(SH) + len(B))

    # L5
    e = exp["L5"]
    H, X, R = load("random_rotations"), load("su2_characters"), load("solid_rotation_groups")
    h = {r["quantity"]: r for r in H}
    a = abs(h["mean angle of a random rotation"]["expected"] - e["mean_angle"]) < 1e-12 and abs(h["probability of at most a quarter turn"]["expected"] - e["quarter_turn_probability"]) < 1e-12 \
        and all(abs(r["value"] - r["expected"]) <= 5 * r["standard_error"] for r in H)
    b = len(X) == 15 and all(abs(r["by_quadrature"] - r["expected"]) < 1e-12 and abs(r["sampled"] - r["expected"]) <= 5 * r["standard_error"] + 1e-12 for r in X)
    c = all(r["rotations"] == e["group_orders"][r["solid"]] and abs(r["mean_trace"]) < 1e-12 and abs(r["mean_squared_trace"] - 1) < 1e-12 and abs(r["mean_number_of_corners_left_in_place"] - 1) < 1e-12
            and json.loads(r["angles_in_degrees"]) == e["angles_degrees"][r["solid"]] for r in R) and len(R) == 5
    judge("L5", a and b and c, f"(a) mean angle {h['mean angle of a random rotation']['value']:.5f} ({abs(h['mean angle of a random rotation']['value'] - e['mean_angle']) / h['mean angle of a random rotation']['standard_error']:.1f} "
          f"standard errors off), quarter turn {h['probability of at most a quarter turn']['value']:.5f}: {a}; (b) 15 pairs of characters by quadrature to {max(abs(r['by_quadrature'] - r['expected']) for r in X):.0e}, sampled within 5: {b}; "
          f"(c) rotation groups {[r['rotations'] for r in R]} with the predicted angles: {c}", len(H) + len(X) + len(R))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
