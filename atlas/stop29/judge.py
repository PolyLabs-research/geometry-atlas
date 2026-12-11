"""Stop 29 judge: checks data/functional against docs/stop-29-predictions.md (with amendment 1) and data/expected/stop-29.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/functional")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-29.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # F1
    e = exp["F1"]
    P = load("polar_bodies")
    by = {p["name"]: p for p in P}
    a = len(P) == e["polytopes"] and all(p["bipolar_error"] < e["bipolar_tolerance"] and p["corners_of_the_polar"] == p["stop1_f_vector"][-1] for p in P)
    pairs = [("cube", "octahedron"), ("tesseract", "16-cell"), ("dodecahedron", "icosahedron"), ("120-cell", "600-cell")] + [(f"{d}-cube", f"{d}-orthoplex") for d in range(5, 9)]
    a &= all(by[x]["stop1_f_vector"] == by[y]["stop1_f_vector"][::-1] for x, y in pairs)
    a &= all(p["stop1_f_vector"] == p["stop1_f_vector"][::-1] for p in P if p["kind"] == "simplex" or p["name"] == "24-cell")
    rt = e["product_relative_tolerance"]
    b = all(abs(p["volume_product"] / e["cube_orthoplex_product"][str(p["dim"])] - 1) < rt for p in P if p["kind"] in ("cube", "cross-polytope"))
    b &= all(abs(p["volume_product"] / e["simplex_product"][str(p["dim"])] - 1) < rt for p in P if p["kind"] == "simplex")
    b &= all(by[n]["four_to_the_d_over_d_factorial"] < by[n]["volume_product"] < by[n]["square_of_stop6_ball_volume"] and by[n]["centrally_symmetric"] for n in e["others_between_bounds"])
    b &= sum(p["kind"] == "simplex" for p in P) == 6 and sum(p["kind"] in ("cube", "cross-polytope") for p in P) == 12
    t = e["ratio_tolerance"]
    c = all(abs(p["circumradius_over_inradius"] - p["dim"]) < t for p in P if p["kind"] == "simplex") \
        and all(abs(p["circumradius_over_inradius"] - math.sqrt(p["dim"])) < t for p in P if p["kind"] in ("cube", "cross-polytope")) \
        and all(abs(by[x]["circumradius_over_inradius"] - by[y]["circumradius_over_inradius"]) < t for x, y in pairs)
    d = all(p["the_same_at_every_corner"] for p in P) and all(p["facets_through_a_corner"] == p["dim"] for p in P if p["kind"] in ("simplex", "cube")) \
        and all(p["facets_through_a_corner"] == 2 ** (p["dim"] - 1) for p in P if p["kind"] == "cross-polytope") \
        and all(by[n]["facets_through_a_corner"] == v for n, v in e["facets_through_a_corner"].items())
    judge("F1", a and b and c and d, f"(a) polar of the polar to {max(p['bipolar_error'] for p in P):.0e}, corners of the polar = stop 1's facets, f-vectors reversed: {a}; (b) volume products: others "
          f"{[(n, round(by[n]['volume_product'], 4)) for n in e['others_between_bounds']]}: {b}; (c) radius ratios d and sqrt d, equal in dual pairs "
          f"({by['icosahedron']['circumradius_over_inradius']:.6f}, {by['600-cell']['circumradius_over_inradius']:.6f}): {c}; (d) facets through a corner: {d}", len(P))

    # F2
    e = exp["F2"]
    K, S, R = load("khinchin"), load("cube_slices"), load("random_slices")
    k = {r["case"]: r["value"] for r in K}
    a = k["100,000 random unit vectors in 8 dimensions: smallest mean"] >= e["khinchin_lower"] - 1e-12 and abs(k["a = (1, 1, 0, ..., 0)/sqrt 2"] - e["khinchin_lower"]) < 1e-12 \
        and abs(k["a = (1, ..., 1)/sqrt n, n = 16"] - e["n16"]) < 1e-6 and abs(k["a = (1, ..., 1)/sqrt n, n = 400"] - e["limit"]) < e["n400_tolerance"]
    st = e["slice_tolerance"]
    got = {(s["dimension"], s["direction"]): s["volume"] for s in S}
    want = {(3, "(1, 0, 0)"): e["slices"]["3"][0], (3, "(1, 1, 0)"): e["slices"]["3"][1], (3, "(1, 1, 1)"): e["slices"]["3"][2], (4, "(1, 0, 0, 0)"): e["slices"]["4"][0],
            (4, "(1, 1, 0, 0)"): e["slices"]["4"][1], (4, "(1, 1, 1, 0)"): e["slices"]["4"][2], (4, "(1, 1, 1, 1)"): e["slices"]["4"][3],
            (5, "(1, 1, 1, 1, 1)"): e["slices"]["5_diagonal"], (6, "(1, 1, 1, 1, 1, 1)"): e["slices"]["6_diagonal"]}
    b = set(got) == set(want) and all(abs(got[q] - want[q]) < st for q in want)
    c = len(R) == 4 and all(r["directions"] == e["random_directions"] and e["bounds"][0] - 1e-9 <= r["smallest_volume"] and r["largest_volume"] <= e["bounds"][1] + 1e-9 for r in R)
    judge("F2", a and b and c, f"(a) smallest mean {k['100,000 random unit vectors in 8 dimensions: smallest mean']:.6f}, at (1, 1, 0, ...) {k['a = (1, 1, 0, ..., 0)/sqrt 2']:.12f}, n = 16: "
          f"{k['a = (1, ..., 1)/sqrt n, n = 16']:.10f}, n = 400: {k['a = (1, ..., 1)/sqrt n, n = 400']:.6f}: {a}; (b) nine slices to {max(abs(got[q] - want[q]) for q in want):.0e}: {b}; (c) random slices between "
          f"{min(r['smallest_volume'] for r in R):.4f} and {max(r['largest_volume'] for r in R):.4f}: {c}", len(K) + len(S) + len(R))

    # F3
    e = exp["F3"]
    C, U, H = load("string_constants"), load("sup_constants"), load("h1_kernel")
    c_ = {r["condition"]: r for r in C}
    t = e["tolerance"]
    a = abs(c_["u = 0 at both ends"]["largest_ratio_of_norms"] - e["both_ends"]) < t and abs(c_["u = 0 at both ends"]["from_stop24"] - e["both_ends"]) < t \
        and abs(c_["u = 0 at one end"]["largest_ratio_of_norms"] - e["one_end"]) < t and abs(c_["u = 0 at one end"]["from_stop24"] - e["one_end"]) < t \
        and abs(c_["u of mean zero"]["largest_ratio_of_norms"] - e["mean_zero"]) < t
    ss = log["sine_series"]
    b = all(abs(u["tent_function_value_over_norm_of_derivative"] - u["sqrt_x_times_1_minus_x"]) < t and abs(u["sqrt_of_stop24_kernel_on_the_diagonal"] - u["sqrt_x_times_1_minus_x"]) < t for u in U) \
        and abs(next(u for u in U if u["x"] == 0.5)["tent_function_value_over_norm_of_derivative"] - e["sup_constant"]) < t and ss["largest_ratio_anywhere"] < e["sup_constant"] \
        and ss["largest_excess_over_sqrt_x_1_minus_x"] <= 1e-12
    h = {r["x"]: r for r in H}
    h1 = log["h1"]
    c = abs(h1["best_constant"] - e["h1_constant"]) < e["h1_tolerance"] and h1["where"] in (0.0, 1.0) and abs(h[0.5]["squared_constant"] - e["h1_squared_at_middle"]) < e["h1_tolerance"] \
        and h1["largest_error_on_201_points"] < e["h1_tolerance"]
    judge("F3", a and b and c, f"(a) ratios {[round(r['largest_ratio_of_norms'], 10) for r in C]}: {a}; (b) tent functions reach sqrt(x(1 - x)); largest ratio among the sine series "
          f"{ss['largest_ratio_anywhere']:.4f}: {b}; (c) best constant {h1['best_constant']:.9f} at x = {h1['where']}, squared constant at the middle {h[0.5]['squared_constant']:.9f} "
          f"(the one-basis method first used gave {h[0.5]['with_one_polynomial_basis_first_used']:.6f}): {c}", len(C) + len(U) + len(H))

    # F4
    e = exp["F4"]
    F, L, D, M = load("frames"), load("lines"), load("hilbert_determinants"), load("muntz_distances")
    ft = e["frame_tolerance"]
    d22 = log["stop22_designs"]
    a = len(F) == 23 and all(f["largest_error_of_frame_operator_over_N_R2_over_d"] < ft and abs(f["sum_of_squared_inner_products"] / f["N2_R4_over_d"] - 1) < ft for f in F) \
        and d22["rows"] == e["stop22_rows"] and d22["largest_error_of_first_frame_potential_times_dimension"] < ft
    l = {r["name"]: r for r in L}
    simplex = [r for r in L if r["from"] == "the corners themselves"]
    b = l["icosahedron"]["equiangular"] and abs(l["icosahedron"]["largest_cos"] - e["icosahedron_cos"]) < 1e-9 and abs(l["icosahedron"]["welch_bound"] - e["icosahedron_cos"]) < 1e-9 and l["icosahedron"]["lines_or_vectors"] == 6
    b &= l["cube"]["equiangular"] and l["cube"]["lines_or_vectors"] == 4 and abs(l["cube"]["largest_cos"] - e["cube_cos"]) < 1e-9 and abs(l["cube"]["welch_bound"] - e["cube_cos"]) < 1e-9
    b &= len(simplex) == 6 and all(r["equiangular"] and r["lines_or_vectors"] == r["dim"] + 1 and abs(r["largest_cos"] - 1 / r["dim"]) < 1e-9 and abs(r["welch_bound"] - 1 / r["dim"]) < 1e-9 for r in simplex)
    dd = l["dodecahedron"]
    b &= dd["lines_or_vectors"] == 10 and len(dd["distinct_values_of_cos"]) == 2 and all(abs(x - y) < 1e-8 for x, y in zip(dd["distinct_values_of_cos"], e["dodecahedron_cos"])) \
        and abs(dd["welch_bound"] - e["dodecahedron_welch"]) < 1e-9 and dd["largest_cos"] > dd["welch_bound"]
    c = [r["determinant"] for r in D] == e["hilbert_determinants"] and len(M) == 3 and all(r["equal"] for r in M) and abs(M[1]["distance"] - e["muntz_distance_second_case"]) < 1e-6
    judge("F4", a and b and c, f"(a) 23 tight frames to {max(f['largest_error_of_frame_operator_over_N_R2_over_d'] for f in F):.0e}, stop 22's seven sets too: {a}; (b) equal angles: icosahedron "
          f"{l['icosahedron']['largest_cos']:.6f}, cube {l['cube']['largest_cos']:.6f}, simplices 1/d; dodecahedron {dd['distinct_values_of_cos']} above {dd['welch_bound']:.6f}: {b}; (c) Hilbert determinants "
          f"and three distances exact; the second distance {M[1]['distance']:.6f}: {c}", len(F) + len(L) + len(D) + len(M))

    # F5
    e = exp["F5"]
    Y, I = load("fourier_lebesgue"), load("interpolation_lebesgue")
    y = {r["n"]: r for r in Y}
    a = abs(y[1]["fourier_lebesgue_constant"] - e["L1"]) < e["L_tolerance"] and abs(y[100]["minus_4_over_pi_squared_log_2n_plus_1"] - e["limit_constant"]) < e["limit_tolerance_at_100"] \
        and all(abs(y[n]["fejer_constant"] - e["fejer"]) < e["L_tolerance"] for n in (1, 10, 100))
    i = {(r["points"], r["nodes"]): r for r in I}
    eq, ch = i[(21, "equally spaced")], i[(21, "Chebyshev zeros")]
    b = abs(eq["lebesgue_constant"] - e["equispaced_21"]) < e["equispaced_tolerance"] and abs(ch["lebesgue_constant"] - e["chebyshev_21"]) < e["chebyshev_tolerance"]
    c = e["runge_equispaced_between"][0] < eq["largest_error_on_the_runge_function"] < e["runge_equispaced_between"][1] and ch["largest_error_on_the_runge_function"] < e["runge_chebyshev_below"]
    judge("F5", a and b and c, f"(a) L_1 = {y[1]['fourier_lebesgue_constant']:.10f}; L_100 minus the logarithm {y[100]['minus_4_over_pi_squared_log_2n_plus_1']:.6f}; Fejer "
          f"{[round(y[n]['fejer_constant'], 10) for n in (1, 10, 100)]}: {a}; (b) 21 points: {eq['lebesgue_constant']:.2f} equally spaced, {ch['lebesgue_constant']:.4f} Chebyshev: {b}; (c) Runge's function: errors "
          f"{eq['largest_error_on_the_runge_function']:.3f} and {ch['largest_error_on_the_runge_function']:.5f}: {c}", len(Y) + len(I))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
