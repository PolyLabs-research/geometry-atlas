"""Stop 24 judge: checks data/operators against docs/stop-24-predictions.md and data/expected/stop-24.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/operators")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-24.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # O1
    S, C, H, F = load("spectral_projections"), load("group_idempotents"), load("heat_semigroup"), load("product_formulas")
    bad = []
    for s in S:
        ok = s["degree_of_minimal_polynomial"] == s["distinct_eigenvalues_stop20"] == s["largest_degree_from_three_random_vectors"] and s["coefficients_are_whole_numbers"] \
            and s["polynomial_of_the_matrix_is_zero_modulo_3_primes"] and s["stop20_eigenvalues_are_its_roots_to"] < 1e-9
        ok &= max(s["eigen_equation_error"], s["idempotent_error"], s["symmetry_error"], s["orthogonality_error"], s["sum_minus_identity"]) < 1e-9
        ok &= len(s["traces"]) == len(s["multiplicities_stop20"]) and all(abs(t - m) < 1e-7 for t, m in zip(s["traces"], s["multiplicities_stop20"]))
        ok &= max(s["exponential_error"], s["resolvent_error"], s["square_root_error"]) < 1e-9
        if not ok:
            bad.append(s["name"])
    ok_b = len(C) == 9 and all(c["largest_difference"] < 1e-9 and c["rank"] == c["character_degree"] ** 2 and abs(c["eigenvalue"] - c["eigenvalue_stop20"]) < 1e-7 for c in C)
    ok_d = [h["t"] for h in H] == exp["heat_times"] and all(h["smallest_entry"] > -1e-12 and h["row_sum_error"] < 1e-12
                                                               and abs(h["distance_from_projection_on_constants"] - h["exp_minus_gap_t"]) < 1e-9 for h in H)
    pf = log["product_formulas"]
    tol = exp["product_formula"]["tolerance"]
    ok_e = pf["tesseract_directions"] == 4 and pf["tesseract_error"] < 1e-12 and abs(pf["slope_alternating"] + 1) < tol and abs(pf["slope_symmetric"] + 2) < tol \
        and [F[0]["steps"], F[-1]["steps"]] == exp["product_formula"]["steps"]
    big = log["large_graph"]
    judge("O1", not bad and len(S) == exp["graphs"] and ok_b and ok_d and ok_e,
          f"(a) {len(S)} graphs: minimal polynomial (exact) of degree = stop 20's number of eigenvalues, up to {max(s['degree_of_minimal_polynomial'] for s in S)} for the "
          f"{big['name']}; projections idempotent, orthogonal, complete, traces = multiplicities (failures {bad}); (b) 600-cell projections = characters of stop 13 to "
          f"{max(c['largest_difference'] for c in C):.0e}: {ok_b}; (c) functions of L to {max(max(s['exponential_error'], s['resolvent_error'], s['square_root_error']) for s in S):.0e}; "
          f"(d) heat semigroup: {ok_d}; (e) tesseract product exact to {pf['tesseract_error']:.0e}, slopes {pf['slope_alternating']:.3f} and {pf['slope_symmetric']:.4f}: {ok_e}",
          len(S) + len(C) + len(H) + len(F))

    # O2
    V, P, GE, GT = load("volterra_singular_values"), load("volterra_powers"), load("green_eigenvalues"), load("green_traces")
    ok_a = len(V) == 10 and all(abs(v["singular_value"] - v["predicted"]) < 1e-8 for v in V) and abs(V[0]["singular_value"] - exp["volterra"]["norm"]) < 1e-8
    kf = [p["k_factorial_times_norm"] for p in P]
    ok_b = len(P) == 12 and all(a > b for a, b in zip(kf, kf[1:])) and all(p["k_factorial_times_norm"] <= p["hilbert_schmidt_value"] + 1e-12 for p in P) \
        and abs(kf[-1] - 0.5) < exp["volterra"]["within_at_12"] and all(a > b for a, b in zip([p["k_th_root_of_norm"] for p in P], [p["k_th_root_of_norm"] for p in P][1:]))
    ok_c = len(GE) == 10 and all(abs(g["eigenvalue"] - g["predicted"]) < 1e-8 for g in GE) \
        and all(abs(g["trace_by_integrating_the_kernel"] - e) < 1e-12 and abs(g["stop19_zeta_over_power_of_pi"] - e) < 1e-12 for g, e in zip(GT, exp["green"]["traces"]))
    judge("O2", ok_a and ok_b and ok_c,
          f"(a) Volterra singular values 2/((2k-1) pi) to {max(abs(v['singular_value'] - v['predicted']) for v in V):.0e}: {ok_a}; (b) k! |V^k| = {[round(x, 4) for x in kf]}: {ok_b}; "
          f"(c) Green eigenvalues to {max(abs(g['eigenvalue'] - g['predicted']) for g in GE):.0e}, traces {[g['trace_by_integrating_the_kernel'] for g in GT]} = stop 19's zeta values over powers of pi: {ok_c}",
          len(V) + len(P) + len(GE) + len(GT))

    # O3
    T, SH, RS, D, G = load("toeplitz_sections"), load("shift"), load("real_symbols"), load("szego_determinants"), load("gessel")
    polys = [t for t in T if t["kind"] == "polynomial of stop 19"]
    clean = [t for t in polys if t["zeros_on_circle_stop19"] == 0]
    cyc = [t for t in polys if t["zeros_on_circle_stop19"] > 0]
    bad_a = [t["symbol"] for t in clean if t["singular_values_below_1e_8"] != t["zeros_inside_stop19"] or t["zeros_inside_stop19"] != t["winding_number_stop19"]
             or t["next_singular_value_over_largest"] <= exp["toeplitz"]["next_above"]]
    lo, hi = exp["toeplitz"]["cyclotomic_factor"]
    bad_a += [t["symbol"] for t in cyc if not lo <= t["smallest_at_250_over_smallest_at_1000"] <= hi]
    wind = [t for t in T if t["kind"] == "prescribed winding number"]
    bad_b = [t["symbol"] for t in wind if t["singular_values_below_1e_8"] != abs(t["winding_number_stop19"])]
    ok_c = all(abs(s["log_smallest_singular_value"] / s["size_times_log_c"] - 1) < 0.05 and s["largest_eigenvalue_of_the_shift"] == 0 for s in SH) and [s["c"] for s in SH] == exp["toeplitz"]["shift_c"]
    factor = RS[0]["gap_to_maximum"] / RS[1]["gap_to_maximum"]
    ok_d = log["toeplitz_of_2_cos"]["largest_difference_from_2_cos_k_pi_over_n_plus_1"] < 1e-9 and all(r["smallest_eigenvalue"] > -1.5 and r["largest_eigenvalue"] < 3 for r in RS) \
        and exp["toeplitz"]["gap_factor"][0] <= factor <= exp["toeplitz"]["gap_factor"][1]
    d10 = next(d for d in D if d["n"] == 10)
    want = exp["toeplitz"]["permutations_without_long_increasing_run"]
    ok_e = abs(d10["determinant"] - math.e) < 1e-12 and all(g["equal"] for g in G) and len(G) == 36 \
        and all([int(g["coefficient_times_N_factorial_squared"]) for g in G if g["n"] == n] == want[str(n)] for n in (1, 2, 3))
    judge("O3", not bad_a and len(clean) == 16 and len(cyc) == 3 and not bad_b and len(wind) == 7 and ok_c and ok_d and ok_e,
          f"(a) 16 polynomials: small singular values = zeros inside = winding number {[t['singular_values_below_1e_8'] for t in clean]}, next above "
          f"{min(t['next_singular_value_over_largest'] for t in clean):.1e}; cyclotomic factors {[round(t['smallest_at_250_over_smallest_at_1000'], 2) for t in cyc]} (failures {bad_a}); "
          f"(b) winding -3..3 gives {[t['singular_values_below_1e_8'] for t in wind]} (failures {bad_b}); (c) shift: {[round(s['log_smallest_singular_value'] / s['size_times_log_c'], 4) for s in SH]}: {ok_c}; "
          f"(d) real symbol: gap factor {factor:.2f}: {ok_d}; (e) determinant at n = 10 minus e = {d10['determinant'] - math.e:.1e}; Gessel coefficients = hook sums for {sum(g['equal'] for g in G)} of {len(G)}: {ok_e}",
          len(T) + len(SH) + len(RS) + len(D) + len(G))

    # O4
    N = load("numerical_ranges")
    pol = [r for r in N if r["matrix"].startswith("cyclic")]
    dis = [r for r in N if r["matrix"].startswith("shift")]
    ok_a = [r["size"] for r in pol] == exp["numerical_range"]["polygons"] and all(r["support_function_error"] < 1e-10 and abs(r["area"] - r["expected_area"]) < 1e-9
                                                                                   and abs(r["stop1_polygon_area"] - r["expected_area"]) < 1e-9 for r in pol)
    ok_b = [dis[0]["size"], dis[-1]["size"]] == exp["numerical_range"]["jordan_sizes"] and len(dis) == 19 and all(abs(r["radius"] - r["expected_radius"]) < 1e-10 and r["support_function_error"] < 1e-10 for r in dis)
    nr = log["numerical_range"]
    ok_cd = nr["ellipse_error_20_matrices"] < 1e-9 and nr["largest_half_norm_minus_radius"] <= 1e-9 and nr["largest_radius_minus_norm"] <= 1e-9 and nr["largest_relative_excess_of_w_of_power"] <= 1e-9
    judge("O4", ok_a and ok_b and ok_cd,
          f"(a) cyclic shifts: regular polygons with stop 1's areas (support function to {max(r['support_function_error'] for r in pol):.0e}): {ok_a}; (b) shift matrices: discs of radius "
          f"cos(pi/(n+1)) to {max(abs(r['radius'] - r['expected_radius']) for r in dis):.0e}: {ok_b}; (c) ellipses to {nr['ellipse_error_20_matrices']:.0e}; (d) w between norm/2 and norm, "
          f"w(A^k) <= w(A)^k (largest relative excess {nr['largest_relative_excess_of_w_of_power']:.3f}): {ok_cd}", len(N))

    # O5
    J, E = load("jacobi_perturbations"), load("gegenbauer_jacobi")
    bad = []
    for j in J:
        key = str(int(j["b"])) if float(j["b"]).is_integer() and str(int(j["b"])) in exp["jacobi"]["outside"] else str(j["b"])
        if key in exp["jacobi"]["outside"]:
            ok = j["eigenvalues_outside"] == 1 and abs(j["the_one_outside"] - exp["jacobi"]["outside"][key]) < 1e-10 and abs(j["b_plus_1_over_b"] - exp["jacobi"]["outside"][key]) < 1e-12
        else:
            ok = j["b"] in exp["jacobi"]["none"] and j["eigenvalues_outside"] == 0
        if not (ok and j["interlacing"]):
            bad.append(j["b"])
    judge("O5", log["free_jacobi_error"] < 1e-9 and not bad and len(J) == 7 and len(E) == exp["jacobi"]["gegenbauer_cases"] and max(e["largest_difference"] for e in E) < 1e-9,
          f"(a) free matrix to {log['free_jacobi_error']:.0e}; (b) eigenvalue outside [-2, 2] {[(j['b'], j['the_one_outside']) for j in J]}, interlacing (failures {bad}); "
          f"(c) {len(E)} Gegenbauer matrices: eigenvalues = zeros of stop 6's polynomials to {max(e['largest_difference'] for e in E):.0e}", len(J) + len(E))

    # O6
    GM = load("gauss_map")
    gm = log["gauss_map"]
    errs = [abs(GM[k]["eigenvalue"] - e) for k, e in enumerate(exp["gauss_map"]["eigenvalues"])]
    ok = all(er < t for er, t in zip(errs, exp["gauss_map"]["tolerances"])) and max(abs(g["imaginary_part"]) for g in GM[:8]) < 1e-12 \
        and gm["eigenfunction_coefficients_minus_those_of_1_over_1_plus_x"] < 1e-9 and abs(gm["trace_of_the_matrix_in_powers_of_x_minus_1"] - gm["sum_over_fixed_points"]) < 1e-9 \
        and abs(gm["sum_of_60_eigenvalues"] - gm["sum_over_fixed_points"]) < 1e-9 and abs(gm["sum_over_fixed_points"] - exp["gauss_map"]["trace"]) < exp["gauss_map"]["trace_tolerance"]
    judge("O6", ok and len(GM) == 12,
          f"eigenvalues {[round(g['eigenvalue'], 10) for g in GM[:4]]} (errors {[f'{e:.0e}' for e in errs]}); eigenfunction 1/(1 + x) to "
          f"{gm['eigenfunction_coefficients_minus_those_of_1_over_1_plus_x']:.0e}; sum of eigenvalues {gm['sum_of_60_eigenvalues']:.12f} = sum over fixed points "
          f"{gm['sum_over_fixed_points']:.12f}", len(GM))

    (OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
