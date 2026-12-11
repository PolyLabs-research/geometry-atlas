"""Stop 27 judge: checks data/dynamics against docs/stop-27-predictions.md and data/expected/stop-27.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/dynamics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-27.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # Y1
    e = exp["Y1"]
    G, R, C, W = load("three_gaps"), load("return_times"), load("continued_fraction"), load("gauss_map_forgetting")
    a = [g["rotation"] for g in G] == e["rotations"] and all(g["largest_number_of_lengths"] <= 3 and g["largest_error_of_largest_equals_sum"] < 1e-9
                                                               and g["cases_with_three_lengths"] + g["cases_with_two_lengths"] + g["cases_with_one_length"] == e["N_up_to"] - 1 for g in G)
    vals = sorted(r["return_time"] for r in R)
    b = len(R) == 3 and all(r["is_fibonacci"] for r in R) and vals[2] == vals[0] + vals[1] and R[0]["returns"] == e["returns"] and abs(R[0]["mean_return_time"] - e["mean_return"]) < e["mean_tolerance"]
    c0 = C[0]
    fr = [c0["frequency_of_1"], c0["frequency_of_2"], c0["frequency_of_3"]]
    c = all(abs(f - w) < e["frequency_tolerance"] for f, w in zip(fr, e["frequencies"])) and abs(c0["geometric_mean"] - e["khinchin"]) < e["khinchin_tolerance"] \
        and abs(c0["quotients_times_levy_constant_over_log_denominator"] - 1) < e["levy_ratio_tolerance"] and c0["digits_of_numerator_and_denominator"] == e["digits_of_the_fraction"]
    w12 = next(w for w in W if w["step"] == e["wirsing_step"])
    d = abs(w12["ratio_to_previous"] - e["wirsing"]) < e["wirsing_tolerance"] and abs(w12["stop24_second_eigenvalue"] - e["wirsing"]) < 1e-6 and abs(W[-1]["density_at_1"] - e["limit_at_1"]) < 1e-6
    judge("Y1", a and b and c and d, f"(a) at most {max(g['largest_number_of_lengths'] for g in G)} lengths, largest = sum to {max(g['largest_error_of_largest_equals_sum'] for g in G):.0e}: {a}; "
          f"(b) return times {vals}, mean {R[0]['mean_return_time']:.5f}: {b}; (c) frequencies {[round(f, 4) for f in fr]}, geometric mean {c0['geometric_mean']:.4f}, Levy ratio "
          f"{c0['quotients_times_levy_constant_over_log_denominator']:.4f}: {c}; (d) factor at step 12: {w12['ratio_to_previous']:.8f}: {d}", len(G) + len(R) + len(C) + len(W))

    # Y2
    e = exp["Y2"]
    F, P, S, T, W3, H = load("feigenbaum"), load("logistic_periodic_points"), load("logistic_statistics"), load("chebyshev_compositions"), load("period_three_window"), load("sharkovskii")
    f = {r["n"]: r for r in F}
    a = f[0]["R"] == 2.0 and abs(f[1]["R"] - e["R1"]) < 1e-12 and all(abs(f[int(n)]["ratio_of_differences"] - e["delta"]) < t for n, t in e["delta_tolerance"].items()) \
        and abs(f[8]["ratio_of_distances"] - e["alpha"]) < e["alpha_tolerance_at_8"] and all(r["return_error"] < 1e-9 for r in F)
    st = {r["quantity"]: r for r in S}
    b = [r["solutions_of_f_n_x_equals_x"] for r in P] == e["solutions_at_4"]
    b &= abs(st["mean of log|f'|"]["value"] - e["lyapunov"]) < e["lyapunov_tolerance"] and st["largest difference from the arcsine distribution"]["value"] < e["ks_below"]
    b &= abs(st["mean time between visits to [0.2, 0.3]"]["value"] / e["mean_return_to_0.2_0.3"] - 1) < e["return_tolerance"]
    dens = st["density in [0.49, 0.51] divided by 4"]
    b &= abs(dens["value"] / dens["expected"] - 1) < e["density_tolerance"] and abs(dens["expected"] - e["stop25_density"]) < 1e-5
    c = len(T) == e["chebyshev_pairs"] and all(r["composition_equals_T_mn"] for r in T) and log["logistic_is_chebyshev"]
    w3 = {f"{r['r']:.4f}": r["solutions_of_f3_x_equals_x"] for r in W3}
    win = log["window"]
    d = w3 == e["solutions_of_f3"] and win["period_3_error"] < 1e-10 and win["period_1_distance"] > 1e-3 and win["mean_log_derivative"] < 0 \
        and [h["period"] for h in H if h["cycles"] >= 1 and h["its_return_error"] < 1e-9] == e["periods_present"]
    judge("Y2", a and b and c and d, f"(a) ratios {f[6]['ratio_of_differences']:.6f} (n = 6), {f[8]['ratio_of_differences']:.6f} (n = 8); distances {f[8]['ratio_of_distances']:.6f}: {a}; (b) solutions "
          f"{[r['solutions_of_f_n_x_equals_x'] for r in P]} (the coarse grid first used found {[r['found_with_the_coarse_grid_first_used'] for r in P][-3:]} for n = 8, 9, 10), "
          f"mean log|f'| {st['mean of log|f%s|' % chr(39)]['value']:.6f}, arcsine {st['largest difference from the arcsine distribution']['value']:.1e}, return time "
          f"{st['mean time between visits to [0.2, 0.3]']['value']:.4f}, density/4 {dens['value']:.5f}: {b}; (c) Chebyshev {sum(r['composition_equals_T_mn'] for r in T)} of {len(T)}: {c}; "
          f"(d) f^3 = x: {w3}; at 3.83 mean log|f'| {win['mean_log_derivative']:.4f}, cycles {[(h['period'], h['cycles']) for h in H]}: {d}", len(F) + len(P) + len(S) + len(T) + len(W3) + len(H))

    # Y3
    e = exp["Y3"]
    W2, CP, CG, MX = load("golden_mean_words"), load("cat_periodic_points"), load("cat_grid_periods"), load("mixing")
    a = [w["words"] for w in W2] == e["fibonacci_words"] and [w["rings"] for w in W2][:8] == e["lucas_rings"] and abs(W2[-1]["ratio_to_previous"] - e["golden_ratio"]) < 1e-6
    b = [c["points_counted"] for c in CP] == e["cat_periodic_points"] and all(c["points_counted"] == c["determinant"] == c["trace_of_power_minus_2"] for c in CP)
    c = {str(g["N"]): g["period"] for g in CG} == e["cat_grid_periods"]
    chi = {(m["map"], m["step"]): m["chi_squared_per_degree_of_freedom"] for m in MX}
    d = all(chi[("cat map", k)] > e["chi2_above_for_steps_0_to_3"] for k in range(4)) and chi[("cat map", 12)] < e["chi2_below_at_step_12"] and chi[("translation", 12)] > e["translation_chi2_above_at_12"]
    judge("Y3", a and b and c and d, f"(a) words Fibonacci, rings Lucas, ratio {W2[-1]['ratio_to_previous']:.9f}: {a}; (b) cat-map points {[c_['points_counted'] for c_ in CP]}: {b}; (c) grid periods "
          f"{[g['period'] for g in CG]}: {c}; (d) chi-squared per degree: cat {chi[('cat map', 3)]:.0f} at step 3, {chi[('cat map', 12)]:.2f} at step 12; translation {chi[('translation', 12)]:.0f}: {d}",
          len(W2) + len(CP) + len(CG) + len(MX))

    # Y4
    e = exp["Y4"]
    B, EL, SE = load("polygon_billiards"), load("ellipse_billiard"), load("billiard_sensitivity")
    tol = e["length_tolerance"]
    a = [r["n"] for r in B] == e["n"] and all(r["closing_error"] < tol and abs(r["length_of_the_midpoint_path"] - r["n_sin_2_pi_over_n"]) < tol
                                              and abs(r["length_of_the_midpoint_path"] - r["twice_stop1_area"]) < tol and r["bounces"] == r["n"] for r in B)
    b = all(r["directions_of_a_generic_path"] == r["expected_directions"] == (2 * r["n"] if r["n"] % 2 else r["n"]) for r in B)
    el = {r["quantity"]: r for r in EL}
    fac = [el[f"focal path: factor at bounce {i}"]["value"] for i in range(1, 5)]
    c = el["x v_x/a^2 + y v_y/b^2: largest minus smallest over 1,000 bounces"]["value"] < e["joachimsthal_tolerance"] and all(abs(v - e["focal_factor"]) < e["focal_tolerance"] for v in fac) \
        and el["focal path: largest distance by which it misses the next focus (4 bounces)"]["value"] < 1e-8
    sep = {(r["table"], r["bounce"]): r["separation"] for r in SE}
    d = sep[("circle", e["bounces"])] < e["circle_below"] and sep[("stadium", e["bounces"])] > e["stadium_above"]
    judge("Y4", a and b and c and d, f"(a) midpoint paths close to {max(r['closing_error'] for r in B):.0e}, length = twice stop 1's area to "
          f"{max(abs(r['length_of_the_midpoint_path'] - r['twice_stop1_area']) for r in B):.0e}: {a}; (b) directions {[r['directions_of_a_generic_path'] for r in B]}: {b}; (c) invariant to "
          f"{el['x v_x/a^2 + y v_y/b^2: largest minus smallest over 1,000 bounces']['value']:.0e}, focal factors off by {[f'{abs(v - e['focal_factor']):.0e}' for v in fac]}: {c}; (d) after 60 bounces: circle "
          f"{sep[('circle', 60)]:.1e}, stadium {sep[('stadium', 60)]:.2f}: {d}", len(B) + len(EL) + len(SE))

    # Y5
    e = exp["Y5"]
    LR, LY = load("lorenz_rest_points"), load("lorenz_lyapunov")
    q = {r["quantity"]: r["value"] for r in LR}
    tol = e["eigenvalue_tolerance"]
    a = abs(q["rest point x = y"] - e["rest_point"][0]) < 1e-12 and q["rest point z"] == e["rest_point"][2] and q["largest component of the field at the rest point"] < 1e-12
    a &= abs(q["real eigenvalue at the rest point"] - e["eigenvalues_at_rest_point"][0]) < tol and abs(q["real part of the complex pair"] - e["eigenvalues_at_rest_point"][1][0]) < tol \
        and abs(q["imaginary part of the complex pair"] - e["eigenvalues_at_rest_point"][1][1]) < tol
    a &= all(abs(v - w) < tol for v, w in zip(sorted([q["origin: first eigenvalue"], q["origin: second eigenvalue"], q["origin: third eigenvalue"]]), sorted(e["eigenvalues_at_origin"])))
    b = abs(q["Hopf point r"] - e["hopf_r"]) < 1e-12 and abs(q["Hopf point: real part of the pair"]) < e["hopf_tolerance"] and abs(q["Hopf point: imaginary part of the pair"] - e["hopf_frequency"]) < e["hopf_tolerance"]
    lam = [r["value"] for r in LY]
    lz = log["lorenz"]
    c = all(abs(v - w) < t for v, w, t in zip(lam, e["lyapunov"], e["lyapunov_tolerance"])) and abs(lz["sum_of_exponents"] - e["sum"]) < e["sum_tolerance"] \
        and abs(lz["kaplan_yorke_dimension"] - e["kaplan_yorke"]) < e["kaplan_yorke_tolerance"] and lz["orbits"] == 200 and lz["length"] == 20.0
    judge("Y5", a and b and c, f"(a) eigenvalues {q['real eigenvalue at the rest point']:.4f}, {q['real part of the complex pair']:.4f} +- {q['imaginary part of the complex pair']:.4f} i; origin "
          f"{q['origin: first eigenvalue']:.4f}, {q['origin: third eigenvalue']:.4f}: {a}; (b) at r = 470/19 the pair is {q['Hopf point: real part of the pair']:.0e} +- {q['Hopf point: imaginary part of the pair']:.5f} i: {b}; "
          f"(c) exponents {[round(v, 4) for v in lam]} (standard errors {[round(r['standard_error_over_the_orbits'], 4) for r in LY]}), sum {lz['sum_of_exponents']:.6f}, dimension {lz['kaplan_yorke_dimension']:.4f}: {c}",
          len(LR) + len(LY))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
