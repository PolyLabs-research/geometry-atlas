"""Stop 25 judge: checks data/integraleq against docs/stop-25-predictions.md and data/expected/stop-25.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/integraleq")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-25.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # J1
    e = exp["J1"]
    co, inv, dets, fd, res, alt, neu = (load(n) for n in ("fredholm_coefficients", "trapezoid_inverse", "trapezoid_determinants", "fredholm_determinants", "resolvent", "alternative", "neumann"))
    a = [c["expected"] for c in co] == e["determinant_coefficients"] and all(abs(c["difference"]) < 1e-12 for c in co)
    b = [r["intervals"] for r in inv] == e["trapezoid_sizes_for_inverse"] and all(r["largest_entry_of_product_minus_identity"] < 1e-12 and r["largest_eigenvalue_difference"] < 1e-12 for r in inv)
    b &= len(dets) == 12 and all(abs(r["difference"]) < 1e-10 for r in dets)
    slopes = [log["trapezoid_slopes"][str(c)] for c in e["c_values"]]
    b &= all(abs(s - e["slope"]) < e["slope_tolerance"] for s in slopes)
    named = {(r["kernel"], r["c_note"]): r for r in fd}
    c = all(abs(named[("min(x, y)(1 - max(x, y))", k)]["determinant"] - v) < e["determinant_tolerance"] for k, v in e["green_determinant"].items())
    c &= all(abs(named[("min(x, y)", k)]["determinant"] - v) < e["determinant_tolerance"] for k, v in e["min_determinant"].items())
    zeros = [r for r in fd if r["expected"] == 0.0]
    c &= len(zeros) == 4 and all(abs(r["determinant"]) < 1e-6 for r in zeros) and len(fd) == 12
    d = len(res) == 12 and sorted({r["x"] for r in res}) == e["resolvent_points"] and all(abs(r["difference"]) < e["resolvent_tolerance"] for r in res)
    one, ex = (next(r for r in alt if r["right_side"] == s) for s in ("1", "x"))
    f_alt = one["smallest_singular_value"] < 1e-10 and one["next_singular_value"] > 1e-3 and one["least_squares_residual"] < 1e-10 \
        and abs(ex["least_squares_residual"] - e["residual_for_right_side_x"]) < e["residual_tolerance"] and abs(one["c"] / math.pi ** 2 - 4) < 1e-12
    n5 = {r["term"]: r for r in neu if r["c"] == 5}
    n12 = {r["term"]: r for r in neu if r["c"] == 12}
    g = abs(n5[30]["ratio_to_previous"] - e["neumann_ratio_c_5"]) < e["neumann_ratio_tolerance"] and abs(n5[60]["partial_sum_at_one_half"] - n5[60]["solution_at_one_half"]) < 1e-10
    g &= n12[60]["norm"] > e["neumann_growth_c_12"] * max(n12[1]["norm"], 1.0)
    judge("J1", a and b and c and d and f_alt and g,
          f"(a) coefficients from stop 24's traces: {a}; (b) trapezoid matrix = inverse of second differences, determinant = sine formula to {max(abs(r['difference']) for r in dets):.0e}, "
          f"slopes {[round(s, 4) for s in slopes]}: {b}; (c) determinants to {max(abs(r['determinant'] - r['expected']) for r in fd):.0e}, zeros {max(abs(r['determinant']) for r in zeros):.0e}: {c}; "
          f"(d) resolvent to {max(abs(r['difference']) for r in res):.0e}: {d}; (e) singular value {one['smallest_singular_value']:.0e}, residuals {one['least_squares_residual']:.0e} and "
          f"{ex['least_squares_residual']:.10f}: {f_alt}; (f) ratio {n5[30]['ratio_to_previous']:.10f}, growth {n12[60]['norm'] / n12[1]['norm']:.3g}: {g}",
          len(co) + len(inv) + len(dets) + len(fd) + len(res) + len(alt) + len(neu))

    # J2
    e = exp["J2"]
    sm, kn, lv = load("nystrom_smooth"), load("nystrom_kinked"), load("love")
    by_n = {r["points"]: r for r in sm}
    a = by_n[8]["largest_error"] < e["smooth_error_at_8_points_below"] and all(by_n[n]["factor_from_previous"] > e["smooth_factor_per_point_3_to_7_above"] for n in (4, 5, 6, 7))
    trap = {r["points"]: r["largest_error"] for r in kn if r["rule"] == "trapezoid"}
    slope = math.log(trap[1025] / trap[17]) / math.log(64)
    g64 = next(r["largest_error"] for r in kn if r["rule"] == "Gauss-Legendre" and r["points"] == 64)
    b = abs(slope - e["kinked_trapezoid_slope"]) < e["slope_tolerance"] and e["kinked_gauss_64_error_between"][0] < g64 < e["kinked_gauss_64_error_between"][1]
    L = {r["sign"]: r for r in lv if r["points"] == 64}
    tol = e["love_tolerance"]
    c = all(abs(L[s]["u_at_0"] - e[f"love_{s}"]["u0"]) < tol and abs(L[s]["u_at_1"] - e[f"love_{s}"]["u1"]) < tol and abs(L[s]["u_at_1"] - L[s]["u_at_minus_1"]) < 1e-12 for s in ("plus", "minus"))
    judge("J2", a and b and c,
          f"(a) smooth kernel: error {by_n[8]['largest_error']:.0e} at 8 points, factors {[round(by_n[n]['factor_from_previous']) for n in (4, 5, 6, 7)]}: {a}; (b) kinked kernel: trapezoid slope "
          f"{slope:.4f}, 64 Gauss points {g64:.1e}: {b}; (c) Love: {L['plus']['u_at_0']:.7f}, {L['plus']['u_at_1']:.7f}; {L['minus']['u_at_0']:.7f}, {L['minus']['u_at_1']:.7f}: {c}",
          len(sm) + len(kn) + len(lv))

    # J3
    e = exp["J3"]
    pw, sq, dt, pr, iv = load("abel_powers"), load("abel_squared"), load("descent_times"), load("abel_projections"), load("abel_inversions")
    a = sorted({r["power"] for r in pw}) == e["powers"] and len(pw) == 12 and all(abs(r["difference"]) < 1e-10 for r in pw) and len(sq) == 3 and all(abs(r["difference"]) < 1e-9 for r in sq)
    cyc = [r for r in dt if r["curve"] == "cycloid"]
    cir = [r for r in dt if r["curve"].startswith("circle")]
    cho = [r for r in dt if r["curve"].startswith("chord")]
    tol = e["time_tolerance"]
    b = len(cyc) == 5 and all(abs(r["time"] - e["cycloid_time"]) < tol and abs(r["time"] - r["by_the_equation_of_motion"]) < 1e-6 for r in cyc)
    b &= len(cir) == 3 and all(abs(r["time"] - w) < tol and abs(r["difference"]) < tol for r, w in zip(cir, e["circle_times"]))
    b &= len(cho) == 3 and all(abs(r["time"] - e["chord_time"]) < tol for r in cho)
    c = len(pr) == 24 and all(abs(r["difference"]) < e["transform_tolerance"] and abs(r["constant"] - r["stop6_area_ratio"]) < 1e-12
                              and abs(r["constant"] - e["constants_beta_half_d_over_2"][r["sphere_dim"] - 1]) < 1e-9 for r in pr)
    d = len(iv) == 20 and sorted({r["sphere_dim"] for r in iv}) == e["inversion_dims"] and all(abs(r["difference"]) < e["inversion_tolerance"] for r in iv)
    judge("J3", a and b and c and d,
          f"(a) powers to {max(abs(r['difference']) for r in pw):.0e}, A(A cos) = pi sin to {max(abs(r['difference']) for r in sq):.0e}: {a}; (b) cycloid times pi to "
          f"{max(abs(r['difference']) for r in cyc):.0e} (equation of motion to {max(abs(r['time'] - r['by_the_equation_of_motion']) for r in cyc):.0e}), circle "
          f"{[round(r['time'], 10) for r in cir]}, chords {[round(r['time'], 10) for r in cho]}: {b}; (c) projections to {max(abs(r['difference']) for r in pr):.0e}, constants = stop 6's "
          f"area ratios: {c}; (d) inversions to {max(abs(r['difference']) for r in iv):.0e}: {d}", len(pw) + len(sq) + len(dt) + len(pr) + len(iv))

    # J4
    e = exp["J4"]
    es, ed, ss = load("ellipse_spectrum"), load("ellipse_dirichlet"), load("sphere_single_layer")
    a = len(es) == 27 and all(abs(r["difference_in_size"]) < e["eigenvalue_tolerance"] for r in es)
    a &= all(abs(r["sum_with_partner"]) < e["eigenvalue_tolerance"] for r in es if r["sum_with_partner"] is not None)
    a &= all(r["largest_of_the_rest"] < e["eigenvalue_tolerance"] for r in es if r["a"] == r["b"]) and all(abs(abs(r["eigenvalue"]) - 0.5) < 1e-12 for r in es if r["rank_by_size"] == 1)
    err = {(r["points_on_the_ellipse"], r["x"], r["y"]): r["error"] for r in ed}
    pts = [tuple(float(v) for v in p) for p in e["dirichlet_points"]]
    b = len(ed) == 16 and all(err[(128, *p)] < e["dirichlet_error_at_128_below"] for p in pts)
    fac = [min(err[(16, *p)] / err[(32, *p)] for p in pts), min(err[(32, *p)] / err[(64, *p)] for p in pts)]
    b &= min(fac) >= e["dirichlet_factor_per_doubling_above"]
    sph = [r for r in ss if r["sphere_dim"] > 1]
    cir1 = [r for r in ss if r["sphere_dim"] == 1]
    c = len(sph) == 65 and all(abs(r["difference"]) < e["sphere_tolerance"] and abs(r["expected"] - 1 / (2 * r["degree"] + r["sphere_dim"] - 1)) < 1e-15 for r in sph)
    c &= len(cir1) == 13 and all(abs(r["difference"]) < e["circle_tolerance"] for r in cir1)
    judge("J4", a and b and c,
          f"(a) ellipse eigenvalues 1/2 and +-(1/2) q^k to {max(abs(r['difference_in_size']) for r in es):.0e}: {a}; (b) Dirichlet error at 128 points "
          f"{max(err[(128, *p)] for p in pts):.0e}, least factors {fac[0]:.0f} and {fac[1]:.0f}: {b}; (c) spheres 1/(2l + d - 1) to {max(abs(r['difference']) for r in sph):.0e}, circle to "
          f"{max(abs(r['difference']) for r in cir1):.0e}: {c}", len(es) + len(ed) + len(ss))

    # J5
    e = exp["J5"]
    pc, sg = load("polygon_capacity"), load("segment_capacity")
    tol = e["relative_tolerance"]
    a = len(pc) == 10 and all(abs(r["capacity"] / e["capacity"][str(r["n"])] - 1) < tol and abs(r["relative_error"]) < tol for r in pc)
    b = all(abs(r["relative_error_of_radius"]) < tol for r in pc)
    c = all(r["conformal_radius"] < r["radius_of_equal_area_stop1"] < r["capacity"] for r in pc)
    fine = next(r for r in sg if r["panels_per_half"] == 600)
    d = abs(fine["capacity"] - e["segment_capacity"]) < tol and fine["length"] == e["segment_length"]
    ex_ok = all(abs(r["corner_exponent"] - e["corner_exponents"][str(r["n"])]) < e["exponent_tolerance"] and r["panels_in_the_fit"] >= 10 for r in pc if str(r["n"]) in e["corner_exponents"])
    judge("J5", a and b and c and d and ex_ok,
          f"(a) capacity = Gamma formula, largest relative error {max(abs(r['relative_error']) for r in pc):.0e}: {a}; (b) conformal radius = stop 19's, {max(abs(r['relative_error_of_radius']) for r in pc):.0e}: {b}; "
          f"(c) radius < equal-area radius < capacity: {c}; (d) segment {fine['capacity']:.9f}: {d}; (e) corner exponents "
          f"{[(r['n'], round(r['corner_exponent'], 4)) for r in pc if str(r['n']) in e['corner_exponents']]}: {ex_ok}", len(pc) + len(sg))

    # J6
    e = exp["J6"]
    sc, lv2 = load("solid_capacities"), load("solid_capacity_levels")
    S = {r["solid"]: r for r in sc}
    a = abs(S["cube"]["capacity"] - e["cube"]) <= e["cube_tolerance"]
    b = len(sc) == 5 and all(r["volume_radius"] < r["capacity"] < r["mean_curvature_radius"] and r["inradius"] < r["capacity"] < r["circumradius"]
                             and abs(r["circumradius"] - r["stop1_circumradius"]) < 1e-9 for r in sc)
    rv = [S[n]["capacity_over_volume_radius"] for n in e["order"]]
    rs = [S[n]["capacity_over_surface_radius"] for n in e["order"]]
    c1 = all(x > y for x, y in zip(rv, rv[1:]))
    c2 = all(x < 1 for x in rs)
    c3 = all(x < y for x, y in zip(rs, rs[1:]))
    d = all(r["face_centre_density_over_mean"] < 1 for r in sc) and len(lv2) >= 15
    judge("J6", a and b and c1 and c2 and c3 and d,
          f"(a) cube {S['cube']['capacity']:.6f}: {a}; (b) bounds by volume, mean curvature, inradius and circumradius: {b}; (c) C over volume radius {[round(x, 4) for x in rv]} decreasing: {c1}; "
          f"C over surface radius {[round(x, 4) for x in rs]} below 1: {c2}, increasing: {c3}; (d) face-centre density over mean "
          f"{[round(S[n]['face_centre_density_over_mean'], 3) for n in e['order']]}: {d}", len(sc) + len(lv2))

    # J7
    e = exp["J7"]
    hl, hx, tw, hf, hm = load("half_line"), load("half_line_exponential"), load("toeplitz_wall"), load("h_function"), load("h_moments")
    tol = e["relative_tolerance"]
    a = len(hl) == 6 and sorted({r["w"] for r in hl}) == e["w_values"] and all(abs(r["value_at_the_wall"] / r["one_over_sqrt_1_minus_w"] - 1) < tol
                                                                             and abs(r["value_at_60"] / r["one_over_1_minus_w"] - 1) < tol for r in hl)
    a &= all(abs(r["one_over_sqrt_1_minus_w"] - w) < 1e-9 for r, w in zip([r for r in hl if r["kernel"] == "gaussian"], e["wall"]))
    a &= len(hx) == 8 and all(abs(r["relative_difference"]) < tol for r in hx)
    tt = e["toeplitz_tolerance"]
    b = len(tw) == 4 and all(abs(r["first_entry"] - r["one_over_sqrt_G_times_1_minus_w"]) < tt and abs(r["middle_entry"] - r["one_over_1_minus_w"]) < tt
                             and abs(r["G_from_determinants"] - r["G_from_the_mean_logarithm"]) < tt and r["size"] == e["toeplitz_size"] for r in tw)
    b &= all(abs(r["first_entry"] - w) < tt and abs(r["closed_form"] - w) < tt for r, w in zip([r for r in tw if r["steps"] == "+-1"], e["toeplitz_first_entry_steps_1"]))
    c = len(hf) == 9 and all(abs(r["difference"]) < (1e-6 if r["w"] == 1 else 1e-7) for r in hf)
    M = {r["w"]: r for r in hm}
    c &= all(abs(M[float(k)]["integral"] - v) < (1e-6 if float(k) == 1 else 1e-8) for k, v in e["h_integral"].items())
    c &= all(abs(r["one_over_h_at_a_million"] - r["sqrt_1_minus_w"]) < 1e-5 and r["residual_of_the_original_equation"] < 1e-10 for r in hm)
    c &= abs(M[1.0]["first_moment"] - e["h_first_moment_w_1"]) < 1e-6 and abs(M[1.0]["h_at_1"] - e["h_at_1_w_1"]) < e["h_at_1_tolerance"] \
        and abs(M[1.0]["second_over_first"] - e["hopf_constant"]) < e["hopf_tolerance"]
    judge("J7", a and b and c,
          f"(a) wall values over 1/sqrt(1 - w) minus 1: {[f'{r['value_at_the_wall'] / r['one_over_sqrt_1_minus_w'] - 1:.0e}' for r in hl]}, exponential solution to "
          f"{max(abs(r['relative_difference']) for r in hx):.0e}: {a}; (b) Toeplitz first entries {[round(r['first_entry'], 10) for r in tw]} = 1/sqrt(G (1 - w)): {b}; (c) H from the equation = from "
          f"the factorisation to {max(abs(r['difference']) for r in hf):.0e}; w = 1: first moment {M[1.0]['first_moment']:.10f}, H(1) = {M[1.0]['h_at_1']:.6f}, Hopf's constant "
          f"{M[1.0]['second_over_first']:.10f}: {c}", len(hl) + len(hx) + len(tw) + len(hf) + len(hm))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
