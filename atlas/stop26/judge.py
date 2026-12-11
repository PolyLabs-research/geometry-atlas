"""Stop 26 judge: checks data/ode against docs/stop-26-predictions.md (with its two amendments) and data/expected/stop-26.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/ode")
verdicts = []


def judge(pid, ok, detail, n_rows, amendment=False):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail, "amendment": amendment})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-26.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # D1
    e = exp["D1"]
    S, G, I, A = load("string_levels"), load("gegenbauer_levels"), load("interlacing"), load("airy_levels")
    free = {r["n"]: r for r in S if r["potential"] == "0"}
    pot = {r["n"]: r for r in S if r["potential"] == "exp(x)"}
    a = all(abs(free[n]["difference"]) < e["string_tolerance"] for n in range(1, 11))
    a &= abs(pot[10]["difference"] - e["mean_of_potential"]) < e["within_at_10"] and abs(pot[20]["difference"] - e["mean_of_potential"]) < e["within_at_20"]
    a &= all(pot[n]["zeros_inside"] == n - 1 and free[n]["zeros_inside"] == n - 1 for n in range(1, e["zeros_n_minus_1_up_to"] + 1))
    b = len(G) == 78 and all(abs(r["difference"]) < e["eigenvalue_tolerance"] and r["stop6_eigenvalue"] == r["degree"] * (r["degree"] + r["sphere_dim"] - 1) for r in G)
    b &= len(I) == e["interlacing_pairs"] and all(r["interlace"] for r in I)
    c = len(A) == 3 and all(abs(r["level"] - w) < e["airy_tolerance"] and abs(r["airy_zero_from_scipy"] - w) < e["airy_tolerance"] for r, w in zip(A, e["airy"]))
    c &= all(abs(r["rule"] - w) < 1e-5 for r, w in zip(A, e["wkb"])) and A[0]["rule_relative_error"] < 0.01 and A[0]["rule_relative_error"] > A[1]["rule_relative_error"] > A[2]["rule_relative_error"]
    judge("D1", a and b and c,
          f"(a) string to {max(abs(free[n]['difference']) for n in range(1, 11)):.0e}; with e^x the shift is {pot[10]['difference']:.5f} at n = 10 and {pot[20]['difference']:.5f} at 20; zeros n - 1: {a}; "
          f"(b) Gegenbauer eigenvalues = stop 6's to {max(abs(r['difference']) for r in G):.0e}, interlacing {sum(r['interlace'] for r in I)} of {len(I)}: {b}; (c) Airy levels "
          f"{[round(r['level'], 8) for r in A]}, rule errors {[f'{r['rule_relative_error']:.2%}' for r in A]}: {c}", len(S) + len(G) + len(I) + len(A))

    # D2 (as committed) and D2b (amendment 2)
    e = exp["D2"]
    M, E = load("monodromy"), load("elliptic_monodromy")
    by = {r["exponent_differences"]: r for r in M}
    tol = e["eigenvalue_tolerance"]
    a = len(M) == 7 and all(max(r["eigenvalue_error_at_0"], r["eigenvalue_error_at_1"], r["eigenvalue_error_of_the_product"]) < tol for r in M)
    b_orders = all(by[k]["group_order_up_to_scalars"] == v for k, v in e["triangles"].items()) and by[e["infinite"]]["more_than_2000"]
    three = [by[k] for k in ("1/2,1/3,1/3", "1/2,1/3,1/4", "1/2,1/3,1/5")]
    b_stop13 = [r["stop13_binary_order"] for r in three] == e["stop13_binary_orders"] and all(r["stop13_binary_order"] == 2 * r["group_order_up_to_scalars"] for r in three if r["stop13_binary_order"])
    x = E[0]
    c = abs(x["trace_M0"] - 2) < tol and abs(x["trace_M1"] - 2) < tol and abs(x["trace_M0_M1"] + 2) < tol and x["largest_imaginary_part_of_the_traces"] < tol \
        and x["square_of_M0_minus_1"] < tol and x["square_of_M1_minus_1"] < tol and min(x["M0_minus_1"], x["M1_minus_1"]) > 0.1
    judge("D2", a and b_orders and b_stop13 and c,
          f"(a) eigenvalues to {max(max(r['eigenvalue_error_at_0'], r['eigenvalue_error_at_1'], r['eigenvalue_error_of_the_product']) for r in M):.0e}: {a}; (b) orders "
          f"{[r['group_order_up_to_scalars'] for r in M]} (None = more than 2,000): {b_orders}; half of stop 13's binary orders 24, 48, 120: {b_stop13} (stop 13 has "
          f"{[r['stop13_binary_order'] for r in three]}); (c) traces {x['trace_M0']:.9f}, {x['trace_M1']:.9f}, {x['trace_M0_M1']:.9f}, squares {x['square_of_M0_minus_1']:.0e}: {c}", len(M) + len(E))
    am = e["amendment_2"]
    ok = all(r["stop1_reflection_group_order"] == am["stop1_reflection_group_orders"][r["solid"]] == 2 * r["group_order_up_to_scalars"] for r in three)
    ok &= [r["stop13_binary_order"] for r in three if r["stop13_binary_order"]] == am["stop13_binary_orders_present"]
    ok &= all(r["stop13_binary_order"] == 2 * r["group_order_up_to_scalars"] for r in three if r["stop13_binary_order"])
    judge("D2b", ok, f"amendment 2: orders {[r['group_order_up_to_scalars'] for r in three]} are half of stop 1's reflection group orders "
          f"{[r['stop1_reflection_group_order'] for r in three]} and of stop 13's binary orders where present {[r['stop13_binary_order'] for r in three]}", len(three), amendment=True)

    # D3
    e = exp["D3"]
    ME, MS = load("mathieu_edges"), load("mathieu_stability")
    one = [r for r in ME if r["q"] == 1.0]
    small = [r for r in ME if r["q"] == 0.1]
    tol = e["tolerance"]
    a = len(one) == 5 and all(abs(r["a"] - w) < tol and r["trace_there"] == t and abs(r["a"] - r["from_scipy"]) < tol
                              and (r["trace_just_below"] - t) * (r["trace_just_above"] - t) < 0 for r, w, t in zip(one, e["edges"], e["trace_at_edges"]))
    b = len(small) == 3 and all(abs(r["a"] - w) < tol and abs(r["a"] - r["series_in_q"]) < tol for r, w in zip(small, e["small_q_edges"]))
    st = {r["q"]: r for r in MS}
    c = not st[0.0]["stable"] and abs(st[0.0]["trace"] - st[0.0]["two_cosh_pi_sqrt_minus_a"]) < 1e-9 and st[1.0]["stable"] and st[0.0]["a"] == e["a_inverted"]
    judge("D3", a and b and c, f"(a) edges at q = 1: {[round(r['a'], 7) for r in one]}: {a}; (b) at q = 0.1: {[round(r['a'], 10) for r in small]}: {b}; (c) trace at a = -0.3: "
          f"{st[0.0]['trace']:.4f} for q = 0, {st[1.0]['trace']:.4f} for q = 1: {c}", len(ME) + len(MS))

    # D4
    e = exp["D4"]
    P, B, U = load("picard"), load("blow_up"), load("nonuniqueness")
    a = sum(bool(r["is_the_series_cut_off"]) for r in P) == 10 and [r for r in P if r["equation"].startswith("y' = 1 + y^2")][-1]["coefficients"] == e["picard_third_iterate_of_tangent"]
    sq = [r for r in B if r["equation"] == "y' = y^2"]
    b = len(sq) == 3 and all(abs(r["blows_up_at"] - e["blow_up_y_squared"][f"{r['start']:g}"]) < e["exact_tolerance"] for r in sq)
    named = {r["equation"]: r for r in B if r["equation"] != "y' = y^2"}
    b &= abs(named["y' = 1 + y^2"]["blows_up_at"] - e["blow_up_tangent"]) < e["exact_tolerance"]
    b &= abs(named["y' = x^2 + y^2"]["blows_up_at"] - e["blow_up_x2_plus_y2"]) < e["recalled_tolerance"] and abs(named["y' = x + y^2"]["blows_up_at"] - e["blow_up_x_plus_y2"]) < e["recalled_tolerance"]
    b &= all(abs(named[k]["blows_up_at"] - named[k]["by_the_linear_equation"]) < e["routes_agree_to"] for k in ("y' = x^2 + y^2", "y' = x + y^2"))
    u = {r["start"]: r for r in U}
    c = u[0.0]["value_at_2"] == 0.0 and abs(u[e["nonunique_start"]]["value_at_2"] - e["nonunique_value_at_2"]) < e["nonunique_tolerance"]
    judge("D4", a and b and c, f"(a) Picard: {a}; (b) blow-up at {[round(r['blows_up_at'], 10) for r in B]}, the two routes agree to "
          f"{max(abs(named[k]['blows_up_at'] - named[k]['by_the_linear_equation']) for k in ('y%s = x^2 + y^2' % chr(39), 'y%s = x + y^2' % chr(39))):.0e}: {b}; (c) from 0: {u[0.0]['value_at_2']}, from 1e-12: "
          f"{u[1e-12]['value_at_2']:.9f}: {c}", len(P) + len(B) + len(U))

    # D5
    e = exp["D5"]
    V, F = load("van_der_pol"), load("stiffness")
    v = {r["m"]: r for r in V}
    a = all(abs(v[float(m)]["amplitude"] - e["amplitude"]) < e["amplitude_tolerance"] for m in e["m_values"])
    b = abs(v[0.1]["period"] - e["period_small"]) < e["period_small_tolerance"] and all(abs(r["period"] - r["previous_period"]) < 1e-6 * r["period"] for r in V)
    rel = {m: v[float(m)]["period"] / w - 1 for m, w in e["period_large"].items()}
    b &= all(abs(rel[m]) < e["period_large_relative_tolerance"][m] and abs(v[float(m)]["large_m_formula"] - e["period_large"][m]) < 1e-3 for m in rel)
    steps = {r["method"]: r["steps"] for r in F}
    c = steps["RK45"] > e["step_ratio_above"] * steps["Radau"]
    judge("D5", a and b and c, f"(a) amplitudes {[round(r['amplitude'], 4) for r in V]}: {a}; (b) periods {[round(r['period'], 5) for r in V]}, large-m formula off by "
          f"{[f'{rel[m]:.2e}' for m in rel]}: {b}; (c) steps {steps['RK45']} against {steps['Radau']}: {c}", len(V) + len(F))

    # D6 (as committed, and by amendment 1)
    e = exp["D6"]
    L = load("boundary_layer")
    ratios = [r["largest_difference_over_eps"] for r in L]
    spread = (max(ratios) - min(ratios)) / max(ratios)
    original = [r["eps"] for r in L] == e["eps"] and spread < e["ratio_spread_below"]
    am = e["amendment_1"]
    off = [r / w - 1 for r, w in zip(ratios, am["ratios"])]
    amended = all(abs(o) < t for o, t in zip(off, am["relative_tolerances"]))
    rest = log["boundary_value_solver"]["converged"] and log["boundary_value_solver"]["largest_difference_from_the_exact_formula"] < e["collocation_tolerance"] \
        and all(abs(r["outer_solution_error_at_0"] - e["outer_error_at_0"]) < 1e-9 for r in L)
    judge("D6", (original or amended) and rest,
          f"largest difference / e = {[round(r, 4) for r in ratios]}; as committed (spread below 10%): {original} (spread {spread:.1%}); by amendment 1 (values "
          f"{am['ratios']}, to 2%, 0.5%, 0.5%): {amended} (off by {[f'{o:.2%}' for o in off]}); solver {log['boundary_value_solver']['largest_difference_from_the_exact_formula']:.0e}, outer solution: {rest}", len(L))

    # D7
    e = exp["D7"]
    C = load("curves")
    q = {r["quantity"]: r for r in C}
    a = abs(q["radius of the cylinder"]["value"] - e["helix_radius"]) < e["helix_tolerance"] and abs(q["advance along the axis per turn"]["value"] - e["helix_pitch"]) < e["helix_tolerance"] \
        and q["largest change of the Darboux vector"]["value"] < 1e-10 and q["largest distance from the fitted cylinder"]["value"] < e["helix_tolerance"]
    sp = [r for r in C if r["curve"].startswith("Euler") and r["quantity"].endswith(f"s = {e['spiral_s']}")]
    b = len(sp) == 2 and all(abs(r["value"] - e["spiral_limit"]) < e["spiral_tolerance"] for r in sp)
    lg = [r for r in C if r["curve"].startswith("logarithmic")]
    c = len(lg) == 4 and all(r["value"] < e["log_spiral_tolerance"] for r in lg)
    judge("D7", a and b and c, f"(a) helix radius {q['radius of the cylinder']['value']:.10f}, advance {q['advance along the axis per turn']['value']:.10f}: {a}; (b) Euler's spiral at s = 40: "
          f"{[round(r['value'], 7) for r in sp]}: {b}; (c) logarithmic spiral to {max(r['value'] for r in lg):.0e}: {c}", len(C))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    main_v = [v for v in verdicts if not v["amendment"]]
    print(f"{sum(v['held'] for v in main_v)} of {len(main_v)} held as committed; amended clauses: {[(v['prediction'], v['held']) for v in verdicts if v['amendment']]}")


if __name__ == "__main__":
    main()
