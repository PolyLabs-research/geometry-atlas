"""Stop 28 judge: checks data/mechanics against docs/stop-28-predictions.md and data/expected/stop-28.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/mechanics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-28.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # M1
    e = exp["M1"]
    K, B, S, A = load("kepler_orbits"), load("kepler_brackets"), load("kepler_shells"), load("apsidal_angles")
    tol = e["conservation_tolerance"]
    a = [k["eccentricity"] for k in K] == [float(x) for x in e["eccentricities"]] and all(
        max(k["largest_change_of_energy"], k["largest_change_of_angular_momentum"], k["largest_change_of_A"]) < tol and abs(k["length_of_A"] - k["eccentricity"]) < tol
        and k["closing_error"] < e["closing_tolerance"] and abs(k["energy"] + 0.5) < tol for k in K)
    bt = e["bracket_tolerance"]
    b = len(B) == 5 and all(max(r["error_L_L"], r["error_L_A"], r["error_A_A"], r["L_dot_A"], r["A_squared_minus_1_minus_2_H_L_squared"], r["largest_bracket_with_H"]) < bt for r in B)
    b &= [s["n"] for s in S] == e["shells"] and all(abs(s["L_squared_plus_A_squared_over_minus_2H"] - s["n_squared"]) < bt and s["n_squared"] - s["stop22_quantum_value_n_squared_minus_1"] == 1
                                                      and s["stop22_shell_dimension"] == s["n_squared"] for s in S)
    at = e["average_tolerance"]
    v = log["stop22_virial"]
    c = all(abs(k["mean_r"] - k["one_plus_e_squared_over_2"]) < at and abs(k["mean_one_over_r"] - 1) < at and abs(k["mean_potential_over_energy"] - 2) < at for k in K)
    c &= v["hydrogen_rows"] == e["stop22_hydrogen_rows"] and v["oscillator_rows"] == e["stop22_oscillator_rows"] and v["largest_error_of_mean_potential_over_2_energy"] < at \
        and v["largest_error_of_2_mean_potential_over_energy"] < at
    near = [r for r in A if r["speed_over_circular"] == 1.001]
    far = {r["power"]: r for r in A if r["speed_over_circular"] == 0.7}
    d = [r["power"] for r in near] == e["powers"] and all(abs(r["angle"] - w) < e["apsidal_tolerance"] and abs(r["pi_over_sqrt_3_plus_n"] - w) < 1e-12 for r, w in zip(near, e["apsidal_angles"]))
    d &= abs(far[-2.0]["angle"] - math.pi) < e["closed_tolerance"] and abs(far[1.0]["angle"] - math.pi / 2) < e["closed_tolerance"] \
        and abs(far[-1.0]["angle"] - math.pi / math.sqrt(2)) > e["open_differs_by_more_than"]
    judge("M1", a and b and c and d, f"(a) conserved to {max(max(k['largest_change_of_energy'], k['largest_change_of_angular_momentum'], k['largest_change_of_A']) for k in K):.0e}, orbits close to "
          f"{max(k['closing_error'] for k in K):.0e}: {a}; (b) brackets to {max(max(r['error_L_L'], r['error_L_A'], r['error_A_A']) for r in B):.0e}, shells {[round(s['L_squared_plus_A_squared_over_minus_2H'], 9) for s in S]}: {b}; "
          f"(c) averages to {max(abs(k['mean_potential_over_energy'] - 2) for k in K):.0e}, stop 22's rows to {max(v['largest_error_of_mean_potential_over_2_energy'], v['largest_error_of_2_mean_potential_over_energy']):.0e}: {c}; "
          f"(d) angles off by {[f'{abs(r['angle'] - r['pi_over_sqrt_3_plus_n']):.0e}' for r in near]}; at 0.7 of circular speed {[round(far[n]['angle'], 6) for n in (-2.0, 1.0, -1.0)]}: {d}",
          len(K) + len(B) + len(S) + len(A))

    # M2
    e = exp["M2"]
    I, E = load("inertia"), load("euler_body")
    tol = e["inertia_tolerance"]
    a = len(I) == 5 and all(abs(r["moment_full"] - e["full"][r["solid"]]) < tol and abs(r["moment_hollow"] - e["hollow"][r["solid"]]) < tol
                            and r["largest_departure_from_a_multiple_of_the_identity"] < tol and abs(r["hollow_over_full"] - 5 / 3) < tol for r in I)
    eb = {r["spun_about_axis"]: r for r in E}
    b = abs(eb[1]["value"] - e["wobble_first_axis"]) < e["wobble_tolerance"] and abs(eb[3]["value"] - e["wobble_third_axis"]) < e["wobble_tolerance"] \
        and abs(eb[2]["value"] - e["growth_middle_axis"]) < e["growth_tolerance"] and all(max(r["change_of_energy"], r["change_of_squared_angular_momentum"]) < e["conservation_tolerance"] for r in E)
    judge("M2", a and b, f"(a) moments {[round(r['moment_full'], 7) for r in I]} full, {[round(r['moment_hollow'], 7) for r in I]} hollow, the same about every axis to "
          f"{max(r['largest_departure_from_a_multiple_of_the_identity'] for r in I):.0e}: {a}; (b) wobbles {eb[1]['value']:.7f} and {eb[3]['value']:.7f}, growth {eb[2]['value']:.6f}: {b}", len(I) + len(E))

    # M3
    e = exp["M3"]
    F, M = load("frameworks"), load("simplex_modes")
    tol = e["tolerance"]
    a = len(F) == e["polytopes"] and all(abs(f["sum_of_squared_frequencies"] - f["twice_the_edges"]) < tol and abs(f["trace_of_stop20_spectrum"] - f["twice_the_edges"]) < tol
                                         and f["edges"] == f["stop20_edges"] for f in F)
    b = {f["name"]: f["motions_without_energy"] for f in F} == e["zero_modes"]
    by = {}
    for m in M:
        by.setdefault(m["dim"], []).append((m["squared_frequency"], m["multiplicity"]))
    c = sorted(by) == [3, 4, 5, 6, 7, 8]
    for d_, modes in by.items():
        want = sorted([(1.0, (d_ + 1) * (d_ - 2) // 2), ((d_ + 1) / 2, d_), (float(d_ + 1), 1)])
        c &= len(modes) == 3 and all(abs(v - w) < tol and m == k for (v, m), (w, k) in zip(sorted(modes), want))
    judge("M3", a and b and c, f"(a) sum of squared frequencies = twice the edges = stop 20's trace for {len(F)} polytopes: {a}; (b) motions without energy "
          f"{[f['motions_without_energy'] for f in F]}: {b}; (c) simplex modes for d = {sorted(by)}: {c}", len(F) + len(M))

    # M4
    e = exp["M4"]
    P, T, G, Q = load("lagrange_points"), load("triangular_points"), load("figure_eight"), load("polygon_equilibria")
    p = {r["point"]: r for r in P}
    a = all(abs(p[f"L{i + 1}"]["x"] - w) < e["point_tolerance"] and abs(p[f"L{i + 1}"]["jacobi_constant"] - c_) < e["jacobi_tolerance"] for i, (w, c_) in enumerate(zip(e["points_on_the_axis"], e["jacobi"])))
    a &= all(abs(p[k]["jacobi_constant"] - e["jacobi_triangular"]) < 1e-10 for k in ("L4", "L5")) and all(r["largest_force"] < 1e-10 for r in P)
    t = {r["mass_ratio"]: r for r in T}
    b = all(abs(x - w) < e["frequency_tolerance"] for x, w in zip(sorted(t[e["mass_ratio"]]["frequencies"]), sorted(e["frequencies"]))) and t[e["mass_ratio"]]["largest_real_part"] < 1e-9
    b &= t[e["tested_below"]]["largest_real_part"] < 1e-9 and t[e["tested_above"]]["largest_real_part"] > 1e-3 and abs(e["routh"] - 0.0385209) < 1e-7
    g = {r["quantity"]: r["value"] for r in G}
    c = g["largest distance from the start after the period"] < e["eight_return_tolerance"] and g["largest change of velocity after the period"] < e["eight_return_tolerance"] \
        and g["after a third of the period: largest distance to another body's starting place"] < e["eight_return_tolerance"] and sorted(log["figure_eight_exchange"]) == [0, 1, 2] \
        and all(log["figure_eight_exchange"][i] != i for i in range(3)) and abs(g["energy"] - e["eight_energy"]) < 1e-6 and g["largest change of energy"] < 1e-9 and g["largest angular momentum"] < 1e-9
    d = [q["N"] for q in Q] == e["polygons"] and all(q["largest_imbalance"] < e["balance_tolerance"] for q in Q) and Q[0]["return_error"] < e["triangle_return_tolerance"]
    judge("M4", a and b and c and d, f"(a) points {[round(p[k]['x'], 6) for k in ('L1', 'L2', 'L3')]}, Jacobi constants {[round(p[k]['jacobi_constant'], 6) for k in ('L1', 'L2', 'L3', 'L4')]}: {a}; "
          f"(b) frequencies {[round(x, 5) for x in t[e['mass_ratio']]['frequencies']]}; real parts {t[0.0384]['largest_real_part']:.0e} at 0.0384, {t[0.0386]['largest_real_part']:.4f} at 0.0386: {b}; "
          f"(c) figure-eight returns to {g['largest distance from the start after the period']:.0e}, exchange {log['figure_eight_exchange']}, energy {g['energy']:.6f}: {c}; (d) polygons balanced to "
          f"{max(q['largest_imbalance'] for q in Q):.0e}, triangle returns to {Q[0]['return_error']:.0e}: {d}", len(P) + len(T) + len(G) + len(Q))

    # M5
    e = exp["M5"]
    N, O, C = load("integrators"), load("adiabatic"), load("foucault")
    lf, rk = (next(r for r in N if r["method"] == k) for k in ("leapfrog", "Runge-Kutta 4"))
    ratio = lf["energy_error_first_10_periods"] / lf["energy_error_first_10_periods_with_half_the_step"]
    growth = abs(rk["energy_error_after_1000_periods"] / rk["energy_error_after_10_periods"])
    a = lf["energy_error_last_10_periods"] <= e["leapfrog_last_over_first_at_most"] * lf["energy_error_first_10_periods"] and lf["largest_error_of_angular_momentum"] < e["angular_momentum_tolerance"] \
        and abs(ratio - e["halving_factor"]) < e["halving_tolerance"] and growth > e["runge_kutta_growth_above"]
    o = {r["T"]: r for r in O}
    b = abs(o[e["slow_T"]]["energy_ratio"] - e["energy_ratio"]) < e["energy_ratio_tolerance"] and abs(o[e["slow_T"]]["relative_change"]) < e["action_change_below"] \
        and abs(o[e["fast_T"]]["relative_change"]) > e["fast_action_change_above"]
    c = [r["latitude_degrees"] for r in C] == [float(x) for x in e["latitudes"]] and all(abs(r["turn_of_the_plane_in_a_day"] - w) < e["turn_tolerance"] for r, w in zip(C, e["turns"]))
    judge("M5", a and b and c, f"(a) leapfrog energy error {lf['energy_error_first_10_periods']:.6f} at the start, {lf['energy_error_last_10_periods']:.6f} at the end, angular momentum to "
          f"{lf['largest_error_of_angular_momentum']:.0e}, halving factor {ratio:.3f}; Runge-Kutta grows {growth:.1f}-fold: {a}; (b) slow change: energy ratio {o[20.0]['energy_ratio']:.9f}, "
          f"energy/frequency changes by {o[20.0]['relative_change']:.0e}; fast: {o[0.01]['relative_change']:.3f}: {b}; (c) turns {[round(r['turn_of_the_plane_in_a_day'], 7) for r in C]}: {c}",
          len(N) + len(O) + len(C))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
