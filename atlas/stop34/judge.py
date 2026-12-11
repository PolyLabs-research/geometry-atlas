"""Stop 34 judge: every prediction of docs/stop-34-predictions.md against data/pde/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/pde")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-34.json"))
    log = json.load(open(OUT / "build_log.json"))
    falling = lambda xs: all(a > b for a, b in zip(xs, xs[1:]))
    rising = lambda xs: all(a < b for a, b in zip(xs, xs[1:]))

    # P1
    e = exp["P1"]["first_six"]
    d = load("exact_drums")
    ok = len(d) == 24 and all(abs(r["exact"] - e[r["drum"]][r["note"] - 1]) < 1e-5 and r["relative_error"] < 1e-3 for r in d)
    judge("P1", ok, f"24 notes of four drums: the formulas' values as predicted, finite elements within {max(r['relative_error'] for r in d):.1e} of them", len(d))

    # P2
    e = exp["P2"]
    h = load("heat_traces")
    a = len(h) == 8 and all(abs(r["difference"]) < 1e-8 and abs(r["formula"] - e["heat_trace"][r["drum"]][str(r["t"])]) < 1e-9
                            and abs(r["corner_term"] - e["constants"][r["drum"]]) < 1e-15 for r in h)
    w = load("weyl_counts")
    b = len(w) == 4 and all(abs(r["relative_difference"]) < 0.02 and abs(r["two_terms"] - e["weyl_at_50000"][r["drum"]]) < 1e-6 for r in w)
    judge("P2", a and b, f"heat traces at t = 0.005, 0.01 against area, perimeter and corner terms: largest difference {max(abs(r['difference']) for r in h):.1e}: {a}; "
          f"notes below 50,000 against two terms: largest relative difference {max(abs(r['relative_difference']) for r in w):.4f}: {b}", len(h) + len(w))

    # P3
    e = exp["P3"]
    p = {r["n"]: r for r in load("regular_polygons")}
    la = [p[n]["note_times_area"] for n in range(3, 13)]
    a = all(abs(p[int(n)]["note_times_area"] - v) < 1e-4 * v for n, v in e["lambda_area"].items()) and falling(la) and min(la) > e["disc"] and len(p) == 10 \
        and abs(log["disc"]["note_times_area"] - e["disc"]) < 1e-9
    b = abs(p[6]["side"] - 1) < 1e-9 and abs(p[6]["lowest_note"] - e["hexagon_side_1"]) < 2e-4 * e["hexagon_side_1"]
    c = e["excess_n_cubed_at_12"][0] < p[12]["excess_times_n_cubed"] < e["excess_n_cubed_at_12"][1] and e["excess_n_cubed_at_6"][0] < p[6]["excess_times_n_cubed"] < e["excess_n_cubed_at_6"][1]
    judge("P3", a and b and c, f"(a) lowest note times area {[round(x, 4) for x in la]}, falling, above the disc's {e['disc']:.4f}: {a}; (b) hexagon {p[6]['lowest_note']:.6f}: {b}; "
          f"(c) excess times n^3: {p[6]['excess_times_n_cubed']:.4f} at 6, {p[12]['excess_times_n_cubed']:.4f} at 12: {c}", len(p))

    # P4
    e = exp["P4"]
    pa = [p[n]["P_over_area_squared"] for n in range(3, 13)]
    pl = [p[n]["P_times_note_squared"] for n in range(3, 13)]
    a = abs(p[3]["torsion_P"] - e["triangle"]) < 1e-5 and abs(p[3]["largest_u"] - e["triangle_largest_value"]) < 1e-5 and log["triangle_torsion_function_largest_error"] < 1e-5 \
        and abs(p[3]["side"] - 1) < 1e-9
    b = abs(p[4]["torsion_P"] - e["square"]) < 1e-5 and abs(p[4]["side"] - 1) < 1e-9
    c = rising(pa) and max(pa) < e["disc_P_over_A2"] and falling(pl) and min(pl) > e["disc_P_lambda2"]
    judge("P4", a and b and c, f"(a) triangle P = {p[3]['torsion_P']:.7f}, u against the cubic within {log['triangle_torsion_function_largest_error']:.1e}: {a}; (b) square P = {p[4]['torsion_P']:.7f}: {b}; "
          f"(c) P/A^2 rises to {pa[-1]:.6f} below {e['disc_P_over_A2']:.6f}; P lambda^2 falls to {pl[-1]:.4f} above {e['disc_P_lambda2']:.4f}: {c}", len(p))

    # P5
    e = exp["P5"]
    t = load("tetrahedron_surface")
    groups = log["tetrahedron_groups"]
    z = load("tetrahedron_heat_trace")
    a = all(abs(g[0] - v) < 1e-5 and g[1] == m for g, v, m in zip(groups, e["tetrahedron_eigenvalues"], e["tetrahedron_multiplicities"])) and len(groups) >= 5 \
        and all(r["relative_error"] < 1e-3 for r in t[:10]) and len(t) >= 10 \
        and all(abs(r["difference"]) < 1e-8 and abs(r["formula"] - e["tetrahedron_heat_trace"][str(r["t"])]) < 1e-9 for r in z) and len(z) == 2
    s = {r["solid"]: r for r in load("solid_surfaces")}
    b = len(s) == 5 and all(r["spread_of_the_first_three"] < 1e-3 and r["fourth_note_over_first"] > 1.5 and r["note_times_area"] + r["what_extrapolation_changed"] * r["area"] < e["bound"] for r in s.values())
    order = [s[k]["note_times_area"] for k in e["order"]]
    c = rising(order)
    judge("P5", a and b and c, f"(a) tetrahedron: groups {[(round(g[0], 4), g[1]) for g in groups[:5]]}, finite elements within {max(r['relative_error'] for r in t[:10]):.1e}, heat trace within "
          f"{max(abs(r['difference']) for r in z):.1e}: {a}; (b) first note triple, lambda A below 8 pi = {e['bound']:.4f}: {b}; (c) lambda A in the predicted order {[round(x, 4) for x in order]}: {c}",
          len(t) + len(z) + len(s))

    # P6
    e = exp["P6"]
    v = load("waves")
    a = len(v) == 6 and all(abs(r["finite_differences_at_the_centre"] - e["wave_at_origin"][str(r["dimensions"])][str(r["t"])]) < 2e-3 and abs(r["formula"] - e["wave_at_origin"][str(r["dimensions"])][str(r["t"])]) < 1e-8 for r in v)
    bq = {r["quantity"]: r for r in load("burgers")}
    b = abs(bq["integral of u^2 at t = 0.3"]["godunov"] - 1) < 1e-3 and abs(log["burgers"]["shock_time"] - e["burgers_shock_time"]) < 1e-12 \
        and abs(bq["largest value at t = 5"]["exact"] - e["burgers_largest_at_5"]) < 1e-9 and abs(bq["integral of u^2 at t = 5"]["exact"] - e["burgers_energy_at_5"]) < 1e-9 \
        and abs(bq["largest value at t = 5"]["godunov"] / e["burgers_largest_at_5"] - 1) < 0.01 and abs(bq["integral of u^2 at t = 5"]["godunov"] / e["burgers_energy_at_5"] - 1) < 0.01
    judge("P6", a and b, f"(a) waves at the centre: largest difference {max(abs(r['difference']) for r in v):.1e}: {a}; (b) Burgers: integral of u^2 at 0.3 = "
          f"{bq['integral of u^2 at t = 0.3']['godunov']:.6f}; at t = 5 largest {bq['largest value at t = 5']['godunov']:.6f}, integral {bq['integral of u^2 at t = 5']['godunov']:.6f}: {b}", len(v) + len(bq))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
