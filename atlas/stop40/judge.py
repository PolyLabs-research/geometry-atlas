"""Stop 40 judge: every prediction of docs/stop-40-predictions.md against data/variations/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/variations")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-40.json"))
    log = json.load(open(OUT / "build_log.json"))
    pi = math.pi

    # C1
    b = {r["quantity"]: r["value"] for r in load("brachistochrone")}
    t = b["least time over 200 straight pieces"]
    a = pi <= t < pi * 1.002 and abs(b["straight line"] - exp["C1"]["straight_line_time"]) < 1e-12
    taut = [v for k, v in b.items() if k.startswith("time to the bottom")]
    c = len(taut) == 4 and all(abs(v - pi) < 1e-8 for v in taut)
    judge("C1", a and c, f"(a) least time {t:.7f}, above pi by {t / pi - 1:.1e}; straight line {b['straight line']:.6f}: {a}; (b) times to the bottom {[round(v, 10) for v in taut]}: {c}", len(b))

    # C2
    e = exp["C2"]
    s = {r["half_gap"]: r for r in load("soap_films")}
    a = abs(e["largest_half_gap"] - e["stop39_laplace_limit"]) < 1e-12 and abs(math.tanh(e["t_star"]) * e["t_star"] - 1) < 1e-12
    bb = abs(e["goldschmidt_half_gap"] - e["goldschmidt_recalled"]) < 1e-3
    c = all(abs(s[h]["least_area_found"] / s[h]["outer_catenoid_area"] - 1) < 1e-4 for h in (0.3, 0.5)) and s[0.7]["waist"] < 0.02 and abs(s[0.7]["least_area_found"] / (2 * pi) - 1) < 0.005
    judge("C2", a and bb and c, f"(a) largest half-gap {e['largest_half_gap']:.10f} = stop 39's {e['stop39_laplace_limit']:.10f}: {a}; (b) Goldschmidt's gap {e['goldschmidt_half_gap']:.6f}: {bb}; "
          f"(c) least areas {[round(s[h]['least_area_found'], 7) for h in (0.3, 0.5)]} against {[round(s[h]['outer_catenoid_area'], 7) for h in (0.3, 0.5)]}; at 0.7 waist {s[0.7]['waist']:.3f}, "
          f"area {s[0.7]['least_area_found']:.6f}: {c}", len(s))

    # C3
    z = load("zenodorus")
    ok = len(z) == 8 and all(abs(r["area_for_perimeter_1"] - r["expected"]) < 1e-8 and r["largest_side_departure_from_1_over_n"] < 1e-5 and abs(r["four_pi_area"] - r["stop31_quotient"]) < 1e-8 for r in z)
    judge("C3", ok, f"largest polygons regular for n = 3 to 10; largest area error {max(abs(r['area_for_perimeter_1'] - r['expected']) for r in z):.0e}; equal to stop 31's quotients", len(z))

    # C4
    e = exp["C4"]
    st = {r["points"]: r for r in load("steiner_trees")}
    g = lambda n: st[f"regular {n}-gon"]
    a = abs(g(3)["steiner_tree"] - e["smt"]["3"]) < 1e-6 and abs(g(4)["steiner_tree"] - e["smt"]["4"]) < 1e-6 and g(5)["steiner_tree"] < e["mst"]["5"] - 1e-3 \
        and all(abs(g(n)["steiner_tree"] - e["mst"][str(n)]) < 1e-6 and g(n)["best_full_topology"] > e["mst"][str(n)] - 1e-6 for n in (6, 7, 8)) \
        and all(abs(g(n)["mst"] - e["mst"][str(n)]) < 1e-9 for n in range(3, 9))
    bq = all(r["largest_angle_departure_from_120"] is None or r["largest_angle_departure_from_120"] < 1e-6 for r in st.values())
    c = all(r["ratio_to_mst"] >= e["steiner_ratio_bound"] - 1e-9 for r in st.values()) and abs(g(3)["ratio_to_mst"] - e["steiner_ratio_bound"]) < 1e-9
    cu = st["unit cube"]["steiner_tree"]
    d = e["cube_bounds"][0] < cu < e["cube_bounds"][1] and abs(cu - e["cube_recalled_3_sqrt3_plus_1"]) < 1e-3
    judge("C4", a and bq and c and d, f"(a) polygons {[round(g(n)['steiner_tree'], 7) for n in range(3, 9)]} against trees without extra points {[round(g(n)['mst'], 7) for n in range(3, 9)]}: {a}; "
          f"(b) angles at free Steiner points within {max((r['largest_angle_departure_from_120'] or 0) for r in st.values()):.0e} degrees of 120: {bq}; (c) ratios {[round(r['ratio_to_mst'], 5) for r in st.values()]}: {c}; "
          f"(d) cube {cu:.9f}: {d}", len(st))

    # C5
    p = load("surface_paths")
    worst = max(abs(r["length"] - r["expected"]) for r in p)
    ok = len(p) == 5 and worst < 1e-4 and abs(next(r["length"] for r in p if r["between"] == "spider and fly") - exp["C5"]["spider and fly over the obvious route"]) > 1
    judge("C5", ok, f"lengths {[(r['between'], round(r['length'], 6)) for r in p]}; largest difference {worst:.1e} (the tolerance is 1e-4)", len(p))

    # C6
    e = exp["C6"]
    k = load("least_time")
    a = len(k) == 5 and all(abs(r["relative_difference"]) < 0.01 and r["steps_not_at_plus_or_minus_1"] <= 2 and r["changes_of_sign"] == 1 for r in k)
    lq = log["lqr"]
    b = all(abs(lq["P"][i][j] - e["lqr"]["P"][i][j]) < 1e-12 for i in range(2) for j in range(2)) and all(abs(lq["K"][i] - e["lqr"]["K"][i]) < 1e-12 for i in range(2)) \
        and all(abs(p_[0] - e["lqr"]["poles"][0]) < 1e-12 and abs(abs(p_[1]) - e["lqr"]["poles"][1]) < 1e-12 for p_ in lq["poles"])
    judge("C6", a and b, f"(a) least times {[round(r['least_time_lp'], 6) for r in k]} against {[round(r['least_time_formula'], 6) for r in k]}, bang-bang with one switch: {a}; "
          f"(b) P {lq['P']}, K {lq['K']}: {b}", len(k) + 1)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
